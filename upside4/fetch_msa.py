"""Polite batched ColabFold MMseqs2 MSA fetcher storing all MSAs in one .json.gz file (1 inode).

Reads sequences from:
- an Upside 4 .pt/.h5 dataset (--data-pt),
- optional directories of *.fasta files (--fasta-dirs, e.g. 44-domain panel, 89-domain panel),
- optional gate PDBs (--gate-dir) + IDRs (ACTR, A1-LCD),
- optional existing Boltz-2 MSA CSV directory (--reuse-msa-dir) to skip already-fetched targets.

Outputs a single gzipped JSON dict:
    {code: {"seq": str, "a3m_seqs": list[str]}}
where a3m_seqs[0] == seq and subsequent entries are aligned homolog sequences (gaps='-', uppercase)
capped to max_seqs (default 256, plenty for Boltz-2 PairFormer).
"""
from __future__ import annotations

import argparse
import gzip
import io
import json
import os
import re
import tarfile
import time
import urllib.parse
import urllib.request
from pathlib import Path

import torch

from upside4.data import load_pdb_backbone
from upside4.run_gate import A1_LCD_SEQ, ACTR_SEQ


def _clean_a3m_lines(a3m_text: str, query_seq: str, max_seqs: int = 256) -> list[str]:
    """Parse an A3M string into aligned uppercase sequences matching query length."""
    seqs: list[str] = []
    cur: list[str] = []
    seen: set[str] = set()
    L = len(query_seq)
    for raw in a3m_text.splitlines():
        line = raw.strip().replace("\x00", "")
        if not line:
            continue
        if line.startswith(">"):
            if cur:
                s = re.sub(r"[a-z]", "", "".join(cur))
                if len(s) == L and s not in seen:
                    seen.add(s)
                    seqs.append(s)
                    if len(seqs) >= max_seqs:
                        return seqs
                cur = []
        else:
            cur.append(line)
    if cur and len(seqs) < max_seqs:
        s = re.sub(r"[a-z]", "", "".join(cur))
        if len(s) == L and s not in seen:
            seqs.append(s)
    if not seqs or seqs[0] != query_seq:
        seqs = [query_seq] + [s for s in seqs if s != query_seq]
    return seqs[:max_seqs]


def _load_boltz_csv(csv_path: str, query_seq: str, max_seqs: int = 256) -> list[str]:
    seqs: list[str] = []
    seen: set[str] = set()
    L = len(query_seq)
    with open(csv_path) as fh:
        for i, line in enumerate(fh):
            if i == 0 and line.lower().startswith("key,"):
                continue
            parts = line.strip().split(",", 1)
            if len(parts) != 2:
                continue
            s = re.sub(r"[a-z]", "", parts[1].strip())
            if len(s) == L and s not in seen:
                seen.add(s)
                seqs.append(s)
                if len(seqs) >= max_seqs:
                    break
    if not seqs or seqs[0] != query_seq:
        seqs = [query_seq] + [s for s in seqs if s != query_seq]
    return seqs[:max_seqs]


def query_colabfold_batch(
    seqs: list[str],
    host_url: str = "https://api.colabfold.com",
    mode: str = "env",
    max_seqs: int = 256,
    timeout_s: float = 30.0,
) -> list[list[str]]:
    """Query ColabFold MMseqs2 API for a batch of protein sequences (returns list of MSA seq lists)."""
    query = "".join(f">{101 + i}\n{s}\n" for i, s in enumerate(seqs))
    data = urllib.parse.urlencode({"q": query, "mode": mode}).encode("utf-8")
    headers = {"User-Agent": "boltz"}

    ticket = None
    for attempt in range(6):
        try:
            req = urllib.request.Request(f"{host_url}/ticket/msa", data=data, headers=headers)
            with urllib.request.urlopen(req, timeout=timeout_s) as resp:
                out = json.loads(resp.read().decode("utf-8"))
            if out.get("status") in ("COMPLETE", "RUNNING", "PENDING"):
                ticket = out["id"]
                break
            if out.get("status") == "RATELIMIT":
                time.sleep(10 + 5 * attempt)
                continue
            raise RuntimeError(f"Unexpected ColabFold response: {out}")
        except Exception as exc:
            if attempt == 5:
                raise
            print(f"  [msa submit retry {attempt+1}] {exc}", flush=True)
            time.sleep(5 * (attempt + 1))

    # Poll ticket
    for _ in range(180):
        req = urllib.request.Request(f"{host_url}/ticket/{ticket}", headers=headers)
        with urllib.request.urlopen(req, timeout=timeout_s) as resp:
            st = json.loads(resp.read().decode("utf-8"))
        status = st.get("status")
        if status == "COMPLETE":
            break
        if status in ("ERROR", "MAINTENANCE", "UNKNOWN"):
            raise RuntimeError(f"ColabFold ticket {ticket} failed: {st}")
        time.sleep(3.0)
    else:
        raise TimeoutError(f"ColabFold ticket {ticket} timed out")

    # Download tar.gz result
    req = urllib.request.Request(f"{host_url}/result/download/{ticket}", headers=headers)
    with urllib.request.urlopen(req, timeout=120.0) as resp:
        tar_bytes = resp.read()

    raw_a3m: dict[int, list[str]] = {101 + i: [] for i in range(len(seqs))}
    with tarfile.open(fileobj=io.BytesIO(tar_bytes), mode="r:gz") as tf:
        for member in tf.getmembers():
            if not member.name.endswith(".a3m"):
                continue
            fh = tf.extractfile(member)
            if fh is None:
                continue
            content = fh.read().decode("utf-8", errors="ignore")
            # ColabFold separates batch items by NUL byte '\x00' inside uniref.a3m / bfd.mgnify30...a3m
            chunks = [c for c in content.split("\x00") if c.strip()]
            for idx_c, chunk in enumerate(chunks):
                # First header line is >101, >102, ...
                m = re.match(r"^>(\d+)", chunk.strip())
                qid = int(m.group(1)) if m else (101 + idx_c)
                if qid in raw_a3m:
                    raw_a3m[qid].append(chunk)

    results: list[list[str]] = []
    for i, s in enumerate(seqs):
        combined = "\n".join(raw_a3m[101 + i])
        results.append(_clean_a3m_lines(combined, s, max_seqs=max_seqs))
    return results


def collect_sequences(args) -> dict[str, str]:
    seqs: dict[str, str] = {}
    if args.data_pt:
        blob = torch.load(args.data_pt, map_location="cpu", weights_only=False)
        for code, entry in blob.items():
            seqs[code] = str(entry["seq"])
    for d in args.fasta_dirs or []:
        for fn in sorted(os.listdir(d)):
            if not fn.endswith(".fasta") or fn.startswith("."):
                continue
            code = fn[:-6]
            lines = [ln.strip() for ln in open(os.path.join(d, fn)) if ln.strip() and not ln.startswith(">")]
            seqs[code] = "".join(lines).replace("*", "")
    if args.gate_dir:
        for fn in sorted(os.listdir(args.gate_dir)):
            if fn.endswith(".pdb"):
                code = fn[:-4]
                s, _ = load_pdb_backbone(os.path.join(args.gate_dir, fn))
                seqs[code] = s
        seqs["ACTR"] = ACTR_SEQ
        seqs["A1_LCD"] = A1_LCD_SEQ
    return seqs


def main():
    p = argparse.ArgumentParser(description="Fetch ColabFold MSAs into one .json.gz cache.")
    p.add_argument("--data-pt", default=None, help="Upside 4 .pt dataset")
    p.add_argument("--fasta-dirs", nargs="*", default=[], help="Extra directories of *.fasta files")
    p.add_argument("--gate-dir", default=None, help="Directory with gate *.pdb files")
    p.add_argument("--reuse-msa-dir", default=None, help="Optional dir with existing *_0.csv Boltz MSAs")
    p.add_argument("--out-gz", required=True, help="Output single-file .json.gz MSA archive")
    p.add_argument("--batch-size", type=int, default=20)
    p.add_argument("--max-seqs", type=int, default=256)
    p.add_argument("--sleep-s", type=float, default=1.5)
    args = p.parse_args()

    target_seqs = collect_sequences(args)
    print(f"[fetch_msa] collected {len(target_seqs)} target sequences", flush=True)

    cache: dict[str, dict] = {}
    if os.path.exists(args.out_gz):
        with gzip.open(args.out_gz, "rt") as fh:
            cache = json.load(fh)
        print(f"[fetch_msa] loaded {len(cache)} existing MSAs from {args.out_gz}", flush=True)

    # Deduplicate by exact amino acid sequence so identical sequences share one query
    seq_to_msa: dict[str, list[str]] = {}
    for entry in cache.values():
        seq_to_msa[entry["seq"]] = entry["a3m_seqs"]

    # Reuse existing Boltz CSVs if provided
    if args.reuse_msa_dir and os.path.isdir(args.reuse_msa_dir):
        for fn in os.listdir(args.reuse_msa_dir):
            if not fn.endswith("_0.csv"):
                continue
            path = os.path.join(args.reuse_msa_dir, fn)
            with open(path) as fh:
                lines = [ln.strip() for ln in fh if ln.strip() and not ln.lower().startswith("key,")]
            if not lines:
                continue
            qseq = re.sub(r"[a-z]", "", lines[0].split(",", 1)[1].strip())
            if qseq not in seq_to_msa:
                seq_to_msa[qseq] = _load_boltz_csv(path, qseq, max_seqs=args.max_seqs)

    # Fill any target already known by sequence
    for code, s in target_seqs.items():
        if code not in cache and s in seq_to_msa:
            cache[code] = {"seq": s, "a3m_seqs": seq_to_msa[s]}

    missing_seqs = sorted({s for c, s in target_seqs.items() if c not in cache})
    print(f"[fetch_msa] {len(cache)} cached, {len(missing_seqs)} unique sequences to query", flush=True)

    os.makedirs(os.path.dirname(os.path.abspath(args.out_gz)), exist_ok=True)
    for start in range(0, len(missing_seqs), args.batch_size):
        batch = missing_seqs[start : start + args.batch_size]
        t0 = time.perf_counter()
        msas = query_colabfold_batch(batch, max_seqs=args.max_seqs)
        for s, msa_list in zip(batch, msas):
            seq_to_msa[s] = msa_list
        for code, s in target_seqs.items():
            if code not in cache and s in seq_to_msa:
                cache[code] = {"seq": s, "a3m_seqs": seq_to_msa[s]}
        # Checkpoint after every batch
        tmp_path = args.out_gz + ".tmp"
        with gzip.open(tmp_path, "wt") as fh:
            json.dump(cache, fh)
        os.replace(tmp_path, args.out_gz)
        depths = [len(m) for m in msas]
        print(
            f"  [batch {start+len(batch):4d}/{len(missing_seqs)}] "
            f"median_depth={sorted(depths)[len(depths)//2]} ({time.perf_counter()-t0:.1f}s)",
            flush=True,
        )
        time.sleep(args.sleep_s)

    depths_all = [len(v["a3m_seqs"]) for v in cache.values()]
    mb = os.path.getsize(args.out_gz) / 1e6
    print(
        f"[fetch_msa DONE] {len(cache)} targets saved to {args.out_gz} ({mb:.1f} MB), "
        f"median_depth={sorted(depths_all)[len(depths_all)//2]}",
        flush=True,
    )


if __name__ == "__main__":
    main()
