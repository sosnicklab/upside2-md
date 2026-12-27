"""Fetch diverse single-chain disordered protein (IDP) ensembles from Protein Ensemble Database (PED).

Downloads multi-conformer PDB tarballs from https://deposition.proteinensemble.org/v1, filters for:
- Single-chain unmodified standard 20-AA constructs (min_len <= L <= max_len);
- Strictly excluding gate IDRs (ACTR, A1-LCD / hnRNPA1) and any target PDB/sequence overlaps;
- Intact backbone peptide bonds (max C-N < 1.8 A) and finite coordinates;
- Expanded disordered ensembles (mean Rg / (2.2 * L^0.38) > 1.25).

Packs all valid IDP ensembles into ONE single .pt file (1 inode on cluster) with is_idp=True,
has_forces=False, temps=298.0 K, ready for build_dataset.py --idp-pt.
"""
from __future__ import annotations

import argparse
import io
import json
import os
import tarfile
import urllib.request

import numpy as np
import torch

from upside4.constants import THREE_TO_ONE, seq_to_indices
from upside4.run_gate import A1_LCD_SEQ, ACTR_SEQ

PED_BASE = "https://deposition.proteinensemble.org/v1"
EXCLUDE_KEYWORDS = ("actr", "hnrnpa1", "a1-lcd", "a1_lcd", "ncbd", "ubiquitin", "rnase")


def _kmer_overlap(s1: str, s2: str, k: int = 8) -> float:
    if len(s1) < k or len(s2) < k:
        return 0.0
    k1 = {s1[i : i + k] for i in range(len(s1) - k + 1)}
    k2 = {s2[i : i + k] for i in range(len(s2) - k + 1)}
    return len(k1 & k2) / max(1, min(len(k1), len(k2)))


def parse_multimodel_pdb(pdb_text: str, max_frames: int = 80) -> tuple[str, np.ndarray] | None:
    """Parse multi-MODEL PDB text into (seq, coords (N_f, L, 3, 3)) for single-chain standard AAs."""
    models: list[dict[tuple[str, int, str], dict[str, list[float]]]] = []
    model_resnames: list[dict[tuple[str, int, str], str]] = []
    cur_atoms: dict[tuple[str, int, str], dict[str, list[float]]] = {}
    cur_names: dict[tuple[str, int, str], str] = {}
    chains_seen: set[str] = set()

    for line in pdb_text.splitlines():
        rec = line[:6].strip()
        if rec == "ENDMDL":
            if cur_atoms:
                models.append(cur_atoms)
                model_resnames.append(cur_names)
                cur_atoms, cur_names = {}, {}
        elif rec == "ATOM":
            alt = line[16]
            if alt not in (" ", "A", "1"):
                continue
            nm = line[12:16].strip()
            if nm not in ("N", "CA", "C"):
                continue
            rn = line[17:20].strip()
            if rn not in THREE_TO_ONE:
                return None  # modified / non-standard residue -> skip cleanly
            ch = line[21]
            chains_seen.add(ch)
            if len(chains_seen) > 1:
                return None  # multi-chain complex -> skip
            key = (ch, int(line[22:26]), line[26])
            if key not in cur_atoms:
                cur_atoms[key] = {}
                cur_names[key] = rn
            cur_atoms[key][nm] = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
    if cur_atoms:
        models.append(cur_atoms)
        model_resnames.append(cur_names)

    if len(models) < 5:
        return None

    ref_keys = sorted(models[0].keys())
    complete_keys = [k for k in ref_keys if all(a in models[0][k] for a in ("N", "CA", "C"))]
    if len(complete_keys) < 30:
        return None
    seq = "".join(THREE_TO_ONE[model_resnames[0][k]] for k in complete_keys)

    # Subsample evenly up to max_frames
    idxs = np.linspace(0, len(models) - 1, min(len(models), max_frames), dtype=np.int64)
    idxs = np.unique(idxs)
    frames = []
    for mi in idxs:
        m = models[int(mi)]
        if not all(k in m and all(a in m[k] for a in ("N", "CA", "C")) for k in complete_keys):
            continue
        arr = np.array([[m[k]["N"], m[k]["CA"], m[k]["C"]] for k in complete_keys], dtype=np.float32)
        if not np.isfinite(arr).all():
            continue
        # Verify intact peptide C-N bonds (no chain breaks or coarse-grained CA-only models)
        cn = np.linalg.norm(arr[1:, 0, :] - arr[:-1, 2, :], axis=-1)
        if float(cn.max()) > 1.8 or float(cn.min()) < 1.0:
            continue
        arr = arr - arr[:, 1:2, :].mean(axis=0, keepdims=True)
        frames.append(arr)

    if len(frames) < 5:
        return None
    coords = np.stack(frames, axis=0)  # (N_f, L, 3, 3)
    return seq, coords


def fetch_ped_entry_pdb(entry_id: str, ensemble_id: str) -> str | None:
    url = f"{PED_BASE}/entries/{entry_id}/ensembles/{ensemble_id}/ensemble-pdb"
    req = urllib.request.Request(url, headers={"User-Agent": "upside4"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        raw = resp.read()
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:*") as tf:
        for member in tf.getmembers():
            if member.name.endswith(".pdb") or member.name.endswith(".ent"):
                fh = tf.extractfile(member)
                if fh is not None:
                    return fh.read().decode("utf-8", errors="ignore")
    return None


def main():
    p = argparse.ArgumentParser(description="Fetch PED disordered-protein ensembles into one .pt file.")
    p.add_argument("--out-pt", required=True)
    p.add_argument("--max-entries", type=int, default=45)
    p.add_argument("--min-len", type=int, default=35)
    p.add_argument("--max-len", type=int, default=180)
    p.add_argument("--max-frames", type=int, default=80)
    args = p.parse_args()

    # Fetch PED entries page-by-page (stop as soon as max_entries collected)
    heldout_seqs = [ACTR_SEQ, A1_LCD_SEQ]
    seen_seqs: list[str] = []
    out: dict[str, dict] = {}

    offset = 0
    limit = 100
    max_pages = 8
    for _ in range(max_pages):
        if len(out) >= args.max_entries:
            break
        url = f"{PED_BASE}/entries?limit={limit}&offset={offset}"
        req = urllib.request.Request(url, headers={"User-Agent": "upside4"})
        with urllib.request.urlopen(req, timeout=20) as r:
            page = json.loads(r.read().decode())
        batch = page.get("result", [])
        if not batch:
            break
        offset += len(batch)
        print(f"[fetch_idp] scanning PED page offset={offset-len(batch)}..{offset} (collected {len(out)}/{args.max_entries})", flush=True)

        for item in batch:
            if len(out) >= args.max_entries:
                break
            eid = str(item.get("entry_id", ""))
            title = str(item.get("description", {}).get("title", "")).lower()
            if any(kw in title for kw in EXCLUDE_KEYWORDS):
                continue
            ensembles = item.get("ensembles", [])
            if not ensembles:
                continue
            ens_id = ensembles[0].get("ensemble_id", "e001")
            try:
                pdb_text = fetch_ped_entry_pdb(eid, ens_id)
            except Exception:
                continue
            if not pdb_text:
                continue
            parsed = parse_multimodel_pdb(pdb_text, max_frames=args.max_frames)
            if parsed is None:
                continue
            seq, coords = parsed
            L = len(seq)
            if not (args.min_len <= L <= args.max_len):
                continue
            # Strictly exclude any homolog/overlap with held-out gate IDRs or already collected IDPs
            if any(_kmer_overlap(seq, hs) > 0.15 for hs in heldout_seqs):
                continue
            if any(_kmer_overlap(seq, ss) > 0.40 for ss in seen_seqs):
                continue
            # Verify genuinely disordered/expanded ensemble (mean Rg > 1.25 * globule scale)
            ca = coords[:, :, 1, :]
            ca_c = ca - ca.mean(axis=1, keepdims=True)
            rg_rms = float(np.sqrt(np.mean((ca_c ** 2).sum(axis=-1).mean(axis=-1))))
            rg_glob = 2.2 * (L ** 0.38)
            if rg_rms < 1.25 * rg_glob:
                continue

            seen_seqs.append(seq)
            out[f"idp_{eid}_{ens_id}"] = {
                "seq": seq,
                "seq_idx": np.asarray(seq_to_indices(seq), dtype=np.int64),
                "coords": coords.astype(np.float32),
                "forces": None,
                "temps": np.full((coords.shape[0],), 298.0, dtype=np.float32),
                "has_forces": False,
                "is_idp": True,
            }
            print(
                f"  [{len(out):2d}/{args.max_entries}] {eid}_{ens_id}: L={L}, frames={coords.shape[0]}, "
                f"Rg={rg_rms:.1f} A (glob={rg_glob:.1f})",
                flush=True,
            )

    if not out:
        raise RuntimeError("No valid PED IDP ensembles fetched")
    os.makedirs(os.path.dirname(os.path.abspath(args.out_pt)), exist_ok=True)
    torch.save(out, args.out_pt)
    mb = os.path.getsize(args.out_pt) / 1e6
    print(f"[fetch_idp DONE] saved {len(out)} IDP ensembles to {args.out_pt} ({mb:.1f} MB)", flush=True)


if __name__ == "__main__":
    main()
