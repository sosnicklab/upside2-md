"""Compact mdCATH downloader for Upside 4 (HTTP range requests -> single HDF5 file).

Extracts ONLY backbone (N, CA, C) coordinates (Angstrom) and Noid-consistent
residue-aggregated forces (kcal/mol/Angstrom) across temperatures 320-450 K:
    F_N  = f_N  + sum(f_{HN, H, N-cap})
    F_C  = f_C  + sum(f_{O, OXT, C-cap})
    F_CA = f_CA + sum(f_{HA, sidechain})

Stores all domains inside ONE HDF5 file to keep cluster inode usage at 1.
"""
from __future__ import annotations

import argparse
import csv
import io
import os
import sys
import urllib.request
import h5py
import numpy as np

from upside4.constants import THREE_TO_ONE, seq_to_indices

MDCATH_URL = "https://huggingface.co/datasets/compsciencelab/mdCATH/resolve/main/data/mdcath_dataset_{}.h5"
TEMPS = ("320", "348", "379", "413", "450")

N_GROUP = {"HN", "H", "H1", "H2", "H3", "HT1", "HT2", "HT3", "HNT", "CAY", "CY", "OY", "HY1", "HY2", "HY3"}
C_GROUP = {"O", "OXT", "OT1", "OT2", "NT", "CAT"}


class RangeFile(io.RawIOBase):
    """Read-only HDF5 file over HTTP range requests in 8 MB cached blocks."""
    BLOCK = 8 << 20

    def __init__(self, url: str):
        req = urllib.request.Request(url, method="HEAD")
        with urllib.request.urlopen(req, timeout=60) as r:
            self.size = int(r.headers["Content-Length"])
            self.url = r.geturl()
        self.pos = 0
        self.cache: dict[int, bytes] = {}
        self.fetched = 0

    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def tell(self) -> int:
        return self.pos

    def seek(self, off: int, whence: int = 0) -> int:
        if whence == 0:
            self.pos = off
        elif whence == 1:
            self.pos += off
        else:
            self.pos = self.size + off
        return self.pos

    def _block(self, i: int) -> bytes:
        if i not in self.cache:
            lo = i * self.BLOCK
            hi = min(self.size, (i + 1) * self.BLOCK) - 1
            req = urllib.request.Request(self.url, headers={"Range": f"bytes={lo}-{hi}"})
            with urllib.request.urlopen(req, timeout=60) as r:
                self.cache[i] = r.read()
            self.fetched += len(self.cache[i])
        return self.cache[i]

    def readinto(self, b: bytearray) -> int:
        n = min(len(b), self.size - self.pos)
        if n <= 0:
            return 0
        out = bytearray()
        while len(out) < n:
            p = self.pos + len(out)
            i = p // self.BLOCK
            blk = self._block(i)
            s = p - i * self.BLOCK
            out += blk[s : s + n - len(out)]
        b[:n] = out
        self.pos += n
        return n


def build_aggregation_map(pdb_lines: list[str]) -> tuple[str, np.ndarray, np.ndarray, np.ndarray]:
    """Parse mdCATH pdbProteinAtoms into (seq, bb_idx (L,3), agg_res (N_atom,), agg_slot (N_atom,)).

    agg_slot maps each atom to 0 (N), 1 (CA), or 2 (C) of its residue agg_res.
    """
    names = [l[12:16].strip() for l in pdb_lines]
    resid = [int(l[22:26]) for l in pdb_lines]
    resname = [l[17:21].strip() for l in pdb_lines]
    order = sorted(set(resid))
    res_to_idx = {r: k for k, r in enumerate(order)}

    seq_chars = []
    bb_idx = np.zeros((len(order), 3), dtype=np.int64)
    for k, r in enumerate(order):
        idxs = [i for i, q in enumerate(resid) if q == r]
        rn = resname[idxs[0]]
        if rn not in THREE_TO_ONE:
            raise ValueError(f"Unsupported residue {rn!r} at resid {r}")
        seq_chars.append(THREE_TO_ONE[rn])
        at = {names[i]: i for i in idxs}
        if not ("N" in at and "CA" in at and "C" in at):
            raise ValueError(f"Missing backbone atom at resid {r}: {sorted(at)}")
        bb_idx[k] = [at["N"], at["CA"], at["C"]]

    n_atoms = len(pdb_lines)
    agg_res = np.zeros(n_atoms, dtype=np.int64)
    agg_slot = np.zeros(n_atoms, dtype=np.int64)
    for i in range(n_atoms):
        agg_res[i] = res_to_idx[resid[i]]
        nm = names[i]
        if nm == "N" or nm in N_GROUP:
            agg_slot[i] = 0
        elif nm == "C" or nm in C_GROUP:
            agg_slot[i] = 2
        else:
            agg_slot[i] = 1  # CA, HA, and all side-chain atoms
    return "".join(seq_chars), bb_idx, agg_res, agg_slot


def aggregate_forces(forces_aa: np.ndarray, agg_res: np.ndarray, agg_slot: np.ndarray, n_res: int) -> np.ndarray:
    """Aggregate all-atom forces (F, N_atom, 3) -> CG forces (F, L, 3, 3) via Noid mapping."""
    n_frames = forces_aa.shape[0]
    flat_target = agg_res * 3 + agg_slot  # (N_atom,) in [0, 3*L)
    out = np.zeros((n_frames, n_res * 3, 3), dtype=np.float32)
    # Vectorized scatter-add over atom axis
    np.add.at(out, (slice(None), flat_target, slice(None)), forces_aa)
    return out.reshape(n_frames, n_res, 3, 3)


def fetch_domain_cg(
    domain: str,
    temps: tuple[str, ...] = TEMPS,
    frames_per_temp: int = 40,
    replicas: tuple[str, ...] = ("0", "1", "2", "3", "4"),
    min_len: int = 0,
    max_len: int = 10000,
) -> dict[str, np.ndarray | str] | None:
    """Fetch subsampled (N, CA, C) coords and Noid-aggregated forces for one mdCATH domain.

    Returns None immediately (reading only the HDF5 header) if numResidues is outside [min_len, max_len].
    """
    rf = RangeFile(MDCATH_URL.format(domain))
    with h5py.File(rf, "r") as h:
        g = h[domain]
        n_res_hdr = int(g.attrs.get("numResidues", 0))
        if n_res_hdr > 0 and not (min_len <= n_res_hdr <= max_len):
            return None
        lines = [l for l in g["pdbProteinAtoms"][()].decode().splitlines() if l.startswith("ATOM")]
        seq, bb_idx, agg_res, agg_slot = build_aggregation_map(lines)
        n_res = len(seq)
        if not (min_len <= n_res <= max_len):
            return None

        all_coords = []
        all_forces = []
        all_temps = []
        per_rep = max(1, frames_per_temp // len(replicas))

        for t_str in temps:
            if t_str not in g:
                continue
            t_val = float(t_str)
            for rep in replicas:
                if rep not in g[t_str]:
                    continue
                rg = g[t_str][rep]
                n_f = rg["coords"].shape[0]
                if n_f == 0:
                    continue
                # Skip first 10% equilibration, evenly subsample per_rep frames
                start = max(0, n_f // 10)
                idx = np.linspace(start, n_f - 1, min(per_rep, n_f - start), dtype=np.int64)
                idx = np.unique(idx)
                c_aa = np.asarray(rg["coords"][idx], dtype=np.float32)
                f_aa = np.asarray(rg["forces"][idx], dtype=np.float32)
                if c_aa.shape[1] != len(lines) or f_aa.shape[1] != len(lines):
                    raise ValueError(f"{domain} {t_str}/{rep}: atom count mismatch")
                c_bb = c_aa[:, bb_idx.ravel(), :].reshape(len(idx), n_res, 3, 3)
                f_cg = aggregate_forces(f_aa, agg_res, agg_slot, n_res)
                if not (np.isfinite(c_bb).all() and np.isfinite(f_cg).all()):
                    raise ValueError(f"{domain} {t_str}/{rep}: non-finite coords or forces")
                all_coords.append(c_bb)
                all_forces.append(f_cg)
                all_temps.append(np.full(len(idx), t_val, dtype=np.float32))

    if not all_coords:
        raise ValueError(f"{domain}: no frames extracted")

    return {
        "seq": seq,
        "seq_idx": np.asarray(seq_to_indices(seq), dtype=np.int64),
        "coords": np.concatenate(all_coords, axis=0),
        "forces": np.concatenate(all_forces, axis=0),
        "temps": np.concatenate(all_temps, axis=0),
        "fetched_bytes": np.int64(rf.fetched),
    }


def main():
    p = argparse.ArgumentParser(description="Fetch compact CG mdCATH dataset into one HDF5 file.")
    p.add_argument("--domains-csv", default=None, help="CSV with a 'domain' column")
    p.add_argument("--pool-txt", default=None, help="Plain text file with one domain ID per line")
    p.add_argument("--exclude-csv", default=None, help="Optional CSV whose 'domain' column is excluded")
    p.add_argument("--out-h5", required=True, help="Output HDF5 file path (single file = 1 inode)")
    p.add_argument("--max-domains", type=int, default=100, help="Maximum number of domains to fetch")
    p.add_argument("--min-len", type=int, default=40, help="Skip domains shorter than this")
    p.add_argument("--max-len", type=int, default=260, help="Skip domains longer than this")
    p.add_argument("--frames-per-temp", type=int, default=30, help="Subsampled frames per temperature")
    p.add_argument("--replicas", nargs="+", default=["0", "1"], help="mdCATH replica indices to read")
    p.add_argument("--workers", type=int, default=4, help="Parallel download threads")
    p.add_argument("--seed", type=int, default=20261226, help="Shuffle seed for diverse domain selection")
    p.add_argument("--exclude", nargs="*", default=[], help="Domain IDs or 4-char PDB prefixes to exclude")
    args = p.parse_args()

    from concurrent.futures import ThreadPoolExecutor, as_completed

    exclude = set(args.exclude)
    if args.exclude_csv:
        with open(args.exclude_csv) as fh:
            for row in csv.DictReader(fh):
                exclude.add(row["domain"].strip())
    # Always exclude our 6-system gate PDB prefixes
    exclude_prefixes = {"2rn2", "1ubq", "1enh", "1yob", "2lzm"}

    domains = []
    if args.domains_csv:
        with open(args.domains_csv) as fh:
            for row in csv.DictReader(fh):
                d = row["domain"].strip()
                if d in exclude or d[:4].lower() in exclude_prefixes:
                    continue
                if "n_res" in row and not (args.min_len <= int(row["n_res"]) <= args.max_len):
                    continue
                domains.append(d)
    elif args.pool_txt:
        with open(args.pool_txt) as fh:
            for ln in fh:
                d = ln.strip()
                if not d or d in exclude or d[:4].lower() in exclude_prefixes:
                    continue
                domains.append(d)
    else:
        raise ValueError("Provide either --domains-csv or --pool-txt")

    rng = np.random.default_rng(args.seed)
    rng.shuffle(domains)

    os.makedirs(os.path.dirname(os.path.abspath(args.out_h5)), exist_ok=True)
    with h5py.File(args.out_h5, "a") as out:
        existing = set(out.keys())
        todo = [d for d in domains if d not in existing]
        done = len(existing)
        target = args.max_domains
        if done >= target:
            print(f"[done] {args.out_h5} already has {done} domains", flush=True)
            return

        # Fetch in small concurrent waves until target valid domains collected
        cursor = 0
        reps = tuple(args.replicas)
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            while done < target and cursor < len(todo):
                wave_n = min((target - done) + args.workers, len(todo) - cursor)
                wave = todo[cursor : cursor + wave_n]
                cursor += wave_n
                futs = {
                    pool.submit(fetch_domain_cg, d, TEMPS, args.frames_per_temp, reps, args.min_len, args.max_len): d
                    for d in wave
                }
                for fut in as_completed(futs):
                    d = futs[fut]
                    if done >= target:
                        continue
                    try:
                        rec = fut.result()
                    except Exception as exc:
                        print(f"[skip] {d}: {exc}", file=sys.stderr, flush=True)
                        continue
                    if rec is None:
                        continue
                    L = len(rec["seq"])
                    grp = out.create_group(d)
                    grp.attrs["seq"] = rec["seq"]
                    grp.attrs["n_res"] = L
                    grp.create_dataset("seq_idx", data=rec["seq_idx"])
                    grp.create_dataset("coords", data=rec["coords"], compression="gzip", compression_opts=2)
                    grp.create_dataset("forces", data=rec["forces"], compression="gzip", compression_opts=2)
                    grp.create_dataset("temps", data=rec["temps"])
                    out.flush()
                    done += 1
                    print(
                        f"[{done}/{target}] {d}: L={L}, frames={len(rec['temps'])}, "
                        f"fetched={int(rec['fetched_bytes'])/1e6:.1f} MB",
                        flush=True,
                    )


if __name__ == "__main__":
    main()
