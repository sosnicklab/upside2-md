"""Pack upside456 static native inputs and/or compact mdCATH HDF5 into one single .pt dataset.

Produces a single .pt file (1 inode on cluster, zero h5py dependency at train time):
- upside456 proteins (.fasta + .initial.pkl): has_forces=False (trains torsional DSM + Stage 2 replay CD)
- mdCATH domains (.h5): has_forces=True (trains exact MS-CG force matching + torsional DSM + Stage 2 replay CD)
"""
from __future__ import annotations

import argparse
import os
import pickle
import numpy as np
import torch

from upside4.constants import seq_to_indices


def load_upside456_dir(upside_input_dir: str, pdb_list_path: str | None = None) -> dict[str, dict]:
    """Load upside456 native structures from (.fasta, .initial.pkl) or (.fasta, .initial.npy)."""
    if pdb_list_path is not None:
        codes = [ln.split()[0].strip() for ln in open(pdb_list_path) if ln.strip() and not ln.startswith("#")]
    else:
        codes = sorted(f[:-6] for f in os.listdir(upside_input_dir) if f.endswith(".fasta") and not f.startswith("."))

    out = {}
    for code in codes:
        fa_path = os.path.join(upside_input_dir, f"{code}.fasta")
        pkl_path = os.path.join(upside_input_dir, f"{code}.initial.pkl")
        npy_path = os.path.join(upside_input_dir, f"{code}.initial.npy")
        if not os.path.exists(fa_path):
            continue
        lines = [ln.strip() for ln in open(fa_path) if ln.strip() and not ln.startswith(">")]
        seq_raw = "".join(lines)
        seq_clean = seq_raw.replace("*", "")
        seq_idx = np.asarray(seq_to_indices(seq_clean), dtype=np.int64)
        L = len(seq_idx)

        if os.path.exists(pkl_path):
            with open(pkl_path, "rb") as fh:
                arr = np.asarray(pickle.load(fh, encoding="latin1"), dtype=np.float32)
        elif os.path.exists(npy_path):
            arr = np.asarray(np.load(npy_path), dtype=np.float32)
        else:
            continue

        if arr.ndim == 2 and arr.shape == (3 * L, 3):
            arr = arr.reshape(1, L, 3, 3)
        elif arr.ndim == 3 and arr.shape[:2] == (3 * L, 3):
            arr = arr[:, :, 0].reshape(1, L, 3, 3)
        elif arr.ndim == 3 and arr.shape[-2:] == (3 * L, 3):
            arr = arr[:1].reshape(1, L, 3, 3)
        elif arr.ndim == 3 and arr.shape == (L, 3, 3):
            arr = arr[None]
        else:
            raise ValueError(f"{code}: unexpected initial coordinate shape {arr.shape} for L={L}")

        if not np.isfinite(arr).all():
            continue
        # Center on CA
        arr = arr - arr[:, :, 1:2, :].mean(axis=1, keepdims=True)
        out[f"u456_{code}"] = {
            "seq": seq_clean,
            "seq_idx": seq_idx,
            "coords": arr.astype(np.float32),
            "forces": None,
            "temps": np.array([300.0], dtype=np.float32),
            "has_forces": False,
        }
    return out


def main():
    p = argparse.ArgumentParser(description="Build combined single-file .pt dataset for Upside 4.")
    p.add_argument("--upside456-dir", default=None, help="Directory with upside456 *.fasta and *.initial.pkl")
    p.add_argument("--pdb-list", default=None, help="Optional pdb_list restricting upside456 entries")
    p.add_argument("--mdcath-h5", default=None, help="Optional compact CG mdCATH .h5 file")
    p.add_argument("--idp-pt", default=None, help="Optional PED IDP single-file .pt dataset (from fetch_idp.py)")
    p.add_argument("--out-pt", required=True, help="Output single-file .pt dataset")
    args = p.parse_args()

    blob: dict[str, dict] = {}
    if args.upside456_dir:
        u456 = load_upside456_dir(args.upside456_dir, args.pdb_list)
        blob.update(u456)
        print(f"Loaded {len(u456)} upside456 static native proteins", flush=True)

    if args.idp_pt:
        idp_blob = torch.load(args.idp_pt, map_location="cpu", weights_only=False)
        for k, v in idp_blob.items():
            key = k if k.startswith("idp_") else f"idp_{k}"
            v_copy = dict(v)
            v_copy["has_forces"] = False
            v_copy["is_idp"] = True
            blob[key] = v_copy
        print(f"Loaded {len(idp_blob)} PED disordered-protein ensembles", flush=True)

    if args.mdcath_h5:
        import h5py
        n_md = 0
        with h5py.File(args.mdcath_h5, "r") as h:
            for d in sorted(h.keys()):
                g = h[d]
                blob[f"mdcath_{d}"] = {
                    "seq": str(g.attrs["seq"]),
                    "seq_idx": np.asarray(g["seq_idx"][()], dtype=np.int64),
                    "coords": np.asarray(g["coords"][()], dtype=np.float32),
                    "forces": np.asarray(g["forces"][()], dtype=np.float32),
                    "temps": np.asarray(g["temps"][()], dtype=np.float32),
                    "has_forces": True,
                }
                n_md += 1
        print(f"Loaded {n_md} mdCATH force-matched domains", flush=True)

    if not blob:
        raise ValueError("No data loaded; pass --upside456-dir and/or --mdcath-h5")

    os.makedirs(os.path.dirname(os.path.abspath(args.out_pt)), exist_ok=True)
    torch.save(blob, args.out_pt)
    mb = os.path.getsize(args.out_pt) / 1e6
    print(f"Saved {len(blob)} total domains to {args.out_pt} ({mb:.1f} MB)", flush=True)


if __name__ == "__main__":
    main()
