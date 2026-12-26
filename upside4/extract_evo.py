"""Extract frozen Boltz-2 PairFormer evolutionary features (s, z) into one .pt file (1 inode).

Runs Boltz-2 trunk-only (skip_run_structure=True, zero diffusion steps) on a GPU using the
existing read-only Boltz-2 venv (/beagle3/trsosnic/yinhan/boltz_hdx/.venv) and cached weights
(/beagle3/trsosnic/yinhan/boltz_hdx/cache/boltz2_conf.ckpt).

All temporary YAML/MSA/processed files live in node-local scratch (/tmp/...) so zero Lustre
inodes are created beyond the single output .pt file.

Output .pt format:
    {code: {"evo_single": np.ndarray (L, 384) float16,
            "evo_pair":   np.ndarray (L, L, 128) float16,
            "msa_depth":  int}}
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import shutil
import tempfile
import time
from dataclasses import asdict
from pathlib import Path

import numpy as np
import torch


def _write_boltz_inputs(
    items: list[tuple[str, str, list[str]]],
    work_dir: Path,
) -> tuple[list[Path], Path]:
    yaml_dir = work_dir / "yamls"
    msa_dir = work_dir / "msas"
    out_dir = work_dir / "processed"
    yaml_dir.mkdir(parents=True, exist_ok=True)
    msa_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    yaml_paths: list[Path] = []
    for idx, (code, seq, msa_seqs) in enumerate(items):
        safe_id = f"t{idx:05d}"
        csv_path = msa_dir / f"{safe_id}_0.csv"
        with open(csv_path, "w") as fh:
            fh.write("key,sequence\n")
            for s in (msa_seqs if msa_seqs else [seq]):
                fh.write(f"-1,{s}\n")
        yp = yaml_dir / f"{safe_id}.yaml"
        yp.write_text(
            f"version: 1\n"
            f"sequences:\n"
            f"  - protein:\n"
            f"      id: A\n"
            f"      sequence: {seq}\n"
            f"      msa: {csv_path}\n"
        )
        yaml_paths.append(yp)
    return yaml_paths, out_dir


def main():
    p = argparse.ArgumentParser(description="Extract Boltz-2 PairFormer (s, z) embeddings into one .pt file.")
    p.add_argument("--msa-gz", required=True, help="Single-file .json.gz produced by upside4.fetch_msa")
    p.add_argument("--out-pt", required=True, help="Output single-file .pt embedding store")
    p.add_argument("--boltz-cache", default="/beagle3/trsosnic/yinhan/boltz_hdx/cache")
    p.add_argument("--recycling-steps", type=int, default=3)
    p.add_argument("--chunk-size", type=int, default=32, help="Targets processed per scratch chunk")
    p.add_argument("--max-len", type=int, default=400, help="Skip sequences longer than max-len")
    p.add_argument("--device", default="cuda")
    args = p.parse_args()

    from rdkit import Chem
    from boltz.data.module.inferencev2 import Boltz2InferenceDataModule
    from boltz.data.types import Manifest
    from boltz.main import (
        Boltz2DiffusionParams,
        BoltzSteeringParams,
        MSAModuleArgs,
        PairformerArgsV2,
        process_inputs,
    )
    from boltz.model.models.boltz2 import Boltz2

    # Required by Boltz-2's pickled RDKit molecule templates in cache/mols (boltz/main.py:1099)
    Chem.SetDefaultPickleProperties(Chem.PropertyPickleOptions.AllProps)

    with gzip.open(args.msa_gz, "rt") as fh:
        msa_db: dict[str, dict] = json.load(fh)

    store: dict[str, dict] = {}
    if os.path.exists(args.out_pt):
        store = torch.load(args.out_pt, map_location="cpu", weights_only=False)
        print(f"[extract_evo] loaded {len(store)} existing embeddings from {args.out_pt}", flush=True)

    todo = [
        (code, entry["seq"], entry["a3m_seqs"])
        for code, entry in sorted(msa_db.items())
        if code not in store and len(entry["seq"]) <= args.max_len
    ]
    print(f"[extract_evo] total={len(msa_db)}, cached={len(store)}, todo={len(todo)}", flush=True)
    if not todo:
        return

    cache = Path(args.boltz_cache)
    ckpt = cache / "boltz2_conf.ckpt"
    mol_dir = cache / "mols"
    ccd_path = cache / "ccd.pkl"

    t_load = time.perf_counter()
    diffusion_params = Boltz2DiffusionParams()
    pairformer_args = PairformerArgsV2()
    msa_args = MSAModuleArgs(subsample_msa=False, num_subsampled_msa=1024, use_paired_feature=True)
    steering_args = BoltzSteeringParams()
    steering_args.fk_steering = False
    steering_args.physical_guidance_update = False

    model = Boltz2.load_from_checkpoint(
        str(ckpt),
        strict=True,
        map_location="cpu",
        predict_args={"recycling_steps": args.recycling_steps, "sampling_steps": 1, "diffusion_samples": 1, "max_parallel_samples": 1},
        diffusion_process_args=asdict(diffusion_params),
        ema=False,
        use_kernels=False,
        pairformer_args=asdict(pairformer_args),
        msa_args=asdict(msa_args),
        steering_args=asdict(steering_args),
    )
    model.skip_run_structure = True
    model.eval()
    model.to(args.device)
    print(f"[extract_evo] loaded Boltz2 trunk (skip_run_structure=True) in {time.perf_counter()-t_load:.1f}s", flush=True)

    os.makedirs(os.path.dirname(os.path.abspath(args.out_pt)), exist_ok=True)
    t_start = time.perf_counter()

    for c0 in range(0, len(todo), args.chunk_size):
        chunk = todo[c0 : c0 + args.chunk_size]
        id_map = {f"t{i:05d}": (code, seq, msa_seqs) for i, (code, seq, msa_seqs) in enumerate(chunk)}
        tmp_root = Path(tempfile.mkdtemp(prefix="u4_boltz_evo_"))
        try:
            yaml_paths, proc_dir = _write_boltz_inputs(chunk, tmp_root)
            process_inputs(
                data=yaml_paths,
                out_dir=proc_dir,
                ccd_path=ccd_path,
                mol_dir=mol_dir,
                msa_server_url="",
                msa_pairing_strategy="greedy",
                max_msa_seqs=512,
                use_msa_server=False,
                boltz2=True,
                preprocessing_threads=4,
            )
            pdir = proc_dir / "processed"
            manifest = Manifest.load(pdir / "manifest.json")
            dm = Boltz2InferenceDataModule(
                manifest=manifest,
                target_dir=pdir / "structures",
                msa_dir=pdir / "msa",
                mol_dir=mol_dir,
                num_workers=2,
                constraints_dir=(pdir / "constraints") if (pdir / "constraints").exists() else None,
                template_dir=(pdir / "templates") if (pdir / "templates").exists() else None,
                extra_mols_dir=(pdir / "mols") if (pdir / "mols").exists() else None,
            )
            dm.setup("predict")
            loader = dm.predict_dataloader()
            n_chunk_ok = 0
            for batch in loader:
                rec = batch["record"][0]
                code, seq, msa_seqs = id_map[rec.id]
                L = len(seq)
                feats = {
                    k: (v.to(args.device) if isinstance(v, torch.Tensor) else v)
                    for k, v in batch.items()
                }
                with torch.no_grad(), torch.amp.autocast("cuda", dtype=torch.bfloat16):
                    out = model(feats, recycling_steps=args.recycling_steps)
                s_np = out["s"][0, :L].to(torch.float16).cpu().numpy()
                z_np = out["z"][0, :L, :L].to(torch.float16).cpu().numpy()
                if not (np.isfinite(s_np).all() and np.isfinite(z_np).all()):
                    raise RuntimeError(f"Non-finite Boltz-2 trunk embedding for {code}")
                store[code] = {
                    "evo_single": s_np,
                    "evo_pair": z_np,
                    "msa_depth": len(msa_seqs),
                }
                n_chunk_ok += 1
            if n_chunk_ok == 0:
                raise RuntimeError(f"Boltz-2 produced 0 embeddings for chunk starting at {c0}")
        finally:
            shutil.rmtree(tmp_root, ignore_errors=True)

        # Atomic checkpoint save
        tmp_pt = args.out_pt + ".tmp"
        torch.save(store, tmp_pt)
        os.replace(tmp_pt, args.out_pt)
        elapsed = time.perf_counter() - t_start
        done = c0 + len(chunk)
        print(f"  [chunk {done:4d}/{len(todo)}] total_saved={len(store)} ({elapsed:.1f}s)", flush=True)

    mb = os.path.getsize(args.out_pt) / 1e6
    print(f"[extract_evo DONE] {len(store)} embeddings saved to {args.out_pt} ({mb:.1f} MB)", flush=True)


if __name__ == "__main__":
    main()
