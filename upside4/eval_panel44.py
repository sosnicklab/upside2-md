"""Evaluate an Upside 4 checkpoint on the 44-domain CATH native panel against ff3.0.

Replicates the exact observables of /project/trsosnic/yinhan/checks/ff34_20261130/logs/f34_read_t1_50336166.out:
- Native start at 300 K (or configured T_K), B seeds in parallel per domain;
- CA TM-score to native (Zhang & Skolnick 2004 d0(L) formula);
- Trimmed CA-RMSD (10 end residues trimmed: 5 from each terminus, matching f34_read_t1);
- Health: finite coordinates, KE / (1.5 N kT), max peptide C-N bond.

ff3.0 reference (44 domains, 4 seeds):
    mean TM = 0.704, TM > 0.5 = 0.940, trimmed CA-RMSD median = 1.89 A, mean = 2.02 A.
ff2.1 reference:
    mean TM = 0.681, TM > 0.5 = 0.891, trimmed CA-RMSD median = 1.96 A, mean = 2.23 A.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import time
import numpy as np
import torch

from upside4.constants import seq_to_indices
from upside4.geometry import compute_native_q, kabsch_rmsd
from upside4.integrator import (
    BAOABIntegrator,
    MDConfig,
    backbone_masses,
    init_velocities,
    kinetic_energy_ratio,
    max_cn_bond,
)
from upside4.run_gate import load_checkpoint, pick_device


def tm_score_kabsch(pos_ca: np.ndarray, ref_ca: np.ndarray) -> np.ndarray:
    """Compute CA TM-score after Kabsch superposition (Zhang & Skolnick 2004 d0).

    Args:
        pos_ca: (T, L, 3) float32/64
        ref_ca: (L, 3) float32/64
    Returns:
        tm: (T,) TM-score in (0, 1]
    """
    L = ref_ca.shape[0]
    d0 = max(0.5, 1.24 * ((max(L, 16) - 15) ** (1.0 / 3.0)) - 1.8)
    x = torch.as_tensor(pos_ca, dtype=torch.float64)
    y = torch.as_tensor(ref_ca, dtype=torch.float64).unsqueeze(0).expand_as(x)
    x_c = x - x.mean(dim=-2, keepdim=True)
    y_c = y - y.mean(dim=-2, keepdim=True)
    cov = torch.matmul(x_c.transpose(-1, -2), y_c)
    u, _, vh = torch.linalg.svd(cov)
    d = torch.sign(torch.linalg.det(torch.matmul(u, vh)))
    s = torch.ones((u.shape[0], 3), dtype=torch.float64)
    s[:, -1] = d
    rot = torch.matmul(u * s.unsqueeze(-2), vh)
    x_rot = torch.matmul(x_c, rot)
    dist2 = ((x_rot - y_c) ** 2).sum(dim=-1)  # (T, L)
    tm = (1.0 / (1.0 + dist2 / (d0 * d0))).mean(dim=-1)
    return tm.numpy()


def load_panel_domain(domains_dir: str, code: str) -> tuple[str, torch.Tensor]:
    """Load (seq, pos (1, L, 3, 3)) from ff3_selection/domains/ (.fasta + .initial.npy)."""
    fa = os.path.join(domains_dir, f"{code}.fasta")
    npy = os.path.join(domains_dir, f"{code}.initial.npy")
    with open(fa, encoding="latin-1") as fh:
        lines = [ln.strip() for ln in fh if ln.strip() and not ln.startswith(">")]
    seq = "".join(lines).replace("*", "")
    arr = np.asarray(np.load(npy, allow_pickle=True), dtype=np.float32)
    L = len(seq)
    if arr.shape == (3 * L, 3):
        arr = arr.reshape(1, L, 3, 3)
    elif arr.ndim == 3 and arr.shape[:2] == (3 * L, 3):
        arr = arr[:, :, 0].reshape(1, L, 3, 3)
    elif arr.shape == (L, 3, 3):
        arr = arr[None]
    else:
        raise ValueError(f"{code}: unexpected shape {arr.shape} for L={L}")
    arr = arr - arr[:, :, 1:2, :].mean(axis=1, keepdims=True)
    return seq, torch.from_numpy(arr)


def main():
    p = argparse.ArgumentParser(description="Evaluate Upside 4 on the 44-domain panel against ff3.0.")
    p.add_argument("--ckpt", required=True)
    p.add_argument("--domains-dir", required=True, help="Directory with 44-domain *.fasta and *.initial.npy")
    p.add_argument("--out-json", required=True)
    p.add_argument("--evo-pt", default=None, help="Optional .pt dict of evolutionary features keyed by domain code")
    p.add_argument("--evo-mode", default="none", choices=["none", "bridge", "dual"])
    p.add_argument("--device", default="auto", choices=["auto", "cpu", "mps", "cuda"])
    p.add_argument("--n-seeds", type=int, default=4)
    p.add_argument("--n-steps", type=int, default=5000)
    p.add_argument("--burn-frac", type=float, default=0.2)
    p.add_argument("--save-every", type=int, default=50)
    p.add_argument("--temp-k", type=float, default=300.0)
    p.add_argument("--dt-fs", type=float, default=3.0)
    p.add_argument("--gamma-inv-fs", type=float, default=0.005)
    p.add_argument("--compile", action="store_true", help="Use torch.compile for fast CUDA MD")
    p.add_argument("--max-domains", type=int, default=44)
    p.add_argument("--seed", type=int, default=2026)
    args = p.parse_args()

    device = pick_device(args.device)
    ff = load_checkpoint(args.ckpt, device)
    if args.compile and device == "cuda":
        ff.compile_for_md(mode="reduce-overhead")
    evo_store = torch.load(args.evo_pt, map_location="cpu", weights_only=False) if args.evo_pt else {}
    codes = sorted(f[:-6] for f in os.listdir(args.domains_dir) if f.endswith(".fasta") and not f.startswith("."))[: args.max_domains]
    print(f"[panel44] device={device}, domains={len(codes)}, seeds={args.n_seeds}, steps={args.n_steps}, evo_mode={args.evo_mode}", flush=True)

    per_domain = {}
    all_tm, all_tm50, all_rmsd = [], [], []
    t0 = time.perf_counter()

    for idx_d, code in enumerate(codes, 1):
        seq_str, ref_pos = load_panel_domain(args.domains_dir, code)
        L = len(seq_str)
        B = args.n_seeds
        ref_pos = ref_pos.to(device)
        seq_t = torch.tensor(seq_to_indices(seq_str), dtype=torch.long, device=device)
        masses = backbone_masses(L, torch.float32, torch.device(device))

        ev = evo_store.get(code)
        es = torch.as_tensor(ev["evo_single"], dtype=torch.float32, device=device) if (ev and "evo_single" in ev) else None
        ep = torch.as_tensor(ev["evo_pair"], dtype=torch.float32, device=device) if (ev and "evo_pair" in ev) else None

        def ef_fn(x, s, t):
            return ff.energy_and_forces(x, seq_t, sigma=s, temp=t, evo_single=es, evo_pair=ep, evo_mode=args.evo_mode)

        integ = BAOABIntegrator(ef_fn, masses, MDConfig(dt_fs=args.dt_fs, gamma_inv_fs=args.gamma_inv_fs))
        gen = torch.Generator(device=device).manual_seed(args.seed + idx_d)
        pos = ref_pos.expand(B, -1, -1, -1).clone()
        temps = torch.full((B,), args.temp_k, dtype=torch.float32, device=device)
        sigmas = torch.zeros((B,), dtype=torch.float32, device=device)
        vel = init_velocities(pos.shape, masses, temps, generator=gen)
        _, f = ef_fn(pos, sigmas, temps)
        f = f.detach()

        saved_ca, ke_list, cn_max = [], [], 0.0
        for st in range(1, args.n_steps + 1):
            pos, vel, _, f = integ.step(pos, vel, f, sigmas, temps, generator=gen)
            if st % args.save_every == 0:
                saved_ca.append(pos[:, :, 1, :].detach().cpu().numpy())
                ke_list.append(float(kinetic_energy_ratio(vel, masses, temps).mean().item()))
                cn_max = max(cn_max, float(max_cn_bond(pos).max().item()))

        burn = max(1, int(len(saved_ca) * args.burn_frac))
        ca_arr = np.concatenate(saved_ca[burn:], axis=0)  # (N_f, L, 3)
        ref_ca = ref_pos[0, :, 1, :].cpu().numpy()

        tm_vals = tm_score_kabsch(ca_arr, ref_ca)
        # 10 end residues trimmed (5 from each end), matching f34_read_t1
        trim = 5 if L > 20 else 0
        rmsd_trim = kabsch_rmsd(
            torch.from_numpy(ca_arr[:, trim : L - trim]),
            torch.from_numpy(ref_ca[trim : L - trim]),
        ).numpy()

        dom_tm = float(np.mean(tm_vals))
        dom_tm50 = float(np.mean(tm_vals > 0.5))
        dom_rmsd = float(np.mean(rmsd_trim))
        per_domain[code] = {
            "L": L,
            "mean_tm": round(dom_tm, 4),
            "frac_tm_gt_05": round(dom_tm50, 4),
            "trimmed_rmsd_A": round(dom_rmsd, 3),
            "ke_ratio": round(float(np.mean(ke_list[burn:])), 4),
            "cn_max_A": round(cn_max, 3),
        }
        all_tm.append(dom_tm)
        all_tm50.append(dom_tm50)
        all_rmsd.append(dom_rmsd)
        if idx_d % 10 == 0 or idx_d == len(codes):
            print(
                f"  [{idx_d:2d}/{len(codes)}] {code} (L={L}): TM={dom_tm:.3f} RMSD={dom_rmsd:.2f} A "
                f"KE={per_domain[code]['ke_ratio']:.3f} CNmax={cn_max:.2f}",
                flush=True,
            )

    summary = {
        "n_domains": len(codes),
        "mean_tm": round(float(np.mean(all_tm)), 4),
        "frac_tm_gt_05": round(float(np.mean(all_tm50)), 4),
        "trimmed_rmsd_median_A": round(float(np.median(all_rmsd)), 3),
        "trimmed_rmsd_mean_A": round(float(np.mean(all_rmsd)), 3),
        "ff30_ref": {"mean_tm": 0.704, "frac_tm_gt_05": 0.940, "trimmed_rmsd_median_A": 1.89, "trimmed_rmsd_mean_A": 2.02},
        "ff21_ref": {"mean_tm": 0.681, "frac_tm_gt_05": 0.891, "trimmed_rmsd_median_A": 1.96, "trimmed_rmsd_mean_A": 2.23},
        "elapsed_s": round(time.perf_counter() - t0, 1),
        "per_domain": per_domain,
    }
    os.makedirs(os.path.dirname(os.path.abspath(args.out_json)), exist_ok=True)
    with open(args.out_json, "w") as fh:
        json.dump(summary, fh, indent=2)
    print(
        f"[panel44 DONE] Upside 4: mean TM={summary['mean_tm']:.3f} (ff3.0: 0.704), "
        f"TM>0.5={summary['frac_tm_gt_05']:.3f} (ff3.0: 0.940), "
        f"trimmed RMSD med={summary['trimmed_rmsd_median_A']:.2f} / mean={summary['trimmed_rmsd_mean_A']:.2f} A "
        f"(ff3.0: 1.89 / 2.02 A)",
        flush=True,
    )


if __name__ == "__main__":
    main()
