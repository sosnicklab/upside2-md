"""6-system proof-of-concept gate for Upside 4 (upside4.md Section 6).

Evaluates a trained Upside4ForceField checkpoint on:
1. Speed benchmark (L=40, 76, 155; B=16 replicas).
2. RNase HI (2RN2, 155 res): sigma-HREX vs T-REMD from identical coils + native control.
3. EHEE_rd2_0005 (40 res, 298 K), HEEH_rd4_0097 (43 res, 278 K), Ub psWT (76 res, 273 K):
   native-start and coil-start sigma-HREX (Q, RMSD, Rg, HEEH unfolded visits).
4. ACTR (71 res, 298 K) and A1-LCD (137 res, 298 K):
   IDR root-mean-square Rg vs experiment and globule-collapse fraction.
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
from upside4.data import load_pdb_backbone
from upside4.geometry import compute_native_q, compute_rg, kabsch_rmsd, nerf_reconstruct
from upside4.integrator import MDConfig, SigmaHREX, backbone_masses, max_cn_bond, nonlinear_sigma_ladder
from upside4.model import ModelConfig, Upside4ForceField
from upside4.physics import PhysicsConfig, relax_coil_e_phys

# Verified canonical IDR sequences (BMRB / UniProt P09651 / CALVADOS 2)
ACTR_SEQ = "GTQNRPLLRNSLDDLVGPPSNLEGQSDERALLDQLHTLLSNTDATGLEEIDRALGIPELVNQGQALEPKQD"
A1_LCD_SEQ = (
    "GSMASASSSQRGRSGSGNFGGGRGGGFGGNDNFGRGGNFSGRGGFGGSRGGGGYGGSGDGYNGFGNDGSNFGGGG"
    "SYNDFGNYNNQSSNFGPMKGGNFGGRSSGPYGGGGQYFAKPRNQGGYGGSSSSSSYGSGRRF"
)

IDR_EXP_RG = {
    "ACTR": 25.0,    # Angstrom (298 K SAXS; Robustelli et al. 2018)
    "A1_LCD": 26.6,  # Angstrom (298 K SAXS; Martin et al. 2020)
}


def pick_device(requested: str) -> str:
    if requested != "auto":
        return requested
    if torch.cuda.is_available():
        return "cuda"
    if torch.backends.mps.is_available():
        return "mps"
    return "cpu"


def load_checkpoint(ckpt_path: str, device: str) -> Upside4ForceField:
    ckpt = torch.load(ckpt_path, map_location=device, weights_only=False)
    mcfg = ModelConfig(**ckpt["model_cfg"])
    pcfg = PhysicsConfig(**ckpt["phys_cfg"])
    ff = Upside4ForceField(mcfg, pcfg).to(device)
    ff.load_state_dict(ckpt["model_state"])
    ff.eval()
    return ff


def make_random_coils(
    K: int,
    L: int,
    device: str,
    seed: int,
    seq_t: torch.Tensor | None = None,
    phys=None,
) -> torch.Tensor:
    rng = np.random.default_rng(seed)
    phi = torch.tensor(rng.uniform(-math.pi, math.pi, size=(K, L)), dtype=torch.float32, device=device)
    psi = torch.tensor(rng.uniform(-math.pi, math.pi, size=(K, L)), dtype=torch.float32, device=device)
    pos = nerf_reconstruct(phi, psi, center=True)
    if seq_t is not None:
        pos = relax_coil_e_phys(pos, seq_t, phys=phys, n_steps=40)
    return pos


def run_speed_benchmark(ff: Upside4ForceField, device: str, n_iter: int = 20) -> dict[str, dict[str, float]]:
    out = {}
    for L, B in [(40, 16), (76, 16), (155, 16)]:
        pos = make_random_coils(B, L, device, seed=0)
        seq = torch.randint(0, 20, (B, L), device=device)
        for _ in range(3):
            ff.energy_and_forces(pos, seq, sigma=0.0, temp=320.0)
        if device == "cuda":
            torch.cuda.synchronize()
        elif device == "mps":
            torch.mps.synchronize()
        t0 = time.perf_counter()
        for _ in range(n_iter):
            ff.energy_and_forces(pos, seq, sigma=0.0, temp=320.0)
        if device == "cuda":
            torch.cuda.synchronize()
        elif device == "mps":
            torch.mps.synchronize()
        ms_batch = (time.perf_counter() - t0) * 1000.0 / n_iter
        out[f"L{L}_B{B}"] = {
            "ms_per_batch_step": round(ms_batch, 3),
            "ms_per_replica_step": round(ms_batch / B, 4),
        }
    return out


def run_protein_ladder(
    ff: Upside4ForceField,
    seq_str: str,
    pos_init: torch.Tensor,
    sigmas: torch.Tensor,
    temps: torch.Tensor,
    n_steps: int,
    save_every: int,
    device: str,
    ref_pos: torch.Tensor | None = None,
    seed: int = 42,
    dt_fs: float = 3.0,
    gamma_inv_fs: float = 0.005,
    adapt_ladder: bool = False,
    evo_single: torch.Tensor | None = None,
    evo_pair: torch.Tensor | None = None,
    evo_mode: str = "none",
) -> dict[str, object]:
    """Run sigma-HREX or T-REMD and summarize physical health and structural observables."""
    K, L = pos_init.shape[0], pos_init.shape[1]
    seq_t = torch.tensor(seq_to_indices(seq_str), dtype=torch.long, device=device)
    masses = backbone_masses(L, torch.float32, torch.device(device))

    def e_fn(x, s, t):
        return ff.energy_md(x, seq_t, sigma=s, temp=t, evo_single=evo_single, evo_pair=evo_pair, evo_mode=evo_mode)

    def ef_fn(x, s, t):
        return ff.energy_and_forces(x, seq_t, sigma=s, temp=t, evo_single=evo_single, evo_pair=evo_pair, evo_mode=evo_mode)

    hrex = SigmaHREX(e_fn, ef_fn, masses, sigmas.clone(), temps, MDConfig(dt_fs=dt_fs, gamma_inv_fs=gamma_inv_fs, swap_interval=25))
    pos_start = pos_init
    if adapt_ladder and float((sigmas[-1] - sigmas[0]).abs().item()) > 1e-6:
        _, pos_start = hrex.adapt_ladder(pos_init, n_warmup_steps=400, n_rounds=3, seed=seed + 777)
    t0 = time.perf_counter()
    res = hrex.run(pos_start, n_steps=n_steps, save_every=save_every, seed=seed)
    elapsed = time.perf_counter() - t0

    burn = max(1, res.frames.shape[0] // 5)
    f0 = res.frames[burn:, 0]  # bottom rung (sigma=0, target T): (T_f, L, 3, 3)
    all_finite = bool(torch.isfinite(res.frames).all().item())
    ke_mean = float(res.ke_ratios[burn:].mean().item())
    cn_max = float(max_cn_bond(res.frames[burn:].reshape(-1, L, 3, 3)).max().item())
    rg_vals = compute_rg(f0).numpy()
    rg_rms = float(np.sqrt(np.mean(rg_vals ** 2)))
    rg_globule_cut = 1.3 * 2.2 * (L ** 0.38)
    globule_frac = float(np.mean(rg_vals < rg_globule_cut))

    summary: dict[str, object] = {
        "n_res": L,
        "K": K,
        "n_steps": n_steps,
        "elapsed_s": round(elapsed, 2),
        "all_finite": all_finite,
        "ke_ratio_mean": round(ke_mean, 4),
        "cn_max_A": round(cn_max, 3),
        "round_trips": int(res.round_trips),
        "pair_accept_min": round(float(res.pair_accept_rate.min().item()), 3),
        "pair_accept_mean": round(float(res.pair_accept_rate.mean().item()), 3),
        "pair_accept_rates": [round(float(x), 3) for x in res.pair_accept_rate.tolist()],
        "sigmas": [round(float(x), 4) for x in hrex.sigmas.detach().cpu().tolist()],
        "rg_rms_A": round(rg_rms, 2),
        "rg_mean_A": round(float(np.mean(rg_vals)), 2),
        "globule_frac": round(globule_frac, 3),
    }

    if ref_pos is not None:
        ref_cpu = ref_pos[0].cpu()
        rmsd0 = kabsch_rmsd(f0, ref_cpu).numpy()
        q0 = compute_native_q(f0, ref_cpu, min_sep=4).numpy()
        q_nl = compute_native_q(f0, ref_cpu, min_sep=13).numpy()
        rmsd_all = kabsch_rmsd(res.frames[burn:].reshape(-1, L, 3, 3), ref_cpu).numpy()
        summary.update(
            {
                "rmsd_median_A": round(float(np.median(rmsd0)), 2),
                "rmsd_min_A": round(float(np.min(rmsd0)), 2),
                "rmsd_min_any_rung_A": round(float(np.min(rmsd_all)), 2),
                "q_mean": round(float(np.mean(q0)), 3),
                "q_max": round(float(np.max(q0)), 3),
                "q_nonlocal_mean": round(float(np.mean(q_nl)), 3),
                "q_nonlocal_max": round(float(np.max(q_nl)), 3),
                "unfolded_frac_gt8A": round(float(np.mean(rmsd0 > 8.0)), 3),
            }
        )
    return summary


def main():
    p = argparse.ArgumentParser(description="Run Upside 4 6-system proof-of-concept gate.")
    p.add_argument("--ckpt", required=True, help="Trained checkpoint .pt file")
    p.add_argument("--inputs-dir", default="upside4/gate_inputs", help="Directory containing gate PDBs")
    p.add_argument("--out-json", required=True, help="Path to write JSON gate readout")
    p.add_argument("--evo-pt", default=None, help="Optional .pt dict of evolutionary features keyed by PDB stem/IDR name")
    p.add_argument("--evo-mode", default="none", choices=["none", "bridge", "dual"])
    p.add_argument("--device", default="auto", choices=["auto", "cpu", "mps", "cuda"])
    p.add_argument("--n-steps", type=int, default=2000, help="MD steps per system")
    p.add_argument("--save-every", type=int, default=20)
    p.add_argument("--n-rungs", type=int, default=16)
    p.add_argument("--sigma-power", type=float, default=2.0, help="Initial nonlinear sigma spacing power")
    p.add_argument("--adapt-ladder", action="store_true", help="Adapt interior sigma rungs before production")
    p.add_argument("--dt-fs", type=float, default=3.0)
    p.add_argument("--gamma-inv-fs", type=float, default=0.005)
    p.add_argument("--compile", action="store_true", help="Use torch.compile for fast CUDA MD")
    p.add_argument("--seed", type=int, default=42)
    args = p.parse_args()

    device = pick_device(args.device)
    ff = load_checkpoint(args.ckpt, device)
    if args.compile and device == "cuda":
        ff.compile_for_md(mode="reduce-overhead")
    evo_store = torch.load(args.evo_pt, map_location="cpu", weights_only=False) if args.evo_pt else {}
    K = args.n_rungs
    sig_ladder = nonlinear_sigma_ladder(K, power=args.sigma_power, dtype=torch.float32, device=device)

    def _get_evo(key: str):
        ev = evo_store.get(key)
        if not ev or args.evo_mode == "none":
            return None, None
        es = torch.as_tensor(ev["evo_single"], dtype=torch.float32, device=device) if "evo_single" in ev else None
        ep = torch.as_tensor(ev["evo_pair"], dtype=torch.float32, device=device) if "evo_pair" in ev else None
        return es, ep

    results: dict[str, object] = {
        "device": device, "ckpt": args.ckpt, "n_steps": args.n_steps, "K": K, "evo_mode": args.evo_mode
    }
    print(f"[gate] running speed benchmark on {device}...", flush=True)
    results["speed"] = run_speed_benchmark(ff, device)
    print(f"[gate] speed: {results['speed']}", flush=True)

    # 1. RNase HI (2RN2, 155 res): sigma-HREX vs T-REMD from identical coils + native control
    seq_rn2, ref_rn2 = load_pdb_backbone(os.path.join(args.inputs_dir, "2RN2.pdb"))
    ref_rn2 = ref_rn2.to(device)
    es_rn2, ep_rn2 = _get_evo("2RN2")
    coils_rn2 = make_random_coils(
        K, len(seq_rn2), device, seed=args.seed,
        seq_t=torch.tensor(seq_to_indices(seq_rn2), dtype=torch.long, device=device), phys=ff.phys,
    )
    t_const_300 = torch.full((K,), 300.0, dtype=torch.float32, device=device)
    t_remd_rn2 = torch.linspace(300.0, 460.0, K, dtype=torch.float32, device=device)
    sig_zero = torch.zeros((K,), dtype=torch.float32, device=device)

    kw_run = dict(dt_fs=args.dt_fs, gamma_inv_fs=args.gamma_inv_fs, adapt_ladder=args.adapt_ladder)
    print("[gate] RNase HI coil -> sigma-HREX...", flush=True)
    results["RNaseHI_coil_sigmaHREX"] = run_protein_ladder(
        ff, seq_rn2, coils_rn2, sig_ladder, t_const_300, args.n_steps, args.save_every, device,
        ref_pos=ref_rn2, seed=args.seed, evo_single=es_rn2, evo_pair=ep_rn2, evo_mode=args.evo_mode, **kw_run,
    )
    print("[gate] RNase HI coil -> T-REMD...", flush=True)
    results["RNaseHI_coil_TREMD"] = run_protein_ladder(
        ff, seq_rn2, coils_rn2, sig_zero, t_remd_rn2, args.n_steps, args.save_every, device,
        ref_pos=ref_rn2, seed=args.seed, evo_single=es_rn2, evo_pair=ep_rn2, evo_mode=args.evo_mode,
        dt_fs=args.dt_fs, gamma_inv_fs=args.gamma_inv_fs, adapt_ladder=False,
    )
    print("[gate] RNase HI native -> sigma-HREX...", flush=True)
    results["RNaseHI_native_sigmaHREX"] = run_protein_ladder(
        ff, seq_rn2, ref_rn2.expand(K, -1, -1, -1).clone(), sig_ladder, t_const_300, args.n_steps, args.save_every, device,
        ref_pos=ref_rn2, seed=args.seed, evo_single=es_rn2, evo_pair=ep_rn2, evo_mode=args.evo_mode, **kw_run,
    )

    # 2. EHEE, HEEH, Ub psWT (native start at experimental temperatures)
    for name, pdb_file, evo_key, temp_k in [
        ("EHEE_rd2_0005", "EHEE_rd2_0005.pdb", "EHEE_rd2_0005", 298.0),
        ("HEEH_rd4_0097", "HEEH_rd4_0097.pdb", "HEEH_rd4_0097", 278.0),
        ("Ub_psWT", "1UBQ_psWT.pdb", "1UBQ_psWT", 273.0),
    ]:
        seq_p, ref_p = load_pdb_backbone(os.path.join(args.inputs_dir, pdb_file))
        ref_p = ref_p.to(device)
        es_p, ep_p = _get_evo(evo_key)
        t_vec = torch.full((K,), temp_k, dtype=torch.float32, device=device)
        print(f"[gate] {name} native @ {temp_k} K...", flush=True)
        results[f"{name}_native"] = run_protein_ladder(
            ff, seq_p, ref_p.expand(K, -1, -1, -1).clone(), sig_ladder, t_vec, args.n_steps, args.save_every, device,
            ref_pos=ref_p, seed=args.seed, evo_single=es_p, evo_pair=ep_p, evo_mode=args.evo_mode, **kw_run,
        )
        print(f"[gate] {name} coil @ {temp_k} K...", flush=True)
        coils_p = make_random_coils(
            K, len(seq_p), device, seed=args.seed + 1,
            seq_t=torch.tensor(seq_to_indices(seq_p), dtype=torch.long, device=device), phys=ff.phys,
        )
        results[f"{name}_coil"] = run_protein_ladder(
            ff, seq_p, coils_p, sig_ladder, t_vec, args.n_steps, args.save_every, device,
            ref_pos=ref_p, seed=args.seed + 1, evo_single=es_p, evo_pair=ep_p, evo_mode=args.evo_mode, **kw_run,
        )

    # 3. IDRs: ACTR and A1-LCD at 298 K from coil
    for name, seq_idr in [("ACTR", ACTR_SEQ), ("A1_LCD", A1_LCD_SEQ)]:
        t_vec = torch.full((K,), 298.0, dtype=torch.float32, device=device)
        coils_idr = make_random_coils(
            K, len(seq_idr), device, seed=args.seed + 2,
            seq_t=torch.tensor(seq_to_indices(seq_idr), dtype=torch.long, device=device), phys=ff.phys,
        )
        es_i, ep_i = _get_evo(name)
        print(f"[gate] IDR {name} (L={len(seq_idr)}) @ 298 K...", flush=True)
        r_idr = run_protein_ladder(
            ff, seq_idr, coils_idr, sig_ladder, t_vec, args.n_steps, args.save_every, device,
            ref_pos=None, seed=args.seed + 2, evo_single=es_i, evo_pair=ep_i, evo_mode=args.evo_mode, **kw_run,
        )
        r_idr["exp_rg_A"] = IDR_EXP_RG[name]
        results[f"IDR_{name}"] = r_idr

    os.makedirs(os.path.dirname(os.path.abspath(args.out_json)), exist_ok=True)
    with open(args.out_json, "w") as fh:
        json.dump(results, fh, indent=2)
    print(f"[gate] wrote summary to {args.out_json}", flush=True)
    for k, v in results.items():
        if isinstance(v, dict) and "ke_ratio_mean" in v:
            extra = f" rmsd_med={v['rmsd_median_A']} q={v['q_mean']} unf={v['unfolded_frac_gt8A']}" if "rmsd_median_A" in v else ""
            exp = f" exp_rg={v['exp_rg_A']}" if "exp_rg_A" in v else ""
            print(
                f"  {k:26s}: KE={v['ke_ratio_mean']:.3f} CNmax={v['cn_max_A']:.2f} "
                f"rt={v['round_trips']:3d} acc={v['pair_accept_mean']:.2f} "
                f"Rg={v['rg_rms_A']:.1f}{exp} glob={v['globule_frac']:.2f}{extra}",
                flush=True,
            )


if __name__ == "__main__":
    main()
