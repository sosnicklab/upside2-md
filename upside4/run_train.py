"""Training driver for Upside 4 Stage 1 (FM + torsional DSM) and Stage 2 (+ replay CD).

Example (local Mac Studio MPS):
    .venv/bin/python -m upside4.run_train \\
        --data-h5 data/mdcath_pilot.h5 \\
        --out-dir runs/pilot_mps \\
        --stage1-steps 1000 --stage2-steps 300
"""
from __future__ import annotations

import argparse
import json
import math
import os
import time
import numpy as np
import torch

from upside4.data import CompactMDCATHDataset, list_dataset_domains
from upside4.model import ModelConfig, Upside4ForceField
from upside4.physics import PhysicsConfig
from upside4.train import (
    ReplayBuffer,
    TrainConfig,
    force_matching_loss,
    torsional_dsm_loss,
    train_step,
)


def pick_device(requested: str) -> str:
    if requested != "auto":
        return requested
    if torch.cuda.is_available():
        return "cuda"
    if torch.backends.mps.is_available():
        return "mps"
    return "cpu"


def evaluate(
    ff: Upside4ForceField,
    ds: CompactMDCATHDataset,
    batch_size: int,
    n_batches: int,
    device: str,
    seed: int = 999,
) -> dict[str, float]:
    """Evaluate validation force RMSE (sigma=0) and torsional DSM loss (unconditional + optional evo)."""
    ff.eval()
    rng = np.random.default_rng(seed)
    fm_vals, dsm_vals, dsm_evo_vals, phys_vals = [], [], [], []
    fm_prob = 0.5 if (ds.fm_indices and ds.static_indices) else None
    for _ in range(n_batches):
        pos, forces, seq, temps, dom_idx = ds.sample_batch(batch_size, rng, device, fm_prob=fm_prob)
        if forces is not None:
            p_phys = pos.detach().requires_grad_(True)
            e_p = ff.phys(p_phys, seq)
            f_p = -torch.autograd.grad(e_p.sum(), p_phys)[0]
            phys_vals.append(float(((f_p - forces) ** 2).mean().item()))
            l_fm = force_matching_loss(ff, pos, forces, seq, temps, create_graph=False)
            fm_vals.append(float(l_fm.detach().item()))
            del l_fm
        l_dsm = torsional_dsm_loss(ff, pos, seq, temps, create_graph=False)
        dsm_vals.append(float(l_dsm.detach().item()))
        del l_dsm
        if ff.ebm.cfg.use_evo:
            es, ep = ds.get_evo(dom_idx, device)
            if es is not None or ep is not None:
                l_dsm_evo = torsional_dsm_loss(
                    ff, pos, seq, temps, evo_single=es, evo_pair=ep, evo_mode="dual", create_graph=False
                )
                dsm_evo_vals.append(float(l_dsm_evo.detach().item()))
                del l_dsm_evo
    out = {
        "val_phys_rmse": math.sqrt(float(np.mean(phys_vals))) if phys_vals else float("nan"),
        "val_force_rmse": math.sqrt(float(np.mean(fm_vals))) if fm_vals else float("nan"),
        "val_dsm": float(np.mean(dsm_vals)),
    }
    if dsm_evo_vals:
        out["val_dsm_evo"] = float(np.mean(dsm_evo_vals))
    return out


def _infer_evo_dims(evo_store: dict | None) -> tuple[int, int]:
    if not evo_store:
        return 64, 32
    for entry in evo_store.values():
        d_s = int(entry["evo_single"].shape[-1]) if "evo_single" in entry else 64
        d_p = int(entry["evo_pair"].shape[-1]) if "evo_pair" in entry else 32
        return d_s, d_p
    return 64, 32


def _stratified_split(ds_path: str, val_frac: float, rng: np.random.Generator) -> tuple[list[str], list[str]]:
    """Split domains stratified by mdcath vs upside456 prefix so validation covers both."""
    all_domains = list_dataset_domains(ds_path)
    groups: dict[str, list[str]] = {}
    for d in all_domains:
        key = (
            "mdcath" if d.startswith("mdcath_")
            else ("u456" if d.startswith("u456_") else ("idp" if d.startswith("idp_") else "other"))
        )
        groups.setdefault(key, []).append(d)
    train_d, val_d = [], []
    for doms in groups.values():
        perm = rng.permutation(len(doms))
        n_val = max(1, int(round(len(doms) * val_frac))) if len(doms) > 1 else 0
        val_d.extend(doms[i] for i in perm[:n_val])
        train_d.extend(doms[i] for i in perm[n_val:])
    if not val_d:
        val_d = train_d[:1]
    if not train_d:
        train_d = list(val_d)
    return sorted(train_d), sorted(val_d)


def main():
    p = argparse.ArgumentParser(description="Train Upside 4 Stage 1 + Stage 2.")
    p.add_argument("--data-h5", required=True, help="Compact CG mdCATH HDF5 or .pt file")
    p.add_argument("--evo-pt", default=None, help="Optional .pt dict of per-domain evolutionary features")
    p.add_argument("--out-dir", required=True, help="Output directory for checkpoints and logs")
    p.add_argument("--device", default="auto", choices=["auto", "cpu", "mps", "cuda"])
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--val-frac", type=float, default=0.1)
    p.add_argument("--d-node", type=int, default=96)
    p.add_argument("--d-edge", type=int, default=48)
    p.add_argument("--n-layers", type=int, default=3)
    p.add_argument("--use-af23", action="store_true", help="Enable AF2 local triangle + local IPA + AF3 AdaLN-Zero")
    p.add_argument("--use-triangle", action="store_true", help="Enable AF2 local triangle multiplicative updates")
    p.add_argument("--use-ipa", action="store_true", help="Enable AF2 local geometric point attention (IPA)")
    p.add_argument("--use-adaln", action="store_true", help="Enable AF3 AdaLN-Zero conditioning")
    p.add_argument("--use-evo", action="store_true", help="Enable CFG dual-mode evolutionary conditioning + sigma*(1-sigma) bridge")
    p.add_argument("--d-evo-single", type=int, default=None, help="Evolutionary single dim (auto-inferred from --evo-pt if set)")
    p.add_argument("--d-evo-pair", type=int, default=None, help="Evolutionary pair dim (auto-inferred from --evo-pt if set)")
    p.add_argument("--p-evo-drop", type=float, default=0.34, help="CFG evolutionary feature dropout probability")
    p.add_argument("--fm-prob", type=float, default=0.45, help="Sampling probability for force-matched domains in mixed datasets")
    p.add_argument("--idp-prob", type=float, default=0.15, help="Sampling probability for IDP ensembles when present")
    p.add_argument("--batch-size", type=int, default=8)
    p.add_argument("--lr", type=float, default=5e-4)
    p.add_argument("--stage1-steps", type=int, default=1000)
    p.add_argument("--stage2-steps", type=int, default=300)
    p.add_argument("--w-dsm", type=float, default=1.0)
    p.add_argument("--w-cd", type=float, default=0.2)
    p.add_argument("--cd-margin", type=float, default=0.35)
    p.add_argument("--dsm-sigma-min", type=float, default=0.05)
    p.add_argument("--dsm-energy-reg", type=float, default=1e-3)
    p.add_argument("--replay-md-steps", type=int, default=30)
    p.add_argument("--log-every", type=int, default=50)
    p.add_argument("--eval-every", type=int, default=200)
    p.add_argument("--resume", default=None, help="Optional checkpoint .pt to resume from")
    args = p.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    device = pick_device(args.device)
    torch.manual_seed(args.seed)
    rng = np.random.default_rng(args.seed)

    train_domains, val_domains = _stratified_split(args.data_h5, args.val_frac, rng)

    evo_store = torch.load(args.evo_pt, map_location="cpu", weights_only=False) if args.evo_pt else {}
    train_ds = CompactMDCATHDataset(args.data_h5, domains=train_domains, evo_pt=evo_store)
    val_ds = CompactMDCATHDataset(args.data_h5, domains=val_domains, evo_pt=evo_store)
    print(
        f"[upside4] device={device}, train_domains={len(train_ds)} "
        f"(fm={len(train_ds.fm_indices)}, static={len(train_ds.static_indices)}, idp={len(train_ds.idp_indices)}), "
        f"val_domains={len(val_ds)}, evo_entries={len(evo_store)}",
        flush=True,
    )

    inf_s, inf_p = _infer_evo_dims(evo_store)
    d_evo_s = args.d_evo_single if args.d_evo_single is not None else inf_s
    d_evo_p = args.d_evo_pair if args.d_evo_pair is not None else inf_p
    mcfg = ModelConfig(
        d_node=args.d_node,
        d_edge=args.d_edge,
        n_layers=args.n_layers,
        use_triangle=args.use_triangle or args.use_af23,
        use_ipa=args.use_ipa or args.use_af23,
        use_adaln=args.use_adaln or args.use_af23,
        use_evo=args.use_evo,
        d_evo_single=d_evo_s,
        d_evo_pair=d_evo_p,
    )
    pcfg = PhysicsConfig()
    ff = Upside4ForceField(mcfg, pcfg).to(device)
    n_params = sum(param.numel() for param in ff.ebm.parameters())
    print(f"[upside4] EBM params={n_params:,}", flush=True)

    if args.resume:
        ckpt = torch.load(args.resume, map_location=device, weights_only=False)
        ff.load_state_dict(ckpt["model_state"])
        print(f"[upside4] resumed weights from {args.resume}", flush=True)

    opt = torch.optim.AdamW(ff.ebm.parameters(), lr=args.lr, weight_decay=1e-5)
    total_steps = args.stage1_steps + args.stage2_steps
    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=max(total_steps, 1), eta_min=args.lr * 0.05)

    meta = {
        "model_cfg": mcfg.__dict__,
        "phys_cfg": pcfg.__dict__,
        "train_domains": train_domains,
        "val_domains": val_domains,
        "args": vars(args),
    }
    with open(os.path.join(args.out_dir, "config.json"), "w") as fh:
        json.dump(meta, fh, indent=2)

    # Baseline evaluation before training
    ev0 = evaluate(ff, val_ds, batch_size=min(args.batch_size, 8), n_batches=min(10, len(val_ds) * 2), device=device)
    print(
        f"[step 0] val_phys_rmse={ev0['val_phys_rmse']:.2f} "
        f"val_force_rmse={ev0['val_force_rmse']:.2f} val_dsm={ev0['val_dsm']:.4f}",
        flush=True,
    )

    def _select_score(ev_dict: dict[str, float]) -> float:
        return ev_dict["val_force_rmse"] if math.isfinite(ev_dict["val_force_rmse"]) else ev_dict["val_dsm"]

    best_val = _select_score(ev0)
    replay = ReplayBuffer(len(train_ds), capacity_per_domain=16)
    t_start = time.perf_counter()
    log_path = os.path.join(args.out_dir, "train_log.jsonl")

    for step in range(1, total_steps + 1):
        in_stage2 = step > args.stage1_steps
        tcfg = TrainConfig(
            lr=args.lr,
            batch_size=args.batch_size,
            w_fm=1.0,
            w_dsm=args.w_dsm,
            w_cd=args.w_cd if in_stage2 else 0.0,
            cd_margin=args.cd_margin,
            dsm_sigma_min=args.dsm_sigma_min,
            dsm_energy_reg=args.dsm_energy_reg,
            p_evo_drop=args.p_evo_drop,
            fm_prob=args.fm_prob,
            idp_prob=args.idp_prob,
            replay_md_steps=args.replay_md_steps,
        )
        m = train_step(ff, opt, train_ds, tcfg, rng, device, replay=replay if in_stage2 else None)
        scheduler.step()

        if step % args.log_every == 0 or step == 1 or step == args.stage1_steps + 1:
            elapsed = time.perf_counter() - t_start
            stage_lbl = "S2" if in_stage2 else "S1"
            fm_str = f"f_rmse={m['force_rmse']:.2f}" if "force_rmse" in m else "f_rmse=n/a"
            cd_str = f" cd={m['loss_cd']:+.3f}" if "loss_cd" in m else ""
            print(
                f"[{stage_lbl} step {step:5d}/{total_steps}] "
                f"{fm_str} dsm={m['loss_dsm']:.4f}{cd_str} "
                f"gnorm={m['grad_norm']:.2f} lr={scheduler.get_last_lr()[0]:.2e} ({elapsed:.1f}s)",
                flush=True,
            )

        if step % args.eval_every == 0 or step == args.stage1_steps or step == total_steps:
            ev = evaluate(ff, val_ds, batch_size=min(args.batch_size, 8), n_batches=min(10, len(val_ds) * 2), device=device)
            rec = {"step": step, "stage": 2 if in_stage2 else 1, **m, **ev}
            with open(log_path, "a") as fh:
                fh.write(json.dumps(rec) + "\n")
            evo_str = f" val_dsm_evo={ev['val_dsm_evo']:.4f}" if "val_dsm_evo" in ev else ""
            print(
                f"  [eval {step:5d}] val_force_rmse={ev['val_force_rmse']:.2f} "
                f"(phys={ev['val_phys_rmse']:.2f}) val_dsm={ev['val_dsm']:.4f}{evo_str}",
                flush=True,
            )
            ckpt_obj = {
                "step": step,
                "model_cfg": mcfg.__dict__,
                "phys_cfg": pcfg.__dict__,
                "model_state": ff.state_dict(),
                "val_metrics": ev,
            }
            torch.save(ckpt_obj, os.path.join(args.out_dir, "latest.pt"))
            score = _select_score(ev)
            if score < best_val:
                best_val = score
                torch.save(ckpt_obj, os.path.join(args.out_dir, "best.pt"))
            if step == args.stage1_steps:
                torch.save(ckpt_obj, os.path.join(args.out_dir, "stage1_final.pt"))

    print(f"[upside4] training complete in {time.perf_counter()-t_start:.1f}s. best_val={best_val:.4f}", flush=True)


if __name__ == "__main__":
    main()
