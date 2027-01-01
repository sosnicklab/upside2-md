#!/usr/bin/env python
"""M3b: Stage A zero-initialized spline-correction ConDiv trainer on `upside --gpu` (`upside4.md` 3-4).

Trains the additive Hamiltonian

    E_total(x) = E_CG_ref(x) + dE_theta(x)

with `E_CG_ref` (`/table` in `sidechain_pair.h5` and `bb_sc.h5`) held strictly immutable on disk, and
`dE_theta` initialized to exact zero under an L2 prior toward zero:

* radial pair corrections (`short/f0b`, `short/f4b`, `long`, `bb_sc`) via `py/cg_correction.py`
* Stage A many-body splines (`burial` + `D2b` untied weights, `D1` `bb_burial_pairing_spline`,
  `D2` `cg_density_pair`, and `D3` per-type `hbond_energy` offsets) via `py/cg_stage_a.py`

Fixes Upside 4 v1-v3's failure modes:
* Native-restrained basin replica (`1.2 * d0` native CA contact wall, `training/ConDiv.py`)
* Persistent free T-REMD ladder (PCD) with exact Boltzmann reweighting to `T0`
* `L4` persistent coil-collapsed misfold replay replica at `T = 0.80` (thousands of tu on `upside --gpu`)
* `N2` inverse-class-frequency domain weighting from fold-class metadata CSV
* `L5` optional frozen-context crops via `/input/fix_rigid/atom_indices`
* No guards: any non-finite frame or engine failure raises loudly and stops the step.

Usage:
    python upside4/train_stage_a.py \\
        --domain-dir <dir> --domains <d1> <d2> ... \\
        --out-dir <run_dir> [--meta <meta.csv>] \\
        [--steps 10] [--sim-time 4000] [--device gpu]
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import shutil
import subprocess as sp
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import tables as tb

UPSIDE_HOME = Path(os.environ["UPSIDE_HOME"])
sys.path.insert(0, str(UPSIDE_HOME / "py"))
sys.path.insert(0, str(UPSIDE_HOME))

import run_upside as ru                                         # noqa: E402
import upside_engine as ue                                      # noqa: E402
import upside_nodes as un                                       # noqa: E402
from cg_correction import CGPairCorrectionLayout                # noqa: E402
from cg_exp_targets import (                                    # noqa: E402
    FrozenHDXOpenEstimator,
    ca_radius_of_gyration,
    hdx_opening_loss_and_grad,
    idr_rg_loss_and_grad,
    tsuboyama_dg_loss_and_grad,
)
from cg_stage_a import CGStageALayout, write_zero_stage_a_h5    # noqa: E402
from upside4.cg_dm_config import cg_dm_config, cg_dm_temperature_up  # noqa: E402


# ---------------------------------------------------------------------------
# Geometry helpers (extended coil for L4, native contact wall, L5 crops)
# ---------------------------------------------------------------------------
def build_extended_coil(n_res: int, atoms_per_res: int = 3) -> np.ndarray:
    """Deterministic extended beta-like backbone `(n_res * atoms_per_res, 3)` for L4 coil collapse starts."""
    # Standard planar peptide geometry along +x with mild alternating y/z offset (~3.8 A CA-CA)
    pos = np.zeros((n_res, atoms_per_res, 3), dtype=np.float32)
    for i in range(n_res):
        x0 = 3.80 * i
        sign = 1.0 if (i % 2 == 0) else -1.0
        pos[i, 0] = (x0 - 1.20,  0.40 * sign,  0.00)     # N
        pos[i, 1] = (x0,        -0.30 * sign,  0.30)     # CA
        pos[i, 2] = (x0 + 1.25,  0.35 * sign, -0.10)     # C
        if atoms_per_res == 4:
            pos[i, 3] = (x0 + 1.25, 1.59 * sign, -0.10)  # O
    pos -= pos.reshape(-1, 3).mean(axis=0)
    return pos.reshape(-1, 3)


def add_native_basin_restraint(config_path: Path, native_pos: np.ndarray, strength: float,
                               moving: Optional[np.ndarray] = None, atoms_per_res: int = 3) -> None:
    """One-sided upper wall at `1.2 * d0` on native CA contacts (`|i-j| >= 4`, `d0 < 8 A`),
    matching `training/ConDiv.py::add_native_basin_restraint`."""
    ca = native_pos.reshape(-1, atoms_per_res, 3)[:, 1]
    n_res = len(ca)
    if moving is None:
        moving = np.ones(n_res, dtype=bool)
    i, j = np.triu_indices(n_res, 4)
    d = np.linalg.norm(ca[i] - ca[j], axis=-1)
    keep = (d < 8.0) & (moving[i] | moving[j])
    if not np.any(keep):
        return
    pairs = np.stack([atoms_per_res * i[keep] + 1, atoms_per_res * j[keep] + 1], axis=1).astype("i4")
    with tb.open_file(str(config_path), "a") as t:
        dist = un.DistanceCoord(t, "native_basin", "pos", "pos", pairs)
        un.WallSpringPotential(
            t, "native_basin", dist, 0, np.arange(len(pairs), dtype="i4"),
            (1.2 * d[keep]).astype("f4"), np.full(len(pairs), strength, dtype="f4"),
            np.ones(len(pairs), dtype="i4"),
        )


def set_initial_pos(config_path: Path, pos: np.ndarray) -> None:
    with tb.open_file(str(config_path), "a") as t:
        t.root.input.pos[:, :, 0] = pos.astype("f4")


def fix_context(config_path: Path, moving: np.ndarray, atoms_per_res: int = 3) -> None:
    """Write `/input/fix_rigid/atom_indices` for frozen residues outside an L5 crop window."""
    frozen = np.flatnonzero(~moving)
    if len(frozen) == 0:
        return
    atom_idx = np.concatenate([atoms_per_res * frozen + k for k in range(atoms_per_res)])
    atom_idx.sort()
    with tb.open_file(str(config_path), "a") as t:
        grp = t.create_group(t.root.input, "fix_rigid")
        t.create_array(grp, "atom_indices", atom_idx.astype("i4"))


# ---------------------------------------------------------------------------
# N2 class-balance weighting
# ---------------------------------------------------------------------------
def compute_n2_weights(codes: Sequence[str], meta_csv: Optional[Path]) -> Dict[str, float]:
    """Inverse-class-frequency domain weights (`upside3.md` 8.6 N2), normalized to sum to `len(codes)`."""
    if meta_csv is None or not Path(meta_csv).exists():
        return {c: 1.0 for c in codes}
    strata: Dict[str, str] = {}
    with open(meta_csv, "r", newline="") as f:
        for row in csv.DictReader(f):
            strata[row["domain"]] = row.get("stratum", "other")
    counts: Dict[str, int] = {}
    for c in codes:
        s = strata.get(c, "other")
        counts[s] = counts.get(s, 0) + 1
    raw = {c: 1.0 / counts[strata.get(c, "other")] for c in codes}
    scale = len(codes) / sum(raw.values())
    return {c: v * scale for c, v in raw.items()}


# ---------------------------------------------------------------------------
# Joint Stage A Parameter & Adam State
# ---------------------------------------------------------------------------
class StageAParamState:
    """Holds flat zero-init correction parameters for both pair tables and Stage A many-body nodes."""

    def __init__(self, ref_pair_h5: Path, ref_bb_sc_h5: Path, ref_stage_a_h5: Path,
                 train_weights: bool = False):
        self.pair_layout = CGPairCorrectionLayout(ref_pair_h5, ref_bb_sc_h5)
        self.sa_layout = CGStageALayout(ref_stage_a_h5, train_weights=train_weights)
        self.theta_pair = self.pair_layout.pack()
        self.theta_sa = self.sa_layout.pack()

        # Adam moments
        self.m_pair = np.zeros_like(self.theta_pair)
        self.v_pair = np.zeros_like(self.theta_pair)
        self.m_sa = np.zeros_like(self.theta_sa)
        self.v_sa = np.zeros_like(self.theta_sa)
        self.step = 0

    def write_tables(self, out_dir: Path) -> Tuple[Path, Path, Path]:
        out_dir.mkdir(parents=True, exist_ok=True)
        p_h5 = out_dir / "sidechain_pair.h5"
        b_h5 = out_dir / "bb_sc.h5"
        s_h5 = out_dir / "stage_a.h5"
        self.pair_layout.write(self.theta_pair, p_h5, b_h5)
        self.sa_layout.write(self.theta_sa, s_h5)
        return p_h5, b_h5, s_h5

    def project_grad(self, engine) -> Tuple[np.ndarray, np.ndarray]:
        return self.pair_layout.project_engine_grad(engine), self.sa_layout.project_engine_grad(engine)

    def adam_step(self, g_pair: np.ndarray, g_sa: np.ndarray, *,
                  lr_pair: float, lr_sa: float, prior_sigma_pair: float, prior_sigma_sa: float,
                  t0: float, n_domains: int = 1,
                  beta1: float = 0.9, beta2: float = 0.999, eps: float = 1e-8) -> Dict[str, float]:
        """Adam step with exact Bayesian MAP Gaussian L2 prior toward zero:
            grad += (T0 / (n_domains * sigma^2)) * theta
        matching `g_pair = (1/N) sum_d grad L_d(theta)` so the prior strength stays independent of batch size `N`."""
        if n_domains < 1:
            raise ValueError(f"n_domains must be >= 1, got {n_domains}")
        self.step += 1
        gp = g_pair + (t0 / (float(n_domains) * prior_sigma_pair ** 2)) * self.theta_pair
        gs = g_sa + (t0 / (float(n_domains) * prior_sigma_sa ** 2)) * self.theta_sa

        self.m_pair = beta1 * self.m_pair + (1.0 - beta1) * gp
        self.v_pair = beta2 * self.v_pair + (1.0 - beta2) * (gp * gp)
        mp_hat = self.m_pair / (1.0 - beta1 ** self.step)
        vp_hat = self.v_pair / (1.0 - beta2 ** self.step)
        dp = lr_pair * mp_hat / (np.sqrt(vp_hat) + eps)
        self.theta_pair -= dp

        self.m_sa = beta1 * self.m_sa + (1.0 - beta1) * gs
        self.v_sa = beta2 * self.v_sa + (1.0 - beta2) * (gs * gs)
        ms_hat = self.m_sa / (1.0 - beta1 ** self.step)
        vs_hat = self.v_sa / (1.0 - beta2 ** self.step)
        ds = lr_sa * ms_hat / (np.sqrt(vs_hat) + eps)
        self.theta_sa -= ds

        return dict(
            grad_pair_l2=float(np.linalg.norm(g_pair)),
            grad_sa_l2=float(np.linalg.norm(g_sa)),
            step_pair_max=float(np.abs(dp).max()) if len(dp) else 0.0,
            step_sa_max=float(np.abs(ds).max()) if len(ds) else 0.0,
        )

    def diagnostics(self) -> Dict[str, object]:
        return dict(
            step=self.step,
            pair=self.pair_layout.diagnostics(self.theta_pair),
            stage_a=self.sa_layout.diagnostics(self.theta_sa),
        )


# ---------------------------------------------------------------------------
# Batched sampling + NSE/L4 contrast evaluation
# ---------------------------------------------------------------------------
def _ladder_swap_sets(n_ladder: int, ladder_size: int) -> List[str]:
    if ladder_size < 2:
        return []
    sets = []
    for s in ru.swap_table2d(ladder_size, 1):
        pairs = [tuple(int(x) for x in p.split("-")) for p in s.split(",")]
        sets.append(",".join(
            f"{a + k * ladder_size}-{b + k * ladder_size}"
            for k in range(n_ladder) for a, b in pairs
        ))
    return sets


def run_step(
    codes: Sequence[str],
    domain_dir: Path,
    step_dir: Path,
    state: StageAParamState,
    prev_state: Dict[str, Dict[str, np.ndarray]],
    n2_weights: Dict[str, float],
    *,
    force_field: str,
    t0: float,
    t_free: np.ndarray,
    t_misfold: float,
    w_l4: float,
    sim_time: float,
    frame_interval: float,
    time_step: float,
    equil_fraction: float,
    device: str,
    n_threads: int,
    seed: int,
    integrated_o: bool,
    native_restraint_strength: float = 2.0,
    idr_targets: Optional[Dict[str, dict]] = None,
    w_idr: float = 0.0,
    dg_targets: Optional[Dict[str, dict]] = None,
    w_dg: float = 0.0,
    hdx_targets: Optional[Dict[str, dict]] = None,
    w_hdx: float = 0.0,
) -> Tuple[np.ndarray, np.ndarray, Dict[str, Dict[str, np.ndarray]], Dict[str, object]]:
    """Run one batched ConDiv + L4 step over `codes`, returning `(g_pair, g_sa, next_state, metrics)`."""
    step_dir.mkdir(parents=True, exist_ok=True)
    p_h5, b_h5, s_h5 = state.write_tables(step_dir / "tables")

    n_free = len(t_free)
    has_l4 = w_l4 > 0.0
    apr = 4 if integrated_o else 3

    # Build per-domain configs: [0: native-restrained, 1..n_free: free T-REMD, optional last: L4 misfold]
    ladder_configs: List[str] = []
    ladder_temps: List[float] = []
    misfold_configs: List[str] = []
    misfold_temps: List[float] = []
    domain_info: Dict[str, dict] = {}

    for code in codes:
        base = domain_dir / code
        fasta = base.with_suffix(".fasta")
        init_path = base.with_suffix(".initial.npy")
        base_cfg = step_dir / f"{code}.base.up"
        cg_dm_config(
            fasta, base_cfg, initial_structure=init_path, force_field=force_field,
            pair_table=p_h5, bb_sc_table=b_h5, stage_a_table=s_h5, integrated_o=integrated_o,
        )
        with tb.open_file(str(base_cfg)) as h:
            init_pos = h.root.input.pos[:, :, 0].astype("f4")
        n_res = init_pos.shape[0] // apr

        run_cfgs = []
        # 0: native-restrained replica at T0
        c0 = step_dir / f"{code}.run.0.up"
        shutil.copyfile(base_cfg, c0)
        add_native_basin_restraint(c0, init_pos, native_restraint_strength, atoms_per_res=apr)
        run_cfgs.append(c0)
        ladder_configs.append(str(c0))
        ladder_temps.append(t0)

        # 1..n_free: persistent free T-REMD ladder
        prev_free = prev_state.get(code, {}).get("free", None)
        for k in range(n_free):
            ck = step_dir / f"{code}.run.{k + 1}.up"
            shutil.copyfile(base_cfg, ck)
            add_native_basin_restraint(ck, init_pos, 0.0, atoms_per_res=apr)
            if prev_free is not None:
                set_initial_pos(ck, prev_free[k])
            run_cfgs.append(ck)
            ladder_configs.append(str(ck))
            ladder_temps.append(float(t_free[k]))

        # optional L4 coil-collapsed misfold replay replica at T_misfold
        cm = None
        if has_l4:
            cm = step_dir / f"{code}.misfold.up"
            shutil.copyfile(base_cfg, cm)
            # zero-strength wall so every system in a GPU batch carries one identical potential graph
            add_native_basin_restraint(cm, init_pos, 0.0, atoms_per_res=apr)
            prev_m = prev_state.get(code, {}).get("misfold", None)
            if prev_m is not None:
                set_initial_pos(cm, prev_m)
            else:
                set_initial_pos(cm, build_extended_coil(n_res, atoms_per_res=apr))
            misfold_configs.append(str(cm))
            misfold_temps.append(float(t_misfold))

        domain_info[code] = dict(base_cfg=base_cfg, run_cfgs=run_cfgs, misfold_cfg=cm,
                                 init_pos=init_pos, n_res=n_res)

    # Launch batched MD (ladders + L4 misfolds in one single GPU/CPU batch; swaps stay inside each ladder)
    all_configs = ladder_configs + misfold_configs
    all_temps = np.array(ladder_temps + misfold_temps, dtype=np.float64)
    swap_sets = _ladder_swap_sets(len(codes), 1 + n_free)
    extra = ["--gpu"] if device == "gpu" else []
    anneal_start = min(96.0, 0.1 * sim_time)
    anneal_end = min(400.0, 0.3 * sim_time)
    cmd = [
        str(UPSIDE_HOME / "obj/upside"),
        "--duration", f"{sim_time:f}",
        "--frame-interval", f"{frame_interval:f}",
        "--temperature", ",".join(f"{t * 0.05:.6f}" for t in all_temps),
        "--anneal-factor", "20.0",
        "--anneal-start", f"{anneal_start:f}",
        "--anneal-end", f"{anneal_end:f}",
        "--monte-carlo-interval", "5.0",
        "--time-step", f"{time_step:f}",
        "--seed", str(seed),
        "--log-level", "detailed",
    ]
    if swap_sets:
        cmd += ["--replica-interval", "5.0"]
        for ss in swap_sets:
            cmd += ["--swap-set", ss]
    env = os.environ.copy()
    if device == "cpu":
        env["OMP_NUM_THREADS"] = str(n_threads)
    cmd += extra + all_configs

    t_md = time.time()
    log_path = step_dir / "md.log"
    with open(log_path, "w") as lf:
        done = sp.run(cmd, stdout=lf, stderr=sp.STDOUT, env=env)
    wall_md = time.time() - t_md
    if done.returncode != 0:
        raise RuntimeError(f"upside exited {done.returncode}; see {log_path}")

    # Evaluate contrasts under the free Hamiltonian (no guards: fail loudly on any non-finite frame)
    g_pair_tot = np.zeros_like(state.theta_pair)
    g_sa_tot = np.zeros_like(state.theta_sa)
    next_state: Dict[str, Dict[str, np.ndarray]] = {}
    per_domain_metrics: Dict[str, dict] = {}

    for code in codes:
        info = domain_info[code]
        eng = ue.Upside(str(info["base_cfg"]))
        n_res = info["n_res"]
        native_ca = info["init_pos"].reshape(n_res, apr, 3)[:, 1]
        n_trim = min(10, max(0, n_res // 5))

        def _load_traj(path: Path) -> Tuple[np.ndarray, float, float, int]:
            with tb.open_file(str(path)) as h:
                o = h.root.output
                pos = o.pos[:, 0]
                pot = o.potential[:, 0]
                kin = o.kinetic[:, 0]
                temp = o.temperature[:, 0]
                bad = int(o.rotamer_bad_solves_cumulative[-1, 0]) if "rotamer_bad_solves_cumulative" in o else 0
            if not (np.isfinite(pos).all() and np.isfinite(pot).all()):
                raise RuntimeError(f"non-finite trajectory in {path} (NO GUARDS)")
            start = max(1, int(equil_fraction * len(pos)))
            ke = float((kin[start:] / (1.5 * temp[start:])).mean())
            c_n = np.linalg.norm(pos[start:, 2:-apr:apr] - pos[start:, apr::apr], axis=-1)
            return pos[start:].astype("f4"), ke, float(c_n.max()), bad

        # Native-restrained ensemble
        tr_nat, ke_nat, cn_nat, bad_nat = _load_traj(info["run_cfgs"][0])

        # Free replicas (persist final frames; reweight coldest <=3 rungs to T0)
        free_trajs, free_finals, kes, cns, bads = [], [], [ke_nat], [cn_nat], [bad_nat]
        for k in range(n_free):
            trk, kek, cnk, badk = _load_traj(info["run_cfgs"][k + 1])
            free_trajs.append(trk)
            free_finals.append(trk[-1].copy())
            kes.append(kek)
            cns.append(cnk)
            bads.append(badk)

        def _eval_ensemble(
            frames: np.ndarray, weights: Optional[np.ndarray] = None, keep_per_frame: bool = False,
        ) -> Tuple[np.ndarray, np.ndarray, float, Optional[np.ndarray]]:
            gp_acc = np.zeros_like(state.theta_pair)
            gs_acc = np.zeros_like(state.theta_sa)
            energies = np.empty(len(frames), dtype=np.float64)
            per_frame = [] if keep_per_frame else None
            w = np.full(len(frames), 1.0 / len(frames)) if weights is None else weights
            for idx, x in enumerate(frames):
                energies[idx] = float(eng.energy(x))
                gp_i, gs_i = state.project_grad(eng)
                gp_acc += w[idx] * gp_i
                gs_acc += w[idx] * gs_i
                if keep_per_frame:
                    per_frame.append(np.concatenate([gp_i, gs_i]))
            pf_arr = np.stack(per_frame, axis=0) if keep_per_frame else None
            return gp_acc, gs_acc, float(np.dot(w, energies)), pf_arr

        gp_nat, gs_nat, e_nat, _ = _eval_ensemble(tr_nat)

        # Reweight up to 3 coldest free rungs to T0 (exact exp(E*(1/Ti - 1/T0)), shifted by max)
        n_mix = min(3, n_free)
        mix_w = np.array([0.6, 0.3, 0.1][:n_mix], dtype=np.float64)
        mix_w /= mix_w.sum()
        free_frames_cat, free_weights_cat = [], []
        for k in range(n_mix):
            trk = free_trajs[k]
            ek = np.array([float(eng.energy(x)) for x in trk], dtype=np.float64)
            logw = ek * (1.0 / float(t_free[k]) - 1.0 / t0)
            wk = np.exp(logw - logw.max())
            wk = mix_w[k] * wk / wk.sum()
            free_frames_cat.append(trk)
            free_weights_cat.append(wk)
        free_frames_all = np.concatenate(free_frames_cat, axis=0)
        free_weights_all = np.concatenate(free_weights_cat, axis=0)
        need_free_pf = (
            (w_idr > 0.0 and idr_targets is not None and code in idr_targets)
            or (w_hdx > 0.0 and hdx_targets is not None and code in hdx_targets)
        )
        gp_free, gs_free, e_free, free_pf_grads = _eval_ensemble(
            free_frames_all, free_weights_all, keep_per_frame=need_free_pf
        )

        # Optional L4 coil-collapsed misfold replay ensemble
        e_misfold = float("nan")
        rg_misfold = float("nan")
        misfold_final = None
        gp_mis = gs_mis = None
        if has_l4 and info["misfold_cfg"] is not None:
            tr_m, ke_m, cn_m, bad_m = _load_traj(info["misfold_cfg"])
            kes.append(ke_m)
            cns.append(cn_m)
            bads.append(bad_m)
            misfold_final = tr_m[-1].copy()
            gp_mis, gs_mis, e_misfold, _ = _eval_ensemble(tr_m)
            ca_m = tr_m.reshape(len(tr_m), n_res, apr, 3)[:, :, 1]
            rg_misfold = float(np.sqrt(((ca_m - ca_m.mean(1, keepdims=True)) ** 2).sum(-1).mean(-1)).mean())
            gp_neg = (1.0 - w_l4) * gp_free + w_l4 * gp_mis
            gs_neg = (1.0 - w_l4) * gs_free + w_l4 * gs_mis
        else:
            gp_neg, gs_neg = gp_free, gs_free

        w_dom = float(n2_weights[code])
        g_pair_tot += w_dom * (gp_nat - gp_neg)
        g_sa_tot += w_dom * (gs_nat - gs_neg)

        # Optional M4 experimental thermodynamic targets (switchable one at a time per upside3.md 2.2)
        exp_metrics: Dict[str, float] = {}
        n_pair_dim = len(state.theta_pair)
        if w_idr > 0.0 and idr_targets is not None and code in idr_targets:
            t_spec = idr_targets[code]
            rgs_all = ca_radius_of_gyration(free_frames_all, atoms_per_res=apr)
            i1 = idr_rg_loss_and_grad(
                rgs_all, free_pf_grads, free_weights_all, t0,
                rg_exp=float(t_spec["rg_exp"]), sigma_rg=float(t_spec.get("sigma_rg", 0.5)),
            )
            g_pair_tot += float(w_idr) * i1["grad"][:n_pair_dim]
            g_sa_tot += float(w_idr) * i1["grad"][n_pair_dim:]
            exp_metrics["i1_loss"] = float(i1["loss"])
            exp_metrics["i1_rg_mean"] = float(i1["rg_mean"])

        if w_dg > 0.0 and dg_targets is not None and code in dg_targets:
            t_spec = dg_targets[code]
            # Unfolded proxy uses L4 coil ensemble when enabled, else free T-REMD ensemble
            g_unf_vec = np.concatenate([gp_mis, gs_mis]) if gp_mis is not None else np.concatenate([gp_free, gs_free])
            g_nat_vec = np.concatenate([gp_nat, gs_nat])
            dg_calc = float(t_spec["dg_calc"]) if "dg_calc" in t_spec else float((e_misfold if gp_mis is not None else e_free) - e_nat)
            n3 = tsuboyama_dg_loss_and_grad(
                dg_calc, g_nat_vec[None, :], np.array([1.0]), g_unf_vec[None, :], np.array([1.0]),
                dg_exp=float(t_spec["dg_exp"]), sigma_dg=float(t_spec.get("sigma_dg", 0.5)),
            )
            g_pair_tot += float(w_dg) * n3["grad"][:n_pair_dim]
            g_sa_tot += float(w_dg) * n3["grad"][n_pair_dim:]
            exp_metrics["n3_loss"] = float(n3["loss"])
            exp_metrics["n3_dg_calc"] = float(n3["dg_calc"])

        if w_hdx > 0.0 and hdx_targets is not None and code in hdx_targets:
            t_spec = hdx_targets[code]
            O_mat = FrozenHDXOpenEstimator().open_indicator(free_frames_all, atoms_per_res=apr)
            h5 = hdx_opening_loss_and_grad(
                O_mat, free_pf_grads, free_weights_all, t0,
                dg_op_exp=np.asarray(t_spec["dg_op_exp"], dtype=np.float64),
                sigma_dg=np.asarray(t_spec.get("sigma_dg", np.full(O_mat.shape[1], 0.5)), dtype=np.float64),
                site_mask=np.asarray(t_spec["site_mask"], dtype=bool) if "site_mask" in t_spec else None,
            )
            g_pair_tot += float(w_hdx) * h5["grad"][:n_pair_dim]
            g_sa_tot += float(w_hdx) * h5["grad"][n_pair_dim:]
            exp_metrics["h5_loss"] = float(h5["loss"])

        # Physical observables on coldest free replica
        ca_f = free_trajs[0].reshape(len(free_trajs[0]), n_res, apr, 3)[:, :, 1]
        rg_free = float(np.sqrt(((ca_f - ca_f.mean(1, keepdims=True)) ** 2).sum(-1).mean(-1)).mean())
        rg_nat = float(np.sqrt(((native_ca - native_ca.mean(0, keepdims=True)) ** 2).sum(-1).mean()))
        # Kabsch CA-RMSD
        sl = slice(n_trim, n_res - n_trim) if n_res - 2 * n_trim >= 5 else slice(None)
        ref_c = native_ca[sl] - native_ca[sl].mean(0)
        rmsds = []
        for xca in ca_f[:, sl]:
            xc = xca - xca.mean(0)
            u, s, vt = np.linalg.svd(xc.T @ ref_c)
            s[-1] *= np.sign(np.linalg.det(u @ vt))
            rmsds.append(math.sqrt(max(float((xc ** 2).sum() + (ref_c ** 2).sum() - 2.0 * s.sum()), 0.0) / len(ref_c)))

        next_state[code] = dict(free=np.stack(free_finals, axis=0))
        if misfold_final is not None:
            next_state[code]["misfold"] = misfold_final

        per_domain_metrics[code] = dict(
            n2_weight=w_dom,
            e_native=e_nat,
            e_free=e_free,
            e_gap_nat_minus_free=e_nat - e_free,
            e_misfold=e_misfold,
            rmsd_free=float(np.mean(rmsds)),
            rg_free=rg_free,
            rg_native=rg_nat,
            rg_misfold=rg_misfold,
            ke_mean=float(np.mean(kes)),
            cn_max=float(np.max(cns)),
            bad_solves=int(sum(bads)),
            **exp_metrics,
        )

    # Average contrast per domain so lr and prior scale stay independent of batch size
    g_pair_tot /= float(len(codes))
    g_sa_tot /= float(len(codes))
    metrics = dict(
        wall_md_s=wall_md,
        mean_e_gap=float(np.mean([m["e_gap_nat_minus_free"] for m in per_domain_metrics.values()])),
        mean_rmsd_free=float(np.mean([m["rmsd_free"] for m in per_domain_metrics.values()])),
        max_cn=float(max(m["cn_max"] for m in per_domain_metrics.values())),
        ke_range=(float(min(m["ke_mean"] for m in per_domain_metrics.values())),
                  float(max(m["ke_mean"] for m in per_domain_metrics.values()))),
        bad_solves=int(sum(m["bad_solves"] for m in per_domain_metrics.values())),
        per_domain=per_domain_metrics,
    )
    return g_pair_tot, g_sa_tot, next_state, metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--domain-dir", required=True)
    parser.add_argument("--domains", nargs="+", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--meta", default=None, help="optional fold-class CSV for N2 weighting")
    parser.add_argument("--force-field", default="ff_3.0")
    parser.add_argument("--pair-table", default=str(UPSIDE_HOME / "parameters/cg_dm/sidechain_pair.h5"))
    parser.add_argument("--bb-sc-table", default=str(UPSIDE_HOME / "parameters/cg_dm/bb_sc.h5"))
    parser.add_argument("--steps", type=int, default=5)
    parser.add_argument("--sim-time", type=float, default=2000.0)
    parser.add_argument("--frame-interval", type=float, default=20.0)
    parser.add_argument("--time-step", type=float, default=0.009)
    parser.add_argument("--equil-fraction", type=float, default=0.5)
    parser.add_argument("--n-free", type=int, default=4)
    parser.add_argument("--t-high", type=float, default=1.08)
    parser.add_argument("--t-misfold", type=float, default=0.80)
    parser.add_argument("--w-l4", type=float, default=0.25)
    parser.add_argument("--lr-pair", type=float, default=0.01)
    parser.add_argument("--lr-sa", type=float, default=0.02)
    parser.add_argument("--prior-sigma-pair", type=float, default=0.5)
    parser.add_argument("--prior-sigma-sa", type=float, default=1.0)
    parser.add_argument("--train-weights", action="store_true")
    parser.add_argument("--integrated-o", action="store_true")
    parser.add_argument("--device", default="gpu", choices=["cpu", "gpu"])
    parser.add_argument("--n-threads", type=int, default=4)
    parser.add_argument("--seed", type=int, default=100)
    parser.add_argument("--idr-targets", default=None, help="optional JSON of I1 IDR SAXS Rg targets")
    parser.add_argument("--w-idr", type=float, default=0.0)
    parser.add_argument("--dg-targets", default=None, help="optional JSON of N3 Tsuboyama dG_fold targets")
    parser.add_argument("--w-dg", type=float, default=0.0)
    parser.add_argument("--hdx-targets", default=None, help="optional JSON of H5 frozen-estimator HDX targets")
    parser.add_argument("--w-hdx", type=float, default=0.0)
    parser.add_argument("--prune-step-trajs", action="store_true",
                        help="delete step_XXX/*.up trajectories after extracting gradients (keeps tables/ and md.log)")
    args = parser.parse_args()

    idr_targets = json.loads(Path(args.idr_targets).read_text()) if args.idr_targets else None
    dg_targets = json.loads(Path(args.dg_targets).read_text()) if args.dg_targets else None
    hdx_targets = json.loads(Path(args.hdx_targets).read_text()) if args.hdx_targets else None

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    ref_stage_a = write_zero_stage_a_h5(out_dir / "ref_stage_a_zero.h5", args.pair_table)

    t0 = cg_dm_temperature_up(args.force_field)
    t_free = np.linspace(t0, max(args.t_high, t0 + 0.05), args.n_free) if args.n_free > 1 else np.array([t0])
    n2_weights = compute_n2_weights(args.domains, Path(args.meta) if args.meta else None)
    state = StageAParamState(Path(args.pair_table), Path(args.bb_sc_table), ref_stage_a,
                             train_weights=args.train_weights)

    prev_state: Dict[str, Dict[str, np.ndarray]] = {}
    history = []
    for step in range(args.steps):
        g_pair, g_sa, prev_state, metrics = run_step(
            args.domains, Path(args.domain_dir), out_dir / f"step_{step:03d}", state, prev_state,
            n2_weights, force_field=args.force_field, t0=t0, t_free=t_free, t_misfold=args.t_misfold,
            w_l4=args.w_l4, sim_time=args.sim_time, frame_interval=args.frame_interval,
            time_step=args.time_step, equil_fraction=args.equil_fraction, device=args.device,
            n_threads=args.n_threads, seed=args.seed + step, integrated_o=args.integrated_o,
            idr_targets=idr_targets, w_idr=args.w_idr,
            dg_targets=dg_targets, w_dg=args.w_dg,
            hdx_targets=hdx_targets, w_hdx=args.w_hdx,
        )
        opt = state.adam_step(
            g_pair, g_sa, lr_pair=args.lr_pair, lr_sa=args.lr_sa,
            prior_sigma_pair=args.prior_sigma_pair, prior_sigma_sa=args.prior_sigma_sa,
            t0=t0, n_domains=len(args.domains),
        )
        if args.prune_step_trajs:
            for upf in (out_dir / f"step_{step:03d}").glob("*.up"):
                upf.unlink()
        diag = state.diagnostics()
        rec = dict(step=step, metrics=metrics, opt=opt, diag=diag)
        history.append(rec)
        print(
            f"step {step:02d} | md={metrics['wall_md_s']:.1f}s | gap={metrics['mean_e_gap']:+.2f} "
            f"| rmsd={metrics['mean_rmsd_free']:.2f}A | KE={metrics['ke_range'][0]:.3f}-{metrics['ke_range'][1]:.3f} "
            f"| CNmax={metrics['max_cn']:.2f}A | bad={metrics['bad_solves']} "
            f"| ||dV_pair||={diag['pair']['l2_total']:.3f} ||dV_sa||={diag['stage_a']['l2_total']:.3f}",
            flush=True,
        )

    state.write_tables(out_dir / "final_tables")
    (out_dir / "history.json").write_text(json.dumps(history, indent=1))
    print("STAGE_A_DONE", flush=True)


if __name__ == "__main__":
    main()
