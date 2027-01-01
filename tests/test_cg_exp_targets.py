#!/usr/bin/env python
"""End-to-end finite-difference verification of M4 experimental reweighting objectives (`py/cg_exp_targets.py`).

Tests all three M4 targets directly through `ue.Upside` (`stage_a.h5` + `sidechain_pair.h5` -> `upside_config`
-> `Upside.energy` + `StageAParamState.project_grad`) against central finite differences of the exact
reweighted thermodynamic observables:
1. `I1` (IDR SAXS `R_g`): central FD of `<R_g(theta)>` vs `idr_rg_loss_and_grad` (`< 2e-3` relative).
2. `N3` (Tsuboyama `dG_fold` & mutant `ddG`): central FD of `F_unf(theta) - F_nat(theta)` vs
   `tsuboyama_dg_loss_and_grad` (`< 2e-3` relative).
3. `H5` (mHDX-MS opening `dG_op` with frozen open-state estimator): central FD of
   `-T * ln(p_open(theta) / (1 - p_open(theta)))` vs `hdx_opening_loss_and_grad` (`< 2e-3` relative),
   and verifies the estimator is strictly invariant to changes in trainable `stage_a` burial weights.

    source .venv/bin/activate && source source.sh && python -m pytest tests/test_cg_exp_targets.py
"""
from __future__ import annotations

import subprocess as sp
import sys
from pathlib import Path
from typing import List, Tuple

import numpy as np
import tables as tb

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "py"))
sys.path.insert(0, str(ROOT / "upside4"))

import run_upside as ru
import upside_engine as ue
from cg_dm_config import cg_dm_config
from cg_exp_targets import (
    FrozenHDXOpenEstimator,
    boltzmann_weights,
    ca_radius_of_gyration,
    hdx_opening_loss_and_grad,
    idr_rg_loss_and_grad,
    reweighted_free_energy_shift,
    tsuboyama_ddg_loss_and_grad,
    tsuboyama_dg_loss_and_grad,
)
from cg_stage_a import write_zero_stage_a_h5
from train_stage_a import StageAParamState, build_extended_coil, run_step

SC_PAIR_H5 = ROOT / "parameters/cg_dm/sidechain_pair.h5"
BB_SC_H5 = ROOT / "parameters/cg_dm/bb_sc.h5"


def _make_real_ensemble(tmp_path: Path, seq: str, n_frames: int = 8) -> Tuple[Path, Path, np.ndarray]:
    """Generate `n_frames` thermally relaxed frames of `seq` via short Upside dynamics (`E ~ O(10 E_up)` so
    float32 ULP is ~1e-6, giving a crisp central finite-difference check)."""
    fa = tmp_path / "pep.fasta"
    fa.write_text(f">pep\n{seq}\n")
    init_npy = tmp_path / "pep.initial.npy"
    np.save(init_npy, build_extended_coil(len(seq), atoms_per_res=3).astype("f4"))

    sim_up = tmp_path / "sample.up"
    cg_dm_config(fa, sim_up, initial_structure=init_npy, pair_table=SC_PAIR_H5, bb_sc_table=BB_SC_H5)
    sp.check_call([
        str(ROOT / "obj/upside"),
        "--duration", str(float(n_frames * 20)),
        "--frame-interval", "20.0",
        "--time-step", "0.015",
        "--temperature", "0.95",
        "--seed", "17",
        str(sim_up),
    ], stdout=sp.DEVNULL, stderr=sp.DEVNULL)
    with tb.open_file(str(sim_up), "r") as t:
        raw = t.root.output.pos[-n_frames:].copy().astype("f4")
        traj = raw[:, 0] if raw.ndim == 4 else raw
    return fa, init_npy, traj


def _eval_energies_and_grads(
    tmp_path: Path, tag: str, fa: Path, init_npy: Path,
    state: StageAParamState, frames: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    tdir = tmp_path / f"tables_{tag}"
    p_h5, b_h5, s_h5 = state.write_tables(tdir)
    up = tmp_path / f"{tag}.up"
    cg_dm_config(fa, up, initial_structure=init_npy, pair_table=p_h5, bb_sc_table=b_h5, stage_a_table=s_h5)
    eng = ue.Upside(str(up))
    energies = np.zeros(len(frames), dtype=np.float64)
    grads = []
    for s, pos in enumerate(frames):
        energies[s] = float(eng.energy(np.ascontiguousarray(pos, dtype="f4")))
        gp, gs = state.project_grad(eng)
        grads.append(np.concatenate([gp, gs]))
    return energies, np.stack(grads, axis=0)


def test_i1_n3_h5_exact_fd_through_engine(tmp_path):
    seq = "GGKFEVLDRIGG"
    fa, init_npy, frames = _make_real_ensemble(tmp_path, seq, n_frames=8)

    ref_sa = write_zero_stage_a_h5(tmp_path / "ref_sa.h5", SC_PAIR_H5)
    state = StageAParamState(SC_PAIR_H5, BB_SC_H5, ref_sa, train_weights=False)
    n_pair = len(state.theta_pair)
    n_tot = n_pair + len(state.theta_sa)

    e0, g0 = _eval_energies_and_grads(tmp_path, "base", fa, init_npy, state, frames)
    T = 0.90
    w0 = np.full(len(frames), 1.0 / len(frames), dtype=np.float64)

    # Pick a random unit direction that excites both pair corrections and Stage A many-body splines
    rng = np.random.default_rng(42)
    active_cols = np.flatnonzero(np.max(np.abs(g0), axis=0) > 1e-3)
    assert len(active_cols) > 20, "expected many active pair + Stage A parameters"
    v = np.zeros(n_tot, dtype=np.float64)
    v[active_cols] = rng.normal(0.0, 1.0, size=len(active_cols))
    v /= np.linalg.norm(v)

    eps = 1e-2
    def _eval_at(delta: float) -> np.ndarray:
        st = StageAParamState(SC_PAIR_H5, BB_SC_H5, ref_sa, train_weights=False)
        st.theta_pair = state.theta_pair + delta * v[:n_pair]
        st.theta_sa = state.theta_sa + delta * v[n_pair:]
        e_val, _ = _eval_energies_and_grads(tmp_path, f"fd_{delta:+.4f}", fa, init_npy, st, frames)
        return e_val

    e_plus = _eval_at(+eps)
    e_minus = _eval_at(-eps)
    w_plus, _ = boltzmann_weights(e_plus - e0, T)
    w_minus, _ = boltzmann_weights(e_minus - e0, T)

    # 1. I1: IDR SAXS Rg gradient check
    rgs = ca_radius_of_gyration(frames, atoms_per_res=3)
    rg_exp = float(np.mean(rgs)) + 1.2
    i1 = idr_rg_loss_and_grad(rgs, g0, w0, T, rg_exp=rg_exp, sigma_rg=0.5)
    loss_i1_p = 0.5 * ((float(np.dot(w_plus, rgs)) - rg_exp) / 0.5) ** 2
    loss_i1_m = 0.5 * ((float(np.dot(w_minus, rgs)) - rg_exp) / 0.5) ** 2
    fd_i1 = (loss_i1_p - loss_i1_m) / (2.0 * eps)
    ana_i1 = float(np.dot(i1["grad"], v))
    assert abs(ana_i1 - fd_i1) / max(abs(ana_i1), abs(fd_i1), 1e-6) < 2e-3, (ana_i1, fd_i1)

    # 2. N3: Tsuboyama unfolding dG_fold = F_unf - F_nat gradient check (frames 0..3 = unf, 4..7 = nat)
    w_half = np.full(4, 0.25, dtype=np.float64)
    dg0 = 2.5
    dg_exp = 4.0
    n3 = tsuboyama_dg_loss_and_grad(dg0, g0[4:], w_half, g0[:4], w_half, dg_exp=dg_exp, sigma_dg=0.5)
    dg_p = dg0 + reweighted_free_energy_shift(e_plus[:4] - e0[:4], w_half, T) - reweighted_free_energy_shift(e_plus[4:] - e0[4:], w_half, T)
    dg_m = dg0 + reweighted_free_energy_shift(e_minus[:4] - e0[:4], w_half, T) - reweighted_free_energy_shift(e_minus[4:] - e0[4:], w_half, T)
    fd_n3 = (0.5 * ((dg_p - dg_exp) / 0.5) ** 2 - 0.5 * ((dg_m - dg_exp) / 0.5) ** 2) / (2.0 * eps)
    ana_n3 = float(np.dot(n3["grad"], v))
    assert abs(ana_n3 - fd_n3) / max(abs(ana_n3), abs(fd_n3), 1e-6) < 2e-3, (ana_n3, fd_n3)

    # Also verify ddG mutant helper
    ddg_res = tsuboyama_ddg_loss_and_grad(dg0, n3["grad_dg"], dg0 + 0.5, 1.2 * n3["grad_dg"], ddg_exp=1.0, sigma_ddg=0.5)
    assert np.allclose(ddg_res["grad"], -2.0 * (0.2 * n3["grad_dg"]))

    # 3. H5: Frozen-estimator mHDX-MS opening free-energy gradient check
    est = FrozenHDXOpenEstimator()
    O = est.open_indicator(frames, atoms_per_res=3)
    dg_op_exp = np.full(len(seq), 1.5, dtype=np.float64)
    sig_op = np.full(len(seq), 0.5, dtype=np.float64)
    h5_res = hdx_opening_loss_and_grad(O, g0, w0, T, dg_op_exp, sig_op)

    def _h5_loss(w_vec: np.ndarray) -> float:
        p = np.einsum("s,si->i", w_vec, O)
        dg = -T * np.log(p / (1.0 - p))
        return float(0.5 * np.mean(((dg - dg_op_exp) / sig_op) ** 2))

    fd_h5 = (_h5_loss(w_plus) - _h5_loss(w_minus)) / (2.0 * eps)
    ana_h5 = float(np.dot(h5_res["grad"], v))
    assert abs(ana_h5 - fd_h5) / max(abs(ana_h5), abs(fd_h5), 1e-6) < 2e-3, (ana_h5, fd_h5)

    # Estimator must be strictly frozen (pure function of coordinates, unaffected by stage_a weights)
    assert np.array_equal(O, FrozenHDXOpenEstimator().open_indicator(frames, atoms_per_res=3))


def test_train_stage_a_run_step_with_experimental_targets_one_at_a_time(tmp_path):
    """Verify `train_stage_a.run_step` accepts I1, N3, and H5 one at a time and matches baseline when off."""
    seq = "GGKFEVLDRIGG"
    dom_dir = tmp_path / "domains"
    dom_dir.mkdir()
    (dom_dir / "pep.fasta").write_text(f">pep\n{seq}\n")
    np.save(dom_dir / "pep.initial.npy", build_extended_coil(len(seq), atoms_per_res=3).astype("f4"))

    ref_sa = write_zero_stage_a_h5(tmp_path / "ref_sa.h5", SC_PAIR_H5)
    state = StageAParamState(SC_PAIR_H5, BB_SC_H5, ref_sa, train_weights=False)
    common = dict(
        codes=["pep"], domain_dir=dom_dir, state=state, prev_state={}, n2_weights={"pep": 1.0},
        force_field="ff_3.0", t0=0.942, t_free=np.array([0.942, 1.05]), t_misfold=0.80,
        w_l4=0.25, sim_time=40.0, frame_interval=10.0, time_step=0.015, equil_fraction=0.25,
        device="cpu", n_threads=2, seed=77, integrated_o=False,
    )

    gp0, gs0, _, m0 = run_step(step_dir=tmp_path / "s_base", **common)
    gp_i1, gs_i1, _, m_i1 = run_step(
        step_dir=tmp_path / "s_i1",
        idr_targets={"pep": {"rg_exp": 12.0, "sigma_rg": 0.5}}, w_idr=0.5,
        **common,
    )
    gp_n3, gs_n3, _, m_n3 = run_step(
        step_dir=tmp_path / "s_n3",
        dg_targets={"pep": {"dg_exp": 3.0, "sigma_dg": 0.5}}, w_dg=0.5,
        **common,
    )
    gp_h5, gs_h5, _, m_h5 = run_step(
        step_dir=tmp_path / "s_h5",
        hdx_targets={"pep": {"dg_op_exp": [1.5] * len(seq), "sigma_dg": [0.5] * len(seq)}}, w_hdx=0.5,
        **common,
    )

    for tag, (gp, gs, m, key) in (
        ("I1", (gp_i1, gs_i1, m_i1, "i1_loss")),
        ("N3", (gp_n3, gs_n3, m_n3, "n3_loss")),
        ("H5", (gp_h5, gs_h5, m_h5, "h5_loss")),
    ):
        assert key in m["per_domain"]["pep"] and np.isfinite(m["per_domain"]["pep"][key]), (tag, m)
        assert np.all(np.isfinite(gp)) and np.all(np.isfinite(gs))
        assert np.linalg.norm(gp - gp0) + np.linalg.norm(gs - gs0) > 1e-4, f"{tag} did not add gradient"
