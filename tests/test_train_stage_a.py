#!/usr/bin/env python
"""Unit & fast end-to-end smoke tests for `upside4/train_stage_a.py` (M3b).

    source .venv/bin/activate && source source.sh && python -m pytest tests/test_train_stage_a.py
"""
from __future__ import annotations

import shutil
import subprocess as sp
import sys
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "py"))
sys.path.insert(0, str(ROOT / "upside4"))

from cg_stage_a import write_zero_stage_a_h5
from train_stage_a import StageAParamState, build_extended_coil, compute_n2_weights

SC_PAIR_H5 = ROOT / "parameters/cg_dm/sidechain_pair.h5"
BB_SC_H5 = ROOT / "parameters/cg_dm/bb_sc.h5"


def test_n2_class_weights_and_extended_coil(tmp_path):
    meta = tmp_path / "meta.csv"
    # 4 helix, 1 beta -> beta should get 4x the weight of each helix, sum = 5.0
    meta.write_text("domain,stratum\nh1,helix\nh2,helix\nh3,helix\nh4,helix\nb1,beta\n")
    w = compute_n2_weights(["h1", "h2", "h3", "h4", "b1"], meta)
    assert np.isclose(sum(w.values()), 5.0)
    assert np.isclose(w["b1"] / w["h1"], 4.0)

    for apr in (3, 4):
        coil = build_extended_coil(12, atoms_per_res=apr)
        assert coil.shape == (12 * apr, 3)
        assert np.all(np.isfinite(coil))
        ca = coil.reshape(12, apr, 3)[:, 1]
        step = np.linalg.norm(ca[1:] - ca[:-1], axis=-1)
        assert np.all((step > 3.5) & (step < 4.2))


def test_train_stage_a_two_step_smoke_and_table_immutability(tmp_path):
    dom = tmp_path / "domains"
    dom.mkdir()
    sp.check_call(
        [sys.executable, str(ROOT / "py/PDB_to_initial_structure.py"),
         str(ROOT / "example/01.GettingStarted/pdb/chig.pdb"), str(dom / "chig"),
         "--record-chain-breaks", "--disable-recentering"],
        stdout=sp.DEVNULL,
    )
    run_dir = tmp_path / "run"
    out = sp.check_output(
        [sys.executable, str(ROOT / "upside4/train_stage_a.py"),
         "--domain-dir", str(dom), "--domains", "chig",
         "--out-dir", str(run_dir),
         "--steps", "2", "--sim-time", "60", "--frame-interval", "10",
         "--n-free", "2", "--w-l4", "0.25",
         "--device", "cpu", "--n-threads", "4"],
        text=True,
    )
    assert "STAGE_A_DONE" in out, out
    # Reference /table datasets in final_tables must stay bitwise identical to shipped reference
    with h5py.File(SC_PAIR_H5, "r") as ref, h5py.File(run_dir / "final_tables/sidechain_pair.h5", "r") as fin:
        for key in ("short/f0b/table", "short/f4b/table", "long/table"):
            assert np.array_equal(ref[key][:], fin[key][:])
        # Corrections must have moved away from exact zero
        norm_corr = (
            float(np.linalg.norm(fin["short/f0b/correction"][:]))
            + float(np.linalg.norm(fin["short/f4b/correction"][:]))
            + float(np.linalg.norm(fin["long/correction"][:]))
        )
        assert norm_corr > 0.0
    with h5py.File(BB_SC_H5, "r") as ref, h5py.File(run_dir / "final_tables/bb_sc.h5", "r") as fin:
        assert np.array_equal(ref["table"][:], fin["table"][:])
        assert float(np.linalg.norm(fin["correction"][:])) > 0.0


def test_adam_step_scales_l2_prior_by_n_domains(tmp_path):
    """Verify exact MAP scaling: a zero-gradient weight decay step scales with `1 / n_domains`."""
    sa0 = write_zero_stage_a_h5(tmp_path / "sa0.h5", SC_PAIR_H5)
    st1 = StageAParamState(SC_PAIR_H5, BB_SC_H5, sa0)
    st12 = StageAParamState(SC_PAIR_H5, BB_SC_H5, sa0)
    # Put an opposing small gradient g = -0.2 at theta = 0.1 with sigma = 0.5, t0 = 1.0:
    # At n_domains = 1: prior pull = +0.4 -> net grad = +0.2 -> theta decreases!
    # At n_domains = 12: prior pull = +0.033 -> net grad = -0.167 -> theta increases (not crushed)!
    st1.theta_pair[0] = 0.1
    st12.theta_pair[0] = 0.1
    gp = np.zeros_like(st1.theta_pair); gp[0] = -0.2
    gs = np.zeros_like(st1.theta_sa)
    st1.adam_step(gp, gs, lr_pair=0.01, lr_sa=0.01, prior_sigma_pair=0.5, prior_sigma_sa=1.0, t0=1.0, n_domains=1)
    st12.adam_step(gp, gs, lr_pair=0.01, lr_sa=0.01, prior_sigma_pair=0.5, prior_sigma_sa=1.0, t0=1.0, n_domains=12)
    assert st1.theta_pair[0] < 0.1, "n_domains=1 prior (+0.4) must outweigh data grad (-0.2)"
    assert st12.theta_pair[0] > 0.1, "n_domains=12 MAP prior (+0.033) must let data grad (-0.2) move theta"
