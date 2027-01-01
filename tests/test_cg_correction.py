#!/usr/bin/env python
"""Tests for M3b Piece 1: separate `/correction` loading and radial-only trainable mask.

    source .venv/bin/activate && source source.sh && python -m pytest tests/test_cg_correction.py
"""
from __future__ import annotations

import subprocess as sp
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest
import tables as tb

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "py"))
sys.path.insert(0, str(ROOT / "upside4"))

import upside_engine as ue
from cg_correction import CGPairCorrectionLayout
from cg_dm_config import cg_dm_config

SC_PAIR_H5 = ROOT / "parameters/cg_dm/sidechain_pair.h5"
BB_SC_H5 = ROOT / "parameters/cg_dm/bb_sc.h5"


def _prep_chig(tmp_path: Path) -> Path:
    pdb = ROOT / "example/01.GettingStarted/pdb/chig.pdb"
    base = tmp_path / "chig"
    sp.check_call(
        [sys.executable, str(ROOT / "py/PDB_to_initial_structure.py"), str(pdb), str(base),
         "--record-chain-breaks", "--disable-recentering"],
        stdout=sp.DEVNULL,
    )
    return base


def test_zero_correction_roundtrip_and_table_immutability(tmp_path):
    layout = CGPairCorrectionLayout(SC_PAIR_H5, BB_SC_H5)
    theta0 = layout.pack()
    assert theta0.shape == (layout.size,)
    assert np.all(theta0 == 0.0)

    rng = np.random.default_rng(7)
    theta1 = rng.normal(0.0, 0.05, size=layout.size)
    out_pair = tmp_path / "pair.h5"
    out_bb = tmp_path / "bb.h5"
    layout.write(theta1, out_pair, out_bb)

    # /table datasets must be bitwise identical to reference files
    with h5py.File(SC_PAIR_H5, "r") as ref, h5py.File(out_pair, "r") as mod:
        for key in ("short/f0b/table", "short/f4b/table", "long/table"):
            assert np.array_equal(ref[key][:], mod[key][:])
    with h5py.File(BB_SC_H5, "r") as ref, h5py.File(out_bb, "r") as mod:
        assert np.array_equal(ref["table"][:], mod["table"][:])

    # Pack recovers theta1 to float32 precision
    repacked = layout.pack(out_pair, out_bb)
    assert np.allclose(repacked, theta1, atol=1e-6, rtol=1e-5)

    # Homotypic F4b products (2m, 2m+1) remain strictly tied so engine `is_compatible` passes
    base = _prep_chig(tmp_path)
    cfg = tmp_path / "chig_mod.up"
    cg_dm_config(base.with_suffix(".fasta"), cfg, initial_structure=base.with_suffix(".initial.npy"),
                 pair_table=out_pair, bb_sc_table=out_bb)
    with tb.open_file(str(cfg)) as h:
        pos = h.root.input.pos[:, :, 0].astype("f4")
    eng = ue.Upside(str(cfg))
    e = eng.energy(pos)
    assert np.isfinite(e)


def test_projected_correction_grad_matches_central_fd_across_all_groups(tmp_path):
    """Verify `project_engine_grad` matches central FD through `.h5` -> config -> `engine.energy`
    for active slots of short/f0b, short/f4b (heterotypic and homotypic), long, and bb_sc."""
    base = _prep_chig(tmp_path)
    layout = CGPairCorrectionLayout(SC_PAIR_H5, BB_SC_H5)

    cfg0 = tmp_path / "chig0.up"
    cg_dm_config(base.with_suffix(".fasta"), cfg0, initial_structure=base.with_suffix(".initial.npy"),
                 pair_table=SC_PAIR_H5, bb_sc_table=BB_SC_H5)
    with tb.open_file(str(cfg0)) as h:
        pos = h.root.input.pos[:, :, 0].astype("f4")

    eng0 = ue.Upside(str(cfg0))
    eng0.energy(pos)
    grad = layout.project_engine_grad(eng0)
    assert np.all(np.isfinite(grad))

    # Pick top active slots in every group (including homotypic F4b if active in chig: TYR-TYR or PRO-PRO)
    groups = [
        ("short_f0b", layout.slice_f0b),
        ("short_f4b", layout.slice_f4b),
        ("long", layout.slice_long),
        ("bb_sc", layout.slice_bb),
    ]
    rng = np.random.default_rng(11)
    eps = 0.05  # large enough to sit well above float32 total-energy rounding (~1e-4 on E ~ 10)
    for name, sl in groups:
        g_sub = grad[sl]
        active = np.flatnonzero(np.abs(g_sub) > 1e-2)
        assert len(active) > 0, f"no active gradient in group {name} on chignolin"
        pick = active[np.argsort(-np.abs(g_sub[active]))[:3]]
        for local_idx in pick:
            global_idx = sl.start + int(local_idx)
            # Perturb via h5 write -> fresh config -> fresh engine energy
            vals = []
            for sign in (+1.0, -1.0):
                th = layout.zeros()
                th[global_idx] = sign * eps
                p_h5 = tmp_path / f"p_{name}_{local_idx}_{int(sign)}.h5"
                b_h5 = tmp_path / f"b_{name}_{local_idx}_{int(sign)}.h5"
                layout.write(th, p_h5, b_h5)
                cfg = tmp_path / f"c_{name}_{local_idx}_{int(sign)}.up"
                cg_dm_config(base.with_suffix(".fasta"), cfg,
                             initial_structure=base.with_suffix(".initial.npy"),
                             pair_table=p_h5, bb_sc_table=b_h5)
                e = float(ue.Upside(str(cfg)).energy(pos))
                vals.append(e)
            fd = (vals[0] - vals[1]) / (2.0 * eps)
            ana = float(grad[global_idx])
            rel = abs(ana - fd) / max(abs(fd), 1e-6)
            assert rel < 1e-3, f"{name}[{local_idx}]: ana={ana:.6f} vs fd={fd:.6f} (rel={rel:.3e})"

    # Diagnostics sanity
    diag = layout.diagnostics(rng.normal(0.0, 0.1, size=layout.size))
    assert diag["l2_total"] > 0.0 and diag["n_param"] == layout.size
