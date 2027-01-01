#!/usr/bin/env python
"""Tests for M3b Piece 2: Stage A many-body spline nodes (burial+D2b, D1, D2, D3) on CPU and device.

    source .venv/bin/activate && source source.sh && python -m pytest tests/test_cg_stage_a.py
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
from cg_dm_config import cg_dm_config
from cg_stage_a import CGStageALayout, write_zero_stage_a_h5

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


def test_stage_a_zero_init_is_exact_identity_with_nonzero_gradients(tmp_path):
    """At exact zero initialization, Stage A adds 0.0 to energy and forces while every group has nonzero grad."""
    base = _prep_chig(tmp_path)
    sa_h5 = write_zero_stage_a_h5(tmp_path / "stage_a.h5", SC_PAIR_H5)

    for tag, intgo in (("placed", False), ("intgo", True)):
        cfg_ref = tmp_path / f"ref_{tag}.up"
        cfg_sa = tmp_path / f"sa_{tag}.up"
        cg_dm_config(base.with_suffix(".fasta"), cfg_ref, initial_structure=base.with_suffix(".initial.npy"),
                     bb_sc_table=BB_SC_H5, integrated_o=intgo)
        cg_dm_config(base.with_suffix(".fasta"), cfg_sa, initial_structure=base.with_suffix(".initial.npy"),
                     bb_sc_table=BB_SC_H5, stage_a_table=sa_h5, integrated_o=intgo)
        with tb.open_file(str(cfg_ref)) as h:
            pos = h.root.input.pos[:, :, 0].astype("f4")

        e_ref = ue.Upside(str(cfg_ref))
        e_sa = ue.Upside(str(cfg_sa))
        v_ref = float(e_ref.energy(pos))
        v_sa = float(e_sa.energy(pos))
        assert abs(v_sa - v_ref) < 1e-5, f"{tag}: zero-init energy drift {v_sa - v_ref}"

        f_ref = e_ref.get_output("pos")
        f_sa = e_sa.get_output("pos")
        assert np.allclose(f_sa, f_ref, atol=1e-5)

        layout = CGStageALayout(sa_h5, train_weights=False)
        grad = layout.project_engine_grad(e_sa)
        assert np.all(np.isfinite(grad))
        for name, sl in (("burial", layout.slice_burial_coeff),
                         ("d1", layout.slice_d1_coeff),
                         ("d2", layout.slice_d2),
                         ("d3", layout.slice_d3)):
            assert np.linalg.norm(grad[sl]) > 1e-2, f"{tag}: zero-init grad vanished for {name}"


def test_stage_a_nonzero_grad_matches_central_fd_and_device_parity(tmp_path):
    """With nonzero random parameters in every Stage A group (including weights), check:
    1) `project_engine_grad` matches central FD through `.h5 -> config -> engine.energy`,
    2) `tests/device_v1.py` (host backend) passes with 0 failed on both 3-atom and 4-atom integrated-O."""
    base = _prep_chig(tmp_path)
    sa0 = write_zero_stage_a_h5(tmp_path / "sa0.h5", SC_PAIR_H5)
    layout = CGStageALayout(sa0, train_weights=True)

    rng = np.random.default_rng(42)
    theta = rng.normal(0.0, 0.15, size=layout.size)
    sa_nz = tmp_path / "sa_nz.h5"
    layout.write(theta, sa_nz)
    assert np.allclose(layout.pack(sa_nz), theta, atol=1e-6, rtol=1e-5)

    cfg3 = tmp_path / "chig_sa3.up"
    cfg4 = tmp_path / "chig_sa4.up"
    cg_dm_config(base.with_suffix(".fasta"), cfg3, initial_structure=base.with_suffix(".initial.npy"),
                 bb_sc_table=BB_SC_H5, stage_a_table=sa_nz, integrated_o=False)
    cg_dm_config(base.with_suffix(".fasta"), cfg4, initial_structure=base.with_suffix(".initial.npy"),
                 bb_sc_table=BB_SC_H5, stage_a_table=sa_nz, integrated_o=True)

    with tb.open_file(str(cfg3)) as h:
        pos3 = h.root.input.pos[:, :, 0].astype("f4")
    eng = ue.Upside(str(cfg3))
    eng.energy(pos3)
    grad = layout.project_engine_grad(eng)
    assert np.all(np.isfinite(grad))

    eps = 0.02
    for name, sl in (("burial_coeff", layout.slice_burial_coeff),
                     ("burial_weights", layout.slice_burial_weights),
                     ("d1_coeff", layout.slice_d1_coeff),
                     ("d1_weights", layout.slice_d1_weights),
                     ("d2", layout.slice_d2),
                     ("d3", layout.slice_d3)):
        g_sub = grad[sl]
        active = np.flatnonzero(np.abs(g_sub) > 1e-2)
        assert len(active) > 0, f"no active gradient in {name}"
        pick = active[np.argsort(-np.abs(g_sub[active]))[:2]]
        for local_idx in pick:
            gi = sl.start + int(local_idx)
            vals = []
            for sign in (+1.0, -1.0):
                th = theta.copy()
                th[gi] += sign * eps
                h5p = tmp_path / f"h_{name}_{local_idx}_{int(sign)}.h5"
                layout.write(th, h5p)
                cfg = tmp_path / f"c_{name}_{local_idx}_{int(sign)}.up"
                cg_dm_config(base.with_suffix(".fasta"), cfg,
                             initial_structure=base.with_suffix(".initial.npy"),
                             bb_sc_table=BB_SC_H5, stage_a_table=h5p, integrated_o=False)
                vals.append(float(ue.Upside(str(cfg)).energy(pos3)))
            fd = (vals[0] - vals[1]) / (2.0 * eps)
            ana = float(grad[gi])
            rel = abs(ana - fd) / max(abs(fd), 1e-6)
            assert rel < 2e-3, f"{name}[{local_idx}]: ana={ana:.6f} vs fd={fd:.6f} (rel={rel:.3e})"

    # Host-backend device parity on both 3-atom and 4-atom integrated-O nonzero Stage A configs
    out = sp.check_output([sys.executable, str(ROOT / "tests/device_v1.py"), str(cfg3), str(cfg4)], text=True)
    assert "0 failed" in out and out.count("0 failed") == 2, out
