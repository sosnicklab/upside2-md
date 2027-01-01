#!/usr/bin/env python
"""Unit test for `upside4/stage_a_report.py` FF-alignment diagnostic."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "py"))
sys.path.insert(0, str(ROOT / "upside4"))

from cg_correction import CGPairCorrectionLayout
from cg_stage_a import CGStageALayout, write_zero_stage_a_h5
from stage_a_report import analyze_correction_tables, format_report

SC_PAIR_H5 = ROOT / "parameters/cg_dm/sidechain_pair.h5"
BB_SC_H5 = ROOT / "parameters/cg_dm/bb_sc.h5"


def test_stage_a_report_classifies_corrections(tmp_path):
    sa0 = write_zero_stage_a_h5(tmp_path / "sa0.h5", SC_PAIR_H5)
    tdir = tmp_path / "final_tables"
    tdir.mkdir()
    pair_l = CGPairCorrectionLayout(SC_PAIR_H5, BB_SC_H5)
    sa_l = CGStageALayout(sa0, train_weights=False)

    # Inject a known nonzero perturbation on ARG-GLU (salt bridge) and check it surfaces #1
    th_p = pair_l.pack()
    th_s = sa_l.pack()
    th_s[:] = 0.05
    pair_l.write(th_p, tdir / "sidechain_pair.h5", tdir / "bb_sc.h5")
    sa_l.write(th_s, tdir / "stage_a.h5")
    with h5py.File(str(tdir / "sidechain_pair.h5"), "r+") as h5:
        res = [x.decode("ascii") for x in h5["residue_order"][:]]
        lp = h5["long/residue_pair"][:]
        i_arg, i_glu = res.index("ARG"), res.index("GLU")
        lo, hi = min(i_arg, i_glu), max(i_arg, i_glu)
        row_idx = int(np.flatnonzero((lp[:, 0] == lo) & (lp[:, 1] == hi))[0])
        h5["long/correction"][row_idx, 5] = 2.5

    rep = analyze_correction_tables(tdir)
    assert rep["top_res_pairs"][0][1] == "ARG-GLU"
    assert rep["top_res_pairs"][0][2] == "salt_bridge"
    assert abs(rep["top_res_pairs"][0][0] - 2.5) < 1e-5
    assert rep["class_summary"]["salt_bridge"]["max_l2"] > 2.4

    # Check report formatter with synthetic history.json
    hist = [dict(
        step=0,
        metrics=dict(mean_e_gap=-1.5, mean_rmsd_free=3.2, ke_range=[0.99, 1.01], max_cn=1.85, bad_solves=0),
        diag=dict(pair=dict(l2_total=2.5), stage_a=dict(l2_total=1.0)),
    )]
    (tmp_path / "history.json").write_text(json.dumps(hist))
    txt = format_report(tmp_path)
    assert "ARG-GLU" in txt and "salt_bridge" in txt
