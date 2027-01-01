#!/usr/bin/env python
"""Unit tests for M4 experimental dataset preparation & holdout guards (`upside4/prep_m4_targets.py`)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "py"))
sys.path.insert(0, str(ROOT / "upside4"))

from prep_m4_targets import (
    B0_HOLDOUT_SEQS,
    export_dg_csv_targets,
    export_hdx_csv_targets,
    export_ped_idr_targets,
    match_b0_holdout,
)

FF_DIR = ROOT / "parameters/ff_3.0"
PED45_PT = ROOT / "data/idp_ped45.pt"


def test_b0_idr_holdout_guard_catches_alpha_synuclein_and_tau():
    hit_asyn = match_b0_holdout("MDVFMKGLSMAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVG")
    assert hit_asyn is not None and hit_asyn[0] == "alpha_synuclein"
    hit_tau = match_b0_holdout("LQTAPVPMPDLKNVKSKIGSTENLKHQPGGGKVQIINKKLDLSNVQSKCGSKDNIKHVPGGGSVQIVY")
    assert hit_tau is not None and hit_tau[0] == "tau_2N4R"
    assert match_b0_holdout("GSGSKFEVLDRIGYPTWAMQCHNDKFEVLDRIGYPTWAMQCH") is None


def test_hdx_holdout_guard_blocks_peng_and_ferrari_from_training(tmp_path):
    csv_p = tmp_path / "ubq_experiment.csv"
    csv_p.write_text("residue,dG_kcal_mol,source\n3,8.02,I3\n4,7.84,F4\n")

    with pytest.raises(ValueError, match="held-out HDX"):
        export_hdx_csv_targets([csv_p], {"ubq": 76}, tmp_path / "hdx.json", FF_DIR, for_eval_only=False)

    # Eval-only mode succeeds and converts kcal/mol -> E_up via ff_3.0 T_ref_K.dat (4.184 / 2.6756)
    out = export_hdx_csv_targets([csv_p], {"ubq": 76}, tmp_path / "hdx_eval.json", FF_DIR, for_eval_only=True)
    assert out["ubq"]["n_sites"] == 2
    assert out["ubq"]["site_mask"][2] is True and out["ubq"]["site_mask"][0] is False
    assert abs(out["ubq"]["dg_op_exp"][2] - 8.02 * (4.184 / 2.6756)) < 1e-2


def test_dg_csv_export_and_holdout_filter(tmp_path):
    csv_p = tmp_path / "dg.csv"
    csv_p.write_text("domain,dG_kcal_mol,sigma_kcal_mol\ndomA,3.5,0.4\ndomB,2.1,\n")
    out = export_dg_csv_targets(csv_p, tmp_path / "dg.json", FF_DIR, holdout_names=("domB",))
    assert list(out.keys()) == ["domA"]
    assert abs(out["domA"]["dg_exp"] - 3.5 * (4.184 / 2.6756)) < 1e-2


@pytest.mark.skipif(not PED45_PT.exists(), reason="data/idp_ped45.pt not present")
def test_ped45_export_excludes_b0_leaks(tmp_path):
    res = export_ped_idr_targets(PED45_PT, tmp_path / "ped_out", exclude_b0=True)
    assert res["n_kept"] > 20
    # Verify alpha-synuclein (PED00006/PED00024) and tau (PED00017) were caught and excluded!
    excluded_names = {e["name"] for e in res["excluded"]}
    assert "idp_PED00006_e001" in excluded_names
    assert "idp_PED00024_e001" in excluded_names
    assert "idp_PED00017_e001" in excluded_names
    data = json.loads(Path(res["out_json"]).read_text())
    assert len(data) == res["n_kept"]
