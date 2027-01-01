#!/usr/bin/env python
"""The integrated carbonyl O against the placed O it replaces (upside3.md 7.5).

    source .venv/bin/activate && source source.sh && python -m pytest tests/test_integrated_o.py

One protein is built twice with the same force field, once with the O placed from N, CA and C at every
evaluation and once with --integrated-o, which carries it as a fourth atom with its own bonded springs.  With
the O rows set to the placed config's own placement the two must then agree in everything that reads the O,
and the springs that hold the O must have their minimum exactly at that placement.
"""

import os
import sys
import subprocess as sp
from pathlib import Path

import numpy as np
import pytest
import tables as tb

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "py"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import run_upside as ru
import integrated_o as io

PDB = ROOT / "example/01.GettingStarted/pdb/chig.pdb"


def build(out_dir, name, **options):
    base = str(Path(out_dir) / name)
    sp.check_call([sys.executable, str(ROOT / "py/PDB_to_initial_structure.py"), str(PDB), base,
                   "--record-chain-breaks", "--disable-recentering"])
    ff = str(ROOT / "parameters/ff_2.1") + "/"
    common = str(ROOT / "parameters/common") + "/"
    ru.upside_config(base + ".fasta", base + ".up", initial_structure=base + ".initial.npy",
                     chain_break_from_file=base + ".chain_breaks",
                     rama_library=common + "rama.dat", rama_sheet_mix_energy=ff + "sheet",
                     reference_state_rama=common + "rama_reference.pkl",
                     hbond_energy=ff + "hbond.h5", rotamer_placement=ff + "sidechain.h5",
                     dynamic_rotamer_1body=True, rotamer_interaction=ff + "sidechain.h5",
                     environment_potential=ff + "environment.h5",
                     bb_environment_potential=ff + "bb_env.dat", **options)
    return base + ".up"


@pytest.fixture(scope="module")
def configs(tmp_path_factory):
    d = tmp_path_factory.mktemp("integrated_o")
    os.environ.setdefault("UPSIDE_HOME", str(ROOT))
    return build(d, "placed"), build(d, "integrated", integrated_o=True), str(d)


def test_layout(configs):
    placed, integrated, _ = configs
    with tb.open_file(placed) as t:
        n_res = len(t.root.input.sequence[:])
        assert t.root.input.pos.shape[0] == 3 * n_res
        assert "atoms_per_residue" not in t.root.input.pos._v_attrs._v_attrnamesuser
        assert "infer_H_O" in t.root.input.potential and "Dihedral_oop" not in t.root.input.potential
    with tb.open_file(integrated) as t:
        assert t.root.input.pos.shape[0] == 4 * n_res
        assert t.root.input.pos._v_attrs.atoms_per_residue == 4
        pot = t.root.input.potential
        assert "infer_H_read_O" in pot and "infer_H_O" not in pot
        assert "Dihedral_oop" in pot and "Spring_oop" in pot
        # the backbone's 3n-1 bonds and 3n-2 angles, plus one C=O bond and two angles for every O
        assert pot.Distance3D.id.shape[0] == 4 * n_res - 1
        assert pot.Angle.id.shape[0] == 5 * n_res - 3
        assert pot.Dihedral_oop.id.shape[0] == n_res - 1


def test_plumbing(configs):
    # every node both configs hold must agree at the matched frame, to float32 rounding
    placed, integrated, _ = configs
    diffs = io.plumbing(placed, integrated)
    assert "infer_H_read_O" in diffs and "protein_hbond" in diffs and "hbond_energy" in diffs
    worst = max(diffs.items(), key=lambda kv: kv[1])
    assert worst[1] < 1e-5, "%s differs by %.3e" % worst


def test_springs_have_their_minimum_at_the_placement(configs):
    # the O's bonded springs pull the O nowhere when it sits where infer_H_O would have placed it
    placed, integrated, work = configs
    _, x4, _ = io.matched_frames(placed, integrated)
    on_o, on_backbone = io.spring_gradient(work, integrated, x4)
    assert on_o < 1e-3 * max(on_backbone, 1.), "|dE/dO| %.3e against %.3e on the backbone" % (on_o, on_backbone)


def test_planarity_is_exactly_pi_at_the_placement(configs):
    import upside_engine as ue
    placed, integrated, _ = configs
    _, x4, _ = io.matched_frames(placed, integrated)
    engine = ue.Upside(integrated)
    engine.energy(x4)
    theta = engine.get_output("Dihedral_oop").ravel()
    del engine
    assert np.abs(np.abs(theta) - np.pi).max() < 1e-5


def test_pivot_moves_legacy_and_integrated_o(configs, tmp_path):
    """PivotSampler must accept both legacy stride-3 [nextN+1, n_atom) and unified [C, n_atom) ranges."""
    import shutil
    upside_bin = str(ROOT / "obj/upside")

    # 1. Legacy pre-built .up file on disk (pivot_range starts at nextN + 1)
    frozen = ROOT / "runs/m16_baseline/fixtures/1ubq.up"
    if frozen.exists():
        legacy_copy = tmp_path / "legacy_1ubq.up"
        shutil.copyfile(frozen, legacy_copy)
        sp.check_call([upside_bin, "--duration", "2", "--frame-interval", "1",
                       "--temperature", "0.8", "--monte-carlo-interval", "0.5",
                       "--seed", "7", str(legacy_copy)],
                      stdout=sp.DEVNULL, stderr=sp.DEVNULL)
        with tb.open_file(str(legacy_copy)) as t:
            assert np.isfinite(t.root.output.pos[:]).all()

    # 2. Integrated-O config with pivot moves: C=O bonds remain intact (O rotates with C)
    _, integrated, _ = configs
    intg_copy = tmp_path / "chig_intgo_pivot.up"
    shutil.copyfile(integrated, intg_copy)
    sp.check_call([upside_bin, "--duration", "5", "--frame-interval", "1",
                   "--temperature", "0.8", "--monte-carlo-interval", "0.5",
                   "--seed", "7", str(intg_copy)],
                  stdout=sp.DEVNULL, stderr=sp.DEVNULL)
    with tb.open_file(str(intg_copy)) as t:
        pos = t.root.output.pos[:, 0]
        assert np.isfinite(pos).all()
        co = np.linalg.norm(pos[:, 3::4] - pos[:, 2::4], axis=-1)
        assert co.min() > 0.7 and co.max() < 1.9, f"sheared C=O bond under pivot moves: {co.min()}..{co.max()}"


def test_advanced_config_stride4(configs, tmp_path):
    """advanced_config.py reads stride 4 from --integrated-o configs without hardcoded 3*i corruption."""
    import shutil
    _, integrated, _ = configs
    copy_path = tmp_path / "chig_adv.up"
    shutil.copyfile(integrated, copy_path)
    sp.check_call([sys.executable, str(ROOT / "py/advanced_config.py"),
                   "--config", str(copy_path), "--restraint-group", "0-4",
                   "--restraint-spring-constant", "2.0"],
                  stdout=sp.DEVNULL)
    with tb.open_file(str(copy_path)) as t:
        pairs = t.root.input.potential.Distance3D_restraint0.id[:]
        # All indices must refer to N/CA/C atoms of residues 0..4 in stride 4: {0,1,2, 4,5,6, ..., 16,17,18}
        assert set(pairs.ravel().tolist()).issubset({4*r + k for r in range(5) for k in range(3)})
        assert np.all(pairs[:, 0] // 4 != pairs[:, 1] // 4)
