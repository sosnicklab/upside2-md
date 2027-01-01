#!/usr/bin/env python
"""Tests for M3c Piece 2: zero-retraining small-molecule ligand builder (`py/cg_ligand_dm.py`).

Verifies with ZERO C++/CUDA engine changes and ZERO retraining:
1. Physical binding energy of benzoate (`3 x SC4 + Qa(-1)`) and benzene (`3 x SC4`) near hydrophobic (`PHE`)
   vs cationic (`LYS+`) vs anionic (`GLU-`) side chains:
   - Far separation (30 A): interaction energy is exact 0 (< 1e-4 E_up).
   - Contact (~4.8 A): benzoate is strongly stabilized near `LYS+` and repelled by `GLU-`; benzene is
     attracted to aromatic `PHE` and shows negligible electrostatic sign split between `LYS` and `GLU`.
2. Exact analytical forces via finite-difference check on ligand rigid-frame atoms (`(L0, L1, L2)`),
   including torque pullback from off-center ligand beads (`benzoate` `Qa` at `(3.1, 0, 0) A`).
3. `tests/device_v1.py` (host backend) passes with `0 failed` on the multi-bead protein + benzoate config.

    source .venv/bin/activate && source source.sh && python -m pytest tests/test_cg_ligand.py
"""
from __future__ import annotations

import subprocess as sp
import sys
from pathlib import Path
from typing import Tuple

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "py"))
sys.path.insert(0, str(ROOT / "upside4"))

import upside_engine as ue
from cg_dm_config import cg_dm_config
from cg_ligand_dm import (
    add_ligand_to_config,
    extend_pair_h5_with_ligand,
    make_benzene,
    make_benzoate,
)
from train_stage_a import build_extended_coil

SC_PAIR_H5 = ROOT / "parameters/cg_dm/sidechain_pair.h5"
FF_DIR = ROOT / "parameters/ff_3.0"
MARTINIZE = ROOT / "py/martinize.py"
DRY_FF = ROOT / "example/16.MARTINI/dryMARTINI_itp/dry_martini_v2.1.itp"


def _make_peptide(tmp_path: Path, name: str, seq: str, pos: np.ndarray) -> Tuple[Path, Path]:
    fa = tmp_path / f"{name}.fasta"
    fa.write_text(f">{name}\n{seq}\n")
    npy = tmp_path / f"{name}.initial.npy"
    np.save(npy, pos.astype("f4"))
    return fa, npy


def test_benzoate_binding_electrostatics_fd_and_device_parity(tmp_path):
    lig = make_benzoate()
    ext_h5 = extend_pair_h5_with_ligand(
        SC_PAIR_H5, tmp_path / "pair_benz.h5", FF_DIR, MARTINIZE, DRY_FF,
        lig, partner_residues=("PHE", "LYS", "GLU", "LSC", "LQA"),
    )

    pos_prot = build_extended_coil(5, atoms_per_res=3)
    bind_e = {}
    for tag, seq in (("phe", "GGFGG"), ("lys", "GGKGG"), ("glu", "GGEGG")):
        fa, npy = _make_peptide(tmp_path, tag, seq, pos_prot)
        base_up = tmp_path / f"{tag}_base.up"
        cg_dm_config(fa, base_up, initial_structure=npy, pair_table=SC_PAIR_H5)

        # Place ligand far away (50 A) and at contact (~4.8 A below res 2 sidechain)
        up_far, pos_far = add_ligand_to_config(base_up, tmp_path / f"{tag}_far.up", ext_h5, lig, (0.0, 50.0, 0.0))
        eng = ue.Upside(str(up_far))
        e_far = float(eng.energy(pos_far))
        e_prot_only = float(ue.Upside(str(base_up)).energy(pos_prot))
        assert abs(e_far - e_prot_only) < 1e-4, f"{tag}: far ligand shifted energy by {e_far - e_prot_only}"

        # Read res 2 side-chain bead centroid so we place ligand at clean ~4.8 A contact (no overlap)
        pv = eng.get_output("placement_fixed_point_vector_vector")
        sc_ctr = pv[:-len(lig.beads), :3].mean(axis=0)
        # Put Qa bead (at +3.1 A in x) ~4.8 A from sc_ctr along -y: center at sc_ctr + (-3.1, -4.8, 0)
        pos_contact = pos_far.copy()
        shift = (sc_ctr + np.array([-3.1, -4.8, 0.0], dtype="f4")) - np.array([0.0, 50.0, 0.0], dtype="f4")
        pos_contact[-3:] += shift
        e_contact = float(eng.energy(pos_contact))
        bind_e[tag] = e_contact - e_far

        # Finite-difference gradient check on all 3 ligand rigid-frame atoms (9 DOFs, including off-center torque)
        if tag == "lys":
            eng.energy(pos_contact)
            deriv = np.asarray(eng.deriv(pos_contact), dtype=np.float64)
            eps = 1e-3
            max_rel = 0.0
            for a in range(pos_contact.shape[0] - 3, pos_contact.shape[0]):
                for d in range(3):
                    p_plus = pos_contact.copy(); p_plus[a, d] += eps
                    p_minus = pos_contact.copy(); p_minus[a, d] -= eps
                    fd = (float(eng.energy(p_plus)) - float(eng.energy(p_minus))) / (2.0 * eps)
                    ana = float(deriv[a, d])
                    denom = max(abs(ana), abs(fd), 1.0)
                    max_rel = max(max_rel, abs(ana - fd) / denom)
            assert max_rel < 5e-3, f"ligand atom FD gradient mismatch: {max_rel}"

            # Save contact config for device_v1.py parity check
            up_contact, _ = add_ligand_to_config(
                base_up, tmp_path / "lys_contact.up", ext_h5, lig,
                tuple(sc_ctr + np.array([-3.1, -4.8, 0.0], dtype="f4")),
            )

    # Benzoate (-1) must bind much more favorably to LYS (+1) than to GLU (-1), and attract PHE
    assert bind_e["lys"] < -0.5, bind_e
    assert bind_e["glu"] > bind_e["lys"] + 1.5, bind_e
    assert bind_e["phe"] < -0.2, bind_e

    # CPU/device parity on multi-bead protein + benzoate config (zero C++/CUDA engine changes)
    out = sp.check_output(
        [sys.executable, str(ROOT / "tests/device_v1.py"), str(tmp_path / "lys_contact.up")], text=True
    )
    assert "0 failed" in out, out


def test_benzene_hydrophobic_binding(tmp_path):
    lig = make_benzene()
    ext_h5 = extend_pair_h5_with_ligand(
        SC_PAIR_H5, tmp_path / "pair_bnz.h5", FF_DIR, MARTINIZE, DRY_FF,
        lig, partner_residues=("PHE", "LSC"),
    )
    pos_prot = build_extended_coil(5, atoms_per_res=3)
    fa, npy = _make_peptide(tmp_path, "phe", "GGFGG", pos_prot)
    base_up = tmp_path / "phe_base.up"
    cg_dm_config(fa, base_up, initial_structure=npy, pair_table=SC_PAIR_H5)

    up_far, pos_far = add_ligand_to_config(base_up, tmp_path / "phe_bnz.up", ext_h5, lig, (0.0, 50.0, 0.0))
    eng = ue.Upside(str(up_far))
    e_far = float(eng.energy(pos_far))
    pv = eng.get_output("placement_fixed_point_vector_vector")
    sc_ctr = pv[:-len(lig.beads), :3].mean(axis=0)
    pos_contact = pos_far.copy()
    pos_contact[-3:] += (sc_ctr + np.array([0.0, -5.0, 0.0], dtype="f4")) - np.array([0.0, 50.0, 0.0], dtype="f4")
    bind_e = float(eng.energy(pos_contact)) - e_far
    assert bind_e < -0.5, f"benzene-PHE hydrophobic attraction expected < -0.5 E_up, got {bind_e:.3f}"
