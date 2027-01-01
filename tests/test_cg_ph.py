#!/usr/bin/env python
"""Tests for M3c Piece 1: zero-retraining constant-pH titration in CG-DM (`py/cg_ph_dm.py`).

Verifies with ZERO C++/CUDA engine changes:
1. Dynamic constant-pH inside BP (`CYS/CYM`, 3 + 3 = 6 states in one BP node):
   - Isolated `CYS/CYM` reproduces exact Henderson-Hasselbalch `f_deprot(pH) = 1 / (1 + 10^(pKa - pH))`
     across pH 6..11 to `< 1e-4`.
   - Nearby `LYS` (+1) stabilizes deprotonated `CYM` (-1) (higher `f_deprot` / lower `pKa`), while nearby
     `GLU` (-1) destabilizes `CYM` (-1) (lower `f_deprot` / higher `pKa`).
   - `tests/device_v1.py` (host backend) passes with `0 failed` on the dynamic constant-pH config.
2. Static protonation swap (`ASP` vs `ASH`, 6 rotamer states each):
   - Salt-bridge vs like-charge energetic shift `E(ASP) - E(ASH)` has exact physical sign near `LYS` vs `GLU`.

    source .venv/bin/activate && source source.sh && python -m pytest tests/test_cg_ph.py
"""
from __future__ import annotations

import subprocess as sp
import sys
from pathlib import Path
from typing import Tuple

import numpy as np
import tables as tb

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "py"))
sys.path.insert(0, str(ROOT / "upside4"))

import upside_engine as ue
from cg_dm_config import cg_dm_config
from cg_ph_dm import (
    TITRATABLE_SPEC,
    extend_pair_h5_with_titratable_states,
    patch_config_for_dynamic_ph,
    patch_config_for_static_ph,
    read_titration_fractions,
)
from train_stage_a import build_extended_coil

SC_PAIR_H5 = ROOT / "parameters/cg_dm/sidechain_pair.h5"
FF_DIR = ROOT / "parameters/ff_3.0"
MARTINIZE = ROOT / "py/martinize.py"
DRY_FF = ROOT / "example/16.MARTINI/dryMARTINI_itp/dry_martini_v2.1.itp"


def _make_peptide(tmp_path: Path, name: str, seq_1letter: str, pos: np.ndarray) -> Tuple[Path, Path]:
    fasta = tmp_path / f"{name}.fasta"
    fasta.write_text(f">{name}\n{seq_1letter}\n")
    npy = tmp_path / f"{name}.initial.npy"
    np.save(npy, pos.astype("f4"))
    return fasta, npy


def test_dynamic_constant_ph_cys_cym_in_bp_and_device_parity(tmp_path):
    # Extend sidechain_pair.h5 with CYM (3 rotamers -> CYS0..2 + CYM0..2 = 6 states in one BP node)
    ext_h5 = extend_pair_h5_with_titratable_states(
        SC_PAIR_H5, tmp_path / "pair_cym.h5", FF_DIR, MARTINIZE, DRY_FF,
        alt_residues=("CYM",), partner_residues=("CYS", "CYM", "LYS", "GLU"),
    )

    # 1. Isolated titrating CYS in GGCGG: exact Henderson-Hasselbalch across pH 6..11
    pos_iso = build_extended_coil(5, atoms_per_res=3)
    fa_iso, npy_iso = _make_peptide(tmp_path, "ggcgg", "GGCGG", pos_iso)
    base_iso = tmp_path / "ggcgg_base.up"
    cg_dm_config(fa_iso, base_iso, initial_structure=npy_iso, pair_table=SC_PAIR_H5)

    pka_cys = float(TITRATABLE_SPEC["CYM"]["pka"])
    for ph in (6.0, 7.5, 8.3, 9.5, 11.0):
        ph_up = patch_config_for_dynamic_ph(
            base_iso, tmp_path / f"ggcgg_ph{ph}.up", ext_h5, FF_DIR / "sidechain.h5", {2: "CYM"}, ph=ph
        )
        eng = ue.Upside(str(ph_up))
        f_deprot = read_titration_fractions(eng, ph_up, pos_iso, {2: "CYM"})[2]
        expected = 1.0 / (1.0 + 10.0 ** (pka_cys - ph))
        assert abs(f_deprot - expected) < 1e-4, f"pH {ph}: got f_deprot={f_deprot:.6f}, expected {expected:.6f}"

    # 2. Electrostatic pKa shift: place residue 4 (LYS+ or GLU-) facing titrating CYS (res 2)
    #    (CYS beads extend toward -y, -z; rotating res 4 180 deg around x and shifting by (0, -7.5, -2.5)
    #    places the two side-chain beads facing each other across a ~4.8 A salt bridge).
    pos_close = build_extended_coil(7, atoms_per_res=3).reshape(7, 3, 3)
    ref = pos_close[2].copy()
    ctr = ref.mean(axis=0)
    rot180 = np.diag([1.0, -1.0, -1.0]).astype("f4")
    pos_close[4] = (ref - ctr) @ rot180.T + ctr + np.array([0.0, -7.5, -2.5], dtype="f4")
    pos_close[5] = pos_close[4] + np.array([3.8, 0.0, 0.0], dtype="f4")
    pos_close[6] = pos_close[5] + np.array([3.8, 0.0, 0.0], dtype="f4")
    pos_flat = pos_close.reshape(-1, 3)

    f_at_pka = {}
    for tag, seq in (("neutral_gly", "GGCGGGG"), ("pos_lys", "GGCGKGG"), ("neg_glu", "GGCGEGG")):
        fa, npy = _make_peptide(tmp_path, tag, seq, pos_flat)
        b_up = tmp_path / f"{tag}_base.up"
        cg_dm_config(fa, b_up, initial_structure=npy, pair_table=SC_PAIR_H5)
        ph_up = patch_config_for_dynamic_ph(
            b_up, tmp_path / f"{tag}_ph.up", ext_h5, FF_DIR / "sidechain.h5", {2: "CYM"}, ph=pka_cys
        )
        eng = ue.Upside(str(ph_up))
        f_at_pka[tag] = read_titration_fractions(eng, ph_up, pos_flat, {2: "CYM"})[2]

    # Nearby LYS (+) stabilizes CYM (-) -> higher f_deprot; nearby GLU (-) destabilizes CYM (-) -> lower f_deprot
    assert f_at_pka["pos_lys"] > f_at_pka["neutral_gly"] + 0.05, f_at_pka
    assert f_at_pka["neg_glu"] < f_at_pka["neutral_gly"] - 0.05, f_at_pka

    # 3. CPU/device parity on the dynamic constant-pH config (zero C++/CUDA engine changes)
    out = sp.check_output(
        [sys.executable, str(ROOT / "tests/device_v1.py"), str(tmp_path / "pos_lys_ph.up")], text=True
    )
    assert "0 failed" in out, out


def test_static_protonation_swap_asp_ash_and_device_parity(tmp_path):
    """6-rotamer ASP -> ASH static protonation swap works across both short & long tables with zero engine changes."""
    ext_h5 = extend_pair_h5_with_titratable_states(
        SC_PAIR_H5, tmp_path / "pair_ash.h5", FF_DIR, MARTINIZE, DRY_FF,
        alt_residues=("ASH",), partner_residues=("ASP", "ASH", "LYS", "GLU"),
    )

    pos_close = build_extended_coil(7, atoms_per_res=3).reshape(7, 3, 3)
    pos_close[4] = pos_close[2] + np.array([0.0, 5.5, 0.0], dtype="f4")
    pos_close[5] = pos_close[4] + np.array([3.8, 0.0, 0.0], dtype="f4")
    pos_close[6] = pos_close[5] + np.array([3.8, 0.0, 0.0], dtype="f4")
    pos_flat = pos_close.reshape(-1, 3)

    dE_asp_minus_ash = {}
    for tag, seq in (("lys", "GGDGKGG"), ("glu", "GGDGEGG")):
        fa, npy = _make_peptide(tmp_path, f"st_{tag}", seq, pos_flat)
        asp_up = tmp_path / f"st_{tag}_asp.up"
        cg_dm_config(fa, asp_up, initial_structure=npy, pair_table=SC_PAIR_H5)
        ash_up = patch_config_for_static_ph(asp_up, tmp_path / f"st_{tag}_ash.up", ext_h5, {2: "ASH"})
        e_asp = float(ue.Upside(str(asp_up)).energy(pos_flat))
        e_ash = float(ue.Upside(str(ash_up)).energy(pos_flat))
        dE_asp_minus_ash[tag] = e_asp - e_ash

    # Deprotonated ASP (-) is favored near LYS (+) and strongly disfavored near GLU (-)
    assert dE_asp_minus_ash["lys"] < dE_asp_minus_ash["glu"] - 1.5, dE_asp_minus_ash
    assert dE_asp_minus_ash["glu"] > 0.5, dE_asp_minus_ash

    out = sp.check_output(
        [sys.executable, str(ROOT / "tests/device_v1.py"), str(tmp_path / "st_lys_ash.up")], text=True
    )
    assert "0 failed" in out, out
