#!/usr/bin/env python
"""Tests for M3a CG-DM side-chain to backbone (BB-SC) spline tables (`parameters/cg_dm/bb_sc.h5`).

    source .venv/bin/activate && source source.sh && python -m pytest tests/test_cg_bb_sc.py
"""

import math
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest
from scipy.special import logsumexp

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "py"))

from cg_bb_sc_dm import (
    BB_SC_CUTOFF_ANG,
    BB_TYPES,
    N_KNOT_RADIAL_BB,
    N_PARAM_BB,
    N_PRODUCT_BB,
    eval_exact_bb_sc_grid,
    stored_bb_sc_energy,
)
from cg_pair_dm import dry_martini_pair_params, state_models
from upside_units import DRY_MARTINI_TEMPERATURE_K, energy_conversion_kj_per_eup, temperature_up

BB_SC_H5 = ROOT / "parameters/cg_dm/bb_sc.h5"
SC_PAIR_H5 = ROOT / "parameters/cg_dm/sidechain_pair.h5"
FF_DIR = ROOT / "parameters/ff_3.0"


def test_bb_sc_schema_and_alignment():
    assert BB_SC_H5.exists(), f"missing {BB_SC_H5}"
    with h5py.File(BB_SC_H5, "r") as h5, h5py.File(SC_PAIR_H5, "r") as sc:
        bb_order = [x.decode("ascii") for x in h5["bb_type_order"][:]]
        bead_order = [x.decode("ascii") for x in h5["bead_order"][:]]
        sc_bead_order = [x.decode("ascii") for x in sc["bead_order"][:]]
        assert tuple(bb_order) == BB_TYPES
        assert bead_order == sc_bead_order
        assert h5["table"].shape == (len(BB_TYPES), len(bead_order), N_PARAM_BB)
        assert h5["correction"].shape == h5["table"].shape
        assert np.all(h5["correction"][:] == 0.0)
        assert np.all(np.isfinite(h5["table"][:]))
        assert float(h5.attrs["cutoff_ang"]) == pytest.approx(BB_SC_CUTOFF_ANG)
        assert int(h5.attrs["n_knot_radial"]) == N_KNOT_RADIAL_BB
        assert int(h5.attrs["n_product"]) == N_PRODUCT_BB
        assert h5["residue_bb_triplets"].shape == (20, 3)


def test_bb_sc_core_is_positive_and_orientation_free_below_knot():
    with h5py.File(BB_SC_H5, "r") as h5:
        table = h5["table"][:]

    # At r = 0.0, core_envelope = 0, so energy must be strictly orientation-independent and positive everywhere
    r0 = np.zeros(12)
    ct = np.linspace(-1.0, 1.0, 12)
    ph = np.linspace(-np.pi, np.pi, 12, endpoint=False)
    for bi in range(table.shape[0]):
        for si in range(table.shape[1]):
            e = stored_bb_sc_energy(table[bi, si], r0, ct, ph)
            assert e.min() > 5.0, f"non-repulsive core at ({bi}, {si}): {e.min()}"
            assert np.ptp(e) < 1e-12, f"orientation dependence at r=0 for ({bi}, {si}): ptp={np.ptp(e)}"

    # Tangential force bound ~ ptp(E) / r must turn over and vanish as r -> 0 (findings 4.20)
    row = table[3, 0]  # N0-ARG0
    bounds = []
    for r_val in (0.70, 0.35, 0.10, 0.01):
        e = stored_bb_sc_energy(row, np.full(64, r_val), np.linspace(-1.0, 1.0, 64),
                                np.linspace(-np.pi, np.pi, 64, endpoint=False))
        bounds.append(float(np.ptp(e)) / r_val)
    assert bounds[-1] < 0.05 * bounds[0], f"tangential bound failed to vanish at r->0: {bounds}"


def test_bb_sc_vanishes_at_and_beyond_cutoff():
    with h5py.File(BB_SC_H5, "r") as h5:
        table = h5["table"][:]
    r = np.array([BB_SC_CUTOFF_ANG - 1e-6, BB_SC_CUTOFF_ANG, BB_SC_CUTOFF_ANG + 1.0])
    ct = np.array([0.0, 0.5, -0.5])
    ph = np.array([0.0, 1.0, -1.0])
    for bi in range(table.shape[0]):
        for si in (0, 20, 50, 83):
            e = stored_bb_sc_energy(table[bi, si], r, ct, ph)
            assert abs(e[0]) < 1e-5
            assert e[1] == 0.0 and e[2] == 0.0


def test_bb_sc_matches_dry_martini_pmf_on_random_unseen_poses():
    """Independent Monte Carlo PMF check against exact dry MARTINI Boltzmann sum on key pairs."""
    pair_params = dry_martini_pair_params(ROOT / "example/16.MARTINI/dryMARTINI_itp/dry_martini_v2.1.itp")
    states = state_models(FF_DIR, ROOT / "py/martinize.py")
    t_up = temperature_up(FF_DIR, DRY_MARTINI_TEMPERATURE_K)
    e_conv = energy_conversion_kj_per_eup(FF_DIR)
    kbt_kj_mol = t_up * e_conv
    eup_per_kt = t_up

    with h5py.File(BB_SC_H5, "r") as h5:
        bb_order = [x.decode("ascii") for x in h5["bb_type_order"][:]]
        bead_order = [x.decode("ascii") for x in h5["bead_order"][:]]
        table = h5["table"][:]

    r_shells = np.linspace(1.0, 14.5, 28)
    ct_grid = np.linspace(-0.98, 0.98, 17)
    phi_grid = np.linspace(-np.pi, np.pi, 18, endpoint=False) + 0.11

    for bb_type, res, st_idx in [("N0", "TRP", 0), ("P5", "TRP", 0), ("N0", "PHE", 0),
                                 ("Nda", "ARG", 0), ("C5", "ILE", 0), ("P4", "ASP", 0)]:
        st = states[res][st_idx]
        ref_kt = eval_exact_bb_sc_grid(st, bb_type, r_shells, ct_grid, phi_grid, pair_params, kbt_kj_mol)
        rr, cc, pp = np.meshgrid(r_shells, ct_grid, phi_grid, indexing="ij")
        row = table[bb_order.index(bb_type), bead_order.index(f"{res}{st_idx}")]
        mod_kt = stored_bb_sc_energy(row, rr, cc, pp) / eup_per_kt

        w_ref = -logsumexp(-ref_kt, axis=(1, 2)) + math.log(len(ct_grid) * len(phi_grid))
        w_mod = -logsumexp(-mod_kt, axis=(1, 2)) + math.log(len(ct_grid) * len(phi_grid))
        visited = w_ref <= (w_ref.min() + 4.0)
        w_max = float(np.abs(w_mod[visited] - w_ref[visited]).max())
        assert w_max < 1.0, f"{bb_type}-{res}{st_idx} W_max={w_max:.3f} kT"
        assert float((w_mod - w_ref).min()) > -0.5 or w_mod[np.argmin(w_mod - w_ref)] > 2.0


def test_bb_sc_polarity_physics():
    """Physical sanity: hydrophobic side chain (TRP/ILE) prefers paired N0 over unpaired P5 backbone."""
    with h5py.File(BB_SC_H5, "r") as h5:
        bb_order = [x.decode("ascii") for x in h5["bb_type_order"][:]]
        bead_order = [x.decode("ascii") for x in h5["bead_order"][:]]
        table = h5["table"][:]
    r = np.linspace(3.5, 9.0, 25)
    ct = np.linspace(-1.0, 1.0, 15)
    ph = np.linspace(-np.pi, np.pi, 16, endpoint=False)
    rr, cc, pp = np.meshgrid(r, ct, ph, indexing="ij")
    for bead in ("TRP0", "PHE0", "ILE0"):
        e_p5 = stored_bb_sc_energy(table[bb_order.index("P5"), bead_order.index(bead)], rr, cc, pp).min()
        e_n0 = stored_bb_sc_energy(table[bb_order.index("N0"), bead_order.index(bead)], rr, cc, pp).min()
        assert e_n0 < e_p5 - 0.5, f"{bead}: expected N0 ({e_n0:.2f}) much deeper than P5 ({e_p5:.2f})"


def test_bb_sc_engine_equals_stored_table_and_param_deriv(tmp_path):
    """Exact table-vs-engine equality for `cg_bb_sc` (3-atom and 4-atom integrated-O) plus float64 param_deriv."""
    import subprocess as sp
    import tables as tb
    sys.path.insert(0, str(ROOT / "upside4"))
    import upside_engine as ue
    from cg_dm_config import cg_dm_config
    from cg_pair_config import N_PARAM_BB_SINGLE

    pdb = ROOT / "example/01.GettingStarted/pdb/chig.pdb"
    base = str(tmp_path / "chig")
    sp.check_call([sys.executable, str(ROOT / "py/PDB_to_initial_structure.py"), str(pdb), base,
                   "--record-chain-breaks", "--disable-recentering"], stdout=sp.DEVNULL)

    for tag, intgo in (("placed", False), ("intgo", True)):
        cfg = str(tmp_path / f"chig_{tag}.up")
        cg_dm_config(base + ".fasta", cfg, initial_structure=base + ".initial.npy",
                     bb_sc_table=str(BB_SC_H5), integrated_o=intgo)
        with tb.open_file(cfg) as t:
            pos = t.root.input.pos[:, :, 0].astype("f4")
            cgrp = t.root.input.potential.cg_bb_sc
            iparam = cgrp.interaction_param[:].astype("f8")
            t1, seq1 = cgrp.type1[:], cgrp.sequence_id1[:]
            t2, seq2 = cgrp.type2[:], cgrp.sequence_id2[:]

        engine = ue.Upside(cfg)
        engine.energy(pos)
        bb = engine.get_output("cg_bb_bead").astype("f8")
        sc = engine.get_output("placement_fixed_point_vector_vector").astype("f8")
        eng_out = engine.get_output("cg_bb_sc")[:, 0].astype("f8")

        # Independently compute every BB-SC pair from `stored_bb_sc_energy` with Bernstein weights
        ref_out = np.zeros_like(eng_out)
        for j in range(len(bb)):
            h = bb[j, 3]
            w = ((1.0 - h) ** 2, 2.0 * h * (1.0 - h), h ** 2)
            for i in range(len(sc)):
                if abs(int(seq1[j]) - int(seq2[i])) <= 1:
                    continue
                disp = bb[j, :3] - sc[i, :3]
                r = float(np.linalg.norm(disp))
                if r >= BB_SC_CUTOFF_ANG:
                    continue
                u = disp / r
                d_vec, n_vec = sc[i, 3:6], sc[i, 6:9]
                e2 = np.cross(d_vec, n_vec)
                cos_t = float(np.dot(u, d_vec))
                phi = float(math.atan2(float(np.dot(u, e2)), float(np.dot(u, n_vec))))
                block = iparam[t1[j], t2[i]]
                e_pair = 0.0
                for m in range(3):
                    sub = block[m * N_PARAM_BB_SINGLE : (m + 1) * N_PARAM_BB_SINGLE]
                    e_pair += w[m] * float(stored_bb_sc_energy(sub, np.array([r]), np.array([cos_t]), np.array([phi]))[0])
                ref_out[i] += e_pair

        max_abs = float(np.abs(eng_out - ref_out).max())
        rel = max_abs / max(float(np.abs(ref_out).max()), 1.0)
        assert rel < 5e-6, f"{tag}: cg_bb_sc engine vs stored_bb_sc_energy rel={rel:.3e} (max_abs={max_abs:.3e})"

        # Check param_deriv of cg_bb_sc against central FD of the engine's own energy on active slots
        # Use eps = 0.05 so float32 energy roundoff (~1e-5) stays far below 2*eps*dparam
        param0 = engine.get_param((iparam.size,), "cg_bb_sc")
        dparam_ana = engine.get_param_deriv((iparam.size,), "cg_bb_sc")
        live = np.flatnonzero(np.abs(dparam_ana) > 1e-3)
        assert len(live) > 50, f"expected >50 live cg_bb_sc parameter slots, got {len(live)}"
        rng = np.random.default_rng(123)
        sample = rng.choice(live, size=min(40, len(live)), replace=False)
        eps = 5e-2
        errs = []
        for idx in sample:
            p = param0.copy()
            p[idx] = param0[idx] + eps
            engine.set_param(p, "cg_bb_sc")
            ep = engine.energy(pos)
            p[idx] = param0[idx] - eps
            engine.set_param(p, "cg_bb_sc")
            em = engine.energy(pos)
            fd = (ep - em) / (2.0 * eps)
            errs.append(abs(fd - dparam_ana[idx]) / max(abs(dparam_ana[idx]), 1e-2))
        engine.set_param(param0, "cg_bb_sc")
        del engine
        assert float(np.median(errs)) < 2e-3 and max(errs) < 1e-2, (
            f"{tag}: cg_bb_sc param_deriv median={np.median(errs):.3e}, max={max(errs):.3e}"
        )
