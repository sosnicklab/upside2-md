#!/usr/bin/env python
"""M3c: Zero-retraining constant-pH titration builder for CG-DM (`upside4.md` 3 Pillar 1.3).

Extends any reference `sidechain_pair.h5` (and optional `bb_sc.h5`) with physical dry-MARTINI tables for
titratable protonation states (`ASH`, `GLH`, `HIP`, `LYN`, `CYM`), exercising the M1.6 no-hardcoded-counts
contract with ZERO changes to the C++ or CUDA engine.

Two operating modes:
1. **Static protonation swap (`build_titratable_tables`):** appends new residue/bead types (`ASH`, `GLH`,
   `HIP`, `LYN`, `CYM`) to `sidechain_pair.h5` so any FASTA containing protonated/deprotonated codes runs
   with zero retraining of `dE_theta`.
2. **Dynamic constant-pH inside Belief Propagation (`write_constant_ph_config`):** for 3-rotamer
   titratable residues (`ASP`/`ASH`, `CYS`/`CYM`), packs all `3 + 3 = 6` `(deprotonated + protonated)`
   states into one 6-state BP node in `cg_pair_short` and adds the exact Henderson-Hasselbalch titration
   chemical potential `+(pH - pKa_ref) * ln(10)` to the 1-body `placement_scalar_cg` energy of the
   protonated states (since Upside's BP evaluates `exp(-E_1body)` at unit temperature). Both protonation
   fractions `f_prot(pH)` and electrostatic `pKa` shifts emerge physically from BP with zero engine edits.
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import h5py
import numpy as np
import tables as tb

from cg_pair_config import (
    N_BIT_ROTAMER,
    N_KNOT_COSINE,
    N_KNOT_RADIAL_LONG,
    N_KNOT_RADIAL_SHORT,
    N_PARAM_LONG,
    N_PARAM_SHORT,
    bead_order,
    long_interaction_param,
    short_interaction_param,
    stored_row_width,
)
from cg_pair_dm import dry_martini_pair_params, residue_model, state_models
from upside_units import DRY_MARTINI_TEMPERATURE_K, energy_conversion_kj_per_eup, temperature_up

KNOT_SPACING_ANG = 0.7

# Dry MARTINI v2.1 protonation-state definitions (parent canonical residue, MARTINI bead types, charges,
# aqueous reference pKa, and whether the alternate state is the protonated form relative to the parent).
TITRATABLE_SPEC: Dict[str, Dict[str, object]] = {
    "ASH": dict(parent="ASP", bead_types=["P3"],               charges=[0.0],           pka=3.9, alt_is_protonated=True),
    "GLH": dict(parent="GLU", bead_types=["P1"],               charges=[0.0],           pka=4.1, alt_is_protonated=True),
    "HIP": dict(parent="HIS", bead_types=["SC4", "SP1", "SQd"], charges=[0.0, 0.0, 1.0], pka=6.0, alt_is_protonated=True),
    "LYN": dict(parent="LYS", bead_types=["C3", "P1"],         charges=[0.0, 0.0],      pka=10.5, alt_is_protonated=False),
    "CYM": dict(parent="CYS", bead_types=["Qa"],               charges=[-1.0],          pka=8.3, alt_is_protonated=False),
}


def titration_delta_g_bp(ph: float, pka: float, alt_is_protonated: bool) -> float:
    """Exact Henderson-Hasselbalch 1-body offset `E(alt) - E(parent)` in BP log-probability units (`kT = 1`).

    For protonating (`parent -> alt` adds H+, e.g. `ASP -> ASH` or `HIS -> HIP`):
        P(prot) / P(deprot) = 10^(pKa - pH) = exp(-(pH - pKa) * ln 10)
        => E(prot) - E(deprot) = +(pH - pKa) * ln 10.
    For deprotonating (`parent -> alt` removes H+, e.g. `CYS -> CYM` or `LYS -> LYN`):
        => E(deprot) - E(prot) = -(pH - pKa) * ln 10.
    """
    sign = 1.0 if alt_is_protonated else -1.0
    return sign * (float(ph) - float(pka)) * math.log(10.0)


def titratable_state_models(
    ff_dir: Path,
    martinize_path: Path,
    alt_residues: Sequence[str] = ("ASH", "GLH", "HIP", "LYN", "CYM"),
) -> Dict[str, List[Dict[str, object]]]:
    """Build physical dry-MARTINI state models for titratable residues by inheriting their parent's
    heavy-atom conformer geometry and replacing only the MARTINI bead types and charges."""
    parents = tuple(sorted({str(TITRATABLE_SPEC[r]["parent"]) for r in alt_residues}))
    base_models = state_models(Path(ff_dir), Path(martinize_path), parents)
    out: Dict[str, List[Dict[str, object]]] = {}
    for alt in alt_residues:
        spec = TITRATABLE_SPEC[alt]
        parent = str(spec["parent"])
        btypes = list(spec["bead_types"])
        charges = list(spec["charges"])
        states = []
        for st in base_models[parent]:
            copy_st = dict(st)
            copy_st["residue"] = alt
            copy_st["bead_types"] = btypes
            copy_st["bead_charges"] = charges
            states.append(copy_st)
        out[alt] = states
    return out


def _cardinal_cubic_basis_np(r_ang: np.ndarray, n_knot: int) -> np.ndarray:
    """Pure-NumPy cardinal cubic B-spline design matrix matching `clamped_deBoor` on `[1, n_knot-2]`."""
    x = np.clip(np.asarray(r_ang, dtype=np.float64) / KNOT_SPACING_ANG, 1.0, float(n_knot - 2))
    bin_idx = np.minimum(np.floor(x).astype(np.int64), n_knot - 3)
    t = x - bin_idx
    om = 1.0 - t
    B = np.zeros((len(x), n_knot), dtype=np.float64)
    rows = np.arange(len(x))
    B[rows, bin_idx - 1] = (1.0 / 6.0) * om ** 3
    B[rows, bin_idx]     = (1.0 / 6.0) * (3.0 * t ** 3 - 6.0 * t ** 2 + 4.0)
    B[rows, bin_idx + 1] = (1.0 / 6.0) * (-3.0 * t ** 3 + 3.0 * t ** 2 + 3.0 * t + 1.0)
    B[rows, bin_idx + 2] = (1.0 / 6.0) * t ** 3
    return B


def fit_isotropic_radial_f0b(
    model_a: Dict[str, object],
    model_b: Dict[str, object],
    pair_params: Dict[Tuple[str, str], Dict[str, float]],
    kbt_kj_mol: float,
    eup_per_kt: float,
    n_knot: int,
    subtract_long_row: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Pure-NumPy 1D radial spline fit (`c_iso` only, zero angular products) with exact cutoff zeroing
    (`c[-3:] == 0`) and left-clamping slope continuity (`c[0] == c[2]`).

    If `subtract_long_row` is provided (length `N_PARAM_LONG`), evaluates that long-range isotropic spline at
    each `r` and fits the exact residual `PMF(r) - E_long(r)` so `E_long + E_short == PMF` on `[0.7, r_cut]`.
    """
    from cg_pair_dm import pair_free_energy_kj_mol
    from scipy.spatial.transform import Rotation
    from scipy.special import logsumexp

    r_cut = (n_knot - 2) * KNOT_SPACING_ANG
    r_grid = np.linspace(KNOT_SPACING_ANG, r_cut, 200)
    # 64 quasi-uniform SO(3) orientations give a smooth Boltzmann-averaged isotropic PMF for multi-bead sidechains
    n_rot_avg = 64
    rng = np.random.default_rng(1234)
    rots = Rotation.random(n_rot_avg, random_state=rng).as_matrix()  # (M, 3, 3)
    cg_a = np.asarray(model_a["cg_bead_nm"], dtype=np.float64)
    cg_b = np.asarray(model_b["cg_bead_nm"], dtype=np.float64)
    n_r = len(r_grid)
    rot_all = np.tile(rots, (n_r, 1, 1))
    disp = np.zeros((n_r, n_rot_avg, 3), dtype=np.float64)
    disp[:, :, 0] = r_grid[:, None] * 0.1
    origin_all = (cg_a[None, None, :] + disp - np.einsum("mij,j->mi", rots, cg_b)[None, :, :]).reshape(-1, 3)

    fe_kj = pair_free_energy_kj_mol(model_a, model_b, rot_all, origin_all, pair_params, kbt_kj_mol)
    fe_kt_all = (fe_kj / kbt_kj_mol).reshape(n_r, n_rot_avg)
    fe_kt = -logsumexp(-fe_kt_all, axis=1) + math.log(n_rot_avg)
    fe_kt = np.clip(fe_kt, -50.0, 200.0)
    target_eup = fe_kt * eup_per_kt

    if subtract_long_row is not None:
        B_long = _cardinal_cubic_basis_np(r_grid, N_KNOT_RADIAL_LONG)
        e_long = B_long @ np.asarray(subtract_long_row[:N_KNOT_RADIAL_LONG], dtype=np.float64)
        target_eup = target_eup - e_long

    # Free knots are 1 .. n_knot-4, with c[0] = c[2] (left slope 0) and c[n_knot-3:] = 0 (exact cutoff 0)
    n_free = n_knot - 4
    T = np.zeros((n_knot, n_free), dtype=np.float64)
    T[0, 1] = 1.0
    for j in range(n_free):
        T[1 + j, j] = 1.0
    B = _cardinal_cubic_basis_np(r_grid, n_knot) @ T
    w = np.where(fe_kt < 15.0, 1.0, 0.05)
    Bw = B * w[:, None]
    yw = target_eup * w
    free = np.linalg.solve(Bw.T @ Bw + 1e-6 * np.eye(n_free), Bw.T @ yw)
    c_iso_eup = (T @ free).astype(np.float32)

    width = 2 * n_knot + 2 * N_KNOT_COSINE
    row = np.zeros(width, dtype=np.float32)
    row[:n_knot] = c_iso_eup
    return row


def _fit_short_radial_delta_from_long(delta_long_c_iso: np.ndarray) -> np.ndarray:
    """Project a long-range `c_iso` difference (`27` knots) onto the `12`-knot short radial basis with
    exact zeroing at the short cutoff (`c[9:12] = 0`) and left slope continuity (`c[0] = c[2]`)."""
    r_cut = (N_KNOT_RADIAL_SHORT - 2) * KNOT_SPACING_ANG
    r_grid = np.linspace(KNOT_SPACING_ANG, r_cut, 160)
    val = _cardinal_cubic_basis_np(r_grid, N_KNOT_RADIAL_LONG) @ np.asarray(delta_long_c_iso, dtype=np.float64)
    n_free = N_KNOT_RADIAL_SHORT - 4
    T = np.zeros((N_KNOT_RADIAL_SHORT, n_free), dtype=np.float64)
    T[0, 1] = 1.0
    for j in range(n_free):
        T[1 + j, j] = 1.0
    B = _cardinal_cubic_basis_np(r_grid, N_KNOT_RADIAL_SHORT) @ T
    free = np.linalg.solve(B.T @ B + 1e-6 * np.eye(n_free), B.T @ val)
    return (T @ free).astype(np.float32)


def extend_pair_h5_with_titratable_states(
    base_pair_h5: Path,
    out_pair_h5: Path,
    ff_dir: Path,
    martinize_path: Path,
    dry_ff_path: Path,
    alt_residues: Sequence[str] = ("ASH",),
    partner_residues: Optional[Sequence[str]] = None,
    seed: int = 2027,
) -> Path:
    """Append titratable residue types (`alt_residues`) to a copy of `base_pair_h5` without modifying any
    existing canonical pair table.  Fits F0b short and long tables for all new `(alt, partner)` pairs."""
    base_pair_h5 = Path(base_pair_h5)
    out_pair_h5 = Path(out_pair_h5)
    out_pair_h5.parent.mkdir(parents=True, exist_ok=True)

    pair_params = dry_martini_pair_params(Path(dry_ff_path))
    t_up = temperature_up(Path(ff_dir), DRY_MARTINI_TEMPERATURE_K)
    e_conv = energy_conversion_kj_per_eup(Path(ff_dir))
    kbt_kj_mol = t_up * e_conv
    eup_per_kt = t_up

    with h5py.File(base_pair_h5, "r") as h5:
        base_beads = [x.decode("ascii") for x in h5["bead_order"][:]]
        base_residues = [x.decode("ascii") for x in h5["residue_order"][:]]
        base_offset = h5["bead_offset_ang"][:]
        base_long_pairs = h5["long/residue_pair"][:]
        base_long_table = h5["long/table"][:]
        base_long_corr = h5["long/correction"][:]
        base_f0b_pairs = h5["short/f0b/bead_pair"][:]
        base_f0b_table = h5["short/f0b/table"][:]
        base_f0b_corr = h5["short/f0b/correction"][:]
        base_f4b_pairs = h5["short/f4b/bead_pair"][:]
        base_f4b_table = h5["short/f4b/table"][:]
        base_f4b_corr = h5["short/f4b/correction"][:]

    all_canonical = state_models(Path(ff_dir), Path(martinize_path), tuple(base_residues))
    alt_models = titratable_state_models(Path(ff_dir), Path(martinize_path), alt_residues)
    all_models = dict(all_canonical)
    all_models.update(alt_models)

    new_residues = list(base_residues) + [r for r in alt_residues if r not in base_residues]
    new_beads = list(base_beads)
    for alt in alt_residues:
        for s in range(len(alt_models[alt])):
            name = f"{alt}{s}"
            if name not in new_beads:
                new_beads.append(name)

    res_to_idx = {r: i for i, r in enumerate(new_residues)}
    bead_to_idx = {b: i for i, b in enumerate(new_beads)}
    merged_all = {r: residue_model(all_models[r]) for r in new_residues}
    new_offsets = np.vstack([
        base_offset,
        np.array([merged_all[r]["cg_bead_nm"] * 10.0 for r in alt_residues if r not in base_residues], dtype=np.float32),
    ])

    # Fit new long & short tables for every pair involving an alt residue
    active_partners = set(partner_residues) if partner_residues is not None else set(new_residues)
    add_long_pairs, add_long_rows = [], []
    add_f0b_pairs, add_f0b_rows = [], []

    for alt in alt_residues:
        ia = res_to_idx[alt]
        for other in new_residues:
            ib = res_to_idx[other]
            if other in alt_residues and ib < ia:
                continue
            lo, hi = (ia, ib) if ia <= ib else (ib, ia)
            res_lo, res_hi = new_residues[lo], new_residues[hi]

            # Long table
            if res_lo in active_partners or res_hi in active_partners:
                lrow = fit_isotropic_radial_f0b(
                    merged_all[res_lo], merged_all[res_hi], pair_params, kbt_kj_mol, eup_per_kt, N_KNOT_RADIAL_LONG
                )
            else:
                lrow = np.zeros(N_PARAM_LONG, dtype=np.float32)
            add_long_pairs.append((lo, hi))
            add_long_rows.append(lrow)

            # Short tables: subtract long table at short range so total = long + short matches dry MARTINI
            for sa, st_a in enumerate(all_models[res_lo]):
                ba = bead_to_idx[f"{res_lo}{sa}"]
                for sb, st_b in enumerate(all_models[res_hi]):
                    bb = bead_to_idx[f"{res_hi}{sb}"]
                    if res_lo == res_hi and bb < ba:
                        continue
                    blo, bhi = (ba, bb) if ba <= bb else (bb, ba)
                    if res_lo in active_partners or res_hi in active_partners:
                        s_tot = fit_isotropic_radial_f0b(
                            st_a, st_b, pair_params, kbt_kj_mol, eup_per_kt, N_KNOT_RADIAL_SHORT,
                            subtract_long_row=lrow,
                        )
                    else:
                        s_tot = np.zeros(stored_row_width(1), dtype=np.float32)
                    add_f0b_pairs.append((blo, bhi))
                    add_f0b_rows.append(s_tot)

    with h5py.File(out_pair_h5, "w") as h5:
        h5.create_dataset("residue_order", data=np.array([r.encode("ascii") for r in new_residues]))
        h5.create_dataset("bead_order", data=np.array([b.encode("ascii") for b in new_beads]))
        h5.create_dataset("bead_offset_ang", data=new_offsets.astype(np.float32))

        gl = h5.create_group("long")
        all_lp = np.vstack([base_long_pairs, np.array(add_long_pairs, dtype=np.int32)])
        all_lt = np.vstack([base_long_table, np.array(add_long_rows, dtype=np.float32)])
        all_lc = np.vstack([base_long_corr, np.zeros((len(add_long_rows), N_PARAM_LONG), dtype=np.float32)])
        gl.create_dataset("residue_pair", data=all_lp)
        gl.create_dataset("table", data=all_lt)
        gl.create_dataset("correction", data=all_lc)

        gs = h5.create_group("short")
        g0 = gs.create_group("f0b")
        all_0p = np.vstack([base_f0b_pairs, np.array(add_f0b_pairs, dtype=np.int32)])
        all_0t = np.vstack([base_f0b_table, np.array(add_f0b_rows, dtype=np.float32)])
        all_0c = np.vstack([base_f0b_corr, np.zeros((len(add_f0b_rows), stored_row_width(1)), dtype=np.float32)])
        g0.create_dataset("bead_pair", data=all_0p)
        g0.create_dataset("table", data=all_0t)
        g0.create_dataset("correction", data=all_0c)

        g4 = gs.create_group("f4b")
        g4.create_dataset("bead_pair", data=base_f4b_pairs)
        g4.create_dataset("table", data=base_f4b_table)
        g4.create_dataset("correction", data=base_f4b_corr)

    return out_pair_h5


def patch_config_for_dynamic_ph(
    base_up_path: Path,
    out_up_path: Path,
    extended_pair_h5: Path,
    sidechain_lib: Path,
    titrating_sites: Dict[int, str],
    ph: float,
) -> Path:
    """Upgrade a standard CG-DM `.up` config into a dynamic constant-pH `.up` config with ZERO C++/CUDA changes.

    For each residue index `r -> alt_name` in `titrating_sites` (e.g. `{2: "ASH"}` on an ASP residue, or
    `{4: "CYM"}` on a CYS residue), expands that residue's 3-rotamer BP node into a 6-state BP node holding
    `[parent0, parent1, parent2, alt0, alt1, alt2]`, with the exact Henderson-Hasselbalch 1-body offset
    `titration_delta_g_bp(ph, pka, alt_is_protonated)` added to the 3 alternate states' `placement_scalar_cg`.
    """
    import shutil
    shutil.copyfile(base_up_path, out_up_path)

    beads, _ = bead_order(extended_pair_h5)
    bead_to_idx = {b: i for i, b in enumerate(beads)}
    short_param = short_interaction_param(extended_pair_h5).copy()
    long_param = long_interaction_param(extended_pair_h5)

    # Extend placement_data and 1-body maps for alt beads (inheriting parent's geometry and Dunbrack prior)
    with h5py.File(extended_pair_h5, "r") as h5:
        ext_residues = [x.decode("ascii") for x in h5["residue_order"][:]]
        ext_offsets = h5["bead_offset_ang"][:]
    res_to_idx = {r: i for i, r in enumerate(ext_residues)}

    # Because cg_pair_long is outside BP and evaluates E_long(parent, partner) for all 6 states of a
    # titrating residue, fold the short-range part of E_long(alt, partner) - E_long(parent, partner)
    # into short_param[alt_s, partner_t] so E_long(parent, partner) + E_short_bp(alt_s, partner_t)
    # reproduces the full dry-MARTINI interaction E_DM(alt_s, partner_t) inside r < 7.0 A.
    active_alts = sorted(set(titrating_sites.values()))
    for alt in active_alts:
        parent = str(TITRATABLE_SPEC[alt]["parent"])
        ia_alt = res_to_idx[alt]
        ia_par = res_to_idx[parent]
        alt_bead_ids = [i for i, b in enumerate(beads) if b[:3] == alt]
        for other in ext_residues:
            ib = res_to_idx[other]
            delta_long = long_param[ia_alt, ib, :N_KNOT_RADIAL_LONG] - long_param[ia_par, ib, :N_KNOT_RADIAL_LONG]
            if not np.any(delta_long):
                continue
            delta_short = _fit_short_radial_delta_from_long(delta_long)
            other_bead_ids = [i for i, b in enumerate(beads) if b[:3] == other]
            for ba in alt_bead_ids:
                for bb in other_bead_ids:
                    short_param[ba, bb, :N_KNOT_RADIAL_SHORT] += delta_short
                    if ba != bb:
                        short_param[bb, ba, :N_KNOT_RADIAL_SHORT] += delta_short

    with tb.open_file(str(out_up_path), "r+") as t:
        pot = t.root.input.potential
        seq_bytes = t.root.input.sequence[:]
        fasta = [x.decode("ascii") for x in seq_bytes]

        # Old placement_data & 1-body maps (canonical 84 beads)
        p_vec = pot.placement_fixed_point_vector_vector
        old_place = p_vec.placement_data[:]
        p_one = pot.placement_scalar_cg
        old_onebody = p_one.placement_data[:]
        n_base_beads = old_place.shape[0]
        n_ext_beads = len(beads)

        new_place = np.zeros((n_ext_beads, 9), dtype="f4")
        new_place[:n_base_beads] = old_place
        new_onebody = np.zeros((n_ext_beads,) + old_onebody.shape[1:], dtype="f4")
        new_onebody[:n_base_beads] = old_onebody

        # Fill alt bead placements and 1-body prior + exact Henderson-Hasselbalch chemical potential
        for idx in range(n_base_beads, n_ext_beads):
            bname = beads[idx]
            alt, st = bname[:3], int(bname[3:])
            spec = TITRATABLE_SPEC[alt]
            parent_idx = bead_to_idx[f"{spec['parent']}{st}"]
            new_place[idx] = old_place[parent_idx]
            dg = titration_delta_g_bp(ph, float(spec["pka"]), bool(spec["alt_is_protonated"]))
            new_onebody[idx] = old_onebody[parent_idx] + np.float32(dg)

        # Rebuild short elements: titrating 3-rotamer residues get 6 states (3 parent + 3 alt)
        n_state_base: Dict[str, int] = {}
        for b in beads:
            n_state_base[b[:3]] = max(n_state_base.get(b[:3], 0), int(b[3:]) + 1)

        count_by_n_rot: Dict[int, int] = {}
        b_type, b_id, b_res = [], [], []
        for r_idx, r_name in enumerate(fasta):
            if r_name not in n_state_base:
                continue
            if r_idx in titrating_sites:
                alt = titrating_sites[r_idx]
                spec = TITRATABLE_SPEC[alt]
                if r_name != spec["parent"]:
                    raise ValueError(f"residue {r_idx} is {r_name}, expected parent {spec['parent']} for {alt}")
                n_p = n_state_base[r_name]
                n_a = n_state_base[alt]
                n_rot = n_p + n_a
                if n_rot not in (1, 3, 6):
                    raise ValueError(f"dynamic BP constant-pH needs combined n_rot in (1,3,6), got {n_rot}")
                state_beads = [f"{r_name}{s}" for s in range(n_p)] + [f"{alt}{s}" for s in range(n_a)]
            else:
                n_rot = n_state_base[r_name]
                state_beads = [f"{r_name}{s}" for s in range(n_rot)]

            base = (count_by_n_rot.get(n_rot, 0) << N_BIT_ROTAMER) + n_rot
            count_by_n_rot[n_rot] = count_by_n_rot.get(n_rot, 0) + 1
            for state_k, bname in enumerate(state_beads):
                b_type.append(bead_to_idx[bname])
                b_id.append(state_k + (base << N_BIT_ROTAMER))
                b_res.append(r_idx)

        b_type_arr = np.array(b_type, dtype="i4")
        b_id_arr = np.array(b_id, dtype="i4")
        b_res_arr = np.array(b_res, dtype="i4")

        # Replace arrays in placement_fixed_point_vector_vector, placement_scalar_cg, cg_pair_short, cg_pair_long
        def _replace(grp, name, arr):
            t.remove_node(grp, name)
            t.create_array(grp, name, arr)

        _replace(p_vec, "affine_residue", b_res_arr)
        _replace(p_vec, "layer_index", b_type_arr)
        _replace(p_vec, "placement_data", new_place)

        _replace(p_one, "affine_residue", b_res_arr)
        _replace(p_one, "rama_residue", b_res_arr)
        _replace(p_one, "layer_index", b_type_arr)
        _replace(p_one, "placement_data", new_onebody)

        pg = pot.cg_pair_short.pair_interaction
        _replace(pg, "interaction_param", short_param)
        _replace(pg, "index", np.arange(len(b_type_arr), dtype="i4"))
        _replace(pg, "type", b_type_arr)
        _replace(pg, "id", b_id_arr)
        _replace(pg, "sequence_id", b_res_arr)

        # Update cg_pair_long interaction_param so residue types remain consistent
        lpg = pot.cg_pair_long.pair_interaction
        _replace(lpg, "interaction_param", long_param)

    return out_up_path


def patch_config_for_static_ph(
    base_up_path: Path,
    out_up_path: Path,
    extended_pair_h5: Path,
    static_swaps: Dict[int, str],
) -> Path:
    """Replace specified residue indices with alternate protonation states (`ASH`, `GLH`, `HIP`, `LYN`, `CYM`)
    in BOTH `cg_pair_short` and `cg_pair_long` with ZERO C++/CUDA changes and ZERO retraining of `dE_theta`."""
    import shutil
    shutil.copyfile(base_up_path, out_up_path)

    beads, _ = bead_order(extended_pair_h5)
    bead_to_idx = {b: i for i, b in enumerate(beads)}
    short_param = short_interaction_param(extended_pair_h5)
    long_param = long_interaction_param(extended_pair_h5)

    with h5py.File(extended_pair_h5, "r") as h5:
        ext_residues = [x.decode("ascii") for x in h5["residue_order"][:]]
        ext_offsets = h5["bead_offset_ang"][:]
    res_to_idx = {r: i for i, r in enumerate(ext_residues)}

    with tb.open_file(str(out_up_path), "r+") as t:
        pot = t.root.input.potential
        fasta = [x.decode("ascii") for x in t.root.input.sequence[:]]

        p_vec = pot.placement_fixed_point_vector_vector
        old_place = p_vec.placement_data[:]
        p_one = pot.placement_scalar_cg
        old_onebody = p_one.placement_data[:]
        n_base_beads = old_place.shape[0]
        n_ext_beads = len(beads)

        new_place = np.zeros((n_ext_beads, 9), dtype="f4")
        new_place[:n_base_beads] = old_place
        new_onebody = np.zeros((n_ext_beads,) + old_onebody.shape[1:], dtype="f4")
        new_onebody[:n_base_beads] = old_onebody
        for idx in range(n_base_beads, n_ext_beads):
            bname = beads[idx]
            alt, st = bname[:3], int(bname[3:])
            parent_idx = bead_to_idx[f"{TITRATABLE_SPEC[alt]['parent']}{st}"]
            new_place[idx] = old_place[parent_idx]
            new_onebody[idx] = old_onebody[parent_idx]

        # Replace bead types on swapped residues in short placement + cg_pair_short
        pg = pot.cg_pair_short.pair_interaction
        b_type = pg.type[:].copy()
        b_res = pg.sequence_id[:]
        for k, (r_idx, bt) in enumerate(zip(b_res, b_type)):
            r_int = int(r_idx)
            if r_int in static_swaps:
                alt = static_swaps[r_int]
                spec = TITRATABLE_SPEC[alt]
                if fasta[r_int] != spec["parent"]:
                    raise ValueError(f"residue {r_int} is {fasta[r_int]}, expected {spec['parent']} for {alt}")
                st = int(beads[int(bt)][3:])
                b_type[k] = bead_to_idx[f"{alt}{st}"]

        # Replace residue types & long bead placements in cg_pair_long
        p_long = pot.placement_fixed_point_vector_only_cg
        old_lp = p_long.placement_data[:]
        new_lp = np.zeros((len(ext_residues), 6), dtype="f4")
        new_lp[: old_lp.shape[0]] = old_lp
        for idx in range(old_lp.shape[0], len(ext_residues)):
            alt = ext_residues[idx]
            p_idx = res_to_idx[str(TITRATABLE_SPEC[alt]["parent"])]
            new_lp[idx] = old_lp[p_idx]
            new_lp[idx, :3] = ext_offsets[idx]

        lpg = pot.cg_pair_long.pair_interaction
        l_type = lpg.type[:].copy()
        l_res = lpg.sequence_id[:]
        for k, r_idx in enumerate(l_res):
            r_int = int(r_idx)
            if r_int in static_swaps:
                l_type[k] = res_to_idx[static_swaps[r_int]]

        def _replace(grp, name, arr):
            t.remove_node(grp, name)
            t.create_array(grp, name, arr)

        _replace(p_vec, "layer_index", b_type)
        _replace(p_vec, "placement_data", new_place)
        _replace(p_one, "layer_index", b_type)
        _replace(p_one, "placement_data", new_onebody)
        _replace(pg, "type", b_type)
        _replace(pg, "interaction_param", short_param)

        _replace(p_long, "layer_index", l_type)
        _replace(p_long, "placement_data", new_lp)
        _replace(lpg, "type", l_type)
        _replace(lpg, "interaction_param", long_param)

    return out_up_path


def read_titration_fractions(engine, up_path: Path, pos: np.ndarray,
                             titrating_sites: Dict[int, str]) -> Dict[int, float]:
    """Evaluate `engine.energy(pos)` and read the exact BP equilibrium probability of the alternate
    protonation state (states 3..5 of each 6-state titrating residue node)."""
    engine.energy(np.ascontiguousarray(pos, dtype="f4"))
    with tb.open_file(str(up_path)) as t:
        pair = t.root.input.potential.cg_pair_short.pair_interaction
        identifier, residue = pair.id[:], pair.sequence_id[:]

    count_of: Dict[int, int] = {}
    for one, where in zip(identifier, residue):
        count_of[int(where)] = (int(one) >> 4) & 15
    order = sorted(count_of, key=lambda w: (count_of[w], list(residue).index(w)))
    n_node = int(engine.get_value_by_name((1,), "cg_pair_short", "n_node")[0])
    marginal = engine.get_value_by_name((n_node, n_node, 6, 6), "cg_pair_short",
                                        "edge_marginal_in_graph_order")
    out: Dict[int, float] = {}
    for r_idx in titrating_sites:
        node = order.index(r_idx)
        diag = marginal[node, node].diagonal()[:6]
        out[r_idx] = float(diag[3:6].sum() / diag.sum())
    return out
