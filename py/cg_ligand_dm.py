#!/usr/bin/env python
"""M3c Piece 2: Zero-retraining small-molecule ligand builder for CG-DM (`upside4.md` 3 Pillar 1.3).

Demonstrates that Upside 4's swappable physical reference-FF spline architecture simulates protein-ligand
interactions with ZERO C++/CUDA engine changes and ZERO retraining of `dE_theta`:
- A small-molecule ligand is represented by a 3-atom rigid reference frame `(L0, L1, L2)` appended to `pos`,
  held rigid by 3 harmonic bonds (`Distance3D` + `Spring`, CPU & CUDA native), and registered as a new frame
  in `affine_alignment`.
- Each MARTINI bead of the ligand (`SC4` aromatic ring, `Qa` carboxylate, `Qd` ammonium, ...) is placed in
  that ligand frame via `placement_fixed_point_vector_vector` / `placement_fixed_point_vector_only_cg` and
  appended as a 1-state (`n_rot = 1`) bead to `cg_pair_short` and `cg_pair_long`.
- All protein-ligand pair tables are derived directly from dry MARTINI's published Lennard-Jones + reaction
  field potential (`py/cg_pair_dm.py`) and appended to `sidechain_pair.h5` alongside zero `/correction`,
  leaving every protein-protein table and every trained correction untouched.
"""
from __future__ import annotations

import shutil
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import h5py
import numpy as np
import tables as tb

from cg_pair_config import (
    N_BIT_ROTAMER,
    N_KNOT_RADIAL_LONG,
    N_KNOT_RADIAL_SHORT,
    N_PARAM_LONG,
    bead_order,
    long_interaction_param,
    short_interaction_param,
    stored_row_width,
)
from cg_pair_dm import dry_martini_pair_params, residue_model, state_models
from cg_ph_dm import fit_isotropic_radial_f0b
from upside_nodes import DistanceCoord, SpringPotential
from upside_units import DRY_MARTINI_TEMPERATURE_K, energy_conversion_kj_per_eup, temperature_up

# Centred 3-atom rigid reference frame matching N-CA-C dimensions (~2.0 A triangle, exact zero mean).
_RAW_TRI = np.array([
    [-1.19280531, -0.83127186, 0.0],
    [ 0.0,         0.0,        0.0],
    [ 1.25222632, -0.87268266, 0.0],
], dtype=np.float64)
LIG_REF_GEOM = (_RAW_TRI - _RAW_TRI.mean(axis=0, keepdims=True)).astype(np.float32)


@dataclass(frozen=True)
class LigandBead:
    code: str                                      # 3-char unique bead-type code, e.g. "LSC", "LQA"
    martini_type: str                              # dry MARTINI v2.1 bead type, e.g. "SC4", "Qa", "Qd"
    charge: float                                  # formal charge in e
    local_pos_ang: Tuple[float, float, float]      # bead center in ligand frame (Angstrom)
    local_dir: Tuple[float, float, float] = (1.0, 0.0, 0.0)
    local_normal: Tuple[float, float, float] = (0.0, 1.0, 0.0)


@dataclass(frozen=True)
class LigandModel:
    name: str
    beads: Tuple[LigandBead, ...]


def make_benzene() -> LigandModel:
    """Dry MARTINI 3-bead `SC4` benzene ring (equilateral triangle of side 2.70 A)."""
    r = 2.70 / np.sqrt(3.0)
    beads = tuple(
        LigandBead(
            code="LSC",
            martini_type="SC4",
            charge=0.0,
            local_pos_ang=(float(r * np.cos(a)), float(r * np.sin(a)), 0.0),
        )
        for a in (0.0, 2.0 * np.pi / 3.0, 4.0 * np.pi / 3.0)
    )
    return LigandModel("benzene", beads)


def make_benzoate() -> LigandModel:
    """Dry MARTINI benzoate anion: 3 `SC4` aromatic ring beads + 1 `Qa` (-1) carboxylate bead."""
    r = 2.70 / np.sqrt(3.0)
    ring = [
        LigandBead("LSC", "SC4", 0.0, (float(r * np.cos(a)), float(r * np.sin(a)), 0.0))
        for a in (0.0, 2.0 * np.pi / 3.0, 4.0 * np.pi / 3.0)
    ]
    ring.append(LigandBead("LQA", "Qa", -1.0, (3.10, 0.0, 0.0)))
    return LigandModel("benzoate", tuple(ring))


def make_acetate() -> LigandModel:
    """Single-bead `Qa` (-1) carboxylate fragment."""
    return LigandModel("acetate", (LigandBead("LQA", "Qa", -1.0, (0.0, 0.0, 0.0)),))


def _single_bead_state_model(code: str, martini_type: str, charge: float) -> Dict[str, object]:
    """Build a 1-conformer `sidechain_cg`-compatible state dict for a single isotropic MARTINI ligand bead."""
    return dict(
        residue=code,
        state=0,
        bead_types=[martini_type],
        bead_charges=[float(charge)],
        bead_positions_nm=np.zeros((1, 1, 3), dtype=np.float64),
        weight=np.array([1.0], dtype=np.float64),
        prior=1.0,
        cg_bead_nm=np.zeros(3, dtype=np.float64),
        direction=np.array([1.0, 0.0, 0.0], dtype=np.float64),
        normal=np.array([0.0, 1.0, 0.0], dtype=np.float64),
    )


def extend_pair_h5_with_ligand(
    base_pair_h5: Path,
    out_pair_h5: Path,
    ff_dir: Path,
    martinize_path: Path,
    dry_ff_path: Path,
    ligand: LigandModel,
    partner_residues: Optional[Sequence[str]] = None,
) -> Path:
    """Append physical dry-MARTINI tables for every unique bead type in `ligand` to a copy of `base_pair_h5`.

    Existing protein-protein tables and corrections are preserved bit-for-bit; new ligand-protein and
    ligand-ligand tables carry exact dry-MARTINI long (`17.5 A`) + short residual (`7.0 A`) splines and
    exact-zero `/correction` entries.
    """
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

    # Unique ligand bead codes in order
    unique_lig: Dict[str, LigandBead] = {}
    for b in ligand.beads:
        if len(b.code) != 3:
            raise ValueError(f"LigandBead.code must be 3 chars, got {b.code!r}")
        if b.code in unique_lig:
            prev = unique_lig[b.code]
            if prev.martini_type != b.martini_type or prev.charge != b.charge:
                raise ValueError(f"Conflicting definitions for ligand bead code {b.code}")
        else:
            unique_lig[b.code] = b
    lig_codes = [c for c in unique_lig if c not in base_residues]

    all_models = state_models(Path(ff_dir), Path(martinize_path), tuple(base_residues))
    for code in lig_codes:
        b = unique_lig[code]
        all_models[code] = [_single_bead_state_model(code, b.martini_type, b.charge)]

    new_residues = list(base_residues) + lig_codes
    new_beads = list(base_beads) + [f"{c}0" for c in lig_codes]
    res_to_idx = {r: i for i, r in enumerate(new_residues)}
    bead_to_idx = {b: i for i, b in enumerate(new_beads)}
    merged_all = {
        r: (all_models[r][0] if r in lig_codes else residue_model(all_models[r]))
        for r in new_residues
    }
    new_offsets = np.vstack([
        base_offset,
        np.zeros((len(lig_codes), 3), dtype=np.float32),
    ]) if lig_codes else base_offset.copy()

    active_partners = set(partner_residues) if partner_residues is not None else set(new_residues)
    add_long_pairs, add_long_rows = [], []
    add_f0b_pairs, add_f0b_rows = [], []

    for code in lig_codes:
        ia = res_to_idx[code]
        for other in new_residues:
            ib = res_to_idx[other]
            if other in lig_codes and ib < ia:
                continue
            lo, hi = (ia, ib) if ia <= ib else (ib, ia)
            res_lo, res_hi = new_residues[lo], new_residues[hi]

            if res_lo in active_partners or res_hi in active_partners:
                lrow = fit_isotropic_radial_f0b(
                    merged_all[res_lo], merged_all[res_hi], pair_params, kbt_kj_mol, eup_per_kt, N_KNOT_RADIAL_LONG
                )
            else:
                lrow = np.zeros(N_PARAM_LONG, dtype=np.float32)
            add_long_pairs.append((lo, hi))
            add_long_rows.append(lrow)

            for sa, st_a in enumerate(all_models[res_lo]):
                ba = bead_to_idx[f"{res_lo}{sa}"]
                for sb, st_b in enumerate(all_models[res_hi]):
                    bb = bead_to_idx[f"{res_hi}{sb}"]
                    if res_lo == res_hi and bb < ba:
                        continue
                    blo, bhi = (ba, bb) if ba <= bb else (bb, ba)
                    if res_lo in active_partners or res_hi in active_partners:
                        s_row = fit_isotropic_radial_f0b(
                            st_a, st_b, pair_params, kbt_kj_mol, eup_per_kt, N_KNOT_RADIAL_SHORT,
                            subtract_long_row=lrow,
                        )
                    else:
                        s_row = np.zeros(stored_row_width(1), dtype=np.float32)
                    add_f0b_pairs.append((blo, bhi))
                    add_f0b_rows.append(s_row)

    with h5py.File(out_pair_h5, "w") as h5:
        h5.create_dataset("residue_order", data=np.array([r.encode("ascii") for r in new_residues]))
        h5.create_dataset("bead_order", data=np.array([b.encode("ascii") for b in new_beads]))
        h5.create_dataset("bead_offset_ang", data=new_offsets.astype(np.float32))

        gl = h5.create_group("long")
        gl.create_dataset("residue_pair", data=np.vstack([base_long_pairs, np.array(add_long_pairs, dtype=np.int32)]))
        gl.create_dataset("table", data=np.vstack([base_long_table, np.array(add_long_rows, dtype=np.float32)]))
        gl.create_dataset("correction", data=np.vstack([base_long_corr, np.zeros((len(add_long_rows), N_PARAM_LONG), dtype=np.float32)]))

        gs = h5.create_group("short")
        g0 = gs.create_group("f0b")
        g0.create_dataset("bead_pair", data=np.vstack([base_f0b_pairs, np.array(add_f0b_pairs, dtype=np.int32)]))
        g0.create_dataset("table", data=np.vstack([base_f0b_table, np.array(add_f0b_rows, dtype=np.float32)]))
        g0.create_dataset("correction", data=np.vstack([base_f0b_corr, np.zeros((len(add_f0b_rows), stored_row_width(1)), dtype=np.float32)]))

        g4 = gs.create_group("f4b")
        g4.create_dataset("bead_pair", data=base_f4b_pairs)
        g4.create_dataset("table", data=base_f4b_table)
        g4.create_dataset("correction", data=base_f4b_corr)

    return out_pair_h5


def add_ligand_to_config(
    base_up_path: Path,
    out_up_path: Path,
    extended_pair_h5: Path,
    ligand: LigandModel,
    ligand_center_ang: Sequence[float],
    ligand_rot: Optional[np.ndarray] = None,
    frame_k: float = 50.0,
) -> Tuple[Path, np.ndarray]:
    """Attach `ligand` to a CG-DM `.up` config with ZERO C++/CUDA changes and ZERO retraining of `dE_theta`.

    Returns `(out_up_path, extended_pos)` where `extended_pos` has shape `(n_prot_atom + 3, 3)` (the 3 new
    atoms at the end form the ligand's rigid reference frame).
    """
    shutil.copyfile(base_up_path, out_up_path)

    beads, _ = bead_order(extended_pair_h5)
    bead_to_idx = {b: i for i, b in enumerate(beads)}
    short_param = short_interaction_param(extended_pair_h5)
    long_param = long_interaction_param(extended_pair_h5)
    with h5py.File(extended_pair_h5, "r") as h5:
        ext_residues = [x.decode("ascii") for x in h5["residue_order"][:]]
    res_to_idx = {r: i for i, r in enumerate(ext_residues)}

    R = np.eye(3, dtype=np.float32) if ligand_rot is None else np.asarray(ligand_rot, dtype=np.float32)
    ctr = np.asarray(ligand_center_ang, dtype=np.float32).reshape(1, 3)
    lig_atoms_xyz = (LIG_REF_GEOM @ R.T + ctr).astype(np.float32)  # (3, 3)

    with tb.open_file(str(out_up_path), "r+") as t:
        inp = t.root.input
        pot = inp.potential
        old_pos = inp.pos[:]  # (n_atom, 3, n_frame)
        n_old_atom = old_pos.shape[0]
        if old_pos.ndim == 3:
            lig_stack = np.repeat(lig_atoms_xyz[:, :, None], old_pos.shape[2], axis=2)
            new_pos = np.concatenate([old_pos, lig_stack], axis=0).astype("f4")
            ext_pos_2d = new_pos[:, :, 0].copy()
        else:
            new_pos = np.concatenate([old_pos, lig_atoms_xyz], axis=0).astype("f4")
            ext_pos_2d = new_pos.copy()

        def _replace(grp, name, arr):
            t.remove_node(grp, name)
            t.create_array(grp, name, arr)

        _replace(inp, "pos", new_pos)

        # 1. Append 1 rigid-body frame to affine_alignment
        aff = pot.affine_alignment
        old_aff_atoms = aff.atoms[:]
        old_ref_geom = aff.ref_geom[:]
        lig_frame_idx = old_aff_atoms.shape[0]
        new_aff_atoms = np.vstack([
            old_aff_atoms,
            np.array([[n_old_atom, n_old_atom + 1, n_old_atom + 2]], dtype="i4"),
        ])
        new_ref_geom = np.concatenate([old_ref_geom, LIG_REF_GEOM[None, :, :]], axis=0).astype("f4")
        _replace(aff, "atoms", new_aff_atoms)
        _replace(aff, "ref_geom", new_ref_geom)

        # 2. Add rigid-frame harmonic bonds (L0-L1, L1-L2, L0-L2) via Distance3D + Spring (CPU & GPU native)
        d01 = float(np.linalg.norm(LIG_REF_GEOM[1] - LIG_REF_GEOM[0]))
        d12 = float(np.linalg.norm(LIG_REF_GEOM[2] - LIG_REF_GEOM[1]))
        d02 = float(np.linalg.norm(LIG_REF_GEOM[2] - LIG_REF_GEOM[0]))
        bond_pairs = np.array([
            [n_old_atom,     n_old_atom + 1],
            [n_old_atom + 1, n_old_atom + 2],
            [n_old_atom,     n_old_atom + 2],
        ], dtype="i4")
        dist_name = DistanceCoord(t, "lig_frame", "pos", "pos", bond_pairs)
        SpringPotential(
            t, "lig_frame", dist_name, 0, 0, 0.0,
            np.arange(3, dtype="i4"),
            np.array([d01, d12, d02], dtype="f4"),
            np.full(3, float(frame_k), dtype="f4"),
        )

        # 3. Extend placement_fixed_point_vector_vector, placement_scalar_cg, cg_pair_short
        #    Give every ligand bead its own placement_data row so multiple beads of the same MARTINI type
        #    (e.g. 3 SC4 ring beads in benzene) sit at distinct local positions while sharing the same pair type.
        p_vec = pot.placement_fixed_point_vector_vector
        old_pvec_data = p_vec.placement_data[:]
        old_pvec_aff = p_vec.affine_residue[:]
        old_pvec_layer = p_vec.layer_index[:]

        p_one = pot.placement_scalar_cg
        old_pone_data = p_one.placement_data[:]
        old_pone_aff = p_one.affine_residue[:]
        old_pone_rama = p_one.rama_residue[:]
        old_pone_layer = p_one.layer_index[:]

        pg = pot.cg_pair_short.pair_interaction
        old_btype = pg.type[:]
        old_bid = pg.id[:]
        old_bseq = pg.sequence_id[:]

        # Count existing n_rot == 1 BP nodes so new ligand beads extend the n_rot == 1 group cleanly
        n_rot1_existing = 0
        for one in old_bid:
            if ((int(one) >> N_BIT_ROTAMER) & 15) == 1:
                n_rot1_existing = max(n_rot1_existing, (int(one) >> (2 * N_BIT_ROTAMER)) + 1)

        n_prot_res = len(inp.sequence[:])
        # All beads of one rigid ligand share the same sequence_id >= n_prot_res + 10 so rigid intramolecular
        # self-pairs are excluded by |seq_i - seq_j| <= 1 while all protein-ligand pairs are active.
        lig_seq_id = n_prot_res + 10

        add_pvec_rows = []
        add_pvec_aff = []
        add_pvec_layer = []
        add_pone_rows = []
        add_pone_rama = []
        add_btype = []
        add_bid = []
        add_bseq = []

        # Also prepare cg_pair_long additions
        p_long = pot.placement_fixed_point_vector_only_cg
        old_plong_data = p_long.placement_data[:]
        old_plong_aff = p_long.affine_residue[:]
        old_plong_layer = p_long.layer_index[:]
        lpg = pot.cg_pair_long.pair_interaction
        old_ltype = lpg.type[:]
        old_lid = lpg.id[:]
        old_lseq = lpg.sequence_id[:]

        add_plong_rows = []
        add_plong_aff = []
        add_plong_layer = []
        add_ltype = []
        add_lseq = []

        for k, bead in enumerate(ligand.beads):
            d_vec = np.asarray(bead.local_dir, dtype=np.float64)
            d_vec = d_vec / np.linalg.norm(d_vec)
            n_vec = np.asarray(bead.local_normal, dtype=np.float64)
            n_vec = n_vec - np.dot(n_vec, d_vec) * d_vec
            n_vec = n_vec / np.linalg.norm(n_vec)
            pos_loc = np.asarray(bead.local_pos_ang, dtype=np.float64)

            row9 = np.concatenate([pos_loc, d_vec, n_vec]).astype("f4")
            row6 = np.concatenate([pos_loc, d_vec]).astype("f4")

            new_layer_short = old_pvec_data.shape[0] + k
            add_pvec_rows.append(row9)
            add_pvec_aff.append(lig_frame_idx)
            add_pvec_layer.append(new_layer_short)

            add_pone_rows.append(np.zeros(old_pone_data.shape[1:], dtype="f4"))
            add_pone_rama.append(0)

            b_type_idx = bead_to_idx[f"{bead.code}0"]
            node_idx = n_rot1_existing + k
            base_id = (node_idx << N_BIT_ROTAMER) + 1
            add_btype.append(b_type_idx)
            add_bid.append(0 + (base_id << N_BIT_ROTAMER))
            add_bseq.append(lig_seq_id)

            new_layer_long = old_plong_data.shape[0] + k
            add_plong_rows.append(row6)
            add_plong_aff.append(lig_frame_idx)
            add_plong_layer.append(new_layer_long)
            add_ltype.append(res_to_idx[bead.code])
            add_lseq.append(lig_seq_id)

        _replace(p_vec, "placement_data", np.vstack([old_pvec_data, np.array(add_pvec_rows, dtype="f4")]))
        _replace(p_vec, "affine_residue", np.concatenate([old_pvec_aff, np.array(add_pvec_aff, dtype="i4")]))
        _replace(p_vec, "layer_index", np.concatenate([old_pvec_layer, np.array(add_pvec_layer, dtype="i4")]))

        _replace(p_one, "placement_data", np.concatenate([old_pone_data, np.array(add_pone_rows, dtype="f4")], axis=0))
        _replace(p_one, "affine_residue", np.concatenate([old_pone_aff, np.array(add_pvec_aff, dtype="i4")]))
        _replace(p_one, "rama_residue", np.concatenate([old_pone_rama, np.array(add_pone_rama, dtype="i4")]))
        _replace(p_one, "layer_index", np.concatenate([old_pone_layer, np.array(add_pvec_layer, dtype="i4")]))

        new_btype = np.concatenate([old_btype, np.array(add_btype, dtype="i4")])
        _replace(pg, "interaction_param", short_param)
        _replace(pg, "index", np.arange(len(new_btype), dtype="i4"))
        _replace(pg, "type", new_btype)
        _replace(pg, "id", np.concatenate([old_bid, np.array(add_bid, dtype="i4")]))
        _replace(pg, "sequence_id", np.concatenate([old_bseq, np.array(add_bseq, dtype="i4")]))

        _replace(p_long, "placement_data", np.vstack([old_plong_data, np.array(add_plong_rows, dtype="f4")]))
        _replace(p_long, "affine_residue", np.concatenate([old_plong_aff, np.array(add_plong_aff, dtype="i4")]))
        _replace(p_long, "layer_index", np.concatenate([old_plong_layer, np.array(add_plong_layer, dtype="i4")]))

        new_ltype = np.concatenate([old_ltype, np.array(add_ltype, dtype="i4")])
        _replace(lpg, "interaction_param", long_param)
        _replace(lpg, "index", np.arange(len(new_ltype), dtype="i4"))
        _replace(lpg, "type", new_ltype)
        _replace(lpg, "id", np.arange(len(new_ltype), dtype="i4"))
        _replace(lpg, "sequence_id", np.concatenate([old_lseq, np.array(add_lseq, dtype="i4")]))

    return out_up_path, ext_pos_2d
