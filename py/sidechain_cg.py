#!/usr/bin/env python
"""The one coarse-grained side-chain definition: rotamer states, their conformers, the CG bead and its frame.

Both derivations read it, so that the side-chain they coarse-grain is the same object:

  * `py/cg_pair_dm.py`, the side-chain pair tables, where a bead meets another side chain's bead;
  * `py/martini_build_tables.py`, the hybrid's `/sc_table`, where a side chain meets an environment bead.

A state's conformers are the ideal-geometry side chains of master's `src/generate_from_rotamer.cpp`, placed at the
state's (chi1, chi2) rows of the force field's `sidechain.h5` with chi3 and chi4 at their wells, syn-pentanes left
out, equally weighted. The CG bead is a mapping of those conformers fixed before any derivation (`upside3.md` 7.4,
form F1): the state's heavy-atom centroid, its direction the line from CA to that centroid, and for F4 a second
axis from the backbone N-C vector, so the bead carries a frame and a pair of beads has the whole relative pose.
Nothing here is fitted, so a table derived on it stays checkable against its derivation.
"""

import importlib.util
import itertools
import math
from pathlib import Path
from typing import Any, Dict, List, Optional

import h5py
import numpy as np

ANGSTROM_TO_NM = 0.1

CANONICAL_RESIDUES = (
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY",
    "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO",
    "SER", "THR", "TRP", "TYR", "VAL",
)

# N, CA, C, CB of the reference residue, on which the side-chain conformers are built. The runtime places CB in
# the affine_alignment frame, whose origin is the centroid of N/CA/C (py/martini_prepare_system_lib.py
# CB_PLACEMENT), so the conformers and the table's CB anchor are taken relative to that centroid. The CB vector
# is CB - CA, a difference, so the origin cancels there.
_REFERENCE_N_CA_C_CB_ANG = np.array([
    [-1.19280531, -0.83127186, 0.0],
    [ 0.0,         0.0,        0.0],
    [ 1.25222632, -0.87268266, 0.0],
    [ 0.0,         0.94375626, 1.2068012],
])
REFERENCE_BACKBONE_ANG = {
    name: pos for name, pos in zip(
        ("N", "CA", "C", "CB"), _REFERENCE_N_CA_C_CB_ANG - _REFERENCE_N_CA_C_CB_ANG[:3].mean(axis=0))
}
CANONICAL_CB_POSITION_ANG = tuple(REFERENCE_BACKBONE_ANG["CB"])
_cb_direction = _REFERENCE_N_CA_C_CB_ANG[3] - _REFERENCE_N_CA_C_CB_ANG[1]
CANONICAL_CB_VECTOR_UNIT = tuple(_cb_direction / np.linalg.norm(_cb_direction))

# Ideal side-chain heavy atoms, the geometry of master's src/generate_from_rotamer.cpp, with which Upside's rotamer
# library was placed. Each atom d is placed from the atoms a, b, c by its bond length |cd| (A), bond angle bcd and
# dihedral abcd (degrees), the dihedral being chi_k plus the offset, or the offset alone where k is 0. ALA has only
# the CB that every residue carries, and GLY has no side-chain heavy atom at all.
SIDECHAIN_HEAVY_ATOMS = {
    "ALA": (),
    "ARG": (("CG", "N", "CA", "CB", 1.52, 113.9, 1, 0.0), ("CD", "CA", "CB", "CG", 1.52, 111.7, 2, 0.0),
            ("NE", "CB", "CG", "CD", 1.46, 111.7, 3, 0.0), ("CZ", "CG", "CD", "NE", 1.33, 124.7, 4, 0.0),
            ("NH1", "CD", "NE", "CZ", 1.33, 120.7, 0, 0.0), ("NH2", "CD", "NE", "CZ", 1.33, 119.6, 0, -180.0)),
    "ASN": (("CG", "N", "CA", "CB", 1.52, 112.7, 1, 0.0), ("OD1", "CA", "CB", "CG", 1.23, 120.9, 2, 0.0),
            ("ND2", "CA", "CB", "CG", 1.33, 116.5, 2, 180.0)),
    "ASP": (("CG", "N", "CA", "CB", 1.52, 113.0, 1, 0.0), ("OD1", "CA", "CB", "CG", 1.25, 119.2, 2, 0.0),
            ("OD2", "CA", "CB", "CG", 1.25, 118.2, 2, -179.9)),
    "CYS": (("SG", "N", "CA", "CB", 1.81, 113.8, 1, 0.0),),
    "GLN": (("CG", "N", "CA", "CB", 1.52, 113.9, 1, 0.0), ("CD", "CA", "CB", "CG", 1.52, 112.8, 2, 0.0),
            ("OE1", "CB", "CG", "CD", 1.23, 120.9, 3, 0.0), ("NE2", "CB", "CG", "CD", 1.33, 116.5, 3, -180.0)),
    "GLU": (("CG", "N", "CA", "CB", 1.52, 113.9, 1, 0.0), ("CD", "CA", "CB", "CG", 1.52, 113.2, 2, 0.0),
            ("OE1", "CB", "CG", "CD", 1.25, 119.0, 3, 0.0), ("OE2", "CB", "CG", "CD", 1.25, 118.1, 3, -180.0)),
    "GLY": (),
    "HIS": (("CG", "N", "CA", "CB", 1.50, 113.6, 1, 0.0), ("ND1", "CA", "CB", "CG", 1.38, 122.7, 2, 0.0),
            ("CD2", "CA", "CB", "CG", 1.36, 131.0, 2, 179.9), ("CE1", "CB", "CG", "ND1", 1.32, 109.2, 0, 179.9),
            ("NE2", "CB", "CG", "CD2", 1.37, 107.2, 0, -179.9)),
    "ILE": (("CG1", "N", "CA", "CB", 1.53, 110.4, 1, 0.0), ("CG2", "N", "CA", "CB", 1.53, 110.7, 1, -123.2),
            ("CD1", "CA", "CB", "CG1", 1.52, 114.0, 2, 0.0)),
    "LEU": (("CG", "N", "CA", "CB", 1.53, 116.4, 1, 0.0), ("CD1", "CA", "CB", "CG", 1.53, 110.4, 2, 0.0),
            ("CD2", "CA", "CB", "CG", 1.53, 110.6, 2, 122.9)),
    "LYS": (("CG", "N", "CA", "CB", 1.52, 114.0, 1, 0.0), ("CD", "CA", "CB", "CG", 1.52, 111.5, 2, 0.0),
            ("CE", "CB", "CG", "CD", 1.52, 111.6, 3, 0.0), ("NZ", "CG", "CD", "CE", 1.49, 111.8, 4, 0.0)),
    "MET": (("CG", "N", "CA", "CB", 1.52, 113.9, 1, 0.0), ("SD", "CA", "CB", "CG", 1.81, 112.7, 2, 0.0),
            ("CE", "CB", "CG", "SD", 1.79, 100.7, 3, 0.0)),
    "PHE": (("CG", "N", "CA", "CB", 1.50, 113.8, 1, 0.0), ("CD1", "CA", "CB", "CG", 1.39, 120.7, 2, 0.0),
            ("CD2", "CA", "CB", "CG", 1.39, 120.5, 2, -180.0), ("CE1", "CB", "CG", "CD1", 1.39, 120.8, 0, -180.0),
            ("CE2", "CB", "CG", "CD2", 1.39, 120.8, 0, 180.0), ("CZ", "CG", "CD1", "CE1", 1.39, 119.9, 0, 0.0)),
    "PRO": (("CG", "N", "CA", "CB", 1.50, 104.2, 1, 0.0), ("CD", "CA", "CB", "CG", 1.51, 104.9, 2, 0.0)),
    "SER": (("OG", "N", "CA", "CB", 1.42, 110.8, 1, 0.0),),
    "THR": (("OG1", "N", "CA", "CB", 1.43, 109.2, 1, 0.0), ("CG2", "N", "CA", "CB", 1.53, 111.1, 1, -120.4)),
    "TRP": (("CG", "N", "CA", "CB", 1.50, 113.9, 1, 0.0), ("CD1", "CA", "CB", "CG", 1.37, 127.1, 2, 0.0),
            ("CD2", "CA", "CB", "CG", 1.43, 126.6, 2, -179.7), ("NE1", "CB", "CG", "CD1", 1.38, 110.1, 0, -179.8),
            ("CE2", "CB", "CG", "CD2", 1.41, 107.2, 0, 179.8), ("CE3", "CB", "CG", "CD2", 1.40, 133.9, 0, -0.2),
            ("CZ2", "CG", "CD2", "CE2", 1.40, 122.4, 0, 180.0), ("CZ3", "CG", "CD2", "CE3", 1.39, 118.7, 0, -180.0),
            ("CH2", "CD2", "CE2", "CZ2", 1.37, 117.5, 0, 0.0)),
    "TYR": (("CG", "N", "CA", "CB", 1.51, 113.7, 1, 0.0), ("CD1", "CA", "CB", "CG", 1.39, 120.9, 2, 0.0),
            ("CD2", "CA", "CB", "CG", 1.39, 120.8, 2, -179.9), ("CE1", "CB", "CG", "CD1", 1.39, 121.1, 0, -179.9),
            ("CE2", "CB", "CG", "CD2", 1.39, 121.1, 0, 179.9), ("CZ", "CG", "CD1", "CE1", 1.38, 119.5, 0, 0.0),
            ("OH", "CD1", "CE1", "CZ", 1.38, 119.8, 0, 180.0)),
    "VAL": (("CG1", "N", "CA", "CB", 1.53, 110.7, 1, 0.0), ("CG2", "N", "CA", "CB", 1.53, 110.4, 1, 122.9)),
}
# chi3 and chi4, which the library's states leave open, sampled at their staggered wells: -60, 60 and 180 degrees
# about an sp3-sp3 bond, -85, 85 and 180 about ARG's CD-NE bond into the planar guanidinium (Lovell et al. 2000),
# and every 30 degrees for the carboxyl and amide chi3 of GLU and GLN, which have no wells.
_STAGGERED_DEG = (-60.0, 60.0, 180.0)
_EVERY_30_DEG = tuple(float(x) for x in range(-180, 180, 30))
SIDECHAIN_CHI34_DEG = {
    "ARG": (_STAGGERED_DEG, (-85.0, 85.0, 180.0)),
    "GLN": (_EVERY_30_DEG,),
    "GLU": (_EVERY_30_DEG,),
    "LYS": (_STAGGERED_DEG, _STAGGERED_DEG),
    "MET": (_STAGGERED_DEG,),
}
# Adjacent sp3-sp3 dihedrals (k, k+1) of opposite gauche signs are a syn-pentane: at these wells the atoms four
# bonds apart come within a median 2.0-2.7 A of each other, inside their contact distance, so such a conformer is
# left out.
SIDECHAIN_SYN_PENTANE_CHI_PAIRS = {"ARG": ((2, 3),), "LYS": ((2, 3), (3, 4)), "MET": ((2, 3),)}
# A half turn of chi2 leaves these side chains unchanged but swaps the names of their two ring or carboxyl branches,
# and martinize maps by name (PHE SC1 is CB CG CD1). The PDB names the branch with |chi2| <= 90 degrees CD1 (OD1), so
# chi2 is taken there.
SIDECHAIN_HALF_TURN_CHI2 = ("ASP", "PHE", "TYR")

# United-atom contact radii of the heavy atoms, for the steric screens that read the conformers directly.
HEAVY_ATOM_RADIUS_ANG = {"C": 1.9, "N": 1.8, "O": 1.7, "S": 2.0}


def place_atom(a: np.ndarray, b: np.ndarray, c: np.ndarray, bond: float, angle: float, dihedral: float) -> np.ndarray:
    """The atom d with |cd| = bond, bond angle bcd = angle and dihedral abcd = dihedral (radians)."""
    bc = (c - b) / np.linalg.norm(c - b)
    normal = np.cross(b - a, bc)
    normal /= np.linalg.norm(normal)
    return c + bond * (-math.cos(angle) * bc
                       + math.sin(angle) * (math.cos(dihedral) * np.cross(normal, bc) + math.sin(dihedral) * normal))


def gauche_sign(angle: float) -> int:
    """+1 for gauche+ [0, 120) degrees, -1 for gauche- [-120, 0), 0 for trans, as upside_config's chi1 states."""
    angle = math.remainder(angle, 2.0 * math.pi)
    if 0.0 <= angle < 2.0 * math.pi / 3.0:
        return 1
    if -2.0 * math.pi / 3.0 <= angle < 0.0:
        return -1
    return 0


def _martinize_mapping(martinize_path: Path):
    spec = importlib.util.spec_from_file_location("martini_sidechain_mapping_runtime", martinize_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Unable to load martinize module from {martinize_path}")
    martinize = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(martinize)
    return martinize.CoarseGrained.mapping, martinize.CoarseGrained.mass


def _state_chi_rows(chi_rows: np.ndarray, ires: int, n_state: int, residue: str, lib_path: Path) -> List[np.ndarray]:
    rows = chi_rows[chi_rows[:, 0] == ires]
    out = []
    for s in range(n_state):
        state_rows = rows[rows[:, 3] == s]
        if len(state_rows) == 0:
            raise RuntimeError(f"{lib_path} has no chi row for {residue} state {s}")
        out.append(state_rows)
    return out


def sidechain_conformers(
    sidechain_lib_path: Path,
    residues: List[str],
    martinize_path: Optional[Path] = None,
) -> Dict[str, Dict[str, Any]]:
    """The conformers of each rotamer state, their heavy atoms and, where `martinize_path` is given, their
    MARTINI side-chain beads.

    A state's conformers are the ideal-geometry side chains (SIDECHAIN_HEAVY_ATOMS) at its library (chi1, chi2) rows
    (`restype_and_chi_and_state` of sidechain.h5, chi2 named as the PDB names it, SIDECHAIN_HALF_TURN_CHI2), each
    with every chi3, chi4 of SIDECHAIN_CHI34_DEG that makes no syn-pentane, equally weighted. They are built on the
    reference N, CA, CB with the origin at the N/CA/C centroid, so the CB is the canonical anchor, and each bead is
    the mass-weighted centre of its atoms in martinize's martini22 mapping, with martinize's masses. Returns per
    residue `atom_names`, `atom_positions_ang` (n_conformer, n_atom, 3), `bead_positions_nm`
    (n_conformer, n_bead, 3) where the residue has MARTINI side-chain beads, `state` (n_conformer,) ascending over
    every library state, and `weight` (n_conformer,).
    """
    mapping, mass = _martinize_mapping(martinize_path) if martinize_path is not None else ({}, {})
    with h5py.File(sidechain_lib_path, "r") as h5:
        restype_order = [x.decode("ascii") for x in h5["restype_order"][:]]
        start_stop_bead = h5["rotamer_start_stop_bead"][:]
        chi_rows = h5["restype_and_chi_and_state"][:]

    conformers: Dict[str, Dict[str, Any]] = {}
    for residue in residues:
        ires = restype_order.index(residue)
        start, stop, n_bead = (int(x) for x in start_stop_bead[ires])
        n_state = (stop - start) // n_bead
        atom_names = [] if residue == "GLY" else ["CB"] + [atom[0] for atom in SIDECHAIN_HEAVY_ATOMS[residue]]
        bead_atoms: List[List[str]] = []
        if martinize_path is not None and mapping[residue][1:]:
            bead_atoms = [[name for name in group if name in set(atom_names)] for group in mapping[residue][1:]]
            if sorted(sum(bead_atoms, [])) != sorted(atom_names):
                raise RuntimeError(f"martinize's {residue} mapping {bead_atoms} does not take each built atom once")
        bead_masses = [[mass.get(name[0], 0) for name in names] for names in bead_atoms]

        atoms_per_conformer, state = [], []
        for s, state_rows in enumerate(_state_chi_rows(chi_rows, ires, n_state, residue, sidechain_lib_path)):
            for chi1, chi2 in state_rows[:, 1:3]:
                if residue in SIDECHAIN_HALF_TURN_CHI2:
                    chi2 = math.remainder(chi2, math.pi)
                for chi34 in itertools.product(*SIDECHAIN_CHI34_DEG.get(residue, ())):
                    chi = (float(chi1), float(chi2)) + tuple(math.radians(x) for x in chi34)
                    if any(gauche_sign(chi[i - 1]) * gauche_sign(chi[j - 1]) < 0
                           for i, j in SIDECHAIN_SYN_PENTANE_CHI_PAIRS.get(residue, ())):
                        continue
                    atoms = dict(REFERENCE_BACKBONE_ANG)
                    for name, a, b, c, bond, angle, k, offset in SIDECHAIN_HEAVY_ATOMS[residue]:
                        dihedral = (chi[k - 1] if k else 0.0) + math.radians(offset)
                        atoms[name] = place_atom(atoms[a], atoms[b], atoms[c], bond, math.radians(angle), dihedral)
                    atoms_per_conformer.append(atoms)
                    state.append(s)
        state = np.asarray(state)
        count = np.bincount(state, minlength=n_state)
        if count.min() == 0:
            raise RuntimeError(f"{residue} state {int(np.argmin(count))} has no conformer")

        entry: Dict[str, Any] = {
            "atom_names": tuple(atom_names),
            "atom_positions_ang": np.asarray(
                [[atoms[name] for name in atom_names] for atoms in atoms_per_conformer], dtype=np.float64
            ).reshape(len(state), len(atom_names), 3),
            "state": state,
            "weight": 1.0 / count[state],
            "n_state": n_state,
        }
        if bead_atoms:
            entry["bead_positions_nm"] = np.asarray(
                [[np.average([atoms[name] for name in names], axis=0, weights=masses)
                  for names, masses in zip(bead_atoms, bead_masses)]
                 for atoms in atoms_per_conformer]) * ANGSTROM_TO_NM
        conformers[residue] = entry
    return conformers


def cg_bead_frames(conformer: Dict[str, Any]) -> Dict[str, np.ndarray]:
    """The CG bead of each rotamer state and the frame it carries, from that state's conformers.

    The bead is the state's heavy-atom centroid, averaged over its conformers at their weights: a mapping of the
    side chain fixed before any derivation (`upside3.md` 7.4, F1), where ff2.1's `rotamer_center_fixed` is a
    trained parameter and so cannot sit in a physical reference table. Its direction is the line from CA to the
    bead, defined for every side chain including ALA's lone CB. The second axis is the backbone N-C vector made
    perpendicular to the direction, which fixes the azimuth F4 reads; both axes are fixed in the backbone frame,
    so the frame rotates with the residue and adds no degree of freedom. Returns `position_ang`, `direction` and
    `normal`, each (n_state, 3), the last two unit vectors.

    GLY has no side-chain heavy atom, so it has no centroid to map. Its bead is the virtual CB the backbone
    itself fixes, which is a geometric fact of the residue rather than an invented axis.
    """
    positions = conformer["atom_positions_ang"]
    state, weight = conformer["state"], conformer["weight"]
    if positions.shape[1] == 0:
        bead = np.tile(REFERENCE_BACKBONE_ANG["CB"], (conformer["n_state"], 1))
    else:
        centroid = positions.mean(axis=1)
        bead = np.stack([np.average(centroid[state == s], axis=0, weights=weight[state == s])
                         for s in range(conformer["n_state"])])

    return frame_from_bead(bead)


def frame_from_bead(bead_ang: np.ndarray) -> Dict[str, np.ndarray]:
    """The frame a CG bead carries: its direction the line from CA to the bead, and its second axis the
    backbone N-C vector made perpendicular to that, which fixes the azimuth F4 reads. Both are fixed in the
    backbone frame, so the frame rotates with the residue and adds no degree of freedom."""
    bead_ang = np.atleast_2d(np.asarray(bead_ang, dtype=np.float64))
    direction = bead_ang - REFERENCE_BACKBONE_ANG["CA"]
    length = np.linalg.norm(direction, axis=1)
    if length.min() < 1.0e-6:
        raise ValueError("a CG bead sits on CA, so its direction is undefined")
    direction = direction / length[:, None]

    n_c = REFERENCE_BACKBONE_ANG["N"] - REFERENCE_BACKBONE_ANG["C"]
    normal = n_c[None, :] - (direction @ n_c)[:, None] * direction
    length = np.linalg.norm(normal, axis=1)
    if length.min() < 1.0e-3:
        raise ValueError("a CG bead direction lies along N-C, so the azimuth has no reference axis")
    return {"position_ang": bead_ang, "direction": direction, "normal": normal / length[:, None]}
