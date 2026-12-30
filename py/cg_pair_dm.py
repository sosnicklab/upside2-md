#!/usr/bin/env python
"""CG-DM: the side-chain pair free energy coarse-grained from dry MARTINI.

    python py/cg_pair_dm.py --force-field ff_3.0 [--upside-home <repo>]

prints the derivation's self-checks, the reach of the pair free energy past the engine's 7 A pair cutoff, and
the BU2 exposed checks (`upside3.md` 7.4): the guanidinium-acetate and butylammonium-acetate association
constants on dry MARTINI's beads of those groups, against 0.37 and 0.31 M^-1 (Springs & Haake 1977).

Each side chain is the CG object `py/sidechain_cg.py` defines: one bead per rotamer state at the state's
heavy-atom centroid, carrying a frame, with the state's conformers behind it. Dry MARTINI holds its solvent in
its parameters, so the pair free energy is a direct Boltzmann sum over both states' conformers and needs no
umbrella sampling (`upside3.md` 7.4, "A second version"):

    exp(-F(x) / kT) = sum_{c in A, d in B} w_c w_d exp(-E(c, d; x) / kT) / sum_{c, d} w_c w_d

with x the relative pose of the two backbone frames and E the sum over bead pairs of dry MARTINI's published
nonbonded form (`py/dry_martini.py`). F is exactly zero wherever every bead pair sits past the 1.2 nm cutoff,
so the table reaches zero at its end by construction rather than by truncation.

CG-DM is a water-everywhere table: dry MARTINI's solvent sits inside every bead pair's LJ, so there is no dry
limit to mix toward and the two-limit burial mixing of `upside3.md` 7.4 applies to the all-atom parent only.
The free energy is taken at dry MARTINI's own parameterisation temperature, as the hybrid's `/sc_table` is.
"""

import argparse
import math
from pathlib import Path
from typing import Any, Dict, List, Tuple

import h5py
import numpy as np
from scipy.special import logsumexp
from scipy.spatial.transform import Rotation

from dry_martini import NONBONDED_CUTOFF_NM, pair_energy_kj_mol
from martini_itp_reader import infer_charge_from_atomtype, load_martini_forcefield, parse_dry_forcefield
from sidechain_cg import (
    ANGSTROM_TO_NM,
    CANONICAL_RESIDUES,
    cg_bead_frames,
    frame_from_bead,
    sidechain_conformers,
)
from upside_units import DRY_MARTINI_TEMPERATURE_K, energy_conversion_kj_per_eup, temperature_up

AVOGADRO_PER_MOL = 6.02214076e23
# 1 nm^3 of volume per molecule is this many litres per mole, so a volume integral in nm^3 is an association
# constant in M^-1 once multiplied by it.
LITRE_PER_MOL_PER_NM3 = AVOGADRO_PER_MOL * 1.0e-24
# The pair cutoff the engine's side-chain kernel uses today, (n_knot - 2) x 0.7 A (`src/bead_interaction.h`).
ENGINE_PAIR_CUTOFF_ANG = 7.0
# The groups BU2 checks, as martini22 maps them: the ARG head and the LYS head are both Qd, and acetate is the
# ASP side-chain bead. The experimental constants are Springs & Haake 1977, as Debiec et al. 2014 tabulate them.
BU2_ASSOCIATION_CHECKS = (
    ("guanidinium-acetate", "Qd", 1.0, "Qa", -1.0, 0.37),
    ("butylammonium-acetate", "Qd", 1.0, "Qa", -1.0, 0.31),
)


def dry_martini_pair_params(dry_ff_path: Path) -> Dict[Tuple[str, str], Dict[str, float]]:
    return parse_dry_forcefield(Path(dry_ff_path))[1]


def bead_pair_parameters(
    types_a: List[str],
    charges_a: List[float],
    types_b: List[str],
    charges_b: List[float],
    pair_params: Dict[Tuple[str, str], Dict[str, float]],
) -> List[Tuple[int, int, float, float, float]]:
    """(bead of A, bead of B, sigma_nm, epsilon_kj_mol, charge product) for every bead pair of the two side
    chains, from dry MARTINI's nonbonded table."""
    out = []
    for i, (ti, qi) in enumerate(zip(types_a, charges_a)):
        for j, (tj, qj) in enumerate(zip(types_b, charges_b)):
            params = pair_params.get((ti, tj)) or pair_params.get((tj, ti))
            if params is None:
                raise RuntimeError(f"dry MARTINI has no nonbonded parameters for ({ti}, {tj})")
            out.append((i, j, params["sigma_nm"], params["epsilon_kj_mol"], qi * qj))
    return out


def state_models(
    ff_dir: Path,
    martinize_path: Path,
    residues: Tuple[str, ...] = CANONICAL_RESIDUES,
) -> Dict[str, List[Dict[str, Any]]]:
    """Every rotamer state of every residue as a CG object: its conformers' MARTINI beads, its CG bead and the
    frame that bead carries. A residue with no MARTINI side-chain bead (ALA and GLY, whose side chains dry
    MARTINI folds into the backbone bead) gets states with no bead, and so a pair free energy of exactly zero."""
    residue_map = load_martini_forcefield(str(martinize_path), "martini22")
    conformers = sidechain_conformers(Path(ff_dir) / "sidechain.h5", list(residues), Path(martinize_path))
    prior = rotamer_priors(Path(ff_dir) / "sidechain.h5")
    models: Dict[str, List[Dict[str, Any]]] = {}
    for residue in residues:
        entry = conformers[residue]
        frames = cg_bead_frames(entry)
        bead_types = residue_map[residue]
        beads = entry.get("bead_positions_nm", np.zeros((len(entry["state"]), 0, 3)))
        models[residue] = []
        for s in range(entry["n_state"]):
            take = entry["state"] == s
            models[residue].append({
                "residue": residue,
                "state": s,
                "bead_types": list(bead_types),
                "bead_charges": [infer_charge_from_atomtype(t) for t in bead_types],
                "bead_positions_nm": beads[take],
                "weight": entry["weight"][take],
                "prior": prior[residue][s],
                "cg_bead_nm": frames["position_ang"][s] * ANGSTROM_TO_NM,
                "direction": frames["direction"][s],
                "normal": frames["normal"][s],
            })
    return models


def rotamer_priors(sidechain_lib_path: Path) -> Dict[str, np.ndarray]:
    """Each state's Dunbrack prior, averaged over the library's phi/psi grid. It names the state a residue is
    most often in, which is the one a pilot reads, and it is the coverage weight `environment_coverage_sc`
    already uses, so a later burial coordinate can be taken from it without a belief-propagation cycle."""
    with h5py.File(sidechain_lib_path, "r") as h5:
        restype_order = [x.decode("ascii") for x in h5["restype_order"][:]]
        start_stop_bead = h5["rotamer_start_stop_bead"][:]
        probability = h5["rotamer_prob"][:].mean(axis=(0, 1))
    priors = {}
    for residue, (start, stop, n_bead) in zip(restype_order, start_stop_bead):
        value = probability[int(start):int(stop):int(n_bead)]
        priors[residue] = value / value.sum()
    return priors


def most_probable_state(models: Dict[str, List[Dict[str, Any]]], residue: str) -> Dict[str, Any]:
    return max(models[residue], key=lambda model: model["prior"])


def residue_model(states: List[Dict[str, Any]]) -> Dict[str, Any]:
    """A residue's rotamer states merged into one CG object at their Dunbrack priors: the conformers of every
    state together, each at its prior times its weight within the state, on one bead at their common
    centroid. It is what the long-range term reads, which runs once per residue pair where the state-resolved
    table runs once per state pair (an ARG-ARG residue pair is 36 of those). The tail the long-range term
    carries was measured to depend on the state by at most 0.2 kT (`findings.md` 4.3), which is what makes
    the prior, rather than belief propagation's marginals, enough there."""
    weight = np.concatenate([model["weight"] * float(model["prior"]) for model in states])
    bead = sum(float(model["prior"]) * model["cg_bead_nm"] for model in states) / sum(
        float(model["prior"]) for model in states)
    frame = frame_from_bead(bead / ANGSTROM_TO_NM)
    return {
        "residue": states[0]["residue"],
        "state": -1,
        "bead_types": list(states[0]["bead_types"]),
        "bead_charges": list(states[0]["bead_charges"]),
        "bead_positions_nm": np.concatenate([model["bead_positions_nm"] for model in states]),
        "weight": weight / weight.sum(),
        "prior": 1.0,
        "cg_bead_nm": frame["position_ang"][0] * ANGSTROM_TO_NM,
        "direction": frame["direction"][0],
        "normal": frame["normal"][0],
    }


def bead_reach_nm(model: Dict[str, Any]) -> float:
    """The farthest a MARTINI bead of any conformer of the state sits from its CG bead. Past the sum of the two
    side chains' reaches plus the 1.2 nm nonbonded cutoff, the pair free energy is exactly zero."""
    if model["bead_positions_nm"].shape[1] == 0:
        return 0.0
    return float(np.linalg.norm(model["bead_positions_nm"] - model["cg_bead_nm"], axis=-1).max())


def pair_cutoff_nm(model_a: Dict[str, Any], model_b: Dict[str, Any]) -> float:
    return NONBONDED_CUTOFF_NM + bead_reach_nm(model_a) + bead_reach_nm(model_b)


def pair_free_energy_kj_mol(
    model_a: Dict[str, Any],
    model_b: Dict[str, Any],
    rotation: np.ndarray,
    origin_nm: np.ndarray,
    pair_params: Dict[Tuple[str, str], Dict[str, float]],
    kbt_kj_mol: float,
    chunk_poses: int = 2048,
) -> np.ndarray:
    """The pair free energy (kJ/mol) at each relative pose, Boltzmann-summed over both states' conformers.

    `rotation` (n_pose, 3, 3) and `origin_nm` (n_pose, 3) carry B's backbone frame into A's: a bead at `y` in
    B's frame sits at `rotation @ y + origin_nm` in A's.
    """
    rotation = np.asarray(rotation, dtype=np.float64)
    origin_nm = np.asarray(origin_nm, dtype=np.float64)
    beads_a = model_a["bead_positions_nm"]
    beads_b = model_b["bead_positions_nm"]
    if beads_a.shape[1] == 0 or beads_b.shape[1] == 0:
        return np.zeros(len(rotation))

    params = bead_pair_parameters(model_a["bead_types"], model_a["bead_charges"],
                                  model_b["bead_types"], model_b["bead_charges"], pair_params)
    log_weight = (np.log(model_a["weight"])[:, None] + np.log(model_b["weight"])[None, :])
    log_norm = logsumexp(log_weight)

    out = np.empty(len(rotation))
    for lo in range(0, len(rotation), chunk_poses):
        hi = min(lo + chunk_poses, len(rotation))
        moved = np.einsum("nij,dbj->ndbi", rotation[lo:hi], beads_b) + origin_nm[lo:hi, None, None, :]
        energy = np.zeros((hi - lo, len(beads_a), len(beads_b)))
        for i, j, sigma, epsilon, charge_product in params:
            dist = np.linalg.norm(beads_a[None, :, None, i, :] - moved[:, None, :, j, :], axis=-1)
            energy += pair_energy_kj_mol(dist, sigma, epsilon, charge_product)
        out[lo:hi] = -kbt_kj_mol * (logsumexp(-energy / kbt_kj_mol + log_weight, axis=(1, 2)) - log_norm)
    return out


def random_poses(
    model_a: Dict[str, Any],
    model_b: Dict[str, Any],
    count: int,
    radius_nm: float,
    rng: np.random.Generator,
) -> Tuple[np.ndarray, np.ndarray]:
    """B's orientation uniform on SO(3) and its CG bead uniform in the ball of `radius_nm` about A's."""
    rotation = Rotation.random(count, random_state=rng).as_matrix()
    offset = rng.standard_normal((count, 3))
    offset *= (radius_nm * rng.random(count) ** (1.0 / 3.0) / np.linalg.norm(offset, axis=1))[:, None]
    origin = model_a["cg_bead_nm"] + offset - np.einsum("nij,j->ni", rotation, model_b["cg_bead_nm"])
    return rotation, origin


def pose_coordinates(
    model_a: Dict[str, Any],
    model_b: Dict[str, Any],
    rotation: np.ndarray,
    origin_nm: np.ndarray,
) -> Dict[str, np.ndarray]:
    """The six coordinates of the relative pose of two framed beads (`upside3.md` 7.4, form F4): the distance,
    each bead's polar angle and azimuth to the line between them, and the twist between the two directions.
    Angles are returned as the cosines the spline tables read, azimuths in radians on [-pi, pi)."""
    bead_b = np.einsum("nij,j->ni", rotation, model_b["cg_bead_nm"]) + origin_nm
    displacement = bead_b - model_a["cg_bead_nm"]
    distance_nm = np.linalg.norm(displacement, axis=1)
    if distance_nm.min() <= 0.0:
        raise ValueError("two CG beads coincide, so the pose has no direction")
    line = displacement / distance_nm[:, None]
    direction_b = np.einsum("nij,j->ni", rotation, model_b["direction"])
    normal_b = np.einsum("nij,j->ni", rotation, model_b["normal"])
    return {
        "distance_nm": distance_nm,
        "cos_polar_a": line @ model_a["direction"],
        "cos_polar_b": -(line * direction_b).sum(1),
        "cos_twist": direction_b @ model_a["direction"],
        "azimuth_a": _azimuth(line, model_a["direction"][None, :], model_a["normal"][None, :]),
        "azimuth_b": _azimuth(-line, direction_b, normal_b),
    }


def _azimuth(line: np.ndarray, direction: np.ndarray, normal: np.ndarray) -> np.ndarray:
    """The angle of `line` about `direction`, measured from `normal`."""
    y = np.cross(direction, normal)
    return np.arctan2((line * y).sum(-1), (line * normal).sum(-1))


def radial_free_energy_kj_mol(
    model_a: Dict[str, Any],
    model_b: Dict[str, Any],
    distances_nm: np.ndarray,
    pair_params: Dict[Tuple[str, str], Dict[str, float]],
    kbt_kj_mol: float,
    orientation_count: int,
    rng: np.random.Generator,
) -> np.ndarray:
    """The pair free energy at each centre-to-centre distance with the orientations integrated out: the
    isotropic part V_iso of the pair table, and the potential of mean force a radial association integral
    reads."""
    rotation = Rotation.random(orientation_count, random_state=rng).as_matrix()
    line = rng.standard_normal((orientation_count, 3))
    line /= np.linalg.norm(line, axis=1)[:, None]
    moved_bead = np.einsum("nij,j->ni", rotation, model_b["cg_bead_nm"])
    out = np.empty(len(distances_nm))
    for k, distance in enumerate(distances_nm):
        origin = model_a["cg_bead_nm"] + float(distance) * line - moved_bead
        energy = pair_free_energy_kj_mol(model_a, model_b, rotation, origin, pair_params, kbt_kj_mol)
        out[k] = -kbt_kj_mol * (logsumexp(-energy / kbt_kj_mol) - math.log(orientation_count))
    return out


def association_constant_m_inv(
    distances_nm: np.ndarray,
    free_energy_kj_mol: np.ndarray,
    kbt_kj_mol: float,
) -> Tuple[float, float]:
    """The association constant (M^-1) of a pair whose potential of mean force is `free_energy_kj_mol`, by the
    two conventions in use: the bound-state volume integral of the Boltzmann factor, and the excess
    (Kirkwood-Buff) integral that subtracts the ideal-gas volume. They differ by the volume of the integration
    sphere, which is why a reported constant is only comparable alongside its convention."""
    factor = np.exp(-np.asarray(free_energy_kj_mol) / kbt_kj_mol)
    shell = 4.0 * np.pi * np.asarray(distances_nm) ** 2
    bound = np.trapezoid(shell * factor, distances_nm)
    excess = np.trapezoid(shell * (factor - 1.0), distances_nm)
    return bound * LITRE_PER_MOL_PER_NM3, excess * LITRE_PER_MOL_PER_NM3


def _bu2_association_checks(pair_params, kbt_kj_mol: float, step_nm: float = 1.0e-4) -> None:
    print("BU2 exposed checks: association constants of single-bead analogues (M^-1)")
    print("  %-24s %-9s %8s %8s %8s" % ("pair", "beads", "bound", "excess", "experiment"))
    distances = np.arange(step_nm, NONBONDED_CUTOFF_NM + 0.5 * step_nm, step_nm)
    for name, type_a, charge_a, type_b, charge_b, experiment in BU2_ASSOCIATION_CHECKS:
        params = pair_params.get((type_a, type_b)) or pair_params.get((type_b, type_a))
        energy = pair_energy_kj_mol(distances, params["sigma_nm"], params["epsilon_kj_mol"],
                                    charge_a * charge_b)
        bound, excess = association_constant_m_inv(distances, energy, kbt_kj_mol)
        print("  %-24s %-9s %8.2f %8.2f %8.2f" % (name, f"{type_a}-{type_b}", bound, excess, experiment))


TAIL_REPORT_PAIRS = (("SER", "THR"), ("LEU", "ILE"), ("PHE", "PHE"), ("TYR", "LEU"),
                     ("TRP", "TRP"), ("ARG", "ASP"), ("LYS", "GLU"), ("ARG", "PHE"))
TAIL_PROBE_ANG = (7.0, 9.0, 11.0)


def _tail_report(models, pair_params, kbt_kj_mol: float, rng: np.random.Generator,
                 orientations: int = 2000) -> None:
    """What the CG-DM pair free energy does past the engine's 7 A pair cutoff: how deep it still is, how far
    it spreads over the two side chains' rotamer states, and how far it spreads over orientations at one
    distance. A tail that is deep but flat in both can be carried by a cheaper long-range term than the full
    state-resolved angular table, so these three numbers are what the cutoff decision turns on."""
    probe_nm = np.asarray(TAIL_PROBE_ANG) * ANGSTROM_TO_NM
    print("\nThe tail past the engine's %.1f A pair cutoff (kJ/mol; kT = %.3f)"
          % (ENGINE_PAIR_CUTOFF_ANG, kbt_kj_mol))
    print("  %-9s %6s | %-23s | %-23s | %-23s" % (
        "pair", "r_max", "most probable states", "spread over state pairs", "sd over orientations"))
    print("  %-9s %6s | %7s %7s %7s | %7s %7s %7s | %7s %7s %7s" % (
        "", "", *("F(%.0f A)" % r for r in TAIL_PROBE_ANG), *("%.0f A" % r for r in TAIL_PROBE_ANG),
        *("%.0f A" % r for r in TAIL_PROBE_ANG)))
    for residue_a, residue_b in TAIL_REPORT_PAIRS:
        best_a, best_b = most_probable_state(models, residue_a), most_probable_state(models, residue_b)
        cutoff = pair_cutoff_nm(best_a, best_b)
        best = radial_free_energy_kj_mol(best_a, best_b, probe_nm, pair_params, kbt_kj_mol, orientations, rng)
        over_states = np.stack([
            radial_free_energy_kj_mol(model_a, model_b, probe_nm, pair_params, kbt_kj_mol, orientations, rng)
            for model_a in models[residue_a] for model_b in models[residue_b]])
        rotation = Rotation.random(orientations, random_state=rng).as_matrix()
        line = rng.standard_normal((orientations, 3))
        line /= np.linalg.norm(line, axis=1)[:, None]
        angular = []
        for distance in probe_nm:
            origin = (best_a["cg_bead_nm"] + distance * line
                      - np.einsum("nij,j->ni", rotation, best_b["cg_bead_nm"]))
            angular.append(float(pair_free_energy_kj_mol(
                best_a, best_b, rotation, origin, pair_params, kbt_kj_mol).std()))
        print("  %-9s %5.1fA | %7.3f %7.3f %7.3f | %7.3f %7.3f %7.3f | %7.3f %7.3f %7.3f" % (
            f"{residue_a}-{residue_b}", cutoff / ANGSTROM_TO_NM, *best,
            *(over_states.max(axis=0) - over_states.min(axis=0)), *angular))


def main() -> None:
    parser = argparse.ArgumentParser(description="Derive and check the CG-DM side-chain pair free energy.")
    parser.add_argument("--force-field", required=True, help="a directory under parameters/ (e.g. ff_3.0)")
    parser.add_argument("--upside-home", type=Path, default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--seed", type=int, default=11)
    args = parser.parse_args()

    root = args.upside_home.expanduser().resolve()
    ff_dir = root / "parameters" / args.force_field
    pair_params = dry_martini_pair_params(root / "example/16.MARTINI/dryMARTINI_itp/dry_martini_v2.1.itp")
    kbt_kj_mol = temperature_up(ff_dir, DRY_MARTINI_TEMPERATURE_K) * energy_conversion_kj_per_eup(ff_dir)
    models = state_models(ff_dir, root / "py/martinize.py")
    rng = np.random.default_rng(args.seed)

    states = sum(len(v) for v in models.values())
    print("%s: %d residues, %d rotamer states, kT = %.4f kJ/mol at %.2f K"
          % (args.force_field, len(models), states, kbt_kj_mol, DRY_MARTINI_TEMPERATURE_K))
    print("No MARTINI side-chain bead, so a pair free energy of exactly zero: %s"
          % ", ".join(r for r in models if not models[r][0]["bead_types"]))
    _bu2_association_checks(pair_params, kbt_kj_mol)
    _tail_report(models, pair_params, kbt_kj_mol, rng)


if __name__ == "__main__":
    main()
