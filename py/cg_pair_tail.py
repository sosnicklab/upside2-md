"""Where the long-range CG-DM table can be truncated.

The pair interaction is split in two (`upside4/plan.md`): a state-resolved table inside the engine's 7 A
side-chain cutoff, and one table per residue-type pair on the prior-merged bead past it, outside belief
propagation. The merged bead reaches farther than any single state's, so the free energy is nonzero out to
24.6 A for TRP-TRP, and the long table has to end somewhere. This measures where, by the only quantity that
matters: the largest pair free energy that truncation throws away.

The shells are sampled at equal weight in r rather than uniformly in the ball, because the question is the
worst case in each shell and a volume-weighted sample puts almost nothing in the near ones.
"""

import argparse
import math
from pathlib import Path
from typing import Dict

import numpy as np
from scipy.spatial.transform import Rotation

from cg_pair_dm import (
    CANONICAL_RESIDUES,
    dry_martini_pair_params,
    pair_cutoff_nm,
    pair_free_energy_kj_mol,
    residue_model,
    state_models,
)
from sidechain_cg import ANGSTROM_TO_NM
from upside_units import DRY_MARTINI_TEMPERATURE_K, energy_conversion_kj_per_eup, temperature_up

SHELL_WIDTH_ANG = 0.7
LONG_START_ANG = 5.0


def shell_extremes_kj_mol(model_a, model_b, edges_nm, pair_params, kbt_kj_mol, rng,
                          orientations: int = 400) -> Dict[str, np.ndarray]:
    """The most attractive, most repulsive and mean pair free energy in each spherical shell, over
    orientations uniform on SO(3) and centres uniform in the shell."""
    lowest, highest, mean = [], [], []
    for inner, outer in zip(edges_nm[:-1], edges_nm[1:]):
        rotation = Rotation.random(orientations, random_state=rng).as_matrix()
        line = rng.standard_normal((orientations, 3))
        line /= np.linalg.norm(line, axis=1)[:, None]
        radius = (inner ** 3 + (outer ** 3 - inner ** 3) * rng.random(orientations)) ** (1.0 / 3.0)
        origin = (model_a["cg_bead_nm"] + radius[:, None] * line
                  - np.einsum("nij,j->ni", rotation, model_b["cg_bead_nm"]))
        energy = pair_free_energy_kj_mol(model_a, model_b, rotation, origin, pair_params, kbt_kj_mol)
        lowest.append(energy.min())
        highest.append(energy.max())
        mean.append(energy.mean())
    return {"lowest": np.array(lowest), "highest": np.array(highest), "mean": np.array(mean)}


def truncation_distance_ang(edges_ang: np.ndarray, extremes: Dict[str, np.ndarray],
                            tolerance_kj_mol: float) -> float:
    """The smallest shell edge past which no pose of any outer shell exceeds the tolerance in magnitude."""
    worst = np.maximum(np.abs(extremes["lowest"]), np.abs(extremes["highest"]))
    beyond = np.maximum.accumulate(worst[::-1])[::-1]
    inside = np.flatnonzero(beyond > tolerance_kj_mol)
    return float(edges_ang[inside[-1] + 1]) if len(inside) else float(edges_ang[0])


def main() -> None:
    parser = argparse.ArgumentParser(description="Where the long-range CG-DM table can be truncated.")
    parser.add_argument("--force-field", required=True, help="a directory under parameters/ (e.g. ff_3.0)")
    parser.add_argument("--upside-home", type=Path, default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--tolerance-kt", type=float, default=0.05)
    parser.add_argument("--orientations", type=int, default=400)
    parser.add_argument("--seed", type=int, default=7)
    parser.add_argument("--out", type=Path, default=None)
    args = parser.parse_args()

    root = args.upside_home.expanduser().resolve()
    ff_dir = root / "parameters" / args.force_field
    pair_params = dry_martini_pair_params(root / "example/16.MARTINI/dryMARTINI_itp/dry_martini_v2.1.itp")
    kbt_kj_mol = temperature_up(ff_dir, DRY_MARTINI_TEMPERATURE_K) * energy_conversion_kj_per_eup(ff_dir)
    tolerance = args.tolerance_kt * kbt_kj_mol

    states = state_models(ff_dir, root / "py/martinize.py")
    merged = {residue: residue_model(states[residue]) for residue in CANONICAL_RESIDUES
              if states[residue][0]["bead_positions_nm"].shape[1]}
    residues = sorted(merged)

    lines = ["kT = %.4f kJ/mol, tolerance %.3f kT = %.4f kJ/mol, shells of %.1f A"
             % (kbt_kj_mol, args.tolerance_kt, tolerance, SHELL_WIDTH_ANG),
             "%-9s %7s %7s %9s %9s %9s" % ("pair", "support", "cut", "F(9A)", "F(13A)", "F(17A)")]
    print("\n".join(lines), flush=True)
    worst_cut, worst_pair = 0.0, ""
    for index, residue_a in enumerate(residues):
        for residue_b in residues[index:]:
            model_a, model_b = merged[residue_a], merged[residue_b]
            support_nm = pair_cutoff_nm(model_a, model_b)
            support_ang = support_nm / ANGSTROM_TO_NM
            count = int(math.ceil((support_ang - LONG_START_ANG) / SHELL_WIDTH_ANG))
            edges_ang = LONG_START_ANG + SHELL_WIDTH_ANG * np.arange(count + 1)
            rng = np.random.default_rng([args.seed, index, residues.index(residue_b)])
            extremes = shell_extremes_kj_mol(model_a, model_b, edges_ang * ANGSTROM_TO_NM, pair_params,
                                             kbt_kj_mol, rng, args.orientations)
            cut = truncation_distance_ang(edges_ang, extremes, tolerance)
            if cut > worst_cut:
                worst_cut, worst_pair = cut, "%s-%s" % (residue_a, residue_b)
            probe = [extremes["mean"][min(int((r - LONG_START_ANG) / SHELL_WIDTH_ANG), count - 1)]
                     for r in (9.0, 13.0, 17.0)]
            line = "%-9s %6.1fA %6.1fA %9.4f %9.4f %9.4f" % (
                "%s-%s" % (residue_a, residue_b), support_ang, cut, *probe)
            lines.append(line)
            print(line, flush=True)
    lines.append("longest: %s at %.1f A" % (worst_pair, worst_cut))
    print(lines[-1], flush=True)
    if args.out:
        args.out.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
