#!/usr/bin/env python
"""The acceptance gate for a built CG-DM pair force field, read against its own derivation.

    python py/cg_pair_gate.py --force-field ff_3.0 --table parameters/cg_dm/sidechain_pair.h5 \\
        [--shard 0 --shards 9] [--pairs TRP0-TRP0,ARG3-ARG3] [--over 1.5]

A fit's held-out residual says how well the table reproduces the poses it was fitted on, and a search for
the pose where the table is deepest says what the table allows somewhere. Neither is the error a simulation
feels. This gate reads the two statistics that are, shell by shell in the distance between the two state
beads:

- **`W`, the potential of mean force**, `-kT ln <exp(-E/kT)>` over uniform orientations at that separation.
  It is what sets the pair's radial distribution. Being an average over orientations it ignores a narrow
  repulsive cone the table cannot represent, which is what a pose-wise search cannot do: ASN0-MET2's table
  is 13.4 kT above its derivation at the pose it likes best and 0.004 kT away from it in `W`.
- **`p_clash`, the fraction of orientations above 10 kT**, the repulsive side of the same sample: how much
  of the orientation space the derivation forbids against how much the table forbids.

The columns, in kT and A:

- `r_min W_ref W_err`  the derivation's own radial minimum, its depth, and the table's error there: where
  the pair sits and whether the table puts it there.
- `W_max at_r`  the largest error anywhere the derivation's PMF is within 4 kT of its minimum, the range a
  simulation visits, and the separation it falls at.
- `deep at_deep`  how far the table's own PMF minimum falls below the derivation at the same separation.
  This is the direction that destroys a run: a well the pair does not have. The pre-repair Lys-carboxylate
  tables read -25.1 kT here.
- `clash clash_model at_clash`  the largest gap in forbidden orientation fraction, and where it falls.

`--over` prints instead the residue-type pairs whose worst bead pair exceeds a cut in `W_max`, as the
`--pairs` list that rebuilds them under the richer form.
"""

import argparse
import collections
from pathlib import Path
from typing import Dict, List

import h5py
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.special import logsumexp

from cg_pair_dm import (
    CANONICAL_RESIDUES,
    dry_martini_pair_params,
    pair_cutoff_nm,
    pair_free_energy_kj_mol,
    pose_coordinates,
    residue_model,
    state_models,
)
from cg_pair_forms import FORM_PRODUCTS, RadialSpline, stored_table_energy
from sidechain_cg import ANGSTROM_TO_NM
from upside_units import DRY_MARTINI_TEMPERATURE_K, energy_conversion_kj_per_eup, temperature_up

PER_SHELL = 4000
SHELL_ANG = 0.35
CLASH_KT = 10.0
VISITED_KT = 4.0
SEED = 20261229


def shell_poses(model_a, model_b, count, low_nm, high_nm, rng):
    """Poses uniform in the ball's measure inside one shell: every orientation equally likely, the distance
    between the two CG beads distributed as the shell's own volume."""
    rotation = Rotation.random(count, random_state=rng).as_matrix()
    offset = rng.standard_normal((count, 3))
    radius = (low_nm ** 3 + (high_nm ** 3 - low_nm ** 3) * rng.random(count)) ** (1.0 / 3.0)
    offset *= (radius / np.linalg.norm(offset, axis=1))[:, None]
    origin = model_a["cg_bead_nm"] + offset - np.einsum("nij,j->ni", rotation, model_b["cg_bead_nm"])
    return rotation, origin


def load_force_field(table_path: Path, ff_dir: Path, root: Path) -> Dict[str, object]:
    """The built tables beside everything the derivation needs to be evaluated at the same pose.

    The tables stay exactly as the h5 holds them, with their radial coefficients in E_up, and `kt_per_eup`
    converts the energy they give. Scaling the coefficients instead hides a conversion defect in the
    builder: the whole stored vector divided by the same factor the builder multiplied it by is
    self-consistent with the fit whatever the engine would read from the file.
    """
    pair_params = dry_martini_pair_params(root / "example/16.MARTINI/dryMARTINI_itp/dry_martini_v2.1.itp")
    kbt_kj_mol = temperature_up(ff_dir, DRY_MARTINI_TEMPERATURE_K) * energy_conversion_kj_per_eup(ff_dir)
    kt_per_eup = energy_conversion_kj_per_eup(ff_dir) / kbt_kj_mol
    states = state_models(ff_dir, root / "py/martinize.py")
    interacting = [r for r in CANONICAL_RESIDUES if states[r][0]["bead_positions_nm"].shape[1]]
    merged = {residue: residue_model(states[residue]) for residue in interacting}

    with h5py.File(table_path) as source:
        residues = [name.decode() for name in source["residue_order"][:]]
        beads = [name.decode() for name in source["bead_order"][:]]
        long_radial = RadialSpline(float(source["long"].attrs["cutoff_ang"]))
        short_radial = RadialSpline(float(source["short"].attrs["cutoff_ang"]))
        long_form = source["long"].attrs["form"]
        long_table = source["long/table"][:].astype("f8")
        long_of = {(residues[a], residues[b]): k
                   for k, (a, b) in enumerate(source["long/residue_pair"][:])}
        named = {name.lower(): name for name in FORM_PRODUCTS}
        short = {}
        for form in source["short"]:
            pairs = source["short/%s/bead_pair" % form][:]
            tables = source["short/%s/table" % form][:].astype("f8")
            for k, (a, b) in enumerate(pairs):
                short[(beads[a], beads[b])] = (named[form], tables[k])
    return {"pair_params": pair_params, "kbt_kj_mol": kbt_kj_mol, "states": states, "merged": merged,
            "kt_per_eup": kt_per_eup,
            "long_form": long_form, "long_table": long_table, "long_of": long_of, "short": short,
            "long_radial": long_radial, "short_radial": short_radial}


def shell_profile(field, name: str, per_shell: int = PER_SHELL, seed: int = SEED) -> np.ndarray:
    """One row per shell: `r, W_model, W_reference, p_clash_model, p_clash_reference`."""
    left, right = name.split("-")
    residue_a, state_a = left[:3], int(left[3:])
    residue_b, state_b = right[:3], int(right[3:])
    if (left, right) not in field["short"]:
        left, right = right, left
        residue_a, state_a, residue_b, state_b = residue_b, state_b, residue_a, state_a
    model_a, model_b = field["states"][residue_a][state_a], field["states"][residue_b][state_b]
    form, short_table = field["short"][(left, right)]
    long_table = field["long_table"][field["long_of"][(residue_a, residue_b)]]

    cutoff_ang = pair_cutoff_nm(model_a, model_b) / ANGSTROM_TO_NM
    rng = np.random.default_rng(seed)
    rows = []
    for low in np.arange(SHELL_ANG, cutoff_ang, SHELL_ANG):
        rotation, origin = shell_poses(model_a, model_b, per_shell, low * ANGSTROM_TO_NM,
                                       (low + SHELL_ANG) * ANGSTROM_TO_NM, rng)
        state_pose = pose_coordinates(model_a, model_b, rotation, origin)
        merged_pose = pose_coordinates(field["merged"][residue_a], field["merged"][residue_b],
                                       rotation, origin)
        model = field["kt_per_eup"] * (
            stored_table_energy(field["long_form"], long_table, field["long_radial"], merged_pose)
            + stored_table_energy(form, short_table, field["short_radial"], state_pose))
        reference = (pair_free_energy_kj_mol(model_a, model_b, rotation, origin, field["pair_params"],
                                             field["kbt_kj_mol"]) / field["kbt_kj_mol"])
        rows.append([low + 0.5 * SHELL_ANG,
                     -(logsumexp(-model) - np.log(len(model))),
                     -(logsumexp(-reference) - np.log(len(reference))),
                     float((model > CLASH_KT).mean()), float((reference > CLASH_KT).mean())])
    return np.array(rows)


def gate_row(profile: np.ndarray) -> Dict[str, float]:
    distance, w_model, w_reference, clash_model, clash_reference = profile.T
    error = w_model - w_reference
    bottom = int(np.argmin(w_reference))
    visited = np.flatnonzero(w_reference <= w_reference[bottom] + VISITED_KT)
    worst = visited[int(np.argmax(np.abs(error[visited])))]
    sunk = int(np.argmin(w_model))
    hole = int(np.argmax(clash_reference - clash_model))
    return {"r_min": distance[bottom], "W_ref": w_reference[bottom], "W_err": error[bottom],
            "W_max": error[worst], "at_r": distance[worst],
            "deep": error[sunk], "at_deep": distance[sunk],
            "clash": clash_reference[hole], "clash_model": clash_model[hole], "at_clash": distance[hole]}


COLUMNS = ("r_min", "W_ref", "W_err", "W_max", "at_r", "deep", "at_deep", "clash", "clash_model",
           "at_clash")


def main() -> None:
    parser = argparse.ArgumentParser(description="Gate a built CG-DM pair force field on its PMF.")
    parser.add_argument("--force-field", required=True, help="a directory under parameters/ (e.g. ff_3.0)")
    parser.add_argument("--upside-home", type=Path, default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--table", type=Path, required=True)
    parser.add_argument("--pairs", default=None, help="bead pairs to gate, default every one")
    parser.add_argument("--shard", type=int, default=0)
    parser.add_argument("--shards", type=int, default=1)
    parser.add_argument("--poses", type=int, default=PER_SHELL, help="poses per shell")
    parser.add_argument("--over", type=float, default=None,
                        help="print the residue-type pairs whose worst bead pair exceeds this error, in "
                             "either direction and at either the worst visited shell or the model's own "
                             "minimum")
    args = parser.parse_args()

    root = args.upside_home.expanduser().resolve()
    field = load_force_field(args.table, root / "parameters" / args.force_field, root)
    names: List[str] = (args.pairs.split(",") if args.pairs else
                        ["%s-%s" % pair for pair in sorted(field["short"])])
    names = [name for k, name in enumerate(names) if k % args.shards == args.shard]

    worst: Dict[str, float] = collections.defaultdict(lambda: -np.inf)
    if args.over is None:
        print("# pair " + " ".join(COLUMNS), flush=True)
    for name in names:
        row = gate_row(shell_profile(field, name, per_shell=args.poses))
        left, right = name.split("-")
        pair = "-".join(sorted((left[:3], right[:3])))
        worst[pair] = max(worst[pair], abs(row["W_max"]), abs(row["deep"]))
        if args.over is None:
            print(name + " " + " ".join("%.3f" % row[column] for column in COLUMNS), flush=True)
    if args.over is not None:
        print(",".join(sorted(pair for pair, value in worst.items() if value > args.over)), flush=True)


if __name__ == "__main__":
    main()
