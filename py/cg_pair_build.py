#!/usr/bin/env python
"""M1.5: build the CG-DM reference side-chain pair tables.

    python py/cg_pair_build.py --force-field ff_3.0 --form F0b --out parameters/cg_dm/sidechain_pair.h5 \\
        [--pairs TRP-TRP,LEU-ILE] [--poses 30000]
    python py/cg_pair_build.py --force-field ff_3.0 --out <merged.h5> --merge <shard.h5> ...

The pair interaction is split in two, which `upside4/findings.md` 4.3, 4.5 and 4.10 measure and
`upside4/plan.md` records as the user's decision:

    E_pair = L(merged pose) + V_short(state pose)

- **`L`, the long-range term**, one F0b table per residue-type pair on the prior-merged residue bead, out to
  17.5 A. It runs once per residue pair, outside belief propagation, because past 7 A the free energy depends
  on the rotamer state by at most 0.2 kT. It spans the whole range rather than switching on at the short
  table's cutoff: the two terms read different beads, and a state's bead sits up to 3.76 A from the merged
  one (TRP), so a pose at 7 A between state beads can put the merged beads at any separation at all. A long
  table that began at 5 A would leave those poses carried by neither term, which is what the first build
  measured as a 0.27 kT residual past 7 A on a pair whose whole interaction there is weaker than that.
- **`V_short`, the short-range term**, one table per rotamer-state pair inside the engine's 7 A cutoff, in
  the form the pair's residue types take from the F0b/F4b map. It is fitted to the free energy that `L`
  leaves, at the same poses, so the two are fitted jointly rather than patched together afterwards.

Both are written in Upside units, converted once here, beside a correction of the same shape initialised to
exact zero: `E_total = E_CG_ref + dE_theta` with the physical base left auditable against this derivation.
"""

import argparse
import collections
import itertools
import math
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import h5py
import numpy as np
import torch

from cg_pair_dm import (
    CANONICAL_RESIDUES,
    dry_martini_pair_params,
    pair_cutoff_nm,
    pair_free_energy_kj_mol,
    pose_coordinates,
    random_poses,
    residue_model,
    state_models,
)
from cg_pair_forms import (
    FORM_BOUNDS_ANGULAR,
    FORM_PRODUCTS,
    KNOT_SPACING_ANG,
    RadialSpline,
    boltzmann_rms_error_kt,
    cardinal_cubic_basis,
    fit_form,
    fit_form_cross_validated,
    form_energy,
    form_splines,
    free_parameter_count,
    mean_error_kt,
    mean_square_error_kt,
    pose_features,
    product_mean,
    radial_coefficient_slices,
    relative_entropy,
    sample_poses,
    stored_coefficient_count,
    symmetrised_relative_entropy,
)
from sidechain_cg import ANGSTROM_TO_NM
from upside_units import DRY_MARTINI_TEMPERATURE_K, energy_conversion_kj_per_eup, temperature_up

SHORT_CUTOFF_ANG = 7.0
LONG_CUTOFF_ANG = 17.5
LONG_FORM = "F0b"
SAMPLE_PER_PARAMETER = 8.0
MAX_POSES = 200000


def long_radial() -> RadialSpline:
    return RadialSpline(LONG_CUTOFF_ANG)


def short_radial() -> RadialSpline:
    return RadialSpline(SHORT_CUTOFF_ANG)


def fitted_coefficients(form: str, params: List[List[torch.Tensor]],
                        radial: RadialSpline) -> np.ndarray:
    """The form's free parameters as the coefficients the engine stores, in the order `form_splines` gives:
    the isotropic radial table, then each product's radial table followed by its angular tables.

    The fit reads each product against its own angular mean (`product_mean`), which the engine does not; the
    offset that gauge leaves is folded back into the isotropic table here, so the stored vector evaluated
    through the plain spline basis gives exactly the energy that was fitted.
    """
    tables = form_splines(form, radial)
    bound = torch.tanh if FORM_BOUNDS_ANGULAR[form] else (lambda x: x)
    isotropic = radial.coefficients(params[0][0])
    for product in params[1:]:
        isotropic = isotropic - product_mean(form, product) * radial.coefficients(product[0])
    flat = [isotropic]
    for product in params[1:]:
        flat.append(radial.coefficients(product[0]))
        for table, free in zip(list(tables.values())[1:], product[1:]):
            flat.append(table.coefficients(bound(free)))
    return torch.cat(flat).detach().cpu().numpy()


def stored_coefficients(form: str, coefficients_kt: np.ndarray, radial: RadialSpline,
                        eup_per_kt: float) -> np.ndarray:
    """The fitted coefficients in the units the h5 holds, which converts the radial tables and nothing else.

    The angular tables are dimensionless, bounded in [-1, 1] by construction, and a unit conversion applied
    to them is not a conversion at all: the form is linear in the radial coefficients and multilinear in the
    rest, so scaling the whole vector by `lambda` gives `lambda V_iso + lambda^3 V_prd A1 A2` for F0b, which
    is not `lambda E`. The first build did exactly that and left every F0b angular product 11.3% short and
    every F4b product 25.8% short of what was fitted, worth 1,111 E_up at the median pose of ILE1-PRO0.
    """
    stored = np.array(coefficients_kt, dtype="f8")
    for part in radial_coefficient_slices(form, radial):
        stored[part] *= eup_per_kt
    return stored


def _grown_sample(model_a, model_b, radial, form, pair_params, kbt_kj_mol, rng, poses, cutoff_nm,
                  exchange_symmetric=False):
    """A pose sample whose effective size carries the form's parameter count, with the free energy and the
    pose coordinates of both the state beads and, for the short fit, whatever model the caller passes.

    The contact component runs to the short table's own cutoff, which is the range this sample has to make
    the table right on; past it the table is tied to zero and the long-range term carries the pair.
    """
    wanted = SAMPLE_PER_PARAMETER * free_parameter_count(form, radial, exchange_symmetric)
    for attempt in range(2):
        rotation, origin, log_weight = sample_poses(model_a, model_b, poses, cutoff_nm, pair_params,
                                                    kbt_kj_mol, rng,
                                                    contact_nm=SHORT_CUTOFF_ANG * ANGSTROM_TO_NM)
        reference = torch.tensor(pair_free_energy_kj_mol(model_a, model_b, rotation, origin, pair_params,
                                                         kbt_kj_mol) / kbt_kj_mol)
        log_weight = torch.tensor(log_weight)
        effective = float(1.0 / (torch.softmax(log_weight - reference, 0) ** 2).sum())
        if effective >= wanted or attempt:
            break
        poses = min(MAX_POSES, int(poses * math.ceil(wanted / effective)))
    return rotation, origin, reference, log_weight, effective, poses


def _fit(form, features, reference, log_weight, train, radial, rng, objective, max_iter,
         exchange_symmetric=False):
    if FORM_BOUNDS_ANGULAR[form]:
        return fit_form_cross_validated(form, features, reference, log_weight, train, radial, rng,
                                        objective, None, max_iter=max_iter,
                                        exchange_symmetric=exchange_symmetric)
    return fit_form(form, features, reference, log_weight, train, radial, rng, objective,
                    max_iter=max_iter, exchange_symmetric=exchange_symmetric), 0.0


def build_long_table(states_a, states_b, merged_a, merged_b, pair_params, kbt_kj_mol, rng,
                     poses, max_iter, exchange_symmetric) -> Dict[str, object]:
    """The long-range table of one residue-type pair, fitted jointly over every rotamer-state pair.

    What the long-range term must carry is the part of the free energy that every state pair shares, since
    the state-resolved short-range table carries the rest. That is not the free energy of the merged bead
    itself. A merged free energy is a log-sum-exp over state pairs, so it tracks whichever state pair is most
    attractive at that merged pose, and using it as the target makes the long table predict a contact
    interaction wherever the mean side-chain positions are close even when the actual rotamers are far apart.
    Measured on ASN-SER, whose whole interaction past 7 A is 0.055 kT, that target left 1.03 kT of error.

    The table is therefore fitted to the pooled poses of every state pair, each at its Dunbrack prior and
    each carrying its own state-resolved free energy, and **only over the poses past the short-range
    cutoff**, which are the poses where the long-range term is the whole model. Fitted over all poses
    instead, the objective puts its weight on the contact wells, which differ from one state pair to the
    next and which no table of the merged pose can follow; that fit left 3.6 kT past 7 A on TRP-TRP where
    truncating at 7 A leaves 3.0. Restricted to its own range the objective has nothing to chase but the
    tail. Poses whose state beads are far apart while the merged beads are close are in the sample with a
    target near zero, so the table learns to stay out of the short-range table's way rather than
    extrapolating into it.

    The poses are drawn uniformly on one common ball and the objective is the mean square error in kT, not
    the relative entropy the short-range tables are fitted on: past the cutoff the free energy is bounded,
    and the measure a long-range term is used on is how often a protein puts a pair at a separation, which
    grows with the shell rather than falling with the pair's own Boltzmann factor (`cg_pair_forms`,
    `mean_square_error_kt`).
    """
    radial = long_radial()
    combinations = [(a, b) for a in states_a for b in states_b]
    radius_nm = min(LONG_CUTOFF_ANG * ANGSTROM_TO_NM,
                    max(pair_cutoff_nm(a, b) for a, b in combinations))
    per_state = poses

    features, reference, log_weight = [], [], []
    for state_a, state_b in combinations:
        rotation, origin = random_poses(state_a, state_b, per_state, radius_nm, rng)
        distance_ang = pose_coordinates(state_a, state_b, rotation, origin)["distance_nm"] / ANGSTROM_TO_NM
        keep = np.flatnonzero(distance_ang > SHORT_CUTOFF_ANG)
        rotation, origin = rotation[keep], origin[keep]
        reference.append(torch.tensor(pair_free_energy_kj_mol(state_a, state_b, rotation, origin,
                                                              pair_params, kbt_kj_mol) / kbt_kj_mol))
        log_weight.append(torch.full((len(keep),), math.log(state_a["prior"] * state_b["prior"])))
        features.append(pose_features(pose_coordinates(merged_a, merged_b, rotation, origin), radial))
    features = {key: torch.cat([f[key] for f in features]) for key in features[0]}
    reference, log_weight = torch.cat(reference), torch.cat(log_weight)

    count = len(reference)
    order = torch.tensor(rng.permutation(count))
    train, test = order[: count // 2], order[count // 2:]
    params, smoothness = _fit(LONG_FORM, features, reference, log_weight, train, radial, rng,
                              mean_square_error_kt, max_iter, exchange_symmetric)
    with torch.no_grad():
        model = form_energy(LONG_FORM, params, features, test)
        null = float(mean_square_error_kt(reference[test], torch.zeros(len(test)), log_weight[test]))
        residual = float(mean_square_error_kt(reference[test], model, log_weight[test]))
    coefficients = fitted_coefficients(LONG_FORM, params, radial)
    return {
        "params": params, "radial": radial, "poses": count,
        "effective_sample_size": float(1.0 / (torch.softmax(log_weight, 0) ** 2).sum()),
        "smoothness": smoothness, "held_out": math.sqrt(residual / null) if null else 0.0,
        "rms_kt": math.sqrt(residual),
        "net_kt": mean_error_kt(reference[test], model, log_weight[test]),
        "coefficients": coefficients,
    }


def build_short_table(state_a, state_b, merged_a, merged_b, long_result, form, pair_params, kbt_kj_mol,
                      rng, poses, max_iter, exchange_symmetric) -> Dict[str, object]:
    """The short-range table of one rotamer-state pair: the free energy the long-range term leaves.

    The pose is sampled on the state beads, which is where the short table acts, and the long-range term is
    read at the same pose on the merged beads. That is well defined: a state's bead position and frame fix
    the residue's backbone placement, so one rigid motion carries both models, and the merged pose is the
    same `(rotation, origin)` read through the merged model.
    """
    radial = short_radial()
    cutoff_nm = pair_cutoff_nm(state_a, state_b)
    rotation, origin, reference, log_weight, effective, poses = _grown_sample(
        state_a, state_b, radial, form, pair_params, kbt_kj_mol, rng, poses, cutoff_nm,
        exchange_symmetric)
    coordinates = pose_coordinates(state_a, state_b, rotation, origin)
    features = pose_features(coordinates, radial)
    long_features = pose_features(pose_coordinates(merged_a, merged_b, rotation, origin),
                                  long_result["radial"])
    with torch.no_grad():
        carried = form_energy(LONG_FORM, long_result["params"], long_features, torch.arange(poses))
    beyond = torch.tensor(np.flatnonzero(
        coordinates["distance_nm"] / ANGSTROM_TO_NM > SHORT_CUTOFF_ANG))

    order = torch.tensor(rng.permutation(poses))
    train, test = order[: poses // 2], order[poses // 2:]
    params, smoothness = _fit(form, features, reference - carried, log_weight, train, radial, rng,
                              symmetrised_relative_entropy, max_iter, exchange_symmetric)
    with torch.no_grad():
        total = carried + form_energy(form, params, features, torch.arange(poses))
        null = float(relative_entropy(reference[test], torch.zeros(len(test)), log_weight[test]))
        residual = float(relative_entropy(reference[test], total[test], log_weight[test]))
    coefficients = fitted_coefficients(form, params, radial)
    return {
        "params": params, "poses": poses, "effective_sample_size": effective, "smoothness": smoothness,
        "held_out": residual / null if null else 0.0,
        "tail_rms_kt": math.sqrt(float(mean_square_error_kt(reference[beyond], carried[beyond],
                                                           log_weight[beyond]))),
        "rms_kt": boltzmann_rms_error_kt(reference[test], total[test], log_weight[test]),
        "coefficients": coefficients,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Build the CG-DM reference side-chain pair tables.")
    parser.add_argument("--force-field", required=True, help="a directory under parameters/ (e.g. ff_3.0)")
    parser.add_argument("--upside-home", type=Path, default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--form", default=None,
                        choices=sorted(f for f in FORM_PRODUCTS if FORM_BOUNDS_ANGULAR[f]),
                        help="the short-range form for every pair this run builds; which pairs need which "
                             "is decided by cg_pair_gate.py and recorded in upside4/plan.md")
    parser.add_argument("--pairs", default=None, help="residue-type pairs to build, default every one")
    parser.add_argument("--state-a", type=int, default=None,
                        help="build only the state pairs whose first bead is this rotamer state of "
                             "residue A, so one pair's fits can be spread over as many tasks as it has "
                             "states. The long-range table is fitted in every such task and comes out the "
                             "same in each, since its sample is keyed to the residue pair.")
    parser.add_argument("--poses", type=int, default=30000)
    parser.add_argument("--long-poses", type=int, default=4000,
                        help="poses per state pair, pooled for the long-range fit")
    parser.add_argument("--max-iter", type=int, default=600)
    parser.add_argument("--seed", type=int, default=17)
    parser.add_argument("--device", default="cpu",
                        help="the torch device the fit runs on; the sample and its free energy stay in numpy, "
                             "so this moves the LBFGS fit and nothing else")
    parser.add_argument("--threads", type=int, default=0,
                        help="torch CPU threads, 0 to leave torch's own default. One per fit is right when "
                             "pairs are sharded across cores, which is how the cluster job runs.")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--merge", type=Path, nargs="*", default=None,
                        help="assemble these shards into --out instead of building")
    args = parser.parse_args()

    if args.merge:
        merge_tables(args.merge, args.out)
        audit_tables(args.out)
        return
    if args.form is None:
        raise ValueError("a build needs --form; only --merge may leave it out")
    if args.threads:
        torch.set_num_threads(args.threads)
    torch.set_default_device(args.device)

    root = args.upside_home.expanduser().resolve()
    ff_dir = root / "parameters" / args.force_field
    pair_params = dry_martini_pair_params(root / "example/16.MARTINI/dryMARTINI_itp/dry_martini_v2.1.itp")
    kbt_kj_mol = temperature_up(ff_dir, DRY_MARTINI_TEMPERATURE_K) * energy_conversion_kj_per_eup(ff_dir)
    eup_per_kt = kbt_kj_mol / energy_conversion_kj_per_eup(ff_dir)

    states = state_models(ff_dir, root / "py/martinize.py")
    interacting = [r for r in CANONICAL_RESIDUES if states[r][0]["bead_positions_nm"].shape[1]]
    merged = {residue: residue_model(states[residue]) for residue in interacting}
    canonical = list(itertools.combinations_with_replacement(sorted(interacting), 2))
    wanted = ([tuple(text.split("-")) for text in args.pairs.split(",")] if args.pairs else
              list(canonical))
    unknown = [pair for pair in wanted if pair not in set(canonical)]
    if unknown:
        raise ValueError("not type pairs of the force field, in the order residue_order gives: %s"
                         % ", ".join("-".join(pair) for pair in unknown))
    chosen = {pair: args.form for pair in wanted}

    # Each fit's sample is drawn from a stream keyed to what the fit is for, never to where the pair sits in
    # this run's list. Keying it to the position made a pair's table depend on which shard built it, so the
    # same pair built alone and built inside the force field came out different, and no sharding could be
    # changed without changing the result. Keyed this way, a build is reproducible at any granularity: the
    # long table of a pair is the same table whichever of its state pairs a task was asked for, which is what
    # lets `merge_tables` take the long table from any of them.
    stream = {pair: index for index, pair in enumerate(canonical)}

    print("%-9s %-4s %7s %6s | long: held-out  RMS kT     net | total: held-out  RMS kT  past 7A | state"
          % ("pair", "form", "poses", "ESS"), flush=True)
    long_tables, short_tables = {}, {}
    for residue_a, residue_b in wanted:
        index = stream[(residue_a, residue_b)]
        form = chosen[(residue_a, residue_b)]
        long_result = build_long_table(states[residue_a], states[residue_b], merged[residue_a],
                                       merged[residue_b], pair_params, kbt_kj_mol,
                                       np.random.default_rng([args.seed, index]),
                                       args.long_poses, args.max_iter, residue_a == residue_b)
        long_tables[(residue_a, residue_b)] = stored_coefficients(
            LONG_FORM, long_result["coefficients"], long_result["radial"], eup_per_kt)
        for state_a in states[residue_a]:
            if args.state_a is not None and state_a["state"] != args.state_a:
                continue
            for state_b in states[residue_b]:
                if residue_a == residue_b and state_b["state"] < state_a["state"]:
                    continue
                short = build_short_table(state_a, state_b, merged[residue_a], merged[residue_b],
                                          long_result, form, pair_params, kbt_kj_mol,
                                          np.random.default_rng(
                                              [args.seed, index, state_a["state"], state_b["state"]]),
                                          args.poses, args.max_iter,
                                          residue_a == residue_b and state_a is state_b)
                short_tables[(residue_a, state_a["state"], residue_b, state_b["state"])] = (
                    stored_coefficients(form, short["coefficients"], short_radial(), eup_per_kt))
                print("%-9s %-4s %7d %6.0f |       %8.3f %7.3f %+7.3f |        %8.3f %7.3f %8.3f "
                      "| %d,%d"
                      % ("%s-%s" % (residue_a, residue_b), form, long_result["poses"],
                         long_result["effective_sample_size"], long_result["held_out"],
                         long_result["rms_kt"], long_result["net_kt"], short["held_out"], short["rms_kt"],
                         short["tail_rms_kt"], state_a["state"], state_b["state"]), flush=True)

    write_tables(args.out, long_tables, short_tables, chosen, interacting, states, merged)
    print("wrote %s" % args.out, flush=True)


def write_tables(path: Path, long_tables, short_tables, chosen, interacting, states, merged):
    """The reference base and a correction of the same shape initialised to exact zero.

    Every table is stored beside the index of what it is for, rather than in a square matrix over all
    types, so a run that builds part of the force field writes a file of the same shape as one that builds
    all of it and `merge_tables` is a concatenation.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    residues = sorted(interacting)
    bead_order = [(residue, state["state"]) for residue in residues for state in states[residue]]
    built = sorted(long_tables)
    with h5py.File(path, "w") as out:
        out.create_dataset("residue_order", data=np.array(residues, dtype="S3"))
        out.create_dataset("bead_order", data=np.array(
            ["%s%d" % (residue, state) for residue, state in bead_order], dtype="S6"))
        out.create_dataset("bead_offset_ang", data=np.array(
            [merged[residue]["cg_bead_nm"] / ANGSTROM_TO_NM for residue in residues], dtype="f4"))

        group = out.create_group("long")
        group.attrs["cutoff_ang"] = LONG_CUTOFF_ANG
        group.attrs["form"] = LONG_FORM
        group.create_dataset("residue_pair", data=np.array(
            [[residues.index(a), residues.index(b)] for a, b in built], dtype="i4"))
        group.create_dataset("table", data=np.array([long_tables[key] for key in built], dtype="f4"))
        group.create_dataset("correction", data=np.zeros(
            (len(built), stored_coefficient_count(LONG_FORM, long_radial())), dtype="f4"))

        group = out.create_group("short")
        group.attrs["cutoff_ang"] = SHORT_CUTOFF_ANG
        for form in sorted({chosen[key] for key in built}):
            keys = [key for key in sorted(short_tables) if chosen[(key[0], key[2])] == form]
            sub = group.create_group(form.lower())
            sub.create_dataset("bead_pair", data=np.array(
                [[bead_order.index((a, sa)), bead_order.index((b, sb))] for a, sa, b, sb in keys],
                dtype="i4").reshape(-1, 2))
            sub.create_dataset("table", data=np.array(
                [short_tables[key] for key in keys], dtype="f4").reshape(-1, _short_width(form)))
            sub.create_dataset("correction", data=np.zeros((len(keys), _short_width(form)), dtype="f4"))


def audit_tables(path: Path) -> None:
    """The two things the PMF gate cannot see, read off a built or merged file.

    `cg_pair_gate.py` casts the tables to float64 and compares energies over the poses a pair actually
    visits, so it says nothing about the size of the stored numbers themselves. A coefficient large enough
    for float32's step to reach the force, which is a derivative of those numbers rather than a value, is
    what this reports, with the table that holds it and the radius its knot sits at, since a cubic
    B-spline coefficient reaches only two knots either side and a huge one deep in the repulsive wall
    means something different from one at contact.

    The isotropic value at the innermost knot comes with it, but it is counted only for the short tables.
    A negative one there is not a defect in the long table and the count would be noise: the long table is
    not the potential at that radius, both because the short table is added to it wherever both act and
    because the two read different beads, the merged residue bead against the state bead, so one radius is
    not even one geometry. What the two sum to over real poses is the gate's business, not this.

    Neither number is a verdict. The cause of a large coefficient is the nearly flat direction the product
    gauge does not reach, and the fix for it is in the fit, never in the stored number.
    """
    width = {"long": long_radial().coefficient_count, "short": short_radial().coefficient_count}
    with h5py.File(path) as built:
        beads = [name.decode() for name in built["bead_order"][:]]
        residues = [name.decode() for name in built["residue_order"][:]]
        for group in ("long", "short/f0b", "short/f4b"):
            if group not in built:
                continue
            kind = "long" if group == "long" else "short"
            count = width[kind]
            table = np.asarray(built["%s/table" % group][:], dtype="f8")
            index = built["%s/%s" % (group, "residue_pair" if kind == "long" else "bead_pair")][:]
            names = residues if kind == "long" else beads
            label = ["%s-%s" % (names[i], names[j]) for i, j in index]
            biggest = np.max(np.abs(table), axis=1)
            inner = table[:, :count] @ cardinal_cubic_basis(
                np.array([1.0]), count).cpu().numpy()[0]
            worst = int(np.argmax(biggest))
            knot = int(np.argmax(np.abs(table[worst]))) % count
            print("%-9s %4d tables | max|coef| median %8.3g p99 %8.3g max %8.3g on %s at knot %d, "
                  "r = %.2f A | V_iso at %.1f A: min %8.3f on %s%s"
                  % (group, len(table), np.median(biggest), np.percentile(biggest, 99),
                     biggest[worst], label[worst], knot, knot * KNOT_SPACING_ANG,
                     KNOT_SPACING_ANG, np.min(inner), label[int(np.argmin(inner))],
                     "" if kind == "long" else ", %d not positive"
                     % len(np.flatnonzero(inner <= 0.0))), flush=True)
            if kind != "long":
                attractive = np.flatnonzero(inner <= 0.0)
                if len(attractive):
                    print("    attractive at the innermost knot: %s"
                          % ", ".join(label[row] for row in attractive[:8]), flush=True)


def merge_tables(shards: Sequence[Path], path: Path) -> None:
    """One force field from the shards a parallel build wrote, with every type pair accounted for.

    Later shards replace earlier ones pair by pair, so a repair that rebuilds a few type pairs is merged by
    naming it last rather than by rebuilding everything beside it. A later shard may also change a pair's
    form, which is how the PMF gate's verdict is applied: the whole force field is built on F0b, gated, and
    the pairs over the cut are rebuilt on F4b and named last. The pair then leaves `short/f0b` and appears
    in `short/f4b`, because a bead pair with a table under both forms would be counted twice by the engine.
    """
    groups = ("long", "short/f0b", "short/f4b")
    held: Dict[str, Dict[Tuple[int, int], Tuple[str, np.ndarray, np.ndarray]]] = {
        "long": {}, "short": {}}
    attrs: Dict[str, Dict[str, object]] = {}
    with h5py.File(shards[0]) as first:
        residues = [name.decode() for name in first["residue_order"][:]]
        beads = [name.decode() for name in first["bead_order"][:]]
        header = {name: first[name][:] for name in ("residue_order", "bead_order", "bead_offset_ang")}
    for shard in shards:
        with h5py.File(shard) as source:
            for group in ("long", "short"):
                if group in source:
                    attrs.setdefault(group, {}).update(source[group].attrs)
            for group in groups:
                if group not in source:
                    continue
                kind = "long" if group == "long" else "short"
                index = source["%s/%s" % (group, "residue_pair" if kind == "long" else "bead_pair")][:]
                table = source["%s/table" % group][:]
                correction = source["%s/correction" % group][:]
                for row, pair in enumerate(index):
                    held[kind][tuple(pair)] = (group, table[row], correction[row])

    want = {"long": {(i, j) for i in range(len(residues)) for j in range(i, len(residues))},
            "short": {(i, j) for i in range(len(beads)) for j in range(i, len(beads))}}
    for kind in ("long", "short"):
        missing = want[kind] - set(held[kind])
        if missing:
            raise ValueError("%d %s pairs of %d have no table, the first being %s"
                             % (len(missing), "residue" if kind == "long" else "bead",
                                len(want[kind]), sorted(missing)[:4]))

    with h5py.File(path, "w") as out:
        for name, value in header.items():
            out.create_dataset(name, data=value)
        for group in groups:
            kind = "long" if group == "long" else "short"
            pairs = sorted(pair for pair, (where, _, _) in held[kind].items() if where == group)
            if not pairs:
                continue
            written = out.create_group(group)
            written.create_dataset("residue_pair" if kind == "long" else "bead_pair",
                                   data=np.array(pairs, dtype="i4"))
            for slot, name in ((1, "table"), (2, "correction")):
                written.create_dataset(name, data=np.array([held[kind][pair][slot] for pair in pairs],
                                                           dtype="f4"))
        for group, value in attrs.items():
            out.require_group(group).attrs.update(value)
    forms = collections.Counter(where for where, _, _ in held["short"].values())
    print("merged %d shards into %s: %d residue pairs, %d bead pairs (%s)"
          % (len(shards), path, len(held["long"]), len(held["short"]),
             ", ".join("%s %d" % (where.split("/")[1], count) for where, count in sorted(forms.items()))),
          flush=True)


def _short_width(form: str) -> int:
    """The coefficients one short-range table of this form holds. The long-range table spans 17.5 A rather
    than 7 A, so it is wider and is sized from `long_radial` where it is written."""
    return stored_coefficient_count(form, short_radial())


if __name__ == "__main__":
    main()
