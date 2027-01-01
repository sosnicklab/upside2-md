#!/usr/bin/env python
"""The invariants of a built CG-DM pair table, as the engine will read it.

    source .venv/bin/activate && python -m pytest tests/test_cg_pair_tables.py

`test_cg_pair_dm.py` checks the derivation the tables are fitted to. These check the tables themselves:
that the stored coefficients mean in E_up what the fit meant in kT, that an azimuth cannot make a force
diverge where it is undefined, that a pair of identical beads carries one energy rather than two, and that
the fit cannot send a radial table to infinity along a direction the energy does not see. Each is a defect
the first build shipped, measured in `upside4/findings.md` 4.16.
"""

import re
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest
import torch

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "py"))

import cg_pair_dm as cg  # noqa: E402
from cg_pair_build import (  # noqa: E402
    fitted_coefficients,
    long_radial,
    short_radial,
    stored_coefficients,
)
from cg_pair_forms import (  # noqa: E402
    ANGULAR_TABLES,
    FORM_PRODUCTS,
    AZIMUTH_COEFFICIENTS,
    COSINE_COEFFICIENTS,
    KNOT_SPACING_ANG,
    _initial_parameters,
    angular_design,
    cardinal_cubic_basis,
    fit_form,
    form_energy,
    free_parameter_count,
    mean_square_error_kt,
    pose_features,
    radial_coefficient_slices,
    stored_coefficient_count,
    stored_table_energy,
)
from sidechain_cg import ANGSTROM_TO_NM  # noqa: E402

SEED = 20261230
FORMS = ("F0b", "F4b")


def synthetic_table(form, radial, rng):
    """A coefficient vector of the shape the h5 holds, angular tables inside [-1, 1] as the bound keeps
    them and radial tables at the scale a real one reaches."""
    stored = np.zeros(stored_coefficient_count(form, radial))
    angular = rng.uniform(-1.0, 1.0, len(stored))
    radial_at = radial_coefficient_slices(form, radial)
    stored[:] = angular
    for part in radial_at:
        stored[part] = rng.uniform(-40.0, 40.0, part.stop - part.start)
    return stored


def pole_coordinates(polar_a, azimuth, count=1, distance_ang=3.5):
    """The six pose coordinates built straight from Cartesian geometry, so a test can sit a pose exactly on
    bead a's pole and turn the azimuth there."""
    polar_a = np.broadcast_to(np.asarray(polar_a, dtype=float), (count,))
    azimuth = np.broadcast_to(np.asarray(azimuth, dtype=float), (count,))
    direction_a = np.array([0.0, 0.0, 1.0])
    normal_a = np.array([1.0, 0.0, 0.0])
    sine = np.sqrt(np.clip(1.0 - polar_a ** 2, 0.0, None))
    line = np.stack([sine * np.cos(azimuth), sine * np.sin(azimuth), polar_a], 1)
    direction_b = np.broadcast_to(np.array([0.0, 1.0, 0.0]), (count, 3))
    normal_b = np.broadcast_to(np.array([0.0, 0.0, 1.0]), (count, 3))
    return {
        "distance_nm": np.full(count, distance_ang * ANGSTROM_TO_NM),
        "cos_polar_a": line @ direction_a,
        "cos_polar_b": -(line * direction_b).sum(1),
        "cos_twist": direction_b @ direction_a,
        "azimuth_a": cg._azimuth(line, direction_a[None, :], normal_a[None, :]),
        "azimuth_b": cg._azimuth(-line, direction_b, normal_b),
    }


@pytest.mark.parametrize("form", FORMS)
def test_stored_coefficients_convert_only_the_radial_tables(form):
    """The h5 read directly, with no scaling of the angular tables, must give the fitted energy in E_up.

    A conversion applied to the whole vector passes a round trip that divides the whole vector back, which
    is how the first build's gate missed it, and still gives the engine `lambda V_iso + lambda^3 V_prd A1 A2`
    on F0b and `lambda^6` on F4b's products.
    """
    rng = np.random.default_rng(SEED)
    radial = short_radial()
    in_kt = synthetic_table(form, radial, rng)
    eup_per_kt = 0.942
    stored = stored_coefficients(form, in_kt, radial, eup_per_kt)
    coordinates = pole_coordinates(rng.uniform(-0.9, 0.9, 64), rng.uniform(-np.pi, np.pi, 64), count=64)

    energy_kt = stored_table_energy(form, in_kt, radial, coordinates)
    energy_eup = stored_table_energy(form, stored, radial, coordinates)
    assert np.abs(energy_eup - eup_per_kt * energy_kt).max() < 1e-9 * max(1.0, np.abs(energy_kt).max())

    angular_slots = np.ones(len(stored), dtype=bool)
    for part in radial_coefficient_slices(form, radial):
        angular_slots[part] = False
    assert np.array_equal(stored[angular_slots], in_kt[angular_slots])
    assert np.abs(stored[~angular_slots] - eup_per_kt * in_kt[~angular_slots]).max() < 1e-12


def test_the_azimuth_factor_is_constant_at_the_poles_and_damped_as_sin_squared():
    """The azimuth factor is `cos^2(theta) P_bar + sin^2(theta) P(phi)`, so at `cos_polar = +-1` it is the
    constant `P_bar` and its variation elsewhere is exactly `sin^2(theta)` of the table's own range. That
    factor is what makes the Cartesian force finite: the azimuth's gradient grows as `1/sin(theta)` and the
    damping falls as `sin^2(theta)`, leaving `O(sin(theta))`.
    """
    rng = np.random.default_rng(SEED)
    coefficients = torch.tensor(rng.uniform(-1.0, 1.0, AZIMUTH_COEFFICIENTS))
    azimuth = np.linspace(-np.pi, np.pi, 721)[:-1]
    undamped = ANGULAR_TABLES["azimuth_a"][0].design(azimuth) @ coefficients
    full_range = float(undamped.max() - undamped.min())
    assert full_range > 0.1

    for polar in (1.0, -1.0):
        factor = angular_design("azimuth_a", {"azimuth_a": azimuth,
                                              "cos_polar_a": np.full(len(azimuth), polar)}) @ coefficients
        assert float(factor.max() - factor.min()) < 1e-12, polar

    slope = []
    for polar in (0.9, 0.99, 0.999, 0.9999):
        factor = angular_design("azimuth_a", {"azimuth_a": azimuth,
                                              "cos_polar_a": np.full(len(azimuth), polar)}) @ coefficients
        spread = float(factor.max() - factor.min())
        assert abs(spread - (1.0 - polar ** 2) * full_range) < 1e-9 * full_range, polar
        arc = 3.5 * np.sqrt(1.0 - polar ** 2)                      # the lever the azimuth turns on
        slope.append(float(np.abs(np.diff(factor)).max()) / (arc * (azimuth[1] - azimuth[0])))
    assert slope == sorted(slope, reverse=True), slope             # the force falls toward the pole


def test_f4b_contains_f0b_including_at_the_poles():
    """F4b adds a twist and two azimuths to F0b, so every F0b table has to be an F4b table: set the added
    factors to one and the energies must agree everywhere, the poles included.

    Damping the whole azimuth factor by `sin^2(theta)` broke exactly this. It sent all eight products to
    zero at `cos_polar = +-1`, leaving `V_iso(r)` to carry a tip-facing and a backbone-facing approach
    alike, and cost every one of the 31 state pairs built both ways (`upside4/findings.md` 4.17).
    """
    rng = np.random.default_rng(SEED)
    radial = short_radial()
    count = radial.coefficient_count
    flat = synthetic_table("F0b", radial, rng)

    wide = np.zeros(stored_coefficient_count("F4b", radial))
    wide[:count] = flat[:count]                                        # V_iso
    wide[count: 2 * count] = flat[count: 2 * count]                    # the first product's V_prd
    at = 2 * count
    wide[at: at + 2 * COSINE_COEFFICIENTS] = flat[2 * count:]          # A1 and A2
    at += 2 * COSINE_COEFFICIENTS
    wide[at: at + COSINE_COEFFICIENTS] = 1.0                           # twist
    at += COSINE_COEFFICIENTS
    wide[at: at + 2 * AZIMUTH_COEFFICIENTS] = 1.0                      # both azimuths
    assert at + 2 * AZIMUTH_COEFFICIENTS == count + (count + 2 * COSINE_COEFFICIENTS
                                                    + COSINE_COEFFICIENTS + 2 * AZIMUTH_COEFFICIENTS)

    coordinates = pole_coordinates(rng.uniform(-1.0, 1.0, 400), rng.uniform(-np.pi, np.pi, 400), count=400)
    coordinates["distance_nm"] = rng.uniform(1.0, 7.0, 400) * ANGSTROM_TO_NM
    narrow = stored_table_energy("F0b", flat, radial, coordinates)
    broad = stored_table_energy("F4b", wide, radial, coordinates)
    assert np.abs(broad - narrow).max() < 1e-9 * max(1.0, np.abs(narrow).max())

    for pole in (1.0, -1.0):
        at_pole = pole_coordinates(pole, np.linspace(-np.pi, np.pi, 37), count=37)
        assert np.abs(stored_table_energy("F4b", wide, radial, at_pole)
                      - stored_table_energy("F0b", flat, radial, at_pole)).max() < 1e-9
    opposite = [float(stored_table_energy("F4b", wide, radial,
                                          pole_coordinates(pole, 0.0, count=1))[0]) for pole in (1.0, -1.0)]
    assert abs(opposite[0] - opposite[1]) > 1e-3, opposite             # the two poles are not one state


@pytest.mark.parametrize("form", FORMS)
def test_homotypic_tables_are_exchange_symmetric(form):
    """Two identical beads carry no labels, so `E(i,j)` must equal `E(j,i)`. The first build left 53 of 60
    F0b and all 24 F4b homotypic tables differing.

    How the form reaches that depends on its product count, and the energy is what is asserted either way,
    not the mechanism. A one-product form has to give each product one tensor for both polar tables. An
    even-product form pairs its products instead, product `2m+1` carrying product `2m`'s tables in the
    opposite slots, which is symmetric as a sum without forcing either half to be, and so can hold a
    T-shaped dimer and its mirror. An earlier version of this test asserted the one-product mechanism for
    both forms and so would have refused the better one.
    """
    rng = np.random.default_rng(SEED)
    radial = short_radial()
    coordinates = pole_coordinates(rng.uniform(-0.95, 0.95, 256), rng.uniform(-np.pi, np.pi, 256),
                                   count=256)
    params = fit_form(form, pose_features(coordinates, radial),
                      torch.tensor(rng.normal(size=256)), torch.zeros(256), torch.arange(256), radial,
                      np.random.default_rng(SEED), mean_square_error_kt, max_iter=2,
                      exchange_symmetric=True)
    products = params[1:]
    if len(products) % 2:
        for product in products:
            assert product[2] is product[1]
        stored = fitted_coefficients(form, params, radial)
        width = COSINE_COEFFICIENTS
        for part in radial_coefficient_slices(form, radial)[1:]:
            polar_a = stored[part.stop: part.stop + width]
            polar_b = stored[part.stop + width: part.stop + 2 * width]
            assert np.abs(polar_a - polar_b).max() < 1e-12
    else:
        for m in range(0, len(products), 2):
            first, second = products[m], products[m + 1]
            assert second[0] is first[0] and second[3] is first[3]      # radial and twist, shared
            assert second[1] is first[2] and second[2] is first[1]      # polar, swapped
            assert second[4] is first[5] and second[5] is first[4]      # azimuth, swapped
            assert first[1] is not first[2]                            # and not tied inside the product
        stored = fitted_coefficients(form, params, radial)

    swapped = dict(coordinates)
    swapped["cos_polar_a"], swapped["cos_polar_b"] = coordinates["cos_polar_b"], coordinates["cos_polar_a"]
    swapped["azimuth_a"], swapped["azimuth_b"] = coordinates["azimuth_b"], coordinates["azimuth_a"]
    direct = stored_table_energy(form, stored, radial, coordinates)
    exchanged = stored_table_energy(form, stored, radial, swapped)
    assert np.abs(direct - exchanged).max() < 1e-12 * max(1.0, np.abs(direct).max())
    assert free_parameter_count(form, radial, True) < free_parameter_count(form, radial, False)


def test_the_gauge_removes_the_flat_direction_that_let_a_radial_table_diverge():
    """`V_iso + V_prd A1 A2` is exactly degenerate when the angular factor is constant: adding `t A1 A2` to
    the isotropic table and subtracting `t` from the product's leaves every energy alone, for any `t`. The
    first build walked that direction to `V_iso = +248,601 E_up` against `V_ang = -144,581` on ASN4-HIS3,
    which float32 cannot hold as a difference.

    Fitting each product against its own angular mean removes the direction at its root: a constant factor
    makes the product term identically zero, so its radial table has no gradient to grow along, rather than
    an unbounded one that cancels. The check is on the mechanism, because the walk itself takes a real
    contact-sampled fit of several hundred iterations to reproduce; the magnitudes the rebuild reaches are
    in `upside4/findings.md` 4.16.
    """
    rng = np.random.default_rng(SEED)
    radial = short_radial()
    count = 256
    coordinates = pole_coordinates(rng.uniform(-0.95, 0.95, count), rng.uniform(-np.pi, np.pi, count),
                                   count=count)
    coordinates["distance_nm"] = rng.uniform(1.0, 7.0, count) * ANGSTROM_TO_NM
    features = pose_features(coordinates, radial)
    index = torch.arange(count)

    params = _initial_parameters("F0b", radial, np.random.default_rng(SEED))
    for product in params[1:]:
        for table in product[1:]:
            with torch.no_grad():
                table.fill_(np.arctanh(0.99))
    product_radial = params[1][0]
    energy = form_energy("F0b", params, features, index)
    energy.sum().backward()
    assert float(product_radial.grad.abs().max()) < 1e-12, float(product_radial.grad.abs().max())

    with torch.no_grad():
        moved = form_energy("F0b", [[params[0][0]], [product_radial * 1.0e5] + params[1][1:]],
                            features, index)
    assert float((moved - energy.detach()).abs().max()) < 1e-9


@pytest.mark.parametrize("form", FORMS)
def test_the_stored_vector_matches_the_fit_inside_the_first_knot(form):
    """The envelope of `core_envelope` is part of the form, so the fit and the stored vector have to agree
    where it bites, not only outside it.

    The gauge is folded back in coefficient space, so an envelope on the whole product would leave that
    fold-back unpaid below the knot and this equality would fail by up to 2,654 E_up on a real table
    (`upside4/findings.md` 4.20). Damping the deviation from the product's own mean keeps it exact.
    """
    rng = np.random.default_rng(SEED)
    radial = short_radial()
    count = 512
    coordinates = pole_coordinates(rng.uniform(-0.98, 0.98, count), rng.uniform(-np.pi, np.pi, count),
                                   count=count)
    coordinates["distance_nm"] = np.full(count, 0.35 * ANGSTROM_TO_NM)
    params = _initial_parameters(form, radial, np.random.default_rng(SEED))
    with torch.no_grad():
        fitted = form_energy(form, params, pose_features(coordinates, radial),
                             torch.arange(count)).numpy()
    engine = stored_table_energy(form, fitted_coefficients(form, params, radial), radial, coordinates)
    assert np.abs(engine - fitted).max() < 1e-9 * max(1.0, np.abs(fitted).max())


@pytest.mark.parametrize("form", FORMS)
def test_the_tangential_force_vanishes_as_the_beads_meet(form):
    """Inside the first knot the radial spline is clamped flat, so without the envelope a product's
    orientation dependence survives at a vanishing separation and its tangential force, which carries a
    `1/r` from the unit vector's derivative, diverges (`upside4.md` findings 4.20, and 3.17 before it).

    The energy's spread over orientations at fixed `r` bounds that force by `spread / r`. The envelope
    makes the spread fall as `r^2`, so the bound falls linearly to zero instead of growing.
    """
    rng = np.random.default_rng(SEED)
    radial = short_radial()
    count = 256
    stored = synthetic_table(form, radial, rng)
    polar = rng.uniform(-0.98, 0.98, count)
    azimuth = rng.uniform(-np.pi, np.pi, count)

    def spread(distance_ang):
        coordinates = pole_coordinates(polar, azimuth, count=count, distance_ang=distance_ang)
        energy = stored_table_energy(form, stored, radial, coordinates)
        assert np.isfinite(energy).all()
        return energy.max() - energy.min()

    at_knot = spread(KNOT_SPACING_ANG)
    assert at_knot > 1.0, "the synthetic table has to depend on orientation for this to mean anything"
    radii = (0.35, 0.175, 0.0875)
    bound, undamped = [], []
    for distance_ang in radii:
        value = spread(distance_ang)
        # The clamped spline alone holds the spread at its value at the knot, so `at_knot / r` is the
        # bound without an envelope: it grows without limit. Any envelope that is `O(x^2)` replaces it
        # with one falling linearly, and `x^2 (3 - 2x) <= 3 x^2` on [0, 1].
        assert value < 3.0 * at_knot * (distance_ang / KNOT_SPACING_ANG) ** 2 * 1.01
        bound.append(value / distance_ang)
        undamped.append(at_knot / distance_ang)
    assert bound[0] > bound[1] > bound[2]
    assert undamped[0] < undamped[1] < undamped[2]
    assert bound[-1] < 0.1 * undamped[-1]


@pytest.mark.parametrize("form", FORMS)
def test_the_stored_vector_gives_back_exactly_the_fitted_energy(form):
    """The gauge lives in the fit's parameterisation and the engine reads the plain form, so the offset has
    to be folded into the isotropic table. This is the equality that makes the gate a check on the file.
    """
    rng = np.random.default_rng(SEED)
    radial = short_radial()
    count = 512
    coordinates = pole_coordinates(rng.uniform(-0.98, 0.98, count), rng.uniform(-np.pi, np.pi, count),
                                   count=count)
    coordinates["distance_nm"] = rng.uniform(1.0, 7.0, count) * ANGSTROM_TO_NM
    params = _initial_parameters(form, radial, np.random.default_rng(SEED))
    with torch.no_grad():
        fitted = form_energy(form, params, pose_features(coordinates, radial),
                             torch.arange(count)).numpy()
    engine = stored_table_energy(form, fitted_coefficients(form, params, radial), radial, coordinates)
    assert np.abs(engine - fitted).max() < 1e-9 * max(1.0, np.abs(fitted).max())


def test_every_correction_has_the_shape_of_its_table(tmp_path):
    """`dE_theta` is added to the reference table coefficient by coefficient, so a correction of a different
    width is not a correction of anything. The long table's radial span is 17.5 A against the short one's
    7 A, which is 84 coefficients against 54, and the first writer sized every correction from the short
    radial table. The check runs through `merge_tables` as well, since that is what builds the shipped file.
    """
    from cg_pair_build import LONG_FORM, merge_tables, write_tables

    radial, long_table = short_radial(), long_radial()
    residues = ["ARG", "SER"]
    states = {"ARG": [{"state": 0}, {"state": 1}], "SER": [{"state": 0}]}
    merged = {name: {"cg_bead_nm": np.zeros(3)} for name in residues}
    rng = np.random.default_rng(SEED)
    shards = []
    for index, form in enumerate(FORMS):
        pairs = [("ARG", "SER")] if form == "F0b" else [("ARG", "ARG"), ("SER", "SER")]
        long_tables = {pair: synthetic_table(LONG_FORM, long_table, rng) for pair in pairs}
        short_tables = {}
        for a, b in pairs:
            for state_a in states[a]:
                for state_b in states[b]:
                    if a == b and state_b["state"] < state_a["state"]:
                        continue
                    short_tables[(a, state_a["state"], b, state_b["state"])] = synthetic_table(
                        form, radial, rng)
        shard = tmp_path / ("shard_%d.h5" % index)
        write_tables(shard, long_tables, short_tables, {pair: form for pair in pairs}, residues, states,
                     merged)
        shards.append(shard)

    merged_path = tmp_path / "merged.h5"
    merge_tables(shards, merged_path)
    for path in shards + [merged_path]:
        with h5py.File(path) as f:
            groups = ["long"] + ["short/%s" % name for name in f["short"]]
            for group in groups:
                assert f["%s/table" % group].shape == f["%s/correction" % group].shape, (path.name, group)
                assert not f["%s/correction" % group][:].any()
    with h5py.File(merged_path) as f:
        assert f["long/table"].shape[1] == stored_coefficient_count(LONG_FORM, long_radial())


def test_a_repair_shard_moves_a_pair_between_forms(tmp_path):
    """The PMF gate promotes a pair after the force field is built, and the repair is merged onto the built
    file rather than rebuilt beside it. The promoted pair must leave `short/f0b` and arrive in `short/f4b`
    carrying the repair's coefficients: a bead pair with a table under both forms is counted twice by the
    engine, and one left behind in `f0b` is the table the gate rejected. Every pair the repair does not
    name keeps the base's table, which is what makes repairing 17 type pairs of 171 sound.
    """
    from cg_pair_build import LONG_FORM, merge_tables, write_tables

    radial, long_table = short_radial(), long_radial()
    residues = ["ARG", "SER"]
    states = {"ARG": [{"state": 0}, {"state": 1}], "SER": [{"state": 0}]}
    centres = {name: {"cg_bead_nm": np.zeros(3)} for name in residues}
    rng = np.random.default_rng(SEED)
    every = [("ARG", "ARG"), ("ARG", "SER"), ("SER", "SER")]

    def shard(path, built, form):
        short_tables = {}
        for a, b in built:
            for state_a in states[a]:
                for state_b in states[b]:
                    if a == b and state_b["state"] < state_a["state"]:
                        continue
                    short_tables[(a, state_a["state"], b, state_b["state"])] = synthetic_table(
                        form, radial, rng)
        write_tables(path, {pair: synthetic_table(LONG_FORM, long_table, rng) for pair in built},
                     short_tables, {pair: form for pair in built}, residues, states, centres)

    base, repair, out = tmp_path / "base.h5", tmp_path / "repair.h5", tmp_path / "repaired.h5"
    shard(base, every, "F0b")
    shard(repair, [("ARG", "SER")], "F4b")
    merge_tables([base, repair], out)

    with h5py.File(out) as f, h5py.File(base) as before, h5py.File(repair) as after:
        beads = [name.decode() for name in f["bead_order"][:]]
        residue_of = [name.rstrip("0123456789") for name in beads]
        rows = lambda handle, group: {tuple(pair): row for row, pair
                                      in enumerate(handle["short/%s/bead_pair" % group][:])}

        promoted = rows(after, "f4b")
        assert set(promoted) == {(i, j) for i in range(len(beads)) for j in range(i, len(beads))
                                 if {residue_of[i], residue_of[j]} == {"ARG", "SER"}}
        kept, arrived = rows(f, "f0b"), rows(f, "f4b")
        assert set(arrived) == set(promoted)
        assert not set(kept) & set(promoted)
        assert set(kept) | set(promoted) == set(rows(before, "f0b"))

        for pair, row in promoted.items():
            assert np.array_equal(f["short/f4b/table"][arrived[pair]], after["short/f4b/table"][row])
        for pair, row in kept.items():
            assert np.array_equal(f["short/f0b/table"][row],
                                  before["short/f0b/table"][rows(before, "f0b")[pair]])

        names = [name.decode() for name in f["residue_order"][:]]
        promoted_long = tuple(sorted((names.index("ARG"), names.index("SER"))))
        long_rows = lambda handle: {tuple(pair): row for row, pair
                                    in enumerate(handle["long/residue_pair"][:])}
        for pair, row in long_rows(f).items():
            source = after if pair == promoted_long else before
            assert np.array_equal(f["long/table"][row], source["long/table"][long_rows(source)[pair]])


def test_the_azimuth_gauge_mean_is_exact_at_every_polar_angle():
    """`product_mean` multiplies one mean per table, which is only a gauge if each factor's mean is the same
    whatever the other coordinates do. The damped azimuth factor averages to the table's own mean at every
    polar angle, so the product factorises exactly."""
    rng = np.random.default_rng(SEED)
    coefficients = torch.tensor(rng.uniform(-1.0, 1.0, AZIMUTH_COEFFICIENTS))
    table = ANGULAR_TABLES["azimuth_a"][0]
    azimuth = np.linspace(-np.pi, np.pi, 2001)[:-1]
    for polar in (-1.0, -0.5, 0.0, 0.37, 1.0):
        design = angular_design("azimuth_a", {"azimuth_a": azimuth,
                                              "cos_polar_a": np.full(len(azimuth), polar)})
        mean = float((design @ coefficients).mean())
        assert abs(mean - float(table.mean_weight @ coefficients)) < 1e-6, polar


def test_the_engine_carries_the_same_cosine_gauge_weight():
    """The gauge the engine damps a product toward below the first knot has to be the one the fit folded
    into the isotropic table, or the two disagree where the envelope bites. A cosine table's mean weight
    is a 4001-point average and differs from the exact integral of the basis in the fourth decimal, so it
    cannot be rederived in the kernel: `src/cg_pair_interaction.h` carries it as the local table of
    `cosine_mean_weight` and this is what holds the two together."""
    text = (ROOT / "src" / "cg_pair_interaction.h").read_text()
    body = text.split("weight[n_knot_cosine] = {", 1)[1].split("};", 1)[0]
    engine = np.array([float(x.strip().rstrip("f")) for x in body.replace("\n", "").split(",")])
    assert len(engine) == COSINE_COEFFICIENTS
    assert np.array_equal(engine.astype(np.float32),
                          ANGULAR_TABLES["polar_a"][0].mean_weight.numpy().astype(np.float32))


def test_the_config_covers_every_ordered_pair_of_both_tables():
    """The engine reads a dense table over ordered type pairs while the file stores one row per unordered
    pair, so what the config builds has to be the file's row in one order and its mirror in the other, for
    every pair and with nothing left unwritten. `is_compatible` refuses the config otherwise, but it
    cannot say which pair was missed."""
    sys.path.insert(0, str(ROOT / "py"))
    import cg_pair_config as config

    table = ROOT / "parameters" / "cg_dm" / "sidechain_pair.h5"
    beads, residues = config.bead_order(table)

    short = config.short_interaction_param(table)
    assert short.shape == (len(beads), len(beads), config.N_PARAM_SHORT)
    assert set(np.unique(short[:, :, 0])) == {1.0, float(config.N_PRODUCT_SHORT)}

    # off the diagonal the mirror is the exchange; on it a homotypic F4b block carries the exchange on
    # each product's partner instead, which is the crossed branch of `is_compatible`
    exchange = config.exchange_slots()
    off = ~np.eye(len(beads), dtype=bool)
    assert np.array_equal(short[off], short.transpose(1, 0, 2)[off][:, exchange])
    width = config.PRODUCT_WIDTH_SHORT
    crossed = exchange.copy()
    for product in range(config.N_PRODUCT_SHORT):
        base = 1 + config.N_KNOT_RADIAL_SHORT + product * width
        partner = 1 + config.N_KNOT_RADIAL_SHORT + (product ^ 1) * width
        crossed[base:base + width] = exchange[base:base + width] - base + partner
    for i in range(len(beads)):
        block = short[i, i]
        assert np.array_equal(block, block[exchange]) or np.array_equal(block, block[crossed]), beads[i]

    long = config.long_interaction_param(table)
    assert long.shape == (len(residues), len(residues), config.N_PARAM_LONG)
    assert np.array_equal(long, long.transpose(1, 0, 2)[:, :, config.exchange_slots_long()])

    with h5py.File(str(table), "r") as f:
        for (first, second), row in zip(f["long/residue_pair"][:], f["long/table"][:]):
            assert np.array_equal(long[first, second], row.astype("f4"))


def test_the_engine_carries_the_same_widths_as_the_file():
    """A width is a property of the form and lives in three places: the file's datasets, the Python that
    builds the config, and the kernel. A residue or bead count is read from the file and belongs in none
    of them, which is what lets a protonation state or a ligand bead type plug in (`upside4.md` 3)."""
    sys.path.insert(0, str(ROOT / "py"))
    import cg_pair_config as config

    text = (ROOT / "src" / "cg_pair_interaction.h").read_text()
    engine = dict((name, int(value)) for name, value in re.findall(
        r"constexpr static const int (\w+)\s*=\s*(\d+);", text))
    assert engine["n_knot_cosine"] == config.N_KNOT_COSINE == COSINE_COEFFICIENTS
    assert engine["n_knot_azimuth"] == config.N_KNOT_AZIMUTH == AZIMUTH_COEFFICIENTS
    assert engine["n_knot_radial_short"] == config.N_KNOT_RADIAL_SHORT == short_radial().coefficient_count
    assert engine["n_knot_radial_long"] == config.N_KNOT_RADIAL_LONG == long_radial().coefficient_count
    assert engine["n_product_short"] == config.N_PRODUCT_SHORT == FORM_PRODUCTS["F4b"]

    with h5py.File(str(ROOT / "parameters" / "cg_dm" / "sidechain_pair.h5"), "r") as f:
        assert f["long/table"].shape[1] == config.N_PARAM_LONG
        assert f["short/f0b/table"].shape[1] == config.stored_row_width(1)
        assert f["short/f4b/table"].shape[1] == config.stored_row_width(config.N_PRODUCT_SHORT)


def test_the_one_body_prior_is_the_library_row_of_the_state_each_bead_stands_for():
    """Belief propagation's 1-body energy is the rotamer library's own backbone-dependent prior, so it has
    to be `-log rotamer_prob` of the state a bead type names, read from the library's flat rotamer index.
    Off by one state there is a different rotamer's prior, which is a plausible energy at every pose and so
    shows up in nothing the engine checks."""
    sys.path.insert(0, str(ROOT / "py"))
    import cg_pair_config as config

    table = ROOT / "parameters" / "cg_dm" / "sidechain_pair.h5"
    library = ROOT / "parameters" / "ff_3.0" / "sidechain.h5"
    beads, _ = config.bead_order(table)
    energy = config.short_onebody_energy(table, library)

    with h5py.File(str(library), "r") as f:
        restype_order = [x.decode("ascii") for x in f["restype_order"][:]]
        start_stop_bead = f["rotamer_start_stop_bead"][:]
        probability = f["rotamer_prob"][:]

    assert energy.shape == (len(beads),) + probability.shape[:2] + (1,)
    for index, name in enumerate(beads):
        start, stop, n_bead = (int(x) for x in start_stop_bead[restype_order.index(name[:3])])
        assert n_bead == 1
        assert start + int(name[3:]) < stop
        assert np.allclose(energy[index, :, :, 0], -np.log(probability[:, :, start + int(name[3:])]))

    # the prior is a distribution over the states of one residue at every (phi, psi), which is what makes
    # `-log p` the state's free energy rather than a number with an arbitrary offset
    for residue in set(name[:3] for name in beads):
        start, stop, _ = (int(x) for x in start_stop_bead[restype_order.index(residue)])
        assert np.allclose(probability[:, :, start:stop].sum(axis=2), 1.0, atol=1e-6)
