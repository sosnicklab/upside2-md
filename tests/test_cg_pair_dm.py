#!/usr/bin/env python
"""The invariants of the CG side-chain definition and of the CG-DM pair free energy.

    source .venv/bin/activate && python -m pytest tests/test_cg_pair_dm.py

Every check here is a property of the derivation that must hold before any table is built from it: the frames
are orthonormal and rigid, the free energy is SE(3)-invariant, it is exactly zero past the cutoff rather than
truncated to zero, it reduces to the pair energy when each side chain has one conformer, and the tabulated
nonbonded form equals dry MARTINI's published one.
"""

import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "py"))

import cg_pair_dm as cg  # noqa: E402
import dry_martini  # noqa: E402
from sidechain_cg import (  # noqa: E402
    CANONICAL_RESIDUES,
    REFERENCE_BACKBONE_ANG,
    cg_bead_frames,
    sidechain_conformers,
)
from upside_units import (  # noqa: E402
    DRY_MARTINI_TEMPERATURE_K,
    energy_conversion_kj_per_eup,
    temperature_up,
)

FF_DIR = ROOT / "parameters/ff_3.0"
MARTINIZE = ROOT / "py/martinize.py"
DRY_FF = ROOT / "example/16.MARTINI/dryMARTINI_itp/dry_martini_v2.1.itp"


@pytest.fixture(scope="module")
def models():
    return cg.state_models(FF_DIR, MARTINIZE)


@pytest.fixture(scope="module")
def pair_params():
    return cg.dry_martini_pair_params(DRY_FF)


@pytest.fixture(scope="module")
def kbt():
    return temperature_up(FF_DIR, DRY_MARTINI_TEMPERATURE_K) * energy_conversion_kj_per_eup(FF_DIR)


def test_every_residue_has_states_and_conformers():
    conformers = sidechain_conformers(FF_DIR / "sidechain.h5", list(CANONICAL_RESIDUES), MARTINIZE)
    assert set(conformers) == set(CANONICAL_RESIDUES)
    for residue, entry in conformers.items():
        assert entry["n_state"] >= 1
        assert len(entry["state"]) == len(entry["weight"]) == len(entry["atom_positions_ang"])
        assert np.bincount(entry["state"], minlength=entry["n_state"]).min() >= 1
        # every state's conformers carry equal weight summing to one
        for s in range(entry["n_state"]):
            assert entry["weight"][entry["state"] == s].sum() == pytest.approx(1.0)
    assert conformers["GLY"]["atom_positions_ang"].shape[1] == 0
    assert conformers["ALA"]["atom_names"] == ("CB",)


def test_cg_bead_frames_are_orthonormal():
    conformers = sidechain_conformers(FF_DIR / "sidechain.h5", list(CANONICAL_RESIDUES), MARTINIZE)
    for residue, entry in conformers.items():
        frame = cg_bead_frames(entry)
        direction, normal = frame["direction"], frame["normal"]
        assert np.allclose(np.linalg.norm(direction, axis=1), 1.0)
        assert np.allclose(np.linalg.norm(normal, axis=1), 1.0)
        assert np.abs((direction * normal).sum(1)).max() < 1e-12
        # the bead is the state's heavy-atom centroid and the direction points from CA to it; GLY, with no
        # side-chain heavy atom, takes the virtual CB the backbone fixes
        centroid = (np.tile(REFERENCE_BACKBONE_ANG["CB"], (entry["n_state"], 1))
                    if entry["atom_positions_ang"].shape[1] == 0 else
                    np.stack([entry["atom_positions_ang"][entry["state"] == s].mean(axis=(0, 1))
                              for s in range(entry["n_state"])]))
        assert np.allclose(frame["position_ang"], centroid)
        line = centroid - REFERENCE_BACKBONE_ANG["CA"]
        assert np.allclose(direction, line / np.linalg.norm(line, axis=1)[:, None])


def test_dry_martini_form_equals_its_published_expression():
    rng = np.random.default_rng(3)
    distance = np.concatenate([rng.uniform(0.2, 1.6, 2000), [dry_martini.NONBONDED_CUTOFF_NM]])
    sigma, epsilon, charge = 0.47, 3.5, -1.0
    cutoff = dry_martini.NONBONDED_CUTOFF_NM
    lj = 4.0 * epsilon * ((sigma / distance) ** 12 - (sigma / distance) ** 6)
    lj -= 4.0 * epsilon * ((sigma / cutoff) ** 12 - (sigma / cutoff) ** 6)
    coulomb = dry_martini.COULOMB_K_KJ_NM * charge * (
        1.0 / distance + distance ** 2 / (2.0 * cutoff ** 3) - 3.0 / (2.0 * cutoff))
    expected = np.where(distance > cutoff, 0.0, lj + coulomb)
    got = dry_martini.pair_energy_kj_mol(distance, sigma, epsilon, charge)
    assert (np.abs(got - expected) <= 1e-12 * np.maximum(np.abs(expected), 1.0)).all()
    # the energy is continuous across the cutoff, so no pair gains or loses energy by crossing it. Under
    # MARTINI's convention the reaction field reaches zero in value and in slope, while potential-shifted LJ
    # reaches zero in value only and keeps its own small residual force there.
    assert dry_martini.pair_energy_kj_mol(np.array([cutoff]), sigma, epsilon, charge)[0] == pytest.approx(0.0, abs=1e-12)
    step = 1e-6
    coulomb_inside = dry_martini.pair_energy_kj_mol(np.array([cutoff - step]), sigma, 0.0, charge)[0]
    assert abs(coulomb_inside) < 1e-11
    lj_inside = dry_martini.pair_energy_kj_mol(np.array([cutoff - step]), sigma, epsilon, 0.0)[0]
    assert abs(lj_inside / step) < 1.0   # kJ/mol/nm, the published potential-shift residual force


@pytest.mark.parametrize("pair", [("TRP", "LEU"), ("ARG", "ASP"), ("SER", "VAL")])
def test_pair_free_energy_is_se3_invariant(models, pair_params, kbt, pair):
    rng = np.random.default_rng(7)
    model_a, model_b = models[pair[0]][0], models[pair[1]][1]
    rotation, origin = cg.random_poses(model_a, model_b, 128, cg.pair_cutoff_nm(model_a, model_b), rng)
    reference = cg.pair_free_energy_kj_mol(model_a, model_b, rotation, origin, pair_params, kbt)

    turn = Rotation.random(1, random_state=rng).as_matrix()[0]
    shift = rng.standard_normal(3)
    moved_a = dict(model_a, bead_positions_nm=model_a["bead_positions_nm"] @ turn.T + shift,
                   cg_bead_nm=turn @ model_a["cg_bead_nm"] + shift,
                   direction=turn @ model_a["direction"], normal=turn @ model_a["normal"])
    moved = cg.pair_free_energy_kj_mol(moved_a, model_b, turn @ rotation,
                                       np.einsum("ij,nj->ni", turn, origin) + shift, pair_params, kbt)
    assert np.abs(moved - reference).max() < 1e-9
    # the pose coordinates the tables read are invariant too
    before = cg.pose_coordinates(model_a, model_b, rotation, origin)
    after = cg.pose_coordinates(moved_a, model_b, turn @ rotation,
                                np.einsum("ij,nj->ni", turn, origin) + shift)
    for key in before:
        difference = before[key] - after[key]
        if key.startswith("azimuth"):
            difference = (difference + np.pi) % (2.0 * np.pi) - np.pi
        assert np.abs(difference).max() < 1e-9


def test_free_energy_is_exactly_zero_past_the_cutoff(models, pair_params, kbt):
    rng = np.random.default_rng(5)
    model_a, model_b = models["TRP"][0], models["TRP"][3]
    cutoff = cg.pair_cutoff_nm(model_a, model_b)
    rotation, origin = cg.random_poses(model_a, model_b, 4000, 1.5 * cutoff, rng)
    separation = np.linalg.norm(
        np.einsum("nij,j->ni", rotation, model_b["cg_bead_nm"]) + origin - model_a["cg_bead_nm"], axis=1)
    beyond = separation > cutoff
    assert beyond.sum() > 100
    energy = cg.pair_free_energy_kj_mol(model_a, model_b, rotation[beyond], origin[beyond], pair_params, kbt)
    assert np.abs(energy).max() == 0.0
    # and nonzero just inside it, so the cutoff is the reach of the model and not a truncation
    inside = (separation < cutoff) & (separation > 0.9 * cutoff)
    near = cg.pair_free_energy_kj_mol(model_a, model_b, rotation[inside], origin[inside], pair_params, kbt)
    assert np.abs(near).max() > 0.0


def test_one_conformer_each_reduces_to_the_pair_energy(models, pair_params, kbt):
    rng = np.random.default_rng(13)
    model_a = dict(models["ARG"][0])
    model_b = dict(models["GLU"][2])
    for model in (model_a, model_b):
        model["bead_positions_nm"] = model["bead_positions_nm"][:1]
        model["weight"] = np.ones(1)
    rotation, origin = cg.random_poses(model_a, model_b, 256, cg.pair_cutoff_nm(model_a, model_b), rng)
    free_energy = cg.pair_free_energy_kj_mol(model_a, model_b, rotation, origin, pair_params, kbt)

    moved = np.einsum("nij,dbj->ndbi", rotation, model_b["bead_positions_nm"]) + origin[:, None, None, :]
    direct = sum(dry_martini.pair_energy_kj_mol(
        np.linalg.norm(model_a["bead_positions_nm"][0, i] - moved[:, 0, j], axis=-1), sigma, epsilon, charge)
        for i, j, sigma, epsilon, charge in cg.bead_pair_parameters(
            model_a["bead_types"], model_a["bead_charges"],
            model_b["bead_types"], model_b["bead_charges"], pair_params))
    assert (np.abs(free_energy - direct) <= 1e-12 * np.maximum(np.abs(direct), 1.0)).all()


def test_free_energy_brackets_the_lowest_conformer_pair(models, pair_params, kbt):
    """A Boltzmann sum over N equally weighted conformer pairs lies between the lowest pair's energy and that
    energy plus kT ln N: it cannot fall below the best conformer, and it cannot lose more than the entropy of
    the conformer count. A sign error in the weights breaks one bound or the other."""
    rng = np.random.default_rng(17)
    model_a, model_b = models["LYS"][0], models["ASP"][1]
    rotation, origin = cg.random_poses(model_a, model_b, 64, cg.pair_cutoff_nm(model_a, model_b), rng)
    free_energy = cg.pair_free_energy_kj_mol(model_a, model_b, rotation, origin, pair_params, kbt)

    moved = np.einsum("nij,dbj->ndbi", rotation, model_b["bead_positions_nm"]) + origin[:, None, None, :]
    energy = np.zeros((len(rotation), len(model_a["bead_positions_nm"]), len(model_b["bead_positions_nm"])))
    for i, j, sigma, epsilon, charge in cg.bead_pair_parameters(
            model_a["bead_types"], model_a["bead_charges"],
            model_b["bead_types"], model_b["bead_charges"], pair_params):
        energy += dry_martini.pair_energy_kj_mol(
            np.linalg.norm(model_a["bead_positions_nm"][None, :, None, i, :] - moved[:, None, :, j, :], axis=-1),
            sigma, epsilon, charge)
    count = energy.shape[1] * energy.shape[2]
    lowest = energy.min(axis=(1, 2))
    assert (free_energy >= lowest - 1e-9).all()
    assert (free_energy <= lowest + kbt * np.log(count) + 1e-9).all()


def test_ala_and_gly_have_no_cg_dm_interaction(models, pair_params, kbt):
    rng = np.random.default_rng(23)
    for residue in ("ALA", "GLY"):
        model_a, model_b = models[residue][0], models["TRP"][0]
        rotation, origin = cg.random_poses(model_a, model_b, 64, 1.0, rng)
        energy = cg.pair_free_energy_kj_mol(model_a, model_b, rotation, origin, pair_params, kbt)
        assert np.abs(energy).max() == 0.0
