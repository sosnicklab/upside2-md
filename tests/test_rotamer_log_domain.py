#!/usr/bin/env python
"""Belief propagation in logarithms, on a graph where the exact answer is known.

    source .venv/bin/activate && source source.sh && python -m pytest tests/test_rotamer_log_domain.py

CG-DM's repulsive core reaches 1,243 E_up, so a rotamer-pair energy spread of 87 E_up, which ubiquitin's
native basin already carries, sends a linear float32 message to zero in every entry and leaves the belief it
multiplies with nothing to normalize (`upside4/findings.md` 4.24, 4.25). `CGShortPairInteraction` therefore
asks for the log-domain solver, and these check that asking for it was enough.

The test system is two residues, THR and TRP, whose rotamer libraries hold 3 and 6 states: one edge, on
which belief propagation is exact, so the node's potential must be `-log Z` over the 18 rotamer pairs and
its pair marginals the Boltzmann distribution over them, both computable in float64 from the solver's own
reported energies. Scaling the isotropic radial table takes the spread of those 18 energies from 27 E_up to
3,462, which is 34 times the range a float32 probability has. Measured with the linear solver in its place,
the same free energy comes out 8.5 to 69 E_up wrong and 5 to 17 of the 18 pairs lose their probability
altogether (`upside4/findings.md` 4.26).
"""

import os
import re
import sys
from pathlib import Path

import numpy as np
import pytest
import tables as tb

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "py"))

# the short-range block's layout (`src/cg_pair_interaction.h`): slot 0 is the product count and the
# isotropic radial table follows it
N_KNOT_RADIAL_SHORT = 12
N_PARAM_SHORT = 1 + N_KNOT_RADIAL_SHORT + 8*(N_KNOT_RADIAL_SHORT + 3*15 + 2*12)
MISSING_ROTAMER = 1e4          # the energy `node_energy` reports for a rotamer a residue does not have


@pytest.fixture(scope="module")
def solver(tmp_path_factory):
    """The CG-DM engine of one THR and one TRP, its coordinates, and its short-range table as written.

    `upside_engine` is imported here rather than at the top of the file: `libupside` and torch each carry an
    OpenMP runtime, and a process that loads the engine first and torch afterwards faults in the second one.
    Importing at first use leaves the order to whichever test module pytest collected, which always reaches
    torch during collection and the engine only once a test runs.
    """
    import run_upside as ru
    import upside_config as uc
    import upside_engine as ue

    work = tmp_path_factory.mktemp("two_residue")
    fasta = work / "tw.fasta"
    fasta.write_text(">tw\nTW\n")
    # `upside_config` runs as a subprocess and draws its own backbone dihedrals, so the pose is written in
    # from here instead: the spread of the rotamer-pair energies these measure is a property of the pose,
    # and an unwritten one moves it by a few per cent from run to run
    np.random.seed(0)
    initial = work / "tw_initial.npy"
    np.save(str(initial), uc.random_initial_config(2))
    config = work / "tw.up"
    ru.upside_config(str(fasta), str(config), initial_structure=str(initial),
                     cg_pair_table=str(ROOT / "parameters/cg_dm/sidechain_pair.h5"),
                     cg_pair_library=str(ROOT / "parameters/ff_3.0/sidechain.h5"))
    with tb.open_file(str(config)) as t:
        x0 = t.root.input.pos[:, :, 0].astype("f4")
    engine = ue.Upside(str(config))
    base = np.asarray(engine.get_param((engine.get_param_size("cg_pair_short"),), "cg_pair_short"))
    return engine, x0, base


def solver_state(engine, x):
    """The solver's own account of the one edge it holds: both nodes' rotamer energies, the rotamer-pair
    energies, the pair marginals and the node's potential, each cut down to the rotamers the two residues
    actually have."""
    engine.energy(np.ascontiguousarray(x, dtype="f4"))
    n_node = int(engine.get_value_by_name((1,), "cg_pair_short", "n_node")[0])
    assert n_node == 2
    node = np.asarray(engine.get_value_by_name((n_node, 6), "cg_pair_short", "node_energy"), dtype="f8")
    edge = np.asarray(engine.get_value_by_name((n_node, n_node, 6, 6), "cg_pair_short", "edge_energy"),
                      dtype="f8")
    marginal = np.asarray(engine.get_value_by_name((n_node, n_node, 6, 6), "cg_pair_short",
                                                   "edge_marginal_in_graph_order"), dtype="f8")
    n1, n2 = (int((node[i] < MISSING_ROTAMER).sum()) for i in (0, 1))
    assert (n1, n2) == (3, 6)
    return (node[0, :n1], node[1, :n2], edge[0, 1, :n1, :n2], marginal[0, 1, :n1, :n2],
            float(np.asarray(engine.get_output("cg_pair_short")).ravel()[0]))


def place_beads(engine, x0, separation_ang):
    """`x0` with the second residue moved along the line between the two rotamer clouds' centres, so that
    the clouds sit `separation_ang` apart and every rotamer pair is inside the short table's range."""
    engine.energy(x0)
    bead = np.asarray(engine.get_output("placement_fixed_point_vector_vector"))[:, :3]
    offset = bead[3:].mean(axis=0) - bead[:3].mean(axis=0)
    direction = offset/np.linalg.norm(offset)
    x = x0.copy()
    x[3:] = x0[3:] - offset + separation_ang*direction   # the second residue's N, CA and C
    return x.astype("f4")


def scale_isotropic_table(engine, base, factor):
    """Multiply every block's isotropic radial table, which scales the part of a pair energy that does not
    depend on the two beads' orientation and so opens the spread of one edge's 18 energies without moving
    any pose. It leaves each block its own mirror, so the exchange symmetry the graph is built on holds."""
    param = base.reshape(-1, N_PARAM_SHORT).copy()
    param[:, 1:1 + N_KNOT_RADIAL_SHORT] *= factor
    engine.set_param(np.ascontiguousarray(param.ravel(), dtype="f4"), "cg_pair_short")


# the spread of the 18 rotamer-pair energies each factor reaches, in E_up; float32's exp runs out of
# normals at 87.3 and reaches zero at 103.3
@pytest.mark.parametrize("factor,least_spread", [(1.0, 20.0), (5.0, 140.0), (20.0, 650.0), (100.0, 3400.0)])
def test_the_one_edge_free_energy_is_exact_past_the_float32_range(solver, factor, least_spread):
    """On a graph of one edge the Bethe free energy is the exact free energy, `-log Z` over the rotamer
    pairs, and the pair marginal is the exact Boltzmann distribution. Both hold at a spread of 3,462 E_up,
    where the deepest pairs have no linear float32 probability at all."""
    engine, x0, base = solver
    scale_isotropic_table(engine, base, factor)
    e1, e2, e12, marginal, potential = solver_state(engine, place_beads(engine, x0, 4.0))

    total = e1[:, None] + e2[None, :] + e12
    assert np.all(np.isfinite(total))
    assert e12.max() - e12.min() > least_spread

    shift = total.min()                                   # the shift the solver's own offset is
    weight = np.exp(-(total - shift))
    free_energy = shift - np.log(weight.sum())
    # the config stops belief propagation at `tol = 1e-3` on the beliefs, which is what sets both
    # tolerances here; the log solver lands within 6.1e-5 of the exact answer at every scaling, while the
    # linear solver is 8.5 to 69 E_up out, which is no rounding of it
    assert abs(potential - free_energy) < 1e-3
    assert np.allclose(marginal, weight/weight.sum(), atol=1e-4)


def test_the_solver_keeps_every_rotamer_a_linear_message_would_lose(solver):
    """A rotamer whose probability has underflowed to zero shows up in `edge_energy` as an infinite energy,
    since that log reports `offset - log(probability)`. In logarithms the probability is a number and the
    energy comes back whole, which is what lets a residue keep a rotamer that is merely very unlikely."""
    engine, x0, base = solver
    scale_isotropic_table(engine, base, 100.0)
    _, _, e12, marginal, _ = solver_state(engine, place_beads(engine, x0, 4.0))

    assert np.all(np.isfinite(e12))
    assert np.isclose(marginal.sum(), 1.0, atol=1e-6)   # a distribution, not a vector of zeros
    assert float(engine.get_value_by_name((1,), "cg_pair_short", "read n_bad_solve")[0]) == 0.0


def test_only_the_cg_kernel_asks_for_the_log_solver():
    """The representation is scoped by a compile-time trait so that ff2.1 and ff3.0 keep the linear solver
    and stay bitwise unchanged. If `PosQuadSplineInteraction` ever acquires `log_domain = true`, every
    rotamer number in the regression record moves, and nothing downstream of it would explain why."""
    traits = {}
    for name in ("bead_interaction.h", "cg_pair_interaction.h"):
        text = (ROOT / "src" / name).read_text()
        for kernel, value in re.findall(
                r"struct (\w+Interaction) \{.*?log_domain = (true|false);", text, re.DOTALL):
            traits[kernel] = value == "true"
    assert traits == {"PosQuadSplineInteraction": False, "CGShortPairInteraction": True}


if __name__ == "__main__":
    sys.exit(pytest.main([os.path.abspath(__file__), "-q"]))
