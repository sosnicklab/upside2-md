#!/usr/bin/env python
"""What zero-correction CG-DM is missing, measured on the panel trajectories against the native structure.

Three terms are absent from the M2 config by design (`plan.md` M2): there is no side-chain to backbone
table, no burial or environment term, and the side-chain pair free energy is dry MARTINI's alone, whose
charged beads attract far more strongly in vacuum than in the water the panel's proteins sit in. Each
leaves a different fingerprint in the structures, and this reads all three on the same frames the TM-score
and the RMSD are read on, with the domain's own native structure as the reference every number is
compared against.

* **side-chain to backbone**: the closest approach of a residue's side-chain bead to another residue's N,
  CA or C, and how many such pairs come within 3 A. Nothing in the M2 config holds them apart, so the
  backbone should pass through side chains at distances the native structure never shows.
* **burial**: side-chain neighbours within 10 A, per residue. Without an environment term the core has
  nothing telling it how buried it should be, which shows as over- or under-packing against the native.
* **charged overbinding**: contacts within 6 A between oppositely charged side chains (D or E with K or
  R), against contacts between like charges on the same frames. Dry MARTINI's `Qd`-`Qa` attraction is the
  one pair interaction the panel's implicit solvent would screen most, so an excess over the native that
  the like-charge control does not share is that attraction and not general collapse.

The side chain is taken at its most probable rotamer, which is a structure rather than the smear a
marginal-weighted position would give.

    python m2b_diagnose.py <domain_dir> <run_dir> <out.json> [--domains ...] [--stride 100] [--processes 28]
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import tables as tb

UPSIDE_HOME = Path(os.environ["UPSIDE_HOME"])
sys.path.insert(0, str(UPSIDE_HOME / "py"))

T_EQUIL = 2000.
BB_CONTACT = 3.0       # A, closer than any side-chain bead comes to a foreign backbone in a native fold
BURIAL_RADIUS = 10.0   # A, the neighbour count the environment term is written against
SALT_BRIDGE = 6.0      # A between side-chain beads
NEGATIVE, POSITIVE = set("DE"), set("KR")


def node_order(config) -> tuple:
    """The residue of every side-chain element, and the solver's node order, as m2_smoke.py derives it."""
    with tb.open_file(str(config)) as t:
        pair = t.root.input.potential.cg_pair_short.pair_interaction
        identifier, residue = pair.id[:], pair.sequence_id[:]
    count_of = {}
    for one, where in zip(identifier, residue):
        count_of[int(where)] = (int(one) >> 4) & 15
    order = sorted(count_of, key=lambda where: (count_of[where], list(residue).index(where)))
    return residue.astype(int), np.array([count_of[w] for w in order], dtype=int), np.array(order)


def measure(engine, n_node, element_residue, count, order, pos, sequence) -> dict:
    """The three fingerprints of one structure."""
    engine.energy(np.ascontiguousarray(pos, dtype="f4"))
    bead = engine.get_output("placement_fixed_point_vector_vector")[:, :3]
    marginal = engine.get_value_by_name((n_node, n_node, 6, 6), "cg_pair_short",
                                        "edge_marginal_in_graph_order")
    diagonal = marginal[np.arange(n_node), np.arange(n_node)]           # (n_node, 6, 6)
    best = np.array([diagonal[i].diagonal()[:count[i]].argmax() for i in range(n_node)])

    # the bead of each residue at its most probable rotamer, in residue order
    which = {}
    seen = {}
    for index, where in enumerate(element_residue):
        seen.setdefault(where, []).append(index)
    for node, where in enumerate(order):
        which[int(where)] = seen[int(where)][int(best[node])]
    residues = np.array(sorted(which))
    chosen = bead[[which[int(r)] for r in residues]]

    apr = pos.shape[0] // len(sequence)
    backbone = pos.reshape(-1, apr, 3)[:, :3, :]
    n_res = backbone.shape[0]
    separation = abs(residues[:, None] - np.arange(n_res)[None, :])
    distance = np.linalg.norm(chosen[:, None, None, :] - backbone[None, :, :, :], axis=-1).min(axis=2)
    foreign = separation >= 2
    closest = float(distance[foreign].min())
    n_clash = int((distance[foreign] < BB_CONTACT).sum())

    bead_distance = np.linalg.norm(chosen[:, None] - chosen[None], axis=-1)
    np.fill_diagonal(bead_distance, np.inf)
    neighbours = float((bead_distance < BURIAL_RADIUS).sum(axis=1).mean())

    kind = np.array([1 if sequence[r] in POSITIVE else -1 if sequence[r] in NEGATIVE else 0
                     for r in residues])
    apart = abs(residues[:, None] - residues[None, :]) >= 2
    close = (bead_distance < SALT_BRIDGE) & apart
    opposite = int((close & (kind[:, None] * kind[None, :] == -1)).sum()) // 2
    like = int((close & (kind[:, None] * kind[None, :] == 1)).sum()) // 2
    return dict(closest_bb=closest, clashes=n_clash, neighbours=neighbours,
                opposite=opposite, like=like)


def diagnose_run(job) -> tuple:
    import upside_engine as ue

    domain_dir, run_dir, code, seed, stride, t_equil = job
    path = Path(run_dir) / ("%s.s%d.up" % (code, seed))
    native = np.load(Path(domain_dir) / (code + ".initial.npy")).reshape(-1, 3)
    sequence = str(np.load(Path(domain_dir) / (code + ".native.npz"))["seq"])

    element_residue, count, order = node_order(path)
    engine = ue.Upside(str(path))
    n_node = int(engine.get_value_by_name((1,), "cg_pair_short", "n_node")[0])

    with tb.open_file(str(path)) as h:
        keep = np.flatnonzero(h.root.output.time[:] >= t_equil)[::stride]
        frames = h.root.output.pos[:, 0][keep]

    values = [measure(engine, n_node, element_residue, count, order, x, sequence) for x in frames
              if np.isfinite(x).all()]
    reference = measure(engine, n_node, element_residue, count, order, native, sequence)
    summary = {k: float(np.mean([v[k] for v in values])) for k in reference}
    summary["closest_bb"] = float(np.min([v["closest_bb"] for v in values]))
    summary["n_res"] = len(sequence)
    summary["frames"] = len(values)
    return code, seed, dict(run=summary, native=reference)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("domain_dir")
    parser.add_argument("run_dir")
    parser.add_argument("out")
    parser.add_argument("--domains", nargs="+")
    parser.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3, 4])
    parser.add_argument("--stride", type=int, default=100)
    parser.add_argument("--t-equil", type=float, default=T_EQUIL)
    parser.add_argument("--processes", type=int, default=1)
    parser.add_argument("--scores", nargs=2, metavar=("CGDM", "REFERENCE"),
                        help="two m2b_panel.py score files, to rank the fingerprints by how well each "
                             "predicts the per-domain TM-score loss")
    args = parser.parse_args()

    codes = args.domains or sorted(os.path.basename(f)[: -len(".native.npz")]
                                   for f in glob.glob(os.path.join(args.domain_dir, "*.native.npz")))
    if Path(args.out).exists():
        # as tm_panel.py reuses its per-run series, so that a second reading costs nothing
        per_domain = json.loads(Path(args.out).read_text())
        print("read %s, written earlier" % args.out)
    else:
        jobs = [(args.domain_dir, args.run_dir, code, seed, args.stride, args.t_equil)
                for code in codes for seed in args.seeds]
        with Pool(args.processes) as pool:
            results = list(pool.imap_unordered(diagnose_run, jobs))
        per_domain = {}
        for code, seed, value in results:
            per_domain.setdefault(code, {})[str(seed)] = value
        Path(args.out).write_text(json.dumps(per_domain, indent=1, sort_keys=True))

    def mean(where, key):
        return np.array([np.mean([by[s][where][key] for s in by]) for by in per_domain.values()])

    print("%d domains x %d seeds, every %dth frame after t %g, against the native structure"
          % (len(per_domain), len(args.seeds), args.stride, args.t_equil))
    print("side chain to foreign backbone: closest %.2f A (native %.2f); pairs under %.1f A per domain "
          "%.1f (native %.1f); domains with any %d of %d (native %d)"
          % (mean("run", "closest_bb").min(), mean("native", "closest_bb").min(), BB_CONTACT,
             mean("run", "clashes").mean(), mean("native", "clashes").mean(),
             int((mean("run", "clashes") > 0).sum()), len(per_domain),
             int((mean("native", "clashes") > 0).sum())))
    burial, burial_native = mean("run", "neighbours"), mean("native", "neighbours")
    print("side-chain neighbours within %.0f A: %.2f against the native's %.2f, ratio %.3f "
          "(%d of %d domains more buried than native)"
          % (BURIAL_RADIUS, burial.mean(), burial_native.mean(), (burial / burial_native).mean(),
             int((burial > burial_native).sum()), len(per_domain)))
    opposite, opposite_native = mean("run", "opposite"), mean("native", "opposite")
    like, like_native = mean("run", "like"), mean("native", "like")
    print("charged contacts within %.0f A per domain: opposite %.2f against the native's %.2f "
          "(ratio %.3f), like %.2f against %.2f (ratio %.3f)"
          % (SALT_BRIDGE, opposite.mean(), opposite_native.mean(),
             opposite.sum() / max(opposite_native.sum(), 1e-9),
             like.mean(), like_native.mean(), like.sum() / max(like_native.sum(), 1e-9)))


    if args.scores:
        rank(per_domain, json.loads(Path(args.scores[0]).read_text()),
             json.loads(Path(args.scores[1]).read_text()))


def rank(per_domain, cgdm, reference):
    """Which fingerprint tracks the TM-score loss across domains.

    Correlation is not causation and these three are correlated with each other, so this ranks the
    fingerprints by how much of the loss each one follows, and says nothing about which term, once added,
    would recover it.
    """
    from scipy import stats

    a, b = cgdm["per_domain"], reference["per_domain"]
    codes = sorted(set(per_domain) & set(a) & set(b))
    loss = np.array([a[c]["tm_mean"] - b[c]["tm_mean"] for c in codes])

    def fingerprint(key, where="run"):
        return np.array([np.mean([per_domain[c][s][where][key] for s in per_domain[c]]) for c in codes])

    excess = {
        "pairs under %.1f A of a foreign backbone" % BB_CONTACT:
            fingerprint("clashes") - fingerprint("clashes", "native"),
        "side-chain neighbours within %.0f A" % BURIAL_RADIUS:
            fingerprint("neighbours") / fingerprint("neighbours", "native"),
        "opposite-charge contacts":
            fingerprint("opposite") - fingerprint("opposite", "native"),
        "like-charge contacts":
            fingerprint("like") - fingerprint("like", "native"),
    }
    print("how each excess over the native follows the TM-score loss, over %d domains (Spearman; the three "
          "are correlated with each other, so this ranks what the loss tracks, not what would repair it)"
          % len(codes))
    for name, value in excess.items():
        rho, p_value = stats.spearmanr(value, loss)
        print("  %-44s rho %+.3f  p %.1g" % (name, rho, p_value))


if __name__ == "__main__":
    main()
