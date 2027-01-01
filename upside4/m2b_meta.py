#!/usr/bin/env python
"""Per-domain metadata the M2b report is broken down by: fold class, size and composition.

The secondary structure is DSSP's, read by mdtraj from the domain's native backbone and simplified to
helix, strand and coil. The backbone is N, CA and C, so the carbonyl O is placed by Upside's own rule
(`Infer_H_O`, src/hbond.cpp): 1.24 A from C, against the bisector of C to CA and C to the next N. The
last residue has no next N and its O goes along C away from CA instead; it is one residue of fifty or
more and moves no percentage the report rests on.

The fold class is `mdcath_candidates/select_mdcath.py`'s, so the mdCATH rows are the strata the ff3.0
release reported: helix is alpha at least 40% with beta under 10%, beta is beta at least 30% with alpha
under 10%, mixed is both at least 15%, and a domain in none of them is other. That CSV carries its own
alpha and beta, averaged over the all-atom replicas rather than read off the native structure, and the
script prints how often the two agree so the mdCATH rows can be read against ff3.0's.

Composition is of the sequence: charged is D, E, K and R, hydrophobic is Kyte and Doolittle's positive
side chains, A, C, I, L, M, F, V and W.

    python m2b_meta.py <domain_dir> <out.csv> [--compare <candidates_mdcath.csv>]
"""
from __future__ import annotations

import argparse
import csv
import glob
import os

import numpy as np

O_BOND_LENGTH = 1.24
CHARGED = set("DEKR")
HYDROPHOBIC = set("ACILMFVW")
THREE = dict(A="ALA", C="CYS", D="ASP", E="GLU", F="PHE", G="GLY", H="HIS", I="ILE", K="LYS", L="LEU",
             M="MET", N="ASN", P="PRO", Q="GLN", R="ARG", S="SER", T="THR", V="VAL", W="TRP", Y="TYR")


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def carbonyl_oxygen(backbone: np.ndarray) -> np.ndarray:
    """(n_res, 3, 3) of N, CA, C -> (n_res, 3) of O, as Infer_H_O places it."""
    n, ca, c = backbone[:, 0], backbone[:, 1], backbone[:, 2]
    o = np.empty_like(c)
    o[:-1] = c[:-1] - O_BOND_LENGTH * unit(unit(ca[:-1] - c[:-1]) + unit(n[1:] - c[:-1]))
    o[-1] = c[-1] - O_BOND_LENGTH * unit(ca[-1] - c[-1])
    return o


def dssp_content(sequence: str, backbone: np.ndarray):
    """Helix and strand percentage of the native structure, by DSSP."""
    import mdtraj as md

    topology = md.Topology()
    chain = topology.add_chain()
    for i, amino in enumerate(sequence):
        residue = topology.add_residue(THREE[amino], chain, resSeq=i + 1)
        for name, symbol in (("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O")):
            topology.add_atom(name, md.element.Element.getBySymbol(symbol), residue)

    xyz = np.concatenate([backbone, carbonyl_oxygen(backbone)[:, None]], axis=1).reshape(1, -1, 3) / 10.
    code = md.compute_dssp(md.Trajectory(xyz.astype("f4"), topology), simplified=True)[0]
    return 100. * (code == "H").mean(), 100. * (code == "E").mean()


def stratum_of(alpha: float, beta: float) -> str:
    if alpha >= 40. and beta < 10.:
        return "helix"
    if beta >= 30. and alpha < 10.:
        return "beta"
    if alpha >= 15. and beta >= 15.:
        return "mixed"
    return "other"


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("domain_dir")
    parser.add_argument("out")
    parser.add_argument("--compare", default=None, help="the panel's own candidates CSV, if it has one")
    args = parser.parse_args()

    codes = sorted(os.path.basename(f)[: -len(".native.npz")]
                   for f in glob.glob(os.path.join(args.domain_dir, "*.native.npz")))
    rows = []
    for code in codes:
        sequence = str(np.load(os.path.join(args.domain_dir, code + ".native.npz"))["seq"])
        backbone = np.load(os.path.join(args.domain_dir, code + ".initial.npy")).reshape(-1, 3, 3)
        alpha, beta = dssp_content(sequence, backbone)
        rows.append(dict(domain=code, n_res=len(sequence), stratum=stratum_of(alpha, beta),
                         alpha_pct="%.1f" % alpha, beta_pct="%.1f" % beta,
                         charged_pct="%.1f" % (100. * sum(a in CHARGED for a in sequence) / len(sequence)),
                         hydrophobic_pct="%.1f" % (100. * sum(a in HYDROPHOBIC for a in sequence)
                                                   / len(sequence))))

    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    counts = {s: sum(r["stratum"] == s for r in rows) for s in ("helix", "beta", "mixed", "other")}
    print("%d domains -> %s: %s" % (len(rows), args.out,
                                    ", ".join("%s %d" % (s, n) for s, n in counts.items())))

    if args.compare:
        published = {r["domain"]: r for r in csv.DictReader(open(args.compare))}
        shared = [r for r in rows if r["domain"] in published]
        same = sum(r["stratum"] == published[r["domain"]]["stratum"] for r in shared)
        alpha_diff = np.array([float(r["alpha_pct"]) - float(published[r["domain"]]["alpha_pct"])
                               for r in shared])
        beta_diff = np.array([float(r["beta_pct"]) - float(published[r["domain"]]["beta_pct"])
                              for r in shared])
        print("against %s: same class on %d of %d; alpha here minus there %+.1f points (largest %+.1f), "
              "beta %+.1f (largest %+.1f)"
              % (args.compare, same, len(shared), alpha_diff.mean(),
                 alpha_diff[np.argmax(abs(alpha_diff))], beta_diff.mean(),
                 beta_diff[np.argmax(abs(beta_diff))]))


if __name__ == "__main__":
    main()
