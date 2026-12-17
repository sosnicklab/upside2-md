#!/usr/bin/env python3
"""The validation set: candidates sharing no chain of 30% or more sequence identity with the training set.

    heldout.py <train_pdb_dir> <train_list> <candidate_pdb_dir> <candidate_list> <out_list>

Every list starts with the line 'prot'; each code names <dir>/<code>.pdb. A chain's sequence is its protein residues
with a C-alpha, chains under 30 residues ignored. The identity of two chains is their identical positions in the
best local alignment (BLOSUM62, gap open 11, extend 1) over the shorter chain's length. Prints each candidate's
highest identity and the training chain it is with, and writes the candidates below the limit to out_list.
"""

import sys

import numpy as np
import prody
from Bio import Align
from Bio.Align import substitution_matrices

identity_limit = 0.30
min_chain_length = 30


def chains(pdb):
    ca = prody.parsePDB(pdb, subset='ca').select('protein')
    seqs = {}
    for ch in ca.getHierView().iterChains():
        s = ch.getSequence()
        if len(s) >= min_chain_length:
            seqs[ch.getChid()] = s
    return seqs


def identity(aligner, a, b):
    aln = aligner.align(a, b)[0]
    same = sum(int(x == y) for (s0, e0), (s1, e1) in zip(*aln.aligned) for x, y in zip(a[s0:e0], b[s1:e1]))
    return same / min(len(a), len(b))


def read_list(fn):
    codes = [l.split()[0] for l in open(fn) if l.strip()]
    assert codes[0] == 'prot'
    return codes[1:]


def main(train_dir, train_list, cand_dir, cand_list, out_list):
    aligner = Align.PairwiseAligner(mode='local', substitution_matrix=substitution_matrices.load('BLOSUM62'),
                                    open_gap_score=-11, extend_gap_score=-1)
    train = {(c, ch): s for c in read_list(train_list) for ch, s in chains('%s/%s.pdb' % (train_dir, c)).items()}
    kept = []
    for code in read_list(cand_list):
        best = (0., None)
        for s in chains('%s/%s.pdb' % (cand_dir, code)).values():
            for key, t in train.items():
                best = max(best, (identity(aligner, s, t), key))
        print('%s  %5.3f  %s' % (code, best[0], '%s:%s' % best[1] if best[1] else '-'))
        if best[0] < identity_limit:
            kept.append(code)
    with open(out_list, 'w') as f:
        f.write('prot\n' + ''.join(c + '\n' for c in kept))
    print('%i of %i kept' % (len(kept), len(read_list(cand_list))))


if __name__ == '__main__':
    main(*sys.argv[1:])
