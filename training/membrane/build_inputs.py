#!/usr/bin/env python3
"""The membrane trainer's inputs from OPM-oriented PDB files.

    build_inputs.py <opm_pdb_dir> <pdb_list> <out_dir>

For every code of pdb_list (first line 'prot'), <opm_pdb_dir>/<code>.pdb is an OPM file: the membrane normal along z,
the bilayer centre at z = 0, and line 1 `REMARK 1/2 of bilayer thickness: <h>`. Writes to out_dir, per protein, what
PDB_to_initial_structure.py writes (<code>.initial.npy, .fasta, .chi, .chain_breaks; chain breaks recorded, coordinates
not recentred, gaps of unresolved residues allowed as breaks) and <code>.thickness, 2h.

A residue that would form a chain segment of its own (unresolved residues on both sides, or one side and a chain end)
cannot be simulated: Upside's Ramachandran terms need a neighbour. Such residues are removed from a copy of the PDB,
<code>.trimmed.pdb, before the structure is read, and each removal is printed with its chain and residue number.
"""

import os
import re
import subprocess as sp
import sys

import numpy as np
import prody


def half_thickness(pdb):
    m = re.search(r'1/2 of bilayer thickness:\s*([0-9.]+)', open(pdb).readline())
    if m is None:
        raise ValueError('%s: line 1 is not OPM\'s "REMARK 1/2 of bilayer thickness" line' % pdb)
    return float(m.group(1))


def read_structure(pdb, base):
    sp.run([sys.executable, os.path.join(os.environ['UPSIDE_HOME'], 'py', 'PDB_to_initial_structure.py'), pdb, base,
            '--record-chain-breaks', '--disable-recentering', '--allow-unexpected-chain-breaks'],
           check=True, stdout=open(base + '.log', 'w'), stderr=sp.STDOUT)


def single_residue_segments(base):
    """(chain, resnum) of every residue that is a segment of its own."""
    n_res = len(np.load(base + '.initial.npy')) // 3
    starts = [0] + [int(x) for x in open(base + '.chain_breaks').readline().split()] + [n_res]
    rows = [l.split() for l in open(base + '.chi')][1:]
    return [(rows[a][2], int(rows[a][3])) for a, b in zip(starts[:-1], starts[1:]) if b - a == 1]


def main(pdb_dir, pdb_list, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    codes = [l.split()[0] for l in open(pdb_list)]
    assert codes[0] == 'prot'
    for code in codes[1:]:
        pdb, base = os.path.join(pdb_dir, code + '.pdb'), os.path.join(out_dir, code)
        h = half_thickness(pdb)
        read_structure(pdb, base)
        lone = single_residue_segments(base)
        if lone:
            structure = prody.parsePDB(pdb)
            drop = ' or '.join('(chain %s and resnum %i)' % x for x in lone)
            trimmed = base + '.trimmed.pdb'
            prody.writePDB(trimmed, structure.select('not (%s)' % drop))
            read_structure(trimmed, base)
            if single_residue_segments(base):
                raise RuntimeError('%s: trimming %s left single-residue segments' % (code, lone))
            print('%s: removed single-residue segments %s' % (code, ' '.join('%s%i' % x for x in lone)))
        with open(base + '.thickness', 'w') as f:
            print('%.2f' % (2 * h), file=f)

        x = np.load(base + '.initial.npy')
        ca_z = x[1::3, 2]
        n_seg = len(open(base + '.chain_breaks').readline().split()) + 1
        print('%s %5i residues %2i segments thickness %.1f; C-alpha in the slab %.2f, their mean z %+.2f'
              % (code, len(ca_z), n_seg, 2 * h, np.mean(np.abs(ca_z) < h), ca_z[np.abs(ca_z) < h].mean()))


if __name__ == '__main__':
    if len(sys.argv) != 4:
        print(__doc__)
        raise SystemExit(1)
    main(*sys.argv[1:])
