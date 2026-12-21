"""The trainer's pdb_list and minibatches of the training split (ConDiv.py, training/README.md) from build_inputs.py's
build.tsv and coordinate_checks.py's table.

    python3 write_pdb_list.py BUILD_TSV CHECKS_TSV OUT_DIR

OUT_DIR/pdb_list holds every training protein build_inputs.py wrote that coordinate_checks.py does not drop, one a
line after the header `prot crop`: a protein of up to MAX_WHOLE residues trains whole (`-`); a larger one as a crop of
CROP residues, `start-end` (1-based, inclusive, in the prepared input's residues), the rest frozen at the native
(upside3.md 8.3.5 L5). The crop's position is seeded by the code, the L5a pilot's rule, so it stays fixed for the run
and a rebuild gives the same crops. OUT_DIR/minibatches is the deal: the proteins in a seeded random order, dealt into
round(n / MINIBATCH) minibatches, whose sizes are then within one of each other.
"""
import csv
import os
import sys
import zlib

import numpy as np

MAX_WHOLE = 150   # the training set's length range ends at 150 (README.md)
CROP = 100        # the moving residues of a crop (upside3.md 8.3.5 L5, the L5a pilot)
SEED = 20261129   # the pilot's
MINIBATCH = 129   # proteins a step on 32 A100-40GB (repo plan.md Phase 57)


def crop_of(code, n_res):
    """The crop of a protein of n_res residues, or None when it trains whole."""
    if n_res <= MAX_WHOLE:
        return None
    start = int(np.random.default_rng([SEED, CROP, zlib.crc32(code.encode())]).integers(0, n_res - CROP + 1))
    return start + 1, start + CROP


def main():
    build, checks, out = sys.argv[1:4]
    drop = {r['id']: r['drop'] == 'True' for r in csv.DictReader(open(checks), delimiter='\t')}
    rows = [r for r in csv.DictReader(open(build), delimiter='\t')
            if r['split'] == 'train' and r['status'].startswith('written')]
    assert all(r['id'] in drop for r in rows), 'a written training protein is not in %s' % checks
    rows = [r for r in rows if not drop[r['id']]]
    n_crop = 0
    with open(os.path.join(out, 'pdb_list'), 'w') as f:
        f.write('prot crop\n')
        for r in rows:
            crop = crop_of(r['id'], int(r['n_res']))
            n_crop += crop is not None
            f.write('%s %s\n' % (r['id'], '-' if crop is None else '%i-%i' % crop))
    order = np.random.default_rng([SEED, MINIBATCH]).permutation([r['id'] for r in rows])
    n_mb = int(round(len(rows) / MINIBATCH))
    with open(os.path.join(out, 'minibatches'), 'w') as f:
        for i in range(n_mb):
            f.write(' '.join(order[i::n_mb]) + '\n')
    print('%s: %i training proteins (%i dropped by the coordinate checks), %i whole, %i crops of %i residues; '
          '%i minibatches of %s' % (out, len(rows), sum(drop.values()), len(rows) - n_crop, n_crop, CROP, n_mb,
                                    ' or '.join(map(str, sorted({len(order[i::n_mb]) for i in range(n_mb)})))))


if __name__ == '__main__':
    main()
