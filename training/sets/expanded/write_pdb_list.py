"""The trainer's pdb_list of the training split (ConDiv.py, training/README.md) from build_inputs.py's build.tsv.

    python3 write_pdb_list.py BUILD_TSV OUT

Every training protein build_inputs.py wrote, one a line after the header `prot crop`: a protein of up to MAX_WHOLE
residues trains whole (`-`); a larger one as a crop of CROP residues, `start-end` (1-based, inclusive, in the prepared
input's residues), the rest frozen at the native (upside3.md 8.3.5 L5). The crop's position is seeded by the code, the
L5a pilot's rule, so it stays fixed for the run and a rebuild gives the same crops.
"""
import csv
import sys
import zlib

import numpy as np

MAX_WHOLE = 150   # the training set's length range ends at 150 (README.md)
CROP = 100        # the moving residues of a crop (upside3.md 8.3.5 L5, the L5a pilot)
SEED = 20261129   # the pilot's


def crop_of(code, n_res):
    """The crop of a protein of n_res residues, or None when it trains whole."""
    if n_res <= MAX_WHOLE:
        return None
    start = int(np.random.default_rng([SEED, CROP, zlib.crc32(code.encode())]).integers(0, n_res - CROP + 1))
    return start + 1, start + CROP


def main():
    build, out = sys.argv[1:3]
    rows = [r for r in csv.DictReader(open(build), delimiter='\t')
            if r['split'] == 'train' and r['status'].startswith('written')]
    n_crop = 0
    with open(out, 'w') as f:
        f.write('prot crop\n')
        for r in rows:
            crop = crop_of(r['id'], int(r['n_res']))
            n_crop += crop is not None
            f.write('%s %s\n' % (r['id'], '-' if crop is None else '%i-%i' % crop))
    print('%s: %i training proteins, %i whole, %i crops of %i residues' % (out, len(rows), len(rows) - n_crop, n_crop,
                                                                          CROP))


if __name__ == '__main__':
    main()
