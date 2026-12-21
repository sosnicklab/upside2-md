"""The trainer's inputs from the structures fetch_structures.sh downloaded (README.md).

    python3 build_inputs.py LIST STRUCT_DIR OUT_DIR N_PROC

For every row of LIST (protein_list.tsv), writes what the trainer reads (training/README.md "What a run needs") to
OUT_DIR/<split>/: <id>.fasta (a * before each residue whose peptide bond before it is cis in the native, which the
omega spring then holds cis), <id>.initial.pkl (the N, CA, C positions, (3 n_res, 3, 1) float64, centred, FF2's layout)
and <id>.chi, so the training, validation and test proteins sit in separate directories. The residues are read by
PDB_to_initial_structure.read_residues, as the trainer's other inputs were made, and those with N, CA and C are kept:
  - PDB: the chain of the entry's mmCIF (author chain id), altloc A, its one segment holding amino acids; their sequence
    must lie in the row's SEQRES. A chain with insertion codes is renumbered 1..n first, since read_residues refuses
    them for the .chi file's integer residue numbers, which the trainer does not read;
  - AlphaFold: the model's residues over region; their sequence must equal the row's.
A protein is not written if its backbone has a gap (an N more than 2 A from the previous C), which the trainer would
drop, or if read_residues refuses a residue. OUT_DIR/build.tsv has one row per protein: written or why not, the
residues written (a terminal residue without its full backbone is left out, so this can be below the list's n_res),
and the native non-proline cis peptides (omega under 90 degrees before a residue other than proline; plan.md Phase
59).
"""
import csv
import os
import pickle
import sys
from multiprocessing import Pool

import numpy as np
import prody

sys.path.insert(0, os.path.join(os.environ['UPSIDE_HOME'], 'py'))
import PDB_to_initial_structure as pis  # noqa: E402

DEG = np.pi / 180.


def read_chain(row, struct_dir):
    """The row's residues with a note, or None with the reason it cannot be used."""
    note = ''
    if row['source'] == 'PDB':
        atoms = prody.parseMMCIF(os.path.join(struct_dir, 'pdb', row['id'][:4] + '.cif.gz'), chain=row['id'][4:])
        if any(atoms.getIcodes()):
            keys = list(zip(atoms.getSegnames(), atoms.getResnums(), atoms.getIcodes()))
            number = {k: i + 1 for i, k in enumerate(dict.fromkeys(keys))}
            atoms.setResnums([number[k] for k in keys])
            atoms.setIcodes([''] * len(keys))
            note = 'renumbered (insertion codes)'
    else:
        first, last = map(int, row['region'].split('-'))
        atoms = prody.parsePDB(os.path.join(struct_dir, 'afdb', row['id'] + '-model_v6.pdb'))
        atoms = atoms.select('resnum %i to %i' % (first, last))
    # an mmCIF chain's polymer, ligands and waters are separate segments, which prody reads as chains
    try:
        parts = [p for p in (pis.read_residues(ch)[0] for ch in atoms.getHierView().iterChains()) if p]
    except RuntimeError as e:   # read_residues refuses an unknown amino acid
        return None, str(e)
    if len(parts) != 1:
        return None, '%i segments with amino acids' % len(parts)
    res = [r for r in parts[0] if np.all(np.isfinite(np.array((r.N, r.CA, r.C))))]
    seq = ''.join(pis.one_letter_aa[r.restype] for r in res)
    if (seq not in row['seq']) if row['source'] == 'PDB' else (seq != row['seq']):
        return None, 'sequence differs from the list'
    gap = max(np.linalg.norm(b.N - a.C) for a, b in zip(res[:-1], res[1:]))
    if gap > 2.:
        return None, 'backbone gap %.2f A' % gap
    return res, note


def write_inputs(res, base, source):
    coords = np.array([x for r in res for x in (r.N, r.CA, r.C)])
    coords -= coords.mean(axis=0)
    with open(base + '.initial.pkl', 'wb') as f:
        pickle.dump(coords[:, :, None], f, -1)
    fasta = ''.join(pis.fasta_code(r.restype, r.cis) for r in res)
    with open(base + '.fasta', 'w') as f:
        print('> Created from %s' % source, file=f)
        for i in range(0, len(fasta), 80):
            print(fasta[i:i + 80], file=f)
    with open(base + '.chi', 'w') as f:
        print('residue restype  chain  resnum      chi1     chi2', file=f)
        for i, r in enumerate(res):
            print('% 7i %7s %5s   %6s  % 8.3f % 8.3f' % (i, r.restype, r.chain.getChid(), r.resnum,
                                                        r.chi1 / DEG, r.chi2 / DEG), file=f)


def build(args):
    row, struct_dir, out = args
    prody.confProDy(verbosity='none')
    res, note = read_chain(row, struct_dir)
    if res is None:
        return row['id'], row['source'], row['split'], row['size'], row['n_res'], '0', 'not written: ' + note, '0'
    write_inputs(res, os.path.join(out, row['split'], row['id']), row['id'])
    cis = sum(r.cis and r.restype != 'CPR' for r in res)
    return (row['id'], row['source'], row['split'], row['size'], row['n_res'], str(len(res)),
            ('written; ' + note) if note else 'written', str(cis))


def main(list_path, struct_dir, out, n_proc):
    with open(list_path) as f:
        table = list(csv.DictReader(f, delimiter='\t'))
    for split in sorted({row['split'] for row in table}):
        os.makedirs(os.path.join(out, split), exist_ok=True)
    with Pool(int(n_proc)) as pool:
        report = pool.map(build, [(row, struct_dir, out) for row in table], chunksize=8)
    with open(os.path.join(out, 'build.tsv'), 'w') as f:
        f.write('id\tsource\tsplit\tsize\tn_res_list\tn_res\tstatus\tcis_nonpro\n')
        f.writelines('\t'.join(x) + '\n' for x in report)
    for split in sorted({x[2] for x in report}):
        ok = [x for x in report if x[2] == split and x[6].startswith('written')]
        print('%s: %i written of %i; %i below the list\'s n_res; %i with a non-proline cis peptide'
              % (split, len(ok), sum(x[2] == split for x in report), sum(x[5] != x[4] for x in ok),
                 sum(x[7] != '0' for x in ok)))
    for x in report:
        if not x[6].startswith('written') or x[5] != x[4] or 'renumbered' in x[6]:
            print('%s %s %s: %s, %s of %s residues' % (x[0], x[1], x[2], x[6], x[5], x[4]))


if __name__ == '__main__':
    if len(sys.argv) != 5:
        print(__doc__)
        raise SystemExit(1)
    main(*sys.argv[1:])
