"""Check the structures fetch_structures.sh downloaded against protein_list.tsv (README.md).

    python3 check_structures.py LIST OUT_DIR

PDB: the chain is in the entry's mmCIF (author chain id) and its observed residues number n_res, as RCSB counts them
(residues with any coordinate, in any altloc). AlphaFold: the model's residues over region equal seq, and their pLDDT
(B-factor) has the listed mean and minimum. Writes OUT_DIR/check.tsv, one row per protein that fails, and prints the
counts.
"""
import csv
import os
import sys

import numpy as np
import prody

THREE = dict(ALA='A', ARG='R', ASN='N', ASP='D', CYS='C', GLN='Q', GLU='E', GLY='G', HIS='H', ILE='I', LEU='L',
             LYS='K', MET='M', PHE='F', PRO='P', SER='S', THR='T', TRP='W', TYR='Y', VAL='V', MSE='M')


def check_pdb(row, out):
    entry, chain = row['id'][:4], row['id'][4:]
    path = '%s/pdb/%s.cif.gz' % (out, entry)
    if not os.path.exists(path):
        return 'no file'
    atoms = prody.parseMMCIF(path, chain=chain, altloc='all')
    if atoms is None:
        return 'chain %s absent' % chain
    keep = np.isin(atoms.getResnames(), list(THREE))
    n = len(set(zip(atoms.getResnums()[keep], atoms.getIcodes()[keep])))
    return None if n == int(row['n_res']) else 'observed residues %d, list %s' % (n, row['n_res'])


def check_af(row, out):
    path = '%s/afdb/%s-model_v6.pdb' % (out, row['id'])
    if not os.path.exists(path):
        return 'no file'
    atoms = prody.parsePDB(path)
    first, last = map(int, row['region'].split('-'))
    resnum = atoms.getResnums()
    keep = (atoms.getNames() == 'CA') & (resnum >= first) & (resnum <= last)
    seq = ''.join(THREE[r] for r in atoms.getResnames()[keep])
    plddt = atoms.getBetas()[keep]
    if seq != row['seq']:
        return 'sequence over %s differs' % row['region']
    if abs(plddt.mean() - float(row['plddt_mean'])) > 0.01 or abs(plddt.min() - float(row['plddt_min'])) > 0.01:
        return 'pLDDT mean %.2f min %.2f, list %s %s' % (plddt.mean(), plddt.min(), row['plddt_mean'], row['plddt_min'])
    return None


def main(list_path, out):
    prody.confProDy(verbosity='none')
    with open(list_path) as f:
        table = list(csv.DictReader(f, delimiter='\t'))
    fails = []
    for row in table:
        why = check_pdb(row, out) if row['source'] == 'PDB' else check_af(row, out)
        if why:
            fails.append((row['id'], row['source'], row['split'], why))
    with open('%s/check.tsv' % out, 'w') as f:
        f.write('id\tsource\tsplit\twhy\n')
        f.writelines('\t'.join(x) + '\n' for x in fails)
    for source in sorted({row['source'] for row in table}):
        n = sum(row['source'] == source for row in table)
        n_fail = sum(x[1] == source for x in fails)
        print('%s: %d checked, %d pass, %d fail' % (source, n, n - n_fail, n_fail))


if __name__ == '__main__':
    main(*sys.argv[1:])
