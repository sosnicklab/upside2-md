"""One list of the planned proteins, PDB and AlphaFold, with split, size class and rank.

Usage: python assemble.py <out_dir>

Writes <out_dir>/protein_list.tsv (one row per protein) and prints the counts by split, size, source and CATH class.
AlphaFold entries with a transmembrane residue in af_tmbed.py's labels are dropped and the rest ranked again, so a
budget still takes, in each (split, size, source), the rows of rank 1 to N.
"""
import os
import sys

import pandas as pd

CLASS = {'1': 'mainly alpha', '2': 'mainly beta', '3': 'alpha beta', '4': 'few SS', '6': 'special'}


def cath_class(labels):
    c = {x[0] for x in str(labels).split() if x[:1] in CLASS}
    return CLASS[c.pop()] if len(c) == 1 else ('mixed' if c else 'unlabelled')


def topology_labelled(labels):
    """Every domain carries a CATH topology; TED writes '-' for a domain it gives none."""
    c = str(labels).split()
    return bool(c) and all(x.count('.') >= 2 for x in c)


def main(out):
    pdb = pd.read_csv(os.path.join(out, 'pdb_pool.tsv'), sep='\t')
    pdb = pdb[pdb.split.isin(['train', 'val', 'test'])]
    pdb = pd.DataFrame(dict(
        id=pdb.chain, source='PDB', split=pdb.split, size=pdb['size'], rank=pdb['rank'].astype(int),
        n_res=pdb.n_obs, region='observed chain', resolution=pdb.resol, plddt_mean='', plddt_min='', pae_mean='',
        pae_domain_pair_max='', cath=pdb.cath.fillna(''), fold_checked=pdb.cath.notna(), uniprot=pdb.uniprot.fillna(''),
        organism=pdb.organism, in_old456=pdb.in_old456, seq=pdb.seq))
    af = pd.read_csv(os.path.join(out, 'af_train.tsv'), sep='\t')
    tm = pd.read_csv(os.path.join(out, 'af_tmbed.tsv'), sep='\t').set_index('acc')
    membrane = (tm.tm_helix + tm.tm_strand > 0)[af.acc].values
    print('AlphaFold entries TMbed puts in a membrane, dropped: %d of %d\n' % (membrane.sum(), len(af)))
    af = af[~membrane].sort_values(['size', 'rank'])
    af['rank'] = af.groupby('size').cumcount() + 1
    af = pd.DataFrame(dict(
        id='AF-' + af.acc + '-F1', source='AFDB', split='train', size=af['size'], rank=af['rank'],
        n_res=af.n_res.astype(int), region=af.start.astype(int).astype(str) + '-' + af.end.astype(int).astype(str),
        resolution='', plddt_mean=af.plddt_mean, plddt_min=af.plddt_min, pae_mean=af.pae_mean,
        pae_domain_pair_max=af.pae_domain_pair_max, cath=af.ted_cath.fillna(''),
        fold_checked=af.ted_cath.fillna('').map(topology_labelled),
        uniprot=af.acc, organism=af.organism, in_old456=False, seq=af.seq))
    t = pd.concat([pdb, af], ignore_index=True)
    t['cath_class'] = t.cath.map(cath_class)
    t = t.sort_values(['split', 'size', 'source', 'rank'], ascending=[False, False, False, True])
    t.to_csv(os.path.join(out, 'protein_list.tsv'), sep='\t', index=False)

    print(pd.crosstab([t.split, t['size']], t.source, margins=True).to_string(), '\n')
    print(pd.crosstab([t.split, t.source], t.cath_class).to_string(), '\n')
    print('no fold label (TED or CATH):', (~t.fold_checked).groupby([t.split, t.source]).sum().to_string())
    print('\nn_res by split and size:\n', t.groupby(['split', 'size']).n_res.describe()[['min', '50%', 'max']].to_string())


if __name__ == '__main__':
    main(sys.argv[1])
