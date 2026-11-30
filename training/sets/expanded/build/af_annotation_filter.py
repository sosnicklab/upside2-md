"""Annotation filter of the Swiss-Prot AlphaFold candidates (no structures read).

Usage: python af_annotation_filter.py <uniprot.tsv.gz> <out.tsv> <out.fasta>

A soluble single-chain protein whose fold the force field can own: no membrane segment, no disulfide (Upside has no
disulfide term), no annotated cofactor or ligand keyword (AlphaFold builds the bound fold without it), no annotated
oligomer or complex (its interface would be trained as surface), one mature chain and no propeptide, the 20 standard
residues only, and no residue type above 80% of the sequence (AF2 SI 1.2.5). The mature chain is kept as the region the confidence
filter later trims.
"""
import re
import sys

import pandas as pd

from config import CFG

OLIGOMER = re.compile(r'\b(homo|hetero)(di|tri|tetra|penta|hexa|hepta|octa|nona|deca|dodeca|oligo|multi)mer'
                      r'|component of|part of (the|a|an)\b|forms? (a |an )?(\w+ )?complex', re.I)
CHAIN = re.compile(r'CHAIN (\d+)\.\.(\d+)')
STANDARD = set('ACDEFGHIKLMNPQRSTVWY')
# metals, iron-sulfur clusters, heme, flavins, nicotinamides and other bound cofactors (UniProt keyword ids)
LIGAND_KW = {'KW-%04d' % k for k in (349, 408, 479, 862, 106, 460, 464, 186, 533, 170, 411, 1, 3, 4, 285, 274, 288,
                                     520, 521, 663, 786, 92, 450, 846, 148, 157, 500, 826)}


def main(tsv, out, fasta):
    t = pd.read_csv(tsv, sep='\t', dtype=str).fillna('')
    t['Length'] = t.Length.astype(int)
    reasons = {
        'membrane': (t.Transmembrane != '') | (t.Intramembrane != ''),
        'disulfide': t['Disulfide bond'] != '',
        'cofactor': (t.Cofactor != '') | t['Keyword ID'].map(lambda k: bool(set(k.split('; ')) & LIGAND_KW)),
        'oligomer': t['Subunit structure'].map(lambda x: bool(OLIGOMER.search(x))),
        'propeptide': t.Propeptide != '',
        'nonstandard': ~t.Sequence.map(lambda s: set(s) <= STANDARD),
        'low_complexity': t.Sequence.map(lambda s: max(s.count(a) for a in set(s)) > 0.8 * len(s)),
    }
    chains = t.Chain.map(CHAIN.findall)
    reasons['not_one_chain'] = chains.map(len) != 1
    keep = ~pd.concat(reasons, axis=1).any(axis=1)
    for k, v in reasons.items():
        print('%-15s %7d' % (k, v.sum()))
    t = t[keep].copy()
    span = chains[keep].map(lambda c: (int(c[0][0]), int(c[0][1])))
    t['mature_start'] = span.map(lambda s: s[0])
    t['mature_end'] = span.map(lambda s: s[1])
    t = t[(t.mature_end - t.mature_start + 1) >= CFG.size_min]
    print('kept %d of %d' % (len(t), len(keep)))
    cols = ['Entry', 'Length', 'Organism (ID)', 'Organism', 'Subunit structure', 'mature_start', 'mature_end', 'Sequence']
    t[cols].rename(columns={'Entry': 'acc', 'Length': 'length', 'Organism (ID)': 'taxid', 'Organism': 'organism',
                            'Subunit structure': 'subunit', 'Sequence': 'seq'}).to_csv(out, sep='\t', index=False)
    with open(fasta, 'w') as f:
        for acc, s, a, b in zip(t.Entry, t.Sequence, t.mature_start, t.mature_end):
            f.write('>%s\n%s\n' % (acc, s[a - 1:b]))


if __name__ == '__main__':
    main(*sys.argv[1:4])
