"""TMbed's transmembrane labels over the kept region of every AlphaFold entry passed by af_confidence.py.

Usage: python af_tmbed.py <lists_dir> <out_dir>

UniProt marks no transmembrane segment on many Swiss-Prot entries of low annotation score, among them outer-membrane
beta barrels and helical membrane enzymes, so the annotation filter cannot find every membrane protein. TMbed
(Bernhofer & Rost 2022, BMC Bioinformatics 23:326) predicts transmembrane helices and beta strands from the sequence.
Its labels come from the authors' predictions for Swiss-Prot of 2022-05-11 (Zenodo 14705941,
<lists_dir>/swissprot_110522_tmbed.preds) where the sequence is unchanged, and otherwise from
<lists_dir>/af_tmbed_local.pred. If an entry has neither, its sequence is written to <out_dir>/af_tmbed_missing.fasta
and the script stops; run TMbed on that file into af_tmbed_local.pred and run this again.

Writes <out_dir>/af_tmbed.tsv: per entry, where its labels came from and how many kept residues TMbed puts in a
transmembrane helix and in a transmembrane beta strand. assemble.py drops every entry with any.
"""
import os
import sys

import pandas as pd


def read_preds(path):
    """accession -> (sequence, labels) from TMbed's 3-line format; a header is 'sp|ACC|...' or 'ACC'."""
    if not os.path.exists(path):
        return {}
    lines = open(path).read().split('\n')
    out = {}
    for i in range(0, len(lines) - 2, 3):
        head = lines[i][1:]
        out[head.split('|')[1] if head.startswith('sp|') else head.split()[0]] = (lines[i + 1], lines[i + 2])
    return out


def main(lists, out):
    af = pd.read_csv(os.path.join(out, 'af_train.tsv'), sep='\t')
    seq = pd.read_csv(os.path.join(lists, 'af_annot.tsv'), sep='\t').set_index('acc').seq
    sources = [('swissprot_110522', read_preds(os.path.join(lists, 'swissprot_110522_tmbed.preds'))),
               ('local', read_preds(os.path.join(lists, 'af_tmbed_local.pred')))]
    rows, missing = [], []
    for r in af.itertuples():
        hit = [(name, p[r.acc][1]) for name, p in sources if r.acc in p and p[r.acc][0] == seq[r.acc]]
        if not hit:
            missing.append(r.acc)
            continue
        name, labels = hit[0]
        kept = labels[r.start - 1:r.end]
        rows.append(dict(acc=r.acc, labels=name, tm_helix=sum(c in 'Hh' for c in kept),
                         tm_strand=sum(c in 'Bb' for c in kept)))
    if missing:
        path = os.path.join(out, 'af_tmbed_missing.fasta')
        with open(path, 'w') as f:
            f.writelines('>%s\n%s\n' % (acc, seq[acc]) for acc in missing)
        sys.exit('%d entries have no TMbed labels: run TMbed on %s into %s, then run this again'
                 % (len(missing), path, os.path.join(lists, 'af_tmbed_local.pred')))

    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(out, 'af_tmbed.tsv'), sep='\t', index=False)
    print('labels from', t.labels.value_counts().to_dict())
    print('with a transmembrane helix %d, a transmembrane beta strand %d, either %d of %d'
          % ((t.tm_helix > 0).sum(), (t.tm_strand > 0).sum(), ((t.tm_helix + t.tm_strand) > 0).sum(), len(t)))


if __name__ == '__main__':
    main(*sys.argv[1:3])
