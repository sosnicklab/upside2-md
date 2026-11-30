"""Filter the PISCES chains and split them by CATH topology into train / val / test (no structures read).

Usage: python pdb_split.py <lists_dir> <out_dir>

Reads <lists_dir>/pdb_chains.tsv, pdb_meta.jsonl and the id lists of the 456 training proteins (old456.txt) and of the
current test proteins (ids_panel44.txt, ids_mdcath89.txt, ids_bench.txt). Writes <out_dir>/pdb_pool.tsv (every chain,
its exclusion reason or its split, size and rank), heldout_topologies.txt and heldout.fasta (the val and test chains
and the current test proteins, the targets of the AlphaFold leakage screen).
"""
import json
import os
import sys

import numpy as np
import pandas as pd

from config import CFG
from seqsearch import leaks


def topologies(cath):
    return frozenset('.'.join(c.split('.')[:3]) for c in cath.split()) if isinstance(cath, str) else frozenset()


def entry_records(meta, entries):
    """(name, sequence, topologies) of every protein instance of the given entries."""
    out = []
    for line in open(meta):
        e = json.loads(line)
        if e['rcsb_id'] not in entries:
            continue
        for ent in e['polymer_entities']:
            if ent['entity_poly']['rcsb_entity_polymer_type'] != 'Protein':
                continue
            for inst in ent['polymer_entity_instances']:
                ann = inst['rcsb_polymer_instance_annotation'] or []
                cath = ' '.join(a['annotation_id'] for a in ann if a['type'] == 'CATH')
                name = e['rcsb_id'] + inst['rcsb_polymer_entity_instance_container_identifiers']['auth_asym_id']
                out.append((name, ent['entity_poly']['pdbx_seq_one_letter_code_can'].replace('\n', ''),
                            topologies(cath)))
    return out


def read_ids(path):
    return {l.strip().upper()[:4] for l in open(path) if l.strip()}


def main(lists, out):
    t = pd.read_csv(os.path.join(lists, 'pdb_chains.tsv'), sep='\t')
    t['topo'] = t.cath.map(topologies)
    t['size'] = np.where(t.n_obs <= CFG.small_max, 'small', 'large')
    nonstd_ok = t.nonstd.fillna('').map(lambda s: set(s.split()) <= {'MSE'})
    reasons = [
        ('not_monomer', (t.oligomeric_state != 'Monomer') | (t.n_protein_entities != 1) | (t.n_na_entities != 0)),
        ('ligand', t.ligands.notna()),
        ('membrane', t.membrane.notna()),
        ('disulfide', t.n_disulfide > 0),
        ('nonstandard', ~nonstd_ok),
        ('size', (t.n_obs < CFG.size_min) | (t.n_obs > CFG.size_max)),
    ]
    t['excluded'] = ''
    for name, mask in reasons:
        t.loc[mask & (t.excluded == ''), 'excluded'] = name
    print(t.excluded.replace('', 'kept').value_counts().to_string(), '\n')

    old_test = entry_records(os.path.join(lists, 'pdb_meta.jsonl'),
                             read_ids(os.path.join(lists, 'ids_panel44.txt')) |
                             read_ids(os.path.join(lists, 'ids_mdcath89.txt')) |
                             read_ids(os.path.join(lists, 'ids_bench.txt')))
    old_train = entry_records(os.path.join(lists, 'pdb_meta.jsonl'), read_ids(os.path.join(lists, 'old456.txt')))
    pool = t[t.excluded == ''].copy()
    seqs = list(zip(pool.chain, pool.seq))
    pool['near_old_test'] = pool.chain.isin(leaks(seqs, [(n, s) for n, s, _ in old_test], CFG.leak_identity, CFG.coverage))
    pool['near_old456'] = pool.chain.isin(leaks(seqs, [(n, s) for n, s, _ in old_train], CFG.leak_identity, CFG.coverage))
    pool['in_old456'] = pool.chain.str[:4].isin(read_ids(os.path.join(lists, 'old456.txt')))

    # Whole CATH topologies are held out from training. A chain near a current test protein may not train; a chain
    # near one of the 456 may not be held out, since every ff3.x run starts from ff2.1. The largest topologies train.
    n_chain = pool.topo.explode().value_counts()
    split_of = {tp: 'train' for tp in n_chain[n_chain > CFG.max_topology_frac_heldout * len(pool)].index}
    rng = np.random.default_rng(CFG.seed)
    free = sorted(set(n_chain.index) - set(split_of))
    rng.shuffle(free)
    eligible = pool[(pool.topo.map(len) > 0) & ~pool.near_old456]
    target = {'test': CFG.test_frac * len(pool), 'val': CFG.val_frac * len(pool)}

    def n_held(name):
        return eligible.topo.map(lambda s: all(split_of.get(x) == name for x in s)).sum()
    while free:
        held = {name: n_held(name) for name in target}
        short = [name for name in target if held[name] < target[name]]
        if not short:
            break
        split_of[free.pop()] = min(short, key=lambda name: held[name] / target[name])
    for tp in free:
        split_of[tp] = 'train'

    def chain_split(row):
        splits = {split_of[x] for x in row.topo}
        if not splits or splits == {'train'}:
            return 'excluded_near_old_test' if row.near_old_test else 'train'
        if len(splits) > 1:
            return 'excluded_mixed_topology'
        return 'excluded_near_old456' if row.near_old456 else splits.pop()
    pool['split'] = pool.apply(chain_split, axis=1)
    pool['rank'] = 0
    for _, idx in pool.groupby(['split', 'size']).groups.items():
        pool.loc[idx, 'rank'] = rng.permutation(len(idx)) + 1
    t = t.merge(pool[['chain', 'near_old_test', 'near_old456', 'in_old456', 'split', 'rank']], on='chain', how='left')
    t['split'] = t.split.fillna('excluded_' + t.excluded)
    print(pd.crosstab(t.split, t['size']).to_string())

    os.makedirs(out, exist_ok=True)
    t.drop(columns=['topo']).to_csv(os.path.join(out, 'pdb_pool.tsv'), sep='\t', index=False)
    heldout = sorted(tp for tp, s in split_of.items() if s in ('val', 'test'))
    with open(os.path.join(out, 'heldout_topologies.txt'), 'w') as f:
        f.write('\n'.join(heldout) + '\n')
    ho = pool[pool.split.isin(['val', 'test'])]
    with open(os.path.join(out, 'heldout.fasta'), 'w') as f:
        for n, s in list(zip(ho.chain, ho.seq)) + [(n, s) for n, s, _ in old_test]:
            f.write('>%s\n%s\n' % (n, s))
    print('\n%d held-out topologies of %d' % (len(heldout), len(split_of)))


if __name__ == '__main__':
    main(*sys.argv[1:3])
