"""AlphaFold confidence filter and selection of the AlphaFold training entries (scores only, no coordinates).

Usage: python af_confidence.py <lists_dir> <out_dir> [n_clusters]

For each 30%-identity cluster of the annotation-filtered Swiss-Prot candidates, in a seeded random order, its members
are tried in a seeded random order (at most `TRIES`) until one passes. A member passes when:
  * its sequence is not within 30% identity of a held-out PDB chain or a current test protein;
  * within its mature chain, the termini below pLDDT 70 are trimmed, every kept residue is at or above 70, the kept
    mean is at or above 90, and the kept length lies in a size class (50-150 small, 151-500 large);
  * the mean PAE over the kept chain is at most 5 A, and so is the mean PAE between every pair of its TED domains;
  * no TED domain inside the kept chain carries a held-out CATH topology, and TED's domain sequences match the model.
The pLDDT comes from AFDB's confidence file, the sequence check and PAE from its API and PAE file (v6), the domains
from the TED API; requests to each host are rate-limited.
Selection stops in each size class at af_per_pdb times its PDB training count. One record per tried member is cached in
<out_dir>/af_tried.jsonl, so a rerun resumes without refetching.
"""
import hashlib
import json
import os
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests

from config import CFG
from seqsearch import leaks

AFDB = 'https://alphafold.ebi.ac.uk'
TED = 'https://ted.cathdb.info/api/v1/uniprot/summary/'
TRIES = 3
WORKERS = 4
SESSION = requests.Session()


class Throttle:
    """Requests to one host, shared by every thread: the rate halves on a 429 (once per pause, however many threads
    are refused together) and grows 10% after `calm` clean requests, between `lo` and `hi` a second, so it settles
    below the server's limit."""
    def __init__(self, per_s, lo=0.25, hi=6.0, calm=500):
        self.rate, self.lo, self.hi, self.calm = per_s, lo, hi, calm
        self.next, self.hold, self.clean, self.lock = 0.0, 0.0, 0, threading.Lock()

    def wait(self):
        with self.lock:
            now = time.monotonic()
            t = max(now, self.next)
            self.next = t + 1.0 / self.rate
        time.sleep(t - now)

    def ok(self):
        with self.lock:
            self.clean += 1
            if self.clean >= self.calm:
                self.clean, self.rate = 0, min(self.hi, 1.1 * self.rate)

    def refused(self, pause):
        with self.lock:
            now = time.monotonic()
            if now < self.hold:
                return None
            self.clean, self.rate = 0, max(self.lo, 0.5 * self.rate)
            self.hold = now + pause
            self.next = max(self.next, self.hold)
            return self.rate


AFDB_RATE, TED_RATE = Throttle(1.0, hi=4.0), Throttle(2.0)


def get_json(url, throttle):
    """The decoded JSON at url, None if absent; a 429 waits under the throttle, other errors retry 8 times."""
    failures = 0
    while True:
        throttle.wait()
        try:
            r = SESSION.get(url, timeout=120)
            if r.status_code == 404:
                return None
            if r.status_code == 429:
                rate = throttle.refused(float(r.headers.get('Retry-After', 60)))
                if rate is not None:
                    print('  %s 429 from %s %s, rate now %.2f/s'
                          % (time.strftime('%H:%M:%S'), url.split('/')[2], url.split('/')[3], rate), flush=True)
                continue
            r.raise_for_status()
            throttle.ok()
            return r.json()
        except (requests.RequestException, ValueError) as e:
            failures += 1
            if failures == 8:
                raise RuntimeError('%s failed 8 times' % url)
            print('  %s failed (%s), retry %d' % (url, e, failures), flush=True)
            time.sleep(10 * failures)


def segments(chopping):
    return [tuple(int(x) for x in seg.split('-')) for seg in chopping.split('_')]


def evaluate(acc, mature_start, mature_end, seq, heldout_topo):
    rec = dict(acc=acc)
    conf = get_json('%s/files/AF-%s-F1-confidence_v6.json' % (AFDB, acc), AFDB_RATE)
    if conf is None:
        return dict(rec, fail='no_model')
    plddt = np.array(conf['confidenceScore'], dtype=float)
    if len(plddt) != len(seq):
        return dict(rec, fail='sequence_mismatch')
    a, b = mature_start - 1, mature_end            # kept region [a, b) in 0-based residue index
    while a < b and plddt[a] < CFG.plddt_trim:
        a += 1
    while b > a and plddt[b - 1] < CFG.plddt_trim:
        b -= 1
    kept = plddt[a:b]
    rec.update(start=a + 1, end=b, n_res=b - a, plddt_mean=round(kept.mean(), 2) if len(kept) else 0.0,
               plddt_min=round(kept.min(), 2) if len(kept) else 0.0, global_plddt=round(plddt.mean(), 2))
    if not CFG.size_min <= b - a <= CFG.size_max:
        return dict(rec, fail='kept_size')
    if kept.min() < CFG.plddt_trim:
        return dict(rec, fail='internal_low_plddt')
    if kept.mean() < CFG.plddt_mean_min:
        return dict(rec, fail='mean_plddt')

    pred = [e for e in get_json('%s/api/prediction/%s' % (AFDB, acc), AFDB_RATE) or []
            if e['entryId'] == 'AF-%s-F1' % acc]
    if not pred or pred[0]['uniprotSequence'] != seq or pred[0]['sequenceStart'] != 1:
        return dict(rec, fail='sequence_mismatch')
    pred = pred[0]
    pae = np.array(get_json(pred['paeDocUrl'], AFDB_RATE)[0]['predicted_aligned_error'], dtype=float)
    pae = 0.5 * (pae + pae.T)[a:b, a:b]
    rec['pae_mean'] = round(pae.mean(), 2)
    if pae.mean() > CFG.pae_mean_max:
        return dict(rec, fail='pae_mean')

    ted = (get_json(TED + acc, TED_RATE) or {}).get('data', [])
    doms = []
    for d in ted:
        seg = segments(d['chopping'])
        if hashlib.md5(''.join(seq[s - 1:e] for s, e in seg).encode()).hexdigest() != d['md5_domain']:
            return dict(rec, fail='ted_mismatch')
        idx = np.concatenate([np.arange(s - 1, e) for s, e in seg]) - a
        if idx.min() >= 0 and idx.max() < b - a:   # domains wholly inside the kept chain
            doms.append((idx, d.get('cath_label') or ''))
    topo = sorted({'.'.join(c.split('.')[:3]) for _, c in doms if c.count('.') >= 2})
    pair = [pae[np.ix_(i, j)].mean() for k, (i, _) in enumerate(doms) for j, _ in doms[k + 1:]]
    rec.update(n_ted=len(doms), ted_cath=' '.join(c for _, c in doms), ted_topologies=' '.join(topo),
               pae_domain_pair_max=round(max(pair), 2) if pair else 0.0)
    if pair and max(pair) > CFG.pae_domain_pair_max:
        return dict(rec, fail='pae_domain_pair')
    if set(topo) & heldout_topo:
        return dict(rec, fail='heldout_topology')
    rec['size'] = 'small' if b - a <= CFG.small_max else 'large'
    return dict(rec, fail='')


def try_cluster(members, cand, heldout_topo, cache):
    """Records of the members tried in order, ending at the first that passes."""
    out = []
    for acc in members:
        rec = cache.get(acc) or evaluate(acc, int(cand.mature_start[acc]), int(cand.mature_end[acc]), cand.seq[acc],
                                         heldout_topo)
        out.append(rec)
        if rec['fail'] == '':
            break
    return out


def main(lists, out, n_clusters=None):
    cand = pd.read_csv(os.path.join(lists, 'af_annot.tsv'), sep='\t').set_index('acc')
    clusters = pd.read_csv(os.path.join(out, '..', 'work', 'af30_cluster.tsv'), sep='\t', header=None,
                           names=['rep', 'acc'])
    heldout = [(l[1:].strip(), s.strip()) for l, s in zip(*[iter(open(os.path.join(out, 'heldout.fasta')))] * 2)]
    heldout_topo = {l.strip() for l in open(os.path.join(out, 'heldout_topologies.txt')) if l.strip()}
    pdb = pd.read_csv(os.path.join(out, 'pdb_pool.tsv'), sep='\t')
    target = {size: CFG.af_per_pdb * n for size, n in pdb[pdb.split == 'train']['size'].value_counts().items()}
    print('targets', target, flush=True)

    mature = [(acc, s[a - 1:b]) for acc, s, a, b in zip(cand.index, cand.seq, cand.mature_start, cand.mature_end)]
    leaked = leaks(mature, heldout, CFG.leak_identity, CFG.coverage)
    print('%d of %d candidates within %.0f%% of a held-out or current test protein'
          % (len(leaked), len(cand), 100 * CFG.leak_identity), flush=True)

    rng = np.random.default_rng(CFG.seed)
    reps = np.array(sorted(clusters.rep.unique()), dtype=object)
    rng.shuffle(reps)
    members = clusters.groupby('rep').acc.apply(list).to_dict()
    order = []
    for r in reps[:int(n_clusters) if n_clusters else len(reps)]:
        m = [x for x in members[r] if x not in leaked]
        rng.shuffle(m)
        order.append((r, m[:TRIES]))

    cache_path = os.path.join(out, 'af_tried.jsonl')
    cache = {}
    if os.path.exists(cache_path):
        cache = {r['acc']: r for r in map(json.loads, open(cache_path))}
    accepted = {size: [] for size in target}
    pool = ThreadPoolExecutor(WORKERS)
    with open(cache_path, 'a') as f:
        batch = 64
        for k in range(0, len(order), batch):
            chunk = order[k:k + batch]
            futs = [pool.submit(try_cluster, m, cand, heldout_topo, cache) for _, m in chunk]
            for (r, _), fu in zip(chunk, futs):   # accept in rank order, the passing member of each cluster
                recs = fu.result()
                for rec in recs:
                    if rec['acc'] not in cache:
                        cache[rec['acc']] = dict(rec, cluster=r)
                        f.write(json.dumps(cache[rec['acc']]) + '\n')
                hit = recs[-1] if recs and recs[-1]['fail'] == '' else None
                if hit and len(accepted[hit['size']]) < target[hit['size']]:
                    accepted[hit['size']].append(hit['acc'])
            f.flush()
            print('%s %d clusters tried: %s, AFDB rate %.2f/s' % (time.strftime('%H:%M:%S'), k + len(chunk),
                  {t: len(v) for t, v in accepted.items()}, AFDB_RATE.rate), flush=True)
            if all(len(accepted[t]) >= target[t] for t in target):
                break

    rows = []
    for size, accs in accepted.items():
        for rank, acc in enumerate(accs, 1):
            c = cand.loc[acc]
            rows.append(dict(cache[acc], rank=rank, organism=c.organism, taxid=c.taxid, length=c.length,
                             subunit=c.subunit, seq=c.seq[cache[acc]['start'] - 1:cache[acc]['end']]))
    pd.DataFrame(rows).to_csv(os.path.join(out, 'af_train.tsv'), sep='\t', index=False)
    tried = pd.DataFrame(list(cache.values()))
    print(tried.fail.replace('', 'pass').value_counts().to_string())


if __name__ == '__main__':
    main(*sys.argv[1:4])
