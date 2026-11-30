"""Sequence identity search with mmseqs2."""
import os
import subprocess
import tempfile


def write_fasta(path, records):
    with open(path, 'w') as f:
        for name, seq in records:
            f.write('>%s\n%s\n' % (name, seq))


def _search(queries, targets, identity, coverage, cov_mode, threads):
    with tempfile.TemporaryDirectory() as d:
        q, t, out = os.path.join(d, 'q.fa'), os.path.join(d, 't.fa'), os.path.join(d, 'hits.m8')
        write_fasta(q, queries)
        write_fasta(t, targets)
        subprocess.run(['mmseqs', 'easy-search', q, t, out, os.path.join(d, 'tmp'), '--min-seq-id', str(identity),
                        '-c', str(coverage), '--cov-mode', str(cov_mode), '--threads', str(threads), '-v', '1',
                        '--format-output', 'query,target'], check=True)
        return [tuple(line.split()) for line in open(out)]


def leaks(queries, targets, identity, coverage, threads=8):
    """{query: [targets]} for pairs at or above identity whose alignment covers either sequence by coverage, so a
    small domain inside a long chain is caught in both directions (cov-mode 1 covers the target, 2 the query)."""
    found = {}
    for mode in (1, 2):
        for a, b in _search(queries, targets, identity, coverage, mode, threads):
            found.setdefault(a, set()).add(b)
    return found
