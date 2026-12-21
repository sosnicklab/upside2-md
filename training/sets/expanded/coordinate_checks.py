"""The checks that need coordinates (README.md "Coordinate checks"; repo plan.md Phase 57 step 8, findings 1.54), over
every protein build_inputs.py wrote.

    python3 coordinate_checks.py LIST STRUCT_DIR INPUT_DIR REF_DIR OUT_DIR N_PROC

LIST is protein_list.tsv, STRUCT_DIR the structures fetch_structures.sh downloaded (pdb/, afdb/), INPUT_DIR
build_inputs.py's output (build.tsv, <split>/<id>.fasta and .initial.pkl), REF_DIR upside456's trainer inputs
(<code>.initial.pkl). Needs scikit-learn, Biopython and foldseek on PATH. Two rules are calibrated on a control whose
answer is known, since their first forms failed it (scikit-learn's default RANSAC threshold flagged 19% of Jumper's
own 456; TM 0.5 flagged 93% of the training proteins already checked by CATH):
  - Rg (Jumper 2018 S1 Text p. 3 removes outliers of log Rg against log N, to avoid non-globular proteins and subunits
    of complexes): Rg over the N, CA, C of each .initial.pkl, what the trainer simulates (a crop's whole chain). The
    reference is the least-squares line of log Rg on log N over the 456, which passed Jumper's filter; an outlier lies
    above it by more than the least compact of the 456 does.
  - Exposed hydrophobic surface, for unannotated oligomers: the chain alone (the PDB entry's chain and its standard
    residues, Biopython's altloc; the AlphaFold model over region), heavy atoms, Biopython's Shrake-Rupley (probe
    1.4 A). A residue is exposed at relative SASA 0.25 or more against Tien et al. 2013's theoretical maxima
    (Biopython's 'Wilke' scale); the hydrophobic residues are the Kyte-Doolittle positive ones. f_h, the exposed
    hydrophobic residues over the exposed residues, is an outlier above the pooled median + 3 x 1.4826 x MAD.
  - Fold leakage: foldseek easy-search, exhaustive, TM-align, of every training protein's prepared N, CA, C against
    the val and test proteins'; a protein's score is its best TM-score normalised by either chain. The training
    proteins whose CATH topologies were checked against the held-out ones (fold_checked True) are the control; a leak
    is an unchecked one scoring above the control's 99th percentile.
OUT_DIR/coordinate_checks.tsv has a row per protein, its measures and flags, and `drop`, true for a training protein
any rule flags; write_pdb_list.py leaves those out. foldseek's hits are kept in OUT_DIR/foldseek.m8.
"""
import csv
import glob
import gzip
import os
import pickle
import shutil
import subprocess as sp
import sys
from multiprocessing import Pool

import numpy as np
from Bio.Data.IUPACData import protein_letters_1to3
from Bio.Data.PDBData import residue_sasa_scales
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.SASA import ShrakeRupley

MAX_ASA = residue_sasa_scales['Wilke']
HYDROPHOBIC = {'ILE', 'VAL', 'LEU', 'PHE', 'CYS', 'MET', 'ALA'}
EXPOSED = 0.25
MAD_CUT = 3.
CONTROL_QUANTILE = 0.99


def load_backbone(path):
    return pickle.load(open(path, 'rb'), encoding='latin1')[:, :, 0]


def backbone(input_dir, row):
    return load_backbone(os.path.join(input_dir, row['split'], row['id'] + '.initial.pkl'))


def radius_of_gyration(x):
    return np.sqrt(((x - x.mean(0)) ** 2).sum(1).mean())


def exposure(args):
    """The exposed residues and the exposed hydrophobic ones of the row's chain alone."""
    row, struct_dir = args
    if row['source'] == 'PDB':
        s = MMCIFParser(QUIET=True).get_structure(row['id'], gzip.open(
            os.path.join(struct_dir, 'pdb', row['id'][:4] + '.cif.gz'), 'rt'))
        chain = s[0][row['id'][4:]]
        keep = {r.id for r in chain if r.id[0] == ' '}
    else:
        s = PDBParser(QUIET=True).get_structure(row['id'], os.path.join(struct_dir, 'afdb', row['id'] + '-model_v6.pdb'))
        first, last = map(int, row['region'].split('-'))
        chain = s[0]['A']
        keep = {r.id for r in chain if r.id[0] == ' ' and first <= r.id[1] <= last}
    for i in [r.id for r in chain if r.id not in keep]:
        chain.detach_child(i)
    for r in chain:
        for a in [a for a in r if a.element in ('H', 'D')]:
            r.detach_child(a.id)
    ShrakeRupley(probe_radius=1.4).compute(chain, level='R')
    exposed = [r.get_resname() for r in chain if r.sasa / MAX_ASA[r.get_resname()] >= EXPOSED]
    return len(exposed), sum(r in HYDROPHOBIC for r in exposed)


def write_backbone_pdb(path, x, fasta):
    seq = ''.join(l.strip() for l in open(fasta) if not l.startswith('>')).replace('*', '')
    assert len(x) == 3 * len(seq), (fasta, len(x), len(seq))
    with open(path, 'w') as f:
        for i, xyz in enumerate(x):
            name = ('N', 'CA', 'C')[i % 3]
            f.write('ATOM  %5d %-4s %3s A%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n'
                    % (i + 1, ' ' + name, protein_letters_1to3[seq[i // 3]].upper(), i // 3 + 1, *xyz, name[0]))


def fold_scores(rows, input_dir, out, n_proc):
    """Each training protein's best TM-score, normalised by either chain, against the val and test proteins."""
    work = os.path.join(out, 'foldseek_work')
    shutil.rmtree(work, ignore_errors=True)
    for d, splits in (('query', ('train',)), ('target', ('val', 'test'))):
        os.makedirs(os.path.join(work, d))
        for r in rows:
            if r['split'] in splits:
                write_backbone_pdb(os.path.join(work, d, r['id'] + '.pdb'), backbone(input_dir, r),
                                   os.path.join(input_dir, r['split'], r['id'] + '.fasta'))
    hits = os.path.join(out, 'foldseek.m8')
    sp.run(['foldseek', 'easy-search', os.path.join(work, 'query'), os.path.join(work, 'target'), hits,
            os.path.join(work, 'tmp'), '--exhaustive-search', '1', '--alignment-type', '1', '-e', 'inf',
            '--format-output', 'query,target,qtmscore,ttmscore,alntmscore,qlen,tlen', '--threads', str(n_proc)],
           check=True, stdout=open(os.path.join(out, 'foldseek.log'), 'w'), stderr=sp.STDOUT)
    best = {r['id']: (0., '') for r in rows if r['split'] == 'train'}
    for q, t, qtm, ttm, *_ in (l.split('\t') for l in open(hits)):
        q, t = q.split('.pdb')[0], t.split('.pdb')[0]
        tm = max(float(qtm), float(ttm))
        if tm > best[q][0]:
            best[q] = (tm, t)
    shutil.rmtree(work)
    return best


def main(list_path, struct_dir, input_dir, ref_dir, out, n_proc):
    n_proc = int(n_proc)
    os.makedirs(out, exist_ok=True)
    listed = {r['id']: r for r in csv.DictReader(open(list_path), delimiter='\t')}
    built = [r for r in csv.DictReader(open(os.path.join(input_dir, 'build.tsv')), delimiter='\t')
             if r['status'].startswith('written')]
    rows = [dict(listed[b['id']], n_res=b['n_res']) for b in built]
    train = np.array([r['split'] == 'train' for r in rows])
    print('%i written proteins: %s' % (len(rows), ', '.join('%s %i' % (s, sum(r['split'] == s for r in rows))
                                                             for s in ('train', 'val', 'test'))))

    ref = np.array([(len(x) // 3, radius_of_gyration(x))
                    for x in map(load_backbone, sorted(glob.glob(os.path.join(ref_dir, '*.initial.pkl'))))])
    slope, intercept = np.polyfit(np.log(ref[:, 0]), np.log(ref[:, 1]), 1)
    ref_excess = np.log(ref[:, 1]) - (intercept + slope * np.log(ref[:, 0]))
    n = np.array([int(r['n_res']) for r in rows])
    rg = np.array([radius_of_gyration(backbone(input_dir, r)) for r in rows])
    rg_ref = np.exp(intercept + slope * np.log(n))
    rg_out = np.log(rg / rg_ref) > ref_excess.max()
    print('Rg: the %i reference proteins follow Rg = %.3f N^%.4f, the least compact %.1f%% above; %i proteins above that'
          % (len(ref), np.exp(intercept), slope, 100 * np.expm1(ref_excess.max()), rg_out.sum()))

    with Pool(n_proc) as p:
        exp = np.array(p.map(exposure, [(r, struct_dir) for r in rows], chunksize=8))
    f_h = exp[:, 1] / exp[:, 0]
    med = np.median(f_h)
    cut = med + MAD_CUT * 1.4826 * np.median(np.abs(f_h - med))
    h_out = f_h > cut
    print('exposed hydrophobic fraction: median %.3f, cut %.3f; %i outliers' % (med, cut, h_out.sum()))

    fold = fold_scores(rows, input_dir, out, n_proc)
    control = np.array([fold[r['id']][0] for r in rows if r['split'] == 'train' and r['fold_checked'] == 'True'])
    tm_cut = np.quantile(control, CONTROL_QUANTILE)
    leak = np.array([r['split'] == 'train' and r['fold_checked'] == 'False' and fold[r['id']][0] > tm_cut
                     for r in rows])
    print('fold leakage: control %i (fold_checked True), its %g quantile TM %.3f; %i of %i unchecked above it'
          % (len(control), CONTROL_QUANTILE, tm_cut, leak.sum(),
             sum(r['split'] == 'train' and r['fold_checked'] == 'False' for r in rows)))

    drop = train & (rg_out | h_out | leak)
    fields = ['id', 'split', 'source', 'n_res', 'rg', 'rg_ref', 'rg_outlier', 'n_exposed', 'n_exposed_hydrophobic',
              'f_h', 'hydrophobic_outlier', 'fold_checked', 'fold_tm', 'fold_partner', 'fold_leak', 'drop']
    with open(os.path.join(out, 'coordinate_checks.tsv'), 'w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(fields)
        for i, r in enumerate(rows):
            tm, partner = fold.get(r['id'], (None, ''))
            w.writerow([r['id'], r['split'], r['source'], r['n_res'], '%.3f' % rg[i], '%.3f' % rg_ref[i], rg_out[i],
                        exp[i, 0], exp[i, 1], '%.4f' % f_h[i], h_out[i], r['fold_checked'],
                        '' if tm is None else '%.3f' % tm, partner, leak[i], drop[i]])
    for s in ('train', 'val', 'test'):
        m = np.array([r['split'] == s for r in rows])
        print('%-5s %4i: Rg %3i, hydrophobic %3i, fold leak %3i; flagged by any %3i'
              % (s, m.sum(), (rg_out & m).sum(), (h_out & m).sum(), (leak & m).sum(), ((rg_out | h_out | leak) & m).sum()))
    print('training proteins dropped: %i, kept %i' % (drop.sum(), (train & ~drop).sum()))


if __name__ == '__main__':
    if len(sys.argv) != 7:
        print(__doc__)
        raise SystemExit(1)
    main(*sys.argv[1:])
