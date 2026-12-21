"""Set a run's prior widths from its relaxation visit (README.md). Run after relax.sbatch, before the first
training link.

    python3 -I set_priors.py RUN_DIR

The relaxation visit ran every protein once at the start and updated nothing, so each minibatch's summed contrast (the
NSE alone for the Adam-trained groups) is the step's data pull at the start. For each prior group and element, g = the
mean over the minibatches of that sum; the width is set so that this pull, held, would keep the element TOL from its
start at equilibrium with its prior (ConDiv.add_prior: T0 dp / (steps sigma^2) = |g|):
    sigma^2 = T0 TOL / (steps_per_round max(|g|, G_FLOOR)).
TOL per group (findings 1.48): the H-bond energies and bias 0.03 E_up, half the per-type change that unfolded BBA;
the H-bond classification entries (hbond.h5 4-11) 0.02; the sheet energies 0.05; the backbone burial scale 0.02; the
side-chain environment scale, centre, sharpness and weights 5% of their start's magnitude (at least 0.01). G_FLOOR, 1e-6,
only keeps an element the data do not pull from dividing by zero (its prior is then negligible).

The depths' penalty (rama_basin.py mode 'graded'): each depth's prior width is sigma_full sqrt(min(n + 1, N_full) /
N_full), n its native sites. (sigma_full, N_full) is chosen by transfer to the proteins the update holds out, as
findings 1.29 chose the width: the relaxation visit's depth rows give the depths' full Newton step from the start,
where linear response says the rounds settle, and for each pair on the grid the held-out proteins' map-level gap left
after its predicted response (rama_basin.map_level_gap, the quantity each round reports as "held-out gap left"); the
pair leaving the least is taken. From ff2.1 that is the grid's tightest pair, sigma_full 0.20 and N_full 400; the DSE
pull on the depths has no curvature, so this score alone cannot rank looser pairs, and the pair was kept as the loosest
whose step costs the held-out proteins no more NSE gap than the NSE fit removes (findings 1.48). Printed beside: the
training proteins' gap left, the step's rms and max, its rms by native support, and the hard 20-site cut of mode
'data' as a baseline. A run whose seed set the depths' widths by design (state['rama']['support_full'] not None; ff3.0,
repo ff30.md) keeps them, and the scan, each row under that design's cap, is printed for the record.
"""
import hashlib
import os
import pickle as cp
import shutil
import sys

import numpy as np

R = os.path.abspath(sys.argv[1])
sys.path.insert(0, os.path.join(R, 'run_output'))
import ConDiv as C  # noqa: E402  the run's own copy
import __main__  # noqa: E402
import upside_config as uc  # noqa: E402

__main__.Update, __main__.Target = C.Update, C.Target
rb = C.rb
T0 = float(C.T_free[0])
G_FLOOR = 1e-6
GRID_SIGMA = (0.2, 0.3)                          # the plain widths of modes 'data' and 'all' (findings 1.29-1.30)
GRID_SUPPORT = (20., 50., 100., 200., 400.)      # N_full, native sites
SUPPORT_BINS = ((0, 1), (1, 5), (5, 20), (20, 50), (50, 200), (200, np.inf))
HB_TOL = np.array([0.03, 0.03, 0.03] + [0.02] * 8)
TOL = dict(hb=lambda p: HB_TOL, dhb=lambda p: np.full(np.shape(p), 0.03), sheet=lambda p: np.full(np.shape(p), 0.05),
           bbenve=lambda p: np.full(np.shape(p), 0.02),
           enve=lambda p: np.maximum(0.05 * np.abs(p), 0.01), envc=lambda p: np.maximum(0.05 * np.abs(p), 0.01),
           envs=lambda p: np.maximum(0.05 * np.abs(p), 0.01), envw=lambda p: np.maximum(0.05 * np.abs(p), 0.01))


def md5(path):
    with open(path, 'rb') as f:
        return hashlib.md5(f.read()).hexdigest()


def read_visit(state):
    """Each minibatch's summed contrast per prior group, and the depth rows accumulated over the visit."""
    rama = state['rama']
    sums = {f: [] for f in TOL}
    acc_train, acc_held = rb.empty_accumulator(rama), rb.empty_accumulator(rama)
    for i_mb, mb in enumerate(state['minibatches']):
        d = os.path.join(R, 'run_output', 'relax_minibatch_%02i' % i_mb)
        assert os.path.isfile(os.path.join(d, 'relaxed')), d
        divs = {nm: cp.load(open(os.path.join(d, nm + '.divergence.pkl'), 'rb')) for nm, _ in mb}
        assert len(divs) == len(mb)
        for f in TOL:
            sums[f].append(np.sum([np.asarray(getattr(v['contrast'], f), dtype=float) for v in divs.values()], axis=0))
        for nm, t in mb:
            v = divs[nm]
            seq = uc.read_fasta(open(t.fasta))[0]
            acc = acc_held if nm in rama['heldout'] else acc_train
            rb.accumulate_nse(acc, rama, seq, C.moving_residues(t.n_res, t.crop), v['depth_nse_gap'],
                              v['depth_nse_cov'])
            if v['has_dse']:
                rb.accumulate_dse(acc, rama, seq, v['depth_dse_gap'], v['depth_dse_cov'], v['dse_weight'])
    return sums, acc_train, acc_held


def adam_widths(state, sums):
    steps = len(state['minibatches'])
    sigma = {}
    print('prior widths from the relaxation visit (%i minibatches, T0 %.2f): group, size, TOL, the start\'s mean pull '
          'per step |g| (median, max), sigma (min, median, max)' % (steps, T0))
    for f, tol_of in TOL.items():
        p0 = np.asarray(getattr(state['prior']['center'], f), dtype=float)
        g = np.abs(np.mean(sums[f], axis=0))
        tol = tol_of(p0)
        s = np.sqrt(T0 * tol / (steps * np.maximum(g, G_FLOOR)))
        sigma[f] = s if np.ndim(getattr(state['param'], f)) else float(s)
        print('   %-7s %4d  TOL %.3g-%.3g  |g| %.3g, %.3g  sigma %.3g, %.3g, %.3g'
              % (f, np.size(p0), np.min(tol), np.max(tol), np.median(g), np.max(g), np.min(s), np.median(s), np.max(s)))
    hb_g = np.mean(sums['hb'], axis=0)
    print('   H-bond energies\' signed pulls per step (+ strengthens): E_alpha %+.2f, E_beta %+.2f, E_other %+.2f; bias %+.2f'
          % (hb_g[0], hb_g[1], hb_g[2], np.mean(sums['dhb'], axis=0)[0]))
    return sigma


def depth_penalty(rama, acc_train, acc_held):
    """(sigma_full, N_full) of the depths' graded prior, by the held-out proteins' gap left after the settled step."""
    n = rama['native_sites']
    held0, train0 = rb.map_level_gap(rama, acc_held), rb.map_level_gap(rama, acc_train)

    def row(name, s):
        dq, dd = rb.newton_step(s, acc_train)
        step = rb._spread(s, dq) + dd
        left = rb.map_level_gap(s, acc_held, step) / held0
        by = ' '.join('%.3f' % np.sqrt((step[(n >= lo) & (n < hi)] ** 2).mean()) for lo, hi in SUPPORT_BINS)
        print('   %-30s held-out gap left %.4f, training %.4f; step rms %.4f, max %.3f; rms by support %s'
              % (name, left, rb.map_level_gap(s, acc_train, step) / train0, np.sqrt((step ** 2).mean()),
                 np.abs(step).max(), by))
        return left

    print('depth penalty by held-out transfer (relaxation visit, %i held-out proteins\' reads %.0f; the settled step; '
          'support bins %s native sites):' % (len(rama['heldout']), acc_held['n'],
                                              ', '.join('%g-%g' % b for b in SUPPORT_BINS)))
    row('hard cut: mode data, 20 sites', dict(rama, mode='data', trainable=n >= rb.MIN_NATIVE))
    best = None
    for s_full in GRID_SIGMA:
        for n_full in GRID_SUPPORT:
            left = row('graded: sigma %.2f, N_full %g' % (s_full, n_full),
                       dict(rama, sigma_full=s_full, support_full=n_full))
            if best is None or left < best[0]:
                best = (left, s_full, n_full)
    print('   chosen: sigma_full %.2f, N_full %g (held-out gap left %.4f)' % (best[1], best[2], best[0]))
    return best[1], best[2]


def main():
    ck = os.path.join(R, 'run_output', 'initial_checkpoint.pkl')
    state = cp.load(open(ck, 'rb'))
    assert (state['epoch'], state['i_mb']) == (0, 0)
    assert all(getattr(state['prior']['sigma'], f) is None for f in C.FIELDS), 'widths already set'
    rama = state['rama']
    assert rama['mode'] == 'graded' and rama['trainable'].all(), 'depths not graded'
    sums, acc_train, acc_held = read_visit(state)
    sigma = adam_widths(state, sums)
    chosen = depth_penalty(rama, acc_train, acc_held)
    if rama['support_full'] is None:
        rama['sigma_full'], rama['support_full'] = chosen
    else:
        print('   kept: the seed\'s design, %s' % rb.describe(rama).split(': ')[0])

    state['prior']['sigma'] = state['prior']['sigma']._replace(**sigma)
    shutil.copyfile(ck, ck + '.no_prior_widths')
    with open(ck, 'wb') as f:
        cp.dump(state, f, -1)
    print('WIDTHS SET in %s (md5 %s): the Adam groups\' and the depths\' (%s); the checkpoint before kept as '
          'initial_checkpoint.pkl.no_prior_widths' % (ck, md5(ck), rb.describe(rama).split(': ')[0]))


if __name__ == '__main__':
    main()
