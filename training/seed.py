"""Seed a run's initial checkpoint after `ConDiv.py initialize` (README.md; build_run.sh calls it).

    python3 -I seed.py RUN_DIR START_FF_DIR START_MAP MINIBATCHES

`initialize` wrote RUN_DIR/run_output/initial_checkpoint.pkl from the start's five files (START_FF_DIR) with every
depth offset 0, i.e. the start's own map (START_MAP, the inputs' rama.dat). This script:
  1. sets the depth state to rama_basin's mode 'graded': every depth of every coil map trains on its own map's data
     alone, with no shared offsets, each under a prior pulling it back to the start the harder the fewer native sites
     it has (findings 1.48), at ff3.0's widths (DEPTH_DESIGN; repo ff30.md): one law for every residue,
     0.50 sqrt(min(n + 1, 100) / 100) for n native sites, capped at 0.01 below 5 sites, set in 3 once the sites are
     recounted; set_priors.py keeps them. Checked: every offset is 0, and the library written from the state holds
     the start map's values; round 0 reads the start map itself;
  2. centres every prior on the start, the depths' on its map and the Adam-trained groups' on its parameters, the
     Adam-trained groups' widths unset until set_priors.py reads the relaxation visit;
  3. deals the minibatches from MINIBATCHES, one line per minibatch of space-separated codes in order, so a rebuild
     reproduces a run's deal (initialize's own deal is unseeded), and recounts the depths' native sites in that
     order, so the seeded checkpoint depends on the inputs, the start and the deal alone; checks that the parameters
     the trainer writes equal the start's files.
The initialised checkpoint is kept as initial_checkpoint.pkl.initialized.
"""
import hashlib
import os
import pickle as cp
import shutil
import sys
import tempfile

import numpy as np
import tables as tb

R, FF, FF_MAP, DEAL = (os.path.abspath(x) for x in sys.argv[1:5])

sys.path.insert(0, os.path.join(R, 'run_output'))
import ConDiv as C  # noqa: E402  the run's own copy, written by initialize
import __main__  # noqa: E402

__main__.Update, __main__.Target = C.Update, C.Target
DEPTH_DESIGN = dict(sigma_full=0.5, support_full=100., thin_sites=5., thin_sigma=0.01)


def md5(path):
    with open(path, 'rb') as f:
        return hashlib.md5(f.read()).hexdigest()


def h5_equal(a, b):
    with tb.open_file(a) as ta, tb.open_file(b) as tb_:
        na = sorted(n._v_pathname for n in ta.walk_nodes('/', 'Array'))
        nb = sorted(n._v_pathname for n in tb_.walk_nodes('/', 'Array'))
        assert na == nb, (a, na, nb)
        for n in na:
            x, y = ta.get_node(n).read(), tb_.get_node(n).read()
            if isinstance(x, list):
                assert isinstance(y, list) and len(x) == len(y) and all(np.array_equal(u, v) for u, v in zip(x, y)), (a, n)
            elif x.dtype.kind == 'f':   # maps no residue reads hold NaN
                assert x.dtype == y.dtype and x.shape == y.shape and np.allclose(x, y, rtol=1e-12, atol=1e-15,
                                                                                 equal_nan=True), (a, n)
            else:
                assert x.dtype == y.dtype and np.array_equal(x, y), (a, n)
    return len(na)


def main():
    ck = os.path.join(R, 'run_output', 'initial_checkpoint.pkl')
    new = cp.load(open(ck, 'rb'))
    rn = new['rama']

    # 1. the depth state: the start's map, each depth on its own data
    for k in ('offset', 'deviation', 'pooled', 'deviation0', 'pooled0'):
        assert not rn[k].any(), k
    n_pooled = C.rb.n_param(rn)
    rn['mode'], rn['pool_trainable'] = 'graded', np.zeros_like(rn['pool_trainable'])
    rn['trainable'] = np.ones_like(rn['trainable'])
    # the map the state describes, as a round writes it, against the start's: equal up to the float32 renormalisation
    tmp = tempfile.mkdtemp(dir=R)
    written = C.rb.write_library(rn, new['init_param_files']['rama'], os.path.join(tmp, 'rama.dat'))
    with tb.open_file(written) as a, tb.open_file(FF_MAP) as b:
        x, y = a.root.coil.dimer_pot[:], b.root.coil.dimer_pot[:]
    ok = np.isfinite(y)
    assert np.array_equal(np.isfinite(x), ok) and np.allclose(x[ok], y[ok], rtol=1e-6, atol=1e-6)
    worst = float(np.abs(x[ok].astype(float) - y[ok]).max())
    shutil.rmtree(tmp)
    shutil.copyfile(FF_MAP, rn['library'])
    assert md5(rn['library']) == md5(FF_MAP)
    print('1. depth state: mode graded, %i trainable depths, every one (pooled %i), on %i maps, %i held out, every '
          'offset 0; written as a round writes it, the map is the start\'s to %.1e (float32 renormalisation); %s is '
          '%s itself (md5 %s)' % (C.rb.n_param(rn), n_pooled, len(rn['keys']), len(rn['heldout']), worst,
                                  os.path.basename(rn['library']), FF_MAP, md5(FF_MAP)[:8]))

    # 2. the priors' centres
    rn['deviation0'], rn['pooled0'] = rn['deviation'].copy(), rn['pooled'].copy()
    new['prior'] = dict(center=new['param'], sigma=C.Update(*([None] * len(C.FIELDS))))
    print('2. the priors centred on the start, the depths\' on its map and the Adam-trained groups\' on its '
          'parameters, the Adam-trained groups\' widths unset')

    # 3. the deal, and the start's files
    targets = {nm: t for mb in new['minibatches'] for nm, t in mb}
    deal = [line.split() for line in open(DEAL) if line.strip()]
    assert sorted(targets) == sorted(nm for mb in deal for nm in mb), 'the deal does not cover the initialised set'
    assert all(len(mb) == C.minibatch_size for mb in deal), [len(mb) for mb in deal]
    new['minibatches'] = [[(nm, targets[nm]) for nm in mb] for mb in deal]
    assert all(t.fasta.startswith(R + '/') for mb in new['minibatches'] for _, t in mb)
    # the native-site counts summed in the dealt order, as initialize sums them in its own, so the seeded state
    # depends on the deal alone and not on initialize's unseeded one
    natives = [(C.uc.read_fasta(open(t.fasta))[0], t.native, C.moving_residues(t.n_res, t.crop))
               for mb in new['minibatches'] for nm, t in mb if nm not in rn['heldout']]
    counted = C.rb.init_state(new['init_param_files']['rama'], natives)
    for k in ('native_sites', 'native_sites_central'):
        assert np.allclose(counted[k], rn[k], rtol=1e-12, atol=0.), k
        rn[k] = counted[k]
    rn.update(DEPTH_DESIGN)
    n, s = rn['native_sites'], C.rb.sigma(rn)
    law = DEPTH_DESIGN['sigma_full'] * np.sqrt(np.minimum(n + 1., DEPTH_DESIGN['support_full'])
                                               / DEPTH_DESIGN['support_full'])
    assert np.array_equal(s, np.where(n < DEPTH_DESIGN['thin_sites'], np.minimum(law, DEPTH_DESIGN['thin_sigma']), law))
    print('3. the depths\' widths from the recounted sites: %s; %.4f to %.4f, %i depths under %g sites at most %g'
          % (C.rb.describe(rn), s.min(), s.max(), (n < DEPTH_DESIGN['thin_sites']).sum(), DEPTH_DESIGN['thin_sites'],
             DEPTH_DESIGN['thin_sigma']))
    assert new['avg'] == dict(sum=None, n=0) and (new['epoch'], new['i_mb']) == (0, 0)
    tmp = tempfile.mkdtemp(dir=R)
    out = {k: os.path.join(tmp, os.path.basename(v)) for k, v in new['init_param_files'].items() if k != 'rama'}
    C.expand_param(new['param'], new['init_param_files'], out, rn)
    for k in ('env', 'rot', 'hb'):
        n = h5_equal(out[k], os.path.join(FF, os.path.basename(out[k])))
        print('3. %-6s %s equals the start\'s, %i datasets' % (k, os.path.basename(out[k]), n))
    for k in ('bbenv', 'sheet'):
        a, b = np.loadtxt(out[k]), np.loadtxt(os.path.join(FF, os.path.basename(out[k])))
        assert np.array_equal(a, b), k
        print('3. %-6s %s equals the start\'s (%i values)' % (k, os.path.basename(out[k]), a.size))
    shutil.rmtree(tmp)
    print('   minibatches: %i of %i, dealt from %s' % (len(deal), C.minibatch_size, DEAL))

    shutil.copyfile(ck, ck + '.initialized')
    with open(ck, 'wb') as f:
        cp.dump(new, f, -1)
    C.print_param(new['param'], rn)
    print('SEEDED %s (md5 %s) from %s; the initialised one kept as initial_checkpoint.pkl.initialized'
          % (ck, md5(ck), FF))


if __name__ == '__main__':
    main()
