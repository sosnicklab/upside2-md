#!/usr/bin/env python3
"""Contrastive-divergence training of Upside's implicit membrane potential on the Upside 3 engine, the core force field
held fixed.

    ConDivMembrane.py initialize <core_ff_dir> <start_membrane_h5> <upside_input_dir> <pdb_list> <output_dir>
    ConDivMembrane.py relax <initial_checkpoint.pkl>
    ConDivMembrane.py restart <checkpoint.pkl> <n_steps>

`initialize` copies this file, the core trainer ConDiv.py and its rama_basin.py into the output directory, and every
later command, the workers included, runs those copies, so a run is never continued by later code. README.md gives the
order of a run: inputs, build, relaxation visit, training.

THE METHOD is Peng's membrane training (repo findings.md 11h): the core force field fixed, only the membrane tables
trained, by the native-state contrast alone. ff2.1's membrane.h5 is the result of his runs. The visit is the core
trainer's NSE visit, taken from ConDiv.py so that the two trainings share one protocol:
  - per protein a native-restrained replica, held in the native basin by the core trainer's wall, and 12 free replicas
    on T 0.8-1.1 that exchange; dt 0.009 and the core trainer's anneal-in schedule; the second half analysed;
  - the free replicas persist across a protein's visits, from a relaxation visit before the first step;
  - NSE target <dV/da>_native - <dV/da>_free, every <dV/da> under the free Hamiltonian, the free ensemble the three
    coldest free replicas reweighted to T0 and mixed 0.6/0.3/0.1; Adam on the minibatch sum; each epoch's force field
    the mean of the parameters after each of its steps.

DEPARTURES FROM THE CORE VISIT, each with its reason:
  - No SARW replica and no DSE, so 13 systems a protein: Peng's membrane trainer had none, and a random coil has no
    meaning as the unfolded reference of a chain in a bilayer.
  - 2,000 time units a visit, Peng's membrane length (user 12-16), where the core trainer runs 8,000.
  - No z recentering: the membrane is fixed at z = 0, and recentering would hold the protein at the bilayer centre.
  - Multi-chain inputs. Every chain, and every segment of a chain split by unresolved residues, is a chain of the
    config (--chain-break-from-file). Each pair of segments of one chain split by m unresolved residues carries a
    one-sided wall at 3.8 (m + 1) A between its end C-alphas, the farthest the missing residues reach (or the native
    distance, if larger), in every replica. Free chains persist for the whole run, and without it nothing holds
    together what the missing residues connect.

THE TRAINED PARAMETERS are the regular membrane model's two tables (cb_membrane_potential, hb_membrane_potential):
cb_energy (residue type x burial bin x 18) and hb_energy (donor/acceptor x unpaired/paired x 18), clamped B-spline
coefficients over depth, their first knot 15 A (cb) or 30 A (hb) outside the bilayer surface, in bulk water, and
their last near its centre. Each table is trained as 15 coefficients, c2..c16, with c0 = c2, c1 = -c2/2 and
c17 = c15 (tie_matrix):
  - the energy is zero in bulk water. The tables are the free energy of moving a residue from water to depth z; a
    value left in water would act on every soluble domain of a membrane protein, and training would turn it into a
    correction of the fixed core on the extramembrane domains (16% of the set's residues lie in bulk water; ff2.1's
    water values favour, for example, an exposed asparagine over a buried one by 1.2 E_up);
  - the slope is zero at both end knots, so the force is continuous where the spline turns flat (ff2.1's tables jump
    there, the M3 defect of findings 11h).
The start is ff2.1's tables with each one's water value subtracted, refitted through its values at the knots: the same
depth profile, measured from water. Adam at Peng's last rate, 0.02, on both; no prior.

THE SCHEDULE: minibatches of 15 proteins by size, walked in order, so a protein's previous visit is one epoch earlier
at the same minibatch and a step's wall is set by proteins of one size; 10 epochs.

RECORDED, per protein and step: the restrained and free RMSD, each replica's mean Rg, both membrane energies and the
native slab residues' mean depth and fraction still in the slab, in the native and coldest free ensembles.
"""

import sys
import os

# The run directory's copies of ConDiv.py and rama_basin.py sit beside this file; in the repo they are one level up.
_here = os.path.dirname(os.path.abspath(__file__))
for _p in (os.path.join(os.environ['UPSIDE_HOME'], 'py'), os.path.dirname(_here), _here):
    if _p not in sys.path:
        sys.path.insert(0, _p)

is_worker = __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'worker'

import collections
import pickle as cp
import shutil
import socket
import subprocess as sp
import time
from base64 import b64decode, b64encode
from multiprocessing import Pool

import numpy as np
import tables as tb

import run_upside as ru
import upside_engine as ue
import upside_nodes as un
import ConDiv as core

if not is_worker:
    import rotamer_parameter_estimation as rp

np.set_printoptions(precision=3, suppress=True)

sim_time           = 2000.                 # Peng's membrane visit (user 12-16)
n_system           = core.n_free + 1       # the native-restrained replica and the free replicas
n_threads          = n_system              # one core per system
minibatch_size     = 15                    # Peng's: 45 proteins in 3 minibatches
n_epoch            = 10
alpha              = 0.02                  # Adam rate of both tables, Peng's last (CD-channel3)
tether_per_residue = 3.8                   # A, the C-alpha spacing of an extended chain
tether_strength    = 1.0                   # E_up/A^2 past the reach of the unresolved residues

Target = collections.namedtuple('Target', 'fasta init_path chain_breaks chi thickness n_res')
Membrane = collections.namedtuple('Membrane', 'cb hb')


def tie_matrix(n_coeff):
    """T, coeff = T p, from a table's trained coefficients p = c2..c[n-2] to its n clamped B-spline coefficients:
    c0 = c2 and c1 = -c2/2, so the value and slope are zero at the water knot; c[n-1] = c[n-3], so the slope is zero
    at the deep knot."""
    t = np.zeros((n_coeff, n_coeff - 3))
    t[2:-1] = np.eye(n_coeff - 3)
    t[0, 0] = 1.
    t[1, 0] = -0.5
    t[-1, -2] = 1.
    return t


def knot_matrix(n_coeff):
    """K, the spline's values at its n-2 knots from its n coefficients, (c[k-1] + 4 c[k] + c[k+1]) / 6 at knot k."""
    k = np.zeros((n_coeff - 2, n_coeff))
    for i in range(n_coeff - 2):
        k[i, i:i + 3] = (1. / 6., 4. / 6., 1. / 6.)
    return k


def to_coeff(p):
    return np.einsum('ij,...j->...i', tie_matrix(p.shape[-1] + 3), p)


def to_trained(d):
    """A derivative with respect to the coefficients as one with respect to the trained ones (to_coeff's adjoint)."""
    return np.einsum('ij,...i->...j', tie_matrix(d.shape[-1]), d)


def fit_trained(coeff):
    """The trained coefficients whose spline takes coeff's values less its water-knot value at every knot: the same
    depth profile, measured from bulk water."""
    n = coeff.shape[-1]
    values = np.einsum('ij,...j->...i', knot_matrix(n), coeff)
    values = values - values[..., :1]
    m = (knot_matrix(n) @ tie_matrix(n))[1:]
    return np.einsum('ij,...j->...i', np.linalg.inv(m), values[..., 1:])


def read_membrane(path):
    """A membrane.h5's tables and the parts the trainer leaves as they are."""
    with tb.open_file(path) as t:
        fixed = dict(names=t.root.names[:], burial_nodes=t.root.burial_nodes[:],
                     attrs=dict((k, t.root._v_attrs[k]) for k in ('cb_z_min', 'cb_z_max', 'hb_z_min', 'hb_z_max')))
        return t.root.cb_energy[:], t.root.hb_energy[:], fixed


def write_membrane(param, fixed, path):
    """The regular model's membrane.h5 for param; it has no channel tables, so --channel-membrane-potential refuses it."""
    with tb.open_file(path, 'w') as t:
        t.create_array(t.root, 'names', fixed['names'])
        t.create_array(t.root, 'burial_nodes', fixed['burial_nodes'])
        t.create_array(t.root, 'cb_energy', to_coeff(param.cb))
        t.create_array(t.root, 'hb_energy', to_coeff(param.hb))
        for k, v in fixed['attrs'].items():
            t.root._v_attrs[k] = v


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def run_workers(worker_path, files, direc, minibatch):
    """The minibatch's visits in direc, one worker a protein, every one at once under Slurm (srun placing each on its own
    cores) and at most CONDIV_LOCAL_WORKERS without. A worker srun never started is launched again, up to twice; one
    that ran and failed is not. Returns every protein's return code, in minibatch order."""
    has_slurm = shutil.which('srun') is not None

    def launch(nm, t):
        payload = b64encode(cp.dumps(dict(files=files, code=nm, target=t))).decode('ascii')
        args = [sys.executable, worker_path, 'worker', direc, payload]
        if has_slurm:
            args = (['srun', '--nodes=1', '--ntasks=1', '--cpus-per-task=%i' % n_threads,
                     '--output=%s/%s.output_worker' % (direc, nm)] + args)
            return sp.Popen(args, close_fds=True, stderr=open('%s/%s.srun' % (direc, nm), 'w'))
        return sp.Popen(args, close_fds=True, stdout=open('%s/%s.output_worker' % (direc, nm), 'w'),
                        stderr=sp.STDOUT)

    def never_launched(nm):
        path = '%s/%s.srun' % (direc, nm)
        return has_slurm and os.path.exists(path) and 'Task launch' in open(path).read()

    targets = dict(minibatch)
    queue = [nm for nm, _ in minibatch[::-1]]
    limit = len(queue) if has_slurm else core.resources.local_workers
    jobs, tries, rc = collections.OrderedDict(), dict(), dict()
    while len(rc) < len(minibatch):
        while queue and len(jobs) - len(rc) < limit:
            nm = queue.pop(0)
            jobs[nm], tries[nm] = launch(nm, targets[nm]), 1
        for nm, j in list(jobs.items()):
            if nm in rc or j.poll() is None:
                continue
            if j.returncode != 0 and never_launched(nm) and tries[nm] < 3:
                print('%s never started (srun launch failed), relaunching' % nm)
                sys.stdout.flush()
                tries[nm] += 1
                jobs[nm] = launch(nm, targets[nm])
            else:
                rc[nm] = j.returncode
        time.sleep(5.)
    return collections.OrderedDict((nm, rc[nm]) for nm, _ in minibatch)


def step_files(state, param, direc):
    files = dict(state['core_files'], memb=os.path.join(direc, 'nesterov_temp__membrane.h5'))
    write_membrane(param, state['fixed'], files['memb'])
    return files


def run_minibatch(state, direc):
    """One step: every protein's visit with the current tables, the NSE summed over the minibatch, one Adam update. A
    step from part of the minibatch is a different objective, so a failed worker fails the step."""
    os.makedirs(direc, exist_ok=True)
    print(direc)
    minibatch, param, solver = state['minibatches'][state['i_mb']], state['param'], state['solver']
    rc = run_workers(state['worker_path'], step_files(state, param, direc), direc, minibatch)
    failed = [nm for nm in rc if rc[nm] != 0]
    if failed:
        raise RuntimeError('%i of %i workers failed: %s' % (len(failed), len(rc), ' '.join(failed)))

    div = dict((nm, cp.load(open('%s/%s.divergence.pkl' % (direc, nm), 'rb'))) for nm in rc)
    d_param = Membrane(*(to_trained(np.sum([getattr(v['contrast'], f) for v in div.values()], axis=0))
                         for f in Membrane._fields))
    update = solver.update_step(d_param)
    new_param = Membrane(*(p + u for p, u in zip(param, update)))
    write_membrane(new_param, state['fixed'], os.path.join(direc, 'membrane.h5'))
    solver.log_state(direc)

    print('\n%-5s %6s %6s %8s %8s %6s %6s' % ('', 'rmsd_n', 'rmsd_f', 'cb_n-f', 'hb_n-f', 'slab_n', 'slab_f'))
    for nm, v in div.items():
        print('%-5s %6.2f %6.2f %8.2f %8.2f %6.2f %6.2f' % (
            nm, v['rmsd_restrain'], v['rmsd'], v['memb_cb'][0] - v['memb_cb'][1], v['memb_hb'][0] - v['memb_hb'][1],
            v['slab_fraction'][0], v['slab_fraction'][1]))
    print('Median RMSD %.2f %.2f' % tuple(np.median([(v['rmsd_restrain'], v['rmsd']) for v in div.values()], axis=0)))
    for f, d, u in zip(Membrane._fields, d_param, update):
        print('%s: contrast norm %.3g, step norm %.3g, max |step| %.3g' % (f, np.linalg.norm(d), np.linalg.norm(u),
                                                                          np.abs(u).max()))
    return new_param


def main_loop(state_bytes, max_iter):
    """Up to max_iter steps from the checkpoint, each written as it ends. With a deadline (CONDIV_DEADLINE) no step
    starts unless 1.5 times this run's longest step still fits before it, so a link ends on time, not on a count."""
    longest = 0.
    for _ in range(max_iter):
        if core.resources.deadline and time.time() + 1.5 * longest > core.resources.deadline:
            print('stopping on time: %.0f s to the deadline, the longest step %.0f s' %
                  (core.resources.deadline - time.time(), longest))
            break
        state = cp.loads(state_bytes)
        if state['epoch'] >= n_epoch:
            print('all %i epochs done' % n_epoch)
            break
        print('#########################################')
        print('####      EPOCH %2i MINIBATCH %2i      ####' % (state['epoch'], state['i_mb']))
        print('#########################################\n')
        sys.stdout.flush()
        tstart = time.time()
        state['mb_direc'] = os.path.join(state['base_dir'], 'epoch_%02i_minibatch_%02i' % (state['epoch'], state['i_mb']))
        if os.path.exists(state['mb_direc']):
            shutil.rmtree(state['mb_direc'])
        state['param'] = run_minibatch(state, state['mb_direc'])
        longest = max(longest, time.time() - tstart)
        print('\n%.0f seconds elapsed this minibatch' % (time.time() - tstart))
        sys.stdout.flush()
        avg = state['avg']
        avg['sum'] = state['param'] if avg['sum'] is None else Membrane(*(a + p for a, p in zip(avg['sum'], state['param'])))
        avg['n'] += 1
        state['i_mb'] += 1
        if state['i_mb'] >= len(state['minibatches']):
            state['i_mb'] = 0
            state['epoch'] += 1
            out = os.path.join(state['mb_direc'], 'averaged')
            os.makedirs(out, exist_ok=True)
            write_membrane(Membrane(*(a / avg['n'] for a in avg['sum'])), state['fixed'], os.path.join(out, 'membrane.h5'))
            print('epoch %i averaged over its %i steps: %s' % (state['epoch'] - 1, avg['n'], out))
            state['avg'] = dict(sum=None, n=0)
        state_bytes = cp.dumps(state, -1)
        with open(os.path.join(state['mb_direc'], 'checkpoint.pkl'), 'wb') as f:
            f.write(state_bytes)


def main_relax(state_bytes):
    """The relaxation visit: every minibatch's workers once with the start's tables, into relax_minibatch_MM; nothing is
    updated. A minibatch whose visit completed (its `relaxed` marker) is kept, so the command can run again."""
    state = cp.loads(state_bytes)
    if (state['epoch'], state['i_mb']) != (0, 0):
        raise RuntimeError('the relaxation visit precedes step 0; this checkpoint is at epoch %i minibatch %i'
                           % (state['epoch'], state['i_mb']))
    for i_mb, mb in enumerate(state['minibatches']):
        direc = os.path.join(state['base_dir'], 'relax_minibatch_%02i' % i_mb)
        if os.path.isfile(os.path.join(direc, 'relaxed')):
            print('%s already relaxed' % direc)
            continue
        if os.path.exists(direc):
            shutil.rmtree(direc)
        os.makedirs(direc)
        tstart = time.time()
        rc = run_workers(state['worker_path'], step_files(state, state['param'], direc), direc, mb)
        failed = [nm for nm in rc if rc[nm] != 0]
        if failed:
            raise RuntimeError('%i of %i workers failed: %s' % (len(failed), len(rc), ' '.join(failed)))
        open(os.path.join(direc, 'relaxed'), 'w').close()
        print('%.0f seconds elapsed for %s' % (time.time() - tstart, direc))
        sys.stdout.flush()
    print('RELAXED %i minibatches' % len(state['minibatches']))


def main_initialize(core_ff_dir, start_membrane, protein_dir, protein_list, base_dir):
    core_ff_dir, start_membrane, protein_dir, base_dir = (os.path.abspath(x) for x in
                                                          (core_ff_dir, start_membrane, protein_dir, base_dir))
    os.makedirs(base_dir, exist_ok=True)
    state = dict(base_dir=base_dir, worker_path=os.path.join(base_dir, os.path.basename(__file__)))
    shutil.copy(__file__, state['worker_path'])
    for f in ('ConDiv.py', 'rama_basin.py'):
        shutil.copy(os.path.join(os.path.dirname(core.__file__), f), base_dir)

    state['core_files'] = dict(
        env=os.path.join(core_ff_dir, 'environment.h5'), bbenv=os.path.join(core_ff_dir, 'bb_env.dat'),
        rot=os.path.join(core_ff_dir, 'sidechain.h5'), hb=os.path.join(core_ff_dir, 'hbond.h5'),
        sheet=os.path.join(core_ff_dir, 'sheet'), rama=os.path.join(core_ff_dir, 'rama.dat'))
    for f in state['core_files'].values():
        if not os.path.isfile(f):
            raise FileNotFoundError(f)

    names = [x.split()[0] for x in open(protein_list)]
    assert names[0] == 'prot'
    targets = []
    for code in names[1:]:
        base = os.path.join(protein_dir, code)
        t = Target(base + '.fasta', base + '.initial.npy', base + '.chain_breaks', base + '.chi',
                   float(open(base + '.thickness').read()), len(np.load(base + '.initial.npy')) // 3)
        for f in (t.fasta, t.chain_breaks, t.chi):
            if not os.path.isfile(f):
                raise FileNotFoundError(f)
        targets.append((code, t))
    if len(targets) % minibatch_size:
        raise ValueError('%i proteins do not fill minibatches of %i' % (len(targets), minibatch_size))
    targets.sort(key=lambda x: (x[1].n_res, x[0]))
    n_mb = len(targets) // minibatch_size
    state['minibatches'] = [targets[i * minibatch_size:(i + 1) * minibatch_size] for i in range(n_mb)]
    for i, mb in enumerate(state['minibatches']):
        print('minibatch %i: %i-%i residues: %s' % (i, mb[0][1].n_res, mb[-1][1].n_res, ' '.join(nm for nm, _ in mb)))

    cb, hb, state['fixed'] = read_membrane(start_membrane)
    state['param'] = Membrane(fit_trained(cb), fit_trained(hb))
    state['start_membrane'] = start_membrane
    water = [np.abs(np.einsum('ij,...j->...i', knot_matrix(c.shape[-1]), c)[..., 0]).max() for c in (cb, hb)]
    print('start %s measured from water (largest water value removed: cb %.3g, hb %.3g), refitted with zero end slopes'
          % (start_membrane, *water))
    state['solver'] = rp.AdamSolver(len(Membrane._fields), alpha=alpha)
    state['epoch'], state['i_mb'] = 0, 0
    state['avg'] = dict(sum=None, n=0)
    print('\nOptimizing with solver', state['solver'])
    return state


# ---------------------------------------------------------------------------
# Worker: one protein, one visit
# ---------------------------------------------------------------------------

def gap_tethers(target, native):
    """The C-alpha pairs across every break inside one chain of the PDB, and the reach of the unresolved residues
    between them, 3.8 (m + 1) A for m missing residues, or the native distance if larger."""
    rows = [l.split() for l in open(target.chi)][1:]
    chain, resnum = [r[2] for r in rows], [int(r[3]) for r in rows]
    ca = native[1::3]
    pairs, reach = [], []
    for i in (int(x) for x in open(target.chain_breaks).readline().split()):
        if chain[i] != chain[i - 1]:
            continue
        m = resnum[i] - resnum[i - 1] - 1
        if m < 0:
            raise ValueError('%s: residue numbers fall across the break at %i (%s %i, %i)'
                             % (target.chi, i, chain[i], resnum[i - 1], resnum[i]))
        pairs.append((i - 1, i))
        reach.append(max(tether_per_residue * (m + 1), np.linalg.norm(ca[i] - ca[i - 1])))
    return np.array(pairs, dtype='i4').reshape(-1, 2), np.array(reach, dtype='f4')


def add_gap_tethers(config, pairs, reach):
    if not len(pairs):
        return
    with tb.open_file(config, 'a') as t:
        dist = un.DistanceCoord(t, 'gap_tether', 'pos', 'pos', (3 * pairs + 1).astype('i4'))
        un.WallSpringPotential(t, 'gap_tether', dist, 0, np.arange(len(pairs), dtype='i4'), reach,
                               np.full(len(pairs), tether_strength, dtype='f4'), np.ones(len(pairs), dtype='i4'))


def build_visit(code, direc, target, files):
    """A protein's 13 configs in direc: the restrained native at T0 and the free replicas, every one the core force
    field with this step's membrane tables, the free replicas continuing from their final frames of the previous
    visit. The core trainer's rama_param_deriv is left off: it adds the sheet derivative's maps, 0.4 GB a config at 444
    residues, for parameters held fixed here, and leaves every energy unchanged."""
    init = np.load(target.init_path)
    init = init[:, :, 0] if init.ndim == 3 else init
    kwargs = dict(
        environment_potential=files['env'], environment_potential_type=1,
        bb_environment_potential=files['bbenv'],
        rotamer_interaction=files['rot'], rotamer_placement=files['rot'],
        dynamic_rotamer_1body=True,
        hbond_energy=files['hb'],
        rama_sheet_mix_energy=files['sheet'], rama_library=files['rama'],
        reference_state_rama=os.path.join(os.environ['UPSIDE_HOME'], 'parameters', 'common', 'rama_reference.pkl'),
        initial_structure=target.init_path,
        chain_break_from_file=target.chain_breaks,
        membrane_potential=files['memb'], membrane_thickness=target.thickness,
    )
    prev = core.previous_visit(direc)
    T = np.concatenate([core.T_free[:1], core.T_free])
    config_base = os.path.abspath('%s/%s.base.up' % (direc, code))
    configs = [config_base.replace('.base.up', '.run.%i.up' % i) for i in range(n_system)]
    ru.upside_config(target.fasta, config_base, **kwargs)
    pairs, reach = gap_tethers(target, init)
    for i, c_ in enumerate(configs):
        shutil.copyfile(config_base, c_)
        core.add_native_basin_restraint(c_, init, core.native_restraint_strength if i == 0 else 0.)
        add_gap_tethers(c_, pairs, reach)
    if prev is not None:
        last = np.load(os.path.join(prev, code + '.free_final.npy'))
        if last.shape != (core.n_free,) + init.shape:
            raise ValueError('%s: %s holds %s, not %i free frames of %s' % (code, prev, last.shape, core.n_free,
                                                                           init.shape))
        for c_, x in zip(configs[1:], last):
            core.set_initial_pos(c_, x)
    return dict(code=code, direc=direc, target=target, files=files, init=init, config_base=config_base,
                configs=configs, T=T, n_tether=len(pairs))


def run_visit(visit):
    j = ru.run_upside('', visit['configs'], sim_time, core.frame_interval, n_threads=n_threads,
                      temperature=visit['T'] * 0.05, swap_sets=core.ladder_swap_sets(1), replica_interval=5.,
                      disable_z_recentering=True, **core.visit_schedule)
    if j.job.wait() != 0:
        raise RuntimeError('RUN_FAIL')


def compute_divergence(args):
    """Per frame of traj, under the free Hamiltonian config_free: dV/dcoeff of both membrane tables and both membrane
    energies."""
    config_free, traj, start, n_cb, n_hb = args
    pos = core.read_output(traj, start)
    engine = ue.Upside(config_free)
    d_cb, d_hb, e = [], [], []
    for x in pos:
        engine.energy(x)
        d_cb.append(engine.get_param_deriv((n_cb,), 'cb_membrane_potential').ravel())
        d_hb.append(engine.get_param_deriv((n_hb,), 'hb_membrane_potential').ravel())
        e.append((engine.get_output('cb_membrane_potential')[0, 0], engine.get_output('hb_membrane_potential')[0, 0]))
    return np.array(d_cb), np.array(d_hb), np.array(e)


def analyse_visit(visit, tstart):
    """A visit's NSE contrast and record in direc/<code>.divergence.pkl, the free replicas' final frames for the next
    visit; the configs are deleted."""
    code, direc, init, configs, T = visit['code'], visit['direc'], visit['init'], visit['configs'], visit['T']
    half = 0.5 * visit['target'].thickness
    start = int(core.equil_fraction * int(sim_time / core.frame_interval))
    trajs = [core.read_output(c_, start) for c_ in configs]
    np.save(os.path.join(direc, code + '.free_final.npy'), np.array([x[-1] for x in trajs[1:]]))
    k = core.rmsd_k
    rmsd = [ru.traj_rmsd(core.ca(x)[:, k:-k], core.ca(init)[k:-k]) for x in trajs[:2]]

    cb_shape, hb_shape = (lambda c: (c[0].shape, c[1].shape))(read_membrane(visit['files']['memb']))
    n_cb, n_hb = int(np.prod(cb_shape)), int(np.prod(hb_shape))
    with Pool(processes=4) as pool:
        div = pool.map(compute_divergence, [(configs[1], configs[i], start, n_cb, n_hb) for i in range(4)])

    # the free ensemble: replicas 1-3 each reweighted to T0 exactly, then mixed 0.6/0.3/0.1
    engine = ue.Upside(configs[1])
    w = []
    for j, i in enumerate((1, 2, 3)):
        E = np.array([engine.energy(x) for x in trajs[i]])
        logw = E * (1. / T[i] - 1. / T[0])
        wi = np.exp(logw - logw.max())
        w.append(core.nse_mix[j] * wi / wi.sum())
    w = np.concatenate(w)

    native = [x.mean(axis=0) for x in div[0]]
    free = [np.tensordot(w, np.concatenate([div[i][f] for i in (1, 2, 3)]), axes=1) for f in range(3)]
    contrast = Membrane((native[0] - free[0]).reshape(cb_shape), (native[1] - free[1]).reshape(hb_shape))

    slab = np.abs(core.ca(init)[:, 2]) < half
    z_native = core.ca(trajs[0])[:, slab, 2]
    z_free = core.ca(np.concatenate(trajs[1:4]))[:, slab, 2]
    w_free = w
    divergence = dict(
        contrast=contrast, rmsd_restrain=rmsd[0].mean(), rmsd=rmsd[1].mean(),
        mean_rg=np.array([core.radius_of_gyration(x).mean() for x in trajs]),
        memb_cb=(native[2][0], free[2][0]), memb_hb=(native[2][1], free[2][1]),
        slab_fraction=((np.abs(z_native) < half).mean(), np.dot(w_free, (np.abs(z_free) < half).mean(axis=1))),
        slab_depth=(z_native.mean(), np.dot(w_free, z_free.mean(axis=1))),
        n_tether=visit['n_tether'], walltime=time.time() - tstart)

    for fn in [visit['config_base']] + configs:
        os.remove(fn)
    with open('%s/%s.divergence.pkl' % (direc, code), 'wb') as f:
        cp.dump(divergence, f, -1)


def main_worker():
    """worker <direc> <payload>: one protein's visit, the payload the step's files, the code and its Target."""
    tstart = time.time()
    direc = sys.argv[2]
    payload = cp.loads(b64decode(sys.argv[3].encode('ascii')))
    visit = build_visit(payload['code'], direc, payload['target'], payload['files'])
    run_visit(visit)
    analyse_visit(visit, tstart)


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'worker':
        main_worker()
    elif len(sys.argv) == 3 and sys.argv[1] == 'relax':
        print('Running as PID %i on host %s' % (os.getpid(), socket.gethostname()))
        main_relax(open(sys.argv[2], 'rb').read())
    elif len(sys.argv) == 4 and sys.argv[1] == 'restart':
        print('Running as PID %i on host %s' % (os.getpid(), socket.gethostname()))
        main_loop(open(sys.argv[2], 'rb').read(), int(sys.argv[3]))
    elif len(sys.argv) == 7 and sys.argv[1] == 'initialize':
        state = main_initialize(*sys.argv[2:])
        with open(os.path.join(state['base_dir'], 'initial_checkpoint.pkl'), 'wb') as f:
            cp.dump(state, f, -1)
    else:
        print(__doc__)
        raise SystemExit(1)
