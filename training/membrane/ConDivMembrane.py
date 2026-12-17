#!/usr/bin/env python3
"""Peng's contrastive-divergence training of Upside's channel membrane model, ported to Python 3 and the Upside 3
engine, to retrain ff2.1's membrane.h5 on another core force field (repo findings.md 11h, plan.md Phase 56).

    ConDivMembrane.py initialize <core_ff_dir> <start_membrane_h5> <upside_input_dir> <pdb_list> <output_dir>
    ConDivMembrane.py restart <checkpoint.pkl> <n_steps>

`initialize` copies this file into the output directory, and every later command, the workers included, runs that
copy, so a run is never continued by later code. README.md gives the order of a run.

This is Peng's trainer of his run CD-channel3 (~/Documents/Train/CD-channel3/ConDiv.py), the run that continued from
ff2.1's membrane.h5, with its settings. The model, the visit, the contrast, the update and the schedule are his; the
core force field is swapped (his ff_2.1 for core_ff_dir), the model's missing force supplied, and the code modernised.

THE MODEL (--surface --channel-membrane-potential): cb_energy (residue type x burial bin x 18) and hb_energy
(donor/acceptor x unpaired/paired x 18) for residues facing the lipid, icb_energy (residue type x 18) and ihb_energy
(as hb_energy) for residues facing the protein's interior, mixed per residue by the surface node's lipid-facing score
inside the slab; each table clamped B-spline coefficients over depth. Peng's engine scored lipid-facing residues on
voxels, a score with no derivative, so the energy changed with no force behind the change and MD never felt the
lipid-versus-interior preference. Here the score is smooth, fit to his (repo up.md, surface), and the switch at the
slab's faces spreads over +-2 A, so the force carries the whole energy (user 2026-12-16).

THE VISIT, per protein, every one from the native: 8 replicas at T 0.80, 0.80, 0.82 ... 0.92; replica 0 held near
the native by a restraint group over every residue (spring 1/9), replicas 1-7 free and exchanging every 5 time units;
dt 0.01, 2,000 time units, 200 frames, no z recentering.

THE CONTRAST: <dE/dp>_native - <dE/dp>_free for all four tables, both under the free Hamiltonian, the native ensemble
replica 0's frames and the free ensemble replica 1's, each after the first 10%; summed over the minibatch.

THE UPDATE: Adam at 0.02 on all four tables. The state holds the raw parameters, and every membrane.h5 written ties
each inner table to its outer table (cb's first burial bin; the same hb state) by Peng's shift_inner_curve: the inner
spline's values at knots 1-8 become the outer one's, its values from knot 9 on are moved by one constant to meet the
outer one's there, and the spline through them is solved with zero end slopes.

THE SCHEDULE: minibatches of 15 proteins, the set sorted by size and shuffled, and after every epoch reshuffled and
dealt out again.

DEPARTURES, the smooth score and switch above, and modernisation:
  - Upside 3's interfaces: the restraint group from advanced_config, chain breaks by --chain-break-from-file, and the
    spline's knot values and solve in numpy (knot_matrix, solve_matrix), as Upside 3's library no longer exports them.
  - No Nesterov lookahead. Peng's visits ran on param + solver.update_for_d_obj(), which his AdamSolver returns as
    zero, so they ran on the current tables, as here.
  - The shuffles are seeded and the generator is in the checkpoint, so a restart repeats them.
  - A failed worker fails the step; Peng's stepped on with the rest. A step from part of the minibatch is a different
    objective, and a crash is a defect to find.
  - rama_param_deriv is left off: it adds maps for the core's parameters, fixed here, and changes no energy.
  - Recorded per protein, in place of Peng's z-histogram COM: the RMSD of every replica, the fraction of the native's
    slab residues still in the slab, both membrane energies, and the visit's health (kinetic energy per 1.5 kT of
    every replica, the longest peptide C-N bond).
"""

import sys
import os

sys.path.insert(0, os.path.join(os.environ['UPSIDE_HOME'], 'py'))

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
import rotamer_parameter_estimation as rp

np.set_printoptions(precision=3, suppress=True)

n_threads                 = 8                    # replicas a protein, one core each
native_restraint_strength = 1. / 3. ** 2         # restraint group spring of replica 0, about 1 A RMSD
rmsd_k                    = 15                   # C-alphas left out of the RMSD at each end
minibatch_size            = 15
n_frame                   = 200
sim_time                  = 2000.
equil_fraction            = 0.1
alpha                     = 0.02                 # Adam rate of every table
spoint                    = 8                    # shift_inner_curve's junction, knot spoint + 1
T                         = np.array([0.80, 0.80, 0.82, 0.84, 0.86, 0.88, 0.90, 0.92])
shuffle_seed              = 20261216


class Config:
    """The driver's environment, set by the job scripts: CONDIV_LOCAL_WORKERS, the workers run at once without Slurm,
    and CONDIV_DEADLINE, the Unix time the driver must finish by (0 for none)."""
    local_workers = int(os.environ.get('CONDIV_LOCAL_WORKERS', '1'))
    deadline      = float(os.environ.get('CONDIV_DEADLINE', '0'))


Target = collections.namedtuple('Target', 'fasta init_path chain_breaks thickness n_res')
Update = collections.namedtuple('Update', 'cb icb hb ihb')


def gen_swap_set(st, n_rep):
    a = ','.join('%i-%i' % (i, i + 1) for i in range(st, n_rep - 1, 2))
    b = ','.join('%i-%i' % (i, i + 1) for i in range(st + 1, n_rep - 1, 2))
    return a, b


def knot_matrix(n_node):
    """K, a clamped spline's values at its knots 1..n-2 from its n coefficients, (c[k-1] + 4 c[k] + c[k+1]) / 6 at
    knot k: Upside 2's clamped_spline_value at the knots."""
    k = np.zeros((n_node - 2, n_node))
    for i in range(n_node - 2):
        k[i, i:i + 3] = (1. / 6., 4. / 6., 1. / 6.)
    return k


def solve_matrix(n_node):
    """P, the n coefficients of the clamped spline through given values at its knots 1..n-2, with zero slope at both
    end knots (c0 = c2, c[n-1] = c[n-3]): Upside 2's clamped_spline_solve."""
    a = np.zeros((n_node, n_node))
    a[:-2] = knot_matrix(n_node)
    a[-2, [0, 2]] = (1., -1.)
    a[-1, [-1, -3]] = (1., -1.)
    return np.linalg.inv(a)[:, :-2]


def shift_inner_curve(param_inner, param_outer):
    k = knot_matrix(param_inner.size)
    y_i = k @ param_inner
    y_o = k @ param_outer
    y_i[spoint:] += y_o[spoint] - y_i[spoint]
    y_i[:spoint] = y_o[:spoint]
    return solve_matrix(param_inner.size) @ y_i


def get_init_param(memb_file):
    with tb.open_file(memb_file) as t:
        return Update(cb=t.root.cb_energy[:], icb=t.root.icb_energy[:], hb=t.root.hb_energy[:],
                      ihb=t.root.ihb_energy[:])


def tie_inner(params):
    """params with each inner table tied to its outer one by shift_inner_curve."""
    icb = np.array([shift_inner_curve(params.icb[aa], params.cb[aa, 0]) for aa in range(params.cb.shape[0])])
    ihb = np.array([[shift_inner_curve(params.ihb[tp, op], params.hb[tp, op]) for op in range(params.hb.shape[1])]
                    for tp in range(params.hb.shape[0])])
    return params._replace(icb=icb, ihb=ihb)


def expand_param(params, orig_file, new_file):
    """new_file: orig_file with params' tables, the inner ones tied."""
    tied = tie_inner(params)
    shutil.copyfile(orig_file, new_file)
    with tb.open_file(new_file, 'a') as t:
        t.root.cb_energy[:]  = tied.cb
        t.root.icb_energy[:] = tied.icb
        t.root.hb_energy[:]  = tied.hb
        t.root.ihb_energy[:] = tied.ihb


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def run_workers(worker_path, files, direc, minibatch):
    """The minibatch's visits in direc, one worker a protein: all at once under Slurm, each srun on its own cores
    (--exact: without it Slurm 20.11, midway3's, gives a step every CPU of the job on its node and starts the next step
    only when that one ends), and Config.local_workers at a time without Slurm. A worker whose srun never started is
    launched again, up to twice; one that ran and failed is not. Returns every protein's return code."""
    has_slurm = shutil.which('srun') is not None

    def launch(nm, t):
        payload = b64encode(cp.dumps(dict(files=files, code=nm, target=t))).decode('ascii')
        args = [sys.executable, worker_path, 'worker', direc, payload]
        if has_slurm:
            args = ['srun', '--nodes=1', '--ntasks=1', '--cpus-per-task=%i' % n_threads, '--exact',
                    '--output=%s/%s.output_worker' % (direc, nm)] + args
            return sp.Popen(args, close_fds=True, stderr=open('%s/%s.srun' % (direc, nm), 'w'))
        return sp.Popen(args, close_fds=True, stdout=open('%s/%s.output_worker' % (direc, nm), 'w'),
                        stderr=sp.STDOUT)

    def never_launched(nm):
        path = '%s/%s.srun' % (direc, nm)
        return has_slurm and os.path.exists(path) and 'Task launch' in open(path).read()

    targets = dict(minibatch)
    queue = [nm for nm, _ in minibatch[::-1]]
    limit = len(queue) if has_slurm else Config.local_workers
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
    return rc


def run_minibatch(state, direc):
    """One step: every protein's visit on the current tables (direc/visit_membrane.h5), the contrast summed over the
    minibatch, one Adam update (direc/membrane.h5)."""
    os.makedirs(direc, exist_ok=True)
    print(direc)
    param, solver = state['param'], state['solver']
    files = dict(state['core_files'], memb=os.path.join(direc, 'visit_membrane.h5'))
    expand_param(param, state['init_memb'], files['memb'])

    rc = run_workers(state['worker_path'], files, direc, state['minibatches'][state['i_mb']])
    failed = [nm for nm in rc if rc[nm] != 0]
    if failed:
        raise RuntimeError('%i of %i workers failed: %s' % (len(failed), len(rc), ' '.join(failed)))
    div = dict((nm, cp.load(open('%s/%s.divergence.pkl' % (direc, nm), 'rb'))) for nm in sorted(rc))

    print('\n%-5s %6s %6s %8s %8s %6s %6s %8s %6s' % ('', 'rmsd_n', 'rmsd_f', 'cb_n-f', 'hb_n-f', 'slab_n', 'slab_f',
                                                      'KE/1.5kT', 'CN_max'))
    for nm, v in div.items():
        print('%-5s %6.2f %6.2f %8.2f %8.2f %6.2f %6.2f %8.3f %6.2f' % (
            nm, v['rmsd_restrain'], v['rmsd'], v['memb_cb'][0] - v['memb_cb'][1], v['memb_hb'][0] - v['memb_hb'][1],
            v['slab_fraction'][0], v['slab_fraction'][1], v['ke_ratio'].max(), v['max_cn']))
    print('Median RMSD %.2f %.2f' % tuple(np.median([(v['rmsd_restrain'], v['rmsd']) for v in div.values()], axis=0)))

    d_param = Update(*[np.sum([v['contrast'][i] for v in div.values()], axis=0) for i in range(len(Update._fields))])
    update = solver.update_step(d_param)
    new_param = Update(*(p + u for p, u in zip(param, update)))
    expand_param(new_param, state['init_memb'], os.path.join(direc, 'membrane.h5'))
    solver.log_state(direc)
    for f, d, u in zip(Update._fields, d_param, update):
        print('%-3s: contrast norm %.3g, step norm %.3g, max |step| %.3g' % (f, np.linalg.norm(d), np.linalg.norm(u),
                                                                            np.abs(u).max()))
    return new_param


def main_loop(state_bytes, max_iter):
    """Up to max_iter steps from the checkpoint, each checkpointed as it ends. With a deadline (Config.deadline) no step
    starts unless 1.5 times this run's longest step still fits before it."""
    longest = 0.
    for _ in range(max_iter):
        if Config.deadline and time.time() + 1.5 * longest > Config.deadline:
            print('stopping on time: %.0f s to the deadline, the longest step %.0f s' %
                  (Config.deadline - time.time(), longest))
            break
        state = cp.loads(state_bytes)
        print('#########################################')
        print('####      EPOCH %2i MINIBATCH %2i      ####' % (state['epoch'], state['i_mb']))
        print('#########################################\n')
        sys.stdout.flush()
        tstart = time.time()
        name = 'epoch_%02i_minibatch_%02i' % (state['epoch'], state['i_mb'])
        state['mb_direc'] = os.path.join(state['base_dir'], name)
        if os.path.exists(state['mb_direc']):
            shutil.rmtree(state['mb_direc'])
        state['param'] = run_minibatch(state, state['mb_direc'])
        longest = max(longest, time.time() - tstart)
        print('\n%.0f seconds elapsed this minibatch\n' % (time.time() - tstart))
        sys.stdout.flush()

        state['i_mb'] += 1
        if state['i_mb'] >= len(state['minibatches']):
            state['i_mb'] = 0
            state['epoch'] += 1
            allminibatches = [x for mb in state['minibatches'] for x in mb]
            allminibatches = [allminibatches[i] for i in state['rng'].permutation(len(allminibatches))]
            n_minibatch = len(state['minibatches'])
            state['minibatches'] = [allminibatches[i::n_minibatch] for i in range(n_minibatch)]
        state_bytes = cp.dumps(state, -1)
        with open(os.path.join(state['mb_direc'], 'checkpoint.pkl'), 'wb') as f:
            f.write(state_bytes)


def core_files(core_ff_dir):
    files = dict(
        env=os.path.join(core_ff_dir, 'environment.h5'), bbenv=os.path.join(core_ff_dir, 'bb_env.dat'),
        rot=os.path.join(core_ff_dir, 'sidechain.h5'), hb=os.path.join(core_ff_dir, 'hbond.h5'),
        sheet=os.path.join(core_ff_dir, 'sheet'), rama=os.path.join(core_ff_dir, 'rama.dat'))
    for f in files.values():
        if not os.path.isfile(f):
            raise FileNotFoundError(f)
    return files


def read_target(protein_dir, code):
    base = os.path.join(protein_dir, code)
    t = Target(base + '.fasta', base + '.initial.npy', base + '.chain_breaks',
               float(open(base + '.thickness').read()), len(np.load(base + '.initial.npy')) // 3)
    for f in (t.fasta, t.chain_breaks):
        if not os.path.isfile(f):
            raise FileNotFoundError(f)
    return t


def main_initialize(core_ff_dir, start_membrane, protein_dir, protein_list, base_dir):
    core_ff_dir, start_membrane, protein_dir, base_dir = (os.path.abspath(x) for x in
                                                          (core_ff_dir, start_membrane, protein_dir, base_dir))
    os.makedirs(base_dir, exist_ok=True)
    state = dict(base_dir=base_dir, init_memb=start_membrane,
                 worker_path=os.path.join(base_dir, os.path.basename(__file__)))
    shutil.copy(__file__, state['worker_path'])

    state['core_files'] = core_files(core_ff_dir)

    names = [x.split()[0] for x in open(protein_list)]
    assert names[0] == 'prot'
    training_list = [(code, read_target(protein_dir, code)) for code in sorted(names[1:])]

    # Peng's minibatches: by size, then shuffled, then cut into consecutive groups
    state['rng'] = np.random.default_rng(shuffle_seed)
    training_list.sort(key=lambda x: (x[1].n_res, x[0]))
    training_list = [training_list[i] for i in state['rng'].permutation(len(training_list))]
    minibatch_excess = len(training_list) % minibatch_size
    if minibatch_excess:
        print('left out to fill the minibatches: %s' % ' '.join(nm for nm, _ in training_list[-minibatch_excess:]))
        training_list = training_list[:-minibatch_excess]
    n_minibatch = len(training_list) // minibatch_size
    state['minibatches'] = [training_list[i * minibatch_size:(i + 1) * minibatch_size] for i in range(n_minibatch)]
    print('Constructed %i minibatches of size %i (%i proteins)' % (n_minibatch, minibatch_size, len(training_list)))
    for i, mb in enumerate(state['minibatches']):
        print('minibatch %i: %s' % (i, ' '.join('%s(%i)' % (nm, t.n_res) for nm, t in mb)))

    state['param'] = get_init_param(start_membrane)
    tied = tie_inner(state['param'])
    print('start %s; largest change shift_inner_curve makes to its inner tables: icb %.2g, ihb %.2g' % (
        start_membrane, np.abs(tied.icb - state['param'].icb).max(), np.abs(tied.ihb - state['param'].ihb).max()))
    state['solver'] = rp.AdamSolver(len(Update._fields), alpha=alpha)
    state['epoch'], state['i_mb'] = 0, 0
    print('\nOptimizing with solver', state['solver'])
    return state


# ---------------------------------------------------------------------------
# Worker: one protein, one visit
# ---------------------------------------------------------------------------

def compute_divergence(args):
    """Over the frames of traj from start, under config_free: the mean parameter derivative of each table and the mean
    energy of the two membrane nodes."""
    config_free, traj, start = args
    with tb.open_file(config_free) as t:
        pot = t.root.input.potential
        cb_node, hb_node = pot.cb_surf_membrane_potential, pot.hb_surf_membrane_potential
        shapes = [cb_node.coeff.shape, cb_node.coeff_inner.shape, hb_node.coeff.shape, hb_node.coeff_inner.shape]
    with tb.open_file(traj) as t:
        pos = t.root.output.pos[start:, 0]
    n = [int(np.prod(s)) for s in shapes]
    engine = ue.Upside(config_free)
    deriv, energy = [[] for _ in shapes], []
    for x in pos:
        engine.energy(x)
        d_cb = engine.get_param_deriv((n[0] + n[1],), 'cb_surf_membrane_potential')
        d_hb = engine.get_param_deriv((n[2] + n[3],), 'hb_surf_membrane_potential')
        for i, d in enumerate((d_cb[:n[0]], d_cb[n[0]:], d_hb[:n[2]], d_hb[n[2]:])):
            deriv[i].append(d.reshape(shapes[i]))
        energy.append([engine.get_output(node)[0, 0] for node in ('cb_surf_membrane_potential',
                                                                    'hb_surf_membrane_potential')])
    return Update(*(np.mean(d, axis=0) for d in deriv)), np.mean(energy, axis=0)


def write_config(files, t, fn):
    """The model's config of protein t at its native: the core files and membrane.h5 of files (core_files' keys and
    'memb'), the channel potential at the protein's thickness."""
    ru.upside_config(t.fasta, fn,
                     environment_potential=files['env'], environment_potential_type=1,
                     bb_environment_potential=files['bbenv'],
                     rotamer_interaction=files['rot'], rotamer_placement=files['rot'],
                     dynamic_rotamer_1body=True,
                     hbond_energy=files['hb'],
                     rama_sheet_mix_energy=files['sheet'],
                     rama_library=files['rama'],
                     reference_state_rama=os.path.join(os.environ['UPSIDE_HOME'], 'parameters', 'common',
                                                       'rama_reference.pkl'),
                     channel_membrane_potential=files['memb'],
                     membrane_thickness=t.thickness,
                     surface=True,
                     chain_break_from_file=t.chain_breaks,
                     initial_structure=t.init_path)


def main_worker():
    """worker <direc> <payload>: one protein's visit, the payload the step's files, the code and its Target."""
    tstart = time.time()
    direc = sys.argv[2]
    payload = cp.loads(b64decode(sys.argv[3].encode('ascii')))
    code, t, files = payload['code'], payload['target'], payload['files']
    frame_interval = int(sim_time / n_frame)

    config_base = os.path.abspath('%s/%s.base.up' % (direc, code))
    configs = [config_base.replace('.base.up', '.run.%i.up' % i) for i in range(n_threads)]
    write_config(files, t, config_base)
    for c in configs:
        shutil.copyfile(config_base, c)
    ru.advanced_config(configs[0], restraint_groups=['0-%i' % (t.n_res - 1)],
                       restraint_spring_constant=native_restraint_strength)

    j = ru.run_upside('', configs, sim_time, frame_interval, n_threads=n_threads, temperature=T,
                      swap_sets=gen_swap_set(1, n_threads), mc_interval=5., replica_interval=5., time_step=0.01,
                      disable_z_recentering=True)
    if j.job.wait() != 0:
        raise RuntimeError('RUN_FAIL')

    start = int(equil_fraction * n_frame)
    with Pool(processes=2) as pool:
        (div_native, e_native), (div_free, e_free) = pool.map(compute_divergence,
                                                              [(configs[1], configs[i], start) for i in range(2)])

    init = np.load(t.init_path)
    init = init[:, :, 0] if init.ndim == 3 else init
    half = 0.5 * t.thickness
    slab = np.abs(init[1::3, 2]) < half
    breaks = set(int(x) for x in open(t.chain_breaks).readline().split())
    peptide = np.array([i for i in range(1, t.n_res) if i not in breaks])   # residue i's N bonded to i-1's C
    rmsd, slab_fraction, ke_ratio, max_cn = [], [], [], 0.
    for c in configs:
        with tb.open_file(c) as f:
            pos, ke, temp = f.root.output.pos[:, 0], f.root.output.kinetic[:], f.root.output.temperature[:]
        ca = pos[:, 1::3]
        rmsd.append(ru.traj_rmsd(ca[:, rmsd_k:-rmsd_k], init[1::3][rmsd_k:-rmsd_k]))
        slab_fraction.append((np.abs(ca[start:, slab, 2]) < half).mean())
        ke_ratio.append((ke[start:].ravel() / (1.5 * temp[start:].ravel())).mean())
        max_cn = max(max_cn, np.linalg.norm(pos[:, 3 * peptide] - pos[:, 3 * peptide - 1], axis=-1).max())

    divergence = dict(
        contrast=Update(*(n - f for n, f in zip(div_native, div_free))),
        rmsd_restrain=rmsd[0].mean(), rmsd=rmsd[1].mean(), rmsd_replicas=np.array(rmsd),
        memb_cb=(e_native[0], e_free[0]), memb_hb=(e_native[1], e_free[1]),
        slab_fraction=np.array(slab_fraction), ke_ratio=np.array(ke_ratio), max_cn=max_cn,
        walltime=time.time() - tstart)

    for fn in [config_base] + configs:
        os.remove(fn)
    with open('%s/%s.divergence.pkl' % (direc, code), 'wb') as f:
        cp.dump(divergence, f, -1)


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'worker':
        main_worker()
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
