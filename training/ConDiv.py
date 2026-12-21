#!/usr/bin/env python3
"""FF2 dual-target contrastive-divergence training of the Upside core force field, on the Upside 3 engine.

The method is ff2.1's (Peng et al., JCTC 2022, SI "Parameterization by Contrastive Divergence"). The code began as
O. Kleinmann's Python 3 port of Peng's trainer (github nnamnielk/condiv4upside2). Every departure from the SI or the
port is listed below with its reason; the measurements behind them are in the repo's findings.md and plan.md.

    ConDiv.py initialize <init_param_dir> <upside_input_dir> <pdb_list> <minibatches> <output_dir>
    ConDiv.py relax <initial_checkpoint.pkl>
    ConDiv.py restart <checkpoint.pkl> <n_steps>

<pdb_list> has a header line `prot`, then a protein a line: its code and, optionally, its crop, `-` for a protein
trained whole and `start-end` (1-based, inclusive, in the prepared input's residues) for a crop (CROPS below); a line
with the code alone is a whole protein. <minibatches> is the run's deal, a minibatch a line of space-separated codes,
the lines' sizes within one of each other, together exactly pdb_list's proteins without a chain break. `initialize` copies ConDiv.py
and rama_basin.py into the output directory, and every later command, the workers included, runs that copy, so a run
is never continued by later code. training/README.md gives the order of a run: build, seed, relaxation visit, prior
widths, training.

THE TRAINED PARAMETERS are ff2.1's set: the side-chain pair, coverage and hydrophobe tables (rot); the side-chain
environment term's scales, centres, sharpnesses and weights (enve envc envs envw); the backbone burial scale (bbenve);
the three H-bond energies and the second-H-bond term (hb, dhb); the 20 sheet mixing energies (sheet); and the basin
depths of every coil Ramachandran map (rama_basin.py). What the engine returns no derivative for stays at its start, as
in ff2.1's training: the backbone burial term's centre, sharpness and H-bond weight, hbond.h5 entries 4-11, and the
Ramachandran basin boundaries and sharpnesses. The residue-class H-bond offsets field (hbg) exists and is empty.

ONE STEP, per protein trained whole (build_visit, run_visit_cpu or run_visits_gpu, analyse_visit; a crop's is under
CROPS):
  - 14 systems: a native-restrained replica and 12 free replicas from T 0.8 to 1.1, which exchange, and one
    self-avoiding-random-walk (SARW) replica at the protein's Tm estimate from its previous visit. The restrained and
    SARW replicas start from the native structure, the free ones from their own final frames of the previous visit.
    8000 time units at dt 0.009, the second half analysed.
  - The engine samples the visit and nothing else (CONDIV_ENGINE, the run directory's `engine` file). On the CPU a
    protein's 14 systems are one process. On a GPU a group of proteins shares the device: one process holds every
    ladder of restrained and free replicas side by side, and a CPU process their SARW replicas, whose zeroed tables
    cannot share a device batch with the full force field's. Either way the configs, the parameter files and the
    CPU's parameter derivatives are the same, so a run trained on either engine is one force field for both.
  - NSE target: <dV/da>_native - <dV/da>_free, the free ensemble being the three coldest free replicas reweighted to
    T0 and mixed 0.6/0.3/0.1.
  - DSE target: <dV/da>_SARW - <dV/da>_unfolded, the unfolded ensemble being the frames of the two replicas
    bracketing the Rg midpoint (the Tm estimate) whose Rg exceeds 0.67 Rg(coldest) + 0.33 Rg(hottest), the SARW frames
    reweighted to those two rungs' temperatures in the unfolded frames' proportions.
  - the Adam-trained groups take the NSE, summed over the minibatch, plus each prior's term; the depths take
    NSE + lambda DSE through the depth round at the epoch's end.
  - per residue, the depth derivative D at every frame of the four ensembles (rama_basin residue_features, on the
    round's library and the step's sheet energies): the NSE's <D>_free - <D>_native with the covariance at their
    even mixture and, with a DSE, <D>_unfolded - <D>_SARW plus the SARW's response Cov_SARW(V_o, D) / T over the
    unfolded rungs, written to the step's divergence file and accumulated over the epoch.

THE NSE AND THE DSE.
  - The native-restrained replica is held in the native basin, not at the crystal: a one-sided wall at 1.2 d0 on every
    native C-alpha contact (|i-j| >= 4, d0 under 8 A), the 44-domain panel's definition of a formed contact, so the
    NSE contrasts the native basin with the free ensemble (plan.md Phase 38 item 10). Every <dV/da> is evaluated
    under the free Hamiltonian.
  - The SARW is the step's own force field without the SI's terms ("without H-bonds, side chain and solvation terms";
    zero_for_sarw scales the H-bond energies, the side-chain and backbone burial and the rotamer pair energies to
    zero), with the round's map and the step's sheet energies (findings 1.46, 10.78).
  - The Adam-trained groups take the NSE alone. Their DSE rows are written to each divergence file (dse_rows) and not
    applied: the SARW holds none of their terms, so KL(SARW || unfolded) would move each until unfolded states hold
    no more of it than a random coil, which for the H-bond energies has no zero above 0 (findings 1.48).
  - The depths take the DSE as the derivative of KL(SARW || unfolded), a parameter both of its ensembles carry
    (rama_basin.py, THE DSE TERM).

CROPS (upside3.md 8.3.5 L5). A protein that pdb_list gives a crop trains as that window of its residues moving in its
frozen native context: every other residue's N, CA and C are in /input/fix_rigid/atom_indices of every config, so they
stay at the native while their side chains are still solved. Composite likelihood: CD that resamples a block given the
rest is consistent when the model is right, and a frozen native context is an exact conditional of the model.
  - 13 systems, the restrained replica and the 12 free ones: no SARW, so no DSE, and the depths take their DSE from
    the proteins trained whole. The restrained replica walls the native contacts that touch the window.
  - MD only, re-centering off (crop_schedule): the engine refuses Monte Carlo moves and re-centering with fixed atoms.
    On a GPU a group holds crops alone, since one device process runs one schedule (gpu_groups).
  - RMSD (in the frozen context's frame, without superposition), Rg, the basin populations, the depth rows and the
    depths' native sites are the window's. The Adam-trained groups' contrast is the whole chain's, as for a whole
    protein: frozen residues away from the window contribute alike to both ensembles.

THE SCHEDULE.
  - The deal's minibatches a step, walked in order, so a protein's previous visit is one epoch earlier at the same
    minibatch; 10 epochs. upside456's deal is 8 minibatches of 57 where the SI ran 19 of 24: at 24 a step's summed
    contrast is 1-16% signal against its measured noise (findings 1.40). A step's contrast is summed over its
    minibatch and the priors and the depth round are counted once an epoch, so the minibatch size sets the steps an
    epoch and each step's noise, not the balance of data and priors.
  - A relaxation visit (`relax`) before the first step: every protein's 14 systems run once with the start's
    parameters and nothing is updated, so epoch 0's free chains continue from relaxed frames and its SARW sits at a
    Tm estimate, as at every later visit.
  - The free replicas persist across a protein's visits (persistent contrastive divergence, Tieleman 2008): with
    native starts the free ensemble never reaches the non-native states the trained terms make cheaper, so the
    contrast could not push them up (plan.md Phase 38 item 12).
  - The side-chain learning rate by epoch (rot_alpha_schedule): held in epoch 0, then 0.0125, ten times below the
    SI's 0.125; at the published rate the table random-walks with no consistent direction (findings 1.17, 1.40,
    1.46). The other rates are the port's, times alpha_scale.
  - The DSE weight lambda by epoch (dse_schedule), the SI's 0.3 throughout.
  - Each epoch's end: the depth round (rama_basin.update), then the epoch's force field, the mean of the parameters
    after each of its steps (Polyak-Ruppert averaging) with the round's map, in `averaged/` of the epoch's last step
    directory. Training continues from the last step's parameters.

PRIORS. Gaussian priors centred on the run's start for the groups that touch every protein: the H-bond energies and
bias, the sheet mixing, the backbone burial scale and the side-chain environment scalars. Each step adds
T0 (p - p0) / (steps_per_round sigma^2) to the group's gradient (add_prior), the prior counted once per epoch as the
depths' is. The widths are the checkpoint's state['prior'], set by set_priors.py from the relaxation visit; without
them the H-bond energies drifted until BBA unfolded into a helical misfold, and the sheet mixing lost beta
propensity on the NSE alone (findings 1.47-1.48). The depths carry their own priors, their mode set by the seed
(rama_basin.py).

FROM THE PORT, modernised and fixed.
  - The Theano regulariser is the same objective in numpy with its gradient in closed form, so a process holds one
    OpenMP runtime, the engine's; mdtraj is replaced by numpy (C-alpha RMSD and unweighted Rg) on Upside's output;
    site paths come from UPSIDE_HOME and env.sh.
  - The SI's protocol where the port had drifted: lambda 0.3 (port 0, so the port never used its second objective),
    12 free replicas from T 0.8 to 1.1 (port 6, up to about 0.97, where many proteins never unfold), 8000 time units
    (port 1000).
  - The replica reweighting exponent is E (1/Ti - 1/T0), normalised by its maximum; the port's E (T0 - Ti) / Ti is
    T0 times it, and it clamped dE at -200 in place of a normalisation.
  - No guard: the port silently dropped the DSE term when a replica's final energy exceeded 1000. Here a blown-up
    replica fails its worker, and a failed worker fails the step, since a step from part of the minibatch is a
    different objective; the port summed whatever returned.
  - Time step 0.009, Upside's standard, where the port ran 0.015: at 0.015 about one worker protein-step in 700
    destroyed a free replica, which stayed finite in the top replica at up to 177 kT (findings 1.21).
  - The audited engine's interface (findings 3.14 A29, A199, A204): the side-chain latent without the 86 unused
    rotscalar coordinates (31,334, not 31,420), so an Upside 2 checkpoint does not load; the backbone burial node's
    24 parameters, its weight derivative added to envw's.

RECORDED, per step: per-residue basin populations of the native-restrained, free, unfolded and SARW ensembles (where
the free simulation leaves the native conformation); per residue, the depth derivative's NSE and DSE gaps and
covariances the update reads; each depth round's statistics (rama_rounds.txt). A step's directory keeps what later
steps and the record read; its checkpoint (unless it ends an epoch), free replicas' final frames and engine logs go
once they are replaced (prune).
"""

import sys
import os

# The script runs from its run directory's copy, next to the rama_basin.py it was initialised
# with, which therefore takes precedence over the one in training/.
_here = os.path.dirname(os.path.abspath(__file__))
for _p in (os.path.join(os.environ['UPSIDE_HOME'], 'py'), _here):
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
from dataclasses import dataclass
from multiprocessing import Pool

import numpy as np
import tables as tb

import run_upside as ru
import upside_engine as ue
import upside_config as uc
import upside_nodes as un
import rama_basin as rb

if not is_worker:
    import rotamer_parameter_estimation as rp

np.set_printoptions(precision=2, suppress=True)

# ---------------------------------------------------------------------------
# Protocol (SI values unless noted)
# ---------------------------------------------------------------------------
n_free          = 12                                     # SI: 12 replicas ...
T_free          = 0.8 * (1.1 / 0.8) ** (np.arange(n_free) / (n_free - 1.))   # ... from 0.8 to 1.1
n_threads       = n_free + 2                             # a CPU worker's cores, one a system: + restrained + SARW
native_restraint_strength = 1. / 3. ** 2                 # native-basin wall stiffness (the old elastic network's)
basin_min_separation = 4                                 # the panel's native contact: C-alpha pair |i-j| >= 4,
basin_contact_cutoff = 8.                                # under 8 A in the native,
basin_formed_ratio = 1.2                                 # formed while under 1.2 d0 (ff3_selection/panel.py)
rmsd_k          = 10                                     # residues trimmed from each end for RMSD
sim_time        = 8000.                                  # SI: 8000 Upside time per step
frame_interval  = 10.                                    # the port's: 100 frames per 1000
equil_fraction  = 0.5                                    # SI: second half of each trajectory
dse_first_epoch = 0                                      # lambda from the first step
dse_schedule    = (0.3,) * 10                            # lambda by epoch, the SI's 0.3 throughout
rot_alpha_schedule = (0.,) + (0.0125,) * 9               # side-chain rate by epoch: held, then 10x below the SI's 0.125
sarw_scale      = 0.0                                    # SARW: H-bond, burial, rotamer off
nse_mix         = (0.60, 0.30, 0.10)                     # the port's mix of the 3 coldest replicas
alpha_scale     = 0.5                                    # the port's global learning-rate factor
# GPU groups (gpu_groups): a protein's cost is its systems' n_res^1.31 (findings 1.51), and a group's device memory
# is about gpu_bytes_per_site x systems x (longest chain's residues)^2 plus gpu_bytes_fixed, since every interaction
# graph is held at the largest system's full pair count (findings 11g: 88 systems of up to 242 residues took 19,755 MiB
# on an A100, 3.8 KiB a site; with a 25% margin)
visit_cost_exponent = 1.31
gpu_bytes_per_site  = 1.25 * 3.84 * 2 ** 10
gpu_bytes_fixed     = 0.5 * 2 ** 30


@dataclass(frozen=True)
class Resources:
    """How this process's visits are run, from its environment (the job scripts set them).

    engine         CONDIV_ENGINE: 'cpu', one protein a task of n_threads cores, or 'gpu', a group a task of one GPU
    local_workers  CONDIV_LOCAL_WORKERS: tasks at once on a machine without Slurm. One CPU worker keeps ~10 cores busy
                   (measured on an M1 Ultra, 1ga3: 345 s wall, 3411 s CPU), so a 20-core machine runs two.
    deadline       CONDIV_DEADLINE: the Unix time the driver must finish by, 0 for none (main_loop)
    gpu_memory_gb  CONDIV_GPU_MEMORY_GB: the device memory groups are packed for, where nvidia-smi cannot report it
                   (the host backend); nvidia-smi's smallest GPU otherwise
    """
    engine: str
    local_workers: int
    deadline: float
    gpu_memory_gb: float

    @staticmethod
    def from_environment():
        r = Resources(engine=os.environ.get('CONDIV_ENGINE', 'cpu'),
                      local_workers=int(os.environ.get('CONDIV_LOCAL_WORKERS', '1')),
                      deadline=float(os.environ.get('CONDIV_DEADLINE', '0')),
                      gpu_memory_gb=float(os.environ.get('CONDIV_GPU_MEMORY_GB', '0')))
        if r.engine not in ('cpu', 'gpu'):
            raise ValueError("CONDIV_ENGINE is %r, not 'cpu' or 'gpu'" % r.engine)
        return r


resources = Resources.from_environment()
heldout_fraction = 0.1                                   # proteins kept out of the depth update
heldout_seed    = 20260928

resnames = ['ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE',
            'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL']
hydrophobicity_order = ['ASP', 'GLU', 'LYS', 'HIS', 'ARG', 'GLY', 'ASN', 'GLN', 'ALA', 'SER',
                        'THR', 'PRO', 'CYS', 'VAL', 'MET', 'TYR', 'ILE', 'LEU', 'PHE', 'TRP']

Target = collections.namedtuple('Target', 'fasta native native_path init_path n_res chi crop')


def moving_residues(n_res, crop):
    """The residues a visit moves: every one of a protein trained whole (crop None), else the crop's window, (start, end)
    1-based and inclusive."""
    m = np.ones(n_res, dtype=bool)
    if crop is not None:
        m[:] = False
        m[crop[0] - 1:crop[1]] = True
    return m
FIELDS = 'enve envc envs envw bbenve bbenvc bbenvs bbenvw cov rot hyd hb dhb hbg sheet'.split()
UpdateBase = collections.namedtuple('UpdateBase', FIELDS)


class Update(UpdateBase):
    def _do_binary(self, other, op):
        try:
            len(other)
            is_seq = True
        except TypeError:
            is_seq = False
        if is_seq:
            assert len(self) == len(other)
            ret = [None if a is None or b is None else op(a, b) for a, b in zip(self, other)]
        else:
            ret = [None if a is None else op(a, other) for a in self]
        return Update(*ret)

    def __add__(self, other):     return self._do_binary(other, lambda a, b: a + b)
    def __sub__(self, other):     return self._do_binary(other, lambda a, b: a - b)
    def __mul__(self, other):     return self._do_binary(other, lambda a, b: a * b)
    def __truediv__(self, other): return self._do_binary(other, lambda a, b: a / b)


def hb_split(parameter):
    """hbond.h5 `parameter` -> (hb: entries 0-2 and 4-11, dhb: entry 3, as the port; hbg: the
    residue-class offsets, entries 12 on)."""
    parameter = np.asarray(parameter)
    return parameter[[0, 1, 2] + list(range(4, 12))], parameter[3:4], parameter[12:]


def hb_join(hb, dhb, hbg):
    out = np.zeros(12 + len(hbg))
    out[:3], out[3], out[4:12], out[12:] = hb[:3], dhb[0], hb[3:], hbg
    return out


# ---------------------------------------------------------------------------
# Driver-side: parameters, files, regulariser
# ---------------------------------------------------------------------------

if not is_worker:

    def print_param(param, rama):
        print('hb    %s   dhb %.4f   hbg %s' % (np.array2string(param.hb[:3], precision=4),
                                              param.dhb[0], np.array2string(param.hbg, precision=4)))
        print('rama  %s, library %s' % (rb.describe(rama), os.path.basename(rama['library'])))
        print('sheet mean %.4f' % np.mean(param.sheet))
        print('bb env scale %.4f  center %.4f  sharpness %.4f  hbond_weight %.4f'
              % (param.bbenve, param.bbenvc, param.bbenvs, param.bbenvw))
        print('env   scale center sharpness weight')
        env = dict(zip(resnames, np.vstack([param.enve, param.envc, param.envs,
                                            param.envw[:20]]).T))
        for r in hydrophobicity_order:
            print('   ', r, env[r])

    def d_obj(lparam, rot_coupling, cov_coupling, hyd_coupling, reg_scale):
        """The gradient in the latent vector of the port's Theano objective: the couplings summed
        against the pair, coverage and hydrophobe tables, plus, over each table's spline energies
        E on its grid (rp.quadspline_energy), the regulariser
            0.5 (nu + 1) log(1 + t^2 / (nu s^2)) / reg_scale + (E + 6)^2 where E < -6,
        a student-t (s = 200, nu = 3) on t = E - 5 / (1 + exp((r - r0) / 0.2)), the departure
        from an expected profile with r0 = 2 for the pair and coverage tables and 1 for the
        hydrophobe, and a lower bound at -6."""
        nu, s = 3., 200.
        rot_p, cov_p, hyd_p, hydpl_p, rotpos_p = rp.unpack_params(lparam)

        def d_regulariser(p, n_knot, dr, r0):
            n_knots = (rp.n_knot_angular, rp.n_knot_angular, n_knot, n_knot)
            e = rp.quadspline_energy(p, n_knots)
            r = np.arange(1, n_knot - 1) * dr
            t = e - (5. / (1. + np.exp((r - r0) / 0.2)))[:, None, None]
            d_e = (nu + 1.) * t / (nu * s ** 2 + t ** 2) / reg_scale + np.where(e < -6., 2. * (e + 6.), 0.)
            return rp.quadspline_energy_vjp(p, n_knots, d_e)

        return rp.unpack_params_vjp(lparam,
                                    rot_coupling + d_regulariser(rot_p, rp.n_knot_sc, rp.sc_dr, 2.),
                                    cov_coupling + d_regulariser(cov_p, rp.n_knot_hb, rp.hb_dr, 2.),
                                    hyd_coupling + d_regulariser(hyd_p, rp.n_knot_hb, rp.hb_dr, 1.),
                                    np.zeros_like(hydpl_p), np.zeros_like(rotpos_p))

    def get_init_param(init_dir, rama_library):
        files = dict(
            env   = os.path.join(init_dir, 'environment.h5'),
            bbenv = os.path.join(init_dir, 'bb_env.dat'),
            rot   = os.path.join(init_dir, 'sidechain.h5'),
            hb    = os.path.join(init_dir, 'hbond.h5'),
            sheet = os.path.join(init_dir, 'sheet'),
            rama  = rama_library,
        )
        with tb.open_file(files['rot']) as t:
            rotp, covp, hydp = (t.root.pair_interaction[:], t.root.coverage_interaction[:],
                                t.root.hydrophobe_interaction[:])
            hydplp, rotposp = t.root.hydrophobe_placement[:], t.root.rotamer_center_fixed[:]
        with tb.open_file(files['env']) as t:
            enve, envc, envs, envw = (t.root.scale[:], t.root.center[:], t.root.sharpness[:],
                                      t.root.weights[:])
        bbe, bbc, bbs, bbw = np.loadtxt(files['bbenv'])
        with tb.open_file(files['hb']) as t:
            hb, dhb, hbg = hb_split(t.root.parameter[:])

        param = Update(*([None] * len(FIELDS)))._replace(
            enve=enve, envc=envc, envs=envs, envw=envw,
            bbenve=bbe, bbenvc=bbc, bbenvs=bbs, bbenvw=bbw,
            rot=rp.pack_param(rotp, covp, hydp, hydplp, rotposp),
            hb=hb, dhb=dhb, hbg=hbg, sheet=np.loadtxt(files['sheet']))
        return param, files

    def expand_param(params, orig, new, rama):
        """Write the trained parameters to the files a worker (or a deployment) reads; the rama
        library only where asked (it is 35 MB): once per round for the workers and by an
        extraction, never for the per-step record, since the offsets are in every checkpoint."""
        rotp, covp, hydp, hydplp, rotposp = rp.unpack_params(params.rot)
        shutil.copyfile(orig['rot'], new['rot'])
        with tb.open_file(new['rot'], 'a') as t:
            t.root.pair_interaction[:] = rotp
            t.root.coverage_interaction[:] = covp
            t.root.hydrophobe_interaction[:] = hydp
            t.root.hydrophobe_placement[:] = hydplp
            t.root.rotamer_center_fixed[:] = rotposp

        shutil.copyfile(orig['env'], new['env'])
        with tb.open_file(new['env'], 'a') as t:
            t.root.scale[:] = params.enve
            t.root.center[:] = params.envc
            t.root.sharpness[:] = params.envs
            t.root.weights[:] = params.envw

        np.savetxt(new['bbenv'], [params.bbenve, params.bbenvc, params.bbenvs, params.bbenvw])

        shutil.copyfile(orig['hb'], new['hb'])
        with tb.open_file(new['hb'], 'a') as t:
            t.root.parameter[:] = hb_join(params.hb, params.dhb, params.hbg)

        np.savetxt(new['sheet'], params.sheet)
        if 'rama' in new:
            rb.write_library(rama, orig['rama'], new['rama'])

    def add_prior(d_param, param, prior, steps_per_round):
        """Each prior's gradient for one step, in the contrast's units, T0 (p - p0) / (steps_per_round sigma^2): the
        Gaussian prior counted once per epoch, as the depths' (rama_basin.py HOW THEY ARE UPDATED). Groups without a
        width (sigma None) are unchanged. Prints each prior's share of its group's step."""
        add, share = {}, []
        for f in FIELDS:
            s = getattr(prior['sigma'], f)
            if s is None:
                continue
            g = float(T_free[0]) * (np.asarray(getattr(param, f), dtype=float) - np.asarray(getattr(prior['center'], f), dtype=float)) \
                / (steps_per_round * np.asarray(s, dtype=float) ** 2)
            d = np.asarray(getattr(d_param, f), dtype=float)
            add[f] = d + g
            share.append('%s %.3g/%.3g' % (f, np.linalg.norm(g), np.linalg.norm(d)))
        if share:
            print('prior term / data term norms: ' + ', '.join(share))
        return d_param._replace(**add)

    def backprop_deriv(param, deriv, reg_scale):
        return deriv._replace(
            rot=d_obj(param.rot, deriv.rot, deriv.cov, deriv.hyd, reg_scale),
            cov=0., hyd=0.)

    def finish_round(state):
        """End of an epoch: move the depth offsets once, log the round, write the next library."""
        rama = state['rama']
        step, summary = rb.update(rama, rama['acc_train'], rama['acc_held'])
        rama['history'].append(dict(summary, **rb.offset_summary(rama), round=rama['round']))
        rama['library'] = os.path.join(state['base_dir'], 'rama_round_%02i.dat' % rama['round'])
        rb.write_library(rama, state['init_param_files']['rama'], rama['library'])
        np.save(os.path.join(state['base_dir'], 'rama_offsets_round_%02i.npy' % rama['round']),
                rama['offset'])
        rama['acc_train'], rama['acc_held'] = rb.empty_accumulator(rama), rb.empty_accumulator(rama)
        with open(os.path.join(state['base_dir'], 'rama_rounds.txt'), 'a') as f:
            f.write(rb.round_line(rama['history'][-1]))


# ---------------------------------------------------------------------------
# Minibatch
# ---------------------------------------------------------------------------

def step_files(param, init_files, direc, rama):
    """The files every worker of a step reads, the SARW's included: this round's library and every
    other file written for this step from param."""
    files = dict((k, os.path.join(direc, 'nesterov_temp__' + os.path.basename(v)))
                 for k, v in init_files.items() if k != 'rama')
    files['rama'] = rama['library']
    expand_param(param, init_files, files, rama)
    return files


def gpu_memory_bytes():
    """The device memory groups are packed for: the smallest GPU nvidia-smi reports on the batch node, so a
    heterogeneous job's components must share one GPU type; else CONDIV_GPU_MEMORY_GB."""
    if shutil.which('nvidia-smi'):
        out = sp.run(['nvidia-smi', '--query-gpu=memory.total', '--format=csv,noheader,nounits'],
                     check=True, capture_output=True, text=True).stdout.split()
        return min(float(x) for x in out) * 2 ** 20
    if not resources.gpu_memory_gb > 0:
        raise RuntimeError('no nvidia-smi to report the device memory; set CONDIV_GPU_MEMORY_GB')
    return resources.gpu_memory_gb * 2 ** 30


def group_bytes(group):
    """The device memory of one group's ladders (gpu_bytes_per_site)."""
    n_res = max(t.n_res for _, t in group)
    return gpu_bytes_fixed + gpu_bytes_per_site * (n_free + 1) * len(group) * n_res ** 2


def pack_groups(proteins, n_gpu, memory):
    """proteins in at most n_gpu groups: from the most costly, each to the least loaded group it fits in. Returns the
    groups and their slowest's load, or None if a protein fits no group."""
    groups, load = [[] for _ in range(n_gpu)], np.zeros(n_gpu)
    for nm, t in sorted(proteins, key=lambda x: (-x[1].n_res, x[0])):
        fits = [g for g in range(n_gpu) if group_bytes(groups[g] + [(nm, t)]) <= memory]
        if not fits:
            return None
        g = min(fits, key=lambda g: load[g])
        groups[g].append((nm, t))
        load[g] += t.n_res ** visit_cost_exponent
    return [g for g in groups if g], load.max()


def gpu_groups(minibatch, n_gpu, memory):
    """The minibatch in at most n_gpu groups, one a GPU (pack_groups), so the step's wall, its slowest group, is about
    the minibatch's cost over n_gpu. A group holds whole proteins or crops, not both, since one device process runs one
    schedule (run_visits_gpu): a minibatch of both kinds splits the GPUs between them, the split whose slowest group is
    fastest."""
    kinds = [k for k in ([x for x in minibatch if x[1].crop is None], [x for x in minibatch if x[1].crop is not None])
             if k]
    splits = [(n_gpu,)] if len(kinds) == 1 else [(n, n_gpu - n) for n in range(1, n_gpu)]
    best, best_load = None, np.inf
    for split in splits:
        packed = [pack_groups(k, n, memory) for k, n in zip(kinds, split)]
        if all(packed) and max(p[1] for p in packed) < best_load:
            best, best_load = [g for p in packed for g in p[0]], max(p[1] for p in packed)
    if best is None:
        nm, t = max(minibatch, key=lambda x: (x[1].n_res, x[0]))
        raise RuntimeError('the minibatch fits no %i GPUs of %.1f GB, one kind a group (its largest protein %s, %i '
                           'residues)' % (n_gpu, memory / 2 ** 30, nm, t.n_res))
    return best


def gpu_slots():
    """The srun flags that place a worker on each of this job's GPU tasks, one entry a task. A heterogeneous job (sbatch
    components joined by ' : ') gives every component's tasks, each worker launched into its own component: beagle3
    caps a job at 4 GPUs but counts each component as a job, so one step can use several nodes' GPUs (README.md)."""
    def flags(suffix):
        return ['--gres=gpu:1', '--cpus-per-task=%s' % os.environ['SLURM_CPUS_PER_TASK' + suffix], '--exact']
    if 'SLURM_HET_SIZE' not in os.environ:
        return [flags('')] * int(os.environ['SLURM_NTASKS'])
    return [['--het-group=%i' % k] + flags('_HET_GROUP_%i' % k) for k in range(int(os.environ['SLURM_HET_SIZE']))
            for _ in range(int(os.environ['SLURM_NTASKS_HET_GROUP_%i' % k]))]


def run_workers(worker_path, files, direc, minibatch):
    """The minibatch's visits in direc: on the CPU one worker a protein; on GPUs one worker a group (gpu_groups) and a
    GPU each (gpu_slots). Returns every protein's worker return code, in minibatch order."""
    has_slurm = shutil.which('srun') is not None
    if resources.engine == 'cpu':
        tasks = [('%s' % nm, [(nm, t)]) for nm, t in minibatch]
        place = dict((name, ['--cpus-per-task=%i' % n_threads]) for name, _ in tasks)
    else:
        slots = gpu_slots() if has_slurm else [None] * resources.local_workers
        groups = gpu_groups(minibatch, len(slots), gpu_memory_bytes())
        tasks = [('gpu%02i' % i, g) for i, g in enumerate(groups)]
        place = dict(zip((name for name, _ in tasks), slots))
        with open('%s/gpu_groups.txt' % direc, 'w') as f:
            for name, g in tasks:
                f.write('%s %.1f GB %s\n' % (name, group_bytes(g) / 2 ** 30, ' '.join(nm for nm, _ in g)))
    task_of = dict(tasks)

    def launch(name):
        payload = b64encode(cp.dumps(dict(files=files, proteins=[(nm, t.fasta, t.init_path, t.crop) for nm, t in task_of[name]]))
                            ).decode('ascii')
        args = [sys.executable, worker_path, 'worker', resources.engine, direc, payload]
        if has_slurm:
            # srun's own messages go to <task>.srun, the worker's output to <task>.output_worker
            args = (['srun', '--nodes=1', '--ntasks=1'] + place[name] +
                    ['--output=%s/%s.output_worker' % (direc, name)] + args)
            return sp.Popen(args, close_fds=True, stderr=open('%s/%s.srun' % (direc, name), 'w'))
        return sp.Popen(args, close_fds=True, stdout=open('%s/%s.output_worker' % (direc, name), 'w'),
                        stderr=sp.STDOUT)

    def never_launched(name):
        path = '%s/%s.srun' % (direc, name)
        return has_slurm and os.path.exists(path) and 'Task launch' in open(path).read()

    # Under Slurm every worker of the minibatch starts at once, srun placing each on its own cores (and GPU).
    # Without it the workers share one machine, so at most `local_workers` run at a time.
    # A worker whose srun never started it ('Task launch ... failed', e.g. an expired job
    # credential when 24 steps start at once) has not run, so it is launched again as soon as that
    # is seen, up to twice; a worker that ran and failed is never relaunched.
    queue = [name for name, _ in tasks[::-1]]
    limit = len(queue) if has_slurm else resources.local_workers
    jobs, tries, rc = collections.OrderedDict(), dict(), dict()
    while len(rc) < len(tasks):
        while queue and len(jobs) - len(rc) < limit:
            name = queue.pop(0)
            jobs[name], tries[name] = launch(name), 1
        for name, j in list(jobs.items()):
            if name in rc or j.poll() is None:
                continue
            if j.returncode != 0 and never_launched(name) and tries[name] < 3:
                print('%s never started (srun launch failed), relaunching' % name)
                sys.stdout.flush()
                tries[name] += 1
                jobs[name] = launch(name)
            else:
                rc[name] = j.returncode
        time.sleep(5.)
    task_rc = dict((nm, rc[name]) for name, g in tasks for nm, _ in g)
    return collections.OrderedDict((nm, task_rc[nm]) for nm, _ in minibatch)


def relax_minibatch(worker_path, param, init_files, direc, minibatch, rama):
    """The relaxation visit of one minibatch: every protein's worker runs with param and nothing is
    updated; a failed worker fails the visit."""
    os.makedirs(direc, exist_ok=True)
    print(direc)
    rc = run_workers(worker_path, step_files(param, init_files, direc, rama), direc, minibatch)
    failed = [nm for nm in rc if rc[nm] != 0]
    if failed:
        raise RuntimeError('%i of %i workers failed: %s' % (len(failed), len(rc), ' '.join(failed)))


def run_minibatch(worker_path, param, init_files, direc, minibatch, solver, reg_scale, rama, prior):
    os.makedirs(direc, exist_ok=True)
    print(direc)
    targets = dict(minibatch)
    rc = run_workers(worker_path, step_files(param, init_files, direc, rama), direc, minibatch)

    rmsd, change, no_dse, failed = dict(), [], [], []
    step_train, step_held = rb.empty_accumulator(rama), rb.empty_accumulator(rama)
    for nm in rc:
        if rc[nm] != 0:
            print(nm, 'WORKER_FAIL')
            failed.append(nm)
            continue
        with open('%s/%s.divergence.pkl' % (direc, nm), 'rb') as f:
            div = cp.load(f)
        rmsd[nm] = (div['rmsd_restrain'], div['rmsd'])
        change.append(div['contrast'])
        t = targets[nm]
        seq = uc.read_fasta(open(t.fasta))[0]
        acc = step_held if nm in rama['heldout'] else step_train
        rb.accumulate_nse(acc, rama, seq, moving_residues(t.n_res, t.crop), div['depth_nse_gap'], div['depth_nse_cov'])
        if div['has_dse']:
            rb.accumulate_dse(acc, rama, seq, div['depth_dse_gap'], div['depth_dse_cov'], div['dse_weight'])
        elif t.crop is None:
            no_dse.append(nm)
    # A step from part of the minibatch is a different objective, so it is never taken: the step
    # fails and the chain's successor repeats it from the last checkpoint.
    if failed:
        raise RuntimeError('%i of %i workers failed: %s' % (len(failed), len(rc), ' '.join(failed)))

    # The depths move once per round; each step adds to the round's accumulators and keeps its own
    # gradient for the record.
    for acc, add in ((rama['acc_train'], step_train), (rama['acc_held'], step_held)):
        rb.merge(acc, add)
    np.savez(os.path.join(direc, 'rama_step.npz'), **rb.step_record(rama, step_train, step_held))

    d_param = add_prior(backprop_deriv(
        param, Update(*[None if x[0] is None else np.sum(x, axis=0) for x in zip(*change)]),
        reg_scale), param, prior, rama['steps_per_round'])

    with open('%s/rmsd.pkl' % direc, 'wb') as f:
        cp.dump(rmsd, f, -1)
    print('\nMedian RMSD %.2f %.2f' % tuple(np.median(np.array(list(rmsd.values())), axis=0)))
    n_crop = sum(targets[nm].crop is not None for nm in rc)
    print('DSE target from %i of %i proteins%s%s' % (len(change) - n_crop - len(no_dse), len(change) - n_crop,
          (' trained whole (%i crops, NSE only)' % n_crop) if n_crop else '',
          ('; no unfolded ensemble: ' + ' '.join(no_dse)) if no_dse else ''))

    new_files = dict((k, os.path.join(direc, os.path.basename(v)))
                     for k, v in init_files.items() if k != 'rama')
    new_param = param + solver.update_step(d_param)
    expand_param(new_param, init_files, new_files, rama)
    solver.log_state(direc)
    print()
    print_param(new_param, rama)
    return new_param


# ---------------------------------------------------------------------------
# Worker: one protein, one step
# ---------------------------------------------------------------------------

def zero_for_sarw(config, scale):
    """The SI's SARW, "without H-bonds, side chain and solvation terms", as upside_config's
    apply_param_scale(hb, env, rot) scales them: H-bond energies (with any residue-class offsets),
    side-chain and backbone burial and rotamer pair energies scaled by `scale`, leaving backbone
    geometry and rama."""
    with tb.open_file(config, 'a') as t:
        p = t.root.input.potential
        p.hbond_energy.parameters[:4] *= scale
        p.hbond_energy.parameters[12:] *= scale
        p.sigmoid_coupling_environment.scale[:] *= scale
        p.bb_sigmoid_coupling_environment._v_attrs.scale *= scale
        p.hbond_coverage.interaction_param[:] *= scale
        p.hbond_coverage_hydrophobe.interaction_param[:] *= scale
        p.rotamer.pair_interaction.interaction_param[:] *= scale


def add_native_basin_restraint(config, native, strength, moving):
    """The native-basin wall as the 44-domain panel defines a formed contact: a one-sided wall at basin_formed_ratio *
    d0 on every native C-alpha contact (sequence separation at least basin_min_separation, native length d0 under
    basin_contact_cutoff) that touches a moving residue (every contact of a protein trained whole), zero inside and
    `strength` outside, the engine's WallSpring on a Distance3D node. The
    restrained replica has native_restraint_strength, so inside the basin it samples the free Hamiltonian; the free
    replicas carry the same nodes at strength 0, an energy and force of exactly zero, so that every replica of the
    exchanging ladder has one potential graph, which the device engine needs."""
    ca = native[1::3]
    d = np.linalg.norm(ca[:, None] - ca[None], axis=-1)
    i, j = np.triu_indices(len(ca), basin_min_separation)
    keep = (d[i, j] < basin_contact_cutoff) & (moving[i] | moving[j])
    i, j, d0 = i[keep], j[keep], d[i, j][keep]
    n = len(d0)
    with tb.open_file(config, 'a') as t:
        dist = un.DistanceCoord(t, 'native_basin', 'pos', 'pos',
                                np.column_stack([3 * i + 1, 3 * j + 1]).astype('i4'))
        un.WallSpringPotential(t, 'native_basin', dist, 0, np.arange(n, dtype='i4'),
                               (basin_formed_ratio * d0).astype('f4'),
                               np.full(n, strength, dtype='f4'), np.ones(n, dtype='i4'))


def fix_context(config, moving):
    """A crop's frozen context: the N, CA and C of every residue outside its window in /input/fix_rigid/atom_indices,
    which the engine holds at their input positions."""
    with tb.open_file(config, 'a') as t:
        t.create_array(t.create_group(t.root.input, 'fix_rigid'), 'atom_indices',
                       np.flatnonzero(np.repeat(~moving, 3)).astype('i4'))


def read_output(config, start):
    with tb.open_file(config) as t:
        return t.root.output.pos[start:, 0]


def previous_visit(direc):
    """The step directory of the protein's previous visit: the minibatches are fixed and walked in
    order, so it is one epoch earlier at the same minibatch, and epoch 0's is the relaxation visit
    (relax_minibatch_MM); None for the relaxation visit, which starts at the native."""
    base, name = os.path.split(direc)
    if name.startswith('relax_'):
        return None
    _, epoch, _, i_mb = name.split('_')
    if int(epoch) == 0:
        prev = os.path.join(base, 'relax_minibatch_%02i' % int(i_mb))
        if not os.path.isfile(os.path.join(prev, 'relaxed')):
            raise RuntimeError('%s: epoch 0 needs the relaxation visit %s (ConDiv.py relax)' % (direc, prev))
        return prev
    return os.path.join(base, 'epoch_%02i_minibatch_%02i' % (int(epoch) - 1, int(i_mb)))


def rot_alpha_at(epoch):
    """The side-chain learning rate of an epoch, from rot_alpha_schedule."""
    if not 0 <= epoch < len(rot_alpha_schedule):
        raise ValueError('epoch %i is outside the side-chain rate schedule, epochs 0-%i'
                         % (epoch, len(rot_alpha_schedule) - 1))
    return rot_alpha_schedule[epoch]


def dse_weight_at(direc):
    """The DSE weight lambda of the step directory's epoch, from dse_schedule; the relaxation visit
    computes its contrast as epoch 0 does (nothing is updated from it)."""
    name = os.path.basename(direc)
    epoch = 0 if name.startswith('relax_') else int(name.split('_')[1])
    k = epoch - dse_first_epoch
    if not 0 <= k < len(dse_schedule):
        raise ValueError('%s: epoch %i is outside the DSE schedule, epochs %i-%i'
                         % (direc, epoch, dse_first_epoch, dse_first_epoch + len(dse_schedule) - 1))
    return dse_schedule[k]


def sarw_temperature(prev, code):
    """The SARW replica's temperature: the geometric mean of the two free rungs that bracketed the
    mean-Rg midpoint at the protein's previous visit (its Tm estimate there), so that this visit's
    reweighting to its own bracket is short; the hottest rung when the previous visit has no
    unfolded ensemble or there is none (epoch 0)."""
    if prev is None:
        return T_free[-1]
    with open(os.path.join(prev, code + '.divergence.pkl'), 'rb') as f:
        mRg = cp.load(f)['mean_rg']
    if not mRg[-1] > mRg[0]:
        return T_free[-1]
    k = np.where(mRg < 0.5 * (mRg[0] + mRg[-1]))[0][-1]
    return float(np.sqrt(T_free[k] * T_free[k + 1]))


def sarw_weights(E, T_sarw, T_rungs, n_rungs):
    """Frame weights, summing to one, that take SARW frames sampled at T_sarw with energies E (the
    SARW Hamiltonian) to the mixture of the rungs T_rungs in the proportions n_rungs: each rung's
    exact reweighting exp(E (1/T_sarw - 1/T_r)), normalised, then mixed."""
    w = np.zeros(len(E))
    for T_r, n_r in zip(T_rungs, n_rungs):
        logw = E * (1. / T_sarw - 1. / T_r)
        wr = np.exp(logw - logw.max())
        w += (n_r / np.sum(n_rungs)) * wr / wr.sum()
    return w


def set_initial_pos(config, pos):
    with tb.open_file(config, 'a') as t:
        t.root.input.pos[:, :, 0] = pos


def ca(pos):
    return pos[..., 1::3, :]


def radius_of_gyration(pos):
    x = ca(pos)
    return np.sqrt(((x - x.mean(axis=-2, keepdims=True)) ** 2).sum(-1).mean(-1))


def compute_divergence(args):
    """Per-frame dV/da for every trained parameter, under the free (unrestrained) Hamiltonian.

    Returns an Update of per-frame arrays and every residue's (phi,psi) per frame, from which the
    per-residue basin populations are formed after frame weighting.
    """
    config_base, traj, sheet_fd, start = args
    pos = read_output(traj, start)
    with tb.open_file(config_base) as t:
        p = t.root.input.potential
        seq = [s.decode() if isinstance(s, bytes) else s for s in t.root.input.sequence[:]]
        sheet_restype = [r.decode() if isinstance(r, bytes) else r
                         for r in p.rama_map_pot._v_attrs.restype]
        eps = p.rama_map_pot._v_attrs.sheet_eps
        present = sorted(set('PRO' if s == 'CPR' else s for s in seq))
        more = {r: p.rama_map_pot['more_sheet_rama_pot_' + r][:] for r in present}
        less = {r: p.rama_map_pot['less_sheet_rama_pot_' + r][:] for r in present}
        hb_n = p.hbond_energy.parameters.shape
        rot_s = p.rotamer.pair_interaction.interaction_param.shape
        cov_s = p.hbond_coverage.interaction_param.shape
        hyd_s = p.hbond_coverage_hydrophobe.interaction_param.shape
        n_env = sum(p.sigmoid_coupling_environment[k].shape[0]
                    for k in ('scale', 'center', 'sharpness', 'weights'))
        n_type = p.sigmoid_coupling_environment.scale.shape[0]

    engine = ue.Upside(config_base)
    c = Update(*[[] for _ in FIELDS])
    rama_coord = []
    for x in pos:
        engine.energy(x)
        c.rot.append(engine.get_param_deriv(rot_s, 'rotamer'))
        c.cov.append(engine.get_param_deriv(cov_s, 'hbond_coverage'))
        c.hyd.append(engine.get_param_deriv(hyd_s, 'hbond_coverage_hydrophobe'))
        env = engine.get_param_deriv((n_env,), 'sigmoid_coupling_environment').ravel()
        c.enve.append(env[:n_type])
        c.envc.append(env[n_type:2 * n_type])
        c.envs.append(env[2 * n_type:3 * n_type])
        bb = engine.get_param_deriv((4 + n_type,), 'bb_sigmoid_coupling_environment').ravel()
        for k, f in enumerate((c.bbenve, c.bbenvc, c.bbenvs, c.bbenvw)):
            f.append(bb[k])
        # every slot of the shared weights reports the derivative of its column's weight, and the
        # backbone term reads that same weight
        c.envw.append(env[3 * n_type:] + np.tile(bb[4:], n_type))
        hb, dhb, hbg = hb_split(engine.get_param_deriv(hb_n, 'hbond_energy').ravel())
        c.hb.append(hb)
        c.dhb.append(dhb)
        c.hbg.append(hbg)
        c.sheet.append(np.zeros(len(sheet_restype)))
        rama_coord.append(engine.get_output('rama_coord'))

    if sheet_fd:
        # Central difference on each present residue type's sheet mixing energy, as the port.
        for r in present:
            rid = sheet_restype.index(r)
            for arr, sign in ((more[r], +1.), (less[r], -1.)):
                engine.set_param(arr, 'rama_map_pot')
                for i, x in enumerate(pos):
                    engine.energy(x)
                    c.sheet[i][rid] += sign * engine.get_output('rama_map_pot')[0, 0] / (2. * eps)
    return Update(*[np.array(x) for x in c]), np.array(rama_coord)


def build_visit(code, direc, fasta, init_path, crop, files):
    """A protein's configs in direc: restrained native at T0, 12 free replicas and, for a protein trained whole, the
    SARW at the previous visit's Tm estimate; every system the step's own force field, the SARW's with the SI's terms
    zeroed, and the free replicas continuing from their final frames of the previous visit. A crop's 13 configs hold
    its frozen context (fix_context)."""
    init = cp.load(open(init_path, 'rb'), encoding='latin1') if init_path.endswith('.pkl') \
        else np.load(init_path)
    init = init[:, :, 0] if init.ndim == 3 else init
    moving = moving_residues(len(init) // 3, crop)
    init_npy = os.path.join(direc, code + '.initial.npy')
    np.save(init_npy, init)

    kwargs = dict(
        environment_potential=files['env'], environment_potential_type=1,
        bb_environment_potential=files['bbenv'],
        rotamer_interaction=files['rot'], rotamer_placement=files['rot'],
        dynamic_rotamer_1body=True,
        hbond_energy=files['hb'],
        rama_sheet_mix_energy=files['sheet'], rama_param_deriv=True,
        rama_library=files['rama'],
        reference_state_rama=os.path.join(os.environ['UPSIDE_HOME'], 'parameters', 'common',
                                          'rama_reference.pkl'),
        initial_structure=init_npy,
    )
    prev = previous_visit(direc)
    T = np.concatenate([T_free[:1], T_free] + ([[sarw_temperature(prev, code)]] if crop is None else []))
    config_base = os.path.abspath('%s/%s.base.up' % (direc, code))
    configs = [config_base.replace('.base.up', '.run.%i.up' % i) for i in range(len(T))]
    ru.upside_config(fasta, config_base, **kwargs)
    for c_ in configs:
        shutil.copyfile(config_base, c_)
    for i, c_ in enumerate(configs[:n_free + 1]):
        add_native_basin_restraint(c_, init, native_restraint_strength if i == 0 else 0., moving)
    if crop is None:
        zero_for_sarw(configs[-1], sarw_scale)
    else:
        for c_ in configs:
            fix_context(c_, moving)
    if prev is not None:
        last = np.load(os.path.join(prev, code + '.free_final.npy'))
        if last.shape != (n_free,) + init.shape:
            raise ValueError('%s: %s holds %s, not %i free frames of %s'
                             % (code, prev, last.shape, n_free, init.shape))
        for c_, x in zip(configs[1:n_free + 1], last):
            set_initial_pos(c_, x)
    return dict(code=code, direc=direc, fasta=fasta, files=files, init=init, init_npy=init_npy, crop=crop,
                moving=moving, config_base=config_base, configs=configs, T=T)


def ladder_swap_sets(n_ladder):
    """The two alternating swap sets of one ladder of the restrained and free replicas (swap_table2d), for n_ladder
    ladders side by side in one process: ladder k holds systems k (n_free + 1) to (k + 1) (n_free + 1) - 1, and no
    pair crosses ladders."""
    size = n_free + 1
    sets = []
    for s in ru.swap_table2d(size, 1):
        pairs = [tuple(int(x) for x in p.split('-')) for p in s.split(',')]
        sets.append(','.join('%i-%i' % (a + k * size, b + k * size) for k in range(n_ladder) for a, b in pairs))
    return sets


# The port's schedule (start at 5% of T, relax, anneal up to T between t = 96 and 400, then sample at T) at Upside's
# time step 0.009, with pivot moves; a crop's without them and without re-centering, which the engine refuses with
# fixed atoms.
visit_schedule = dict(mc_interval=5., time_step=0.009, anneal_factor=20., anneal_start=96., anneal_end=400.)
crop_schedule = dict(visit_schedule, mc_interval=None, disable_recentering=True)


def schedule(visit):
    return visit_schedule if visit['crop'] is None else crop_schedule


def run_visit_cpu(visit):
    """One protein's systems in one CPU process, a core each: swaps among the restrained and free replicas, the SARW
    apart."""
    j = ru.run_upside('', visit['configs'], sim_time, frame_interval, n_threads=len(visit['configs']),
                      temperature=visit['T'] * 0.05, swap_sets=ladder_swap_sets(1), replica_interval=5.,
                      **schedule(visit))
    if j.job.wait() != 0:
        raise RuntimeError('RUN_FAIL')


def run_visits_gpu(visits, cores):
    """A group's visits on this task's GPU: one device process for every protein's ladder of restrained and free
    replicas, side by side (ladder_swap_sets), and for whole proteins one CPU process beside it for their SARW
    replicas, which are in no swap set and whose zeroed tables cannot share a device batch with the full force field's.
    Both run the CPU process's schedule, a crop group's crop_schedule; the engine logs are the group's first protein's
    .run.0.up.output and, for whole proteins, .run.13.up.output."""
    whole = set(v['crop'] is None for v in visits)
    if len(whole) != 1:
        raise ValueError('a GPU group holds whole proteins or crops, not both (gpu_groups)')
    whole = whole.pop()
    ladders = [c_ for v in visits for c_ in v['configs'][:n_free + 1]]
    T = np.concatenate([v['T'][:n_free + 1] for v in visits])
    device = ru.run_upside('', ladders, sim_time, frame_interval, n_threads=max(1, cores - whole * len(visits)),
                           temperature=T * 0.05, swap_sets=ladder_swap_sets(len(visits)), replica_interval=5.,
                           extra_args=['--gpu'], **schedule(visits[0]))
    if not whole:
        if device.job.wait() != 0:
            raise RuntimeError('RUN_FAIL: device process %i' % device.job.returncode)
        return
    sarw = ru.run_upside('', [v['configs'][-1] for v in visits], sim_time, frame_interval, n_threads=len(visits),
                         temperature=np.array([v['T'][-1] for v in visits]) * 0.05, **visit_schedule)
    rc = device.job.wait(), sarw.job.wait()
    if rc != (0, 0):
        raise RuntimeError('RUN_FAIL: device process %i, SARW process %i' % rc)


def analyse_visit(visit, tstart):
    """A visit's targets from its trajectories: the free replicas' final frames for the next visit, then the NSE and
    DSE contrasts and the depth moments in direc/<code>.divergence.pkl; the configs are deleted. A crop's RMSD, Rg,
    depth rows and basin populations are its window's, and it has no DSE (CROPS above)."""
    code, direc, fasta, files = visit['code'], visit['direc'], visit['fasta'], visit['files']
    init, config_base, configs, T = visit['init'], visit['config_base'], visit['configs'], visit['T']
    moving, whole = visit['moving'], visit['crop'] is None
    # the window's residues and atoms; a whole protein's arrays are read as they are, since a boolean index over the
    # residues changes the memory order and so the float32 sums
    res = slice(None) if whole else moving
    atoms = slice(None) if whole else np.repeat(moving, 3)
    dse_weight = dse_weight_at(direc)
    n_frame = int(sim_time / frame_interval)
    start = int(equil_fraction * n_frame)

    trajs = [read_output(c_, start) for c_ in configs]
    np.save(os.path.join(direc, code + '.free_final.npy'), np.array([x[-1] for x in trajs[1:n_free + 1]]))
    rg = [radius_of_gyration(x[:, atoms]) for x in trajs]
    if whole:
        rmsd = [ru.traj_rmsd(ca(x)[:, rmsd_k:-rmsd_k], ca(init)[rmsd_k:-rmsd_k]) for x in trajs[:2]]
    else:
        rmsd = [np.sqrt(((ca(x)[:, moving] - ca(init)[moving]) ** 2).sum(-1).mean(-1)) for x in trajs[:2]]

    # Tm estimate: the pair of free replicas bracketing the midpoint of the mean-Rg ladder.
    mRg = np.array([r.mean() for r in rg[1:n_free + 1]])
    has_dse = whole and mRg[-1] > mRg[0]
    if has_dse:
        mid_Rg = 0.5 * (mRg[0] + mRg[-1])
        left_Rg = 0.67 * mRg[0] + 0.33 * mRg[-1]
        rid_left = np.where(mRg < mid_Rg)[0][-1] + 1          # config index
        rid_right = rid_left + 1
        sel = [np.where(rg[r] > left_Rg)[0] for r in (rid_left, rid_right)]
        has_dse = sum(len(s) for s in sel) > 0

    jobs = [(configs[1], configs[i], True, start) for i in range(4)]
    if has_dse:
        jobs += [(configs[1], configs[r], False, start) for r in (rid_left, rid_right)]
        jobs += [(configs[1], configs[-1], False, start)]
    with Pool(processes=len(jobs)) as pool:
        div, coords = zip(*pool.map(compute_divergence, jobs))
    coords = [x[:, res] for x in coords]

    # NSE free ensemble: replicas 1-3 each reweighted to T0 exactly, then mixed 0.6/0.3/0.1.
    engine = ue.Upside(configs[1])
    w = []
    for k, i in enumerate((1, 2, 3)):
        E = np.array([engine.energy(x) for x in trajs[i]])
        logw = E * (1. / T[i] - 1. / T[0])
        wi = np.exp(logw - logw.max())
        w.append(nse_mix[k] * wi / wi.sum())
    w = np.concatenate(w)

    # Ensembles as (per-frame arrays, frame weights summing to one), per field.
    def mean(d):
        return [x.mean(axis=0) for x in d]

    native = mean(div[0])
    free = [np.tensordot(w, np.concatenate([div[i][f] for i in (1, 2, 3)]), axes=1)
            for f in range(len(FIELDS))]
    contrast = [a - b for a, b in zip(native, free)]
    dse_rows = None
    if has_dse:
        # The SARW frames reweighted from their own temperature to each unfolded rung's, mixed in
        # the unfolded frames' proportions, so the DSE's two ensembles are at one temperature.
        engine_sarw = ue.Upside(configs[-1])
        E_s = np.array([engine_sarw.energy(x) for x in trajs[-1]])
        # the zeroed terms' energy on the SARW frames: the free Hamiltonian's minus the SARW's, the two
        # configs differing only in those terms and the free config's zero-strength wall
        V_o = np.array([engine.energy(x) for x in trajs[-1]]) - E_s
        n_sel = np.array([len(s) for s in sel], dtype=float)
        w_sarw = sarw_weights(E_s, T[-1], (T[rid_left], T[rid_right]), n_sel)
        unf = [np.concatenate([div[4][f][sel[0]], div[5][f][sel[1]]]).mean(axis=0)
               for f in range(len(FIELDS))]
        sarw = [np.tensordot(w_sarw, div[6][f], axes=1) for f in range(len(FIELDS))]
        # recorded, not applied: the Adam-trained groups take the NSE alone
        dse_rows = [s - u for s, u in zip(sarw, unf)]

    # The depth derivative's moments the update reads: D from the round's library (every replica
    # but the SARW reads it, and every <dV/da> is under the free Hamiltonian) and the step's sheet
    # energies, at every frame; the basin populations beside them, for the record.
    seq = uc.read_fasta(open(fasta))[0]
    coef = rb.spline_coefficients(rb.derivative_grids(files['rama'], np.loadtxt(files['sheet']), seq))[res]
    m_native = rb.feature_moments(rb.residue_features(coef, coords[0]))
    m_free = rb.feature_moments(rb.residue_features(coef, np.concatenate(coords[1:4])), w)
    nse_gap, nse_cov = rb.nse_rows(m_free, m_native)
    divergence = dict(
        contrast=Update(*contrast), dse_rows=None if dse_rows is None else Update(*dse_rows),
        depth_nse_gap=nse_gap, depth_nse_cov=nse_cov.astype(np.float32),
        rama_native=rb.residue_populations(coords[0]),
        rama_free=rb.residue_populations(np.concatenate(coords[1:4]), w),
        rmsd_restrain=rmsd[0].mean(), rmsd=rmsd[1].mean(),
        has_dse=bool(has_dse), dse_weight=dse_weight, mean_rg=mRg, sarw_T=float(T[-1]),
        walltime=time.time() - tstart)
    if has_dse:
        unfolded = np.concatenate([coords[4][sel[0]], coords[5][sel[1]]])
        F_s = rb.residue_features(coef, coords[6])
        dse_gap, dse_cov = rb.dse_rows(rb.feature_moments(rb.residue_features(coef, unfolded)),
                                       rb.feature_moments(F_s, w_sarw))
        T_u = (T[rid_left], T[rid_right])
        dse_ref = rb.reference_response(F_s, V_o, [sarw_weights(E_s, T[-1], (t,), (1.,)) for t in T_u],
                                        T_u, n_sel)
        divergence.update(
            depth_dse_gap=dse_gap + dse_ref, depth_dse_contrast=dse_gap, depth_dse_reference=dse_ref,
            sarw_v_other=(float(np.tensordot(w_sarw, V_o, axes=1)), float(V_o.std())),
            depth_dse_cov=dse_cov.astype(np.float32),
            rama_unfolded=rb.residue_populations(unfolded),
            rama_sarw=rb.residue_populations(coords[6], w_sarw),
            unfolded_T=(float(T[rid_left]), float(T[rid_right])), unfolded_n=tuple(n_sel),
            sarw_ess=float(1. / (w_sarw ** 2).sum()))

    for fn in [config_base] + configs + [visit['init_npy']]:
        os.remove(fn)
    with open('%s/%s.divergence.pkl' % (direc, code), 'wb') as f:
        cp.dump(divergence, f, -1)

def main_worker():
    """One task's visits: worker <engine> <direc> <payload>, the payload the step's files and the task's proteins as
    (code, fasta, init_path, crop); one protein on the CPU, a group on a GPU."""
    tstart = time.time()
    engine, direc = sys.argv[2:4]
    payload = cp.loads(b64decode(sys.argv[4].encode('ascii')))
    visits = [build_visit(code, direc, fasta, init_path, crop, payload['files'])
              for code, fasta, init_path, crop in payload['proteins']]
    if engine == 'cpu':
        if len(visits) != 1:
            raise ValueError('a CPU worker runs one protein, not %i' % len(visits))
        run_visit_cpu(visits[0])
    else:
        run_visits_gpu(visits, int(os.environ.get('SLURM_CPUS_PER_TASK', os.cpu_count())))
    for v in visits:
        analyse_visit(v, tstart)


# ---------------------------------------------------------------------------
# Main loop and initialisation
# ---------------------------------------------------------------------------

def prune(direc):
    """What no later step reads, removed once the step in direc has written its checkpoint: the previous step's
    checkpoint.pkl unless it ended an epoch (that step's averaged/ holds the epoch's force field), and the free
    replicas' final frames and the engine logs of this minibatch's previous visit, which this step has replaced. The
    divergence files (sarw_temperature and set_priors.py read them), rmsd.pkl, rama_step.npz, the solver logs, the
    parameter files and averaged/ stay."""
    base, name = os.path.split(direc)
    _, epoch, _, i_mb = name.split('_')
    epoch, i_mb = int(epoch), int(i_mb)
    if i_mb > 0:
        ck = os.path.join(base, 'epoch_%02i_minibatch_%02i' % (epoch, i_mb - 1), 'checkpoint.pkl')
        if os.path.exists(ck):
            os.remove(ck)
    prev = previous_visit(direc)
    for fn in os.listdir(prev):
        if fn.endswith('.free_final.npy') or fn.endswith('.up.output'):
            os.remove(os.path.join(prev, fn))


def main_loop(state_bytes, max_iter):
    """Up to max_iter steps from the checkpoint, each written as it ends, then pruned (prune). With a deadline
    (CONDIV_DEADLINE) no step starts unless 1.5 times this run's longest step still fits before it, so a link ends on
    time, not on a count."""
    longest = 0.
    for _ in range(max_iter):
        if resources.deadline and time.time() + 1.5 * longest > resources.deadline:
            print('stopping on time: %.0f s to the deadline, the longest step %.0f s' %
                  (resources.deadline - time.time(), longest))
            break
        state = cp.loads(state_bytes)
        print('#########################################')
        print('####      EPOCH %2i MINIBATCH %2i      ####' % (state['epoch'], state['i_mb']))
        print('#########################################\n')
        sys.stdout.flush()
        tstart = time.time()
        state['mb_direc'] = os.path.join(state['base_dir'], 'epoch_%02i_minibatch_%02i'
                                         % (state['epoch'], state['i_mb']))
        if os.path.exists(state['mb_direc']):
            shutil.rmtree(state['mb_direc'])
        state['solver'].alpha = state['solver'].alpha._replace(rot=rot_alpha_at(state['epoch']))
        print('side-chain rate %g this epoch\n' % state['solver'].alpha.rot)
        state['param'] = run_minibatch(state['worker_path'], state['param'],
                                       state['init_param_files'], state['mb_direc'],
                                       state['minibatches'][state['i_mb']], state['solver'],
                                       float(state['n_prot']), state['rama'], state['prior'])
        longest = max(longest, time.time() - tstart)
        print('\n%.0f seconds elapsed this minibatch' % (time.time() - tstart))
        sys.stdout.flush()
        avg = state['avg']
        avg['sum'] = state['param'] if avg['sum'] is None else avg['sum'] + state['param']
        avg['n'] += 1
        state['i_mb'] += 1
        if state['i_mb'] >= len(state['minibatches']):
            state['i_mb'] = 0
            state['epoch'] += 1
            finish_round(state)
            write_average(state)
        state_bytes = cp.dumps(state, -1)
        with open(os.path.join(state['mb_direc'], 'checkpoint.pkl'), 'wb') as f:
            f.write(state_bytes)
        prune(state['mb_direc'])


def write_average(state):
    """The epoch's force field: the mean of the parameters after each of its steps, with the round's
    map just written, in `averaged/` of the epoch's last step directory; the sum starts again."""
    avg = state['avg']
    out = os.path.join(state['mb_direc'], 'averaged')
    os.makedirs(out, exist_ok=True)
    files = dict((k, os.path.join(out, os.path.basename(v))) for k, v in state['init_param_files'].items()
                 if k != 'rama')
    files['rama'] = os.path.join(out, 'rama.dat')
    expand_param(avg['sum'] / float(avg['n']), state['init_param_files'], files, state['rama'])
    print('epoch %i averaged over its %i steps: %s' % (state['epoch'] - 1, avg['n'], out))
    state['avg'] = dict(sum=None, n=0)


def main_relax(state_bytes):
    """The relaxation visit: every minibatch's workers once, with the checkpoint's parameters, into
    relax_minibatch_MM; nothing is updated and the checkpoint is not rewritten. A minibatch whose
    visit completed (its `relaxed` marker) is kept, so the command can run again after a failure."""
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
        tstart = time.time()
        relax_minibatch(state['worker_path'], state['param'], state['init_param_files'], direc, mb, state['rama'])
        open(os.path.join(direc, 'relaxed'), 'w').close()
        print('%.0f seconds elapsed for %s' % (time.time() - tstart, direc))
        sys.stdout.flush()
    print('RELAXED %i minibatches' % len(state['minibatches']))


def main_initialize(init_dir, protein_dir, protein_list, deal_file, base_dir):
    # absolute, so a checkpoint's file paths resolve from any working directory
    init_dir, protein_dir, base_dir = (os.path.abspath(x) for x in (init_dir, protein_dir, base_dir))
    os.makedirs(base_dir, exist_ok=True)
    state = dict(init_dir=init_dir, base_dir=base_dir)
    # the checkpoint carries the exact code that produced it
    state['worker_path'] = os.path.join(base_dir, 'ConDiv.py')
    shutil.copy(__file__, state['worker_path'])
    shutil.copy(os.path.join(_here, 'rama_basin.py'), base_dir)

    rows = [x.split() for x in open(protein_list)]
    assert rows[0][0] == 'prot'
    crops = dict((r[0], None if len(r) == 1 or r[1] == '-' else tuple(int(v) for v in r[1].split('-')))
                 for r in rows[1:])
    training_set, excluded = dict(), []
    for code in sorted(crops):
        base = os.path.join(protein_dir, code)
        native = cp.load(open(base + '.initial.pkl', 'rb'), encoding='latin1')[:, :, 0]
        crop = crops[code]
        if crop is not None and not 1 <= crop[0] <= crop[1] <= len(native) // 3:
            raise ValueError('%s: crop %i-%i outside its %i residues' % (code, crop[0], crop[1], len(native) // 3))
        if np.sqrt((np.diff(native, axis=0) ** 2).sum(-1)).max() < 2.:
            training_set[code] = Target(base + '.fasta', native, base + '.initial.pkl',
                                        base + '.initial.pkl', len(native) // 3, base + '.chi', crop)
        else:
            excluded.append(code)
    print('Excluded %i proteins due to chain breaks; %i of the rest trained as crops'
          % (len(excluded), sum(t.crop is not None for t in training_set.values())))

    deal = [x.split() for x in open(deal_file) if x.strip()]
    if sorted(nm for mb in deal for nm in mb) != sorted(training_set):
        raise ValueError('%s does not deal exactly the %i proteins of %s without a chain break'
                         % (deal_file, len(training_set), protein_list))
    size = sorted(set(map(len, deal)))
    if size[-1] - size[0] > 1:
        raise ValueError('%s: minibatches of %s proteins, sizes not within one' % (deal_file, size))
    n_mb = len(deal)
    state['minibatches'] = [[(nm, training_set[nm]) for nm in mb] for mb in deal]
    state['n_prot'] = len(training_set)
    print('Dealt %i minibatches of %s (%i proteins) from %s'
          % (n_mb, ' or '.join(map(str, size)), state['n_prot'], deal_file))

    state['param'], state['init_param_files'] = get_init_param(
        init_dir, os.path.join(protein_dir, 'rama.dat'))
    print('rama library (base): %s' % state['init_param_files']['rama'])
    codes = sorted(nm for mb in state['minibatches'] for nm, _ in mb)
    rng = np.random.RandomState(heldout_seed)
    heldout = set(rng.choice(codes, int(round(heldout_fraction * len(codes))), replace=False))
    natives = [(uc.read_fasta(open(t.fasta))[0], t.native, moving_residues(t.n_res, t.crop))
               for mb in state['minibatches'] for nm, t in mb if nm not in heldout]
    rama = rb.init_state(state['init_param_files']['rama'], natives)
    rama['heldout'] = heldout
    rama['acc_train'], rama['acc_held'] = rb.empty_accumulator(rama), rb.empty_accumulator(rama)
    rama['T0'], rama['steps_per_round'] = float(T_free[0]), n_mb
    rama['library'] = os.path.join(base_dir, 'rama_round_00.dat')
    rb.write_library(rama, state['init_param_files']['rama'], rama['library'])
    state['rama'] = rama
    print('basin depths: %i coil maps x %i basins, %i trainable (mode %s), starting at NDRD; %i proteins '
          'held out of their update' % (len(rama['keys']), rb.N_OFF, rb.n_param(rama), rama['mode'],
                                        len(rama['heldout'])))

    # The port's learning rates, times its global factor; the depth offsets are not in Adam
    # (rama_basin.py). bbenvc/bbenvs/bbenvw are 0 because the engine returns no derivative for
    # them, as in ff2.1's training.
    state['initial_alpha'] = Update(
        enve=0.10, envc=0.05, envs=0.02, envw=0.10,
        bbenve=0.05, bbenvc=0.00, bbenvs=0.00, bbenvw=0.00,
        cov=0., rot=0.25, hyd=0., hb=0.02, dhb=0.01, hbg=0.02, sheet=0.03) * alpha_scale
    state['solver'] = rp.AdamSolver(len(FIELDS), alpha=state['initial_alpha'])
    # no prior until the seed sets its centres and set_priors.py its widths
    state['prior'] = dict(center=state['param'], sigma=Update(*([None] * len(FIELDS))))
    state['epoch'], state['i_mb'] = 0, 0
    state['avg'] = dict(sum=None, n=0)
    print('\nOptimizing with solver', state['solver'], '\n')
    print_param(state['param'], state['rama'])
    return state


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
        print('Usage:')
        print('  ConDiv.py initialize <init_param_dir> <upside_input_dir> <pdb_list> <minibatches> <output_dir>')
        print('  ConDiv.py relax <initial_checkpoint.pkl>')
        print('  ConDiv.py restart <checkpoint.pkl> <n_steps>')
        raise SystemExit(1)
