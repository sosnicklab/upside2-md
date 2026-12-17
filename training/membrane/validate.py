#!/usr/bin/env python3
"""Validation of a membrane model on held-out membrane proteins (repo plan.md Phase 56).

    validate.py run     <model_dir> <protein_dir> <code> <out_dir>
    validate.py compare <protein_dir> <val_list> <ref_out_dir> <new_out_dir>

A model directory holds a whole force field: the core files ConDivMembrane.core_files names and membrane.h5.

THE SET (val_list, heldout.py): Peng's earlier 60-protein training list and glpG (2XOV), from current OPM files, less
every protein with a chain of 30% or more sequence identity to a chain of the 45 training channels; inputs by
build_inputs.py, as the training set's.

THE PROTOCOL, the same for every model: Peng's production protocol for the channel model
(example/08.MembraneSimulation/1.channel.run.py). From the OPM native, n_copy independent copies at T 0.80 in one
run, no exchange, the engine's time step, the bilayer fixed at z = 0 (no z recentering), the config written by the
trainer's write_config. `run` simulates a protein and writes <out_dir>/<code>.metrics.npz.

THE OBSERVABLES, per frame after t_equil, over each copy:
  tm     TM-score of all C-alphas against the native (fixed correspondence; every tm_stride-th frame)
  slab   fraction of the native's slab residues (C-alpha within the half thickness) still in the slab
  depth  mean z of those C-alphas, less the native's
  tilt   angle between the membrane normal and its native direction in the protein's frame, from the superposition
         of the slab C-alphas onto the native's
and the health of the run: coordinates finite, the longest peptide C-N bond, kinetic energy per 1.5 kT.

THE RULE (`compare`). The retrained force field need not beat Peng's (user, 2026-12-16); it must not be worse. Per
protein, each observable is averaged over copies and frames (depth as the magnitude of its mean). For each, the new
model less the reference, paired over proteins, with a 95% bootstrap interval (n_boot resamples of proteins). The new
model passes if, for every observable, the interval stays inside its margin on the worse side, and every run of both
models is healthy: finite, with no peptide C-N bond beyond max_cn (the training visits reach 1.92-1.96 A).
"""

import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import shutil

import numpy as np
import tables as tb

import ConDivMembrane as cdm
import run_upside as ru

T_val        = 0.80
n_copy       = 4
sim_time     = 10000.
frame_int    = 10.
t_equil      = 2000.
tm_stride    = 5
tm_step      = 16             # TM-score seed stride: agrees with stride 1 to 1e-4 above TM 0.5
seed         = 1
n_boot       = 2000
boot_seed    = 20261216
max_cn       = 2.5
# observable: (sign, margin), sign +1 where larger is better
margins      = dict(tm=(1, 0.05), slab=(1, 0.05), depth=(-1, 2.0), tilt=(-1, 5.0))


def d0_of(n_residue):
    return max(0.5, 1.24 * (max(n_residue, 16) - 15) ** (1. / 3.) - 1.8)


def superpose(mobile, target):
    """Rotation and translation carrying mobile onto target, both (n, 3)."""
    mc, tc = mobile.mean(0), target.mean(0)
    u, _, vt = np.linalg.svd((mobile - mc).T @ (target - tc))
    rotation = vt.T @ np.diag([1., 1., np.sign(np.linalg.det(vt.T @ u.T))]) @ u.T
    return rotation, tc - rotation @ mc


def tm_score(model, reference, step):
    """TM-score of model against reference (L, 3), residue i to residue i (Zhang & Skolnick, Proteins 57:702, 2004):
    superpositions seeded from fragments of halving length at offsets of step, each refined on the residues within a
    cutoff until the set stops changing; the reference program's search (validated against tmtools 0.3.0 to 0.007,
    repo scratchpad/redistribution_cleanup_20261001/py/tm_score.py)."""
    n = len(reference)
    d0_sq = d0_of(n) ** 2
    lengths = []
    length = n
    while length >= 4:
        lengths.append(length)
        length //= 2
    if 4 not in lengths:
        lengths.append(4)
    best = 0.
    for length in lengths:
        for start in range(0, n - length + 1, step if length < n else 1):
            for cutoff0 in (d0_sq ** 0.5 - 1., d0_sq ** 0.5, d0_sq ** 0.5 + 1., d0_sq ** 0.5 + 2.):
                selected, previous = np.arange(start, start + length), None
                for _ in range(30):
                    rotation, translation = superpose(model[selected], reference[selected])
                    delta = model @ rotation.T + translation - reference
                    d_sq = np.einsum('ij,ij->i', delta, delta)
                    best = max(best, np.mean(1. / (1. + d_sq / d0_sq)))
                    cutoff = max(cutoff0, 0.5)
                    while True:
                        keep = np.where(d_sq < cutoff * cutoff)[0]
                        if len(keep) >= 4 or cutoff > 25.:
                            break
                        cutoff += 0.5
                    if len(keep) < 4 or (previous is not None and np.array_equal(keep, previous)):
                        break
                    previous, selected = selected, keep
    return best


def observables(t, configs):
    init = np.load(t.init_path)
    init = init[:, :, 0] if init.ndim == 3 else init
    native = init[1::3]
    half = 0.5 * t.thickness
    slab = np.abs(native[:, 2]) < half
    breaks = set(int(x) for x in open(t.chain_breaks).readline().split())
    peptide = np.array([i for i in range(1, t.n_res) if i not in breaks])
    start = int(t_equil / frame_int)

    obs = dict(tm=[], slab=[], depth=[], tilt=[], ke_ratio=[], max_cn=[], finite=[])
    for c in configs:
        with tb.open_file(c) as f:
            pos, ke, temp = f.root.output.pos[:, 0], f.root.output.kinetic[:], f.root.output.temperature[:]
        obs['finite'].append(bool(np.isfinite(pos).all()))
        obs['max_cn'].append(np.linalg.norm(pos[:, 3 * peptide] - pos[:, 3 * peptide - 1], axis=-1).max())
        obs['ke_ratio'].append((ke[start:].ravel() / (1.5 * temp[start:].ravel())).mean())
        ca = pos[start:, 1::3]
        obs['slab'].append((np.abs(ca[:, slab, 2]) < half).mean(axis=1))
        obs['depth'].append(ca[:, slab, 2].mean(axis=1) - native[slab, 2].mean())
        obs['tilt'].append(np.degrees(np.arccos(np.clip(
            [superpose(x[slab], native[slab])[0][2, 2] for x in ca], -1., 1.))))
        obs['tm'].append([tm_score(x, native, tm_step) for x in ca[::tm_stride]])
    return {k: np.array(v) for k, v in obs.items()}


def run(model_dir, protein_dir, code, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    files = cdm.core_files(model_dir)
    files['memb'] = os.path.join(model_dir, 'membrane.h5')
    t = cdm.read_target(protein_dir, code)
    config_base = os.path.abspath('%s/%s.base.up' % (out_dir, code))
    configs = [config_base.replace('.base.up', '.%i.up' % i) for i in range(n_copy)]
    cdm.write_config(files, t, config_base)
    for c in configs:
        shutil.copyfile(config_base, c)
    os.remove(config_base)
    j = ru.run_upside('', configs, sim_time, frame_int, n_threads=n_copy, temperature=T_val, seed=seed,
                      disable_z_recentering=True)
    if j.job.wait() != 0:
        raise RuntimeError('%s: upside failed' % code)
    np.savez('%s/%s.metrics.npz' % (out_dir, code), **observables(t, configs))


def summary(fn):
    m = np.load(fn)
    s = dict(tm=m['tm'].mean(), slab=m['slab'].mean(), depth=abs(m['depth'].mean()), tilt=m['tilt'].mean())
    healthy = bool(m['finite'].all()) and m['max_cn'].max() <= max_cn
    return s, healthy, m['max_cn'].max(), m['ke_ratio'].mean()


def compare(protein_dir, val_list, ref_dir, new_dir):
    codes = [l.split()[0] for l in open(val_list) if l.strip()]
    assert codes[0] == 'prot'
    codes = codes[1:]
    keys = list(margins)
    ref, new = np.zeros((len(codes), len(keys))), np.zeros((len(codes), len(keys)))
    healthy = True
    print('%-5s %5s' % ('code', 'n_res') + ''.join('  %6s ref/new' % k for k in keys) + '   max C-N ref/new  KE/1.5kT ref/new')
    for i, code in enumerate(codes):
        sr, hr, cnr, ker = summary('%s/%s.metrics.npz' % (ref_dir, code))
        sn, hn, cnn, ken = summary('%s/%s.metrics.npz' % (new_dir, code))
        ref[i], new[i] = [sr[k] for k in keys], [sn[k] for k in keys]
        healthy &= hr and hn
        print('%-5s %5i' % (code, cdm.read_target(protein_dir, code).n_res) +
              ''.join('  %6.2f %6.2f' % (sr[k], sn[k]) for k in keys) +
              '   %5.2f %5.2f   %5.3f %5.3f' % (cnr, cnn, ker, ken) + ('' if hr and hn else '  UNHEALTHY'))

    rng = np.random.default_rng(boot_seed)
    boot = (new - ref)[rng.integers(0, len(codes), (n_boot, len(codes)))].mean(axis=1)
    lo, hi = np.percentile(boot, [2.5, 97.5], axis=0)
    passed = healthy
    print('\n%-6s %8s %8s %8s %18s %7s  %s' % ('', 'ref', 'new', 'new-ref', '95% interval', 'margin', ''))
    for j, k in enumerate(keys):
        sign, margin = margins[k]
        ok = lo[j] > -margin if sign > 0 else hi[j] < margin
        passed &= ok
        print('%-6s %8.3f %8.3f %8.3f  [%7.3f, %7.3f] %7.2f  %s' % (
            k, ref[:, j].mean(), new[:, j].mean(), (new - ref)[:, j].mean(), lo[j], hi[j], margin,
            'within' if ok else 'WORSE BEYOND MARGIN'))
    print('\nevery run healthy: %s' % healthy)
    print('VERDICT: %s' % ('PASS' if passed else 'FAIL'))


if __name__ == '__main__':
    if len(sys.argv) == 6 and sys.argv[1] == 'run':
        run(*sys.argv[2:])
    elif len(sys.argv) == 6 and sys.argv[1] == 'compare':
        compare(*sys.argv[2:])
    else:
        sys.exit(__doc__)
