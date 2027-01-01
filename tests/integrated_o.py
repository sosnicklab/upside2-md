#!/usr/bin/env python
# Measurements of the integrated carbonyl O (upside3.md 7.5) against the placed O it replaces, on a pair of
# configs of the same protein and force field built with and without --integrated-o.
#   plumbing   with the O rows set to the placed config's own infer_H_O acceptor positions, every node the two
#              configs share must agree to float32 rounding
#   minimum    the gradient of the O's bonded springs alone with respect to the O rows, at that same placement,
#              against the gradient those springs put on the backbone
#   spectrum   the largest eigenvalue of each layout's bonded Hessian, which is what the timestep has to resolve
# The first two are asserted by tests/test_integrated_o.py; this script prints all three.
# usage: integrated_o.py WORK_DIR PLACED.up INTEGRATED.up
import sys, os, shutil
import numpy as np
import tables as tb

sys.path.insert(0, os.environ['UPSIDE_HOME'] + '/py')
import upside_engine as ue

BONDED = ('Spring_bond', 'Spring_angle', 'Spring_omega', 'Spring_oop')
# the groups an integrated O adds rows to or brings with it, which have no counterpart to compare against
LAYOUT_ONLY = ('Distance3D', 'Angle', 'Spring_bond', 'Spring_angle', 'Dihedral_oop', 'Spring_oop')

def nodes(config):
    with tb.open_file(config) as t:
        return [g._v_name for g in t.root.input.potential]

def keep_only(config, path, keep):
    # a copy holding only the named potential leaves, and the nodes they feed on
    shutil.copyfile(config, path)
    with tb.open_file(path, 'a') as t:
        pot = t.root.input.potential
        used = set(a.decode() for g in pot for a in g._v_attrs.arguments)
        for node in [g._v_name for g in pot if g._v_name not in used]:
            if node not in keep: t.remove_node(pot, node, recursive=True)
    return path

def matched_frames(placed, integrated):
    # the same backbone in both layouts, with every acceptor's O exactly where the placed config's engine puts it
    with tb.open_file(placed) as t:
        x3 = t.root.input.pos[:,:,0].astype('f4')
        acc = t.root.input.potential.infer_H_O.acceptors.residue[:]
        n_donor = t.root.input.potential.infer_H_O.donors.id.shape[0]
    engine = ue.Upside(placed)
    engine.energy(x3)
    sites = engine.get_output('infer_H_O').copy()
    del engine

    n_res = x3.shape[0]//3
    with tb.open_file(integrated) as t:
        x4 = t.root.input.pos[:,:,0].astype('f4')
    assert x4.shape[0] == 4*n_res
    x4[0::4], x4[1::4], x4[2::4] = x3[0::3], x3[1::3], x3[2::3]
    x4[4*acc+3] = sites[n_donor:, :3]
    return x3, x4, n_donor

def plumbing(placed, integrated):
    # the relative difference of every node the two configs share, at the matched frame
    x3, x4, n_donor = matched_frames(placed, integrated)
    ep, ei = ue.Upside(placed), ue.Upside(integrated)
    ep.energy(x3); ei.energy(x4)
    out = {}
    for node in nodes(integrated):
        if node in LAYOUT_ONLY: continue
        other = 'infer_H_O' if node == 'infer_H_read_O' else node
        if other not in nodes(placed): continue
        a, b = ep.get_output(other), ei.get_output(node)
        if node == 'infer_H_read_O': a, b = a[n_donor:], b[n_donor:]  # the acceptors, whose O this node reads
        out[node] = float(np.abs(a-b).max()/max(np.abs(a).max(), 1e-6))
    del ep, ei
    return out

def spring_gradient(work, integrated, x4):
    # the O springs' own gradient at the placement, on the O rows and on the backbone
    e = ue.Upside(keep_only(integrated, os.path.join(work, 'bonded.up'), BONDED))
    g = e.deriv(x4)
    del e
    n_res = x4.shape[0]//4
    o_rows = np.zeros(4*n_res, bool); o_rows[3::4] = True
    o_rows[4*(n_res-1)+3] = False   # the last residue's O has no placement to sit at, and no angle to the next N
    return float(np.abs(g[o_rows]).max()), float(np.abs(g[~o_rows]).max())

def bonded_spectrum(work, config, x, tag):
    # the largest eigenvalue of the bonded Hessian, by central differences of the analytic gradient
    e = ue.Upside(keep_only(config, os.path.join(work, tag + '.bonded.up'), BONDED))
    n, h = x.size, 1e-3
    H = np.zeros((n, n))
    y = x.astype('f8').ravel()
    for k in range(n):
        yp = y.copy(); yp[k] += h
        ym = y.copy(); ym[k] -= h
        H[k] = (e.deriv(yp.reshape(-1,3).astype('f4')).ravel()
                - e.deriv(ym.reshape(-1,3).astype('f4')).ravel())/(2*h)
    del e
    return float(np.linalg.eigvalsh(0.5*(H + H.T)).max())

def main():
    work, placed, integrated = sys.argv[1], sys.argv[2], sys.argv[3]
    os.makedirs(work, exist_ok=True)
    tag = os.path.basename(integrated)[:-3]

    worst = 0.
    for node, d in sorted(plumbing(placed, integrated).items()):
        print('%-22s %-34s rel %.3e' % (tag, node, d))
        worst = max(worst, d)
    print('%-22s %-34s rel %.3e  %s' % (tag, 'PLUMBING WORST', worst, 'PASS' if worst < 1e-5 else 'FAIL'))

    x3, x4, _ = matched_frames(placed, integrated)
    go, gbb = spring_gradient(work, integrated, x4)
    print('%-22s bonded |dE/dO| max %.3e   on the backbone %.3e   %s' % (
        tag, go, gbb, 'PASS' if go < 1e-3 else 'FAIL'))

    for label, config, x in (('placed', placed, x3), ('integrated', integrated, x4)):
        lam = bonded_spectrum(work, config, x, tag + '.' + label)
        print('%-22s %-11s bonded Hessian max eigenvalue %.2f E_up/A^2, omega %.3f /tu, '
              'period %.1f dt at dt 0.015' % (tag, label, lam, np.sqrt(lam), 2*np.pi/np.sqrt(lam)/0.015))

if __name__ == '__main__':
    main()
