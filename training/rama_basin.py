"""Every coil map's basin depths on the ff2.1 Ramachandran library, trained on the NSE and DSE contrasts
of the potential's exact derivative under a Gaussian prior centred on the run's start (repo findings
1.28-1.29, 1.34, 1.46, 1.48, 10.66, 10.78).

THE PARAMETERS. Every coil map the engine reads (central residue, cis-proline included; direction;
neighbour, a cis-proline neighbour read as PRO, as `read_rama_maps_and_weights` does) keeps its NDRD
values as a fixed base and gets one offset per basin b of the six below:

    E_m(phi,psi) = E_m,base(phi,psi) + sum_b c_mb w_b(phi,psi),    c_mb = q_X(m),b + d_mb

renormalised afterwards (sum exp(-E) = 1, the library's convention). An offset is a weight factor
on its basin's probability; the shape inside every basin stays NDRD's. d_mb is the map's own
deviation; q_Xb is shared by the maps of central residue X, and only in mode 'pooled'. The sheet
group is written unchanged.

FOUR MODES, one file (MODE below):
  'all'     every deviation, prior width SIGMA_ALL (the cross-validated width, findings 1.29);
  'data'    only the deviations with at least MIN_NATIVE native sites in the training proteins'
            native structures, at the narrower width SIGMA_DATA; the rest stay at NDRD;
  'pooled'  'data''s deviations, plus one shared offset per (central residue, basin) where that
            residue has MIN_NATIVE native sites in the basin, at width SIGMA_POOL (cross-validated,
            plan.md Phase 29). The training proteins pull a map's basin through each residue that
            reads it, a pull that is consistent only summed over a residue's maps (findings 1.34),
            so in 'data' each map's own prior holds it at the start. A map stays its own conditional
            (findings rule 1.8): the shared offset is an estimate from the residue's own maps, as
            NDRD's hierarchical prior pulls a rare pair toward its pooled map, never one residue's
            correction applied to another; a map with enough data departs from it through d_mb.
            Pre-proline maps (X|right|PRO) keep only their deviations, as pre30's glycine pair
            left them out (findings 1.14);
  'graded'  every deviation, each under its own prior whose width shrinks with its native sites
            n_mb, sigma_mb = sigma_full sqrt(min(n_mb + 1, N_full) / N_full): a depth the native
            structures barely support is pulled back to its start hard, one with N_full sites or
            more has the plain width sigma_full, and one pseudo-site keeps a cell with no native
            site trainable but held (findings 1.48: a hard cut froze the thin cells, and shared
            offsets moved them most). The run sets state['sigma_full'] and state['support_full']
            (N_full). A run may also cap the width at state['thin_sigma'] below state['thin_sites']
            native sites, the same cap for every residue (ff3.0, repo ff30.md: a looser law, with
            the cells under 5 sites held at pre33's empty-cell width, 0.01).
Modes 'all', 'data' and 'graded' have no shared offsets (q = 0), so each map has only its own prior.

NO OUTSIDE DATA IN THE TRAINING. The base is ff2.1's own library and the offsets move only by the
training set. They start at zero, i.e. at NDRD, unless a run's seed starts them from an earlier
run's offsets; the priors are centred on the start, z0 = (q0, d0), so a seeded map is
treated as every other trained group, moved from its start by the data alone (repo findings 1.46: a
prior centred on NDRD under a seeded start carried as much of the deviations' update as the data).

THE DERIVATIVE (repo plan.md Phase 38 item 27, findings 10.66). A residue's Ramachandran potential is
the engine's mixture of maps (upside_config.read_rama_maps_and_weights, read_weighted_maps): an
interior residue's coil potential mixes its left and right coil maps by their library weights, a
terminal residue's is its one map, each renormalised, and the coil potential is mixed with the
sheet one by the coil weight against the sheet weight times exp(-sheet energy). Its derivative on
the depth of basin b of the map in slot k (0 the left map, 1 the right) is therefore

    D_kb(x) = R_coil(x) [ r_k(x) (w_b(x) - <w_b>_k) - < r_k (w_b - <w_b>_k) >_coil ]

with R_coil the coil part's share of the residue's mixture at x, r_k the slot's share of the coil
mixture, <w_b>_k the basin's weight under the map's own distribution and <.>_coil the coil
mixture's (the per-residue constant the engine's final centring adds cancels in every contrast and
covariance). The worker forms D on the library grid from the round's library and the step's sheet
energies (derivative_grids), evaluates it at every frame with the engine's periodic cubic spline
(residue_features), and records per residue the ensembles' first moments and covariances of the
12 features (two slots, six basins). Read as a fixed share times w_b, the derivative overstates a
coil map's pull wherever the sheet map or the other slot takes part of the mixture: ff2.1's coil
share at T0 is 1.00 in alpha_R and alpha_L, 0.62 in beta, 0.89 in pPII.

HOW THEY ARE UPDATED. Once per training round (one epoch), from every residue of the round's
training proteins: the maps it reads and its derivative features in the native-restrained replica
and in the free ensemble. One damped Newton step on the maximum a posteriori objective, solved
jointly over all shared offsets and deviations by conjugate gradient, with z = (q, d) and c = P z:

    [P^T (sum_r J_r^T C_r J_r) P + Lambda] dz = P^T T0 sum_r J_r^T (<D>_free - <D>_native)_r - Lambda (z - z0)
    z += ETA dz,    Lambda = T0^2/sigma^2 for d (in mode 'graded' each d_mb its own), T0^2/SIGMA_POOL^2 for q

with J_r the selection of the residue's two maps' offsets and C_r the covariance of its features
under the even mixture of the free and native-restrained ensembles, the first-order response of
the free ensemble's features. A basin the free simulation over-populates is raised, one it
under-populates is lowered. With features equal to a fixed share times an indicator, C_r is
shares x (diag(p) - p p^T) at p = (p_free + p_native)/2 and the step is pre31's.

THE DSE TERM (repo findings 1.46, 10.65, 10.78). The SI
trains every parameter on dalpha_NSE + lambda dalpha_DSE (eq. S11), and the depths take both. The
SARW is the step's own force field without its H-bond, side-chain and burial terms, the round's map
included (ConDiv.py; a SARW on a fixed map pulled the trained map toward that map, glycine's most:
findings 1.46, 10.78). The depths are therefore in both of the DSE's
ensembles, and its contrastive form is not their gradient (findings 10.65). The DSE is
KL(SARW || unfolded), the unfolded ensemble at rung T being the SARW reweighted by exp(-V_o / T),
V_o the terms the SARW removes; its descent direction on a depth, times T, is

    <D>_unfolded - <D>_SARW + Cov_SARW(V_o, D) / T,

which vanishes to first order in V_o: the map shifts both ensembles alike. Each residue with an
unfolded ensemble adds lambda T0 J_r^T of it to the right-hand side (dse_rows plus
reference_response, the SARW frames reweighted to each unfolded rung and the rungs mixed in the
unfolded frames' proportions). The objective's curvature in the depths is of second order in V_o,
so these rows add none; the NSE's and the priors' hold the step.

A tenth of the proteins is held out of the update (ConDiv.py); each round reports how much of their
NSE map-level gap the step would remove, the check that the offsets transfer between proteins.
"""

import os
import shutil

import numpy as np
import tables as tb
from scipy import ndimage

MODE = 'pooled'                                    # 'all', 'data', 'pooled' or 'graded' (see the top); a run's seed may set its own
SIGMA_ALL = 0.3                                    # prior width, nats (findings 1.29)
SIGMA_DATA = 0.2
SIGMA_POOL = 0.5                                   # the shared offsets' width, cross-validated (plan.md Phase 29)
MIN_NATIVE = 20.                                   # native sites a 'data' depth or a shared offset needs
ETA = 0.5
BASINS = ('alpha_R', 'alpha_L', 'beta', 'pPII', "beta'", "pPII'", 'other')
N_BASIN = len(BASINS)
N_OFF = 6                                          # the six basins; 'other' is beta' + pPII'
# Logistic edge scale: at 3 deg the 10-90% transition is 13 deg, two to three grid cells, the
# sharpest the engine's spline represents cleanly (round 2).
EDGE = np.deg2rad(3.)
CG_TOL, CG_MAX_ITER = 1e-10, 2000


# ---------------------------------------------------------------------------
# Basins
# ---------------------------------------------------------------------------

def _wrap(x):
    """Angle difference into [-pi, pi)."""
    return (np.asarray(x) + np.pi) % (2. * np.pi) - np.pi


def _sigmoid(x):
    return 1. / (1. + np.exp(-x))


def _arc(x, a, b):
    """Smooth periodic indicator of the arc from a to b (radians, anticlockwise): a sigmoid of the
    circular distance from the arc's midpoint, continuous across phi = +-180, and an arc mirrors
    exactly onto the arc (-b, -a)."""
    half = 0.5 * ((b - a) % (2. * np.pi))
    return _sigmoid((half - np.abs(_wrap(x - (a + half)))) / EDGE)


def basin_weights(phi, psi):
    """w_b(phi,psi) for every basin, shape (..., N_BASIN). Angles in radians."""
    d = np.deg2rad
    phi, psi = np.asarray(phi, dtype=float), np.asarray(psi, dtype=float)
    helix_R = _arc(psi, d(-100.), d(50.))       # alpha_R's psi band and its complement
    helix_L = _arc(psi, d(-50.), d(100.))       # the mirror band
    beta_m = _arc(phi, d(100.), np.pi) * (1. - helix_L)
    ppii_m = _arc(phi, 0., d(100.)) * (1. - helix_L)
    return np.stack([
        _arc(phi, -np.pi, 0.) * helix_R,                  # alpha_R
        _arc(phi, 0., np.pi) * helix_L,                   # alpha_L
        _arc(phi, -np.pi, d(-100.)) * (1. - helix_R),     # beta
        _arc(phi, d(-100.), 0.) * (1. - helix_R),         # pPII
        beta_m,                                           # beta'
        ppii_m,                                           # pPII'
        beta_m + ppii_m,                                  # other
    ], axis=-1)


def grid_basins(n_grid):
    """Basin weights on the library grid: node i sits at -180 + i * 360/n_grid degrees."""
    t = -np.pi + 2. * np.pi * np.arange(n_grid) / n_grid
    phi, psi = np.meshgrid(t, t, indexing='ij')
    return basin_weights(phi, psi)                         # (n_grid, n_grid, N_BASIN)


def residue_populations(rama_coord, weights=None):
    """Per-residue basin populations, (n_res, N_BASIN), of an ensemble of (n_frame, n_res, 2)
    (phi, psi) in radians, with per-frame weights summing to one or None for a plain mean."""
    w = basin_weights(rama_coord[..., 0], rama_coord[..., 1])
    if weights is None:
        return w.mean(axis=0)
    return np.tensordot(np.asarray(weights, dtype=float), w, axes=1)


def native_dihedrals(pos):
    """(phi, psi) of every residue of an N, CA, C backbone (3 n_res, 3), radians; the first phi
    and the last psi are NaN."""
    n, ca, c = pos[0::3], pos[1::3], pos[2::3]

    def dih(p0, p1, p2, p3):
        b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
        b1 = b1 / np.linalg.norm(b1, axis=-1, keepdims=True)
        v = b0 - (b0 * b1).sum(-1, keepdims=True) * b1
        w = b2 - (b2 * b1).sum(-1, keepdims=True) * b1
        return np.arctan2((np.cross(b1, v) * w).sum(-1), (v * w).sum(-1))
    phi = np.full(len(n), np.nan)
    psi = np.full(len(n), np.nan)
    phi[1:] = dih(c[:-1], n[1:], ca[1:], c[1:])
    psi[:-1] = dih(n[:-1], ca[:-1], c[:-1], n[1:])
    return phi, psi


# ---------------------------------------------------------------------------
# The derivative features: dV/dc of every residue's Ramachandran potential at every frame (see the top)
# ---------------------------------------------------------------------------

N_FEAT = 2 * N_OFF                                 # two map slots (0 left, 1 right) x six basins


def _group_reads(t, group, seq, keep_cpr):
    """A library group's maps and weights in every residue's two slots (0 the left map, 1 the right;
    zero where the residue has none), read as read_rama_maps_and_weights reads them: a central
    cis-proline keeps its own maps only where keep_cpr (the coil group), a neighbour reads as PRO."""
    g = t.get_node('/' + group)
    ridx = {r: i for i, r in enumerate(_decode(g._v_attrs.restype))}
    dirs = _decode(g._v_attrs.dir)
    n, n_grid = len(seq), g.dimer_pot.shape[-1]
    E = np.zeros((n, 2, n_grid, n_grid))
    W = np.zeros((n, 2))
    for i, c in enumerate(seq):
        central = ridx['PRO' if c == 'CPR' and not keep_cpr else c]
        for slot, (d, j) in enumerate((('left', i - 1), ('right', i + 1))):
            if 0 <= j < n:
                key = (central, dirs.index(d), ridx['PRO' if seq[j] == 'CPR' else seq[j]])
                E[i, slot] = g.dimer_pot[key]
                W[i, slot] = g.dimer_weight[key]
    return E, W


def library_reads(library, sheet_energy, seq):
    """What a sequence's Ramachandran potential is formed from: the coil and sheet groups' maps and
    weights in every residue's slots (_group_reads) and each residue's sheet energy, from the library
    file and the sheet energies per residue type in the sheet group's order."""
    seq = list(seq)
    with tb.open_file(library) as t:
        Ec, Wc = _group_reads(t, 'coil', seq, True)
        Es, Ws = _group_reads(t, 'sheet', seq, False)
        sheet_restype = _decode(t.root.sheet._v_attrs.restype)
    s = np.array([sheet_energy[sheet_restype.index('PRO' if c == 'CPR' else c)] for c in seq])
    return Ec, Wc, Es, Ws, s


def residue_mixture(Ec, Wc, Es, Ws, s):
    """Every residue's Ramachandran potential as the engine's config writer forms it, before its final
    centring (read_weighted_maps with the 'mixture' rule), and the parts the derivative needs:
    V (n_res, n, n); the coil maps E (n_res, 2, n, n), each slot's share r of the coil mixture
    (n_res, 2, n, n), the renormalised coil potential Vc, and the coil part's share R of the
    residue's mixture (n_res, n, n). Arguments as library_reads returns them."""
    n = len(s)
    here = np.array([[i > 0, i < n - 1] for i in range(n)])

    def mixture(E, W):
        """A group's per-residue potential, renormalised; each slot's share of it; the group's weight
        (the mean of its maps' weights)."""
        W = np.where(here, W, 0.)
        logq = np.where(here[..., None, None], np.log(np.where(here, W / W.sum(1, keepdims=True), 1.))[..., None, None] - E,
                        -np.inf)
        top = logq.max(1)
        V = -(top + np.log(np.exp(logq - top[:, None]).sum(1)))
        return _normalise(V), np.exp(logq + V[:, None]), W.sum(1) / here.sum(1)

    Vc, r, wc = mixture(Ec, Wc)
    Vs, _, ws = mixture(Es, Ws)
    bc = wc / (wc + ws * np.exp(-s))
    logc = np.log(bc)[:, None, None] - Vc
    logs = np.log(1. - bc)[:, None, None] - Vs
    V = -np.logaddexp(logc, logs)
    return dict(V=V, E=Ec, r=r, Vc=Vc, R=np.exp(logc + V))


def derivative_grids(library, sheet_energy, seq):
    """D (n_res, 2, N_OFF, n, n) on the library grid: the derivative of residue r's Ramachandran
    potential on the depth of basin b of the coil map in its slot k, zero where it has no such map
    (see the top), for the library file and sheet energies its config is written from."""
    mix = residue_mixture(*library_reads(library, sheet_energy, seq))
    w = np.moveaxis(grid_basins(mix['E'].shape[-1])[..., :N_OFF], -1, 0)              # (N_OFF, n, n)
    p_map = np.exp(-_normalise(mix['E']))                                             # each map's distribution
    dE = w[None, None] - np.einsum('rkij,bij->rkb', p_map, w)[..., None, None]        # d E_k / d c_kb
    g = mix['r'][:, :, None] * dE                                                    # d V_coil(raw) / d c_kb
    g -= np.einsum('rij,rkbij->rkb', np.exp(-mix['Vc']), g)[..., None, None]           # its renormalisation
    return mix['R'][:, None, None] * g


def spline_coefficients(grids):
    """The engine's periodic cubic interpolating spline (LayeredPeriodicSpline2D) of every grid over
    the last two axes, as B-spline coefficients for map_coordinates."""
    c = ndimage.spline_filter1d(grids, order=3, axis=-1, mode='grid-wrap')
    return ndimage.spline_filter1d(c, order=3, axis=-2, mode='grid-wrap')


def residue_features(coef, rama_coord):
    """(n_frame, n_res, N_FEAT): every frame's derivative features, coef (spline_coefficients of
    derivative_grids) at each residue's (phi, psi) in radians, on the engine's grid coordinate
    (rama_map_pot.cpp: node i at -pi + 2 pi i / n)."""
    n_res, n_grid = coef.shape[0], coef.shape[-1]
    x = (np.asarray(rama_coord, dtype=float) + np.pi) * (n_grid * (0.5 / np.pi - 1e-7))
    out = np.zeros(x.shape[:2] + (N_FEAT,))
    for r in range(n_res):
        for k in range(2):
            if not coef[r, k].any():
                continue
            for b in range(N_OFF):
                out[:, r, k * N_OFF + b] = ndimage.map_coordinates(coef[r, k, b], x[:, r].T, order=3,
                                                                   mode='grid-wrap', prefilter=False)
    return out


def feature_moments(F, weights=None):
    """Per-residue first (n_res, N_FEAT) and second (n_res, N_FEAT, N_FEAT) moments of features F
    (n_frame, n_res, N_FEAT), with frame weights summing to one or None for a plain mean."""
    w = np.full(len(F), 1. / len(F)) if weights is None else np.asarray(weights, dtype=float)
    return np.einsum('f,frk->rk', w, F), np.einsum('f,frk,frl->rkl', w, F, F)


def nse_rows(free, native):
    """The NSE's per-residue gap <D>_free - <D>_native and the covariance at their even mixture, from
    each ensemble's feature_moments."""
    m = 0.5 * (free[0] + native[0])
    return free[0] - native[0], 0.5 * (free[1] + native[1]) - m[:, :, None] * m[:, None, :]


def dse_rows(unfolded, sarw):
    """The DSE's per-residue gap <D>_unfolded - <D>_SARW and the unfolded ensemble's covariance."""
    m = unfolded[0]
    return m - sarw[0], unfolded[1] - m[:, :, None] * m[:, None, :]


def reference_response(F, v_other, rung_weights, T_rungs, n_rungs):
    """(n_res, N_FEAT): sum over the unfolded rungs, in the unfolded frames' proportions n_rungs, of
    Cov_SARW,r(V_o, D) / T_r, the SARW's own response to a depth (see the top). F are the SARW frames'
    features (residue_features), v_other their energy in the terms the SARW removes, rung_weights each
    rung's frame weights (summing to one) reweighting the SARW frames to that rung's temperature."""
    v_other = np.asarray(v_other, dtype=float)
    out = np.zeros(F.shape[1:])
    for w, T_r, n_r in zip(rung_weights, T_rungs, n_rungs):
        w = np.asarray(w, dtype=float)
        dv = v_other - w @ v_other
        dF = F - np.einsum('f,frk->rk', w, F)
        out += (n_r / np.sum(n_rungs)) * np.einsum('f,f,frk->rk', w, dv, dF) / T_r
    return out


# ---------------------------------------------------------------------------
# The parameters: one deviation per (coil map, basin), one shared offset per (central residue, basin)
# ---------------------------------------------------------------------------

def _decode(attr):
    return [x.decode() if isinstance(x, bytes) else x for x in attr]


def sigma(state):
    """The deviations' prior width: one for all, or in mode 'graded' each deviation's (see the top)."""
    if state['mode'] == 'graded':
        n = np.minimum(state['native_sites'] + 1., state['support_full'])
        s = state['sigma_full'] * np.sqrt(n / state['support_full'])
        if state.get('thin_sites') is not None:
            s = np.where(state['native_sites'] < state['thin_sites'], np.minimum(s, state['thin_sigma']), s)
        return s
    return SIGMA_ALL if state['mode'] == 'all' else SIGMA_DATA


def residue_reads(state, seq):
    """For each residue, the map index in its two slots (0 the left map, 1 the right), -1 where there
    is none: an interior residue reads both, a terminal residue one."""
    seq = list(seq)
    n = len(seq)
    m = np.full((n, 2), -1, dtype=int)
    for i, c in enumerate(seq):
        for slot, (d, j) in enumerate(((state['left'], i - 1), (state['right'], i + 1))):
            if 0 <= j < n:
                m[i, slot] = state['index'][(state['ridx'][c], d, state['ridx']['PRO' if seq[j] == 'CPR' else seq[j]])]
    return m


def init_state(library, natives, mode=MODE):
    """Offsets zero (NDRD) on every coil map the engine reads; natives, the training proteins'
    (sequence, N CA C positions, the residues their visits move: all but a crop's frozen context),
    give each (map, basin)'s native sites over the moving residues, which set the trainable
    deviations in modes 'data' and 'pooled' and the prior widths in mode 'graded', and each
    (central residue, basin)'s, which set the trainable shared offsets in mode 'pooled'."""
    with tb.open_file(library) as t:
        restype = _decode(t.root.coil._v_attrs.restype)
        dirs = _decode(t.root.coil._v_attrs.dir)
        n_central = t.root.coil.dimer_pot.shape[0]
    keys = [(c, d, n) for c in range(n_central) for d in range(len(dirs))
            for n, r in enumerate(restype) if r not in ('CPR', 'ALL')]
    right = dirs.index('right')
    state = dict(source=os.path.abspath(library), mode=mode, keys=np.array(keys, dtype=int),
                 restype=restype, dirs=dirs, ridx={r: i for i, r in enumerate(restype)},
                 index={k: i for i, k in enumerate(keys)}, left=dirs.index('left'), right=right,
                 n_central=n_central, offset=np.zeros((len(keys), N_OFF)),
                 deviation=np.zeros((len(keys), N_OFF)), pooled=np.zeros((n_central, N_OFF)),
                 deviation0=np.zeros((len(keys), N_OFF)), pooled0=np.zeros((n_central, N_OFF)),
                 pool_member=np.array([not (d == right and restype[n] == 'PRO') for c, d, n in keys]),
                 sigma_full=None, support_full=None, round=0, history=[])
    native = np.zeros((len(keys), N_OFF))
    native_central = np.zeros((n_central, N_OFF))
    for seq, pos, moving in natives:
        m = residue_reads(state, seq)
        phi, psi = native_dihedrals(pos)
        ok = np.isfinite(phi) & np.isfinite(psi) & moving
        w = basin_weights(phi[ok], psi[ok])[:, :N_OFF]
        for slot in range(2):
            mm = m[ok, slot]
            np.add.at(native, mm[mm >= 0], w[mm >= 0])
        np.add.at(native_central, [state['ridx'][c] for c in np.asarray(list(seq))[ok]], w)
    state['native_sites'] = native
    state['native_sites_central'] = native_central
    state['trainable'] = np.ones_like(native, dtype=bool) if mode in ('all', 'graded') else native >= MIN_NATIVE
    state['pool_trainable'] = (native_central >= MIN_NATIVE) if mode == 'pooled' else np.zeros_like(native_central, dtype=bool)
    return state


def n_param(state):
    return int(state['trainable'].sum() + state['pool_trainable'].sum())


def _spread(state, q):
    """P's shared part: each map's central residue's shared offsets, zero on pre-proline maps."""
    return state['pool_member'][:, None] * q[state['keys'][:, 0]]


def _collect(state, g):
    """The transpose of _spread: a per-map vector summed onto the maps' central residues."""
    out = np.zeros((state['n_central'], N_OFF))
    np.add.at(out, state['keys'][:, 0], state['pool_member'][:, None] * g)
    return out


def _normalise(m):
    """The library's convention: sum(exp(-E)) == 1 per map."""
    lo = m.min(axis=(-2, -1), keepdims=True)
    return m + np.log(np.exp(-(m - lo)).sum(axis=(-2, -1), keepdims=True)) - lo


def write_library(state, source, out):
    """Copy `source` and replace every coil map the engine reads by its base plus its offsets,
    renormalised. Nothing else changes."""
    shutil.copy(source, out)
    with tb.open_file(state['source']) as t:
        base = t.root.coil.dimer_pot[:].astype(float)
    W = grid_basins(base.shape[-1])[..., :N_OFF]
    with tb.open_file(out, 'a') as t:
        pot = t.root.coil.dimer_pot[:]
        for k, (c, d, n) in enumerate(state['keys']):
            pot[c, d, n] = _normalise(base[c, d, n] + np.einsum('b,ijb->ij', state['offset'][k], W))
        t.root.coil.dimer_pot[:] = pot
    return out


# ---------------------------------------------------------------------------
# Statistics and the update
# ---------------------------------------------------------------------------

def empty_accumulator(state):
    """Residue rows: map slots m, feature gaps g and covariances C (the curvature, kept in float32: a
    round holds one 12 x 12 block per residue read), each row's weights on the gradient (wg) and on
    the curvature (wh), and whether it is a DSE row; n counts the NSE's map reads."""
    return dict(n=0., m=np.zeros((0, 2), dtype=int), g=np.zeros((0, N_FEAT)),
                C=np.zeros((0, N_FEAT, N_FEAT), dtype=np.float32), wg=np.zeros(0), wh=np.zeros(0),
                dse=np.zeros(0, dtype=bool))


def _rows(state, seq, moving, gap, cov, wg, wh, dse):
    m = residue_reads(state, seq)[moving]
    gap, cov = np.asarray(gap, dtype=float), np.asarray(cov, dtype=float)
    if gap.shape != (len(m), N_FEAT) or cov.shape != (len(m), N_FEAT, N_FEAT):
        raise ValueError('features %s, %s for %i residues' % (gap.shape, cov.shape, len(m)))
    absent = np.repeat(m < 0, N_OFF, axis=1)
    if np.any(gap[absent] != 0.) or np.any(cov[absent] != 0.) or np.any(cov.transpose(0, 2, 1)[absent] != 0.):
        raise ValueError('features on a map slot the residue does not read')
    return dict(m=m, g=gap, C=cov.astype(np.float32), wg=np.full(len(m), float(wg)), wh=np.full(len(m), float(wh)),
                dse=np.full(len(m), dse))


def accumulate_nse(acc, state, seq, moving, gap, cov):
    """Add one protein's NSE rows (nse_rows), one a moving residue (all but a crop's frozen context): weight 1 on the
    gradient and on the curvature."""
    add = _rows(state, seq, moving, gap, cov, 1., 1., False)
    add['n'] = float((add['m'] >= 0).sum())
    merge(acc, add)


def accumulate_dse(acc, state, seq, gap, cov, weight):
    """Add one protein's DSE rows (dse_rows plus reference_response): weight lambda on the gradient and
    none on the curvature (see the top)."""
    add = _rows(state, seq, np.ones(len(seq), dtype=bool), gap, cov, weight, 0., True)
    add['n'] = 0.
    merge(acc, add)


def merge(acc, add):
    acc['n'] += add['n']
    for f in ('m', 'g', 'C', 'wg', 'wh', 'dse'):
        acc[f] = np.concatenate([acc[f], add[f]])


def _scatter(acc, v, n_map):
    """sum_r J_r^T v_r: each residue's features (n_res, N_FEAT) onto its two maps' depths."""
    out = np.zeros((n_map, N_OFF))
    for slot in range(2):
        ok = acc['m'][:, slot] >= 0
        np.add.at(out, acc['m'][ok, slot], v[ok, slot * N_OFF:(slot + 1) * N_OFF])
    return out


def _gather(acc, c):
    """J_r c for every residue: its two maps' depths as a feature vector."""
    out = np.zeros((len(acc['m']), N_FEAT))
    for slot in range(2):
        ok = acc['m'][:, slot] >= 0
        out[ok, slot * N_OFF:(slot + 1) * N_OFF] = c[acc['m'][ok, slot]]
    return out


def _response(acc, v):
    """C_r v_r for every residue."""
    return np.einsum('rkl,rl->rk', acc['C'], v)


def data_gradient(state, acc):
    """T0 sum_r wg_r J_r^T g_r: the NSE's <D>_free - <D>_native and lambda times the DSE's
    <D>_unfolded - <D>_SARW, the data part of the objective's gradient."""
    return state['T0'] * _scatter(acc, acc['wg'][:, None] * acc['g'], len(state['keys']))


def _lambdas(state):
    """The priors' curvatures on the deviations and on the shared offsets, both centred on the start."""
    return state['T0'] ** 2 / sigma(state) ** 2, state['T0'] ** 2 / SIGMA_POOL ** 2


def newton_step(state, acc):
    """The MAP Newton step (dq, dd) on the trainable shared offsets and deviations (the rest stay zero)."""
    mq, md = state['pool_trainable'].astype(float), state['trainable'].astype(float)
    lam_d, lam_q = _lambdas(state)
    n_q = mq.size

    def split(x):
        return x[:n_q].reshape(mq.shape), x[n_q:].reshape(md.shape)

    def A(x):
        q, d = split(x)
        h = _scatter(acc, acc['wh'][:, None] * _response(acc, _gather(acc, _spread(state, q) + d)),
                     len(state['keys']))
        return np.concatenate([(mq * (_collect(state, h) + lam_q * q)).ravel(), (md * (h + lam_d * d)).ravel()])

    g = data_gradient(state, acc)
    b = np.concatenate([(mq * (_collect(state, g) - lam_q * (state['pooled'] - state['pooled0']))).ravel(),
                        (md * (g - lam_d * (state['deviation'] - state['deviation0']))).ravel()])
    x = np.zeros_like(b)
    r = b.copy()
    d = r.copy()
    rr, b2 = (r * r).sum(), (b * b).sum()
    for _ in range(CG_MAX_ITER):
        if rr <= CG_TOL * b2:
            break
        Ad = A(d)
        a = rr / (d * Ad).sum()
        x += a * d
        r -= a * Ad
        rr_new = (r * r).sum()
        d = r + (rr_new / rr) * d
        rr = rr_new
    return split(x)


def _nse(acc):
    """The accumulator's NSE rows alone."""
    k = ~acc['dse']
    return dict(acc, m=acc['m'][k], g=acc['g'][k], C=acc['C'][k], wg=acc['wg'][k], wh=acc['wh'][k],
                dse=acc['dse'][k])


def map_level_gap(state, acc, change=None):
    """sum over maps of (the map's summed NSE gap)^2 / its reads, after the predicted first-order
    response to an offset change, if given: the part of the gap an offset can act on."""
    acc = _nse(acc)
    gap = acc['g'] if change is None else acc['g'] - _response(acc, _gather(acc, change)) / state['T0']
    g = _scatter(acc, gap, len(state['keys']))
    n = _scatter(acc, np.ones_like(gap), len(state['keys']))[:, 0]
    return float((g ** 2 / np.maximum(n, 1e-9)[:, None]).sum())


def step_gradient(state, acc):
    """One step's share of the objective's gradient, on the deviations (n_map, N_OFF) and on the
    shared offsets (n_central, N_OFF): the data part, free minus native, plus this step's share of
    each prior's pull, zero where not trainable."""
    lam_d, lam_q = _lambdas(state)
    g = data_gradient(state, acc)
    n = state['steps_per_round']
    return (state['trainable'] * (g - lam_d * (state['deviation'] - state['deviation0']) / n),
            state['pool_trainable'] * (_collect(state, g) - lam_q * (state['pooled'] - state['pooled0']) / n))


def step_record(state, step_train, step_held):
    """What a step keeps for the record (rama_step.npz)."""
    grad, grad_pooled = step_gradient(state, step_train)
    def gap(acc, dse):
        k = acc['dse'] == dse
        return _scatter(dict(acc, m=acc['m'][k]), acc['wg'][k, None] * acc['g'][k], len(state['keys']))
    return dict(grad=grad, grad_pooled=grad_pooled, train_n=step_train['n'], held_n=step_held['n'],
                train_gap=gap(step_train, False), held_gap=gap(step_held, False),
                train_gap_dse=gap(step_train, True), held_gap_dse=gap(step_held, True))


def movable(state):
    """The (map, basin) depths that can move: a trainable deviation, or a shared offset reaching the map."""
    return state['trainable'] | (state['pool_member'][:, None] & state['pool_trainable'][state['keys'][:, 0]])


def update(state, acc_train, acc_held):
    """One round's damped Newton step. Returns the step on the maps' offsets and the round's summary,
    which reports the held-out proteins' map-level gap before and after the step's predicted response."""
    dq, dd = newton_step(state, acc_train)
    dq, dd = ETA * dq, ETA * dd
    step = _spread(state, dq) + dd
    held_before = map_level_gap(state, acc_held)
    held_after = map_level_gap(state, acc_held, step)
    train_before = map_level_gap(state, acc_train)
    state['pooled'] = state['pooled'] + dq
    state['deviation'] = state['deviation'] + dd
    state['offset'] = _spread(state, state['pooled']) + state['deviation']
    state['round'] += 1
    return step, dict(reads_train=acc_train['n'], reads_held=acc_held['n'],
                      train_gap=train_before / max(acc_train['n'], 1.),
                      held_gap=held_before / max(acc_held['n'], 1.),
                      held_left=held_after / max(held_before, 1e-30),
                      step_rms=float(np.sqrt((step[movable(state)] ** 2).mean())),
                      step_max=float(np.abs(step).max()))


def offset_summary(state):
    """Offsets by basin (rms over the depths that can move), counts, glycine's GLY|X alpha_R and
    alpha_L means for comparison with pre30's pooled pair, and the shared offsets by basin (rms over
    the trainable ones) with glycine's own."""
    c, t, q, tq = state['offset'], movable(state), state['pooled'], state['pool_trainable']
    gly = [k for k, (cc, d, n) in enumerate(state['keys']) if state['restype'][cc] == 'GLY'
           and state['restype'][n] != 'GLY' and not (d == state['right'] and state['restype'][n] == 'PRO')]
    g = state['ridx']['GLY']
    return dict(n_trainable=n_param(state), n_above_01=int((np.abs(c) > 0.1).sum()),
                rms=[float(np.sqrt((c[t[:, b], b] ** 2).mean())) if t[:, b].any() else 0. for b in range(N_OFF)],
                gly_aR=float(c[gly, 0].mean()), gly_aL=float(c[gly, 1].mean()), max=float(np.abs(c).max()),
                pool_rms=[float(np.sqrt((q[tq[:, b], b] ** 2).mean())) if tq[:, b].any() else 0. for b in range(N_OFF)],
                pool_gly_aR=float(q[g, 0]), pool_gly_aL=float(q[g, 1]))


def round_line(h):
    """A round's line in rama_rounds.txt."""
    return ('round %2i  reads %6.0f / %5.0f held out  map-level gap %.5f / held out %.5f  held-out '
            'gap left after the step %.4f  step rms %.4f max %.4f  offsets rms %s  |c| > 0.1: %i of %i  '
            'GLY|X aR %+.4f aL %+.4f  shared rms %s  GLY shared aR %+.4f aL %+.4f\n'
            % (h['round'], h['reads_train'], h['reads_held'], h['train_gap'], h['held_gap'],
               h['held_left'], h['step_rms'], h['step_max'],
               ' '.join('%s %.4f' % (b, v) for b, v in zip(BASINS, h['rms'])), h['n_above_01'],
               h['n_trainable'], h['gly_aR'], h['gly_aL'],
               ' '.join('%s %.4f' % (b, v) for b, v in zip(BASINS, h['pool_rms'])),
               h['pool_gly_aR'], h['pool_gly_aL']))


def describe(state):
    """One line for the trainer's parameter print and check_step.py."""
    o = offset_summary(state)
    if state['mode'] == 'graded':
        widths = ('widths unset' if state['support_full'] is None else 'sigma %.2f at %g+ native sites, %.3f at none'
                  % (state['sigma_full'], state['support_full'], state['sigma_full'] / np.sqrt(state['support_full'])))
        if state.get('thin_sites') is not None:
            widths += ', at most %.3f under %g sites' % (state['thin_sigma'], state['thin_sites'])
    elif state['mode'] == 'pooled':
        widths = 'sigma %.2f, shared %.2f' % (sigma(state), SIGMA_POOL)
    else:
        widths = 'sigma %.2f' % sigma(state)
    return ('round %i, mode %s, %s: %i trainable depths on %i coil maps, %i with |c| > 0.1, '
            'max |c| %.4f; rms by basin %s; GLY|X mean alpha_R %+.4f alpha_L %+.4f; shared GLY alpha_R %+.4f '
            'alpha_L %+.4f'
            % (state['round'], state['mode'], widths, o['n_trainable'], len(state['keys']),
               o['n_above_01'], o['max'], ' '.join('%s %.4f' % (b, v) for b, v in zip(BASINS, o['rms'])),
               o['gly_aR'], o['gly_aL'], o['pool_gly_aR'], o['pool_gly_aL']))
