#!/usr/bin/env python
"""M4: Experimental thermodynamic target objectives via exact Boltzmann / DiffTRe reweighting
(`upside4.md` 3 Pillar 3, `upside3.md` 8.2, 8.4, 8.6).

Pure NumPy/SciPy module (zero `torch`, zero C++/CUDA engine changes) implementing the three experimental
targets in user priority order so each can be switched on **one at a time** inside `train_stage_a.py`
(`upside3.md` 2.2 accumulation rule):

1. **`H5` (mHDX-MS opening free energies, Ferrari et al. 2026):**
   Uses a **frozen** physical open-state estimator (`FrozenHDXOpenEstimator`) decoupled from trainable
   `stage_a` burial weights so training cannot cheat by redefining "open" or rescaling `T`:
       p_i(theta) = <O_i>_w,    dG_op,i(theta) = -T * ln(p_i / (1 - p_i))
       d(dG_op,i)/dtheta = +Cov_w(O_i, dE/dtheta) / (p_i * (1 - p_i)).

2. **`N3` (Global folding stability & mutant ddG, Tsuboyama et al. 2023):**
   Unfolding free energy `dG_u(theta) = F_unf(theta) - F_nat(theta)` (positive = stably folded):
       d(dG_u)/dtheta = <dE/dtheta>_unf - <dE/dtheta>_nat.

3. **`I1` (IDR SAXS radius of gyration, holding out the 14-sequence B0 panel):**
   Fluctuation-response gradient of CA radius of gyration:
       d<R_g>/dtheta = -(1 / T) * Cov_w(R_g, dE/dtheta).
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, Optional, Sequence, Tuple

import numpy as np


# ---------------------------------------------------------------------------
# Exact Boltzmann reweighting utilities
# ---------------------------------------------------------------------------
def ca_radius_of_gyration(pos: np.ndarray, atoms_per_res: int = 3) -> np.ndarray:
    """CA radius of gyration in Angstroms for a frame `(n_atom, 3)` or trajectory `(n_frame, n_atom, 3)`."""
    arr = np.asarray(pos, dtype=np.float64)
    single = arr.ndim == 2
    if single:
        arr = arr[None, :, :]
    ca = arr[:, 1::atoms_per_res, :]  # (S, N_res, 3)
    centered = ca - ca.mean(axis=1, keepdims=True)
    rg = np.sqrt(np.mean(np.sum(centered * centered, axis=-1), axis=-1))
    return float(rg[0]) if single else rg


def boltzmann_weights(delta_e: np.ndarray, temperature: float) -> Tuple[np.ndarray, float]:
    """Normalized reweighting weights `w_s propto exp(-delta_e_s / T)` and Kish effective sample size."""
    if not (temperature > 0.0):
        raise ValueError(f"temperature must be positive, got {temperature}")
    de = np.asarray(delta_e, dtype=np.float64)
    if not np.all(np.isfinite(de)):
        raise ValueError("non-finite energy difference in boltzmann_weights")
    x = -de / float(temperature)
    x -= np.max(x)
    w = np.exp(x)
    w /= np.sum(w)
    n_eff = float(1.0 / np.sum(w * w))
    return w, n_eff


def reweighted_free_energy_shift(delta_e: np.ndarray, base_weights: np.ndarray, temperature: float) -> float:
    """Exact Zwanzig free-energy shift `dF = -T * ln(sum_s w0_s * exp(-delta_e_s / T))`."""
    de = np.asarray(delta_e, dtype=np.float64)
    w0 = np.asarray(base_weights, dtype=np.float64)
    w0 = w0 / np.sum(w0)
    x = -de / float(temperature)
    xmax = float(np.max(x))
    return float(-temperature * (xmax + math.log(float(np.sum(w0 * np.exp(x - xmax))))))


# ---------------------------------------------------------------------------
# I1: IDR SAXS Rg fluctuation-response loss & gradient
# ---------------------------------------------------------------------------
def idr_rg_loss_and_grad(
    rg_frames: np.ndarray,
    grads: np.ndarray,
    weights: np.ndarray,
    temperature: float,
    rg_exp: float,
    sigma_rg: float = 0.5,
) -> Dict[str, object]:
    """Compute squared-error loss `0.5 * ((<Rg> - Rg_exp) / sigma_rg)^2` and exact gradient w.r.t. theta.

    Uses the exact fluctuation-response identity:
        d<Rg>/dtheta = -(1 / T) * sum_s w_s * (Rg_s - <Rg>) * (dE_s / dtheta).
    """
    if not (temperature > 0.0) or not (sigma_rg > 0.0):
        raise ValueError("temperature and sigma_rg must be positive")
    rg = np.asarray(rg_frames, dtype=np.float64)
    g = np.asarray(grads, dtype=np.float64)
    w = np.asarray(weights, dtype=np.float64)
    w = w / np.sum(w)

    rg_mean = float(np.dot(w, rg))
    cov = np.einsum("s,sp->p", w * (rg - rg_mean), g)
    grad_rg = -(1.0 / float(temperature)) * cov

    residual = rg_mean - float(rg_exp)
    loss = 0.5 * (residual / float(sigma_rg)) ** 2
    grad_loss = (residual / (float(sigma_rg) ** 2)) * grad_rg
    return dict(
        loss=float(loss),
        grad=grad_loss,
        rg_mean=rg_mean,
        grad_rg=grad_rg,
        residual=residual,
    )


# ---------------------------------------------------------------------------
# N3: Tsuboyama global stability dG_fold (and mutant ddG) loss & gradient
# ---------------------------------------------------------------------------
def tsuboyama_dg_loss_and_grad(
    dg_calc: float,
    grads_nat: np.ndarray,
    weights_nat: np.ndarray,
    grads_unf: np.ndarray,
    weights_unf: np.ndarray,
    dg_exp: float,
    sigma_dg: float = 0.5,
) -> Dict[str, object]:
    """Compute squared-error stability loss `0.5 * ((dG_calc - dG_exp) / sigma_dg)^2` and exact gradient.

    Sign convention: `dG_u = F_unf - F_nat` (positive for a stably folded protein), so
        d(dG_u)/dtheta = <dE/dtheta>_unf - <dE/dtheta>_nat.
    """
    if not (sigma_dg > 0.0):
        raise ValueError("sigma_dg must be positive")
    wn = np.asarray(weights_nat, dtype=np.float64); wn = wn / np.sum(wn)
    wu = np.asarray(weights_unf, dtype=np.float64); wu = wu / np.sum(wu)
    gn = np.einsum("s,sp->p", wn, np.asarray(grads_nat, dtype=np.float64))
    gu = np.einsum("s,sp->p", wu, np.asarray(grads_unf, dtype=np.float64))
    grad_dg = gu - gn

    residual = float(dg_calc) - float(dg_exp)
    loss = 0.5 * (residual / float(sigma_dg)) ** 2
    grad_loss = (residual / (float(sigma_dg) ** 2)) * grad_dg
    return dict(
        loss=float(loss),
        grad=grad_loss,
        dg_calc=float(dg_calc),
        grad_dg=grad_dg,
        residual=residual,
    )


def tsuboyama_ddg_loss_and_grad(
    dg_wt_calc: float,
    grad_dg_wt: np.ndarray,
    dg_mut_calc: float,
    grad_dg_mut: np.ndarray,
    ddg_exp: float,
    sigma_ddg: float = 0.5,
) -> Dict[str, object]:
    """Mutant stability change `ddG = dG_u(mut) - dG_u(wt)` squared-error loss and exact gradient."""
    if not (sigma_ddg > 0.0):
        raise ValueError("sigma_ddg must be positive")
    ddg_calc = float(dg_mut_calc) - float(dg_wt_calc)
    grad_ddg = np.asarray(grad_dg_mut, dtype=np.float64) - np.asarray(grad_dg_wt, dtype=np.float64)
    residual = ddg_calc - float(ddg_exp)
    loss = 0.5 * (residual / float(sigma_ddg)) ** 2
    grad_loss = (residual / (float(sigma_ddg) ** 2)) * grad_ddg
    return dict(
        loss=float(loss),
        grad=grad_loss,
        ddg_calc=ddg_calc,
        grad_ddg=grad_ddg,
        residual=residual,
    )


# ---------------------------------------------------------------------------
# H5: mHDX-MS opening free energies with a FROZEN physical open-state estimator
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class FrozenHDXOpenEstimator:
    """Frozen geometric open-state indicator (`upside4.md` 3 Pillar 3 H5).

    Strictly decoupled from trainable `stage_a` burial weights so optimization cannot cheat by redefining
    what counts as an "open" amide. An amide `i` is protected when it has either a backbone H-bond
    (`hbond_prob[i] >= hbond_cut`) or high heavy-atom CA burial (`n_burial[i] >= burial_cut`), with smooth
    sigmoid transitions so per-frame `O_i(x) in (0, 1)` is purely a fixed function of coordinates `x`.
    """
    burial_r0_ang: float = 8.0
    burial_inv_width: float = 1.0
    burial_cut: float = 4.0
    burial_sharpness: float = 1.5
    hbond_cut: float = 0.5
    hbond_sharpness: float = 8.0

    def open_indicator(
        self,
        pos: np.ndarray,
        hbond_donor_prob: Optional[np.ndarray] = None,
        atoms_per_res: int = 3,
    ) -> np.ndarray:
        """Compute frozen per-residue open indicator `O_i in (0, 1)` for a frame `(n_atom, 3)` or
        trajectory `(n_frame, n_atom, 3)`. Returns `(n_frame, n_res)` (or `(n_res,)` for a single frame)."""
        arr = np.asarray(pos, dtype=np.float64)
        single = arr.ndim == 2
        if single:
            arr = arr[None, :, :]
        ca = arr[:, 1::atoms_per_res, :]  # (S, L, 3)
        S, L, _ = ca.shape

        # Fixed CA-CA burial count excluding |i - j| <= 2
        diff = ca[:, :, None, :] - ca[:, None, :, :]
        dist = np.sqrt(np.sum(diff * diff, axis=-1) + 1e-12)
        idx = np.arange(L)
        non_local = np.abs(idx[:, None] - idx[None, :]) > 2
        z_r = (dist - self.burial_r0_ang) * self.burial_inv_width
        contact = np.where(non_local[None, :, :], 1.0 / (1.0 + np.exp(np.clip(z_r, -40.0, 40.0))), 0.0)
        n_burial = np.sum(contact, axis=-1)  # (S, L)

        # Open w.r.t. burial: sigmoid((burial_cut - n_burial) * sharpness)
        open_burial = 1.0 / (1.0 + np.exp(np.clip((n_burial - self.burial_cut) * self.burial_sharpness, -40.0, 40.0)))

        if hbond_donor_prob is not None:
            hb = np.asarray(hbond_donor_prob, dtype=np.float64)
            if hb.ndim == 1:
                hb = hb[None, :]
            open_hb = 1.0 / (1.0 + np.exp(np.clip((hb - self.hbond_cut) * self.hbond_sharpness, -40.0, 40.0)))
            open_ind = open_burial * open_hb
        else:
            open_ind = open_burial

        return open_ind[0] if single else open_ind


def hdx_opening_loss_and_grad(
    open_indicators: np.ndarray,
    grads: np.ndarray,
    weights: np.ndarray,
    temperature: float,
    dg_op_exp: np.ndarray,
    sigma_dg: np.ndarray,
    site_mask: Optional[np.ndarray] = None,
) -> Dict[str, object]:
    """Compute mHDX-MS opening free-energy loss `0.5 * mean_i ((dG_op,i - dG_exp,i) / sigma_i)^2` and
    exact gradient w.r.t. theta.

    Uses the exact identity (note the cancellation of `-1/T` and `-T`):
        dG_op,i(theta) = -T * ln(p_i / (1 - p_i)),    p_i = <O_i>_w
        d(dG_op,i)/dtheta = +Cov_w(O_i, dE/dtheta) / (p_i * (1 - p_i)).
    """
    if not (temperature > 0.0):
        raise ValueError("temperature must be positive")
    O = np.asarray(open_indicators, dtype=np.float64)  # (S, N_site)
    g = np.asarray(grads, dtype=np.float64)            # (S, P)
    w = np.asarray(weights, dtype=np.float64)
    w = w / np.sum(w)
    exp_arr = np.asarray(dg_op_exp, dtype=np.float64)
    sig_arr = np.asarray(sigma_dg, dtype=np.float64)

    n_site = O.shape[1]
    mask = np.ones(n_site, dtype=bool) if site_mask is None else np.asarray(site_mask, dtype=bool)
    active = np.flatnonzero(mask)
    if len(active) == 0:
        raise ValueError("hdx_opening_loss_and_grad requires at least one active site")

    p_open = np.einsum("s,si->i", w, O)
    if np.any(p_open[active] <= 0.0) or np.any(p_open[active] >= 1.0):
        raise ValueError(f"active HDX site has degenerate p_open in {{0, 1}}: {p_open[active]}")

    dg_op = -float(temperature) * np.log(p_open / (1.0 - p_open))

    # Accumulate per-site exact gradient: +Cov_w(O_i, g) / (p_i * (1 - p_i))
    loss = 0.0
    grad_total = np.zeros(g.shape[1], dtype=np.float64)
    grad_dg_sites = np.zeros((n_site, g.shape[1]), dtype=np.float64)
    inv_n = 1.0 / len(active)
    for i in active:
        cov_i = np.einsum("s,sp->p", w * (O[:, i] - p_open[i]), g)
        grad_dg_i = cov_i / (p_open[i] * (1.0 - p_open[i]))
        grad_dg_sites[i] = grad_dg_i
        res_i = dg_op[i] - exp_arr[i]
        s2 = float(sig_arr[i]) ** 2
        loss += 0.5 * inv_n * (res_i * res_i) / s2
        grad_total += inv_n * (res_i / s2) * grad_dg_i

    return dict(
        loss=float(loss),
        grad=grad_total,
        p_open=p_open,
        dg_op=dg_op,
        grad_dg_sites=grad_dg_sites,
    )
