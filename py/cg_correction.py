#!/usr/bin/env python
"""Stage A zero-initialized radial correction layer for CG-DM / CG-AA spline tables (`upside4.md` 3 Pillar 2).

The reference force field's `/table` datasets stay immutable on disk.  All learned pair corrections live
in the matching `/correction` datasets of `sidechain_pair.h5` (`short/f0b`, `short/f4b`, `long`) and
`bb_sc.h5` (`correction`).  Because every stored form is strictly linear in its radial B-spline
coefficients, training radial coefficients only (with angular tables held at the physical CG fit) makes

    V_runtime = V_CG_ref + dV_theta

exact at every pose, gives nonzero gradients at exact zero initialization, and leaves the reference core
(`knots 0..inner_freeze-1`, r <= 1.4 A) and cutoff zero/slope continuity (`knots n-3..n-1`) intact.

Homotypic F4b pairs tie paired products `(2m, 2m+1)` so `CGShortPairInteraction::is_compatible` stays
exact under every optimizer update.
"""
from __future__ import annotations

import shutil
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import h5py
import numpy as np

from cg_pair_config import (
    N_KNOT_AZIMUTH,
    N_KNOT_COSINE,
    N_KNOT_RADIAL_BB,
    N_KNOT_RADIAL_LONG,
    N_KNOT_RADIAL_SHORT,
    N_PARAM_BB_SINGLE,
    N_PARAM_BB_TRIPLET,
    N_PARAM_LONG,
    N_PARAM_SHORT,
    N_PRODUCT_BB,
    N_PRODUCT_SHORT,
    PRODUCT_WIDTH_BB,
    PRODUCT_WIDTH_SHORT,
)

INNER_FREEZE = 3   # knots 0, 1, 2: preserves physical repulsive core (r <= 1.4 A) and c[0] == c[2]
OUTER_FREEZE = 3   # knots n-3, n-2, n-1: preserves exact 0 value and 0 slope at r_cut


def _free_radial_offsets(n_knot: int, n_product: int, product_width: int,
                         inner_freeze: int = INNER_FREEZE) -> np.ndarray:
    """Offsets within one stored row (without slot 0) of trainable radial spline knots."""
    hi = n_knot - OUTER_FREEZE
    if hi <= inner_freeze:
        raise ValueError(f"no free radial knots for n_knot={n_knot}, inner_freeze={inner_freeze}")
    free = np.arange(inner_freeze, hi, dtype=np.int64)
    offsets = [free]  # isotropic radial table
    for k in range(n_product):
        base = n_knot + k * product_width
        offsets.append(base + free)
    return np.concatenate(offsets)


def _short_f0b_offsets(inner_freeze: int = INNER_FREEZE) -> np.ndarray:
    # F0b stored row: [c_iso (12), c_rad0 (12), polar_a (15), polar_b (15)]
    return _free_radial_offsets(N_KNOT_RADIAL_SHORT, 1, N_KNOT_RADIAL_SHORT + 2 * N_KNOT_COSINE, inner_freeze)


def _short_f4b_offsets(inner_freeze: int = INNER_FREEZE) -> np.ndarray:
    # F4b stored row: [c_iso (12), 8 x (c_rad (12), polar_a (15), polar_b (15), twist (15), az_a (12), az_b (12))]
    return _free_radial_offsets(N_KNOT_RADIAL_SHORT, N_PRODUCT_SHORT, PRODUCT_WIDTH_SHORT, inner_freeze)


def _long_offsets(inner_freeze: int = INNER_FREEZE) -> np.ndarray:
    # Long stored row: [c_iso (27), c_rad0 (27), polar_a (15), polar_b (15)]
    return _free_radial_offsets(N_KNOT_RADIAL_LONG, 1, N_KNOT_RADIAL_LONG, inner_freeze)


def _bb_sc_offsets(inner_freeze: int = INNER_FREEZE) -> np.ndarray:
    # BB-SC stored row: [c_iso (24), 4 x (c_rad (24), polar (15), az (12))]
    return _free_radial_offsets(N_KNOT_RADIAL_BB, N_PRODUCT_BB, PRODUCT_WIDTH_BB, inner_freeze)


class CGPairCorrectionLayout:
    """Exact bijection between the flat trainable radial correction vector and the `.h5` `/correction` arrays."""

    def __init__(self, pair_h5_path, bb_sc_h5_path=None, inner_freeze: int = INNER_FREEZE):
        self.pair_h5_path = Path(pair_h5_path)
        self.bb_sc_h5_path = Path(bb_sc_h5_path) if bb_sc_h5_path is not None else None
        self.inner_freeze = int(inner_freeze)

        with h5py.File(self.pair_h5_path, "r") as h5:
            self.beads = [x.decode("ascii") for x in h5["bead_order"][:]]
            self.residues = [x.decode("ascii") for x in h5["residue_order"][:]]
            self.f0b_pairs = h5["short/f0b/bead_pair"][:].astype(np.int64)
            self.f4b_pairs = h5["short/f4b/bead_pair"][:].astype(np.int64)
            self.long_pairs = h5["long/residue_pair"][:].astype(np.int64)

        self.n_bead = len(self.beads)
        self.n_res = len(self.residues)

        self.off_f0b = _short_f0b_offsets(self.inner_freeze)
        self.off_f4b = _short_f4b_offsets(self.inner_freeze)
        self.off_long = _long_offsets(self.inner_freeze)
        self.off_bb = _bb_sc_offsets(self.inner_freeze)

        # For homotypic F4b pairs (i == j), products (2m, 2m+1) share one radial correction so exchange
        # symmetry in `CGShortPairInteraction::is_compatible` holds identically after every update.
        n_free_r = N_KNOT_RADIAL_SHORT - self.inner_freeze - OUTER_FREEZE
        self.n_free_r_short = n_free_r
        self.f4b_is_homo = (self.f4b_pairs[:, 0] == self.f4b_pairs[:, 1])

        # Slice bookkeeping in flat theta
        pos = 0
        self.slice_f0b = slice(pos, pos + len(self.f0b_pairs) * len(self.off_f0b))
        pos = self.slice_f0b.stop

        # F4b row parameter counts: heterotypic has (1 + 8)*n_free_r, homotypic has (1 + 4)*n_free_r
        self.f4b_row_starts = np.empty(len(self.f4b_pairs) + 1, dtype=np.int64)
        self.f4b_row_starts[0] = pos
        for idx, is_h in enumerate(self.f4b_is_homo):
            stride = (1 + N_PRODUCT_SHORT // 2) * n_free_r if is_h else (1 + N_PRODUCT_SHORT) * n_free_r
            self.f4b_row_starts[idx + 1] = self.f4b_row_starts[idx] + stride
        self.slice_f4b = slice(pos, int(self.f4b_row_starts[-1]))
        pos = self.slice_f4b.stop

        self.slice_long = slice(pos, pos + len(self.long_pairs) * len(self.off_long))
        pos = self.slice_long.stop

        self.bb_types: List[str] = []
        self.bb_unique_triplets: List[Tuple[int, int, int]] = []
        if self.bb_sc_h5_path is not None:
            with h5py.File(self.bb_sc_h5_path, "r") as h5:
                self.bb_types = [x.decode("ascii") for x in h5["bb_type_order"][:]]
                triplets = h5["residue_bb_triplets"][:]
                for trip in triplets:
                    key = (int(trip[0]), int(trip[1]), int(trip[2]))
                    if key not in self.bb_unique_triplets:
                        self.bb_unique_triplets.append(key)
            n_bb = len(self.bb_types) * self.n_bead * len(self.off_bb)
            self.slice_bb = slice(pos, pos + n_bb)
            pos = self.slice_bb.stop
        else:
            self.slice_bb = slice(pos, pos)

        self.size = pos

    def zeros(self) -> np.ndarray:
        return np.zeros(self.size, dtype=np.float64)

    def pack(self, pair_h5_path=None, bb_sc_h5_path=None) -> np.ndarray:
        """Read `/correction` datasets into the flat trainable radial vector."""
        p_path = Path(pair_h5_path) if pair_h5_path is not None else self.pair_h5_path
        b_path = Path(bb_sc_h5_path) if bb_sc_h5_path is not None else self.bb_sc_h5_path
        theta = self.zeros()
        n_r = self.n_free_r_short

        with h5py.File(p_path, "r") as h5:
            c_f0b = h5["short/f0b/correction"][:].astype(np.float64)
            theta[self.slice_f0b] = c_f0b[:, self.off_f0b].ravel()

            c_f4b = h5["short/f4b/correction"][:].astype(np.float64)
            for idx, is_h in enumerate(self.f4b_is_homo):
                s0, s1 = int(self.f4b_row_starts[idx]), int(self.f4b_row_starts[idx + 1])
                row_vals = c_f4b[idx, self.off_f4b]
                if is_h:
                    # [c_iso, prod0, prod2, prod4, prod6]
                    parts = [row_vals[:n_r]]
                    for m in range(N_PRODUCT_SHORT // 2):
                        p_even = row_vals[(1 + 2 * m) * n_r : (2 + 2 * m) * n_r]
                        p_odd = row_vals[(2 + 2 * m) * n_r : (3 + 2 * m) * n_r]
                        parts.append(0.5 * (p_even + p_odd))
                    theta[s0:s1] = np.concatenate(parts)
                else:
                    theta[s0:s1] = row_vals

            c_long = h5["long/correction"][:].astype(np.float64)
            theta[self.slice_long] = c_long[:, self.off_long].ravel()

        if self.bb_sc_h5_path is not None and b_path is not None:
            with h5py.File(b_path, "r") as h5:
                c_bb = h5["correction"][:].astype(np.float64)
                theta[self.slice_bb] = c_bb[:, :, self.off_bb].ravel()

        return theta

    def write(self, theta: np.ndarray, out_pair_h5, out_bb_sc_h5=None) -> None:
        """Copy reference `.h5` files (keeping `/table` bitwise identical) and write `/correction` from `theta`."""
        theta = np.asarray(theta, dtype=np.float64)
        if theta.shape != (self.size,):
            raise ValueError(f"theta shape {theta.shape} != ({self.size},)")
        n_r = self.n_free_r_short

        out_pair = Path(out_pair_h5)
        out_pair.parent.mkdir(parents=True, exist_ok=True)
        if out_pair.resolve() != self.pair_h5_path.resolve():
            shutil.copyfile(self.pair_h5_path, out_pair)

        with h5py.File(out_pair, "r+") as h5:
            c_f0b = np.zeros_like(h5["short/f0b/table"][:], dtype=np.float32)
            c_f0b[:, self.off_f0b] = theta[self.slice_f0b].reshape(len(self.f0b_pairs), len(self.off_f0b)).astype(np.float32)
            h5["short/f0b/correction"][:] = c_f0b

            c_f4b = np.zeros_like(h5["short/f4b/table"][:], dtype=np.float32)
            for idx, is_h in enumerate(self.f4b_is_homo):
                s0, s1 = int(self.f4b_row_starts[idx]), int(self.f4b_row_starts[idx + 1])
                v = theta[s0:s1]
                if is_h:
                    expanded = [v[:n_r]]
                    for m in range(N_PRODUCT_SHORT // 2):
                        pm = v[(1 + m) * n_r : (2 + m) * n_r]
                        expanded.append(pm)
                        expanded.append(pm)
                    c_f4b[idx, self.off_f4b] = np.concatenate(expanded).astype(np.float32)
                else:
                    c_f4b[idx, self.off_f4b] = v.astype(np.float32)
            h5["short/f4b/correction"][:] = c_f4b

            c_long = np.zeros_like(h5["long/table"][:], dtype=np.float32)
            c_long[:, self.off_long] = theta[self.slice_long].reshape(len(self.long_pairs), len(self.off_long)).astype(np.float32)
            h5["long/correction"][:] = c_long

        if self.bb_sc_h5_path is not None and out_bb_sc_h5 is not None:
            out_bb = Path(out_bb_sc_h5)
            out_bb.parent.mkdir(parents=True, exist_ok=True)
            if out_bb.resolve() != self.bb_sc_h5_path.resolve():
                shutil.copyfile(self.bb_sc_h5_path, out_bb)
            with h5py.File(out_bb, "r+") as h5:
                c_bb = np.zeros_like(h5["table"][:], dtype=np.float32)
                c_bb[:, :, self.off_bb] = theta[self.slice_bb].reshape(
                    len(self.bb_types), self.n_bead, len(self.off_bb)).astype(np.float32)
                h5["correction"][:] = c_bb

    def project_engine_grad(self, engine) -> np.ndarray:
        """Project `engine.get_param_deriv()` from `cg_pair_short`, `cg_pair_long`, and `cg_bb_sc` onto `theta`."""
        grad = self.zeros()
        n_r = self.n_free_r_short

        # 1. cg_pair_short: dense (n_bead, n_bead, N_PARAM_SHORT); slot 0 is n_product, stored row starts at +1.
        # `InteractionGraph<symmetric=true>::get_param_deriv()` accumulates both `edge_param_deriv` into
        # (t1, t2) and `edge_param_deriv_exchanged` into (t2, t1). On radial slots (invariant under a <-> b):
        #   - for i != j: g[i, j] == g[j, i] == dE/dc_{i,j}, so 0.5*(g[i, j] + g[j, i]) == dE/dc_{i,j}.
        #   - for i == j: both writes land on (i, i), giving 2 * dE/dc_{i,i}, so 0.5*g[i, i] == dE/dc_{i,i}.
        g_short = engine.get_param_deriv((self.n_bead, self.n_bead, N_PARAM_SHORT), "cg_pair_short").astype(np.float64)
        g_f0b = np.empty((len(self.f0b_pairs), len(self.off_f0b)), dtype=np.float64)
        off_s_f0b = 1 + self.off_f0b
        for idx, (i, j) in enumerate(self.f0b_pairs):
            if i == j:
                g_f0b[idx] = 0.5 * g_short[i, i, off_s_f0b]
            else:
                g_f0b[idx] = 0.5 * (g_short[i, j, off_s_f0b] + g_short[j, i, off_s_f0b])
        grad[self.slice_f0b] = g_f0b.ravel()

        off_s_f4b = 1 + self.off_f4b
        for idx, (i, j) in enumerate(self.f4b_pairs):
            s0, s1 = int(self.f4b_row_starts[idx]), int(self.f4b_row_starts[idx + 1])
            if i == j:
                raw = 0.5 * g_short[i, i, off_s_f4b]
                parts = [raw[:n_r]]
                for m in range(N_PRODUCT_SHORT // 2):
                    g_even = raw[(1 + 2 * m) * n_r : (2 + 2 * m) * n_r]
                    g_odd = raw[(2 + 2 * m) * n_r : (3 + 2 * m) * n_r]
                    parts.append(g_even + g_odd)
                grad[s0:s1] = np.concatenate(parts)
            else:
                grad[s0:s1] = 0.5 * (g_short[i, j, off_s_f4b] + g_short[j, i, off_s_f4b])

        # 2. cg_pair_long: dense (n_res, n_res, N_PARAM_LONG); same symmetric InteractionGraph convention
        g_long_full = engine.get_param_deriv((self.n_res, self.n_res, N_PARAM_LONG), "cg_pair_long").astype(np.float64)
        g_long = np.empty((len(self.long_pairs), len(self.off_long)), dtype=np.float64)
        for idx, (i, j) in enumerate(self.long_pairs):
            if i == j:
                g_long[idx] = 0.5 * g_long_full[i, i, self.off_long]
            else:
                g_long[idx] = 0.5 * (g_long_full[i, j, self.off_long] + g_long_full[j, i, self.off_long])
        grad[self.slice_long] = g_long.ravel()

        # 3. cg_bb_sc: dense (n_unique_triplet, n_bead, 684) mapped back to (n_bb_type, n_bead, 228)
        if self.bb_sc_h5_path is not None:
            n_trip = len(self.bb_unique_triplets)
            g_bb_dense = engine.get_param_deriv((n_trip, self.n_bead, N_PARAM_BB_TRIPLET), "cg_bb_sc").astype(np.float64)
            g_bb = np.zeros((len(self.bb_types), self.n_bead, len(self.off_bb)), dtype=np.float64)
            for ti, (b0, b1, b2) in enumerate(self.bb_unique_triplets):
                for m, btype in enumerate((b0, b1, b2)):
                    slot_off = m * N_PARAM_BB_SINGLE + self.off_bb
                    g_bb[btype] += g_bb_dense[ti][:, slot_off]
            grad[self.slice_bb] = g_bb.ravel()

        return grad

    def diagnostics(self, theta: np.ndarray) -> Dict[str, float]:
        """Quantitative FF alignment diagnostic: L2 norms and per-knot RMS of dV_theta by group."""
        theta = np.asarray(theta, dtype=np.float64)
        def _stats(sl: slice) -> Tuple[float, float]:
            v = theta[sl]
            if len(v) == 0:
                return 0.0, 0.0
            l2 = float(np.linalg.norm(v))
            return l2, l2 / float(np.sqrt(len(v)))

        l2_all, rms_all = _stats(slice(0, self.size))
        l2_f0b, rms_f0b = _stats(self.slice_f0b)
        l2_f4b, rms_f4b = _stats(self.slice_f4b)
        l2_long, rms_long = _stats(self.slice_long)
        l2_bb, rms_bb = _stats(self.slice_bb)
        return dict(
            n_param=int(self.size),
            l2_total=l2_all, rms_total=rms_all,
            l2_short_f0b=l2_f0b, rms_short_f0b=rms_f0b,
            l2_short_f4b=l2_f4b, rms_short_f4b=rms_f4b,
            l2_long=l2_long, rms_long=rms_long,
            l2_bb_sc=l2_bb, rms_bb_sc=rms_bb,
            max_abs=float(np.abs(theta).max()) if self.size else 0.0,
        )
