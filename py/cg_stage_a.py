#!/usr/bin/env python
"""Zero-initialized Stage A many-body spline correction tables and gradient layout (`upside4.md` 3 Pillar 2).

One HDF5 file (`stage_a.h5`) holds the four Stage A many-body terms from `upside3.md` 8.3.5:

* `burial/` (`nonlinear_coupling_environment`): 1D clamped cubic B-spline per residue type over
  prior-weighted side-chain coverage (`n_coeff = 12` on `[0, 9]`), with `n_restype^2` untied weights
  (`D2b`, 400 independent weights for canonical 20 AAs).
* `d1_bb/` (`bb_burial_pairing_spline`): 2D clamped cubic B-spline `E(sc_coverage, hbond_pairing)`
  for donor NH (type 0) and acceptor CO (type 1), `12 x 6` knots over `cov in [0, 9]` and `pair in [0, 1]`.
* `d2_density/` (`cg_residue_density` + `cg_density_pair`): 2D clamped cubic B-spline `E(r_ij, N_bar)`
  over separation `r_ij in [0, 10.5] A` (17 knots at 0.7 A) and mean prior density `N_bar in [0, 6]`
  (6 knots at dN = 2.0), stored as immutable physical `table` (zero for CG-DM; two-limit burial mixing
  for CG-AA) plus trainable `correction`.
* `d3_hbond/` (`hbond_energy` per-type offsets): `(n_restype, 3)` offsets on `(E_alpha, E_beta, E_other)`
  with no secondary-structure cooperativity.

Every energy spline initializes to exact zero so `E_stage_a(theta = 0) == 0` identically while every
coefficient gradient is nonzero.
"""
from __future__ import annotations

import shutil
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import h5py
import numpy as np

from sidechain_cg import CANONICAL_RESIDUES

N_BURIAL_COEFF = 12
BURIAL_OFFSET = -1.0    # maps coverage [0, 9] -> spline coordinate [1, 10]
BURIAL_INV_DX = 1.0

N_D1_SITE_TYPE = 2      # 0 = NH donor, 1 = CO acceptor
N_D1_COV = 12
D1_COV_OFFSET = -1.0    # maps coverage [0, 9] -> [1, 10]
D1_COV_INV_DX = 1.0
N_D1_PAIR = 6
D1_PAIR_OFFSET = -1.0 / 3.0   # maps pairing [0, 1] -> [1, 4]
D1_PAIR_INV_DX = 3.0

N_D2_KNOT_R = 17        # (17 - 2) * 0.7 A = 10.5 A cutoff
N_D2_KNOT_N = 6         # (6 - 3) * 2.0 = 6.0 density units
N_D2_PARAM = N_D2_KNOT_R * N_D2_KNOT_N  # 102
D2_INNER_FREEZE = 3     # r <= 1.4 A core protected
D2_OUTER_FREEZE = 3     # r >= 10.5 A smooth zero value & slope

DEFAULT_COVERAGE_SC = np.array([8.0, 1.0, -0.1, 1.0], dtype=np.float32)
DEFAULT_COVERAGE_HB = np.array([6.0, 1.0, -0.1, 1.0], dtype=np.float32)


def write_zero_stage_a_h5(out_path, pair_table_path, restype_order=CANONICAL_RESIDUES) -> Path:
    """Create a zero-initialized `stage_a.h5` aligned to `pair_table_path`'s `residue_order`."""
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    restypes = list(restype_order)
    n_res = len(restypes)

    with h5py.File(str(pair_table_path), "r") as h5:
        cg_residues = [x.decode("ascii") for x in h5["residue_order"][:]]
        d2_pairs = h5["long/residue_pair"][:].astype(np.int32)
    n_pair = len(d2_pairs)

    cov_sc = np.tile(DEFAULT_COVERAGE_SC[None, None, :], (n_res, 1, 1))
    cov_hb = DEFAULT_COVERAGE_HB[None, None, :].copy()

    with h5py.File(str(out), "w") as h5:
        h5.create_dataset("restype_order", data=np.array([r.encode("ascii") for r in restypes]))
        h5.create_dataset("coverage_param_sc", data=cov_sc)
        h5.create_dataset("coverage_param_hb", data=cov_hb)

        g_b = h5.create_group("burial")
        ds = g_b.create_dataset("coeff", data=np.zeros((n_res, N_BURIAL_COEFF), dtype=np.float32))
        ds.attrs["offset"] = np.float32(BURIAL_OFFSET)
        ds.attrs["inv_dx"] = np.float32(BURIAL_INV_DX)
        g_b.create_dataset("weights", data=np.ones((n_res, n_res), dtype=np.float32))

        g_d1 = h5.create_group("d1_bb")
        ds = g_d1.create_dataset("coeff", data=np.zeros((N_D1_SITE_TYPE, N_D1_COV, N_D1_PAIR), dtype=np.float32))
        ds.attrs["cov_offset"] = np.float32(D1_COV_OFFSET)
        ds.attrs["cov_inv_dx"] = np.float32(D1_COV_INV_DX)
        ds.attrs["pair_offset"] = np.float32(D1_PAIR_OFFSET)
        ds.attrs["pair_inv_dx"] = np.float32(D1_PAIR_INV_DX)
        g_d1.create_dataset("weights", data=np.ones((n_res,), dtype=np.float32))

        g_d2 = h5.create_group("d2_density")
        g_d2.create_dataset("residue_order", data=np.array([r.encode("ascii") for r in cg_residues]))
        g_d2.create_dataset("residue_pair", data=d2_pairs)
        g_d2.create_dataset("table", data=np.zeros((n_pair, N_D2_KNOT_R, N_D2_KNOT_N), dtype=np.float32))
        g_d2.create_dataset("correction", data=np.zeros((n_pair, N_D2_KNOT_R, N_D2_KNOT_N), dtype=np.float32))
        g_d2.create_dataset("weights", data=np.ones((n_res, n_res), dtype=np.float32))

        g_d3 = h5.create_group("d3_hbond")
        g_d3.create_dataset("class_restype", data=np.array([r.encode("ascii") for r in restypes]))
        g_d3.create_dataset("offsets", data=np.zeros((n_res, 3), dtype=np.float32))

    return out


def d2_interaction_param(stage_a_path) -> Tuple[List[str], np.ndarray]:
    """Expand `(n_pair, 17, 6)` `table + correction` into the dense symmetric `(n_cg_res, n_cg_res, 102)` array."""
    with h5py.File(str(stage_a_path), "r") as h5:
        g = h5["d2_density"]
        residues = [x.decode("ascii") for x in g["residue_order"][:]]
        pairs = g["residue_pair"][:]
        base = g["table"][:]
        corr = g["correction"][:] if "correction" in g else np.zeros_like(base)
        if corr.shape != base.shape:
            raise ValueError(f"d2_density/correction shape {corr.shape} != table shape {base.shape}")
        if base.shape[1:] != (N_D2_KNOT_R, N_D2_KNOT_N):
            raise ValueError(f"d2_density/table grid {base.shape[1:]} != ({N_D2_KNOT_R}, {N_D2_KNOT_N})")
        tot = (base.astype("f8") + corr.astype("f8")).astype("f4").reshape(len(pairs), N_D2_PARAM)

    n_res = len(residues)
    param = np.zeros((n_res, n_res, N_D2_PARAM), dtype="f4")
    written = np.zeros((n_res, n_res), dtype=bool)
    for (i, j), row in zip(pairs, tot):
        param[i, j] = row
        written[i, j] = True
        if i != j:
            param[j, i] = row
            written[j, i] = True
    if not written.all():
        i, j = (int(x[0]) for x in np.nonzero(~written))
        raise ValueError(f"{stage_a_path}: missing d2_density pair ({residues[i]}, {residues[j]})")
    return residues, param


class CGStageALayout:
    """Exact bijection between the flat Stage A many-body correction vector and `stage_a.h5`."""

    def __init__(self, stage_a_path, train_weights: bool = False):
        self.stage_a_path = Path(stage_a_path)
        self.train_weights = bool(train_weights)

        with h5py.File(self.stage_a_path, "r") as h5:
            self.restypes = [x.decode("ascii") for x in h5["restype_order"][:]]
            self.n_restype = len(self.restypes)
            self.burial_shape = tuple(int(x) for x in h5["burial/coeff"].shape)
            self.d1_shape = tuple(int(x) for x in h5["d1_bb/coeff"].shape)
            self.d2_residues = [x.decode("ascii") for x in h5["d2_density/residue_order"][:]]
            self.d2_pairs = h5["d2_density/residue_pair"][:].astype(np.int64)
            self.d3_restypes = [x.decode("ascii") for x in h5["d3_hbond/class_restype"][:]]

        self.n_cg_res = len(self.d2_residues)
        self.d2_free_r = np.arange(D2_INNER_FREEZE, N_D2_KNOT_R - D2_OUTER_FREEZE, dtype=np.int64)
        self.n_d2_free_r = len(self.d2_free_r)

        pos = 0
        self.slice_burial_coeff = slice(pos, pos + int(np.prod(self.burial_shape)))
        pos = self.slice_burial_coeff.stop

        w_b_len = self.n_restype * self.n_restype if self.train_weights else 0
        self.slice_burial_weights = slice(pos, pos + w_b_len)
        pos = self.slice_burial_weights.stop

        self.slice_d1_coeff = slice(pos, pos + int(np.prod(self.d1_shape)))
        pos = self.slice_d1_coeff.stop

        w_d1_len = self.n_restype if self.train_weights else 0
        self.slice_d1_weights = slice(pos, pos + w_d1_len)
        pos = self.slice_d1_weights.stop

        self.slice_d2 = slice(pos, pos + len(self.d2_pairs) * self.n_d2_free_r * N_D2_KNOT_N)
        pos = self.slice_d2.stop

        self.slice_d3 = slice(pos, pos + len(self.d3_restypes) * 3)
        pos = self.slice_d3.stop

        self.size = pos

    def zeros(self) -> np.ndarray:
        return np.zeros(self.size, dtype=np.float64)

    def pack(self, path=None) -> np.ndarray:
        src = Path(path) if path is not None else self.stage_a_path
        theta = self.zeros()
        with h5py.File(src, "r") as h5:
            theta[self.slice_burial_coeff] = h5["burial/coeff"][:].astype(np.float64).ravel()
            if self.train_weights:
                theta[self.slice_burial_weights] = (h5["burial/weights"][:].astype(np.float64) - 1.0).ravel()
            theta[self.slice_d1_coeff] = h5["d1_bb/coeff"][:].astype(np.float64).ravel()
            if self.train_weights:
                theta[self.slice_d1_weights] = (h5["d1_bb/weights"][:].astype(np.float64) - 1.0).ravel()
            c_d2 = h5["d2_density/correction"][:].astype(np.float64)
            theta[self.slice_d2] = c_d2[:, self.d2_free_r, :].ravel()
            theta[self.slice_d3] = h5["d3_hbond/offsets"][:].astype(np.float64).ravel()
        return theta

    def write(self, theta: np.ndarray, out_path) -> None:
        theta = np.asarray(theta, dtype=np.float64)
        if theta.shape != (self.size,):
            raise ValueError(f"theta shape {theta.shape} != ({self.size},)")
        dst = Path(out_path)
        dst.parent.mkdir(parents=True, exist_ok=True)
        if dst.resolve() != self.stage_a_path.resolve():
            shutil.copyfile(self.stage_a_path, dst)

        with h5py.File(dst, "r+") as h5:
            h5["burial/coeff"][:] = theta[self.slice_burial_coeff].reshape(self.burial_shape).astype(np.float32)
            if self.train_weights:
                h5["burial/weights"][:] = (1.0 + theta[self.slice_burial_weights]).reshape(
                    self.n_restype, self.n_restype).astype(np.float32)
            h5["d1_bb/coeff"][:] = theta[self.slice_d1_coeff].reshape(self.d1_shape).astype(np.float32)
            if self.train_weights:
                h5["d1_bb/weights"][:] = (1.0 + theta[self.slice_d1_weights]).astype(np.float32)
            c_d2 = np.zeros((len(self.d2_pairs), N_D2_KNOT_R, N_D2_KNOT_N), dtype=np.float32)
            c_d2[:, self.d2_free_r, :] = theta[self.slice_d2].reshape(
                len(self.d2_pairs), self.n_d2_free_r, N_D2_KNOT_N).astype(np.float32)
            h5["d2_density/correction"][:] = c_d2
            h5["d3_hbond/offsets"][:] = theta[self.slice_d3].reshape(len(self.d3_restypes), 3).astype(np.float32)

    def project_engine_grad(self, engine) -> np.ndarray:
        grad = self.zeros()

        # 1. nonlinear_coupling_environment (burial + D2b weights)
        n_bc = int(np.prod(self.burial_shape))
        n_bw = self.n_restype * self.n_restype
        g_bur = engine.get_param_deriv((n_bc + n_bw,), "nonlinear_coupling_environment").astype(np.float64)
        grad[self.slice_burial_coeff] = g_bur[:n_bc]
        if self.train_weights:
            grad[self.slice_burial_weights] = g_bur[n_bc:]

        # 2. bb_burial_pairing_spline (D1)
        n_d1c = int(np.prod(self.d1_shape))
        g_d1 = engine.get_param_deriv((n_d1c + self.n_restype,), "bb_burial_pairing_spline").astype(np.float64)
        grad[self.slice_d1_coeff] = g_d1[:n_d1c]
        if self.train_weights:
            grad[self.slice_d1_weights] = g_d1[n_d1c:]

        # 3. cg_density_pair (D2) - symmetric InteractionGraph convention (same factor 0.5 as cg_pair_long)
        g_d2_full = engine.get_param_deriv(
            (self.n_cg_res, self.n_cg_res, N_D2_KNOT_R, N_D2_KNOT_N), "cg_density_pair"
        ).astype(np.float64)
        g_d2 = np.empty((len(self.d2_pairs), self.n_d2_free_r, N_D2_KNOT_N), dtype=np.float64)
        for idx, (i, j) in enumerate(self.d2_pairs):
            if i == j:
                g_d2[idx] = 0.5 * g_d2_full[i, i][self.d2_free_r]
            else:
                g_d2[idx] = 0.5 * (g_d2_full[i, j][self.d2_free_r] + g_d2_full[j, i][self.d2_free_r])
        grad[self.slice_d2] = g_d2.ravel()

        # 4. hbond_energy (D3 per-type offsets: parameters[12:])
        n_hb = 12 + 3 * len(self.d3_restypes)
        g_hb = engine.get_param_deriv((n_hb,), "hbond_energy").astype(np.float64)
        grad[self.slice_d3] = g_hb[12:]

        return grad

    def diagnostics(self, theta: np.ndarray) -> Dict[str, float]:
        theta = np.asarray(theta, dtype=np.float64)
        def _l2(sl: slice) -> float:
            return float(np.linalg.norm(theta[sl])) if sl.stop > sl.start else 0.0
        return dict(
            n_param=int(self.size),
            l2_total=float(np.linalg.norm(theta)),
            l2_burial=_l2(self.slice_burial_coeff),
            l2_d1=_l2(self.slice_d1_coeff),
            l2_d2=_l2(self.slice_d2),
            l2_d3=_l2(self.slice_d3),
            max_abs=float(np.abs(theta).max()) if self.size else 0.0,
        )
