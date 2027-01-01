#!/usr/bin/env python
"""M3a: CG-DM side-chain to backbone (BB-SC) spline tables from dry MARTINI.

    python py/cg_bb_sc_dm.py --force-field ff_3.0 --out parameters/cg_dm/bb_sc.h5 [--workers 8]
    python py/cg_bb_sc_dm.py --force-field ff_3.0 --gate parameters/cg_dm/bb_sc.h5

M2b (`upside4/findings.md` 4.27) measured that the absent BB-SC nonbonded interaction is the leading
structural defect of zero-correction CG-DM: side-chain beads reach 0.42 to 0.44 A of foreign backbone atoms
(8x to 10x the native's sub-3 A pair count, in every domain of both panels).

In dry MARTINI (`martinize.py` martini22, `dry_martini_v2.1.itp`), every residue carries one spherical
uncharged backbone bead `BB` (sigma = 0.47 nm = 4.7 A) whose bead type tracks backbone H-bond pairing:
  - standard residues (18): unpaired `P5` -> half-paired `Nda` -> fully paired `N0`
  - ALA:                    unpaired `P4` -> half-paired `N0`  -> fully paired `C5`
  - PRO:                    unpaired `Na` (= `Nda`) -> `N0`    -> fully paired `C5`
`Na`, `Nd`, and `Nda` have identical dry MARTINI nonbonded parameters against all 14 canonical side-chain
bead types, so five BB bead types (`P5`, `P4`, `Nda`, `N0`, `C5`) span the entire proteome.

Because `BB` is spherical, the Boltzmann-summed free energy F(r, cos_theta, phi) between a BB bead and a
framed side-chain rotamer state depends on only three pose coordinates:
  - r = |x_sc - x_bb|
  - cos_theta = u_sc . d_sc,   with u_sc = (x_bb - x_sc) / r
  - phi = atan2(u_sc . (d_sc x n_sc), u_sc . n_sc)

The spline form matches `src/cg_pair_interaction.h` and `py/cg_pair_forms.py` exactly:
    E(r, cos_theta, phi) = B(r).c_iso
        + sum_{k=0}^{K-1} (B(r).c_rad_k) * [env(r) * A_k(cos_theta) * P_tilde_k(cos_theta, phi)
                                            + (1 - env(r)) * m_k]
with K = 4 bounded products (`A_k`, `P_k` in [-1, 1]), `P_tilde_k = P_bar_k + sin^2(theta) * (P_k(phi) - P_bar_k)`,
`env(r) = core_envelope(r)` below 0.7 A, `m_k = <A_k> * P_bar_k`, and `cutoff = 15.4 A` (n_knot = 24,
exact zero at and past 15.4 A for every canonical side chain including ARG).
"""

from __future__ import annotations

import argparse
import math
import multiprocessing as mp
import time
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import h5py
import numpy as np
import torch
from scipy.special import logsumexp

from cg_pair_dm import bead_pair_parameters, dry_martini_pair_params, state_models
from cg_pair_forms import (
    ANGULAR_MEAN_WEIGHT,
    AZIMUTH_COEFFICIENTS,
    COSINE_COEFFICIENTS,
    KNOT_SPACING_ANG,
    AzimuthSpline,
    CosineSpline,
    RadialSpline,
    cardinal_cubic_basis,
    core_envelope,
    symmetrised_relative_entropy,
)
from dry_martini import pair_energy_kj_mol
from sidechain_cg import ANGSTROM_TO_NM, CANONICAL_RESIDUES
from upside_units import DRY_MARTINI_TEMPERATURE_K, energy_conversion_kj_per_eup, temperature_up

torch.set_default_dtype(torch.float64)

BB_TYPES: Tuple[str, ...] = ("P5", "P4", "Nda", "N0", "C5")
RESIDUE_BB_TRIPLET: Dict[str, Tuple[str, str, str]] = {
    **{r: ("P5", "Nda", "N0") for r in CANONICAL_RESIDUES},
    "ALA": ("P4", "N0", "C5"),
    "PRO": ("Nda", "N0", "C5"),
}

BB_SC_CUTOFF_ANG = 15.4
N_KNOT_RADIAL_BB = 24      # (24 - 2) * 0.7 A = 15.4 A
N_PRODUCT_BB = 4
PRODUCT_WIDTH_BB = N_KNOT_RADIAL_BB + COSINE_COEFFICIENTS + AZIMUTH_COEFFICIENTS   # 24 + 15 + 12 = 51
N_PARAM_BB = N_KNOT_RADIAL_BB + N_PRODUCT_BB * PRODUCT_WIDTH_BB                    # 24 + 4*51 = 228

SMOOTHNESS_WEIGHT = 1e-4
FIT_SEED = 20270101


def bb_radial() -> RadialSpline:
    radial = RadialSpline(BB_SC_CUTOFF_ANG)
    assert radial.coefficient_count == N_KNOT_RADIAL_BB
    return radial


def radial_slices_bb() -> List[slice]:
    """Slices of radial spline coefficients inside one stored 228-float BB-SC row."""
    out = [slice(0, N_KNOT_RADIAL_BB)]
    for k in range(N_PRODUCT_BB):
        start = N_KNOT_RADIAL_BB + k * PRODUCT_WIDTH_BB
        out.append(slice(start, start + N_KNOT_RADIAL_BB))
    return out


def eval_exact_bb_sc_grid(
    state_model: Dict[str, object],
    bb_type: str,
    r_ang: np.ndarray,
    cos_t: np.ndarray,
    phi: np.ndarray,
    pair_params: Dict[Tuple[str, str], Dict[str, float]],
    kbt_kj_mol: float,
) -> np.ndarray:
    """Exact dry MARTINI Boltzmann-summed free energy (kT) on tensor grid (R, C, P)."""
    beads = state_model["bead_positions_nm"]
    R, C, P = len(r_ang), len(cos_t), len(phi)
    if beads.shape[1] == 0:
        return np.zeros((R, C, P), dtype=np.float64)

    pos = beads - state_model["cg_bead_nm"][None, None, :]
    w = state_model["weight"]
    logw = np.log(w) - logsumexp(np.log(w))
    d_vec, n_vec = state_model["direction"], state_model["normal"]
    e2 = np.cross(d_vec, n_vec)
    local_beads = np.stack([
        np.einsum("cbi,i->cb", pos, n_vec),
        np.einsum("cbi,i->cb", pos, e2),
        np.einsum("cbi,i->cb", pos, d_vec),
    ], axis=-1)
    bp = bead_pair_parameters(
        state_model["bead_types"], state_model["bead_charges"], [bb_type], [0.0], pair_params
    )

    rr, cc, pp = np.meshgrid(r_ang * ANGSTROM_TO_NM, cos_t, phi, indexing="ij")
    sin_t = np.sqrt(np.maximum(0.0, 1.0 - cc * cc))
    bb_pos = np.stack([rr * sin_t * np.cos(pp), rr * sin_t * np.sin(pp), rr * cc], axis=-1).reshape(-1, 3)

    N = bb_pos.shape[0]
    out = np.empty(N, dtype=np.float64)
    for start in range(0, N, 4096):
        end = min(N, start + 4096)
        e_conf = np.zeros((end - start, len(w)), dtype=np.float64)
        for bi, _, sig, eps, qq in bp:
            diff = bb_pos[start:end, None, :] - local_beads[None, :, bi, :]
            dist = np.linalg.norm(diff, axis=-1)
            e_conf += pair_energy_kj_mol(dist, sig, eps, qq)
        out[start:end] = -logsumexp(logw[None, :] - e_conf / kbt_kj_mol, axis=1)
    return out.reshape(R, C, P)


def _grid_features(
    r_ang: np.ndarray, cos_t: np.ndarray, phi: np.ndarray, radial: RadialSpline
) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
    cosine = CosineSpline()
    azimuth = AzimuthSpline()
    Dr = radial.design(r_ang)
    Dc = cosine.design(cos_t)
    Da = azimuth.design(phi)
    sq = torch.tensor(np.clip(cos_t, -1.0, 1.0) ** 2, dtype=torch.float64)[:, None, None]
    Da_damped = (1.0 - sq) * Da[None, :, :] + sq / AZIMUTH_COEFFICIENTS
    env = torch.tensor(core_envelope(r_ang), dtype=torch.float64)
    return Dr, Dc, Da_damped, env


def stored_bb_sc_energy(
    coeffs: np.ndarray,
    r_ang: np.ndarray,
    cos_t: np.ndarray,
    phi: np.ndarray,
) -> np.ndarray:
    """Evaluate a stored 228-float BB-SC row at arbitrary (r_ang, cos_t, phi) arrays of matching shape.

    This is the exact energy contract that the C++ and CUDA `CGBBSCInteraction` kernel must match.
    """
    coeffs = np.asarray(coeffs, dtype=np.float64)
    assert coeffs.shape == (N_PARAM_BB,), f"expected {N_PARAM_BB} coeffs, got {coeffs.shape}"
    r_flat = np.asarray(r_ang, dtype=np.float64).ravel()
    ct_flat = np.asarray(cos_t, dtype=np.float64).ravel()
    ph_flat = np.asarray(phi, dtype=np.float64).ravel()

    x_r = np.clip(r_flat / KNOT_SPACING_ANG, 1.0, N_KNOT_RADIAL_BB - 2)
    B_r = cardinal_cubic_basis(x_r, N_KNOT_RADIAL_BB).numpy()
    B_c = CosineSpline().design(ct_flat).numpy()
    B_a_raw = AzimuthSpline().design(ph_flat).numpy()
    sq = np.clip(ct_flat, -1.0, 1.0) ** 2
    B_a = (1.0 - sq)[:, None] * B_a_raw + sq[:, None] / AZIMUTH_COEFFICIENTS
    env = core_envelope(r_flat)

    w_cos = ANGULAR_MEAN_WEIGHT["polar_a"].numpy()
    w_az = ANGULAR_MEAN_WEIGHT["azimuth_a"].numpy()

    energy = B_r @ coeffs[:N_KNOT_RADIAL_BB]
    for k in range(N_PRODUCT_BB):
        base = N_KNOT_RADIAL_BB + k * PRODUCT_WIDTH_BB
        c_rad = coeffs[base : base + N_KNOT_RADIAL_BB]
        c_cos = coeffs[base + N_KNOT_RADIAL_BB : base + N_KNOT_RADIAL_BB + COSINE_COEFFICIENTS]
        c_az = coeffs[base + N_KNOT_RADIAL_BB + COSINE_COEFFICIENTS : base + PRODUCT_WIDTH_BB]
        m_k = float((w_cos @ c_cos) * (w_az @ c_az))
        ang = (B_c @ c_cos) * (B_a @ c_az)
        energy = energy + (B_r @ c_rad) * (env * ang + (1.0 - env) * m_k)

    # Zero past cutoff (spline end condition guarantees zero at cutoff; clamp outside)
    energy = np.where(r_flat >= BB_SC_CUTOFF_ANG, 0.0, energy)
    return energy.reshape(np.asarray(r_ang).shape)


def fit_single_bb_sc(
    state_model: Dict[str, object],
    bb_type: str,
    pair_params: Dict[Tuple[str, str], Dict[str, float]],
    kbt_kj_mol: float,
    eup_per_kt: float,
    seed: int = FIT_SEED,
    max_iter: int = 500,
) -> Dict[str, object]:
    """Fit and gate one (bb_type, sc_state) pair on a deterministic 3D quadrature grid."""
    torch.set_num_threads(1)
    radial = bb_radial()
    w_cos = ANGULAR_MEAN_WEIGHT["polar_a"]
    w_az = ANGULAR_MEAN_WEIGHT["azimuth_a"]

    r_tr = np.linspace(0.7, BB_SC_CUTOFF_ANG, 43)
    ct_tr, w_ct_tr = np.polynomial.legendre.leggauss(21)
    w_ct_tr = w_ct_tr / w_ct_tr.sum()
    phi_tr = np.linspace(-np.pi, np.pi, 24, endpoint=False)

    r_gt = np.linspace(0.7, BB_SC_CUTOFF_ANG - 0.35, 42) + 0.175
    ct_gt = np.linspace(-1.0, 1.0, 25)
    phi_gt = np.linspace(-np.pi, np.pi, 24, endpoint=False) + np.pi / 24.0

    ref_tr = eval_exact_bb_sc_grid(state_model, bb_type, r_tr, ct_tr, phi_tr, pair_params, kbt_kj_mol)
    ref_gt = eval_exact_bb_sc_grid(state_model, bb_type, r_gt, ct_gt, phi_gt, pair_params, kbt_kj_mol)

    Dr_tr, Dc_tr, Da_tr, env_tr = _grid_features(r_tr, ct_tr, phi_tr, radial)
    W_tr = torch.tensor(
        (r_tr ** 2)[:, None, None] * w_ct_tr[None, :, None] * np.full((1, 1, len(phi_tr)), 1.0 / len(phi_tr)),
        dtype=torch.float64,
    )
    log_w = torch.log(W_tr / W_tr.sum()).reshape(-1)
    ref_flat = torch.tensor(ref_tr, dtype=torch.float64).reshape(-1)

    nf_r = radial.free_count
    rng = torch.Generator().manual_seed(seed)
    r_knots = np.arange(N_KNOT_RADIAL_BB) * KNOT_SPACING_ANG
    ramp = np.maximum(0.0, (6.0 - r_knots) * 10.0)
    c_iso_init = torch.tensor(np.concatenate([ramp[:2], ramp[3:-2]]), dtype=torch.float64)

    c_iso = c_iso_init.clone().detach().requires_grad_(True)
    c_rad = (0.01 * torch.randn((N_PRODUCT_BB, nf_r), generator=rng)).detach().requires_grad_(True)
    c_cos = (0.3 * torch.randn((N_PRODUCT_BB, COSINE_COEFFICIENTS), generator=rng)).detach().requires_grad_(True)
    c_az = (0.3 * torch.randn((N_PRODUCT_BB, AZIMUTH_COEFFICIENTS), generator=rng)).detach().requires_grad_(True)
    params = [c_iso, c_rad, c_cos, c_az]

    def pred(Dr_, Dc_, Da_, env_):
        E = (Dr_ @ c_iso)[:, None, None].expand(len(Dr_), Dc_.shape[0], Da_.shape[1]).clone()
        for k in range(N_PRODUCT_BB):
            r_k = (Dr_ @ c_rad[k]) * env_
            ac = torch.tanh(c_cos[k])
            ap = torch.tanh(c_az[k])
            a_cp = (Dc_ @ ac)[:, None] * (Da_ @ ap)
            m_val = (w_cos * ac).sum() * (w_az * ap).sum()
            E = E + r_k[:, None, None] * (a_cp - m_val)[None, :, :]
        return E

    opt = torch.optim.LBFGS(
        params, lr=1.0, max_iter=max_iter, tolerance_grad=1e-9,
        tolerance_change=1e-12, history_size=50, line_search_fn="strong_wolfe",
    )

    def closure():
        opt.zero_grad()
        E_flat = pred(Dr_tr, Dc_tr, Da_tr, env_tr).reshape(-1)
        loss = symmetrised_relative_entropy(ref_flat, E_flat, log_w)
        full_iso = radial.coefficients(c_iso)
        reg = torch.diff(full_iso, n=2).pow(2).sum()
        for k in range(N_PRODUCT_BB):
            reg = reg + torch.diff(radial.coefficients(c_rad[k]), n=2).pow(2).sum()
        loss = loss + SMOOTHNESS_WEIGHT * reg
        loss.backward()
        return loss

    opt.step(closure)

    # Fold gauge offset back into isotropic radial spline and convert radial coefficients to E_up
    with torch.no_grad():
        iso_kt = radial.coefficients(c_iso).clone()
        flat_kt: List[torch.Tensor] = []
        prods: List[Tuple[torch.Tensor, torch.Tensor, torch.Tensor]] = []
        for k in range(N_PRODUCT_BB):
            r_full = radial.coefficients(c_rad[k])
            ac = torch.tanh(c_cos[k])
            ap = torch.tanh(c_az[k])
            m_val = (w_cos * ac).sum() * (w_az * ap).sum()
            iso_kt = iso_kt - m_val * r_full
            prods.append((r_full, ac, ap))
        flat_kt.append(iso_kt)
        for r_full, ac, ap in prods:
            flat_kt.extend([r_full, ac, ap])
        coeff_kt = torch.cat(flat_kt).numpy()

    coeff_eup = coeff_kt.copy()
    for sl in radial_slices_bb():
        coeff_eup[sl] *= eup_per_kt

    # Evaluate stored coefficients (converted back to kT) on independent interleaved unseen gate grid
    rr_g, cc_g, pp_g = np.meshgrid(r_gt, ct_gt, phi_gt, indexing="ij")
    E_gt_kt = stored_bb_sc_energy(coeff_eup, rr_g, cc_g, pp_g) / eup_per_kt

    # PMF gate on unseen interleaved grid
    w_ref_shells = -logsumexp(-ref_gt, axis=(1, 2)) + math.log(len(ct_gt) * len(phi_gt))
    w_mod_shells = -logsumexp(-E_gt_kt, axis=(1, 2)) + math.log(len(ct_gt) * len(phi_gt))
    w_min_ref = float(w_ref_shells.min())
    visited = w_ref_shells <= (w_min_ref + 4.0)
    diffs = w_mod_shells[visited] - w_ref_shells[visited]
    idx_worst = int(np.argmax(np.abs(diffs)))
    w_max = float(diffs[idx_worst])
    at_r = float(r_gt[visited][idx_worst])
    deep_idx = int(np.argmin(w_mod_shells))
    deep_err = float(w_mod_shells[deep_idx] - w_ref_shells[deep_idx])
    wall_mask = w_ref_shells > 5.0
    wall_min = float(w_mod_shells[wall_mask].min()) if wall_mask.any() else float("inf")
    core_eup = float(stored_bb_sc_energy(coeff_eup, np.array([0.35]), np.array([0.0]), np.array([0.0]))[0])

    return {
        "bb_type": bb_type,
        "bead": f"{state_model['residue']}{state_model['state']}",
        "coeff_eup": coeff_eup.astype(np.float32),
        "w_max": w_max,
        "at_r": at_r,
        "deep_err": deep_err,
        "wall_min": wall_min,
        "core_eup": core_eup,
        "max_abs_coeff": float(np.abs(coeff_eup).max()),
    }


def _worker_fit(task: Tuple[Dict[str, object], str, Dict, float, float, int]) -> Dict[str, object]:
    st, bb_type, pair_params, kbt_kj_mol, eup_per_kt, seed = task
    return fit_single_bb_sc(st, bb_type, pair_params, kbt_kj_mol, eup_per_kt, seed=seed)


def build_bb_sc_h5(ff_dir: Path, root: Path, out_path: Path, workers: int = 8) -> None:
    pair_params = dry_martini_pair_params(root / "example/16.MARTINI/dryMARTINI_itp/dry_martini_v2.1.itp")
    states = state_models(ff_dir, root / "py/martinize.py")
    t_up = temperature_up(ff_dir, DRY_MARTINI_TEMPERATURE_K)
    e_conv = energy_conversion_kj_per_eup(ff_dir)
    kbt_kj_mol = t_up * e_conv
    eup_per_kt = kbt_kj_mol / e_conv  # == t_up

    # Keep exact same bead_order as parameters/cg_dm/sidechain_pair.h5 (beaded residues only)
    interacting = [r for r in CANONICAL_RESIDUES if states[r][0]["bead_positions_nm"].shape[1] > 0]
    bead_list: List[Tuple[str, Dict[str, object]]] = []
    for r in interacting:
        for st in states[r]:
            bead_list.append((f"{r}{st['state']}", st))

    tasks = []
    for bi, bb_type in enumerate(BB_TYPES):
        for si, (bead_name, st) in enumerate(bead_list):
            seed = FIT_SEED + bi * 1000 + si
            tasks.append((st, bb_type, pair_params, kbt_kj_mol, eup_per_kt, seed))

    t0 = time.time()
    print(f"Building CG-DM BB-SC tables: {len(BB_TYPES)} BB types x {len(bead_list)} SC states = {len(tasks)} fits ({workers} workers)", flush=True)
    if workers > 1:
        with mp.Pool(workers) as pool:
            results = pool.map(_worker_fit, tasks)
    else:
        results = [_worker_fit(t) for t in tasks]

    table = np.zeros((len(BB_TYPES), len(bead_list), N_PARAM_BB), dtype=np.float32)
    bb_idx = {b: i for i, b in enumerate(BB_TYPES)}
    sc_idx = {name: i for i, (name, _) in enumerate(bead_list)}

    w_max_list, deep_list, wall_list, core_list = [], [], [], []
    worst_row = None
    for res in results:
        table[bb_idx[res["bb_type"]], sc_idx[res["bead"]]] = res["coeff_eup"]
        w_max_list.append(abs(res["w_max"]))
        deep_list.append(res["deep_err"])
        wall_list.append(res["wall_min"])
        core_list.append(res["core_eup"])
        if worst_row is None or abs(res["w_max"]) > abs(worst_row["w_max"]):
            worst_row = res

    res_bb_triplets = np.array(
        [[bb_idx[t] for t in RESIDUE_BB_TRIPLET[r]] for r in CANONICAL_RESIDUES],
        dtype=np.int32,
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(out_path, "w") as h5:
        h5.attrs["force_field"] = ff_dir.name
        h5.attrs["temperature_k"] = float(DRY_MARTINI_TEMPERATURE_K)
        h5.attrs["temperature_up"] = float(t_up)
        h5.attrs["cutoff_ang"] = float(BB_SC_CUTOFF_ANG)
        h5.attrs["knot_spacing_ang"] = float(KNOT_SPACING_ANG)
        h5.attrs["n_knot_radial"] = int(N_KNOT_RADIAL_BB)
        h5.attrs["n_knot_cosine"] = int(COSINE_COEFFICIENTS)
        h5.attrs["n_knot_azimuth"] = int(AZIMUTH_COEFFICIENTS)
        h5.attrs["n_product"] = int(N_PRODUCT_BB)
        h5.attrs["n_param"] = int(N_PARAM_BB)
        h5.create_dataset("bb_type_order", data=np.asarray([x.encode("ascii") for x in BB_TYPES], dtype="S4"))
        h5.create_dataset("bead_order", data=np.asarray([n.encode("ascii") for n, _ in bead_list], dtype="S8"))
        h5.create_dataset("residue_order", data=np.asarray([r.encode("ascii") for r in CANONICAL_RESIDUES], dtype="S4"))
        h5.create_dataset("residue_bb_triplets", data=res_bb_triplets)
        h5.create_dataset("table", data=table)
        h5.create_dataset("correction", data=np.zeros_like(table))

    elapsed = time.time() - t0
    w_arr = np.array(w_max_list)
    print(f"Wrote {out_path} in {elapsed:.1f}s ({len(results)} tables)")
    print(f"  |W_max| median={np.median(w_arr):.3f}  p90={np.percentile(w_arr, 90):.3f}  "
          f"p99={np.percentile(w_arr, 99):.3f}  max={w_arr.max():.3f} kT "
          f"({worst_row['bb_type']}-{worst_row['bead']} {worst_row['w_max']:+.3f}@{worst_row['at_r']:.2f}A)")
    print(f"  deepest err={min(deep_list):+.3f} kT  min repulsive wall={min(wall_list):+.2f} kT  "
          f"min core(0.35A)={min(core_list):+.2f} E_up  max|coeff|={np.abs(table).max():.1f}")
    over_1p5 = sum(w > 1.5 for w in w_max_list)
    print(f"  pairs over 1.5 kT cut: {over_1p5} / {len(results)}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--force-field", default="ff_3.0")
    parser.add_argument("--upside-home", default=None)
    parser.add_argument("--out", default="parameters/cg_dm/bb_sc.h5")
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()

    root = Path(args.upside_home) if args.upside_home else Path(__file__).resolve().parent.parent
    ff_dir = root / "parameters" / args.force_field
    build_bb_sc_h5(ff_dir, root, root / args.out if not Path(args.out).is_absolute() else Path(args.out),
                   workers=args.workers)


if __name__ == "__main__":
    main()
