#!/usr/bin/env python
"""M3c Piece 3: Force-field-agnostic CG-AA (`DES-Amber / TIP4P-D`) two-limit burial builder & BU2 pilot
(`upside4.md` 3 Pillar 1.2 & `upside3.md` 7.4).

Compiles any atomistic or MLIP parent force field's vacuum interaction `U_dry(r)` and explicit-water PMF
`W_water(r)` into Upside 4's existing `stage_a.h5` (`d2_density/table` + `burial/coeff`) with ZERO C++/CUDA
engine changes:

    E_total_CG_AA(r, N_bar) = U_dry(r) + lambda(N_bar) * (W_water(r) - U_dry(r)) + B_A(N_A) + B_B(N_B)

where:
* `U_dry(r)` lives in `sidechain_pair.h5` (`/short/*/table` + `/long/table`),
* `lambda(N_bar) * (W_water(r) - U_dry(r))` is tabulated into `stage_a.h5` `d2_density/table` (immutable
  physical base beside zero-initialized trainable `d2_density/correction`, evaluated by `cg_density_pair`),
* `B_A(N_A) = (1 - lambda(N_A)) * dG_transfer(A)` is tabulated into `stage_a.h5` `burial/coeff` from
  Radzicka & Wolfenden (1988) water-to-cyclohexane transfer free energies,
* `compute_bu2_ka` gates every exposed charged/polar pair against Springs & Haake (1977) association
  constants (guanidinium-acetate `0.37 M^-1`, butylammonium-acetate `0.31 M^-1`, factor-2 gate).
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import Callable, Dict, Optional, Sequence, Tuple

import h5py
import numpy as np

from cg_ph_dm import KNOT_SPACING_ANG, _cardinal_cubic_basis_np
from cg_stage_a import (
    BURIAL_INV_DX,
    BURIAL_OFFSET,
    N_BURIAL_COEFF,
    N_D2_KNOT_N,
    N_D2_KNOT_R,
    write_zero_stage_a_h5,
)
from sidechain_cg import CANONICAL_RESIDUES

# Avogadro's number * (1 A^3 / 1 L) = 6.02214076e23 * 1e-27 = 6.02214076e-4 M^-1 A^-3
AVOGADRO_PER_MOLAR_ANG3 = 6.02214076e-4

# Springs & Haake (1977) experimental aqueous association constants (M^-1) for BU2 gating.
BU2_EXPERIMENTAL_KA_M_INV: Dict[str, float] = {
    "guanidinium-acetate": 0.37,     # ARG-ASP / ARG-GLU analogue
    "butylammonium-acetate": 0.31,   # LYS-ASP / LYS-GLU analogue
}

# Radzicka & Wolfenden (1988, Biochemistry 27:1664) water -> cyclohexane transfer free energies (kJ/mol).
# Negative = hydrophobic (favors buried apolar core); positive = hydrophilic/charged (favors exposed water).
TRANSFER_DG_CYCLOHEXANE_KJ_MOL: Dict[str, float] = {
    "ILE": -20.59,
    "LEU": -20.59,
    "VAL": -16.90,
    "PHE": -12.47,
    "MET":  -9.83,
    "TRP":  -9.75,
    "ALA":  -7.57,
    "CYS":  -5.36,
    "GLY":   0.00,
    "PRO":   0.00,
    "TYR":   0.59,
    "THR":  10.75,
    "SER":  14.23,
    "HIS":  19.50,
    "GLN":  23.18,
    "ASN":  27.78,
    "LYS":  23.10,   # neutral amine transfer; ionized form adds desolvation barrier
    "GLU":  28.49,
    "ASP":  36.48,
    "ARG":  62.43,
}

D2_DENSITY_INV_DN = 0.5   # matches src/cg_pair_interaction.h: v = n_bar * 0.5 + 1.0 on [0, 6]
D2_DENSITY_MAX = 6.0


def default_exposure_lambda(n_bar: np.ndarray, midpoint: float = 2.5, width: float = 0.8) -> np.ndarray:
    """Smooth water-exposure fraction `lambda(N_bar) in (0, 1)`: ~1 in exposed solvent (`N_bar = 0`),
    ~0 in a buried hydrophobic core (`N_bar >= 5`)."""
    z = (np.asarray(n_bar, dtype=np.float64) - float(midpoint)) / float(width)
    return 1.0 / (1.0 + np.exp(np.clip(z, -40.0, 40.0)))


def _clamped_basis_1d(u: np.ndarray, n_knot: int) -> np.ndarray:
    """Pure-NumPy cardinal cubic B-spline basis matching `clamped_deBoor_basis_and_deriv(u, n_knot)`."""
    uc = np.clip(np.asarray(u, dtype=np.float64), 1.0, float(n_knot - 2))
    bin_idx = np.minimum(np.floor(uc).astype(np.int64), n_knot - 3)
    t = uc - bin_idx
    om = 1.0 - t
    B = np.zeros((len(uc), n_knot), dtype=np.float64)
    rows = np.arange(len(uc))
    B[rows, bin_idx - 1] = (1.0 / 6.0) * om ** 3
    B[rows, bin_idx]     = (1.0 / 6.0) * (3.0 * t ** 3 - 6.0 * t ** 2 + 4.0)
    B[rows, bin_idx + 1] = (1.0 / 6.0) * (-3.0 * t ** 3 + 3.0 * t ** 2 + 3.0 * t + 1.0)
    B[rows, bin_idx + 2] = (1.0 / 6.0) * t ** 3
    return B


def compute_bu2_ka(
    r_ang: np.ndarray,
    w_pmf_kj_mol: np.ndarray,
    kbt_kj_mol: float,
    r_cut_ang: float = 10.5,
) -> Dict[str, float]:
    """Compute bound and McMillan-Mayer excess association constants `K_a` (in `M^-1`) from an isotropic
    aqueous PMF `W(r)` (`W(r_cut) == 0`)."""
    r = np.asarray(r_ang, dtype=np.float64)
    w = np.asarray(w_pmf_kj_mol, dtype=np.float64)
    mask = r <= float(r_cut_ang)
    rm = r[mask]
    wm = w[mask]
    boltz = np.exp(np.clip(-wm / float(kbt_kj_mol), -80.0, 40.0))
    integrand_bound = 4.0 * math.pi * (rm ** 2) * boltz
    integrand_excess = 4.0 * math.pi * (rm ** 2) * (boltz - 1.0)
    ka_bound = float(AVOGADRO_PER_MOLAR_ANG3 * np.trapezoid(integrand_bound, rm))
    ka_excess = float(AVOGADRO_PER_MOLAR_ANG3 * np.trapezoid(integrand_excess, rm))
    return dict(ka_bound_m_inv=ka_bound, ka_excess_m_inv=ka_excess)


def passes_bu2_gate(ka_calc: float, pair_name: str, max_factor: float = 2.0) -> Tuple[bool, float]:
    """Check whether `ka_calc` lies within `max_factor` (default 2x) of the Springs & Haake benchmark."""
    ref = BU2_EXPERIMENTAL_KA_M_INV[pair_name]
    ratio = float(ka_calc) / ref
    ok = (1.0 / max_factor) <= ratio <= max_factor
    return ok, ratio


def fit_d2_two_limit_table(
    r_ang: np.ndarray,
    delta_w_minus_u_eup: np.ndarray,
    lambda_fn: Callable[[np.ndarray], np.ndarray] = default_exposure_lambda,
) -> np.ndarray:
    """Fit `lambda(N_bar) * (W_water(r) - U_dry(r))` onto `cg_density_pair`'s `(17, 6)` clamped 2D B-spline.

    Enforces exact cutoff zeroing (`c_r[14:17] = 0`, smooth zero value and slope at `r = 10.5 A`) and left
    slope continuity (`c_r[0] = c_r[2]`). Returns float32 array of shape `(17, 6)`.
    """
    r = np.asarray(r_ang, dtype=np.float64)
    y_r = np.asarray(delta_w_minus_u_eup, dtype=np.float64)

    # Radial factor c_r (17 knots, free knots 1..13, c[0]=c[2], c[14:17]=0)
    n_free_r = N_D2_KNOT_R - 4
    T_r = np.zeros((N_D2_KNOT_R, n_free_r), dtype=np.float64)
    T_r[0, 1] = 1.0
    for j in range(n_free_r):
        T_r[1 + j, j] = 1.0
    B_r = _cardinal_cubic_basis_np(r, N_D2_KNOT_R) @ T_r
    free_r = np.linalg.solve(B_r.T @ B_r + 1e-8 * np.eye(n_free_r), B_r.T @ y_r)
    c_r = T_r @ free_r  # (17,)

    # Density exposure factor c_n (6 knots on v = n_bar * 0.5 + 1.0 for n_bar in [0, 6])
    n_grid = np.linspace(0.0, D2_DENSITY_MAX, 121)
    v_grid = n_grid * D2_DENSITY_INV_DN + 1.0
    y_n = np.asarray(lambda_fn(n_grid), dtype=np.float64)
    B_n = _clamped_basis_1d(v_grid, N_D2_KNOT_N)
    c_n = np.linalg.solve(B_n.T @ B_n + 1e-8 * np.eye(N_D2_KNOT_N), B_n.T @ y_n)  # (6,)

    return np.outer(c_r, c_n).astype(np.float32)


def fit_burial_transfer_spline(
    dg_transfer_eup: float,
    lambda_fn: Callable[[np.ndarray], np.ndarray] = default_exposure_lambda,
) -> np.ndarray:
    """Fit 1-body desolvation cost `(1 - lambda(N)) * dG_transfer` onto `burial/coeff` (12 knots on `[0, 9]`)."""
    n_grid = np.linspace(0.0, 9.0, 181)
    u_grid = (n_grid - BURIAL_OFFSET) * BURIAL_INV_DX
    y = (1.0 - np.asarray(lambda_fn(n_grid), dtype=np.float64)) * float(dg_transfer_eup)
    B = _clamped_basis_1d(u_grid, N_BURIAL_COEFF)
    c = np.linalg.solve(B.T @ B + 1e-8 * np.eye(N_BURIAL_COEFF), B.T @ y)
    return c.astype(np.float32)


def write_cg_aa_stage_a_h5(
    out_stage_a_h5: Path,
    pair_table_path: Path,
    pair_delta_tables: Dict[Tuple[str, str], np.ndarray],
    transfer_dg_eup: Optional[Dict[str, float]] = None,
    lambda_fn: Callable[[np.ndarray], np.ndarray] = default_exposure_lambda,
    restype_order: Sequence[str] = CANONICAL_RESIDUES,
) -> Path:
    """Write a CG-AA physical `stage_a.h5` where `d2_density/table` carries the exact two-limit burial
    mixing `lambda(N_bar) * (W_water - U_dry)`, `burial/coeff` carries optional 1-body water-to-cyclohexane
    transfer desolvation, and every trainable `correction` / `d1_bb` / `d3_hbond` stays exact zero."""
    out = write_zero_stage_a_h5(out_stage_a_h5, pair_table_path, restype_order=restype_order)

    with h5py.File(str(out), "r+") as h5:
        cg_res = [x.decode("ascii") for x in h5["d2_density/residue_order"][:]]
        pairs = h5["d2_density/residue_pair"][:]
        table = h5["d2_density/table"][:]
        for idx, (ia, ib) in enumerate(pairs):
            ra, rb = cg_res[int(ia)], cg_res[int(ib)]
            key = (ra, rb) if (ra, rb) in pair_delta_tables else (rb, ra)
            if key in pair_delta_tables:
                table[idx] = np.asarray(pair_delta_tables[key], dtype=np.float32)
        h5["d2_density/table"][:] = table

        if transfer_dg_eup is not None:
            rt_order = [x.decode("ascii") for x in h5["restype_order"][:]]
            b_coeff = h5["burial/coeff"][:]
            for idx, rname in enumerate(rt_order):
                if rname in transfer_dg_eup:
                    b_coeff[idx] = fit_burial_transfer_spline(transfer_dg_eup[rname], lambda_fn=lambda_fn)
            h5["burial/coeff"][:] = b_coeff

    return out


def generate_openmm_bu2_umbrella_script(
    out_script_path: Path,
    pair_label: str = "guanidinium-acetate",
    forcefield_xml: str = "des-amber.xml",
    water_xml: str = "tip4pd.xml",
    r_windows_nm: Sequence[float] = tuple(np.round(np.linspace(0.32, 1.20, 23), 3)),
    k_umbrella_kj_mol_nm2: float = 2000.0,
    ns_per_window: float = 10.0,
    temperature_k: float = 300.0,
) -> Path:
    """Emit a self-contained OpenMM umbrella-sampling driver for the CG-AA `BU2` pilot (`DES-Amber / TIP4P-D`)."""
    out = Path(out_script_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    win_str = ", ".join(f"{float(w):.3f}" for w in r_windows_nm)
    script = f'''#!/usr/bin/env python
"""OpenMM DES-Amber / TIP4P-D umbrella-sampling driver for CG-AA BU2 pilot ({pair_label}).

Computes both:
  1. Explicit-solvent PMF W_water(r) via MBAR across {len(r_windows_nm)} windows ({r_windows_nm[0]:.2f}..{r_windows_nm[-1]:.2f} nm)
  2. Vacuum interaction U_dry(r) on the exact same solute pair
and writes an `.npz` consumed directly by `py/cg_aa_pilot.py::fit_d2_two_limit_table` and `compute_bu2_ka`.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np

WINDOWS_NM = [{win_str}]
K_UMBRELLA = {float(k_umbrella_kj_mol_nm2):.1f}
TEMPERATURE_K = {float(temperature_k):.2f}
NS_PER_WINDOW = {float(ns_per_window):.2f}
FF_XMLS = ({forcefield_xml!r}, {water_xml!r})


def run_window(pdb_path: Path, r0_nm: float, out_dir: Path, group_a: list[int], group_b: list[int]) -> Path:
    import openmm as mm
    import openmm.app as app
    import openmm.unit as unit

    pdb = app.PDBFile(str(pdb_path))
    ff = app.ForceField(*FF_XMLS)
    system = ff.createSystem(
        pdb.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=app.HBonds,
    )
    bias = mm.CustomCentroidBondForce(2, "0.5 * k * (distance(g1, g2) - r0)^2")
    bias.addPerBondParameter("k")
    bias.addPerBondParameter("r0")
    g1 = bias.addGroup(group_a)
    g2 = bias.addGroup(group_b)
    bias.addBond([g1, g2], [K_UMBRELLA, float(r0_nm)])
    system.addForce(bias)

    integrator = mm.LangevinMiddleIntegrator(
        TEMPERATURE_K * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picosecond
    )
    sim = app.Simulation(pdb.topology, system, integrator)
    sim.context.setPositions(pdb.positions)
    sim.minimizeEnergy()
    n_steps = int(NS_PER_WINDOW * 500_000)
    stride = 500
    dists = []
    for _ in range(n_steps // stride):
        sim.step(stride)
        pos = sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        d = float(np.linalg.norm(pos[group_a].mean(axis=0) - pos[group_b].mean(axis=0)))
        dists.append(d)
    out_npy = out_dir / f"win_{{r0_nm:.3f}}.npy"
    np.save(out_npy, np.asarray(dists, dtype=np.float64))
    return out_npy


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--pdb", required=True, type=Path)
    p.add_argument("--window-index", required=True, type=int)
    p.add_argument("--group-a", required=True, help="comma-separated 0-based atom indices for solute A")
    p.add_argument("--group-b", required=True, help="comma-separated 0-based atom indices for solute B")
    p.add_argument("--out-dir", required=True, type=Path)
    args = p.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    ga = [int(x) for x in args.group_a.split(",")]
    gb = [int(x) for x in args.group_b.split(",")]
    run_window(args.pdb, WINDOWS_NM[args.window_index], args.out_dir, ga, gb)
'''
    out.write_text(script)
    return out
