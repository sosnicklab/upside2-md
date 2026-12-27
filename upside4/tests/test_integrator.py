"""Strict verification tests for BAOAB Langevin MD, sigma-HREX detailed balance, and MBAR."""
from __future__ import annotations

import math
import numpy as np
import torch

from upside4.constants import KB, NUM_AA
from upside4.geometry import nerf_reconstruct
from upside4.integrator import (
    BAOABIntegrator,
    MDConfig,
    SigmaHREX,
    backbone_masses,
    init_velocities,
    kinetic_energy_ratio,
    max_cn_bond,
    solve_mbar,
)
from upside4.model import ModelConfig, Upside4ForceField


def test_baoab_equipartition_and_bond_integrity():
    """Verify BAOAB equipartition (KE / 1.5NkT ~ 1.0) and intact peptide bonds on a 12-res chain."""
    torch.manual_seed(0)
    L, B = 12, 4
    ff = Upside4ForceField(ModelConfig(d_node=32, d_edge=16, n_layers=2))
    g = torch.Generator().manual_seed(1)
    phi = torch.full((B, L), -1.05)
    psi = torch.full((B, L), -0.78)
    pos = nerf_reconstruct(phi, psi)
    seq = torch.randint(0, NUM_AA, (B, L), generator=g)

    masses = backbone_masses(L, pos.dtype, pos.device)
    sigmas = torch.tensor([0.0, 0.3, 0.7, 1.0])
    temps = torch.full((B,), 320.0)

    def ef_fn(x, s, t):
        return ff.energy_and_forces(x, seq, sigma=s, temp=t)

    integ = BAOABIntegrator(ef_fn, masses, MDConfig(dt_fs=2.0, gamma_inv_fs=0.02))
    vel = init_velocities(pos.shape, masses, temps, generator=g)
    e, f = ef_fn(pos, sigmas, temps)
    e, f = e.detach(), f.detach()

    ke_samples = []
    cn_max_all = 0.0
    for step in range(400):
        pos, vel, e, f = integ.step(pos, vel, f, sigmas, temps, generator=g)
        assert torch.isfinite(pos).all()
        assert torch.isfinite(e).all()
        if step >= 100:
            ke_samples.append(kinetic_energy_ratio(vel, masses, temps).mean().item())
            cn_max_all = max(cn_max_all, max_cn_bond(pos).max().item())

    mean_ke = float(np.mean(ke_samples))
    assert 0.94 <= mean_ke <= 1.06, f"Equipartition violation: KE/1.5NkT = {mean_ke:.4f}"
    assert cn_max_all < 1.65, f"Peptide C-N bond stretched too far: {cn_max_all:.3f} A"


def test_sigma_hrex_mbar_exact_double_well():
    """Known-truth test: sigma-HREX crosses a 10 kT barrier and MBAR recovers exact analytical dG."""
    T_K = 300.0
    kT = KB * T_K  # ~0.596 kcal/mol

    # Asymmetric double well at sigma = 0:
    # U_0(x) = kT * (10 * (x^2 - 1)^2 - 0.6 * x) -> barrier ~10 kT at x=0, right well deeper by ~1.2 kT
    # At sigma = 1: smooth harmonic well U_1(x) = kT * 0.5 * x^2 (no barrier)
    def energy_fn(x: torch.Tensor, sig: torch.Tensor, temp: torch.Tensor) -> torch.Tensor:
        xv = x.squeeze(-1)
        u0 = kT * (10.0 * (xv * xv - 1.0) ** 2 - 0.6 * xv)
        u1 = kT * 0.5 * (xv * xv)
        return (1.0 - sig) * u0 + sig * u1

    def ef_fn(x: torch.Tensor, sig: torch.Tensor, temp: torch.Tensor):
        xv = x.squeeze(-1)
        u0 = kT * (10.0 * (xv * xv - 1.0) ** 2 - 0.6 * xv)
        u1 = kT * 0.5 * (xv * xv)
        e = (1.0 - sig) * u0 + sig * u1
        du0 = kT * (40.0 * xv * (xv * xv - 1.0) - 0.6)
        du1 = kT * xv
        f = -((1.0 - sig) * du0 + sig * du1).unsqueeze(-1)
        return e, f

    # Exact analytical dG = -kT * ln(P(x > 0) / P(x < 0)) at sigma = 0 by fine quadrature
    grid = np.linspace(-3.0, 3.0, 60001)
    u_grid = 10.0 * (grid ** 2 - 1.0) ** 2 - 0.6 * grid
    w_grid = np.exp(-(u_grid - u_grid.min()))
    p_right_exact = w_grid[grid > 0].sum() / w_grid.sum()
    dg_exact_kt = -math.log(p_right_exact / (1.0 - p_right_exact))

    # 1. Verify plain sigma=0 Langevin started in left well is kinetically trapped
    masses = torch.tensor([[12.0]], dtype=torch.float64)
    temps_1 = torch.tensor([T_K], dtype=torch.float64)
    sig_1 = torch.tensor([0.0], dtype=torch.float64)
    integ = BAOABIntegrator(ef_fn, masses, MDConfig(dt_fs=5.0, gamma_inv_fs=0.02))
    pos0 = torch.tensor([[-1.0]], dtype=torch.float64)
    gen0 = torch.Generator().manual_seed(42)
    vel0 = init_velocities(pos0.shape, masses, temps_1, generator=gen0)
    e0, f0 = ef_fn(pos0, sig_1, temps_1)
    crossings = 0
    for _ in range(3000):
        pos0, vel0, e0, f0 = integ.step(pos0, vel0, f0, sig_1, temps_1, generator=gen0)
        if pos0.item() > 0.0:
            crossings += 1
    assert crossings == 0, "Expected plain sigma=0 Langevin to remain trapped behind 10 kT barrier"

    # 2. Run 6-rung sigma-HREX started ALL in the wrong (left) well x = -1.0
    sigmas = torch.tensor([0.0, 0.25, 0.50, 0.72, 0.88, 1.0], dtype=torch.float64)
    K = len(sigmas)
    temps = torch.full((K,), T_K, dtype=torch.float64)
    hrex = SigmaHREX(energy_fn, ef_fn, masses, sigmas, temps, MDConfig(dt_fs=5.0, gamma_inv_fs=0.02, swap_interval=10))
    pos_init = torch.full((K, 1), -1.0, dtype=torch.float64)
    res = hrex.run(pos_init, n_steps=35000, save_every=10, seed=123)

    # Drop first 20% burn-in
    burn = res.frames.shape[0] // 5
    frames = res.frames[burn:]  # (T_f, K, 1)
    ke_mean = res.ke_ratios[burn:].mean().item()
    assert 0.95 <= ke_mean <= 1.05, f"HREX equipartition mismatch: {ke_mean}"
    assert res.round_trips >= 15, f"Too few HREX round trips: {res.round_trips}"
    assert res.pair_accept_rate.min().item() > 0.25, f"Low swap acceptance: {res.pair_accept_rate}"

    # Pool all samples across all K rungs and compute MBAR at sigma = 0
    x_all = frames.reshape(-1, 1)  # (N, 1)
    N = x_all.shape[0]
    u_kn = np.zeros((K, N), dtype=np.float64)
    with torch.no_grad():
        for k in range(K):
            s_k = torch.full((N,), sigmas[k].item(), dtype=torch.float64)
            t_k = torch.full((N,), T_K, dtype=torch.float64)
            u_kn[k] = (energy_fn(x_all, s_k, t_k) / kT).numpy()
    n_k = np.full(K, frames.shape[0], dtype=np.float64)
    _, log_w_kn = solve_mbar(u_kn, n_k)
    w0 = np.exp(log_w_kn[0])
    p_right_mbar = float(w0[(x_all.squeeze(-1) > 0.0).numpy()].sum())
    dg_mbar_kt = -math.log(p_right_mbar / (1.0 - p_right_mbar))

    err_kt = abs(dg_mbar_kt - dg_exact_kt)
    assert err_kt < 0.15, (
        f"MBAR dG mismatch: got {dg_mbar_kt:.3f} kT vs exact {dg_exact_kt:.3f} kT "
        f"(p_right={p_right_mbar:.4f} vs {p_right_exact:.4f})"
    )


def test_biased_evo_bridge_hrex_remains_unbiased_at_sigma_zero():
    """Prove a strongly biased 4*sigma*(1-sigma) evolutionary bridge introduces ZERO bias at sigma=0."""
    T_K = 300.0
    kT = KB * T_K

    # Same asymmetric double well at sigma=0, PLUS a deliberately wrong 4 kT bridge favoring x < 0 at sigma=0.5
    def energy_fn(x: torch.Tensor, sig: torch.Tensor, temp: torch.Tensor) -> torch.Tensor:
        xv = x.squeeze(-1)
        u0 = kT * (10.0 * (xv * xv - 1.0) ** 2 - 0.6 * xv)
        u1 = kT * 0.5 * (xv * xv)
        u_bridge = 4.0 * sig * (1.0 - sig) * kT * (2.0 * xv)  # 4 kT tilt across x in [-1, 1] favoring left well
        return (1.0 - sig) * u0 + sig * u1 + u_bridge

    def ef_fn(x: torch.Tensor, sig: torch.Tensor, temp: torch.Tensor):
        xv = x.squeeze(-1)
        e = energy_fn(x, sig, temp)
        du0 = kT * (40.0 * xv * (xv * xv - 1.0) - 0.6)
        du1 = kT * xv
        du_br = 4.0 * sig * (1.0 - sig) * kT * 2.0
        f = -((1.0 - sig) * du0 + sig * du1 + du_br).unsqueeze(-1)
        return e, f

    grid = np.linspace(-3.0, 3.0, 60001)
    u_grid = 10.0 * (grid ** 2 - 1.0) ** 2 - 0.6 * grid
    w_grid = np.exp(-(u_grid - u_grid.min()))
    p_right_exact = w_grid[grid > 0].sum() / w_grid.sum()
    dg_exact_kt = -math.log(p_right_exact / (1.0 - p_right_exact))

    sigmas = torch.linspace(0.0, 1.0, 6, dtype=torch.float64)
    K = len(sigmas)
    temps = torch.full((K,), T_K, dtype=torch.float64)
    masses = torch.tensor([[12.0]], dtype=torch.float64)
    hrex = SigmaHREX(energy_fn, ef_fn, masses, sigmas, temps, MDConfig(dt_fs=5.0, gamma_inv_fs=0.02, swap_interval=10))
    res = hrex.run(torch.full((K, 1), -1.0, dtype=torch.float64), n_steps=35000, save_every=10, seed=77)

    burn = res.frames.shape[0] // 5
    frames = res.frames[burn:]
    x_all = frames.reshape(-1, 1)
    N = x_all.shape[0]
    u_kn = np.zeros((K, N), dtype=np.float64)
    with torch.no_grad():
        for k in range(K):
            u_kn[k] = (energy_fn(x_all, torch.full((N,), sigmas[k].item(), dtype=torch.float64), torch.full((N,), T_K, dtype=torch.float64)) / kT).numpy()
    _, log_w_kn = solve_mbar(u_kn, np.full(K, frames.shape[0], dtype=np.float64))
    w0 = np.exp(log_w_kn[0])
    p_right_mbar = float(w0[(x_all.squeeze(-1) > 0.0).numpy()].sum())
    dg_mbar_kt = -math.log(p_right_mbar / (1.0 - p_right_mbar))
    assert res.pair_accept_rate.min().item() > 0.25, f"Biased bridge starved overlap: {res.pair_accept_rate}"
    assert abs(dg_mbar_kt - dg_exact_kt) < 0.15, f"Biased bridge leaked into sigma=0: {dg_mbar_kt:.3f} vs {dg_exact_kt:.3f}"


def test_adapt_sigma_ladder_improves_overlap_and_mbar():
    """Verify adapt_ladder fixes uneven acceptance on a steep nonlinear potential while preserving exact MBAR."""
    T_K = 300.0
    kT = KB * T_K

    # Steep (1 - sig)^3 weighting concentrates almost all energy change near sigma = 0
    def energy_fn(x: torch.Tensor, sig: torch.Tensor, temp: torch.Tensor) -> torch.Tensor:
        xv = x.squeeze(-1)
        u0 = kT * (10.0 * (xv * xv - 1.0) ** 2 - 0.5 * xv)
        u1 = kT * 0.5 * (xv * xv)
        w = (1.0 - sig) ** 3
        return w * u0 + (1.0 - w) * u1

    def ef_fn(x: torch.Tensor, sig: torch.Tensor, temp: torch.Tensor):
        xv = x.squeeze(-1)
        e = energy_fn(x, sig, temp)
        du0 = kT * (40.0 * xv * (xv * xv - 1.0) - 0.5)
        du1 = kT * xv
        w = (1.0 - sig) ** 3
        return e, -(w * du0 + (1.0 - w) * du1).unsqueeze(-1)

    grid = np.linspace(-3.0, 3.0, 60001)
    u_grid = 10.0 * (grid ** 2 - 1.0) ** 2 - 0.5 * grid
    w_grid = np.exp(-(u_grid - u_grid.min()))
    p_right_exact = w_grid[grid > 0].sum() / w_grid.sum()
    dg_exact_kt = -math.log(p_right_exact / (1.0 - p_right_exact))

    sigmas_lin = torch.linspace(0.0, 1.0, 8, dtype=torch.float64)
    K = len(sigmas_lin)
    temps = torch.full((K,), T_K, dtype=torch.float64)
    masses = torch.tensor([[12.0]], dtype=torch.float64)
    hrex = SigmaHREX(energy_fn, ef_fn, masses, sigmas_lin, temps, MDConfig(dt_fs=5.0, gamma_inv_fs=0.02, swap_interval=10))
    adapted_sig, pos_eq = hrex.adapt_ladder(
        torch.full((K, 1), -1.0, dtype=torch.float64), n_warmup_steps=1000, n_rounds=3, seed=11
    )
    # Interior rungs should shift denser toward sigma=0 where (1 - sig)^3 changes fastest
    assert adapted_sig[0].item() == 0.0 and adapted_sig[-1].item() == 1.0
    assert adapted_sig[1].item() < sigmas_lin[1].item()

    res = hrex.run(pos_eq, n_steps=30000, save_every=10, seed=19)
    assert res.pair_accept_rate.min().item() > 0.30, f"Adapted ladder min_acc too low: {res.pair_accept_rate}"

    burn = res.frames.shape[0] // 5
    frames = res.frames[burn:]
    x_all = frames.reshape(-1, 1)
    N = x_all.shape[0]
    u_kn = np.zeros((K, N), dtype=np.float64)
    with torch.no_grad():
        for k in range(K):
            u_kn[k] = (
                energy_fn(
                    x_all,
                    torch.full((N,), adapted_sig[k].item(), dtype=torch.float64),
                    torch.full((N,), T_K, dtype=torch.float64),
                ) / kT
            ).numpy()
    _, log_w_kn = solve_mbar(u_kn, np.full(K, frames.shape[0], dtype=np.float64))
    w0 = np.exp(log_w_kn[0])
    p_right_mbar = float(w0[(x_all.squeeze(-1) > 0.0).numpy()].sum())
    dg_mbar_kt = -math.log(p_right_mbar / (1.0 - p_right_mbar))
    assert abs(dg_mbar_kt - dg_exact_kt) < 0.15, f"Adapted ladder MBAR bias: {dg_mbar_kt:.3f} vs {dg_exact_kt:.3f}"
