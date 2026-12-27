"""BAOAB Langevin dynamics, sigma-ladder Hamiltonian Replica Exchange (HREX), and MBAR.

Standard units: Angstrom, kcal/mol, kcal/(mol*A), Kelvin, amu, fs.
"""
from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Callable
import numpy as np
import torch
from torch import Tensor

from upside4.constants import BB_MASSES, FORCE_TO_ACCEL, KB


@dataclass
class MDConfig:
    """Configuration for BAOAB Langevin integration."""
    dt_fs: float = 2.0            # timestep in femtoseconds
    gamma_inv_fs: float = 0.01    # friction coefficient (0.01 fs^-1 = 10 ps^-1)
    swap_interval: int = 25       # steps between HREX swap attempts


def backbone_masses(L: int, dtype: torch.dtype, device: torch.device) -> Tensor:
    """Return atom mass tensor of shape (1, L, 3, 1) in amu."""
    m = torch.tensor(BB_MASSES, dtype=dtype, device=device)  # (3,)
    return m.view(1, 1, 3, 1).expand(1, L, 3, 1)


def init_velocities(
    shape: tuple[int, ...],
    masses: Tensor,
    temps: Tensor,
    generator: torch.Generator | None = None,
) -> Tensor:
    """Draw Maxwell-Boltzmann initial velocities in A/fs."""
    # shape = (B, L, 3, 3) or (B, ...); temps shape = (B,)
    t_view = temps.view((temps.shape[0],) + (1,) * (len(shape) - 1))
    sigma_v = torch.sqrt(KB * t_view * FORCE_TO_ACCEL / masses)
    noise = torch.randn(shape, dtype=masses.dtype, device=masses.device, generator=generator)
    return sigma_v * noise


def kinetic_energy_ratio(vel: Tensor, masses: Tensor, temps: Tensor) -> Tensor:
    """Return KE / (1.5 * N_atoms * k_B * T) per replica, shape (B,).

    Equipartition value is 1.000.
    """
    B = vel.shape[0]
    ke = 0.5 * (masses * vel * vel).reshape(B, -1).sum(dim=-1) / FORCE_TO_ACCEL
    n_dof = vel.reshape(B, -1).shape[1]
    return ke / (0.5 * n_dof * KB * temps)


def max_cn_bond(pos: Tensor) -> Tensor:
    """Maximum peptide C-N bond length per replica in Angstrom, shape (B,)."""
    c_pos = pos[..., :-1, 2, :]
    n_next = pos[..., 1:, 0, :]
    d_cn = torch.linalg.norm(n_next - c_pos, dim=-1)
    return d_cn.max(dim=-1).values


class BAOABIntegrator:
    """Batched BAOAB Langevin integrator for any conservative force callable.

    Works on both protein tensors (B, L, 3, 3) and general test coordinates (B, D).
    """

    def __init__(
        self,
        energy_and_forces_fn: Callable[[Tensor, Tensor, Tensor], tuple[Tensor, Tensor]],
        masses: Tensor,
        cfg: MDConfig | None = None,
    ):
        self.ef_fn = energy_and_forces_fn
        self.masses = masses
        self.cfg = cfg if cfg is not None else MDConfig()
        self.c1 = math.exp(-self.cfg.gamma_inv_fs * self.cfg.dt_fs)
        self.c2 = math.sqrt(max(1.0 - self.c1 * self.c1, 0.0))

    def step(
        self,
        pos: Tensor,
        vel: Tensor,
        forces: Tensor,
        sigmas: Tensor,
        temps: Tensor,
        generator: torch.Generator | None = None,
    ) -> tuple[Tensor, Tensor, Tensor, Tensor]:
        """Advance (pos, vel) by one BAOAB step; return (pos, vel, energy, forces)."""
        dt = self.cfg.dt_fs
        inv_m = FORCE_TO_ACCEL / self.masses

        # B: half velocity kick
        vel = vel + (0.5 * dt) * forces * inv_m
        # A: half position drift
        pos = pos + (0.5 * dt) * vel
        # O: exact Ornstein-Uhlenbeck thermostat
        t_view = temps.view((temps.shape[0],) + (1,) * (pos.ndim - 1))
        sigma_v = torch.sqrt(KB * t_view * inv_m)
        noise = torch.randn(vel.shape, dtype=vel.dtype, device=vel.device, generator=generator)
        vel = self.c1 * vel + self.c2 * sigma_v * noise
        # A: half position drift
        pos = pos + (0.5 * dt) * vel
        # Force evaluation
        energy, forces = self.ef_fn(pos, sigmas, temps)
        # B: half velocity kick
        vel = vel + (0.5 * dt) * forces * inv_m
        return pos, vel, energy.detach(), forces.detach()


@dataclass
class HREXResult:
    """Output trajectory and diagnostics from a sigma-HREX run."""
    frames: Tensor            # (n_frames, K, ...) positions
    energies: Tensor          # (n_frames, K) energy at each replica's own (sigma_k, T_k)
    ke_ratios: Tensor         # (n_frames, K) KE / (0.5 * n_dof * k_B * T)
    pair_accept_rate: Tensor  # (K - 1,) acceptance fraction per adjacent pair
    round_trips: int          # total bottom -> top -> bottom round trips across walkers
    walker_trace: Tensor      # (n_frames, K) walker index occupying each rung


class SigmaHREX:
    """Exact Hamiltonian Replica Exchange over a (sigma_k, T_k) ladder.

    Every rung k has an explicit scalar Hamiltonian E(x, sigma_k, T_k), so
    Metropolis swaps obey exact detailed balance with velocity rescaling.
    """

    def __init__(
        self,
        energy_fn: Callable[[Tensor, Tensor, Tensor], Tensor],
        energy_and_forces_fn: Callable[[Tensor, Tensor, Tensor], tuple[Tensor, Tensor]],
        masses: Tensor,
        sigmas: Tensor,
        temps: Tensor,
        cfg: MDConfig | None = None,
    ):
        if sigmas.ndim != 1 or temps.ndim != 1 or sigmas.shape != temps.shape:
            raise ValueError("sigmas and temps must be 1D tensors of equal length K")
        self.K = sigmas.shape[0]
        self.energy_fn = energy_fn
        self.ef_fn = energy_and_forces_fn
        self.masses = masses
        self.sigmas = sigmas
        self.temps = temps
        self.cfg = cfg if cfg is not None else MDConfig()
        self.integrator = BAOABIntegrator(energy_and_forces_fn, masses, self.cfg)

    def _attempt_swaps(
        self,
        pos: Tensor,
        vel: Tensor,
        energy: Tensor,
        forces: Tensor,
        parity: int,
        walker_id: list[int],
        walker_dir: list[int],
        pair_attempts: list[int],
        pair_accepts: list[int],
        rng: np.random.Generator,
    ) -> tuple[Tensor, Tensor, Tensor, Tensor, int]:
        """Attempt alternating even/odd adjacent swaps with exact Metropolis criterion."""
        pairs = [(k, k + 1) for k in range(parity, self.K - 1, 2)]
        if not pairs:
            return pos, vel, energy, forces, 0

        idx_a = torch.tensor([p[0] for p in pairs], device=pos.device)
        idx_b = torch.tensor([p[1] for p in pairs], device=pos.device)

        # Evaluate cross energies in one batched forward pass (no grad)
        pos_cross = torch.cat([pos[idx_b], pos[idx_a]], dim=0)
        sig_cross = torch.cat([self.sigmas[idx_a], self.sigmas[idx_b]], dim=0)
        tmp_cross = torch.cat([self.temps[idx_a], self.temps[idx_b]], dim=0)
        with torch.no_grad():
            e_cross = self.energy_fn(pos_cross, sig_cross, tmp_cross)
        m = len(pairs)
        e_a_at_xb = e_cross[:m]
        e_b_at_xa = e_cross[m:]

        beta_a = 1.0 / (KB * self.temps[idx_a])
        beta_b = 1.0 / (KB * self.temps[idx_b])
        log_acc = beta_a * (energy[idx_a] - e_a_at_xb) + beta_b * (energy[idx_b] - e_b_at_xa)
        log_acc_np = log_acc.detach().cpu().numpy()

        accepted_rungs = []
        new_round_trips = 0
        pos = pos.clone()
        vel = vel.clone()
        energy = energy.clone()

        for p_idx, (a, b) in enumerate(pairs):
            pair_attempts[a] += 1
            if log_acc_np[p_idx] >= 0.0 or math.log(rng.random()) < log_acc_np[p_idx]:
                pair_accepts[a] += 1
                # Swap coordinates
                pa = pos[a].clone()
                pos[a] = pos[b]
                pos[b] = pa
                # Swap and rescale velocities for exact detailed balance (A7/A148)
                scale = math.sqrt(float(self.temps[a].item() / self.temps[b].item()))
                va = vel[a].clone()
                vel[a] = vel[b] * scale
                vel[b] = va / scale
                # Update energies
                energy[a] = e_a_at_xb[p_idx]
                energy[b] = e_b_at_xa[p_idx]
                # Track walkers and round trips
                walker_id[a], walker_id[b] = walker_id[b], walker_id[a]
                for rung in (a, b):
                    w = walker_id[rung]
                    if rung == 0 and walker_dir[w] == -1:
                        walker_dir[w] = 1
                        new_round_trips += 1
                    elif rung == self.K - 1 and walker_dir[w] == 1:
                        walker_dir[w] = -1
                accepted_rungs.extend([a, b])

        if accepted_rungs:
            # Re-evaluate full fixed-shape batch K so torch.compile sees static shapes (only every swap_interval steps)
            e_new, f_new = self.ef_fn(pos, self.sigmas, self.temps)
            forces = f_new.detach()
            energy = e_new.detach()

        return pos, vel, energy, forces, new_round_trips

    def adapt_ladder(
        self,
        pos_init: Tensor,
        n_warmup_steps: int = 200,
        n_rounds: int = 3,
        seed: int = 0,
    ) -> tuple[Tensor, Tensor]:
        """Adapt interior sigma rungs (fixing sigma_0=0, sigma_{K-1}=1) for uniform swap acceptance.

        Uses cumulative thermodynamic resistance R_k = sum_{j<k} max(-log(max(a_j, 1e-3)), 0.05)
        to place interior rungs at equal-resistance quantiles before fixed-ladder production HREX.
        Exact detailed balance holds because the ladder is frozen before production run().
        """
        if self.K < 3:
            return self.sigmas.clone(), pos_init.clone()
        pos = pos_init.clone().detach()
        for r in range(n_rounds):
            res = self.run(pos, n_steps=n_warmup_steps, save_every=n_warmup_steps, seed=seed + 1000 * r)
            pos = res.frames[-1].to(pos.device)
            acc = res.pair_accept_rate.detach().cpu().numpy().astype(np.float64)
            sig = self.sigmas.detach().cpu().numpy().astype(np.float64)
            # Thermodynamic resistance per interval (monotone positive)
            res_step = np.maximum(-np.log(np.clip(acc, 1e-3, 1.0)), 0.05)
            cum_r = np.concatenate([[0.0], np.cumsum(res_step)])
            targets = np.linspace(0.0, cum_r[-1], self.K)
            new_sig = np.interp(targets, cum_r, sig)
            new_sig[0] = float(sig[0])
            new_sig[-1] = float(sig[-1])
            # Dampen update slightly to avoid oscillation
            sig_next = 0.7 * new_sig + 0.3 * sig
            sig_next[0] = float(sig[0])
            sig_next[-1] = float(sig[-1])
            self.sigmas = torch.tensor(sig_next, dtype=self.sigmas.dtype, device=self.sigmas.device)
        return self.sigmas.clone(), pos

    def run(
        self,
        pos_init: Tensor,
        n_steps: int,
        save_every: int = 50,
        seed: int = 0,
    ) -> HREXResult:
        """Run K-replica sigma-HREX for n_steps, saving frames every save_every steps."""
        if pos_init.shape[0] != self.K:
            raise ValueError(f"Expected pos_init batch {self.K}, got {pos_init.shape[0]}")

        gen = torch.Generator(device=pos_init.device).manual_seed(seed)
        rng = np.random.default_rng(seed)

        pos = pos_init.clone().detach()
        vel = init_velocities(pos.shape, self.masses, self.temps, generator=gen)
        energy, forces = self.ef_fn(pos, self.sigmas, self.temps)
        energy, forces = energy.detach(), forces.detach()

        walker_id = list(range(self.K))
        # +1 means heading up toward K-1, -1 means reached K-1 and heading back to 0
        walker_dir = [1 if k < self.K - 1 else -1 for k in range(self.K)]
        pair_attempts = [0] * (self.K - 1)
        pair_accepts = [0] * (self.K - 1)
        round_trips = 0

        frames_list: list[Tensor] = []
        energies_list: list[Tensor] = []
        ke_list: list[Tensor] = []
        walker_list: list[list[int]] = []

        parity = 0
        for step_idx in range(1, n_steps + 1):
            pos, vel, energy, forces = self.integrator.step(
                pos, vel, forces, self.sigmas, self.temps, generator=gen
            )
            if self.cfg.swap_interval > 0 and step_idx % self.cfg.swap_interval == 0:
                pos, vel, energy, forces, rt = self._attempt_swaps(
                    pos, vel, energy, forces, parity,
                    walker_id, walker_dir, pair_attempts, pair_accepts, rng
                )
                round_trips += rt
                parity = 1 - parity

            if step_idx % save_every == 0:
                frames_list.append(pos.detach().cpu())
                energies_list.append(energy.detach().cpu())
                ke_list.append(kinetic_energy_ratio(vel, self.masses, self.temps).detach().cpu())
                walker_list.append(list(walker_id))

        accept_rates = torch.tensor(
            [a / max(t, 1) for a, t in zip(pair_accepts, pair_attempts)],
            dtype=torch.float64,
        )
        return HREXResult(
            frames=torch.stack(frames_list, dim=0),
            energies=torch.stack(energies_list, dim=0),
            ke_ratios=torch.stack(ke_list, dim=0),
            pair_accept_rate=accept_rates,
            round_trips=round_trips,
            walker_trace=torch.tensor(walker_list, dtype=torch.long),
        )


def solve_mbar(u_kn: np.ndarray, n_k: np.ndarray, max_iter: int = 2000, tol: float = 1e-10) -> tuple[np.ndarray, np.ndarray]:
    """Self-consistent MBAR solver (Shirts & Chodera 2008).

    Args:
        u_kn: (K, N) reduced potential matrix beta_k * E_k(x_n) for all pooled samples N.
        n_k: (K,) number of samples drawn from each state k (sum(n_k) == N).

    Returns:
        f_k: (K,) dimensionless free energies (with f_k[0] = 0).
        log_w_kn: (K, N) log normalized MBAR weights of sample n at state k.
    """
    u_kn = np.asarray(u_kn, dtype=np.float64)
    n_k = np.asarray(n_k, dtype=np.float64)
    K, N = u_kn.shape
    log_n = np.log(n_k)
    f_k = np.zeros(K, dtype=np.float64)

    def _logsumexp(a: np.ndarray, axis: int) -> np.ndarray:
        m = np.max(a, axis=axis, keepdims=True)
        return np.squeeze(m + np.log(np.sum(np.exp(a - m), axis=axis, keepdims=True)), axis=axis)

    for _ in range(max_iter):
        # log_denom[n] = log sum_l N_l exp(f_l - u_ln)
        log_denom = _logsumexp((log_n + f_k)[:, None] - u_kn, axis=0)  # (N,)
        f_new = -_logsumexp(-u_kn - log_denom[None, :], axis=1)
        f_new -= f_new[0]
        if np.max(np.abs(f_new - f_k)) < tol:
            f_k = f_new
            break
        f_k = f_new

    log_denom = _logsumexp((log_n + f_k)[:, None] - u_kn, axis=0)
    log_w_kn = f_k[:, None] - u_kn - log_denom[None, :]
    # Normalize each row strictly
    log_w_kn -= _logsumexp(log_w_kn, axis=1)[:, None]
    return f_k, log_w_kn


def nonlinear_sigma_ladder(
    K: int,
    power: float = 2.0,
    dtype: torch.dtype = torch.float32,
    device: torch.device | str = "cpu",
) -> Tensor:
    """Power-law sigma ladder in [0, 1], denser near sigma=0 where |dE/dsigma| is largest."""
    return torch.linspace(0.0, 1.0, K, dtype=dtype, device=device) ** power
