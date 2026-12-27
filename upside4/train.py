"""Stage 1 (force matching + bonded-manifold torsional DSM) and Stage 2 (replay-buffer contrastive) trainer."""
from __future__ import annotations

from dataclasses import dataclass
import math
import numpy as np
import torch
from torch import Tensor

from upside4.constants import KB
from upside4.data import CompactMDCATHDataset, corrupt_dihedrals_wrapped
from upside4.geometry import nerf_reconstruct
from upside4.integrator import BAOABIntegrator, MDConfig, backbone_masses, init_velocities
from upside4.model import Upside4ForceField
from upside4.physics import relax_coil_e_phys


@dataclass
class TrainConfig:
    """Hyperparameters for Upside 4 Stage 1 + Stage 2 training."""
    lr: float = 3e-4
    weight_decay: float = 1e-5
    grad_clip: float = 10.0
    batch_size: int = 8
    w_fm: float = 1.0          # Stage 1: force matching weight at sigma = 0
    w_dsm: float = 1.0         # Stage 1: bonded-manifold torsional DSM weight at sigma in (0, 1)
    w_cd: float = 0.0          # Stage 2: replay-buffer contrastive weight (0 during Stage 1)
    cd_margin: float = 0.35    # Physical folding stability margin in kcal/mol/res
    cd_energy_reg: float = 2e-2  # L2 energy-scale stabilizer (kcal/mol/res)^2
    dsm_energy_reg: float = 1e-3  # Gauge anchor keeping arbitrary C(sigma) near 0 across sigma in [0, 1]
    dsm_sigma_min: float = 0.05
    dsm_sigma_max: float = 0.95
    p_evo_drop: float = 0.34   # CFG dropout -> 34% none, 33% bridge (unbiased sigma=0), 33% dual
    fm_prob: float | None = 0.45   # Force-matched mdCATH share in mixed datasets
    idp_prob: float | None = 0.15  # Disordered-protein (PED) share when IDPs are present
    replay_md_steps: int = 40
    replay_dt_fs: float = 2.0
    replay_reset_prob: float = 0.15


def force_matching_loss(
    ff: Upside4ForceField,
    pos: Tensor,
    forces_target: Tensor,
    seq: Tensor,
    temps: Tensor,
    evo_single: Tensor | None = None,
    evo_pair: Tensor | None = None,
    evo_mode: str = "none",
    create_graph: bool = True,
) -> Tensor:
    """Exact MS-CG force-matching MSE loss at sigma = 0 (kcal/(mol*A))^2."""
    _, f_pred = ff.energy_and_forces(
        pos, seq, sigma=0.0, temp=temps, evo_single=evo_single, evo_pair=evo_pair,
        evo_mode=evo_mode, create_graph=create_graph,
    )
    return ((f_pred - forces_target) ** 2).mean()


def torsional_dsm_loss(
    ff: Upside4ForceField,
    pos0: Tensor,
    seq: Tensor,
    temps: Tensor,
    sigma_min: float = 0.05,
    sigma_max: float = 0.95,
    evo_single: Tensor | None = None,
    evo_pair: Tensor | None = None,
    evo_mode: str = "none",
    energy_reg: float = 0.0,
    generator: torch.Generator | None = None,
    create_graph: bool = True,
) -> Tensor:
    """Bonded-manifold torsional denoising score matching on E_ebm(NeRF(theta_sigma), sigma, T).

    Trains E_ebm (and EvoBridgePotential when evo_mode is 'bridge'/'dual') across
    sigma in [sigma_min, sigma_max] without covalent spring interference.
    """
    B, L = pos0.shape[0], pos0.shape[1]
    sigma = sigma_min + (sigma_max - sigma_min) * torch.rand(
        (B,), dtype=pos0.dtype, device=pos0.device, generator=generator
    )
    phi_t, psi_t, omega0, score_phi, score_psi, std = corrupt_dihedrals_wrapped(
        pos0, sigma, generator=generator
    )
    phi_t = phi_t.detach().requires_grad_(True)
    psi_t = psi_t.detach().requires_grad_(True)

    pos_t = nerf_reconstruct(phi_t, psi_t, omega0, center=True)
    e_ebm = ff.ebm(
        pos_t, seq, sigma=sigma, temp=temps, evo_single=evo_single, evo_pair=evo_pair, evo_mode=evo_mode
    )

    d_phi, d_psi = torch.autograd.grad(
        e_ebm.sum(), (phi_t, psi_t), create_graph=create_graph, retain_graph=create_graph
    )
    inv_kt = (1.0 / (KB * temps)).unsqueeze(-1)
    pred_phi = -inv_kt * d_phi
    pred_psi = -inv_kt * d_psi

    res_phi = std * (pred_phi[:, 1:] - score_phi[:, 1:])
    res_psi = std * (pred_psi[:, :-1] - score_psi[:, :-1])
    loss = 0.5 * ((res_phi ** 2).mean() + (res_psi ** 2).mean())
    if energy_reg > 0.0:
        # Pin the arbitrary per-residue gauge offset C(sigma) smoothly near zero across sigma
        loss = loss + energy_reg * ((e_ebm / float(L)) ** 2).mean()
    return loss


class ReplayBuffer:
    """Per-domain replay buffer of negative conformations evolved under the current EBM (Stage 2)."""

    def __init__(self, n_domains: int, capacity_per_domain: int = 16):
        self.capacity = capacity_per_domain
        self.buffers: dict[int, list[Tensor]] = {i: [] for i in range(n_domains)}

    def sample_or_init(
        self,
        domain_idx: int,
        batch_size: int,
        L: int,
        dtype: torch.dtype,
        device: torch.device,
        reset_prob: float,
        rng: np.random.Generator,
        seq: Tensor | None = None,
        phys=None,
    ) -> Tensor:
        buf = self.buffers[domain_idx]
        out = []
        fresh_idx = []
        for b in range(batch_size):
            if len(buf) == 0 or rng.random() < reset_prob:
                # Fresh random-dihedral coil on the bonded polymer manifold
                phi = torch.tensor(rng.uniform(-math.pi, math.pi, size=(1, L)), dtype=dtype, device=device)
                psi = torch.tensor(rng.uniform(-math.pi, math.pi, size=(1, L)), dtype=dtype, device=device)
                out.append(nerf_reconstruct(phi, psi, center=True)[0])
                fresh_idx.append(b)
            else:
                pick = int(rng.integers(0, len(buf)))
                out.append(buf[pick].to(device=device, dtype=dtype))
        pos = torch.stack(out, dim=0)
        if fresh_idx and seq is not None:
            pos[fresh_idx] = relax_coil_e_phys(pos[fresh_idx], seq, phys=phys, n_steps=30)
        return pos

    def push(self, domain_idx: int, pos_neg: Tensor) -> None:
        buf = self.buffers[domain_idx]
        for b in range(pos_neg.shape[0]):
            buf.append(pos_neg[b].detach().cpu())
        if len(buf) > self.capacity:
            del buf[: len(buf) - self.capacity]


def contrastive_replay_loss(
    ff: Upside4ForceField,
    pos_pos: Tensor,
    seq: Tensor,
    temps: Tensor,
    domain_idx: int,
    replay: ReplayBuffer,
    cfg: TrainConfig,
    rng: np.random.Generator,
    evo_single: Tensor | None = None,
    evo_pair: Tensor | None = None,
    evo_mode: str = "none",
) -> Tensor:
    """Stage 2 Du & Mordatch / IRED contrastive loss pushing down data and raising visited misfolds."""
    B, L = pos_pos.shape[0], pos_pos.shape[1]
    pos_neg = replay.sample_or_init(
        domain_idx, B, L, pos_pos.dtype, pos_pos.device, cfg.replay_reset_prob, rng, seq=seq, phys=ff.phys
    )

    # Evolve negative samples via short annealed Langevin MD (sigma: 0.5 -> 0.0) without parameter grad
    masses = backbone_masses(L, pos_pos.dtype, pos_pos.device)

    def ef_fn(x, s, t):
        return ff.energy_and_forces(
            x, seq, sigma=s, temp=t, evo_single=evo_single, evo_pair=evo_pair, evo_mode=evo_mode, create_graph=False
        )

    integ = BAOABIntegrator(ef_fn, masses, MDConfig(dt_fs=cfg.replay_dt_fs, gamma_inv_fs=0.02))
    vel = init_velocities(pos_neg.shape, masses, temps)
    sig_sched = torch.linspace(0.5, 0.0, cfg.replay_md_steps, dtype=pos_pos.dtype, device=pos_pos.device)
    s0 = sig_sched[0].expand(B)
    _, f_neg = ef_fn(pos_neg, s0, temps)
    f_neg = f_neg.detach()
    for step_i in range(cfg.replay_md_steps):
        s_i = sig_sched[step_i].expand(B)
        pos_neg, vel, _, f_neg = integ.step(pos_neg, vel, f_neg, s_i, temps)

    pos_neg = pos_neg.detach()
    if not torch.isfinite(pos_neg).all():
        raise RuntimeError(f"Non-finite coordinates during Stage 2 replay MD for domain_idx={domain_idx}")
    replay.push(domain_idx, pos_neg)

    e_pos = ff.ebm(pos_pos, seq, sigma=0.0, temp=temps, evo_single=evo_single, evo_pair=evo_pair, evo_mode=evo_mode) / float(L)
    e_neg = ff.ebm(pos_neg, seq, sigma=0.0, temp=temps, evo_single=evo_single, evo_pair=evo_pair, evo_mode=evo_mode) / float(L)
    loss_cd = (
        torch.nn.functional.softplus(e_pos - e_neg + cfg.cd_margin).mean()
        + cfg.cd_energy_reg * ((e_pos ** 2).mean() + (e_neg ** 2).mean())
    )
    return loss_cd


def train_step(
    ff: Upside4ForceField,
    optimizer: torch.optim.Optimizer,
    dataset: CompactMDCATHDataset,
    cfg: TrainConfig,
    rng: np.random.Generator,
    device: torch.device | str,
    replay: ReplayBuffer | None = None,
) -> dict[str, float]:
    """Execute one optimization step combining Stage 1 (FM + DSM) and optional Stage 2 (CD)."""
    ff.train()
    optimizer.zero_grad(set_to_none=True)

    pos, forces, seq, temps, dom_idx = dataset.sample_batch(
        cfg.batch_size, rng, device, fm_prob=cfg.fm_prob, idp_prob=cfg.idp_prob
    )
    evo_s, evo_p = dataset.get_evo(dom_idx, device) if hasattr(dataset, "get_evo") else (None, None)
    has_evo = ff.ebm.cfg.use_evo and (evo_s is not None or evo_p is not None)
    # CFG dropout: drop evolutionary features to null token with prob p_evo_drop;
    # on kept steps alternate between "dual" (full CFG) and "bridge" (pure sigma=0 + evo search bridge)
    if has_evo and rng.random() >= cfg.p_evo_drop:
        evo_mode = "dual" if rng.random() < 0.5 else "bridge"
    else:
        evo_mode = "none"
        evo_s, evo_p = None, None

    total_val = 0.0
    metrics: dict[str, float] = {}

    # Backpropagate each double-backward term separately to halve peak VRAM (exact gradient sum)
    if cfg.w_fm > 0.0 and forces is not None:
        l_fm = force_matching_loss(
            ff, pos, forces, seq, temps, evo_single=evo_s, evo_pair=evo_p, evo_mode=evo_mode
        )
        (cfg.w_fm * l_fm).backward()
        fm_v = float(l_fm.detach().item())
        total_val += cfg.w_fm * fm_v
        metrics["loss_fm"] = fm_v
        metrics["force_rmse"] = math.sqrt(max(fm_v, 0.0))

    if cfg.w_dsm > 0.0:
        l_dsm = torsional_dsm_loss(
            ff,
            pos,
            seq,
            temps,
            sigma_min=cfg.dsm_sigma_min,
            sigma_max=cfg.dsm_sigma_max,
            evo_single=evo_s,
            evo_pair=evo_p,
            evo_mode=evo_mode,
            energy_reg=cfg.dsm_energy_reg,
        )
        (cfg.w_dsm * l_dsm).backward()
        dsm_v = float(l_dsm.detach().item())
        total_val += cfg.w_dsm * dsm_v
        metrics["loss_dsm"] = dsm_v

    if cfg.w_cd > 0.0:
        if replay is None:
            raise ValueError("ReplayBuffer required when w_cd > 0")
        l_cd = contrastive_replay_loss(
            ff, pos, seq, temps, dom_idx, replay, cfg, rng,
            evo_single=evo_s, evo_pair=evo_p, evo_mode=evo_mode,
        )
        (cfg.w_cd * l_cd).backward()
        cd_v = float(l_cd.detach().item())
        total_val += cfg.w_cd * cd_v
        metrics["loss_cd"] = cd_v

    grad_norm = torch.nn.utils.clip_grad_norm_(ff.ebm.parameters(), cfg.grad_clip)
    optimizer.step()

    metrics["loss_total"] = total_val
    metrics["grad_norm"] = float(grad_norm.item())
    return metrics
