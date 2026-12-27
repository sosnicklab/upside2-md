"""Fixed physical baseline potential E_phys(x) for Upside 4.

Contains only physical covalent backbone geometry (bonds, angles, periodic omega)
and smooth C^2 backbone + CB steric repulsion. Zero trained parameters.
All energies in kcal/mol, lengths in Angstrom.
"""
from __future__ import annotations

from dataclasses import dataclass
import math
import torch
from torch import Tensor, nn

from upside4.constants import (
    AA_CHARGES,
    ANGLE_CA_C_N,
    ANGLE_C_N_CA,
    ANGLE_N_CA_C,
    BOND_CA_C,
    BOND_C_N,
    BOND_N_CA,
    COULOMB_KCAL_A,
    GLY_IDX,
)
from upside4.geometry import place_virtual_sites, safe_norm, unit_vec


@dataclass(frozen=True)
class PhysicsConfig:
    """Configuration for fixed physical backbone baseline E_phys(x)."""
    # Equilibrium covalent geometry (Engh-Huber / CHARMM22*)
    bond_n_ca: float = BOND_N_CA
    bond_ca_c: float = BOND_CA_C
    bond_c_n: float = BOND_C_N
    angle_n_ca_c: float = ANGLE_N_CA_C
    angle_ca_c_n: float = ANGLE_CA_C_N
    angle_c_n_ca: float = ANGLE_C_N_CA

    # Harmonic spring stiffnesses (kcal/mol/A^2 for bonds, kcal/mol for cos-angles and omega)
    # Matched to CHARMM22* backbone springs (period at m=12 amu, k=700 is ~43 fs -> stable at dt=2.0 fs).
    k_bond_n_ca: float = 600.0
    k_bond_ca_c: float = 480.0
    k_bond_c_n: float = 700.0
    k_angle: float = 200.0
    k_omega: float = 30.0  # 2*k_omega = 60 kcal/mol cis-trans barrier

    # Smooth C^2 steric wall on (N, CA, C, CB) pairs with |i - j| >= 2
    steric_wall: float = 3.0        # Angstrom (matches Upside backbone_steric.h)
    steric_scale: float = 10.7      # kcal/mol (~4.0 E_up)
    steric_core_r: float = 2.6      # inner steep repulsive core radius (A)
    steric_core_k: float = 80.0     # kcal/mol/A^3 -> prevents neural holes at r -> 0

    # Long-range aqueous Debye-Huckel electrostatics on virtual CB sites (pH 7.0, I = 150 mM)
    use_debye_huckel: bool = True
    dh_eps_r: float = 78.3          # bulk water relative permittivity at ~300 K
    dh_lambda_A: float = 7.85       # Debye screening length at I = 150 mM (A)
    dh_r_on_A: float = 32.0         # C^2 quintic switch onset (A)
    dh_r_cut_A: float = 40.0        # C^2 quintic switch cutoff (A)


class PhysicalBaseline(nn.Module):
    """Differentiable physical backbone potential E_phys(x) in kcal/mol."""

    def __init__(self, cfg: PhysicsConfig | None = None):
        super().__init__()
        self.cfg = cfg if cfg is not None else PhysicsConfig()
        self.cos_n_ca_c = math.cos(self.cfg.angle_n_ca_c)
        self.cos_ca_c_n = math.cos(self.cfg.angle_ca_c_n)
        self.cos_c_n_ca = math.cos(self.cfg.angle_c_n_ca)
        self.register_buffer("aa_charges", torch.tensor(AA_CHARGES, dtype=torch.float32))

    def bond_energy(self, pos: Tensor) -> Tensor:
        """Harmonic bond stretching energy for N-CA, CA-C, C-N_next, shape (B,)."""
        n_pos = pos[..., 0, :]
        ca_pos = pos[..., 1, :]
        c_pos = pos[..., 2, :]

        d_nca = safe_norm(ca_pos - n_pos, dim=-1)
        d_cac = safe_norm(c_pos - ca_pos, dim=-1)
        d_cn = safe_norm(n_pos[..., 1:, :] - c_pos[..., :-1, :], dim=-1)

        e = (
            0.5 * self.cfg.k_bond_n_ca * ((d_nca - self.cfg.bond_n_ca) ** 2).sum(dim=-1)
            + 0.5 * self.cfg.k_bond_ca_c * ((d_cac - self.cfg.bond_ca_c) ** 2).sum(dim=-1)
            + 0.5 * self.cfg.k_bond_c_n * ((d_cn - self.cfg.bond_c_n) ** 2).sum(dim=-1)
        )
        return e

    def angle_energy(self, pos: Tensor) -> Tensor:
        """Cosine-harmonic angle bending energy (C^inf, no 1/sin singularity), shape (B,)."""
        n_pos = pos[..., 0, :]
        ca_pos = pos[..., 1, :]
        c_pos = pos[..., 2, :]

        # N_i - CA_i - C_i
        u_can = unit_vec(n_pos - ca_pos)
        u_cac = unit_vec(c_pos - ca_pos)
        cos_1 = (u_can * u_cac).sum(dim=-1)

        # CA_i - C_i - N_{i+1}
        u_cca = unit_vec(ca_pos[..., :-1, :] - c_pos[..., :-1, :])
        u_cn = unit_vec(n_pos[..., 1:, :] - c_pos[..., :-1, :])
        cos_2 = (u_cca * u_cn).sum(dim=-1)

        # C_{i-1} - N_i - CA_i
        u_nc = unit_vec(c_pos[..., :-1, :] - n_pos[..., 1:, :])
        u_nca = unit_vec(ca_pos[..., 1:, :] - n_pos[..., 1:, :])
        cos_3 = (u_nc * u_nca).sum(dim=-1)

        e = 0.5 * self.cfg.k_angle * (
            ((cos_1 - self.cos_n_ca_c) ** 2).sum(dim=-1)
            + ((cos_2 - self.cos_ca_c_n) ** 2).sum(dim=-1)
            + ((cos_3 - self.cos_c_n_ca) ** 2).sum(dim=-1)
        )
        return e

    def omega_energy(self, pos: Tensor, cis_mask: Tensor | None = None) -> Tensor:
        """Periodic cosine omega planarity energy k_omega * (1 - s * cos(omega)), shape (B,).

        s = -1 for trans (minimum at omega = pi), s = +1 for cis (minimum at omega = 0).
        Uses plane-normal dot product directly (no atan2 wraparound discontinuity).
        """
        n_pos = pos[..., 0, :]
        ca_pos = pos[..., 1, :]
        c_pos = pos[..., 2, :]

        b0 = c_pos[..., :-1, :] - ca_pos[..., :-1, :]
        b1 = n_pos[..., 1:, :] - c_pos[..., :-1, :]
        b2 = ca_pos[..., 1:, :] - n_pos[..., 1:, :]

        n1 = unit_vec(torch.linalg.cross(b0, b1, dim=-1))
        n2 = unit_vec(torch.linalg.cross(b1, b2, dim=-1))
        cos_omega = (n1 * n2).sum(dim=-1)

        if cis_mask is None:
            # All trans: minimum at cos_omega = -1 -> (1 + cos_omega)
            return self.cfg.k_omega * (1.0 + cos_omega).sum(dim=-1)
        # cis_mask[..., 1:] True means residue i has cis peptide bond before it (target cos_omega = +1)
        sign = torch.where(cis_mask[..., 1:], 1.0, -1.0)
        return self.cfg.k_omega * (1.0 - sign * cos_omega).sum(dim=-1)

    def steric_energy(self, pos: Tensor, seq: Tensor) -> Tensor:
        """Smooth C^2 repulsive wall over (N, CA, C, CB) pairs with |i - j| >= 2, shape (B,).

        Virtual CB is masked out for GLY residues.
        """
        _, _, pos_cb = place_virtual_sites(pos)
        # Assemble 4 sites per residue: (B, L, 4, 3)
        sites = torch.cat([pos, pos_cb.unsqueeze(-2)], dim=-2)
        B, L, _, _ = sites.shape

        # Residue-level pair mask: upper triangle with j - i >= 2
        idx = torch.arange(L, device=pos.device)
        res_pair_mask = (idx[None, :] - idx[:, None]) >= 2  # (L, L)

        # Site presence mask: (B, L, 4), False for GLY CB
        if seq.ndim == 1:
            seq_b = seq.unsqueeze(0).expand(B, -1)
        else:
            seq_b = seq
        site_valid = torch.ones((B, L, 4), dtype=torch.bool, device=pos.device)
        site_valid[..., 3] = seq_b != GLY_IDX

        # Flatten to (B, 4*L, 3) for fast batched distance evaluation
        flat_pos = sites.reshape(B, 4 * L, 3)
        # Pair mask in atom space: (L, 4, L, 4) -> (4L, 4L)
        atom_res_mask = res_pair_mask[:, None, :, None].expand(L, 4, L, 4).reshape(4 * L, 4 * L)
        pair_valid = atom_res_mask.unsqueeze(0) & site_valid[:, :, None].reshape(B, 4 * L, 1) & site_valid[:, None, :].reshape(B, 1, 4 * L)

        diff = flat_pos[:, :, None, :] - flat_pos[:, None, :, :]
        r = torch.sqrt((diff * diff).sum(dim=-1) + 1e-12)

        # Smooth C^2 wall turning on below r_wall: E_wall = scale * (1 - r / r_wall)^3 (C^2 at r_wall)
        # plus steeper core below steric_core_r: k_core * (r_core - r)^3
        wall_pen = torch.relu(1.0 - r / self.cfg.steric_wall)
        core_pen = torch.relu(self.cfg.steric_core_r - r)
        e_pair = self.cfg.steric_scale * (wall_pen ** 3) + self.cfg.steric_core_k * (core_pen ** 3)
        e_pair = torch.where(pair_valid, e_pair, torch.zeros_like(e_pair))
        return e_pair.sum(dim=(-1, -2))

    def electrostatic_energy(self, pos: Tensor, seq: Tensor) -> Tensor:
        """Screened aqueous Debye-Huckel electrostatics on virtual CB sites (|i - j| >= 2), shape (B,)."""
        B, L = pos.shape[0], pos.shape[1]
        if not self.cfg.use_debye_huckel or L < 3:
            return torch.zeros((B,), dtype=pos.dtype, device=pos.device)

        _, _, pos_cb = place_virtual_sites(pos)
        seq_b = seq.unsqueeze(0).expand(B, -1) if seq.ndim == 1 else seq
        q = self.aa_charges.to(dtype=pos.dtype, device=pos.device)[seq_b]  # (B, L)
        qq = q.unsqueeze(2) * q.unsqueeze(1)  # (B, L, L)

        idx = torch.arange(L, device=pos.device)
        pair_mask = ((idx[None, :] - idx[:, None]) >= 2).unsqueeze(0)  # (1, L, L)

        diff = pos_cb[:, :, None, :] - pos_cb[:, None, :, :]
        r2 = (diff * diff).sum(dim=-1)
        # Keep non-pair entries at r=1.0 so 1/r and sqrt gradients are strictly finite in double-backward
        r = torch.sqrt(torch.where(pair_mask, r2, torch.ones_like(r2)))

        # C^2 quintic switching function: 1 for r <= r_on, 0 for r >= r_cut
        u = torch.clamp(
            (r - self.cfg.dh_r_on_A) / (self.cfg.dh_r_cut_A - self.cfg.dh_r_on_A),
            min=0.0,
            max=1.0,
        )
        sw = 1.0 - (u ** 3) * (10.0 - 15.0 * u + 6.0 * (u ** 2))

        prefactor = COULOMB_KCAL_A / self.cfg.dh_eps_r
        e_pair = prefactor * qq * torch.exp(-r / self.cfg.dh_lambda_A) / r * sw
        e_pair = torch.where(pair_mask, e_pair, torch.zeros_like(e_pair))
        return e_pair.sum(dim=(-1, -2))

    def forward(
        self,
        pos: Tensor,
        seq: Tensor,
        cis_mask: Tensor | None = None,
    ) -> Tensor:
        """Total physical baseline energy E_phys(x) in kcal/mol, shape (B,)."""
        return (
            self.bond_energy(pos)
            + self.angle_energy(pos)
            + self.omega_energy(pos, cis_mask=cis_mask)
            + self.steric_energy(pos, seq=seq)
            + self.electrostatic_energy(pos, seq=seq)
        )


def relax_coil_e_phys(
    pos: Tensor,
    seq: Tensor,
    phys: PhysicalBaseline | None = None,
    n_steps: int = 40,
    max_step_A: float = 0.05,
) -> Tensor:
    """Resolve initial random-coil steric clashes under E_phys alone (standard MD energy minimization)."""
    if phys is None:
        phys = PhysicalBaseline().to(pos.device)
    x = pos.detach().clone()
    for _ in range(n_steps):
        x_req = x.detach().requires_grad_(True)
        e = phys(x_req, seq)
        f = -torch.autograd.grad(e.sum(), x_req)[0].detach()
        fnorm = torch.linalg.norm(f, dim=-1, keepdim=True)
        x = x + max_step_A * f / (fnorm + 50.0)
    x = x - x[:, :, 1:2, :].mean(dim=1, keepdim=True)
    return x.detach()
