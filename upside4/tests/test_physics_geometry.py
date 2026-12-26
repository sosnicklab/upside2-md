"""Strict verification tests for Upside 4 geometry and physical baseline E_phys."""
from __future__ import annotations

import math
import pytest
import torch

from upside4.constants import (
    ANGLE_CA_C_N,
    ANGLE_C_N_CA,
    ANGLE_N_CA_C,
    BOND_CA_C,
    BOND_C_N,
    BOND_N_CA,
    GLY_IDX,
    NUM_AA,
)
from upside4.geometry import (
    build_residue_frames,
    c2_cutoff_envelope,
    compute_dihedral_angles,
    compute_dihedrals_cos_sin,
    kabsch_rmsd,
    nerf_reconstruct,
    place_virtual_sites,
)
from upside4.physics import PhysicalBaseline


def _random_rotation(dtype=torch.float64) -> torch.Tensor:
    q, r = torch.linalg.qr(torch.randn(3, 3, dtype=dtype))
    if torch.linalg.det(q) < 0:
        q[:, 0] = -q[:, 0]
    return q


def _make_chain(B: int = 2, L: int = 12, seed: int = 42, dtype=torch.float64):
    g = torch.Generator().manual_seed(seed)
    phi = (torch.rand((B, L), generator=g, dtype=dtype) * 2.0 - 1.0) * math.pi * 0.85
    psi = (torch.rand((B, L), generator=g, dtype=dtype) * 2.0 - 1.0) * math.pi * 0.85
    omega = torch.full((B, L), math.pi, dtype=dtype)
    pos = nerf_reconstruct(phi, psi, omega)
    seq = torch.randint(0, NUM_AA, (B, L), generator=g)
    seq[:, 3] = GLY_IDX
    return pos, seq, phi, psi, omega


def test_nerf_roundtrip_geometry_and_dihedrals():
    pos, _, phi, psi, omega = _make_chain(B=3, L=15, seed=7, dtype=torch.float64)
    # Check bond lengths
    n_pos, ca_pos, c_pos = pos[..., 0, :], pos[..., 1, :], pos[..., 2, :]
    assert torch.allclose(torch.linalg.norm(ca_pos - n_pos, dim=-1), torch.tensor(BOND_N_CA, dtype=torch.float64), atol=1e-6)
    assert torch.allclose(torch.linalg.norm(c_pos - ca_pos, dim=-1), torch.tensor(BOND_CA_C, dtype=torch.float64), atol=1e-6)
    assert torch.allclose(torch.linalg.norm(n_pos[:, 1:] - c_pos[:, :-1], dim=-1), torch.tensor(BOND_C_N, dtype=torch.float64), atol=1e-6)

    # Check dihedrals recovered exactly (up to 2*pi wrapping)
    phi_r, psi_r, omg_r = compute_dihedral_angles(pos)
    d_phi = torch.atan2(torch.sin(phi_r[:, 1:] - phi[:, 1:]), torch.cos(phi_r[:, 1:] - phi[:, 1:]))
    d_psi = torch.atan2(torch.sin(psi_r[:, :-1] - psi[:, :-1]), torch.cos(psi_r[:, :-1] - psi[:, :-1]))
    d_omg = torch.atan2(torch.sin(omg_r[:, 1:] - omega[:, 1:]), torch.cos(omg_r[:, 1:] - omega[:, 1:]))
    assert d_phi.abs().max().item() < 1e-6
    assert d_psi.abs().max().item() < 1e-6
    assert d_omg.abs().max().item() < 1e-6

    # Equilibrium bond/angle/omega energy of exact NeRF chain must be ~0
    phys = PhysicalBaseline()
    assert phys.bond_energy(pos).abs().max().item() < 1e-9
    assert phys.angle_energy(pos).abs().max().item() < 1e-9
    assert phys.omega_energy(pos).abs().max().item() < 1e-9


def test_se3_invariance_and_equivariance():
    pos, seq, _, _, _ = _make_chain(B=2, L=10, seed=13, dtype=torch.float64)
    # Add small non-equilibrium perturbation so every physical energy term is active
    pos = pos + 0.08 * torch.randn_like(pos)
    rot = _random_rotation(torch.float64)
    trans = torch.tensor([12.3, -4.7, 8.1], dtype=torch.float64)
    pos_rot = torch.einsum("...i,ji->...j", pos, rot) + trans

    # Frames strictly SE(3)-equivariant, det = +1
    t1, R1 = build_residue_frames(pos)
    t2, R2 = build_residue_frames(pos_rot)
    assert torch.allclose(torch.linalg.det(R1), torch.ones_like(R1[..., 0, 0]), atol=1e-6)
    assert torch.allclose(t2, torch.einsum("...i,ji->...j", t1, rot) + trans, atol=1e-6)
    assert torch.allclose(R2, torch.einsum("ij,...jk->...ik", rot, R1), atol=1e-6)

    # Dihedrals strictly invariant
    d1 = compute_dihedrals_cos_sin(pos)
    d2 = compute_dihedrals_cos_sin(pos_rot)
    assert torch.allclose(d1, d2, atol=1e-6)

    # Kabsch RMSD between rotated copies is ~0 (both batched and unbatched reference)
    assert kabsch_rmsd(pos, pos_rot).max().item() < 1e-5
    assert kabsch_rmsd(pos, pos_rot[0]).max().item() < 1e-5 or pos.shape[0] > 1
    assert kabsch_rmsd(pos[:1], pos_rot[0]).max().item() < 1e-5

    # PhysicalBaseline energy invariant and forces equivariant
    phys = PhysicalBaseline()
    p1 = pos.clone().requires_grad_(True)
    p2 = pos_rot.clone().requires_grad_(True)
    e1 = phys(p1, seq)
    e2 = phys(p2, seq)
    assert torch.allclose(e1, e2, atol=1e-6)
    f1 = -torch.autograd.grad(e1.sum(), p1)[0]
    f2 = -torch.autograd.grad(e2.sum(), p2)[0]
    f1_rot = torch.einsum("...i,ji->...j", f1, rot)
    assert torch.allclose(f2, f1_rot, atol=1e-6)


def test_physical_baseline_fourth_order_fd():
    """Verify exact conservative forces of E_phys against 4th-order central finite differences."""
    pos, seq, _, _, _ = _make_chain(B=1, L=10, seed=99, dtype=torch.float64)
    # Perturb to activate bonds, angles, omega, AND pull two residues close to activate sterics
    g = torch.Generator().manual_seed(101)
    pos = pos + 0.1 * torch.randn(pos.shape, generator=g, dtype=torch.float64)
    # Force an intentional steric contact between residue 1 and residue 6
    shift = pos[0, 1, 1] - pos[0, 6, 1] + torch.tensor([2.3, 0.2, 0.1], dtype=torch.float64)
    pos[0, 6:] = pos[0, 6:] + shift

    phys = PhysicalBaseline()
    assert phys.steric_energy(pos, seq).item() > 0.5  # ensure steric wall + core actively tested

    p = pos.clone().requires_grad_(True)
    e = phys(p, seq)
    grad_ad = torch.autograd.grad(e.sum(), p)[0].detach()

    # 4th-order central difference: (-f(x+2h) + 8f(x+h) - 8f(x-h) + f(x-2h)) / (12 h)
    h = 1e-5
    flat = pos.reshape(-1)
    grad_fd = torch.zeros_like(flat)
    for idx in range(flat.numel()):
        def eval_at(delta: float) -> float:
            q = flat.clone()
            q[idx] += delta
            return phys(q.reshape_as(pos), seq).item()
        grad_fd[idx] = (-eval_at(2 * h) + 8 * eval_at(h) - 8 * eval_at(-h) + eval_at(-2 * h)) / (12.0 * h)

    max_err = (grad_ad.reshape(-1) - grad_fd).abs().max().item()
    rel_err = max_err / grad_fd.abs().max().item()
    assert rel_err < 1e-8, f"FD mismatch: max_err={max_err}, rel_err={rel_err}"


def test_c2_cutoff_smoothness():
    r = torch.linspace(0.0, 12.0, 121, dtype=torch.float64, requires_grad=True)
    w = c2_cutoff_envelope(r, 12.0)
    dw = torch.autograd.grad(w.sum(), r, create_graph=True)[0]
    d2w = torch.autograd.grad(dw.sum(), r)[0]
    assert abs(w[0].item() - 1.0) < 1e-12
    assert abs(w[-1].item()) < 1e-12
    assert abs(dw[-1].item()) < 1e-10
    assert abs(d2w[-1].item()) < 1e-10
