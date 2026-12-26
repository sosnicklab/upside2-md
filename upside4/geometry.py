"""Differentiable SE(3) residue frames, dihedrals, virtual sites, NeRF, and observables."""
from __future__ import annotations

import math
import torch
from torch import Tensor

from upside4.constants import (
    ANGLE_CA_C_N,
    ANGLE_C_N_CA,
    ANGLE_N_CA_C,
    BOND_CA_C,
    BOND_C_N,
    BOND_N_CA,
    CB_LOCAL,
    H_BOND_LEN,
    O_BOND_LEN,
)


def safe_norm(v: Tensor, dim: int = -1, keepdim: bool = False, eps: float = 1e-12) -> Tensor:
    """Smooth Euclidean norm sqrt(||v||^2 + eps) with finite derivative at 0."""
    return torch.sqrt((v * v).sum(dim=dim, keepdim=keepdim) + eps)


def unit_vec(v: Tensor, dim: int = -1, eps: float = 1e-12) -> Tensor:
    return v / safe_norm(v, dim=dim, keepdim=True, eps=eps)


def c2_cutoff_envelope(r: Tensor, r_cut: float) -> Tensor:
    """C^2 quintic switching function: 1 at r=0, 0 with zero 1st/2nd derivs at r=r_cut."""
    u = torch.clamp(r / r_cut, 0.0, 1.0)
    u3 = u * u * u
    return 1.0 - u3 * (10.0 - 15.0 * u + 6.0 * u * u)


def build_residue_frames(pos: Tensor) -> tuple[Tensor, Tensor]:
    """Build strictly right-handed SE(3) frames from backbone (N, CA, C).

    Args:
        pos: (..., L, 3, 3) coordinates of (N, CA, C) in Angstrom.

    Returns:
        origin: (..., L, 3) CA coordinates.
        rot: (..., L, 3, 3) rotation matrices with columns [e1, e2, e3], det(rot) = +1.
    """
    n_pos = pos[..., 0, :]
    ca_pos = pos[..., 1, :]
    c_pos = pos[..., 2, :]

    e1 = unit_vec(c_pos - ca_pos)
    u_n = n_pos - ca_pos
    e2 = unit_vec(u_n - (u_n * e1).sum(dim=-1, keepdim=True) * e1)
    e3 = torch.linalg.cross(e1, e2, dim=-1)
    rot = torch.stack([e1, e2, e3], dim=-1)
    return ca_pos, rot


def place_virtual_sites(pos: Tensor) -> tuple[Tensor, Tensor, Tensor]:
    """Deterministically and differentiably place virtual H, O, and L-CB sites.

    Args:
        pos: (..., L, 3, 3) coordinates of (N, CA, C).

    Returns:
        pos_H: (..., L, 3) amide H (residue 0 uses N-CA bisector fallback; masked in H-bond).
        pos_O: (..., L, 3) carbonyl O (residue L-1 uses CA-C fallback; masked in H-bond).
        pos_CB: (..., L, 3) L-amino-acid CB (masked for GLY by caller).
    """
    n_pos = pos[..., 0, :]
    ca_pos = pos[..., 1, :]
    c_pos = pos[..., 2, :]

    # CB from local residue frame
    ca_origin, rot = build_residue_frames(pos)
    cb_loc = torch.tensor(CB_LOCAL, dtype=pos.dtype, device=pos.device)
    pos_cb = ca_origin + torch.einsum("...lij,j->...li", rot, cb_loc)

    # Amide H on residues 1..L-1: along unit(unit(N_i - C_{i-1}) + unit(N_i - CA_i))
    u_nc = unit_vec(n_pos[..., 1:, :] - c_pos[..., :-1, :])
    u_nca = unit_vec(n_pos[..., 1:, :] - ca_pos[..., 1:, :])
    dir_h_int = unit_vec(u_nc + u_nca)
    # Residue 0 placeholder (N-CA direction reversed) to keep shape (..., L, 3)
    dir_h_0 = unit_vec(n_pos[..., :1, :] - ca_pos[..., :1, :])
    dir_h = torch.cat([dir_h_0, dir_h_int], dim=-2)
    pos_h = n_pos + H_BOND_LEN * dir_h

    # Carbonyl O on residues 0..L-2: along unit(unit(C_i - CA_i) + unit(C_i - N_{i+1}))
    u_cca = unit_vec(c_pos[..., :-1, :] - ca_pos[..., :-1, :])
    u_cn = unit_vec(c_pos[..., :-1, :] - n_pos[..., 1:, :])
    dir_o_int = unit_vec(u_cca + u_cn)
    dir_o_last = unit_vec(c_pos[..., -1:, :] - ca_pos[..., -1:, :])
    dir_o = torch.cat([dir_o_int, dir_o_last], dim=-2)
    pos_o = c_pos + O_BOND_LEN * dir_o

    return pos_h, pos_o, pos_cb


def _dihedral_cos_sin(p0: Tensor, p1: Tensor, p2: Tensor, p3: Tensor) -> tuple[Tensor, Tensor]:
    """Smooth (cos, sin) of the IUPAC torsion angle p0-p1-p2-p3 without atan2."""
    b0 = p1 - p0
    b1 = p2 - p1
    b2 = p3 - p2
    b1_hat = unit_vec(b1)
    n1 = unit_vec(torch.linalg.cross(b0, b1, dim=-1))
    n2 = unit_vec(torch.linalg.cross(b1, b2, dim=-1))
    m1 = torch.linalg.cross(n1, b1_hat, dim=-1)
    cos_ang = (n1 * n2).sum(dim=-1)
    sin_ang = (m1 * n2).sum(dim=-1)
    return cos_ang, sin_ang


def compute_dihedrals_cos_sin(pos: Tensor) -> Tensor:
    """Compute per-residue (cos phi, sin phi, cos psi, sin psi, cos omega, sin omega).

    Args:
        pos: (..., L, 3, 3) coordinates of (N, CA, C).

    Returns:
        features: (..., L, 6) strictly SO(3)-invariant dihedral features.
        Undefined terminal torsions (phi[0], omega[0], psi[-1]) are set to (0, 0).
    """
    n_pos = pos[..., 0, :]
    ca_pos = pos[..., 1, :]
    c_pos = pos[..., 2, :]

    shape = pos.shape[:-2]  # (..., L)
    zeros1 = torch.zeros(shape[:-1] + (1,), dtype=pos.dtype, device=pos.device)

    # phi[i] for i=1..L-1: C_{i-1} - N_i - CA_i - C_i
    c_phi, s_phi = _dihedral_cos_sin(
        c_pos[..., :-1, :], n_pos[..., 1:, :], ca_pos[..., 1:, :], c_pos[..., 1:, :]
    )
    c_phi = torch.cat([zeros1, c_phi], dim=-1)
    s_phi = torch.cat([zeros1, s_phi], dim=-1)

    # psi[i] for i=0..L-2: N_i - CA_i - C_i - N_{i+1}
    c_psi, s_psi = _dihedral_cos_sin(
        n_pos[..., :-1, :], ca_pos[..., :-1, :], c_pos[..., :-1, :], n_pos[..., 1:, :]
    )
    c_psi = torch.cat([c_psi, zeros1], dim=-1)
    s_psi = torch.cat([s_psi, zeros1], dim=-1)

    # omega[i] for i=1..L-1: CA_{i-1} - C_{i-1} - N_i - CA_i
    c_omg, s_omg = _dihedral_cos_sin(
        ca_pos[..., :-1, :], c_pos[..., :-1, :], n_pos[..., 1:, :], ca_pos[..., 1:, :]
    )
    c_omg = torch.cat([zeros1, c_omg], dim=-1)
    s_omg = torch.cat([zeros1, s_omg], dim=-1)

    return torch.stack([c_phi, s_phi, c_psi, s_psi, c_omg, s_omg], dim=-1)


def compute_dihedral_angles(pos: Tensor) -> tuple[Tensor, Tensor, Tensor]:
    """Return (phi, psi, omega) in radians in [-pi, pi], each shape (..., L)."""
    cs = compute_dihedrals_cos_sin(pos)
    phi = torch.atan2(cs[..., 1], cs[..., 0])
    psi = torch.atan2(cs[..., 3], cs[..., 2])
    omega = torch.atan2(cs[..., 5], cs[..., 4])
    return phi, psi, omega


def _nerf_step(a: Tensor, b: Tensor, c: Tensor, bond_len: float, bond_angle: float, torsion: Tensor) -> Tensor:
    """Place atom D from A, B, C given |C-D| = bond_len, angle(B-C-D) = bond_angle, dihedral(A-B-C-D) = torsion."""
    bc = unit_vec(c - b)
    ab = b - a
    n = unit_vec(torch.linalg.cross(ab, bc, dim=-1))
    m = torch.linalg.cross(n, bc, dim=-1)
    # Note: in (bc, m, n) frame, vector from C to D has:
    # along bc: -bond_len * cos(bond_angle)
    # along m:   bond_len * sin(bond_angle) * cos(torsion)
    # along n:   bond_len * sin(bond_angle) * sin(torsion)
    # Check sign: dihedral(A,B,C,D) with n1 = unit(ab x bc), n2 = unit(bc x cd):
    # bc x cd = bc x (-L cos a bc + L sin a cos t m + L sin a sin t n)
    #         = L sin a (cos t (bc x m) + sin t (bc x n))
    # Since (bc, m, n) is left-handed? Check: n = ab x bc, m = n x bc -> bc x m = -n? Wait:
    # Let's check exact cross products: n x bc = m => bc x n = -m, and m x n = bc => bc x m = n!
    # Wait: (m, n, bc) is right-handed: m x n = (n x bc) x n = bc!
    # So bc x m = n, and bc x n = -m.
    # Thus n2 = unit(bc x cd) = cos(t) n - sin(t) m.
    # Then cos(dihedral) = n1 . n2 = n . (cos(t) n - sin(t) m) = cos(t).
    # m1 = n1 x bc = n x bc = m.
    # sin(dihedral) = m1 . n2 = m . (cos(t) n - sin(t) m) = -sin(t)!
    # Therefore to get sin(dihedral) = +sin(t), use -sin(t) along n (so bc x (-sin(t) n) = +sin(t) m)!
    cos_a = math.cos(bond_angle)
    sin_a = math.sin(bond_angle)
    cos_t = torch.cos(torsion).unsqueeze(-1)
    sin_t = torch.sin(torsion).unsqueeze(-1)
    d_local = -bond_len * cos_a * bc + (bond_len * sin_a) * (cos_t * m - sin_t * n)
    return c + d_local


def nerf_reconstruct(
    phi: Tensor,
    psi: Tensor,
    omega: Tensor | None = None,
    center: bool = True,
) -> Tensor:
    """Differentiably reconstruct exact bonded backbone (N, CA, C) from dihedrals.

    Args:
        phi: (..., L) backbone phi angles in rad (phi[..., 0] unused).
        psi: (..., L) backbone psi angles in rad (psi[..., -1] unused).
        omega: (..., L) peptide omega angles in rad (omega[..., 0] unused); defaults to trans (pi).
        center: if True, subtract mean CA coordinate per conformation.

    Returns:
        pos: (..., L, 3, 3) coordinates of (N, CA, C) in Angstrom.
    """
    lead = phi.shape[:-1]
    L = phi.shape[-1]
    dtype, device = phi.dtype, phi.device
    if omega is None:
        omega = torch.full_like(phi, math.pi)

    # Seed residue 0: N_0, CA_0, C_0 with exact N-CA, CA-C bond lengths and N-CA-C angle
    n0 = torch.zeros(lead + (3,), dtype=dtype, device=device)
    ca0 = torch.zeros(lead + (3,), dtype=dtype, device=device)
    ca0[..., 0] = BOND_N_CA
    c0 = torch.zeros(lead + (3,), dtype=dtype, device=device)
    c0[..., 0] = BOND_N_CA - BOND_CA_C * math.cos(ANGLE_N_CA_C)
    c0[..., 1] = BOND_CA_C * math.sin(ANGLE_N_CA_C)

    atoms = [n0, ca0, c0]
    for i in range(1, L):
        # N_i placed from (N_{i-1}, CA_{i-1}, C_{i-1}) using psi[i-1]
        ni = _nerf_step(atoms[-3], atoms[-2], atoms[-1], BOND_C_N, ANGLE_CA_C_N, psi[..., i - 1])
        atoms.append(ni)
        # CA_i placed from (CA_{i-1}, C_{i-1}, N_i) using omega[i]
        cai = _nerf_step(atoms[-3], atoms[-2], atoms[-1], BOND_N_CA, ANGLE_C_N_CA, omega[..., i])
        atoms.append(cai)
        # C_i placed from (C_{i-1}, N_i, CA_i) using phi[i]
        ci = _nerf_step(atoms[-3], atoms[-2], atoms[-1], BOND_CA_C, ANGLE_N_CA_C, phi[..., i])
        atoms.append(ci)

    pos = torch.stack(atoms, dim=-2).reshape(lead + (L, 3, 3))
    if center:
        ca_mean = pos[..., 1, :].mean(dim=-2, keepdim=True).unsqueeze(-2)
        pos = pos - ca_mean
    return pos


def compute_rg(pos: Tensor) -> Tensor:
    """CA radius of gyration in Angstrom, shape (...)."""
    ca = pos[..., 1, :]
    ca_c = ca - ca.mean(dim=-2, keepdim=True)
    return torch.sqrt((ca_c * ca_c).sum(dim=-1).mean(dim=-1) + 1e-12)


def kabsch_rmsd(pos: Tensor, ref: Tensor) -> Tensor:
    """CA Kabsch-aligned RMSD in Angstrom.

    Args:
        pos: (B, L, 3, 3), (L, 3, 3), (B, L, 3), or (L, 3)
        ref: (L, 3, 3), (L, 3), or broadcastable (B, L, ...)
    """
    x = pos[..., 1, :] if (pos.ndim >= 3 and pos.shape[-2:] == (3, 3)) else pos
    y = ref[..., 1, :] if (ref.ndim >= 3 and ref.shape[-2:] == (3, 3)) else ref
    if x.ndim == 2:
        x = x.unsqueeze(0)
    if y.ndim == 2:
        y = y.unsqueeze(0).expand_as(x)
    x_c = x - x.mean(dim=-2, keepdim=True)
    y_c = y - y.mean(dim=-2, keepdim=True)
    cov = torch.matmul(x_c.transpose(-1, -2), y_c)
    u, _, vh = torch.linalg.svd(cov)
    d = torch.sign(torch.linalg.det(torch.matmul(u, vh)))
    s = torch.ones((u.shape[0], 3), dtype=x.dtype, device=x.device)
    s[:, -1] = d
    rot = torch.matmul(u * s.unsqueeze(-2), vh)
    x_rot = torch.matmul(x_c, rot)
    diff = x_rot - y_c
    return torch.sqrt((diff * diff).sum(dim=-1).mean(dim=-1) + 1e-12)


def compute_native_q(
    pos: Tensor,
    ref: Tensor,
    min_sep: int = 4,
    cutoff: float = 8.0,
    factor: float = 1.2,
) -> Tensor:
    """Fraction of native CA contacts (|i-j| >= min_sep, d0 < cutoff, formed if d < factor * d0)."""
    ca = pos[..., 1, :]
    ref_ca = ref[..., 1, :]
    L = ca.shape[-2]
    idx = torch.arange(L, device=ca.device)
    sep_mask = (idx[:, None] - idx[None, :]).abs() >= min_sep
    d0 = torch.cdist(ref_ca.unsqueeze(0), ref_ca.unsqueeze(0))[0]
    contact_mask = sep_mask & (d0 < cutoff)
    n_contacts = contact_mask.sum().clamp(min=1)
    d = torch.cdist(ca, ca)
    formed = ((d < factor * d0.unsqueeze(0)) & contact_mask.unsqueeze(0)).sum(dim=(-1, -2))
    return formed.to(pos.dtype) / n_contacts.to(pos.dtype)
