"""Multi-scale SE(3)-invariant residue-frame Energy-Based Model for Upside 4.

Computes a strictly conservative, size-extensive scalar energy:
    E_total(x, sigma, T | c_evo) =
        E_phys(x)
        + (1 - sigma) * E_ebm(x, sigma, T | c_cond)
        + 4 * sigma * (1 - sigma) * E_bridge(x, sigma, T; c_evo)

where:
    - x has shape (B, L, 3, 3) for backbone (N, CA, C) in Angstrom;
    - sigma in [0, 1] is the smoothing scale (0 = physical force field, 1 = E_phys polymer);
    - T is temperature in Kelvin;
    - c_evo = (evo_single, evo_pair) are optional evolutionary features (e.g. ESM-2 / PairFormer).

Evolutionary modes:
    - "none": pure MSA-free physics (null tokens in E_ebm, E_bridge = 0).
    - "bridge": pure MSA-free E_ebm (exact zero evolutionary bias at sigma = 0 and sigma = 1),
      plus evolutionary search bridge active only at intermediate sigma in (0, 1) for sigma-HREX.
    - "dual": CFG-dropout-trained evolutionary conditioning inside E_ebm plus the search bridge.

AF2/AF3 architectural blocks (all strictly local, C^2-smooth, SE(3)-invariant):
    - AF2 Local Triangle Multiplicative Updates on pair edges e_ij (w_ik * w_jk masked)
    - AF2 Local Geometric Point Attention (cutoff-masked IPA on residue frames R_i, t_i)
    - AF3 / DiT AdaLN-Zero conditioning from (sigma, T)

All energies in kcal/mol, forces in kcal/(mol * A).
"""
from __future__ import annotations

from dataclasses import dataclass
import math
import torch
from torch import Tensor, nn

from upside4.constants import GLY_IDX, NUM_AA, PRO_IDX
from upside4.geometry import (
    build_residue_frames,
    c2_cutoff_envelope,
    compute_dihedrals_cos_sin,
    place_virtual_sites,
    safe_norm,
)
from upside4.physics import PhysicalBaseline, PhysicsConfig


@dataclass(frozen=True)
class ModelConfig:
    """Architecture hyperparameters for EquivariantFrameEBM."""
    d_node: int = 96
    d_edge: int = 48
    d_cond: int = 32
    n_layers: int = 3
    r_cut: float = 12.0
    max_seq_sep: int = 16
    n_rbf_ca: int = 16
    n_rbf_cb: int = 12
    n_rbf_ho: int = 8
    n_rbf_no: int = 6
    # AF2 / AF3 architectural upgrades
    use_triangle: bool = False
    d_tri: int = 32
    use_ipa: bool = False
    ipa_heads: int = 4
    ipa_points: int = 4
    ipa_head_dim: int = 16
    use_adaln: bool = False
    # Evolutionary conditioning (CFG dual-mode + sigma*(1-sigma) search bridge)
    use_evo: bool = False
    d_evo_single: int = 64
    d_evo_pair: int = 32
    r_cut_bridge: float = 30.0
    n_rbf_bridge: int = 20


class GaussianRBF(nn.Module):
    """Fixed Gaussian radial basis expansion over [r_min, r_max]."""

    def __init__(self, r_min: float, r_max: float, n_rbf: int):
        super().__init__()
        centers = torch.linspace(r_min, r_max, n_rbf)
        width = (r_max - r_min) / max(n_rbf - 1, 1)
        self.register_buffer("centers", centers)
        self.gamma = 1.0 / (width * width)

    def forward(self, r: Tensor) -> Tensor:
        diff = r.unsqueeze(-1) - self.centers
        return torch.exp(-self.gamma * diff * diff)


class RMSNorm(nn.Module):
    """Smooth feature-wise RMSNorm (strictly per-node/per-edge, preserves extensivity)."""

    def __init__(self, dim: int, eps: float = 1e-5):
        super().__init__()
        self.eps = eps
        self.weight = nn.Parameter(torch.ones(dim))

    def forward(self, x: Tensor) -> Tensor:
        rms = torch.sqrt((x * x).mean(dim=-1, keepdim=True) + self.eps)
        return (x / rms) * self.weight


class AdaLNZero(nn.Module):
    """AF3 / DiT adaptive RMSNorm with zero-initialized residual gate from cond (sigma, T)."""

    def __init__(self, dim: int, d_cond: int):
        super().__init__()
        self.norm = RMSNorm(dim)
        self.proj = nn.Linear(d_cond, 3 * dim)
        nn.init.zeros_(self.proj.weight)
        nn.init.zeros_(self.proj.bias)

    def modulate(self, x: Tensor, cond: Tensor) -> tuple[Tensor, Tensor]:
        params = self.proj(cond)
        while params.ndim < x.ndim:
            params = params.unsqueeze(1)
        shift, scale, gate = params.chunk(3, dim=-1)
        return self.norm(x) * (1.0 + scale) + shift, gate


class CondEmbedding(nn.Module):
    """Smooth low-order thermodynamic embedding of (sigma, temperature).

    Avoids high-frequency Fourier features in (sigma, T) so the learned PMF cannot
    overfit discrete training temperatures or form energy cliffs between sigma = 0
    (FM/CD) and sigma > 0 (DSM) that break HREX / T-REMD swap overlap.
    """

    def __init__(self, d_cond: int):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(8, d_cond),
            nn.SiLU(),
            nn.Linear(d_cond, d_cond),
            nn.SiLU(),
        )

    def forward(self, sigma: Tensor, temp: Tensor) -> Tensor:
        s = sigma.unsqueeze(-1)
        t_norm = (temp - 320.0).unsqueeze(-1) / 100.0
        t_log = torch.log(torch.clamp(temp, min=50.0) / 320.0).unsqueeze(-1)
        raw = torch.cat(
            [
                s,
                s * s,
                s * s * s,
                torch.sin(math.pi * s),
                torch.cos(math.pi * s),
                t_norm,
                t_norm * t_norm,
                t_log,
            ],
            dim=-1,
        )
        return self.net(raw)


class LocalTriangleUpdate(nn.Module):
    """AF2 cutoff-masked local triangle multiplicative update (outgoing + incoming).

    Strictly SE(3)-invariant, C^2-smooth, and size-extensive.
    """

    def __init__(self, d_edge: int, d_tri: int, d_cond: int, use_adaln: bool = True):
        super().__init__()
        self.use_adaln = use_adaln
        self.adaln = AdaLNZero(d_edge, d_cond) if use_adaln else None
        self.norm_in = None if use_adaln else RMSNorm(d_edge)

        self.out_a = nn.Linear(d_edge, d_tri)
        self.out_ag = nn.Linear(d_edge, d_tri)
        self.out_b = nn.Linear(d_edge, d_tri)
        self.out_bg = nn.Linear(d_edge, d_tri)

        self.in_a = nn.Linear(d_edge, d_tri)
        self.in_ag = nn.Linear(d_edge, d_tri)
        self.in_b = nn.Linear(d_edge, d_tri)
        self.in_bg = nn.Linear(d_edge, d_tri)

        self.norm_tri = RMSNorm(d_tri)
        self.proj_out = nn.Linear(d_tri, d_edge)
        if not use_adaln:
            nn.init.zeros_(self.proj_out.weight)
            nn.init.zeros_(self.proj_out.bias)

    def forward(self, e: Tensor, w_cut: Tensor, cond: Tensor) -> Tensor:
        if self.adaln is not None:
            en, gate = self.adaln.modulate(e, cond)
        else:
            en = self.norm_in(e)
            gate = None

        w = w_cut.unsqueeze(-1)
        a_out = (w * torch.sigmoid(self.out_ag(en)) * self.out_a(en)).permute(0, 3, 1, 2)
        b_out = (w * torch.sigmoid(self.out_bg(en)) * self.out_b(en)).permute(0, 3, 2, 1)
        t_out = torch.matmul(a_out, b_out).permute(0, 2, 3, 1)

        a_in = (w * torch.sigmoid(self.in_ag(en)) * self.in_a(en)).permute(0, 3, 2, 1)
        b_in = (w * torch.sigmoid(self.in_bg(en)) * self.in_b(en)).permute(0, 3, 1, 2)
        t_in = torch.matmul(a_in, b_in).permute(0, 2, 3, 1)

        de = self.proj_out(self.norm_tri(t_out + t_in))
        if gate is not None:
            de = gate * de
        return e + w * de


class LocalGeometricPointAttention(nn.Module):
    """AF2 cutoff-masked Invariant Point Attention (IPA) over local residue frames."""

    def __init__(
        self,
        d_node: int,
        d_edge: int,
        d_cond: int,
        n_heads: int = 4,
        n_points: int = 4,
        head_dim: int = 16,
        use_adaln: bool = True,
    ):
        super().__init__()
        self.H = n_heads
        self.P = n_points
        self.D = head_dim
        self.use_adaln = use_adaln

        self.adaln = AdaLNZero(d_node, d_cond) if use_adaln else None
        self.norm_h = None if use_adaln else RMSNorm(d_node)
        self.norm_e = RMSNorm(d_edge)

        self.q_scal = nn.Linear(d_node, n_heads * head_dim)
        self.k_scal = nn.Linear(d_node, n_heads * head_dim)
        self.v_scal = nn.Linear(d_node, n_heads * head_dim)

        self.q_pts = nn.Linear(d_node, n_heads * n_points * 3)
        self.k_pts = nn.Linear(d_node, n_heads * n_points * 3)
        self.v_pts = nn.Linear(d_node, n_heads * n_points * 3)

        self.edge_bias = nn.Linear(d_edge, n_heads)
        self.edge_val = nn.Linear(d_edge, n_heads * head_dim)
        self.head_gamma_raw = nn.Parameter(torch.zeros(n_heads))

        out_in_dim = n_heads * (2 * head_dim + 4 * n_points)
        self.proj_out = nn.Linear(out_in_dim, d_node)
        if not use_adaln:
            nn.init.zeros_(self.proj_out.weight)
            nn.init.zeros_(self.proj_out.bias)

    def forward(
        self,
        h: Tensor,
        e: Tensor,
        ca_c: Tensor,
        rot: Tensor,
        w_cut: Tensor,
        cond: Tensor,
    ) -> Tensor:
        B, L, _ = h.shape
        H, P, D = self.H, self.P, self.D

        if self.adaln is not None:
            hn, gate = self.adaln.modulate(h, cond)
        else:
            hn = self.norm_h(h)
            gate = None
        en = self.norm_e(e)

        qs = self.q_scal(hn).view(B, L, H, D)
        ks = self.k_scal(hn).view(B, L, H, D)
        vs = self.v_scal(hn).view(B, L, H, D)

        qp_loc = self.q_pts(hn).view(B, L, H, P, 3)
        kp_loc = self.k_pts(hn).view(B, L, H, P, 3)
        vp_loc = self.v_pts(hn).view(B, L, H, P, 3)

        rot_t = rot.transpose(-1, -2)
        qp_g = ca_c[:, :, None, None, :] + torch.matmul(qp_loc.reshape(B, L, H * P, 3), rot_t).reshape(B, L, H, P, 3)
        kp_g = ca_c[:, :, None, None, :] + torch.matmul(kp_loc.reshape(B, L, H * P, 3), rot_t).reshape(B, L, H, P, 3)
        vp_g = ca_c[:, :, None, None, :] + torch.matmul(vp_loc.reshape(B, L, H * P, 3), rot_t).reshape(B, L, H, P, 3)

        qp_flat = qp_g.permute(0, 2, 1, 3, 4).reshape(B, H, L, P * 3)
        kp_flat = kp_g.permute(0, 2, 1, 3, 4).reshape(B, H, L, P * 3)
        q_sq = (qp_flat * qp_flat).sum(dim=-1)
        k_sq = (kp_flat * kp_flat).sum(dim=-1)
        qk_dot = torch.matmul(qp_flat, kp_flat.transpose(-1, -2))
        dist_sq = (q_sq.unsqueeze(-1) + k_sq.unsqueeze(-2) - 2.0 * qk_dot).clamp(min=0.0)

        qs_h = qs.permute(0, 2, 1, 3)
        ks_h = ks.permute(0, 2, 1, 3)
        vs_h = vs.permute(0, 2, 1, 3)
        scal_logits = torch.matmul(qs_h, ks_h.transpose(-1, -2)) / math.sqrt(float(D))
        e_bias = self.edge_bias(en).permute(0, 3, 1, 2)
        gamma = torch.nn.functional.softplus(self.head_gamma_raw).view(1, H, 1, 1) / math.sqrt(float(P))
        logits = (scal_logits + e_bias - 0.5 * gamma * dist_sq) / math.sqrt(3.0)

        alpha_h = w_cut.unsqueeze(1) * torch.sigmoid(logits)

        out_s = torch.matmul(alpha_h, vs_h).permute(0, 2, 1, 3)
        e_v = self.edge_val(en).view(B, L, L, H, D)
        out_e = (alpha_h.permute(0, 2, 3, 1).unsqueeze(-1) * e_v).sum(dim=2)

        vp_flat = vp_g.permute(0, 2, 1, 3, 4).reshape(B, H, L, P * 3)
        v_sum = torch.matmul(alpha_h, vp_flat).reshape(B, H, L, P, 3).permute(0, 2, 1, 3, 4)
        a_sum = alpha_h.sum(dim=-1).permute(0, 2, 1)[:, :, :, None, None]
        v_rel_g = v_sum - a_sum * ca_c[:, :, None, None, :]
        v_rel_loc = torch.matmul(v_rel_g.reshape(B, L, H * P, 3), rot).reshape(B, L, H, P, 3)
        v_rel_norm = safe_norm(v_rel_loc, dim=-1, keepdim=True)

        feat = torch.cat(
            [
                out_s.reshape(B, L, H * D),
                out_e.reshape(B, L, H * D),
                v_rel_loc.reshape(B, L, H * P * 3),
                v_rel_norm.reshape(B, L, H * P),
            ],
            dim=-1,
        )
        dh = self.proj_out(feat)
        if gate is not None:
            dh = gate * dh
        return h + dh


class EvoBridgePotential(nn.Module):
    """Long-range SE(3)-invariant evolutionary search bridge multiplied by 4*sigma*(1-sigma).

    Vanishes identically at sigma = 0 (zero bias on equilibrium thermodynamics) and at
    sigma = 1 (pure polymer coil), while guiding unfolded chains past compact misfolds at
    intermediate sigma in (0, 1) during sigma-HREX.
    """

    def __init__(self, cfg: ModelConfig):
        super().__init__()
        self.r_cut_bridge = cfg.r_cut_bridge
        self.rbf = GaussianRBF(2.5, cfg.r_cut_bridge, cfg.n_rbf_bridge)
        d_h = 32
        self.s_norm = RMSNorm(cfg.d_evo_single)
        self.p_norm = RMSNorm(cfg.d_evo_pair)
        self.s_proj = nn.Linear(cfg.d_evo_single, d_h)
        self.p_proj = nn.Linear(cfg.d_evo_pair, d_h)
        self.mlp = nn.Sequential(
            nn.Linear(2 * d_h + d_h + cfg.n_rbf_bridge + cfg.d_cond, 48),
            nn.SiLU(),
            nn.Linear(48, 32),
            nn.SiLU(),
            nn.Linear(32, 1),
        )
        nn.init.zeros_(self.mlp[-1].weight)
        nn.init.zeros_(self.mlp[-1].bias)

    def forward(
        self,
        ca_pos: Tensor,
        sigma_t: Tensor,
        cond: Tensor,
        evo_single: Tensor | None,
        evo_pair: Tensor | None,
    ) -> Tensor:
        B, L, _ = ca_pos.shape
        dtype, device = ca_pos.dtype, ca_pos.device

        # Exact boundary factor: 0 at sigma=0 and sigma=1, peaks at 1 at sigma=0.5
        bridge_scale = 4.0 * sigma_t * (1.0 - sigma_t)

        diff_ca = ca_pos[:, None, :, :] - ca_pos[:, :, None, :]
        r_ca = safe_norm(diff_ca, dim=-1)
        w_br = c2_cutoff_envelope(r_ca, self.r_cut_bridge)
        eye = torch.eye(L, dtype=torch.bool, device=device).unsqueeze(0)
        w_br = torch.where(eye, torch.zeros_like(w_br), w_br)

        if evo_single is not None:
            es = evo_single.unsqueeze(0).expand(B, -1, -1) if evo_single.ndim == 2 else evo_single
            sh = self.s_proj(self.s_norm(es))
        else:
            sh = torch.zeros((B, L, 32), dtype=dtype, device=device)

        if evo_pair is not None:
            ep = evo_pair.unsqueeze(0).expand(B, -1, -1, -1) if evo_pair.ndim == 3 else evo_pair
            ph = self.p_proj(self.p_norm(ep))
        else:
            ph = torch.zeros((B, L, L, 32), dtype=dtype, device=device)

        si = sh.unsqueeze(2).expand(B, L, L, -1)
        sj = sh.unsqueeze(1).expand(B, L, L, -1)
        c_e = cond[:, None, None, :].expand(B, L, L, -1)

        raw = torch.cat([si, sj, ph, self.rbf(r_ca), c_e], dim=-1)
        e_pair = self.mlp(raw).squeeze(-1)  # (B, L, L)
        e_tot = 0.5 * (w_br * e_pair).sum(dim=(-1, -2))
        return bridge_scale * e_tot


class FrameInteractionLayer(nn.Module):
    """One many-body residue-frame layer with optional AF2 triangle, local IPA, and AF3 AdaLN-Zero."""

    def __init__(self, cfg: ModelConfig):
        super().__init__()
        d_node, d_edge, d_cond = cfg.d_node, cfg.d_edge, cfg.d_cond
        self.use_adaln = cfg.use_adaln

        self.adaln_h = AdaLNZero(d_node, d_cond) if cfg.use_adaln else None
        self.adaln_e = AdaLNZero(d_edge, d_cond) if cfg.use_adaln else None
        self.norm_h = None if cfg.use_adaln else RMSNorm(d_node)
        self.norm_e = None if cfg.use_adaln else RMSNorm(d_edge)

        self.edge_mlp = nn.Sequential(
            nn.Linear(2 * d_node + d_edge + d_cond, d_edge),
            nn.SiLU(),
            nn.Linear(d_edge, d_edge),
            nn.SiLU(),
        )
        self.msg_gate = nn.Linear(d_edge, d_node)
        self.msg_val = nn.Linear(d_edge, d_node)

        self.node_mlp = nn.Sequential(
            nn.Linear(2 * d_node + d_cond, d_node),
            nn.SiLU(),
            nn.Linear(d_node, d_node),
        )
        if not cfg.use_adaln:
            nn.init.zeros_(self.node_mlp[-1].weight)
            nn.init.zeros_(self.node_mlp[-1].bias)

        self.tri = (
            LocalTriangleUpdate(d_edge, cfg.d_tri, d_cond, use_adaln=cfg.use_adaln)
            if cfg.use_triangle
            else None
        )
        self.ipa = (
            LocalGeometricPointAttention(
                d_node,
                d_edge,
                d_cond,
                n_heads=cfg.ipa_heads,
                n_points=cfg.ipa_points,
                head_dim=cfg.ipa_head_dim,
                use_adaln=cfg.use_adaln,
            )
            if cfg.use_ipa
            else None
        )

    def forward(
        self,
        h: Tensor,
        e: Tensor,
        ca_c: Tensor,
        rot: Tensor,
        w_cut: Tensor,
        cond: Tensor,
    ) -> tuple[Tensor, Tensor]:
        B, L, _ = h.shape
        if self.adaln_h is not None:
            hn, gate_h = self.adaln_h.modulate(h, cond)
            en, gate_e = self.adaln_e.modulate(e, cond)
        else:
            hn = self.norm_h(h)
            en = self.norm_e(e)
            gate_h = None
            gate_e = None

        hi = hn.unsqueeze(2).expand(B, L, L, -1)
        hj = hn.unsqueeze(1).expand(B, L, L, -1)
        c_edge = cond[:, None, None, :].expand(B, L, L, -1)

        de = self.edge_mlp(torch.cat([hi, hj, en, c_edge], dim=-1))
        if gate_e is not None:
            de = gate_e * de
        e_new = e + w_cut.unsqueeze(-1) * de

        if self.tri is not None:
            e_new = self.tri(e_new, w_cut, cond)

        m = w_cut.unsqueeze(-1) * torch.sigmoid(self.msg_gate(e_new)) * self.msg_val(e_new)
        agg = m.sum(dim=2)

        c_node = cond[:, None, :].expand(B, L, -1)
        dh = self.node_mlp(torch.cat([hn, agg, c_node], dim=-1))
        if gate_h is not None:
            dh = gate_h * dh
        h_new = h + dh

        if self.ipa is not None:
            h_new = self.ipa(h_new, e_new, ca_c, rot, w_cut, cond)

        return h_new, e_new


class EquivariantFrameEBM(nn.Module):
    """Local SE(3)-invariant many-body scalar EBM with optional AF2/AF3 & evolutionary conditioning."""

    def __init__(self, cfg: ModelConfig | None = None):
        super().__init__()
        self.cfg = cfg if cfg is not None else ModelConfig()
        c = self.cfg

        self.aa_emb = nn.Embedding(NUM_AA, c.d_node)
        self.node_in = nn.Sequential(
            nn.Linear(c.d_node + 6 + 2 + c.d_cond, c.d_node),
            nn.SiLU(),
            nn.Linear(c.d_node, c.d_node),
        )
        self.cond_emb = CondEmbedding(c.d_cond)

        self.rbf_ca = GaussianRBF(2.5, c.r_cut, c.n_rbf_ca)
        self.rbf_cb = GaussianRBF(2.5, 11.0, c.n_rbf_cb)
        self.rbf_ho = GaussianRBF(1.5, 6.5, c.n_rbf_ho)
        self.rbf_no = GaussianRBF(2.2, 7.0, c.n_rbf_no)
        self.sep_emb = nn.Embedding(2 * c.max_seq_sep + 1, 16)

        raw_edge_dim = c.n_rbf_ca + c.n_rbf_cb + 2 * c.n_rbf_ho + 2 * c.n_rbf_no + 2 + 3 + 9 + 16
        self.edge_in = nn.Sequential(
            nn.Linear(raw_edge_dim, c.d_edge),
            nn.SiLU(),
            nn.Linear(c.d_edge, c.d_edge),
        )

        # Optional CFG dual-mode evolutionary projections (RMSNorm-normalized) + sigma*(1-sigma) bridge
        if c.use_evo:
            self.evo_single_norm = RMSNorm(c.d_evo_single)
            self.evo_pair_norm = RMSNorm(c.d_evo_pair)
            self.evo_single_proj = nn.Linear(c.d_evo_single, c.d_node)
            self.evo_pair_proj = nn.Linear(c.d_evo_pair, c.d_edge)
            nn.init.zeros_(self.evo_single_proj.weight)
            nn.init.zeros_(self.evo_single_proj.bias)
            nn.init.zeros_(self.evo_pair_proj.weight)
            nn.init.zeros_(self.evo_pair_proj.bias)
            self.evo_single_null = nn.Parameter(torch.zeros(c.d_node))
            self.evo_pair_null = nn.Parameter(torch.zeros(c.d_edge))
            self.evo_bridge = EvoBridgePotential(c)
        else:
            self.evo_single_norm = None
            self.evo_pair_norm = None
            self.evo_single_proj = None
            self.evo_pair_proj = None
            self.evo_single_null = None
            self.evo_pair_null = None
            self.evo_bridge = None

        self.layers = nn.ModuleList([FrameInteractionLayer(c) for _ in range(c.n_layers)])

        self.node_out = nn.Sequential(
            RMSNorm(c.d_node),
            nn.Linear(c.d_node, c.d_node // 2),
            nn.SiLU(),
            nn.Linear(c.d_node // 2, 1),
        )
        self.edge_out = nn.Sequential(
            RMSNorm(c.d_edge),
            nn.Linear(c.d_edge, c.d_edge // 2),
            nn.SiLU(),
            nn.Linear(c.d_edge // 2, 1),
        )

    def forward(
        self,
        pos: Tensor,
        seq: Tensor,
        sigma: Tensor | float = 0.0,
        temp: Tensor | float = 320.0,
        evo_single: Tensor | None = None,
        evo_pair: Tensor | None = None,
        evo_mode: str = "none",
    ) -> Tensor:
        """Compute scalar neural EBM energy in kcal/mol, shape (B,).

        evo_mode:
            "none": pure MSA-free physics (null tokens in E_ebm, no bridge).
            "bridge": pure MSA-free E_ebm + 4*sigma*(1-sigma)*E_bridge (exact zero evo bias at sigma=0).
            "dual": CFG evolutionary conditioning inside E_ebm + 4*sigma*(1-sigma)*E_bridge.
        """
        if evo_mode not in ("none", "bridge", "dual"):
            raise ValueError(f"Unknown evo_mode={evo_mode!r}; expected 'none', 'bridge', or 'dual'")

        B, L, _, _ = pos.shape
        dtype, device = pos.dtype, pos.device
        c = self.cfg

        seq_b = seq.unsqueeze(0).expand(B, -1) if seq.ndim == 1 else seq

        sigma_t = torch.as_tensor(sigma, dtype=dtype, device=device)
        if sigma_t.ndim == 0:
            sigma_t = sigma_t.expand(B)
        temp_t = torch.as_tensor(temp, dtype=dtype, device=device)
        if temp_t.ndim == 0:
            temp_t = temp_t.expand(B)

        cond = self.cond_emb(sigma_t, temp_t)

        ca_pos, rot = build_residue_frames(pos)
        ca_c = ca_pos - ca_pos.mean(dim=1, keepdim=True)
        pos_h, pos_o, pos_cb = place_virtual_sites(pos)
        is_gly = (seq_b == GLY_IDX).unsqueeze(-1)
        pos_cb_eff = torch.where(is_gly, ca_pos, pos_cb)

        dihed = compute_dihedrals_cos_sin(pos)
        term_flags = torch.zeros((B, L, 2), dtype=dtype, device=device)
        term_flags[:, 0, 0] = 1.0
        term_flags[:, -1, 1] = 1.0

        h0 = torch.cat(
            [self.aa_emb(seq_b), dihed, term_flags, cond[:, None, :].expand(B, L, -1)],
            dim=-1,
        )
        h = self.node_in(h0)

        diff_ca = ca_pos[:, None, :, :] - ca_pos[:, :, None, :]
        r_ca = safe_norm(diff_ca, dim=-1)
        dir_ca = diff_ca / r_ca.unsqueeze(-1)

        w_cut = c2_cutoff_envelope(r_ca, c.r_cut)
        eye = torch.eye(L, dtype=torch.bool, device=device).unsqueeze(0)
        w_cut = torch.where(eye, torch.zeros_like(w_cut), w_cut)

        local_dir = torch.matmul(dir_ca, rot)
        rel_rot = torch.matmul(rot.unsqueeze(2).transpose(-1, -2), rot.unsqueeze(1)).reshape(B, L, L, 9)

        r_cb = safe_norm(pos_cb_eff[:, None, :, :] - pos_cb_eff[:, :, None, :], dim=-1)
        r_ho = safe_norm(pos_o[:, None, :, :] - pos_h[:, :, None, :], dim=-1)
        r_oh = r_ho.transpose(1, 2)
        n_pos = pos[..., 0, :]
        r_no = safe_norm(pos_o[:, None, :, :] - n_pos[:, :, None, :], dim=-1)
        r_on = r_no.transpose(1, 2)

        has_h = (seq_b != PRO_IDX).to(dtype).clone()
        has_h[:, 0] = 0.0
        has_o = torch.ones((B, L), dtype=dtype, device=device)
        has_o[:, -1] = 0.0
        ho_valid = has_h[:, :, None] * has_o[:, None, :]
        oh_valid = ho_valid.transpose(1, 2)

        idx = torch.arange(L, device=device)
        sep = torch.clamp(idx[None, :] - idx[:, None], -c.max_seq_sep, c.max_seq_sep) + c.max_seq_sep
        sep_feat = self.sep_emb(sep).unsqueeze(0).expand(B, -1, -1, -1)

        raw_edge = torch.cat(
            [
                self.rbf_ca(r_ca),
                self.rbf_cb(r_cb),
                self.rbf_ho(r_ho) * ho_valid.unsqueeze(-1),
                self.rbf_ho(r_oh) * oh_valid.unsqueeze(-1),
                self.rbf_no(r_no) * ho_valid.unsqueeze(-1),
                self.rbf_no(r_on) * oh_valid.unsqueeze(-1),
                ho_valid.unsqueeze(-1),
                oh_valid.unsqueeze(-1),
                local_dir,
                rel_rot,
                sep_feat,
            ],
            dim=-1,
        )
        e = w_cut.unsqueeze(-1) * self.edge_in(raw_edge)

        # Inject CFG evolutionary embeddings in "dual" mode, or learned null tokens in "none"/"bridge"
        if c.use_evo:
            if evo_mode == "dual" and evo_single is not None:
                es = evo_single.unsqueeze(0).expand(B, -1, -1) if evo_single.ndim == 2 else evo_single
                h = h + self.evo_single_proj(self.evo_single_norm(es))
            else:
                h = h + self.evo_single_null.view(1, 1, -1)

            if evo_mode == "dual" and evo_pair is not None:
                ep = evo_pair.unsqueeze(0).expand(B, -1, -1, -1) if evo_pair.ndim == 3 else evo_pair
                e = e + w_cut.unsqueeze(-1) * self.evo_pair_proj(self.evo_pair_norm(ep))
            else:
                e = e + w_cut.unsqueeze(-1) * self.evo_pair_null.view(1, 1, 1, -1)

        for layer in self.layers:
            h, e = layer(h, e, ca_c, rot, w_cut, cond)

        e_node = self.node_out(h).squeeze(-1).sum(dim=-1)
        e_edge = 0.5 * (w_cut * self.edge_out(e).squeeze(-1)).sum(dim=(-1, -2))
        e_ebm = (1.0 - sigma_t) * (e_node + e_edge)

        # Add 4*sigma*(1-sigma) evolutionary search bridge in "bridge" and "dual" modes
        if c.use_evo and evo_mode in ("bridge", "dual") and (evo_single is not None or evo_pair is not None):
            e_ebm = e_ebm + self.evo_bridge(ca_pos, sigma_t, cond, evo_single, evo_pair)

        return e_ebm


class Upside4ForceField(nn.Module):
    """Complete Upside 4 Hamiltonian: E_total = E_phys + E_ebm + E_bridge."""

    def __init__(
        self,
        model_cfg: ModelConfig | None = None,
        phys_cfg: PhysicsConfig | None = None,
    ):
        super().__init__()
        self.phys = PhysicalBaseline(phys_cfg)
        self.ebm = EquivariantFrameEBM(model_cfg)
        self._compiled_energy_fn = None

    def compile_for_md(self, mode: str = "reduce-overhead") -> "Upside4ForceField":
        """Compile static-shape energy evaluation (Inductor + CUDA Graphs) for fast CUDA MD."""
        torch._dynamo.config.cache_size_limit = max(torch._dynamo.config.cache_size_limit, 128)
        if hasattr(torch, "_inductor") and hasattr(torch._inductor.config, "triton"):
            # Avoid PyTorch 2.14 MixOrderReduction assertion on L~140 chains
            torch._inductor.config.triton.mix_order_reduction = False
        self._compiled_energy_fn = torch.compile(self.energy, mode=mode, dynamic=False)
        return self

    def energy_md(
        self,
        pos: Tensor,
        seq: Tensor,
        sigma: Tensor | float = 0.0,
        temp: Tensor | float = 320.0,
        cis_mask: Tensor | None = None,
        evo_single: Tensor | None = None,
        evo_pair: Tensor | None = None,
        evo_mode: str = "none",
    ) -> Tensor:
        if self._compiled_energy_fn is not None:
            torch.compiler.cudagraph_mark_step_begin()
            fn = self._compiled_energy_fn
        else:
            fn = self.energy
        return fn(
            pos,
            seq,
            sigma=sigma,
            temp=temp,
            cis_mask=cis_mask,
            evo_single=evo_single,
            evo_pair=evo_pair,
            evo_mode=evo_mode,
        )

    def energy(
        self,
        pos: Tensor,
        seq: Tensor,
        sigma: Tensor | float = 0.0,
        temp: Tensor | float = 320.0,
        cis_mask: Tensor | None = None,
        evo_single: Tensor | None = None,
        evo_pair: Tensor | None = None,
        evo_mode: str = "none",
    ) -> Tensor:
        """Total potential energy in kcal/mol, shape (B,)."""
        return self.phys(pos, seq, cis_mask=cis_mask) + self.ebm(
            pos,
            seq,
            sigma=sigma,
            temp=temp,
            evo_single=evo_single,
            evo_pair=evo_pair,
            evo_mode=evo_mode,
        )

    def cfg_guided_energy(
        self,
        pos: Tensor,
        seq: Tensor,
        sigma: Tensor | float = 0.0,
        temp: Tensor | float = 320.0,
        cis_mask: Tensor | None = None,
        evo_single: Tensor | None = None,
        evo_pair: Tensor | None = None,
        evo_weight: float = 1.0,
    ) -> tuple[Tensor, Tensor]:
        """Classifier-free guided energy: E_phys + E(x|null) + w * [E(x|evo) - E(x|null)].

        Returns (guided_total_energy, pure_evo_delta_energy) so the evolutionary contribution
        is explicitly isolated and measurable.
        """
        e_phys = self.phys(pos, seq, cis_mask=cis_mask)
        e_null = self.ebm(pos, seq, sigma=sigma, temp=temp, evo_mode="none")
        e_dual = self.ebm(
            pos, seq, sigma=sigma, temp=temp, evo_single=evo_single, evo_pair=evo_pair, evo_mode="dual"
        )
        delta_evo = e_dual - e_null
        return e_phys + e_null + evo_weight * delta_evo, delta_evo

    def energy_and_forces(
        self,
        pos: Tensor,
        seq: Tensor,
        sigma: Tensor | float = 0.0,
        temp: Tensor | float = 320.0,
        cis_mask: Tensor | None = None,
        evo_single: Tensor | None = None,
        evo_pair: Tensor | None = None,
        evo_mode: str = "none",
        create_graph: bool = False,
    ) -> tuple[Tensor, Tensor]:
        """Compute total energy (B,) and exact conservative forces -dE/dx (B, L, 3, 3)."""
        p = pos if pos.requires_grad else pos.detach().requires_grad_(True)
        if not create_graph and self._compiled_energy_fn is not None:
            torch.compiler.cudagraph_mark_step_begin()
            fn = self._compiled_energy_fn
        else:
            fn = self.energy
        e = fn(
            p,
            seq,
            sigma=sigma,
            temp=temp,
            cis_mask=cis_mask,
            evo_single=evo_single,
            evo_pair=evo_pair,
            evo_mode=evo_mode,
        )
        grad = torch.autograd.grad(
            e.sum(), p, create_graph=create_graph, retain_graph=create_graph
        )[0]
        if not create_graph and self._compiled_energy_fn is not None:
            return e.detach().clone(), (-grad).detach().clone()
        return e, -grad
