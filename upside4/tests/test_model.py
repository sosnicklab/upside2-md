"""Verification tests for Upside 4 multi-scale equivariant scalar EBM (baseline + AF2/AF3)."""
from __future__ import annotations

import math
import pytest
import torch

from upside4.constants import GLY_IDX, NUM_AA
from upside4.geometry import nerf_reconstruct
from upside4.model import ModelConfig, Upside4ForceField


def _random_rotation(dtype=torch.float64) -> torch.Tensor:
    q, _ = torch.linalg.qr(torch.randn(3, 3, dtype=dtype))
    if torch.linalg.det(q) < 0:
        q[:, 0] = -q[:, 0]
    return q


def _make_chain(B: int = 2, L: int = 12, seed: int = 42, dtype=torch.float64):
    g = torch.Generator().manual_seed(seed)
    phi = (torch.rand((B, L), generator=g, dtype=dtype) * 2.0 - 1.0) * math.pi * 0.85
    psi = (torch.rand((B, L), generator=g, dtype=dtype) * 2.0 - 1.0) * math.pi * 0.85
    pos = nerf_reconstruct(phi, psi)
    pos = pos + 0.05 * torch.randn(pos.shape, generator=g, dtype=dtype)
    seq = torch.randint(0, NUM_AA, (B, L), generator=g)
    seq[:, 2] = GLY_IDX
    return pos, seq


def _cfg(af23: bool, d_node: int = 48, d_edge: int = 24, n_layers: int = 2) -> ModelConfig:
    return ModelConfig(
        d_node=d_node,
        d_edge=d_edge,
        n_layers=n_layers,
        use_triangle=af23,
        d_tri=16,
        use_ipa=af23,
        ipa_heads=2,
        ipa_points=3,
        ipa_head_dim=8,
        use_adaln=af23,
    )


def _activate_adaln_gates(ff: Upside4ForceField) -> None:
    """Perturb zero-init AdaLN gates so FD and SE(3) tests actively exercise triangle + IPA blocks."""
    with torch.no_grad():
        for name, param in ff.ebm.named_parameters():
            if "adaln" in name and param.abs().max().item() == 0.0:
                param.normal_(0.0, 0.25)


@pytest.mark.parametrize("af23", [False, True])
def test_ebm_se3_invariance_and_chirality(af23: bool):
    torch.manual_seed(0)
    ff = Upside4ForceField(_cfg(af23)).double()
    if af23:
        _activate_adaln_gates(ff)
    pos, seq = _make_chain(B=2, L=10, seed=5, dtype=torch.float64)
    rot = _random_rotation(torch.float64)
    trans = torch.tensor([-7.2, 3.1, 15.4], dtype=torch.float64)
    pos_rot = torch.einsum("...i,ji->...j", pos, rot) + trans

    e1, f1 = ff.energy_and_forces(pos, seq, sigma=0.25, temp=348.0)
    e2, f2 = ff.energy_and_forces(pos_rot, seq, sigma=0.25, temp=348.0)

    assert torch.allclose(e1, e2, atol=1e-6), f"SE(3) energy mismatch (af23={af23}): {(e1 - e2).abs().max()}"
    f1_rot = torch.einsum("...i,ji->...j", f1, rot)
    assert torch.allclose(f2, f1_rot, atol=1e-6), f"SE(3) force mismatch (af23={af23}): {(f2 - f1_rot).abs().max()}"

    # Mirror reflection (det = -1) must distinguish L vs D chirality
    pos_mir = pos.clone()
    pos_mir[..., 0] = -pos_mir[..., 0]
    e_mir = ff.ebm(pos_mir, seq, sigma=0.0, temp=320.0)
    e_orig = ff.ebm(pos, seq, sigma=0.0, temp=320.0)
    assert (e_mir - e_orig).abs().max().item() > 1e-4, "EBM failed to distinguish chirality"


@pytest.mark.parametrize("af23", [False, True])
def test_sigma_one_boundary_exact_phys(af23: bool):
    torch.manual_seed(1)
    ff = Upside4ForceField(_cfg(af23, d_node=32, d_edge=16)).double()
    if af23:
        _activate_adaln_gates(ff)
    pos, seq = _make_chain(B=2, L=10, seed=9, dtype=torch.float64)
    e_tot = ff.energy(pos, seq, sigma=1.0, temp=320.0)
    e_phys = ff.phys(pos, seq)
    assert torch.allclose(e_tot, e_phys, atol=1e-12)


@pytest.mark.parametrize("af23", [False, True])
def test_ebm_fourth_order_fd_forces(af23: bool):
    """Verify exact conservative forces of E_total against 4th-order central finite differences."""
    torch.manual_seed(2)
    ff = Upside4ForceField(_cfg(af23, d_node=32, d_edge=16)).double()
    if af23:
        _activate_adaln_gates(ff)
    pos, seq = _make_chain(B=1, L=8, seed=11, dtype=torch.float64)

    _, f_ad = ff.energy_and_forces(pos, seq, sigma=0.15, temp=350.0)
    grad_ad = -f_ad.detach()

    h = 1e-5
    flat = pos.reshape(-1)
    grad_fd = torch.zeros_like(flat)
    for idx in range(flat.numel()):
        def eval_at(delta: float) -> float:
            q = flat.clone()
            q[idx] += delta
            return ff.energy(q.reshape_as(pos), seq, sigma=0.15, temp=350.0).item()
        grad_fd[idx] = (-eval_at(2 * h) + 8 * eval_at(h) - 8 * eval_at(-h) + eval_at(-2 * h)) / (12.0 * h)

    max_err = (grad_ad.reshape(-1) - grad_fd).abs().max().item()
    rel_err = max_err / grad_fd.abs().max().item()
    assert rel_err < 1e-8, f"FD mismatch (af23={af23}): max_err={max_err}, rel_err={rel_err}"


@pytest.mark.parametrize("af23", [False, True])
def test_double_backward_force_matching_cpu_and_mps(af23: bool):
    """Verify force-matching double-backward works cleanly on CPU and Apple MPS."""
    devices = ["cpu"]
    if torch.backends.mps.is_available():
        devices.append("mps")

    for dev in devices:
        torch.manual_seed(3)
        ff = Upside4ForceField(_cfg(af23)).to(dev)
        if af23:
            _activate_adaln_gates(ff)
        pos, seq = _make_chain(B=2, L=16, seed=17, dtype=torch.float32)
        pos, seq = pos.to(dev), seq.to(dev)
        f_target = torch.randn_like(pos)

        _, f_pred = ff.energy_and_forces(pos, seq, sigma=0.0, temp=320.0, create_graph=True)
        loss = ((f_pred - f_target) ** 2).mean()
        loss.backward()

        grads = [p.grad for p in ff.ebm.parameters() if p.grad is not None]
        assert len(grads) > 0, f"No parameter gradients on {dev}"
        for g in grads:
            assert torch.isfinite(g).all(), f"Non-finite gradient on {dev} (af23={af23})"


@pytest.mark.parametrize("af23", [False, True])
def test_batch_independence(af23: bool):
    """Verify replicas in a batch have zero cross-talk."""
    torch.manual_seed(4)
    ff = Upside4ForceField(_cfg(af23, d_node=32, d_edge=16)).double()
    if af23:
        _activate_adaln_gates(ff)
    pos, seq = _make_chain(B=3, L=10, seed=21, dtype=torch.float64)
    e_batch, f_batch = ff.energy_and_forces(pos, seq, sigma=torch.tensor([0.0, 0.3, 0.7], dtype=torch.float64))
    for b in range(3):
        eb, fb = ff.energy_and_forces(pos[b : b + 1], seq[b : b + 1], sigma=[0.0, 0.3, 0.7][b])
        assert torch.allclose(e_batch[b], eb[0], atol=1e-10)
        assert torch.allclose(f_batch[b], fb[0], atol=1e-10)


def _full_af23_evo_cfg(d_node: int = 32, d_edge: int = 16, n_layers: int = 2) -> ModelConfig:
    return ModelConfig(
        d_node=d_node,
        d_edge=d_edge,
        n_layers=n_layers,
        use_triangle=True,
        d_tri=16,
        use_ipa=True,
        ipa_heads=2,
        ipa_points=3,
        ipa_head_dim=8,
        use_adaln=True,
        use_evo=True,
        d_evo_single=16,
        d_evo_pair=8,
    )


def _activate_zero_inits(ff: Upside4ForceField) -> None:
    """Perturb zero-init gates and evolutionary heads so all paths are exercised in tests."""
    with torch.no_grad():
        for name, param in ff.ebm.named_parameters():
            if param.abs().max().item() == 0.0:
                param.normal_(0.0, 0.2)


def test_evo_bridge_exact_zero_bias_at_boundaries_and_fd():
    """Prove sigma*(1-sigma) evolutionary bridge has exact zero bias at sigma=0 and sigma=1."""
    torch.manual_seed(10)
    ff = Upside4ForceField(_full_af23_evo_cfg()).double()
    _activate_zero_inits(ff)

    pos, seq = _make_chain(B=1, L=8, seed=31, dtype=torch.float64)
    g = torch.Generator().manual_seed(32)
    evo_s = torch.randn((1, 8, 16), generator=g, dtype=torch.float64)
    evo_p = torch.randn((1, 8, 8, 8), generator=g, dtype=torch.float64)

    # At sigma = 0: "bridge" MUST be bit/machine-precision identical to "none" (pure MSA-free physics)
    e0_none, f0_none = ff.energy_and_forces(pos, seq, sigma=0.0, temp=320.0, evo_mode="none")
    e0_br, f0_br = ff.energy_and_forces(pos, seq, sigma=0.0, temp=320.0, evo_single=evo_s, evo_pair=evo_p, evo_mode="bridge")
    assert torch.allclose(e0_br, e0_none, atol=1e-12)
    assert torch.allclose(f0_br, f0_none, atol=1e-12)

    # At sigma = 1: "bridge" MUST equal E_phys identically
    e1_br = ff.energy(pos, seq, sigma=1.0, temp=320.0, evo_single=evo_s, evo_pair=evo_p, evo_mode="bridge")
    e1_phys = ff.phys(pos, seq)
    assert torch.allclose(e1_br, e1_phys, atol=1e-12)

    # At sigma = 0.5: bridge MUST be actively non-zero, SE(3)-invariant, and match 4th-order FD
    e_mid_none = ff.energy(pos, seq, sigma=0.5, temp=320.0, evo_mode="none")
    e_mid_br, f_mid_br = ff.energy_and_forces(
        pos, seq, sigma=0.5, temp=320.0, evo_single=evo_s, evo_pair=evo_p, evo_mode="bridge"
    )
    assert (e_mid_br - e_mid_none).abs().item() > 1e-3, "Bridge had zero effect at sigma=0.5"

    # SE(3) invariance of bridge
    rot = _random_rotation(torch.float64)
    trans = torch.tensor([5.0, -9.0, 2.0], dtype=torch.float64)
    pos_rot = torch.einsum("...i,ji->...j", pos, rot) + trans
    e_rot, f_rot = ff.energy_and_forces(
        pos_rot, seq, sigma=0.5, temp=320.0, evo_single=evo_s, evo_pair=evo_p, evo_mode="bridge"
    )
    assert torch.allclose(e_rot, e_mid_br, atol=1e-6)
    assert torch.allclose(f_rot, torch.einsum("...i,ji->...j", f_mid_br, rot), atol=1e-6)

    # 4th-order FD check on bridge at sigma = 0.5
    grad_ad = -f_mid_br.detach()
    h = 1e-5
    flat = pos.reshape(-1)
    grad_fd = torch.zeros_like(flat)
    for idx in range(flat.numel()):
        def eval_at(delta: float) -> float:
            q = flat.clone()
            q[idx] += delta
            return ff.energy(
                q.reshape_as(pos), seq, sigma=0.5, temp=320.0, evo_single=evo_s, evo_pair=evo_p, evo_mode="bridge"
            ).item()
        grad_fd[idx] = (-eval_at(2 * h) + 8 * eval_at(h) - 8 * eval_at(-h) + eval_at(-2 * h)) / (12.0 * h)
    rel_err = (grad_ad.reshape(-1) - grad_fd).abs().max().item() / grad_fd.abs().max().item()
    assert rel_err < 1e-8, f"Evo bridge FD mismatch: rel_err={rel_err}"


def test_evo_dual_cfg_fd_and_double_backward():
    """Verify dual-mode CFG evolutionary energy, isolation of delta_evo, FD forces, and MPS double-backward."""
    torch.manual_seed(11)
    ff = Upside4ForceField(_full_af23_evo_cfg()).double()
    _activate_zero_inits(ff)

    pos, seq = _make_chain(B=1, L=8, seed=41, dtype=torch.float64)
    g = torch.Generator().manual_seed(42)
    evo_s = torch.randn((1, 8, 16), generator=g, dtype=torch.float64)
    evo_p = torch.randn((1, 8, 8, 8), generator=g, dtype=torch.float64)

    e_guided, delta_evo = ff.cfg_guided_energy(
        pos, seq, sigma=0.2, temp=320.0, evo_single=evo_s, evo_pair=evo_p, evo_weight=1.0
    )
    e_dual, f_dual = ff.energy_and_forces(
        pos, seq, sigma=0.2, temp=320.0, evo_single=evo_s, evo_pair=evo_p, evo_mode="dual"
    )
    assert torch.allclose(e_guided, e_dual, atol=1e-12)
    assert delta_evo.abs().item() > 1e-3

    # 4th-order FD check on dual mode
    grad_ad = -f_dual.detach()
    h = 1e-5
    flat = pos.reshape(-1)
    grad_fd = torch.zeros_like(flat)
    for idx in range(flat.numel()):
        def eval_at(delta: float) -> float:
            q = flat.clone()
            q[idx] += delta
            return ff.energy(
                q.reshape_as(pos), seq, sigma=0.2, temp=320.0, evo_single=evo_s, evo_pair=evo_p, evo_mode="dual"
            ).item()
        grad_fd[idx] = (-eval_at(2 * h) + 8 * eval_at(h) - 8 * eval_at(-h) + eval_at(-2 * h)) / (12.0 * h)
    rel_err = (grad_ad.reshape(-1) - grad_fd).abs().max().item() / grad_fd.abs().max().item()
    assert rel_err < 1e-8, f"Evo dual FD mismatch: rel_err={rel_err}"

    # Double-backward on CPU + MPS
    devices = ["cpu"] + (["mps"] if torch.backends.mps.is_available() else [])
    for dev in devices:
        ff32 = Upside4ForceField(_full_af23_evo_cfg()).to(dev)
        _activate_zero_inits(ff32)
        p32 = pos.float().to(dev)
        s32 = seq.to(dev)
        es32 = evo_s.float().to(dev)
        ep32 = evo_p.float().to(dev)
        _, fp = ff32.energy_and_forces(
            p32, s32, sigma=0.3, temp=320.0, evo_single=es32, evo_pair=ep32, evo_mode="dual", create_graph=True
        )
        loss = (fp ** 2).mean()
        loss.backward()
        assert all(torch.isfinite(p.grad).all() for p in ff32.ebm.parameters() if p.grad is not None)


def test_evo_rmsnorm_scale_invariance():
    """Verify RMSNorm makes bridge and dual modes invariant to raw Boltz-2 (s, z) activation scaling."""
    torch.manual_seed(23)
    ff = Upside4ForceField(_full_af23_evo_cfg()).double()
    _activate_zero_inits(ff)

    pos, seq = _make_chain(B=2, L=8, seed=24, dtype=torch.float64)
    g = torch.Generator().manual_seed(25)
    evo_s = torch.randn((2, 8, 16), generator=g, dtype=torch.float64)
    evo_p = torch.randn((2, 8, 8, 8), generator=g, dtype=torch.float64)

    for mode in ("bridge", "dual"):
        e1 = ff.energy(pos, seq, sigma=0.35, temp=320.0, evo_single=evo_s, evo_pair=evo_p, evo_mode=mode)
        e100 = ff.energy(
            pos, seq, sigma=0.35, temp=320.0, evo_single=100.0 * evo_s, evo_pair=100.0 * evo_p, evo_mode=mode
        )
        assert torch.allclose(e1, e100, atol=1e-5, rtol=1e-5), f"{mode} not scale-invariant: {e1} vs {e100}"


def test_debye_huckel_exact_formula_switching_and_fd():
    """Verify PhysicalBaseline Debye-Huckel matches analytical screened Coulomb, C^2 switch, and 4th-order FD."""
    from upside4.constants import AA_TO_IDX, COULOMB_KCAL_A
    from upside4.geometry import place_virtual_sites
    from upside4.physics import PhysicalBaseline, PhysicsConfig

    phys = PhysicalBaseline(PhysicsConfig(use_debye_huckel=True)).double()
    pos, _ = _make_chain(B=1, L=10, seed=55, dtype=torch.float64)

    # 1. All-neutral sequence -> strictly zero electrostatic energy
    seq_neutral = torch.full((1, 10), AA_TO_IDX["A"], dtype=torch.long)
    assert abs(phys.electrostatic_energy(pos, seq_neutral).item()) == 0.0

    # 2. Single charged pair (i=1 D, j=6 K) -> exact analytical value inside r_on = 32 A
    seq_pair = seq_neutral.clone()
    seq_pair[0, 1] = AA_TO_IDX["D"]  # -1
    seq_pair[0, 6] = AA_TO_IDX["K"]  # +1
    _, _, cb = place_virtual_sites(pos)
    r_16 = torch.linalg.norm(cb[0, 1] - cb[0, 6]).item()
    assert r_16 < phys.cfg.dh_r_on_A
    e_expected = -(COULOMB_KCAL_A / phys.cfg.dh_eps_r) * math.exp(-r_16 / phys.cfg.dh_lambda_A) / r_16
    e_got = phys.electrostatic_energy(pos, seq_pair).item()
    assert abs(e_got - e_expected) < 1e-12, f"DH mismatch: {e_got} vs {e_expected}"

    # 3. Same-charge pair (D, E) gives exact positive repulsion of equal magnitude
    seq_like = seq_neutral.clone()
    seq_like[0, 1] = AA_TO_IDX["D"]
    seq_like[0, 6] = AA_TO_IDX["E"]
    assert abs(phys.electrostatic_energy(pos, seq_like).item() + e_expected) < 1e-12

    # 4. Pair moved beyond r_cut = 40 A gives exact 0.0; pair inside switching zone [32, 40] is strictly between
    pos_sw = pos.clone()
    pos_sw[0, 6] = pos_sw[0, 6] + torch.tensor([36.0, 0.0, 0.0], dtype=torch.float64)
    _, _, cb_sw = place_virtual_sites(pos_sw)
    r_sw = torch.linalg.norm(cb_sw[0, 1] - cb_sw[0, 6]).item()
    assert phys.cfg.dh_r_on_A < r_sw < phys.cfg.dh_r_cut_A
    e_sw = phys.electrostatic_energy(pos_sw, seq_like).item()
    e_raw = (COULOMB_KCAL_A / phys.cfg.dh_eps_r) * math.exp(-r_sw / phys.cfg.dh_lambda_A) / r_sw
    assert 0.0 < e_sw < e_raw

    pos_far = pos.clone()
    pos_far[0, 6] = pos_far[0, 6] + torch.tensor([60.0, 0.0, 0.0], dtype=torch.float64)
    assert abs(phys.electrostatic_energy(pos_far, seq_like).item()) == 0.0

    # 5. 4th-order central finite-difference gradient check across both core and switching region
    seq_mix = torch.tensor(
        [[AA_TO_IDX[c] for c in "ADEKRAERKD"]], dtype=torch.long
    )
    p_req = pos_sw.detach().clone().requires_grad_(True)
    e_dh = phys.electrostatic_energy(p_req, seq_mix)
    grad_ad = torch.autograd.grad(e_dh.sum(), p_req)[0].detach()

    h = 1e-5
    flat = pos_sw.reshape(-1)
    grad_fd = torch.zeros_like(flat)
    for idx in range(flat.numel()):
        def eval_at(delta: float) -> float:
            q = flat.clone()
            q[idx] += delta
            return phys.electrostatic_energy(q.reshape_as(pos_sw), seq_mix).item()
        grad_fd[idx] = (-eval_at(2 * h) + 8 * eval_at(h) - 8 * eval_at(-h) + eval_at(-2 * h)) / (12.0 * h)
    rel_err = (grad_ad.reshape(-1) - grad_fd).abs().max().item() / grad_fd.abs().max().item()
    assert rel_err < 1e-8, f"DH 4th-order FD mismatch: rel_err={rel_err}"


def test_cond_embedding_smoothness():
    """Verify smooth low-order CondEmbedding has no high-frequency ripples in sigma or T."""
    from upside4.model import CondEmbedding

    torch.manual_seed(7)
    emb = CondEmbedding(32).double()
    temps = torch.linspace(280.0, 460.0, 37, dtype=torch.float64)
    sigs = torch.zeros_like(temps)
    out_t = emb(sigs, temps)  # (37, 32)
    # Second finite difference across 5 K grid should be tiny relative to first differences
    d1 = (out_t[1:] - out_t[:-1]).norm(dim=-1).mean().item()
    d2 = (out_t[2:] - 2.0 * out_t[1:-1] + out_t[:-2]).norm(dim=-1).max().item()
    assert d2 < 0.25 * max(d1, 1e-6), f"CondEmbedding not smooth in T: d2={d2}, d1={d1}"

    sigs2 = torch.linspace(0.0, 1.0, 41, dtype=torch.float64)
    temps2 = torch.full_like(sigs2, 320.0)
    out_s = emb(sigs2, temps2)
    d1_s = (out_s[1:] - out_s[:-1]).norm(dim=-1).mean().item()
    d2_s = (out_s[2:] - 2.0 * out_s[1:-1] + out_s[:-2]).norm(dim=-1).max().item()
    assert d2_s < 0.5 * max(d1_s, 1e-6), f"CondEmbedding not smooth in sigma: d2={d2_s}, d1={d1_s}"
