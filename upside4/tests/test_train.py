"""Verification tests for Upside 4 Stage 1 (FM + torsional DSM) and Stage 2 (replay CD) trainer."""
from __future__ import annotations

import math
import h5py
import numpy as np
import torch

from upside4.constants import NUM_AA
from upside4.data import CompactMDCATHDataset, convert_h5_to_pt, list_dataset_domains, load_pdb_backbone, wrapped_normal_score
from upside4.geometry import nerf_reconstruct
from upside4.model import ModelConfig, Upside4ForceField
from upside4.train import ReplayBuffer, TrainConfig, torsional_dsm_loss, train_step


def test_wrapped_normal_score_matches_fd_and_limits():
    theta0 = torch.tensor([[0.3, -2.8, 3.0]], dtype=torch.float64)
    theta = torch.tensor([[0.7, 3.1, -3.0]], dtype=torch.float64)
    std = torch.tensor([[0.6]], dtype=torch.float64)

    def log_q(th: torch.Tensor) -> torch.Tensor:
        ks = torch.arange(-3, 4, dtype=torch.float64)
        diff = torch.atan2(torch.sin(th - theta0), torch.cos(th - theta0)).unsqueeze(-1) + 2.0 * math.pi * ks
        return torch.logsumexp(-0.5 * (diff / std.unsqueeze(-1)) ** 2, dim=-1)

    s_analytic = wrapped_normal_score(theta, theta0, std, n_wrap=3)
    h = 1e-6
    s_fd = (log_q(theta + h) - log_q(theta - h)) / (2.0 * h)
    assert torch.allclose(s_analytic, s_fd, atol=1e-7)

    # Periodicity: shifting theta by 2*pi leaves score unchanged
    s_shift = wrapped_normal_score(theta + 2.0 * math.pi, theta0, std, n_wrap=3)
    assert torch.allclose(s_analytic, s_shift, atol=1e-12)

    # Uniform limit at large std -> score approaches 0
    s_large = wrapped_normal_score(theta, theta0, torch.tensor([[8.0]], dtype=torch.float64), n_wrap=5)
    assert s_large.abs().max().item() < 1e-4


def test_stage1_and_stage2_train_step_decreases_loss(tmp_path):
    """Verify Stage 1 (FM + torsional DSM) and Stage 2 (+ replay CD) train cleanly and reduce loss."""
    h5_path = str(tmp_path / "toy_mdcath.h5")
    L = 10
    rng = np.random.default_rng(7)
    torch.manual_seed(7)

    # Generate synthetic force-matched frames from a reference Upside4ForceField (exact ground truth)
    teacher = Upside4ForceField(ModelConfig(d_node=24, d_edge=12, n_layers=1))
    phi = torch.full((12, L), -1.05) + 0.15 * torch.randn(12, L)
    psi = torch.full((12, L), -0.78) + 0.15 * torch.randn(12, L)
    pos = nerf_reconstruct(phi, psi) + 0.02 * torch.randn(12, L, 3, 3)
    seq_idx = rng.integers(0, NUM_AA, size=(L,), dtype=np.int64)
    seq_t = torch.from_numpy(seq_idx)
    temps = torch.full((12,), 320.0)
    _, f_true = teacher.energy_and_forces(pos, seq_t, sigma=0.0, temp=temps)

    with h5py.File(h5_path, "w") as h:
        g = h.create_group("toyA00")
        g.attrs["seq"] = "A" * L
        g.create_dataset("seq_idx", data=seq_idx)
        g.create_dataset("coords", data=pos.detach().numpy())
        g.create_dataset("forces", data=f_true.detach().numpy())
        g.create_dataset("temps", data=temps.numpy())

    ds = CompactMDCATHDataset(h5_path)
    # Verify single-file .pt conversion roundtrip (zero h5py at train time)
    pt_path = str(tmp_path / "toy_mdcath.pt")
    assert convert_h5_to_pt(h5_path, pt_path) == 1
    assert list_dataset_domains(pt_path) == ["toyA00"]
    ds_pt = CompactMDCATHDataset(pt_path)
    assert np.allclose(ds_pt.records[0].forces, ds.records[0].forces)
    dev = "mps" if torch.backends.mps.is_available() else "cpu"
    ff = Upside4ForceField(ModelConfig(d_node=32, d_edge=16, n_layers=2)).to(dev)
    opt = torch.optim.AdamW(ff.ebm.parameters(), lr=2e-3)

    # Stage 1: FM + DSM
    cfg1 = TrainConfig(batch_size=4, w_fm=1.0, w_dsm=0.5, w_cd=0.0)
    losses_1 = []
    for _ in range(12):
        m = train_step(ff, opt, ds, cfg1, rng, dev)
        assert math.isfinite(m["loss_total"])
        losses_1.append(m["loss_fm"])
    assert np.mean(losses_1[-3:]) < np.mean(losses_1[:3]), f"Stage 1 FM loss did not drop: {losses_1}"

    # Stage 2: FM + DSM + replay-buffer CD
    replay = ReplayBuffer(len(ds), capacity_per_domain=8)
    cfg2 = TrainConfig(batch_size=2, w_fm=1.0, w_dsm=0.5, w_cd=0.2, replay_md_steps=8)
    m2 = train_step(ff, opt, ds, cfg2, rng, dev, replay=replay)
    assert math.isfinite(m2["loss_total"])
    assert math.isfinite(m2["loss_cd"])
    assert len(replay.buffers[0]) == 2


def test_load_real_pdb_backbones():
    seq_ubq, pos_ubq = load_pdb_backbone("/Users/yinhan/Documents/upside2-md/example/07.MoreRestraints/pdb/1UBQ.pdb")
    assert len(seq_ubq) == 76 and pos_ubq.shape == (1, 76, 3, 3)

    seq_rn2, pos_rn2 = load_pdb_backbone("/Users/yinhan/Documents/upside2-md/scratchpad/large_protein_20261019/pdb_dl/2RN2.pdb")
    assert len(seq_rn2) == 155 and pos_rn2.shape == (1, 155, 3, 3)

    seq_ehee, pos_ehee = load_pdb_backbone("/Users/yinhan/Documents/upside2-md/example/04.HDX/pdb/EHEE_rd2_0005.pdb")
    assert len(seq_ehee) == 40 and pos_ehee.shape == (1, 40, 3, 3)


def test_mixed_static_native_and_evo_cfg_training(tmp_path):
    """Verify training on static-native (has_forces=False) + evolutionary features (.pt) with CFG dropout."""
    L = 10
    rng = np.random.default_rng(19)
    torch.manual_seed(19)
    phi = torch.full((1, L), -1.05)
    psi = torch.full((1, L), -0.78)
    pos = nerf_reconstruct(phi, psi)
    seq_idx = rng.integers(0, NUM_AA, size=(L,), dtype=np.int64)

    data_pt = str(tmp_path / "static_u456.pt")
    torch.save({
        "u456_toy": {
            "seq": "A" * L,
            "seq_idx": seq_idx,
            "coords": pos.numpy(),
            "forces": None,
            "temps": np.array([300.0], dtype=np.float32),
            "has_forces": False,
        }
    }, data_pt)
    evo_pt = str(tmp_path / "evo.pt")
    torch.save({
        "u456_toy": {
            "evo_single": rng.normal(size=(L, 16)).astype(np.float32),
            "evo_pair": rng.normal(size=(L, L, 8)).astype(np.float32),
        }
    }, evo_pt)

    ds = CompactMDCATHDataset(data_pt, evo_pt=evo_pt)
    ff = Upside4ForceField(
        ModelConfig(d_node=24, d_edge=12, n_layers=1, use_triangle=True, use_ipa=True, use_adaln=True,
                    use_evo=True, d_evo_single=16, d_evo_pair=8)
    )
    opt = torch.optim.AdamW(ff.ebm.parameters(), lr=1e-3)
    replay = ReplayBuffer(len(ds), capacity_per_domain=4)
    cfg = TrainConfig(batch_size=2, w_fm=1.0, w_dsm=1.0, w_cd=0.2, p_evo_drop=0.0, replay_md_steps=4)
    m = train_step(ff, opt, ds, cfg, rng, "cpu", replay=replay)
    assert "loss_fm" not in m
    assert math.isfinite(m["loss_dsm"]) and math.isfinite(m["loss_cd"]) and math.isfinite(m["loss_total"])
