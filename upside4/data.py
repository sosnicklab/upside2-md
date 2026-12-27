"""Dataset loader and bonded-manifold wrapped-normal torsional corruption for Upside 4."""
from __future__ import annotations

import math
from dataclasses import dataclass
import numpy as np
import torch
from torch import Tensor

try:
    import h5py
except ImportError:
    h5py = None

from upside4.geometry import compute_dihedral_angles, nerf_reconstruct


def wrap_angle(x: Tensor) -> Tensor:
    """Wrap angle tensor to [-pi, pi]."""
    return torch.atan2(torch.sin(x), torch.cos(x))


def wrapped_normal_score(theta: Tensor, theta0: Tensor, std: Tensor, n_wrap: int = 2) -> Tensor:
    """Exact score d/d(theta) log q(theta | theta0; std) of wrapped normal on S^1.

    Args:
        theta: (B, L) corrupted dihedral angles in rad.
        theta0: (B, L) clean dihedral angles in rad.
        std: (B, 1) or broadcastable standard deviation in rad (> 0).
        n_wrap: integer wrap sum range [-n_wrap, +n_wrap].

    Returns:
        score: (B, L) exact periodic score on S^1.
    """
    ks = torch.arange(-n_wrap, n_wrap + 1, dtype=theta.dtype, device=theta.device)
    diff = wrap_angle(theta - theta0).unsqueeze(-1) + (2.0 * math.pi) * ks  # (B, L, 2*n_wrap+1)
    inv_var = 1.0 / (std.unsqueeze(-1) ** 2)
    log_w = -0.5 * (diff * diff) * inv_var
    w = torch.softmax(log_w, dim=-1)
    return -(w * diff * inv_var).sum(dim=-1)


def corrupt_dihedrals_wrapped(
    pos0: Tensor,
    sigma: Tensor,
    s_min: float = 0.20,
    s_max: float = math.pi,
    generator: torch.Generator | None = None,
) -> tuple[Tensor, Tensor, Tensor, Tensor, Tensor, Tensor]:
    """Perturb backbone (phi, psi) on the torus and reconstruct bonded 3D chain via NeRF.

    Uses exponential angular noise schedule s(sigma) = s_min * (s_max / s_min)^sigma.

    Returns:
        phi_t, psi_t: (B, L) perturbed angles (requires_grad=True for DSM torque matching)
        omega0: (B, L) clean omega angles held fixed on the bonded manifold
        score_phi, score_psi: (B, L) exact wrapped-normal conditional scores
        std: (B, 1) angular noise std s(sigma)
    """
    phi0, psi0, omega0 = compute_dihedral_angles(pos0.detach())
    std = (s_min * ((s_max / s_min) ** sigma)).unsqueeze(-1)  # (B, 1)

    eps_phi = torch.randn(phi0.shape, dtype=phi0.dtype, device=phi0.device, generator=generator)
    eps_psi = torch.randn(psi0.shape, dtype=psi0.dtype, device=psi0.device, generator=generator)
    phi_t = wrap_angle(phi0 + std * eps_phi)
    psi_t = wrap_angle(psi0 + std * eps_psi)

    score_phi = wrapped_normal_score(phi_t, phi0, std)
    score_psi = wrapped_normal_score(psi_t, psi0, std)
    return phi_t, psi_t, omega0, score_phi, score_psi, std


@dataclass
class DomainRecord:
    domain: str
    seq: str
    seq_idx: np.ndarray     # (L,) int64
    coords: np.ndarray      # (N_f, L, 3, 3) float32
    forces: np.ndarray | None  # (N_f, L, 3, 3) float32 or None for static natives / IDPs
    temps: np.ndarray       # (N_f,) float32
    has_forces: bool = True
    is_idp: bool = False


class CompactMDCATHDataset:
    """In-memory reader for a single-file compact CG mdCATH dataset (.h5 or .pt).

    Supports both HDF5 (.h5) and single-file PyTorch bundles (.pt, zero h5py dependency
    for reusing existing CUDA PyTorch venvs on midway3 without adding venv inodes).
    Groups batches by single domain (uniform chain length L per batch, zero padding waste).
    """

    def __init__(self, path: str, domains: list[str] | None = None, evo_pt: str | dict | None = None):
        self.path = path
        self.records: list[DomainRecord] = []
        if isinstance(evo_pt, dict):
            self.evo_store = evo_pt
        elif evo_pt is not None:
            self.evo_store = torch.load(evo_pt, map_location="cpu", weights_only=False)
        else:
            self.evo_store = {}
        if path.endswith(".pt"):
            blob = torch.load(path, map_location="cpu", weights_only=False)
            names = domains if domains is not None else sorted(blob.keys())
            for d in names:
                g = blob[d]
                has_f = bool(g.get("has_forces", g.get("forces") is not None))
                is_idp = bool(g.get("is_idp", d.startswith("idp_")))
                self.records.append(
                    DomainRecord(
                        domain=d,
                        seq=str(g["seq"]),
                        seq_idx=np.asarray(g["seq_idx"], dtype=np.int64),
                        coords=np.asarray(g["coords"], dtype=np.float32),
                        forces=np.asarray(g["forces"], dtype=np.float32) if has_f else None,
                        temps=np.asarray(g["temps"], dtype=np.float32),
                        has_forces=has_f,
                        is_idp=is_idp,
                    )
                )
        else:
            with h5py.File(path, "r") as h:
                names = domains if domains is not None else sorted(h.keys())
                for d in names:
                    g = h[d]
                    self.records.append(
                        DomainRecord(
                            domain=d,
                            seq=str(g.attrs["seq"]),
                            seq_idx=np.asarray(g["seq_idx"][()], dtype=np.int64),
                            coords=np.asarray(g["coords"][()], dtype=np.float32),
                            forces=np.asarray(g["forces"][()], dtype=np.float32),
                            temps=np.asarray(g["temps"][()], dtype=np.float32),
                        )
                    )
        if not self.records:
            raise ValueError(f"No domains loaded from {path}")
        self.fm_indices = [i for i, r in enumerate(self.records) if r.has_forces]
        self.idp_indices = [i for i, r in enumerate(self.records) if r.is_idp and not r.has_forces]
        self.static_indices = [i for i, r in enumerate(self.records) if not r.has_forces and not r.is_idp]

    def __len__(self) -> int:
        return len(self.records)

    def sample_batch(
        self,
        batch_size: int,
        rng: np.random.Generator,
        device: torch.device | str,
        domain_idx: int | None = None,
        fm_prob: float | None = None,
        idp_prob: float | None = None,
    ) -> tuple[Tensor, Tensor | None, Tensor, Tensor, int]:
        """Sample batch_size frames from one domain -> (pos, forces, seq, temps, domain_idx)."""
        if domain_idx is None:
            pools, weights = [], []
            if self.fm_indices:
                pools.append(self.fm_indices)
                weights.append(fm_prob if fm_prob is not None else len(self.fm_indices))
            if self.idp_indices:
                pools.append(self.idp_indices)
                weights.append(idp_prob if idp_prob is not None else len(self.idp_indices))
            if self.static_indices:
                pools.append(self.static_indices)
                rem = 1.0 - (fm_prob if (fm_prob is not None and self.fm_indices) else 0.0) - (
                    idp_prob if (idp_prob is not None and self.idp_indices) else 0.0
                )
                weights.append(max(rem, 0.05) if (fm_prob is not None or idp_prob is not None) else len(self.static_indices))
            if len(pools) > 1 and (fm_prob is not None or idp_prob is not None):
                probs = np.asarray(weights, dtype=np.float64)
                probs = probs / probs.sum()
                pick_pool = pools[int(rng.choice(len(pools), p=probs))]
                domain_idx = int(pick_pool[int(rng.integers(0, len(pick_pool)))])
            else:
                domain_idx = int(rng.integers(0, len(self.records)))
        rec = self.records[domain_idx]
        n_f = rec.coords.shape[0]
        f_idx = rng.integers(0, n_f, size=batch_size)
        pos = torch.from_numpy(rec.coords[f_idx]).to(device)
        forces = torch.from_numpy(rec.forces[f_idx]).to(device) if rec.has_forces and rec.forces is not None else None
        seq = torch.from_numpy(rec.seq_idx).to(device)
        temps = torch.from_numpy(rec.temps[f_idx]).to(device)
        return pos, forces, seq, temps, domain_idx

    def get_evo(self, domain_idx: int, device: torch.device | str) -> tuple[Tensor | None, Tensor | None]:
        """Return optional (evo_single (L, d_s), evo_pair (L, L, d_p)) for domain_idx."""
        rec = self.records[domain_idx]
        entry = self.evo_store.get(rec.domain)
        if entry is None:
            return None, None
        es = torch.as_tensor(entry["evo_single"], dtype=torch.float32, device=device) if "evo_single" in entry else None
        ep = torch.as_tensor(entry["evo_pair"], dtype=torch.float32, device=device) if "evo_pair" in entry else None
        return es, ep


def list_dataset_domains(path: str) -> list[str]:
    """List domain keys in a .h5 or .pt compact dataset without loading full arrays when HDF5."""
    if path.endswith(".pt"):
        blob = torch.load(path, map_location="cpu", weights_only=False)
        return sorted(blob.keys())
    with h5py.File(path, "r") as h:
        return sorted(h.keys())


def convert_h5_to_pt(h5_path: str, pt_path: str) -> int:
    """Pack a compact CG mdCATH .h5 file into one .pt file (zero h5py needed at train time)."""
    blob = {}
    with h5py.File(h5_path, "r") as h:
        for d in sorted(h.keys()):
            g = h[d]
            blob[d] = {
                "seq": str(g.attrs["seq"]),
                "seq_idx": np.asarray(g["seq_idx"][()], dtype=np.int64),
                "coords": np.asarray(g["coords"][()], dtype=np.float32),
                "forces": np.asarray(g["forces"][()], dtype=np.float32),
                "temps": np.asarray(g["temps"][()], dtype=np.float32),
            }
    torch.save(blob, pt_path)
    return len(blob)


def load_pdb_backbone(pdb_path: str) -> tuple[str, Tensor]:
    """Read backbone (N, CA, C) coordinates and 1-letter sequence from a PDB file.

    Returns:
        seq: 1-letter sequence string of length L.
        pos: (1, L, 3, 3) float32 tensor in Angstrom, centered on CA.
    """
    from upside4.constants import THREE_TO_ONE

    res_atoms: dict[tuple[str, int, str], dict[str, list[float]]] = {}
    res_names: dict[tuple[str, int, str], str] = {}
    order: list[tuple[str, int, str]] = []
    with open(pdb_path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            alt = line[16]
            if alt not in (" ", "A", "1"):
                continue
            nm = line[12:16].strip()
            if nm not in ("N", "CA", "C"):
                continue
            rn = line[17:20].strip()
            if rn not in THREE_TO_ONE:
                continue
            key = (line[21], int(line[22:26]), line[26])
            if key not in res_atoms:
                res_atoms[key] = {}
                res_names[key] = rn
                order.append(key)
            res_atoms[key][nm] = [float(line[30:38]), float(line[38:46]), float(line[46:54])]

    coords = []
    seq = []
    for key in order:
        at = res_atoms[key]
        if "N" in at and "CA" in at and "C" in at:
            coords.append([at["N"], at["CA"], at["C"]])
            seq.append(THREE_TO_ONE[res_names[key]])
    if not coords:
        raise ValueError(f"No complete N/CA/C residues found in {pdb_path}")
    pos = torch.tensor(coords, dtype=torch.float32).unsqueeze(0)
    pos = pos - pos[:, :, 1:2, :].mean(dim=1, keepdim=True)
    return "".join(seq), pos
