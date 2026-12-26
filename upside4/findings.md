# Upside 4 Findings and Technical Knowledge

## 1. mdCATH Dataset Inspection (2026-12-26)
- Source: HuggingFace `compsciencelab/mdCATH` (`data/mdcath_dataset_<domain>.h5`), streamable via HTTP range requests (`RangeFile` pattern from `/project/trsosnic/yinhan/ff3_selection/mdcath_candidates/mdcath_fetch.py`).
- Schema verified on `1ahsA00` (126 residues, 1,882 atoms):
  - Temperatures: `320`, `348`, `379`, `413`, `450` K, 5 replicas each (`0`..`4`).
  - `coords`: `(T_frames, N_atoms, 3)` float32, unit `Angstrom`.
  - `forces`: `(T_frames, N_atoms, 3)` float32, unit `kcal/mol/Angstrom`.
  - Also includes `pdbProteinAtoms`, `dssp`, `gyrationRadius` (nm), `rmsd` (nm), `z`, `resid`, `resname`.
- **Noid force aggregation verified on `1ahsA00` frame 0 (kcal/mol/A):**
  - Summing `H` + N-cap onto `N`, `HA` + sidechain onto `CA`, `O` + C-cap onto `C` is a valid Noid force-mapping operator for the `(N, CA, C)` slice map: it preserves the exact PMF conditional expectation while cancelling internal `C=O`, `N-H`, `CA-CB` bond forces and SHAKE constraint forces.
  - Measured variance reduction on frame 0:
    - `N`: RMS 25.34 -> 24.02 (max 80.68 -> 71.31)
    - `CA`: RMS 27.82 -> 23.85 (max 90.74 -> 73.75)
    - `C`: RMS 32.64 -> 21.89 (max 128.56 -> 67.51)

## 2. Environment and Hardware
- Local Mac Studio: Apple M1 Ultra, 64 GB RAM. `.venv` in `/Users/yinhan/Documents/upside4-md/.venv` runs Python 3.14.11, PyTorch 2.16.0 (MPS available), numpy 2.5.5, scipy 1.18.1, h5py 3.16.0, pytest 9.2.0.
- Cluster midway3: `/project/trsosnic/yinhan/bioemu2_hdx/.venv` has PyTorch 2.13.0+cu126 (CUDA 12.6); `/beagle3/trsosnic/yinhan/upside3/env_upside3.sh` has `h5py`. Never edit existing venvs.

## 3. Lessons and Guardrails
- Never use unconstrained Cartesian Gaussian noise for $\sigma$-HREX: broken covalent bonds destroy swap acceptance. Always smooth on the bonded polymer manifold (torsional NeRF or intact covalent baseline $E_{\text{phys}}$).
- Never use harmonic-in-$\omega$ with a $1/\sin\theta$ dihedral formula near $180^\circ$ without smooth cosine formulation (lesson from `memb-tear`, `remote_jobs.md` findings 3.18).
- **CHARMM22* backbone baseline (`E_phys`) calibration (2026-12-26):** Measured across 10 domains of `data/mdcath_pilot32.h5` (320-450 K): N-CA 1.4552 A, CA-C 1.5240 A, C-N 1.3481 A; angles 111.77 / 117.83 / 123.53 deg. Matching physical spring stiffnesses (`k = 600/480/700 kcal/(mol*A^2)`, `k_angle = 200 kcal/mol`) cut residual force RMS from 22.85 (raw MD) and 16.85 (initial k=200 guess) down to **11.44 kcal/(mol*A)**, stable at `dt = 2.0 fs` under BAOAB.
- **Evolutionary $\sigma(1 - \sigma)$ search bridge overlap rule (2026-12-26):** Verified on the 10 kT double well that a 4 kT wrong-way bridge (`br_k = 2.0`) gives `min_acc = 0.337`, 185 round trips, and exact unbiased MBAR $\Delta G$ at $\sigma = 0$ (`err = 0.092 kT`), whereas an 8 kT bridge (`br_k = 4.0`) drops `min_acc` to 0.057 and starves mixing. Keep bridge energies moderate so adjacent-rung swap acceptance stays >= 0.25.
- **MPS performance:** Replacing 4D/5D `einsum` in `LocalTriangleUpdate` and `LocalGeometricPointAttention` with batched `torch.matmul` lowers cleanly to Metal GEMM and CUDA Tensor Cores; `AdaLNZero` adds essentially zero latency overhead.
- **Cluster venv compatibility:** Neither `/beagle3/trsosnic/yinhan/boltz_hdx/.venv` (torch 2.14.1+cu126) nor `/project/trsosnic/yinhan/bioemu2_hdx/.venv` (torch 2.13.0+cu126) has `h5py`. Packing datasets into a single `.pt` bundle via `upside4/build_dataset.py` uses 1 inode and reuses those read-only CUDA venvs with zero new package installs.
- **`ff3.0` (`f34_03`) target baselines (for head-to-head comparison):**
  - 44-domain panel: mean TM `0.704`, TM > 0.5 `0.940`, trimmed CA-RMSD median `1.89 A` / mean `2.02 A`.
  - 89-domain mdCATH panel: mean TM `0.760`, TM > 0.5 `0.982`, trimmed CA-RMSD median `2.71 A` / mean `2.83 A`.
- **Stage 2 contrastive loss diagnosis (`66015934`, 2026-12-26):** Unbounded linear `(e_pos - e_neg) + 1e-3 * (e_pos^2 + e_neg^2)` has its unconstrained minimum at `e_pos = -500`, `e_neg = +500 kcal/mol/res`, causing `cd` to drift to `-102 kcal/mol/res` by S2 step 600 and slightly degrading `val_force_rmse` (`11.16 -> 11.31`). Replaced locally in `upside4/train.py` with margin-bounded `F.softplus(e_pos - e_neg + cd_margin)` (`cd_margin = 3.0 kcal/mol/res`, `cd_energy_reg = 1e-2`) so Stage 2 stops pushing once misfolds sit cleanly above native without warping physical force magnitudes.
