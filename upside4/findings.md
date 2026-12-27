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
- **556-domain A100 benchmark readout (`66008380`, `66021388`, `66022952`, 2026-12-26):**
  - **Stage 1 convergence (500 train / 56 unseen val):** `val_force_rmse` dropped monotonically `12.37 -> 11.16 kcal/(mol*A)` (`-1.21` vs `E_phys`); `val_dsm` (`none`) `2.577 -> 0.4503`; `val_dsm_evo` (`dual`) `0.897 -> 0.5854`.
  - **A100 eager throughput (`B=16`):** `L=40: 4.92 ms/rep` (`78.7 ms/batch`), `L=76: 4.80 ms/rep` (`76.9 ms/batch`), `L=155: 9.99 ms/rep` (`159.8 ms/batch`). Flat time from `L=40` to `L=76` proves small-chain MD is 100% Python kernel-launch-bound (`torch.compile` / CUDA Graphs will cut latency sharply).
  - **44-domain CATH panel (`panel44_none.json`, 4 seeds x 10 ps, `evo_mode=none`):** mean TM `0.800`, `TM > 0.5 = 1.000`, trimmed CA-RMSD `1.41 / 1.41 A` (`KE = 0.980–0.983`, `CNmax = 1.46 A`) vs `ff3.0` (`0.704`, `0.940`, `1.89 / 2.02 A` over `20,000 tu`). Demonstrates strong short-time native-well fidelity; longer CG timescales are needed for equilibrium comparison.
  - **Evolutionary modes (`none` vs `bridge` vs `dual` on `gate` & `panel44`):**
    - `bridge` matched `none` identically at $\sigma = 0$ on every protein (confirming zero thermodynamic bias) while slightly increasing coil-start swap acceptance (`+0.01–0.02`).
    - `dual` degraded native accuracy (`panel44` `[10/44]` `0.783 vs 0.837`, `[20/44]` `0.747 vs 0.813`; `Ub_psWT` `1.58 vs 1.04 A`) and over-compacted `IDR_A1_LCD` (`glob 1.00 vs 0.44`), consistent with `val_dsm_evo` (`0.585`) trailing `val_dsm` (`0.450`) due to unnormalized raw Boltz-2 `(s, z)` inputs lacking `RMSNorm` and receiving gradients on only 25% of steps.
  - **Sampling & IDR bottlenecks:** Linear `K=10` $\sigma$-HREX rungs yielded `acc = 0.02–0.16` on the deep 556-domain energy scale (needs nonlinear $\sigma$-spacing denser near $\sigma = 0$ and `K ~ 20–32`); `A1-LCD` partial compaction (`glob = 0.44` in `none`) reflects folded-only training data (needs all-atom IDP MD in Stage 1 + Stage 3 calibration).
- **v2 fixed benchmark readout (`66042093`, `66043201`, `66054198`, `66054199`, `runs/u4_v2_601_fixed/`, 2026-12-27):**
  - **Training (601 domains = 456 `upside456` + 100 mdCATH + 45 PED IDPs; 6,000 S1 + 1,500 S2 steps, 2h50m, zero OOMs):** `val_force_rmse` `12.31 -> 10.95` (S1) -> **`10.9455 kcal/(mol*A)`** (S2 `best.pt`, beating v1's `11.16`); `val_dsm = 0.5050`; `val_dsm_evo = 0.5330`; Stage 2 margin-bounded `cd` settled cleanly at `+0.33` (zero runaway).
  - **Compiled CUDA-Graph A100 speed (`--compile`, `mode="reduce-overhead", dynamic=False`, `dt=3.0 fs, gamma=0.005`):**
    - `L=40, B=16`: `0.667 ms/rep` (`10.68 ms/batch`) vs v1 `4.92 ms/rep` (`7.4x` step speedup, `11.1x` ns/day gain).
    - `L=76, B=16`: `1.757 ms/rep` (`28.11 ms/batch`) vs v1 `4.80 ms/rep` (`2.7x` step speedup, `4.1x` ns/day gain).
    - `L=155, B=16`: `7.075 ms/rep` (`113.20 ms/batch`) vs v1 `9.99 ms/rep` (`1.4x` step speedup, `2.1x` ns/day gain).
    - Cluster Inductor notes: needs `module load gcc/12.2.0` + `CXX=$(which g++)` (`-std=c++20`), static shapes (`dynamic=False` avoids `CantSplit`), and `torch._inductor.config.triton.mix_order_reduction = False` (avoids PyTorch 2.14 `AssertionError: 140 v.s. 139` hit on `panel89`).
  - **44-domain CATH panel (4 seeds x 10,000 steps = `30 ps` at `gamma=0.005`, ~9x more diffusive exploration than v1):**
    - `panel44_none.json`: mean TM `0.610`, `TM > 0.5 = 0.824`, trimmed RMSD `2.46 / 2.54 A` (`KE = 0.954–0.960`, `CNmax = 1.46–1.48 A`).
    - `panel44_dual.json`: mean TM **`0.625`** (`+0.015` vs `none`, reversing v1's `-0.06` penalty), `TM > 0.5 = 0.865` (`+4.1%`), trimmed RMSD **`2.41 / 2.42 A`** (`-0.12 A`). (`ff3.0` ref over `20,000 tu`: `0.704`, `0.940`, `1.89 / 2.02 A`.)
  - **6-system gate (`6,000` steps = `18 ps`, `K=16` adaptive rungs, `gate_{none,bridge,dual}.json`):**
    - `A1-LCD` IDR (`exp Rg = 26.6 A`): `glob = 0.00` in ALL THREE modes (`none: 33.9 A`, `bridge: 35.0 A`, `dual: 30.7 A`) vs v1 `0.44` (`none`) / `1.00` (`dual`).
    - Native wells (`18 ps`): `Ub_psWT` improved in `dual` (`1.59 A / Q=0.921` vs `none` `1.88 A / Q=0.919`); `EHEE_rd2_0005` `1.18 / 1.14 / 1.18 A` (`Q=0.912–0.933`); `RNaseHI` `2.42 / 2.42 / 2.45 A`; `HEEH_rd4_0097` `1.93 / 1.93 / 2.18 A`. `bridge` matched `none` identically at $\sigma = 0$.
  - **Two remaining physics gaps diagnosed by v2 (measured directly on `u4_v2_601_fixed/best.pt`, 2026-12-27):**
    1. **Root cause of low $\sigma$-HREX AND T-REMD overlap:** Direct measurement on `EHEE_rd2_0005` (`L=40`) and `2RN2` (`L=155`) revealed that pairs `(4,5)..(14,15)` ($\sigma \ge 0.07$) already had `acc = 0.17–0.50`, while pairs `(1,2)`, `(2,3)`, `(3,4)` ($\sigma \in [0.004, 0.071]$) hit a `500–1,800 kcal/mol` discontinuity cliff (`dE_swap = -52.9 kcal/mol`, `log_acc = -88.75`, `acc = 0.0`). In parallel, `E_ebm(EHEE, sig=0, T)` oscillated by `80 kcal/mol` across `T = 300..460 K` (killing `2RN2` T-REMD too). Cause: `CondEmbedding` had Fourier frequencies up to `16 * pi = 50.3` (1 full cycle every `0.125` in $\sigma$ and `12.5 K` in $T$), decoupling $\sigma = 0$ (`FM + CD`, `cd_margin = 3.0` -> `nat - coil = -1,306 kcal/mol` on `2RN2`) from $\sigma \in [0.05, 0.95]$ (`DSM` with unconstrained floating offset `+8.3 kcal/mol/res` and overly tight `s_min = 0.08 rad`). Fixed in v3: low-order smooth `CondEmbedding` (`[s, s^2, s^3, sin(pi*s), cos(pi*s), t_norm, t_norm^2, log(T/320)]`), physical `s_min = 0.20 rad`, `dsm_energy_reg = 1e-3` gauge anchor, and `cd_margin = 0.35 kcal/mol/res` (`cd_energy_reg = 2e-2`).
    2. **Charged IDR compaction & rung-0 trapping (`IDR_ACTR`, net charge `-8`):** `ACTR` rung-0 started at `Rg = 14.92 A` and could not swap with extended rungs (`up to 23.4 A`) because the $\sigma \in (0, 0.07)$ wall froze HREX; in addition, explicit physiological aqueous Debye-Huckel electrostatics (`I = 150 mM`, $\varepsilon_r = 78.3$, $\lambda_D = 7.85$ A on virtual `CB` sites for `D/E (-1)` and `K/R (+1)`) gives `corr(Rg, E_dh) = -0.552` and `+3.05 kcal/mol` (`+5.1 kT`) physical expansion drive on `ACTR` beyond the local `12 A` EBM cutoff. Added to `PhysicalBaseline` with $C^2$ quintic switching `[32, 40]` A (verified against 4th-order FD < 1e-8).
  - **BAOAB `(dt, gamma)` sweep on `EHEE_rd2_0005` (`E_phys` exact):** `dt=2.0–5.0 fs` all hold `CNmax = 1.45–1.47 A`, while shadow-Hamiltonian `KE/1.5NkT` drops with `dt` (`dt=3.0, gamma=0.005` -> `0.960` at 6,000 steps; `dt=4.0` -> `0.929`; `dt=5.0` -> `0.898`). `dt=3.0 fs, gamma=0.005 fs^-1` is the practical ceiling under exact CHARMM22* bond stiffnesses.
- **v3 physics calibration readout (`66077497`, `66077498`, `66077499`, `runs/u4_v3_601/`, 2026-12-27):**
  - **Training (`66077497`, COMPLETED 2h57m):** `val_force_rmse = 10.9741`, `val_dsm = 0.4064`, `val_dsm_evo = 0.4447`. Smoothness check confirmed $T$-ripples gone and `2RN2` `nat - coil` reduced from `-1,306` to `-564 kcal/mol`.
  - **6-system gate (`66077498`, COMPLETED 4h15m, `gate_{none,bridge,dual}.json`):**
    - `RNaseHI_coil_TREMD` `acc` jumped `0.024 -> 0.40` (17x gain from smooth `CondEmbedding`).
    - Both IDRs achieved `glob = 0.00` (`IDR_ACTR`: `Rg = 18.2 A`, `glob = 0.00` vs v2 `14.3 A / 0.77`; `IDR_A1_LCD`: `Rg = 33.5 A`, `glob = 0.00`).
    - Folded HREX `acc` rose 2x–4x (`EHEE 0.23`, `HEEH 0.26`, `Ub 0.20`), while `2RN2` still showed a smaller residual `sig=0 -> 0.07` jump (`nat: -269 -> +108`).
  - **Tradeoff measured on `panel44` (`66077499`, `panel44_{none,dual}.json`):** Raising `s_min` (`0.08 -> 0.20 rad`) + lowering `cd_margin` (`3.0 -> 0.35`) over-softened native wells (`panel44` mean TM `0.420 / 0.416`, RMSD `3.89 A` vs v2 `0.610 / 0.625`, `2.46 / 2.41 A`; `Ub_psWT` native `3.73 A` vs `1.59 A`). `mix_order_reduction = False` fixed the Inductor crash on `panel89` (`[30/89]` running cleanly through `L=175`).
