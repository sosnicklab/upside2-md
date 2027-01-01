# Upside 4 Findings and Technical Knowledge

Sections 1-3 are the retired PyTorch prototype (v1-v3); `upside4.md` 2 holds their scorecard and
the lessons kept. Section 4 onward is the redesign.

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
- **The one cluster venv that runs the pair-table builder** is the shared deployment's, `/beagle3/trsosnic/yinhan/upside2-md/.venv`: python 3.9.18 with torch 2.6.0+cpu, h5py 3.14.0, numpy 1.23.5, scipy 1.13.1, and `torch.set_default_device` supported (verified 2026-12-30 under `env_shared.sh`). It is used read-only, with `PYTHONPATH` overridden to this branch's `py/`, so no job touches the Upside 2 tree. The Upside 3 tree's venv has h5py but no torch; the two CUDA venvs have torch but no h5py, so no GPU environment can run the builder as it stands.
- **The gauge bounds the exactly flat direction, not the nearly flat one** (2026-12-30). `product_mean` centres each product on its angular mean over the uniform measure, which kills the direction that is exactly flat; where `A1 A2` is merely *almost* constant on the drawn sample, LBFGS still walks it. CYS-CYS state pair 2,2 came out with `V_iso` and `V_prd` tracking each other at 7.5e4 E_up under one sample and at 70 and 111 E_up under another. The consequence is confined to the repulsive core: both tables carry the same 0.25 kT median error against the reference over 30,000 poses inside 7 A and agree to 10 kT at 5 to 7 A, and the float32 step at 7.5e4 E_up is 0.0045 E_up, far under the fit's own error. Recorded as a precision wrinkle rather than a defect; the magnitude is sample luck, not design. **The PMF gate does not cover it:** `cg_pair_gate.py` casts to float64 and compares energies over the poses a pair visits, so it sees neither the force, where float32's step at 7.5e4 E_up is about 0.05 E_up/A, nor the core inside the shells it reports. `cg_pair_build.py --merge` therefore runs `audit_tables`, which reports max|coefficient| per group with the table that holds it and the isotropic table's value at the innermost knot (0.7 A) with a count of any that are not positive. On CYS-CYS it reads 7.5e4 on CYS2-CYS2 under the old seeding against 864 under the new, with `V_iso` positive at 0.7 A in both.
- **A CPU job longer than about two hours does not run on the Mac** (user, 2026-12-30). It is sharded and submitted to midway2 `broadwl`. The 8.6 h first build and the 22 h rebuild of the CG-DM pair tables should both have gone to the cluster; the Mac is for smoke tests, single-pair checks and the test suite. Estimate wall time from one timed item before launching anything.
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

## 4. The reference-FF spline base (redesign)

### 4.1 One side-chain definition, and what the refactor moved (2026-12-28)
- `py/sidechain_cg.py` now holds the CG side-chain definition that both derivations read: the rotamer states and
  their conformers (ideal geometry at the library's chi1/chi2, chi3/chi4 at their wells, syn-pentanes left out,
  equal weights), the martini22 bead mapping, the CG bead and the frame it carries.
  `py/martini_build_tables.py` imports it instead of keeping its own copy. The conformer output is **bitwise
  identical** for all 18 residues with MARTINI side-chain beads (546 conformers).
- `py/dry_martini.py` now holds the published nonbonded form (potential-shifted LJ + reaction field,
  `epsilon_r = 15`, cutoff 1.2 nm), so the repo spells it once.
- **One float-level change, measured, not silent.** The cutoff was `PARTICLES_R_MAX_A * ANGSTROM_TO_NM` =
  `1.2000000000000002` nm and is now the published `1.2`. Rebuilding `parameters/ff_3.0/martini.h5` from the
  refactored builder moves 2,385 of 9,038,952 float32 entries of `sc_table/rotamer_full_energy_eup`, every one of
  magnitude `<= 7.3e-6 E_up` (the table's far tail at the cutoff), max `|dE| = 4.6e-13 E_up`. Every other dataset
  and attribute is bitwise identical. `parameters/ff_3.0/martini.h5` was **not** overwritten; the rebuild is in
  the session scratch.
- The CG bead is the state's heavy-atom centroid with its direction from CA to that centroid, and the azimuth
  reference axis is the backbone N-C vector made perpendicular to it. ff2.1's `rotamer_center_fixed` is a
  **trained** parameter (ConDiv fits `placement_fixed_point_vector_only`), so it cannot sit inside a physical
  reference table; the centroid mapping is fixed before any derivation, as F1 requires.
- **ALA and GLY have no martini22 side-chain bead** (dry MARTINI folds ALA's side chain into the backbone bead
  type). Their CG-DM pair free energy is therefore exactly zero, and the whole of ALA's side-chain packing would
  fall to the correction. This is a measured limitation of CG-DM as a parent, not of the pipeline.

### 4.2 CG-DM pair free energy: BU2 exposed checks (2026-12-28)
Dry MARTINI maps both the ARG head and the LYS head to the same `Qd` bead and acetate to `Qa`, so it gives
guanidinium-acetate and butylammonium-acetate **one and the same** association constant. On the `Qd-Qa` pair
(`py/cg_pair_dm.py`, at 303.15 K):

| convention | CG-DM | guanidinium-acetate (exp) | butylammonium-acetate (exp) |
| --- | --- | --- | --- |
| bound-state volume integral | 10.29 M^-1 | 0.37 | 0.31 |
| excess (Kirkwood-Buff) integral | 5.93 M^-1 | 0.37 | 0.31 |

- That is 16-28 times too associated, worse than ff99SB-ILDN/TIP3P's 12x (4.52 against 0.37, Debiec et al. 2014)
  and far outside BU2's factor-2 stopping rule (`upside3.md` 7.4).
- The two experimental constants differ by 19% and dry MARTINI cannot tell them apart at all, because its map
  gives both cations the same bead type.
- Reading: CG-DM's charged pairs are a strong, pair-specific error for the correction to absorb, and the
  magnitude of that correction is exactly the FF-alignment diagnostic of `upside4.md` Pillar 2.

### 4.3 The pair table cannot be cut at the engine's 7 A, and what the tail is (2026-12-28)
The CG bead is a centroid, so a centroid pair's physical cutoff is `1.2 nm + reach_A + reach_B`, the same
construction the hybrid's `/sc_table` already uses (its radial grid runs to 17.4 A). Measured on
`py/cg_pair_dm.py` at the most probable states, in kJ/mol (kT = 2.520), with the spread over every state pair
of the two residues and the spread over orientations at 9 A:

| pair | cutoff (A) | F(7 A) | F(9 A) | F(11 A) | state spread at 7 / 9 / 11 A | orientation sd at 9 A |
| --- | --- | --- | --- | --- | --- | --- |
| SER-THR | 12.2 | -0.73 | -0.15 | -0.02 | 0.005 / 0.001 / 0.000 | 0.011 |
| LEU-ILE | 12.7 | -1.47 | -0.30 | -0.05 | 0.007 / 0.001 / 0.000 | 0.003 |
| TYR-LEU | 14.2 | -4.29 | -0.89 | -0.15 | 0.072 / 0.017 / 0.004 | 0.172 |
| ARG-ASP | 14.7 | -3.77 | -2.66 | -0.50 | 0.493 / 0.308 / 0.211 | 0.907 |
| LYS-GLU | 15.1 | -3.74 | -2.67 | -0.52 | 0.035 / 0.101 / 0.102 | 0.993 |
| PHE-PHE | 15.2 | -6.95 | -1.39 | -0.24 | 0.118 / 0.028 / 0.006 | 0.287 |
| ARG-PHE | 16.2 | -4.58 | -1.12 | -0.19 | 0.350 / 0.096 / 0.015 | 0.506 |
| TRP-TRP | 17.8 | -10.96 | -4.49 | -0.66 | 0.301 / 0.182 / 0.028 | 1.292 |

Reading:
- **The tail is deep.** Cutting at 7 A would discard 4.3 kT of TRP-TRP, 2.8 kT of PHE-PHE and 1.5 kT of a salt
  bridge, a bare truncation of the kind AGENTS.md forbids.
- **The tail does not depend on the rotamer state.** The spread over every state pair is at most 0.49 kJ/mol
  (0.2 kT) anywhere past 7 A, against values up to 11 kJ/mol. The state resolution, and with it belief
  propagation, is a short-range matter.
- **The tail is nearly isotropic**, and least so for the aromatics and salt bridges: the orientational sd at
  9 A is 0.3-1.3 kJ/mol (0.1-0.5 kT) against means of 0.9-4.5 kJ/mol, and 0.003-0.17 for the small pairs.
- **So the cheap split is available.** Today's state-resolved angular table and belief propagation keep the 7 A
  cutoff; the tail past it becomes one residue-type-pair radial table on a longer pair list, outside belief
  propagation. The engine's knot counts are compile-time constants (`src/bead_interaction.h`:
  `N_KNOT_SC_SC 12`, `KNOT_SPACING 0.7`, hence exactly 7.0 A), so carrying the whole range inside today's
  kernel instead would mean 27 radial knots and a pair list 16 times longer, on a kernel that is 25% of a step
  beside belief propagation's 33% (`upside3.md` 7.4). That cost is why the split is worth measuring against.

### 4.4 BU3: only bounded forms are fittable, and the azimuths are what pays (2026-12-28)
Measured with `py/cg_pair_forms.py` on 50,000 poses per pair, fitted on half and read on the other half, the
residual as the fraction of the null model's relative entropy and as the Boltzmann-weighted RMS error in kT.
Raw results in `runs/cg_dm_bu3/`.

**An unbounded product form cannot be fitted at all here.** On TRP-ILE the forward relative-entropy fit left a
held-out residual of 6.3 (F2) and 11.2 (F3) of the null model's, against 0.12 and 0.11 on the half it was
fitted to: the fit had dug wells at poses it never saw. `upside3.md` 7.4 found this for F4; it is not F4's
property but every unbounded product's, and it gets worse with more products. Two changes together fix it:
- **the bound of F4b applied to every product form** (every angular table in [-1, 1] through its coefficients,
  which a cubic B-spline cannot leave), and
- **fitting on the symmetrised relative entropy `KL(p||q) + KL(q||p)`.** Forward KL alone is mode-seeking: it
  measures the model only where the reference has weight, so nothing in it charges a model for weight the
  reference does not have. The reverse term is exactly that charge and costs one more log-sum-exp.
With both, TRP-ILE's F4b goes to 0.022 held-out against 0.020 fitted, RMS 0.186 kT against F0's 0.753 kT.
Unbounded F2/F3 stay unusable under the symmetrised objective (20.97 and 70.41 held-out), so the bound is the
part that matters and the forms that go into a table are F0 and F4b.

**The intermediate rungs are not worth their cost.** Bounded F2b and F3b (three and four products, no
azimuths) left 0.332 and 0.206 of the null on TRP-ILE against F0's 0.204: within the noise of F0, and far from
F4b's 0.022. This repeats `upside3.md` 7.4's reading on the steric proxy, that three or four products in the
polar angles and the twist take at most 0.013 off what F0 leaves and only the azimuths cut it several-fold.

**Two more fitting points, both needed before any table is built.**
- The radial tables are pinned to zero at the cutoff by dropping the coefficients with support there. That is
  physically required (the free energy and its slope both vanish at the cutoff) and it also fixes the additive
  constant the relative-entropy objective would otherwise leave free.
- The distance is importance-sampled from a mixture of the orientation-averaged free energy and the
  uniform-in-volume density. Sampling it uniformly leaves TRP-TRP with 3.9% of 50,000 poses effective, too few
  for F4b's 768 coefficients; from `r^2 exp(-W_iso/kT)` it is 13.6%. That density alone, though, stops dead at
  the repulsive wall and leaves the core unfitted, which is 4.8; the mixture is what fixes it.

**Under CG-DM most pairs need nothing but F0**, because martini22 gives 14 of the 20 residues a single
side-chain bead and a one-bead pair is nearly isotropic: VAL-LEU, LEU-ILE and MET-LEU leave 0.005-0.011 of the
null under F0, at 0.05-0.06 kT. The forms matter for the six multi-bead residues (ARG, LYS, HIS, PHE, TYR,
TRP), where F0 leaves 0.14-0.26 at 0.14-1.96 kT.

### 4.5 Where to split short from long range, and what the long term costs (2026-12-28)
The tail's angular spread, measured as the standard deviation of the pair free energy over orientations at a
fixed centre-to-centre distance (kJ/mol; kT = 2.520):

| pair | 7 A | 9 A | 11 A |
| --- | --- | --- | --- |
| LEU-ILE | 0.022 | 0.003 | 0.001 |
| SER-THR | 0.054 | 0.011 | 0.003 |
| LYS-GLU | 0.445 | 0.993 | 0.284 |
| ARG-ASP | 0.546 | 0.907 | 0.247 |
| TYR-LEU | 0.704 | 0.172 | 0.041 |
| PHE-PHE | 1.033 | 0.287 | 0.061 |
| ARG-PHE | 1.887 | 0.506 | 0.113 |
| TRP-TRP | 1.898 | 1.292 | 0.215 |

An **isotropic** tail would therefore have to start at 11 A (0.11 kT of angular structure left) to be a fair
representation, and 11.2 A is 4.1 times today's pair volume on a kernel and a belief propagation that are 58%
of a step together. So the long-range term keeps its angular dependence and drops what the measurement says
is absent instead:

* **It is a residue-pair term, not a state-pair term.** Each residue carries one bead per rotamer state in
  the engine (86 beads over the 20 types; ubiquitin's 76 residues give 296), so today's kernel runs over
  state pairs: an ARG-ARG residue pair is 36 bead pairs. The tail carries at most 0.2 kT of state dependence
  anywhere past 7 A, so one prior-averaged bead per residue serves it, and belief propagation never sees it.
* **It keeps F0's angular form** on that bead, so the 0.1-0.75 kT of angular structure at 7-9 A stays in the
  model rather than being averaged away.
* **Cost.** At the largest physical cutoff, 17.8 A, the tail's pair volume is 16 times today's but it runs one
  bead pair per residue pair where today's runs about 36 for the large residues, so it is a fraction of
  today's side-chain pair work and adds nothing to belief propagation.
* **What the split cannot carry**, and what must be measured on the built tables: the state dependence of the
  tail (<= 0.2 kT) and F0's own residual on the prior-averaged bead past the split.

### 4.6 BU3 on CG-DM: F0 against F4b, 16 pairs (2026-12-28)
`runs/cg_dm_bu3/bu3_screen.txt`, 50,000 poses per pair at the most probable states, fitted on half under the
symmetrised relative entropy and read on the other half. The residual that decides is the Boltzmann-weighted
RMS error in kT; the fraction of the null model's relative entropy is given beside it.

| pair | MARTINI beads | F0 RMS (kT) | F4b RMS (kT) | F0 of null | F4b of null | ESS |
| --- | --- | --- | --- | --- | --- | --- |
| ASP-ASN | 1,1 | 0.025 | 0.009 | 0.010 | 0.001 | 24,973 |
| ILE-ILE | 1,1 | 0.045 | 0.034 | 0.008 | 0.006 | 24,967 |
| LEU-ILE | 1,1 | 0.046 | 0.039 | 0.009 | 0.021 | 24,951 |
| MET-LEU | 1,1 | 0.058 | 0.055 | 0.004 | 0.004 | 24,621 |
| VAL-LEU | 1,1 | 0.078 | 0.076 | 0.012 | 0.013 | 24,934 |
| SER-THR | 1,1 | 0.089 | 0.049 | 0.068 | 0.021 | 24,891 |
| ARG-LEU | 2,1 | 0.151 | 0.113 | 0.135 | 0.050 | 23,752 |
| LYS-VAL | 2,1 | 0.155 | 0.050 | 0.054 | 0.007 | 23,812 |
| ARG-ASP | 2,1 | 0.178 | 0.113 | 0.019 | 0.008 | 23,600 |
| LYS-GLU | 2,1 | 0.179 | 0.106 | 0.061 | 0.026 | 23,605 |
| ARG-PHE | 2,3 | 0.568 | 0.364 | 0.245 | 0.097 | 19,088 |
| TYR-LEU | 3,1 | 0.654 | 0.576 | 0.206 | 0.170 | 18,545 |
| TRP-ILE | 4,1 | 0.786 | 0.190 | 0.207 | 0.022 | 18,196 |
| HIS-HIS | 3,3 | 1.401 | 0.422 | 0.369 | 0.074 | 15,434 |
| PHE-PHE | 3,3 | 1.441 | 0.431 | 0.164 | 0.029 | 10,115 |
| TRP-TRP | 4,4 | 3.474 | 1.273 | 0.496 | 0.174 | 3,740 |

Reading:
- **The residual tracks the MARTINI bead count, not the residue's size.** Every one-bead pair is already
  within 0.09 kT of F0, whatever its chemistry, because one bead against one bead is nearly isotropic. ARG
  and LYS, the first candidates on `upside3.md` 7.4's geometric screen of the all-atom shape, need little
  here: martini22 gives them two beads in a nearly straight line.
- **The aromatics are where F4b pays**, by a factor of 2 to 4: TRP-ILE 0.786 to 0.190 kT, PHE-PHE 1.441 to
  0.431, HIS-HIS 1.401 to 0.422, TRP-TRP 3.474 to 1.273.
- **TRP-TRP keeps the largest residual under every form** (1.27 kT), and has the lowest effective sample size
  (3,740), so it is the pair to re-measure at more poses before its table is built.
- **TYR-LEU is the exception to the pattern**: three beads against one, F0 at 0.654 kT and F4b only 0.576,
  where TRP-ILE at four against one falls to 0.190. Its held-out residual is also more than twice its fitted
  one (0.170 against 0.075), unlike the other aromatics. Unexplained; it is a measurement to repeat before
  TYR's form is fixed.

### 4.7 The form map: all 171 CG-DM type pairs against the 0.25 kT cut (2026-12-28)
F0 fitted to every pair of the 18 residues dry MARTINI gives a side-chain bead (`runs/cg_dm_bu3/f0_all_*.txt`,
50,000 poses each, most probable states). **55 of the 171 pairs, 32%, leave more than 0.25 kT and take F4b.**

Worst pairs, F0's Boltzmann-weighted RMS residual in kT: TRP-TRP 3.24, TRP-TYR 2.99, TYR-TYR 2.51, PHE-TRP
2.38, HIS-TRP 2.03, PHE-TYR 1.91, HIS-TYR 1.73, PHE-PHE 1.45, HIS-PHE 1.20, HIS-HIS 1.19, then PRO-TRP 1.12
and CYS-TRP 1.09.

Pairs over the cut, by residue (of its 19): TRP 17, TYR 17, PHE 16, HIS 15; every other residue 4 or fewer,
and those four are its four aromatic partners. GLU has none (worst 0.23), ASN and ASP one each, GLN three.

- **The map is "either partner is an aromatic".** TRP, TYR, PHE and HIS are exactly the residues martini22
  gives three or four beads, and a ring's shape is what the azimuths carry. Nothing else in the CG-DM table
  needs more than today's form, including ARG and LYS, whose two beads are nearly collinear (median 0.165 and
  0.134 kT, worst 0.74 and 0.90, both against an aromatic).
- Median residual per residue runs 0.028 kT (GLU) to 0.827 kT (TRP), so the split is sharp rather than a
  continuum with an arbitrary line through it: every residue is either an aromatic with a median near or
  above the cut, or a non-aromatic with a median at a tenth of it.

**Superseded as a map by 4.15.** The screen is sound as a screen, but its criterion is the residual
weighted by the reference's own Boltzmann factor, which 4.14 shows cannot see the repulsive side of the
fit. The aromatics it finds are real and the map it misses is the charged pairs.

### 4.8 Two defects in the fit, both invisible to the held-out residual (2026-12-28)
A table whose held-out relative entropy is excellent can still carry a deep artificial basin, and 4.6 and 4.7
were measured before this was found. The held-out residual cannot see it: that residual is Boltzmann-weighted
by the reference, so it is near blind exactly where the reference is repulsive, which is where a bad fit puts
a well. The direct measure is `false_well_depth_kt` in `py/cg_pair_forms.py`: how far the fitted table's
deepest basin lies below the free energy's own deepest basin, over poses drawn uniformly in the pair volume.
It compares minima rather than poses, so the hard core, where the reference reaches 1e10 kT and no finite
table can or should follow it, stays out of the measure.

**Defect 1: F0 is unbounded, so today's engine form digs wells too.** 4.4 bounded the multi-product forms and
left F0 alone, since one product cannot beat its own radial table by more than its angular tables' scale. It
can: scanning the 171-pair F0 map for a held-out residual far above the fitted one found 6 pairs, worst
GLU-TRP at 1500 of null against 0.27 fitted, and the direct measure put ASN-TRP's F0 table 156 kT below the
true minimum at 3 A. Bounding F0 as well ("F0b") removed 4 of the 6 and took ASN-TRP's basin to none, at no
runtime cost, since the engine reads coefficients and does not care about their range. **The bound is a gauge
fix and not a restriction**: `A1 A2 V = (A1/m1)(A2/m2)(m1 m2 V)`, so bounded and unbounded span the same
functions. What it removes is the fit's escape route, an angular table made huge at an angle that is rare at
some radius while its radial table stays moderate.

**Defect 2: the importance sampler starved the core.** Drawing the distance from `r^2 exp(-W_iso/kT)` (4.4,
the fix for F4b's effective sample size) draws nothing from the repulsive wall: for LEU-ILE no pose of 20,000
falls below 4.1 A. Both directions of the symmetrised objective are blind to a pose that is not in the sample,
so the table was free there, and bounded F0b still put a **19 kT basin at 4.0 A** while reporting a held-out
residual of 0.019 of null and an RMS error of 0.066 kT. The fix is a mixture proposal, 80% from
`r^2 exp(-W_iso/kT)` and 20% uniform in the ball, with the mixture density in the importance weight so the
estimator stays exact.

Both fixes together, on the five pairs that showed the defect (false-well depth in kT, negative meaning the
table's minimum sits above the truth's):

| pair | F0, tilted sample | F0b, tilted sample | F0b, mixture sample | held-out, of null |
| --- | --- | --- | --- | --- |
| LEU-ILE | +22.6 @ 4 A | +18.9 @ 4 A | **-0.08 @ 5 A** | 0.019 -> 0.005 |
| ASN-TRP | +156.4 @ 3 A | -0.18 @ 6 A | **-0.15 @ 7 A** | 0.191 -> 0.192 |
| ASN-TYR | +0.57 @ 5 A | +0.18 @ 5 A | **-0.15 @ 6 A** | 0.463 -> 0.210 |
| GLU-TRP | +1.08 @ 4 A | -0.17 @ 7 A | **-0.15 @ 6 A** | 0.585 -> 0.223 |
| LEU-LEU | -0.07 @ 5 A | -0.08 @ 3 A | **-0.06 @ 5 A** | 0.012 -> 0.008 |

The mixture costs almost nothing: LEU-ILE's effective sample size goes from 9,975 to 9,857 of 20,000.

**The rule this leaves.** Every table that goes into a force field is fitted bounded, on a proposal that
reaches every distance, and carries its false-well depth beside its residual. A residual alone is not evidence
that a table is safe to simulate with.

### 4.9 The fit's basis is the engine's spline, not an approximation of it (2026-12-28)
4.4 to 4.8 were fitted on a scipy B-spline whose knots spanned the pair's own cutoff, so its spacing drifted
between 0.70 and 0.78 A and its end conditions were imposed by dropping coefficients. That is not the table
the engine evaluates, so neither the residual nor the coefficients transferred. `py/cg_pair_forms.py` now
carries the engine's own convention, read out of `src/spline.h` and `src/bead_interaction.h`:

- **Uniform cubic B-spline, coefficient `j` centred at `x = j`, defined on `x` in [1, count - 2].** The
  centres follow from the two clamp formulas, `(c[0] + 4 c[1] + c[2]) / 6` at `x = 1` and the same over the
  last three at `x = count - 2`, which are the cardinal basis at a knot. Checked against a scalar transcript
  of `deBoor_value_and_deriv`: agrees to 6.5e-10, and the clamped design matrix to 1.8e-15 over [0, 8] A.
- **Radial: `x = r / 0.7`, clamped flat outside [0.7 A, (count - 2) x 0.7].** A 7.0 A cutoff is 12
  coefficients, which is `N_KNOT_SC_SC`.
- **Cosine: `x = (cos + 1)(count - 3)/2 + 1`,** so [-1, 1] covers exactly [1, count - 2] and all 15
  coefficients are free.

**The end conditions are constraints, not dropped coefficients, and ff2.1 already carries them exactly.** A
radial table that vanishes in value and slope at the cutoff needs `c[-1] = c[-3]` (slope) and
`c[-2] = -c[-3]/2` (value); the left clamp needs `c[0] = c[2]` for a continuous derivative. Every one of the
400 shipped `pair_interaction` tables in `parameters/ff_3.0/sidechain.h5` satisfies all three to the bit, and
a shipped table round-trips through the free parameterisation with zero error. Tying the coefficients rather
than zeroing them is what keeps the table's full 7.0 A range: zeroing the last three would end it at 6.3 A.
A 7 A radial table therefore has 12 stored coefficients and 9 free ones.

**The sample is drawn to the form, not to a fixed count.** The relative entropy lives on the uniform-pose
measure over a ball that reaches 18.2 A for TRP-TRP, while that pair's Boltzmann weight sits in a narrow set
of contact orientations: 20,000 poses leave an effective sample of 670 against F4b's 714 free parameters.
`diagnose_pair` now measures the effective size on a first batch and redraws to 8 times the parameter count,
which the effective size reaches linearly. TRP-TRP grows to 80,000 poses and an effective 11,183, and its
F4b fit goes from held-out 0.171 against 0.107 fitted to 0.145 against 0.124. One-bead pairs are untouched:
LEU-ILE's effective sample is 98.6% of its poses.

### 4.10 Where the long-range table can end (2026-12-28)
`py/cg_pair_tail.py`, on the prior-merged residue beads, 400 orientations per 0.7 A shell, reporting for each
pair the shortest distance past which no pose of any outer shell exceeds 0.05 kT in magnitude
(`runs/cg_dm_tail/truncation.txt`).

Over the 171 pairs the truncation distance runs 7.8 A to 16.9 A, median 10.6 A. Cumulatively: 9.1 A covers
23 pairs, 11.2 A covers 90, 12.6 A covers 119, 14.0 A covers 151, 15.4 A covers 168, **16.9 A covers all
171**. The longest are TRP-TRP 16.9, PHE-TRP and TRP-TYR 15.5, then ARG-GLU, ARG-TRP, HIS-TRP, LYS-TRP,
PHE-PHE, PHE-TYR and TYR-TYR at 14.8, and ARG-ASP and ASP-LYS at 14.1: the aromatics and the salt bridges,
the same two families as everywhere else in this table.

The merged support, where the free energy is exactly zero, is far longer than any of these (24.6 A for
TRP-TRP), so truncating at the measured distance rather than the support saves a factor of 3 in pair volume
and throws away nothing above 0.05 kT. On the engine's knot grid the one cutoff that covers every pair is
**17.5 A, 27 coefficients**.

One thing this measure does not settle: it bounds the error of one pair, and a protein sums many. TRP-TRP's
orientation-averaged free energy is still -0.32 kT at 13 A and -0.002 kT at 17 A, so 17.5 A is safe summed
as well as per pair, but a shorter cutoff must be judged on a structure, not on this table.

### 4.11 How the long-range term has to be fitted, and what it is worth (2026-12-28)
The split is `E_pair = L(merged pose) + V_short(state pose)`, so the question each variant has to answer is
the Boltzmann-weighted RMS of the state-resolved free energy left **past 7 A between state beads**, where
`V_short` is zero and `L` is the whole model. Truncating at 7 A, today's engine, is the baseline to beat.

| pair | truncate at 7 A | **pooled, past 7 A** | merged F, full range | merged F, from 3.5 A | merged F, from 5.6 A |
| --- | --- | --- | --- | --- | --- |
| TRP-TRP | 3.011 | **1.539** | 1.106 | 2.319 | 3.444 |
| PHE-LEU | 0.620 | **0.362** | 0.480 | 0.473 | 0.896 |
| ARG-GLU | 0.897 | **0.281** | 0.266 | 0.283 | 0.554 |
| ASN-SER | 0.054 | **0.047** | 1.239 | 0.802 | 0.305 |
| LEU-ILE | 0.171 | **0.051** | 0.084 | 0.383 | 1.174 |

**Only the pooled fit never makes a pair worse.** Every variant that targets the merged bead's own free
energy wrecks ASN-SER, turning a 0.054 kT tail into a 1.2 kT error, and that is not a quirk of one pair: a
merged free energy is a log-sum-exp over state pairs, so it follows whichever state pair is most attractive
at that merged pose. Where the real tail is weak, that bias is the entire signal. Pooling the state pairs'
own free energies at their Dunbrack priors and fitting `L` to them as a function of the merged pose makes
the relative entropy itself find the part they share.

**The fit has to be restricted to the range the term acts over.** Pooled over all poses the objective puts
its weight on the contact wells, which differ from one state pair to the next and which no function of the
merged pose can follow; that fit left 3.6 kT past 7 A on TRP-TRP and 4.7 kT on PHE-LEU, both worse than
truncation. Restricted to poses past 7 A it has nothing to chase but the tail.

**A start radius cannot close the seam, so the table spans the full range.** The two terms read different
beads, and a state's bead sits up to 3.76 A from the merged one (TRP 3.76, TYR 3.61, PHE 3.21, HIS 2.62,
down to THR and VAL at 0.60), so a pose at 7 A between state beads can put the merged beads at any
separation at all. There is no positive start radius that covers every pose the short table does not. The
table instead runs the whole way in and learns, from the poses in its own sample whose state beads are far
apart while the merged beads are close, to stay near zero there.

**The long table stays F0b.** F4b on the merged bead takes TRP-TRP from 1.542 to 1.492 and PHE-TYR from
0.627 to 0.620: nothing. What is left past 7 A is state blindness, not an angular form the merged bead could
carry, so the richer form would buy 0.05 kT for 795 coefficients per pair on a pair list 15.6 times the
volume of the short one.

What this leaves: the long-range term removes half to two thirds of the tail error on the pairs that have
one (TRP-TRP 3.01 to 1.54, PHE-TYR 1.03 to 0.63, ARG-GLU 0.90 to 0.28, LEU-ILE 0.17 to 0.05) and costs
nothing on the pairs that do not. TRP-TRP's remaining 1.5 kT is the largest single error in the build and is
the price of one state-blind table past 7 A.

### 4.12 The built force field, and the one defect the fit cannot see (2026-12-29)

The build ran 2026-12-28 16:48 to 12-29 01:25, 8 h 37 min over 9 shards, 3,570 state-pair fits and 171
long-range fits, no error in any log. The merge checks completeness before it writes anything, and every
shard's table survives it bit for bit.

**What the fits reported**, over all 3,570:

| residual | median | p90 | p99 | max |
|---|---|---|---|---|
| long fit, held-out fraction of null | 0.415 | 0.543 | 0.670 | 0.728 |
| long fit, RMS kT | 0.069 | 0.493 | 1.354 | 1.686 |
| total, held-out fraction of null | 0.103 | 0.265 | 0.483 | 0.733 |
| total, RMS kT | 0.162 | 0.626 | 1.413 | 1.724 |
| what is left past 7 A, RMS kT | 0.075 | 0.544 | 1.411 | 1.970 |

F0b's total RMS has median 0.095 and max 0.606 over 2,388 fits; F4b's has median 0.464 and max 1.724 over
1,182. F4b is not the worse form: it went to the aromatics, whose state-blind tail past 7 A is the hard
part, and the worst 11 state pairs of the 3,570 are all TRP-TRP or PHE-TRP.

**The tables were then checked against their own derivation, independently of the fit**: 20,000 fresh
uniform poses per bead pair, the h5 coefficients evaluated through the engine's spline against
`cg_pair_dm.pair_free_energy_kj_mol`, 3,570 pairs in under three minutes on 9 processes. The RMS
distribution reproduces the logs (median 0.162, p90 0.626, p99 1.435, max 1.818), so what the fits
reported does describe what is stored.

**It also found a defect the held-out residual cannot see: three Glu/Asp-Lys pairs carry a false well of
11 to 20 kT at contact.**

| bead pair | false well, kT | at r | fitted RMS, kT | deepest reference pose, kT |
|---|---|---|---|---|
| GLU3-LYS0 | 20.30 | 3.33 A | 0.530 | -2.180 |
| ASP1-LYS0 | 15.07 | 2.85 A | 0.527 | -2.180 |
| GLU2-LYS0 | 10.95 | 3.17 A | 0.526 | -2.089 |
| ASP3-LYS2 | 2.13 | 2.96 A | 0.316 | -2.159 |

The RMS is unremarkable because the reference is repulsive at 3 A and those poses carry almost no
Boltzmann weight in the measure the objective is defined on. The model's own minimum is there, which is
where a simulation would go. This is the third instance of the pattern in 4.8: every term in the objective
is weighted by the reference, so a model that invents attraction where the reference is repulsive is
invisible to it, and only a direct comparison of minima finds it. ARG-ASP and ARG-GLU are clean (0.29 kT
worst of 72 bead pairs), so it is the lysine amine against a carboxylate at contact, not salt bridges as
such. The other 56 wells over 0.5 kT sit at 4 to 7 A and reach 1.19 kT.

**Lesson: a form that is not linear in its coefficients has no single unit factor.** The first pass of the
audit reported errors of 300 to 700 kT on a dozen pairs and a 49 kT false well, all of them an artifact of
the check itself. `E = V_iso(r) + V_ang(r) A1(c1) A2(c2)` is cubic under a uniform scaling of the stored
coefficient vector, so converting a table from E_up to kT by scaling the energy it returns is not the same
as scaling its coefficients: the product term comes out short by the square of the factor, here
0.942^2 = 0.887. On a well-conditioned table that is a fraction of a kT and would have passed unnoticed;
on the pairs whose isotropic and product radial tables are large and nearly opposite (ILE1-PRO0 holds
+44,143 and -44,140 kT, which cancel to a few kT) it is thousands of kT. Convert the coefficients, never
the energy. The near-cancellation itself is a real property of the F0b fit, not a defect: the angular
tables saturate at +-1 and leave only `V_iso + V_ang` determined, so the optimiser wanders along that flat
direction. The stored tables reproduce the reference, but the C++ engine evaluates in float32, where
cancelling two 4e4 numbers leaves about 0.004 E_up of resolution in the energy and a comparable loss in
the force. That has not been measured and belongs in M1.6.

### 4.13 The contact shell was never sampled, and what the gate had to become (2026-12-29)

**The defect.** The proposal in `sample_poses` mixed the orientation-averaged free energy with a density
uniform *in volume*. Uniform in volume reaches every distance but populates none: on a 15 A ball it sends
1.2% of that fraction inside 3.5 A, which left 73 poses of 30,000 below 3.5 A. That is enough to hold the
isotropic radial table down, which is what 4.8 needed, and nowhere near enough to fix 30 angular
coefficients at contact. For GLU3-LYS0 the sample held 35 poses in the 3.0 to 3.5 A shell, the reference
there is at least +3.8 kT, and the fit put its model at -1.9; for ASP1-LYS0, -14.7.

**The fix** is a third mixture component, uniform in `r` over the short table's own range, and nothing
else: same pose count, same objective, same forms. The importance weight carries the proposal change, so
the estimator stays exact, checked against 400,000 uniform poses (`E[exp(-r/3)]` agrees to 5.2e-4
relative, `P(r < 5 A)` to 1e-2 on a 3.5% event). The 3.0 to 3.5 A shell goes from 57 poses to 685 of
60,000, and the deep wells go with it, at no cost in accuracy:

| residue pair | worst false well before | after | median RMS before | after |
|---|---|---|---|---|
| GLU-LYS | 224 kT | 0.47 | 0.421 | 0.420 |
| ASP-LYS | 519 kT | 0.52 | 0.412 | 0.416 |
| ASN-MET | 13.4 kT | 0.04 | 0.054 | 0.054 |
| SER-SER (control) | 0.02 kT | 0.04 | 0.057 | 0.056 |

**The gate had to be rebuilt three times, and the order of failures is the lesson.**

1. *Sampling the poses* (`false_well_depth_kt`) misses a narrow well. Over six audit seeds on one table,
   GLU3-LYS0's basin read anywhere from 2.9 to 17.7 kT and ASP3-LYS2's 14 kT basin read 2.1 kT. It is
   sharp only when there is nothing to find (SER1-SER1 spread 0.01 kT over the same six).
2. *Bounding the table* is exact for F0b and useless for F4b. `table_energy_floor_kt` scans `r` and takes
   each angular table's interval, which is tight for one product; for F4b's eight products, which share
   the five angular coordinates, minimising each alone flagged all 1,182 tables. A first version took
   each table's largest magnitude instead of its interval and was worse than useless: it claimed basins
   of 5,677 kT where a 400,000-pose search of the named shell found +471 kT. These tables saturate near
   +-1 with one sign, so their product never approaches -1.
3. *Minimising the model and reading the reference at the pose it picks* is the gate that decides. The
   model is cheap, so the pose space can be covered densely and the reference evaluated once, and the
   answer comes with a witness pose. It is the only one of the three that found the full depth:
   ASP1-LYS0's basin is 519 kT, not the 15 kT the sampled audit reported, because the model sits at
   -22.7 kT where the true free energy is +496.

A direct minimiser over the six pose coordinates was written to check F4b and reproduces the exact F0b
answer to 0.03 kT. One trap is worth recording: a periodic basis written as `min(offset, count - offset)`
goes negative as soon as its argument leaves one turn, and the cubic piece then runs away. Under an
optimiser with a free azimuth that reported model energies of -7e14 kT, which no bounded product of
tables can reach. Wrap the argument first.

**What the gate then found, over all 3,570 tables**, was a median false well of 0.23 kT, p90 1.10, 34
bead pairs over 2 kT at the 7 A seam and about 170 aromatic pairs reported as over-binding by 1 to 3 kT
at contact. Those last two numbers are not errors a simulation feels, and 4.14 replaces them: the depth
at the model's favourite pose is an upper bound on the error, not a measure of it, and on a narrow cone
it overstates by three orders of magnitude. The gate itself stays worth keeping for what it is, a search
with a witness, and it is what found the Lys wells; it is no longer what the force field is judged on.

### 4.14 The gate was measuring the wrong thing, and what the right one says (2026-12-29)

**A depth at the model's own favourite pose is not an error.** 4.13's gate minimises the model over
400,000 poses and reads the reference at the pose it picks. That answers "what does the table allow
somewhere", which is the right question for a well that would trap a simulation, and the wrong one for
everything else: a table that is flat where the reference has a narrow repulsive cone scores as badly as
one with a real basin. ASN0-MET2 is the clean case. Its pre-repair table reads 13.4 kT on that gate and
0.004 kT in the potential of mean force, because the cone it fails to forbid carries no weight. The two
defects carried in `plan.md` as blockers, the 7 A seam at 20 kT and the aromatics' 1 to 3 kT
over-binding, were both this artifact.

**The two statistics that do measure it** are now `py/cg_pair_gate.py`, over 0.35 A shells in the state
beads' separation, 4,000 uniform orientations each:

- `W(r) = -kT ln <exp(-E/kT)>` over orientations, the potential of mean force, which sets the pair's
  radial distribution. Converged in this sample to 0.04 kT at the minimum and 0.08 kT elsewhere (2,000
  against 16,000 poses per shell, two seeds).
- `p_clash(r)`, the fraction of orientations above 10 kT, the repulsive side of the same sample.

The gate is sensitive to the thing it replaced. Run on the pre-repair tables, the model's PMF sits
**25.1 kT below** the derivation at 2.97 A for ASP1-LYS0, 19.8 for ASP3-LYS2 and 23.5 for GLU3-LYS0: a
real well shows up in `W` at full depth. ASN0-MET2's does not, because it was never there.

**The shipped force field, all 3,570 bead pairs.** Error in `W` at each pair's own radial minimum:
median 0.021 kT, p90 0.172, p99 0.391, worst 0.631, and 9 pairs over 0.5. Error at the model's own PMF
minimum: worst **-0.21 kT**, so there is no spurious well anywhere in the force field. What is left is
one systematic error, always in the repulsive direction and always at 3.3 to 4.4 A: median 0.63 kT, 884
pairs over 1 kT, 178 over 2, 21 over 3, worst 4.66 kT (ARG1-ARG3), concentrated on ARG-ARG and on the
polar-TRP pairs.

**That error is the form, and better sampling makes it worse.** At 3.67 A the derivation forbids 57% of
ARG3-ARG3's orientations outright and leaves the other 43% at about +4 kT. F0b is `V_iso(r) +
V_prd(r) A1 A2` with both angular tables bounded in [-1, 1], so the deepest cone it can carve is as wide
as a product of two one-dimensional functions, and the fit compromises by lifting the whole shell. The
contact component of 4.13 puts ten times more poses in that band, so the compromise is struck on better
data and comes out worse, not better:

| ARG-ARG bead pair | shipped, old sampler, F0b | rebuilt, contact sampler, F0b | rebuilt, F4b |
|---|---|---|---|
| ARG3-ARG3 | 2.77 | 5.45 | **1.34** |
| ARG1-ARG3 | 4.66 | 5.51 | **1.16** |
| ARG5-ARG5 | 3.19 | 5.06 | **1.21** |
| ARG1-ARG2 | 2.78 | 4.51 | **0.75** |
| ARG0-ARG0 | 2.37 | 2.36 | **0.45** |

(largest error in `W` over the visited range, kT). The PMF minimum does not move in any of them. The
form, not the sample and not the objective, is what binds, and the 0.25 kT cut that put ARG-ARG on F0b
was a Boltzmann-weighted residual, blind where the reference is repulsive, for the third time after 4.8
and 4.13.

**The long-range table carried a cohesion bias, and the objective was why.** Either relative entropy
weights a pose by one isolated pair's own Boltzmann factor there. For a term whose range is 17.5 A that
is the wrong measure by the length of the tail: TRP-TRP's contact shell outweighs its 11 A shell by
`exp(5.6)` per pose, so the fit matched the well it never carries and read the tail as noise, leaving
TRP0-TRP0 **1.0 kT too attractive from 9 to 12 A**. In a protein the measure is the opposite way round,
because the number of side-chain pairs at a separation grows as its shell does and almost every pair is
in the tail. Refitting on the mean square error over uniform poses past 7 A, the same tables, the same
forms, the same pose budget:

| state pair | RMS past 7 A, old / new | shell-weighted mean error, old / new |
|---|---|---|
| TRP0-TRP0 | 0.995 / 0.995 | **-0.138** / **-0.017** |
| TRP0-TRP5 | 0.904 / 0.925 | -0.126 / -0.004 |
| PHE0-PHE0 | 0.533 / 0.527 | -0.040 / -0.011 |
| ARG1-ASP1 | 0.412 / 0.414 | -0.025 / -0.013 |
| SER1-THR1 | 0.051 / 0.023 | +0.031 / -0.003 |
| ARG3-ARG3 | 0.157 / 0.158 | +0.002 / +0.003 |

The RMS does not move; the *signed* part of it goes to zero, and that is the part that accumulates. A
pose sample uniform in the ball already carries the `r^2` of the shell, so the shell-weighted mean is
the error in the energy one residue reads from a uniform environment, per neighbour in the table's
range. At 40 neighbours, TRP's -0.138 kT per pair is 5.5 kT of spurious cohesion and the new fit leaves
0.7. Least squares on a measure drives the mean residual on that measure to zero; relative entropy does
not, which is the whole of the difference.

**Lessons.**

- **Judge a table by a thermodynamic average, not by its argmin.** The pose where a model is deepest is
  a witness for a well, nothing more. Convert it into an occupancy before calling it an error: a cone
  that carries `exp(-W)` of nothing costs nothing.
- **Fit on the measure the term is used on.** Relative entropy is the right objective for a table whose
  range is the pair's own well and whose energies are unbounded; it is the wrong one for a tail, where
  it discards the only poses a protein actually populates.
- **A criterion weighted by the reference cannot select for the repulsive direction.** Three defects in
  this build came from that one property, in the sampler (4.8), in the false-well audit (4.13) and in
  the form map (here). When a choice has a repulsive side, measure it with something that does too.

### 4.15 The form map the PMF gate chose (2026-12-29)
Every one of the 171 type pairs was rebuilt on F0b so that the gate reads each on the same footing
(`runs/cg_dm_f0b`, 3,570 bead pairs, 9 processes, 5.0 h), then gated (`runs/cg_dm_f0b_gate`, 10 min).
**72 of the 171 residue pairs, 1,830 of the 3,570 bead pairs, are over the user's 1.5 kT cut and take
F4b.** The gate's `W_max` over the visited range runs median 0.770, p90 3.856, p99 7.212, max 17.381.

The map is wider than 4.7's and differently shaped. PHE, TRP and TYR each take all 18 of their partners
and HIS takes 11; **13 pairs over the cut have no aromatic partner at all**, and each of those is a pair
of charged or sulfur-bearing side chains: ARG with ARG, ASP, CYS, GLU, LEU, LYS, MET and PRO, then
ASP-LYS, CYS-CYS, GLU-LYS, LYS-LYS and MET-MET. A reference-weighted residual cannot see them because
their whole F0b error is in the repulsive direction, which is where that weight goes to zero.

**What F4b buys, measured on the tables that already had it.** The shipped file built 1,110 of these bead
pairs as F4b and 720 as F0b, so the rebuild is a controlled comparison of the two forms on the same pairs:

| bead pairs | `W_max` as F4b | `W_max` as F0b |
|---|---|---|
| the 1,110 shipped as F4b | median 0.871, p90 1.431, max 4.00 | median 2.862, p90 5.605, max 17.381 |
| the 720 shipped as F0b | (not built) | median 1.222, p90 2.654, max 5.524 |

TRP4-TYR1 is the extreme: 1.399 kT as F4b, 17.381 as F0b. The second row is the part of the map 4.7
missed, and the ARG-ARG test in 4.14 is what says F4b carries it too (4.66 to 1.16, 5.45 to 1.34).

**The long-range fix holds in production.** Over all 171 pairs the long table's signed mean error on the
uniform-pose measure is median 0.000 kT and never exceeds 0.006 in magnitude, against the -0.138 kT that
4.14 measured on TRP-TRP under the old objective. Its RMS is median 0.056, p90 0.263, max 0.605 kT.

**Two numbers in the build log that do not mean what they look like.** `total held-out` is a ratio of
one-sided relative entropies whose denominator is the reference's own distance from the pose sampler, so
it blows up when that denominator is small rather than when the fit is bad: ARG1-ARG2 scores 49.77 at an
RMS of 0.228 kT. And `rms_kt` is Boltzmann-weighted, so it reads 0.228 kT on a bead pair the gate puts
4.5 kT too repulsive. Neither column decides anything; the gate does.

**11 false wells**, all inside the over-cut set and all to be rebuilt: ARG0-ARG5 at -16.2 kT and
ARG1-ARG2 at -12.8 (both at 3.68 A, just inside the 7 A cutoff where the radial end conditions pin the
table to zero), TRP0-TRP3 at -5.7, then eight at -0.3 to -0.4 (HIS-PRO1 for all five HIS states, PRO1 with
TYR0 and TYR1, ARG0-LYS0). The shipped mixed-form file had none below -0.5, so these are F0b's doing on
pairs it should not have been carrying.

### 4.16 Four defects in the built tables, and what each one measures (2026-12-30)
An independent audit of the M1 code and of `parameters/cg_dm/sidechain_pair.h5` reported four defects in
the tables and five smaller ones in the tooling. Every one reproduced. The F4b build then running was
stopped at 310 of its 1,830 fits and discarded, because all four are baked into whatever a fit writes.

**1. The unit conversion scaled the angular tables.** `cg_pair_build.py` multiplied the whole flattened
coefficient vector by `kbt/kj_per_eup = 0.942`, including the angular tables, which are dimensionless and
bounded in [-1, 1]. The form is linear in the radial coefficients and multilinear in the rest, so a
uniform factor gives `lambda V_iso + lambda^3 V_prd A1 A2` on F0b and `lambda^6` on F4b's six-table
products instead of the `lambda E` intended: every F0b angular product 11.3% short, every F4b product
25.8% short. `cg_pair_gate.py` divided the whole vector back by the same factor, which is exactly
self-consistent with the fit and says nothing about the file, which is why 3,570 gated pairs never showed
it. Read as an engine would read it, ILE1-PRO0 is off by **1,111 E_up at the median pose** and ASN4-HIS3
by up to 11,766. The two defects compound: the error is proportional to the radial coefficients, which
defect 4 had sent to 10^5.

**2. F4b's azimuth was undamped at the poles.** An azimuth is the angle of the line about a bead's own
direction, so at `cos_polar = +-1` the line is the axis and the angle does not exist; `arctan2` there is
the ratio of two vanishing components and its Cartesian gradient grows as `1/sin(theta)`. Sweeping
`azimuth_a` at `cos_polar_a = +1` and 3.5 A, across poses that are one geometry, moved the shipped tables
by **20.8 kT on PHE0-PHE0** (`|dE/dphi| = 12.2 kT/rad`), 9.4 on TYR0-TYR0, 8.6 on TRP0-TRP0. That is a
discontinuous energy and an unbounded force, so it blocks MD rather than degrading it. Multiplying the
azimuth factor by `sin^2(theta)` removes it: the azimuth's derivative then enters as `sin(theta) dP/dphi`.
A rebuilt table now has exactly zero azimuth dependence at the pole and 0.002 kT at `cos_polar = 0.99`.

**3. Homotypic pairs were fitted asymmetrically.** For two identical beads `E(i,j)` must equal `E(j,i)`,
and `check_compatible` in `src/interaction_graph.h` enforces it: it loops over every type pair including
`nt1 == nt2`, where both pointers are the same table, so it requires `A1 == A2` and throws
`bad angular match` otherwise. The engine would have **refused the parameter set**. 53 of 60 F0b and all
24 F4b homotypic tables had `max|A1 - A2| > 0.01`, worth up to 22.8 kT between the two orders of
PHE0-PHE0. Sharing the tensor makes the symmetry exact; the rebuilt tables agree to 3.6e-15 E_up.

**4. The radial tables had a flat direction and had walked down it.** `V_iso + V_prd A1 A2` is exactly
degenerate wherever the angular factor is constant over the sampled poses: add `t A1 A2` to the isotropic
table, subtract `t` from the product's, and no energy changes. The fit walked to **`V_iso = +248,601 E_up`
against `V_ang = -144,581` on ASN4-HIS3**, with 60 bead pairs past 1,000 E_up and 10 past 10,000. float32
spacing at 2.5e5 is 0.016 E_up, so the energy is the small difference of two large floats, and anywhere
the angular factor drifts a few percent from that constant the energy moves by thousands of kT.

The cure is a gauge, not a penalty. Fitting `V_iso + V_prd (A1 A2 - <A1 A2>)` against each product's own
angular mean removes the flat direction and removes no function from the family, since the offset folds
back into the isotropic table at storage and the engine reads the form it always did. With the angular
factor constant the product term is then identically zero, so its radial table has no gradient to grow
along: measured, the gradient goes from 32.8 to 0 and a 1e5 scaling of `V_prd` moves the energy from
1,279 kT to 0. An L2 penalty was tried first and rejected on measurement: at 1e-8 it left the coefficients
at 4e4 **and** moved the fitted energy by 0.85 kT, because a penalty trades fit quality against magnitude
rather than removing the degeneracy. The rebuilt tables reach 65 E_up against the first build's 248,601.

**The five tooling defects**, all confirmed by reading: `--over` compared a signed `W_max`, so it could not
see an over-attractive pair and ignored `deep` (it now takes the larger magnitude of the two); the gate
looked up a reversed `--pairs` name in the table but kept the original bead order, so it would have scored
a transposed table against the wrong geometry; `merge_tables` raised on any bead pair present under both
forms, which is exactly what applying the gate's verdict produces, so the planned merge of the F4b repairs
onto the all-F0b build **would have failed outright** (a later shard now changes a pair's form); `/long`
had no `correction` dataset, against `upside4.md` 102's "same grid as `V_CG_ref`"; and `cg_pair_tail.py`
seeded its RNG with `len(residue_b)`, which is 3 for every residue, so every pair at a given first index
shared a pose sample.

**Lessons.**

- **A round trip through your own writer and reader proves nothing.** The gate divided by the same factor
  the builder multiplied by, so the pair was consistent and both were wrong. Check a stored artifact
  against the consumer's own convention, evaluated independently; `tests/test_cg_pair_tables.py` now reads
  the h5 the way the engine will, with no scaling anywhere.
- **A coordinate that is undefined somewhere needs its table damped there, not its samples avoided.** A
  uniform pose sample almost never lands exactly on a pole, so no residual and no gate could see 20.8 kT
  sitting at one. The defect is visible only by asking what the form does at the coordinate's singularity.
- **A symmetry the consumer requires belongs in the parameterisation.** Fitting the two angular tables
  independently and hoping they agree gave 53 of 60 asymmetric. Tying the tensors makes it exact and costs
  parameters, which is the honest price.
- **Remove a degeneracy, do not penalise it.** A flat direction is a defect in the parameterisation. A
  penalty bends the answer to bound the symptom; a gauge leaves the answer alone and the symptom cannot
  arise. Both were measured here and the numbers say so.
- **A test that cannot fail is not a test.** Each of the four new tests was run against the defect it
  guards before being kept: the unit test sees 0.384 E_up against a 1e-9 tolerance, the round-trip test
  0.013 kT, the degeneracy test a gradient of 32.8 against 1e-12. An earlier version of the gauge test
  asserted a bound that a synthetic fit satisfied either way; it was replaced rather than kept.

### 4.17 The pole damping was too blunt, and one width was wrong (2026-12-30)
A second audit of the fixes in 4.16 found that one of them overshot and that one dataset had been written
at the wrong width. Both reproduced; each was fixed and tested on its own before the next was touched.

**The azimuth damping killed the polar dependence it was not meant to touch.** Multiplying the whole
azimuth factor by `sin^2(theta)` puts `sin^2(theta_a) sin^2(theta_b)` on all eight of F4b's products, so at
`cos_polar = +-1` every product vanishes and `V_iso(r)` alone carries the pose. Measured directly on a
built table, `E(cos_polar_a = +1)` and `E(-1)` were both exactly `V_iso(3.5 A)`: a tip-facing and a
backbone-facing approach given one energy, and **F4b no longer a superset of F0b**, which keeps
`A1(+1) != A1(-1)`. The cost was general, not a corner case. On the 31 state pairs built both ways, with
and without the damping and nothing else differing for a heterotypic pair, held-out relative entropy was
worse on **31 of 31**, by a median of 0.078, and RMS by 0.058 kT:

| state pair | held-out undamped / sin^2 / mean-damped | RMS kT undamped / sin^2 / mean-damped |
|---|---|---|
| ARG-TYR 0,0 | 0.236 / **0.384** / 0.247 | 0.366 / 0.549 / 0.378 |
| ARG-TYR 0,2 | 0.222 / **0.382** / 0.218 | 0.374 / 0.599 / 0.369 |
| ASN-PHE 0,2 | 0.039 / **0.101** / 0.043 | 0.063 / 0.111 / 0.067 |
| ASN-PHE 0,3 | 0.024 / **0.547** / 0.039 | 0.051 / 0.111 / 0.065 |

What has to vanish at a pole is the azimuth's *variation*, not the factor. Damping toward the table's own
mean does that:

    f(theta, phi) = cos^2(theta) P_bar + sin^2(theta) P(phi),    P_bar = mean(P)

At the pole `f` is the constant `P_bar`, so the product still carries `A1(cos_polar)` in full, while the
azimuth's derivative enters as `sin^2(theta) dP/dphi` against a Cartesian gradient growing as
`1/sin(theta)`, leaving `O(sin(theta))`. It costs no coefficient, stays in [-1, 1] as a convex combination
of two quantities that are, and recovers the accuracy: the mean-damped fits sit within fit noise of the
undamped ones, both signs occurring (ARG-TYR 0,2 better by 0.004, 0,3 worse by 0.007), against the blunt
damping's uniform +0.078.

It also makes the gauge of 4.16 exact for F4b. Averaging `f` over the azimuth alone gives `P_bar` at
**every** polar angle, not merely on average over the sphere, so a product's mean factorises whatever
measure the polar coordinate carries, and `product_mean` is then the exact offset rather than an
approximation. `AzimuthSpline.mean_weight` is accordingly the uniform `1/count`, the periodic cubic
B-splines being a partition of unity on a uniform knot vector.

**`/long/correction` was written at the short table's width.** The long-range table spans 17.5 A and holds
84 coefficients; the correction beside it was sized from `short_radial()` at 54. A correction that is added
coefficient by coefficient to a table of a different length corrects nothing, and `_width` taking a form but
silently assuming a range is what let it pass unnoticed; it is now `_short_width` and the long table is
sized from `long_radial()`. `tests/test_cg_pair_tables.py` asserts `table.shape == correction.shape` for
`/long`, `/short/f0b` and `/short/f4b`, through `write_tables` and through `merge_tables`.

`diagnose_pair` now also shares the angular tables of a pair of one model against itself, which the BU3
screen had not been doing while `cg_pair_build.py` did: the homotypic screen fits 49 free parameters
against a heterotypic pair's 64, one shared cosine table fewer.

**Lessons.**

- **Damp the variation, not the term.** A factor that must lose one coordinate's dependence at a boundary
  should lose that dependence, not its whole value. Sending the term to zero takes every other coordinate's
  dependence with it, and the loss is invisible in any test that only asks whether the singularity is gone.
- **A fix is a change and earns the same comparison as the defect.** The blunt damping passed every test
  written for it, because those tests asked about the pole and not about what the form could still
  represent away from it. What caught it was refitting pairs both ways and comparing held-out error.
- **A helper that takes one dimension and assumes another will be wrong eventually.** `_width(form)` read
  the form from its caller and the radial range from a constant, so it was correct for every short table
  and wrong for the one long one.

### 4.18 Tying a product's two angular tables costs the diagonal state pairs (2026-12-31)

A homotypic bead pair must satisfy `E(i,j) = E(j,i)`, and the first fix for that gave each product one
tensor for both of its polar tables and one for both of its azimuths. That is more than symmetry asks for.
It forbids a single product from carrying a T-shaped dimer, one ring face-on and the other edge-on,
together with its mirror, which is the arrangement two aromatics actually take.

The cost shows because only the diagonal state pairs are fitted that way: `exchange_symmetric` is
`residue_a == residue_b and state_a is state_b`, so `PHE0-PHE1` is fitted free while `PHE2-PHE2` is tied.
On the 2026-12-30 build **every diagonal pair of all four homotypic aromatics came out worse than every
off-diagonal pair of the same residue pair**, with HIS-HIS showing no overlap at all: 15 off-diagonal
values in 0.098 to 0.126 of null against 6 diagonal in 0.199 to 0.238.

| | tied (`all_v2.h5`) | paired | off-diagonal neighbours |
| --- | --- | --- | --- |
| HIS4-HIS4 | 0.202 / 0.850 kT | **0.093 / 0.480** | 0.098 to 0.126 |
| PHE2-PHE2 | 0.488 / 3.205 kT | **0.202 / 1.572** | 0.107 to 0.185 |

The PMF gate puts it more plainly than the held-out residual does, because the tying error sits in the
contact region the gate weighs. `PHE2-PHE2` goes from `W_max` +4.468 kT at 4.375 A to +1.586 at 6.825, and
`HIS4-HIS4` from -2.786 at 4.375 to +0.895 at 6.825. Both worst errors move out of the contact region and
onto the 7 A split seam, which is the residual 4.14 already records for every pair. HIS-HIS drops under
the 1.5 kT cut outright, so the paired form removes two of the eleven F4b pairs that were over it.

The repair is to pair the products instead of tying inside them: for a form with an even product count,
product `2m+1` is product `2m` read with the beads exchanged, sharing its radial and twist tables, which
are already symmetric in the two beads, and holding its polar and azimuth tables in the opposite slots.
Because the pose coordinates exchange as well, each half maps onto the other and the sum is invariant
while neither half need be. Exchange symmetry is then exact to 1e-12 rather than approximate, and
HIS4-HIS4 ends up better than the best off-diagonal pair of its own residue pair. The off-diagonal control
HIS4-HIS5 moved 0.098 to 0.110, which is the new sampling and not the form, since an off-diagonal pair is
not exchange-symmetric and its fit is untouched.

**The full rebuild of all eight homotypic F4b residues confirms the claim and bounds it.** Gated on
`runs/cg_dm_v3/all_v3.h5`, the diagonal `W_max` values close onto one band wherever a residue had an
outlier and do not move where it did not: HIS from 0.822 to 2.037 with one at -2.786 becomes 0.853 to
0.895, PHE from 1.584 to 4.468 becomes 1.590 to 1.923, TYR from 1.177 to 2.829 becomes 1.222 to 1.409,
while CYS, LYS, MET and TRP, whose diagonals were already level with their off-diagonal pairs, move by
under 0.08 kT. The `deep` column follows (PHE2-PHE2 +0.890 to +0.257, TYR3-TYR3 +0.964 to +0.376). So the
tying error was real and only ever lived on the diagonal pairs of residues whose dimers need the
asymmetric product; it was never a general improvement to the form, and a residue whose diagonals already
matched its off-diagonals had nothing for it to recover.

The stored vector keeps the form's own width, 660 for F4b, since all eight products are still written with
`2m+1` carrying `2m`'s tables in the swapped slots. **The engine must not check this by comparing each
product's two angular blocks.** That test passes only for the tied form and would refuse the paired one;
what makes the paired table symmetric is the relation between products `2m` and `2m+1`.

M1.6's compatibility check therefore has to accept two relations, one per kind of pair (user, 2026-12-31).
`is_compatible` is handed `p_ij` and `p_ji` for a heterotypic pair but the same block twice for a homotypic
one, so per product pair `(2m, 2m+1)` it must accept **either** a direct slot match,
`swap_ab(p1[k]) == p2[k]`, which is the heterotypic case and the tied homotypic case, **or** a crossed pair
match, `swap_ab(p1[2m]) == p2[2m+1]` with its converse, which is the paired form here. Either makes the
product multiset invariant under the exchange, so the sum is symmetric. A heterotypic pair cannot satisfy
the crossed match, since its eight products are fitted free and `2m` and `2m+1` hold different radial and
twist tables, so a check written for the pairing alone refuses every heterotypic table. The details are in
`plan.md` M1.6 3, including that the writer maps slot `k` to slot `k` and that `is_compatible` has to
return `false` where the present one throws.

**Both branches are load-bearing, and that is measured, not argued.** Running the rule over every one of
the 3,570 tables in the installed file, with `p_ji` built by the writer's convention for a heterotypic
pair and the same block passed twice for a homotypic one, each class is accepted by exactly one branch and
bitwise: **1,986 heterotypic F4b pairs by the direct match only, 42 homotypic F4b pairs by the crossed
match only**, with the 1,500 heterotypic and 42 homotypic F0b pairs direct, F0b having one product and so
no pairing to cross. So a check written for the crossed relation alone refuses all 1,986 heterotypic F4b
tables and one written for the direct relation alone refuses all 42 paired homotypic ones. Neither branch
is a defensive extra for a case that might arise; each is the only route for its own half of the file.

The paired form has fewer free parameters than the tied one, 321 against 417 for a homotypic F4b pair, so
this is not a case of more parameters fitting better: four products that may be asymmetric beat eight that
may not.

**Lesson.** The first test written for exchange symmetry asserted `product[2] is product[1]`, the
mechanism, and would have refused the better mechanism outright. The property is `E(i,j) = E(j,i)` in the
energy; assert that, and assert the structure only as a separate statement about the form in hand. This is
the third time in this work that a test encoding an implementation detail nearly froze a defect in place,
after the pole-damping tests of 4.17.

### 4.19 The false well is the objective's measure, not a stuck fit (2026-12-31)

The 2026-12-30 build left one false well in 3,570 bead pairs: `ARG1-ARG3`, the table's own PMF minimum
2.714 kT below the derivation at 5.075 A. The first reading was a fit that had not converged, since its
held-out residual was 1.094 of null against 0.109 to 0.438 on every other `ARG-ARG` state pair. Refitting
the pair at `max_iter` 1000 moved the held-out to 0.428 and the well vanished. It reappeared at
`ARG1-ARG4`, 1.708 kT deep **at the same 5.075 A**, on a state pair whose held-out residual is 0.299 and
whose RMS is 0.162, both unremarkable.

Three measurements say what is happening.

* **The iteration cap is not the cause.** The same sample fitted at `max_iter` 600 and 1000 gives
  `ARG1-ARG4` held-out 0.299 against 0.299, RMS 0.163 against 0.162, and a well at the same 5.075 A in
  both, 1.158 kT deep against 1.708. `ARG1-ARG3` is clean at either cap. What changed between the shipped
  build and the refit is the pose stream, 134,863 poses against 134,635: the identity-keyed seeding of
  4.18's rebuild, not the optimiser. The cap moves the depth; the draw moves which pair has it.
* **The well is carried by poses the fit is allowed to get wrong.** In the 5.075 A shell, 23% of poses sit
  more than 2 kT below the derivation, and those poses carry 81% of the shell's Boltzmann weight. After the
  refit of `ARG1-ARG3` the same 21% of poses are still more than 2 kT low; their weight share is 3.4%. The
  refit did not fit those poses, it lifted the whole table about 1 kT until they stopped dominating, which
  is why that pair's error turned into a uniform +1.0 to +1.2 kT over-repulsion from 3.3 to 4.7 A.
* **The objective cannot see the shell.** Per-shell symmetrised relative entropy on the pair that has the
  well peaks at the well: 7.42 at 5.075 A and 6.92 at 5.425, against 1.41 to 3.24 on either side. On a
  clean pair of the same residue pair the same quantity decays monotonically out from the wall, 6.75 at
  3.325 A to 0.21 at 7.175, and reads 0.85 where the other reads 7.42.

The fit minimises **one** symmetrised relative entropy normalised over the whole pose sample at once, and
that sample spans every radius out to the pair cutoff, 50 shells for `ARG-ARG`. The contact region carries
almost all of the measure, so a shell at 5 A can sit 2 kT low for almost nothing. The gate instead measures
one Boltzmann average per 0.35 A shell. A fit can therefore be excellent on the objective and still invent
an attractive minimum inside the real repulsive wall, and which state pair it happens to is a property of
the draw.

Two consequences for how this is worked.

* **Refitting relocates the well, it does not remove it.** Reaching zero false wells by reseeding is
  reaching it by luck, and the project's rules forbid making a check pass that way. The repair of the 17
  type pairs in `upside4/cluster/repair_tasks.txt` was worth running for what it does fix, the nine F0b
  promotions and 4.18's eight homotypic pairs, but it was never the fix for this, and it predicted its own
  outcome below.
* **The builder's own diagnostics do not detect it.** `ARG1-ARG4` is normal on held-out residual, on RMS
  and on the past-7 A error, and carries a 1.7 kT false well. Only the PMF gate sees it. Any claim that a
  table is sound rests on the gate, never on the fit log.

**The obvious fix is wrong, and provably so.** Normalising the objective per radial shell looks like the
answer, since it is the same divergence on the measure the table is used on. It cannot work: a relative
entropy between two Boltzmann distributions normalised inside a shell is invariant to adding a constant to
the model energy throughout that shell, because a softmax is shift-invariant. A per-shell objective
therefore leaves one free radial offset per shell, 50 of them for `ARG-ARG`, and charges nothing for any of
them. A probe that fitted `ARG1-ARG4` that way drove the 1.225 A shell to 146 kT below the derivation while
the 3.3 to 7 A profile stayed within 0.26 kT. The single global normalisation is what ties the radial
offsets together, so the measure cannot simply be replaced; the probe is in the scratchpad and is not
faithful to the builder in any case, since it reproduced neither the sample growth (30,000 poses against
134,635) nor the cross-validated smoothness weight, and its control did not reproduce the well.

So there is no cheap objective change in hand, and the well stays a **known residual of the CG-DM base**
with its mechanism recorded here, not something to reseed away. Anything beyond that waits for M1's
correction term, which is fitted against data and is where a 2 kT error in one shell of one state pair is
supposed to be absorbed.

**The repair confirmed the mechanism a third way.** `ARG-ARG` was rebuilt in it, on the paired-product
form and on a stream keyed to the repair's own identity. The 12-30 well is gone: `ARG1-ARG3` reads `W_max`
+0.666 and `deep` -0.055, against -2.714 for both. Two wells took its place on state pairs that were clean
before, `ARG1-ARG4` at -0.796 and 5.425 A, the pair and radius the `max_iter` experiment above already
produced, and `ARG3-ARG3` at -1.648 and 6.475 A. So the draw moves which state pair has the well, the
iteration cap moves its depth, and a change of form moves it as well: three handles, none of them the
cause, exactly as a property of the measure rather than of any one fit. The force field is better by every
aggregate the gate reports (deepest well -2.714 to -1.648, worst `W_max` 4.468 to 3.600, type pairs over
the 1.5 kT cut 20 to 10) and still carries two `ARG-ARG` wells instead of one. Counting wells is therefore
not the acceptance number; their depth against what the correction can absorb is.

One thing the repair does settle. `TRP-TRP` reads 2.19 to 2.28 kT on **all 36** of its state pairs, before
and after, diagonal and off-diagonal alike, and the paired form moved it by 0.04 kT where it moved `PHE`'s
diagonal by 2.9. A residual that uniform across a residue's whole rotamer set is the form failing to
represent that residue's contact wall, not a fit that went wrong, so it will not yield to any reseeding or
richer sampling and belongs to the correction. `PHE-TRP` at 3.600 kT, the force field's worst row, is the
same thing between two different aromatics.

### 4.20 Below the first knot the built form is not the engine's spline (2026-12-31)

M1.6 starts by asking what energy the C++ has to evaluate, and the answer is `stored_table_energy`, which
reads the stored coefficients through the plain basis:

    E(r, O) = B(r).c_iso + sum_k (B(r).c_k_rad) * prod_t (D_t(O).c_k_t)

with `B` the cardinal cubic basis at `clip(r/0.7, 1, count-2)`, which is the engine's own
`clamped_deBoor`. Two things in the fit are **not** in that expression: `tanh`, which `FORM_BOUNDS_ANGULAR`
applies to the free angular parameters, and `product_mean`, which the gauge subtracts. Both are folded into
the stored coefficients at write time, `tanh(free)` into the angular tables and the mean offset into the
isotropic radial one, so the engine evaluates the plain product form and must not reapply either.

Reading it that way exposes a defect the builder inherited. The left end condition is `c[0] = c[2]`, which
makes the slope continuous at the first knot, not the value, so the clamped spline is **flat at a nonzero
value** below 0.7 A. A product term is a radial amplitude times a function of the unit vector between the
beads, and a constant amplitude times a direction-dependent factor has no limit at `r = 0`: the unit
vector's Cartesian derivative is `(I - n n^T)/r`, so the tangential force grows as `1/r`. This is 3.17
again, which the engine already solves for `PosQuadSplineInteraction` by multiplying the angular-weighted
term by `x^2 (3 - 2x)`, `x = r/0.7`, below the first knot (`src/bead_interaction.h:65`), meeting the
clamp's value and zero slope at `x = 1`.

Measured on the installed table, with 4,000 orientations per radius:

| pair | form | spread of E over orientations | at 0.70 A | at 0.35 A | at 0.10 A |
| --- | --- | --- | --- | --- | --- |
| HIS5-ILE0 | F0b | 6,920 E_up, flat in r | 9,886 | 19,817 | 69,212 E_up/A |
| PHE2-PHE2 | F4b | 25.2 | 36.0 | 71.3 | 265.7 |
| ARG1-ARG1 | F4b | 12.6 | 18.1 | 35.0 | 127.5 |
| SER0-SER0 | F0b | 0.0 | 0.0 | 0.0 | 0.1 |

The energy is flat in `r` there, as the clamp says, while its angular spread does not change, so the
tangential force is exactly `spread/r` and diverges. `SER0-SER0` is the harmless case: its product term is
near zero, so the energy there is purely isotropic and carries no tangential force at all.

**The fit does see inside the first knot, through the reverse term, and the first reading of this was
wrong.** The builder samples the region rarely, 10 to 36 poses in 200,000, and the derivation there is 1.8e7
to 5.4e19 kT above the sample minimum, so the *reference* side carries a weight share of about 1e-307. That
is not the objective. `symmetrised_relative_entropy` adds `KL(q||p)`, whose per-pose term is
`q_i (log q_i - log p_i)`, and `log p_i` inside the knot is 1e9 to 1e16: the model's own small weight is
multiplied by the reference energy. Measured against the installed tables, three poses in 60,000 carry
**0.67% of the objective on ARG1-GLN0** and 0.41% on ARG1-ARG1.

Whether it bites is decided by the pair's core height, since that sets `q_i`:

| pair | core (kT) | in-knot share of the objective | objective shift from the envelope |
| --- | --- | --- | --- |
| ARG1-GLN0 | 9.6 | 6.7e-3 | 1.4e-3 |
| ARG1-ARG1 | 36.2 | 4.1e-3 | 2.5e-3 |
| HIS4-HIS4 | 30.8 | 2.3e-5 | 9.2e-3 |
| PHE2-PHE2 | 56.8 | 3.5e-19 | 0 |
| HIS5-ILE0 | 30,424 | 0 | 0 |

So the envelope is not invisible to the fit and **a rebuilt table would differ slightly**. It is still not
worth a rebuild, for a weaker and measured reason rather than the one first given: the shift is at most
0.92% of the objective on any pair tried, and on every pair where it differs at all the enveloped form
scores **better** with the coefficients already stored, so the installed tables sit within that margin of
the enveloped optimum rather than being detuned by it.

The penalty itself is worth seeing clearly, because it says what the fit does with the region. Three poses
at radii no simulation reaches carry up to 0.67% of the objective purely because the reverse-KL multiplier
is the reference energy. With the envelope the only thing the fit can move in response is the core height,
`V_iso(0.7 A)`, which is the physically meaningful knob; without it the fit can also contort the angular
products to dodge individual poses, which is fitting numerical noise. The envelope improves the
conditioning of the fit as well as the forces.

**Where the envelope goes is the whole point.** Putting it only in the C++ kernel would be a clamp that
makes the engine disagree with the file it reads, which the spline-table rule forbids and which would also
make the gate measure something the simulation does not feel. It goes in the **form**, so the builder, the
gate and the kernel evaluate one definition.

**The naive envelope is wrong, because it breaks the gauge.** `fitted_coefficients` folds the
`product_mean` offset back in coefficient space, `c_iso <- c_iso - sum_k <A_k> c_k_rad`, which is exact
only because the isotropic and product radial tables go through the same plain spline. Damping the product
term alone leaves `(1 - env) sum_k <A_k> R_k(r)` unfolded, and measured over the installed file that
reaches **2,654 E_up at `r -> 0` on HIS5-ILE0** (median 0.685, p99 45.0), which is a real error in the
potential rather than a rounding one.

**Damp the product's angular deviation toward its own mean instead**, which keeps the fold-back exact:

    E = B(r).c_iso + sum_k (B(r).c_k_rad) [ env(r) A_k + (1 - env(r)) m_k ],   m_k = <A_k>

Substituting the stored `c_iso` collapses this to `B.c_iso_fit + sum_k env (B.c_k_rad) (A_k - m_k)`, the
fitted form with the envelope on the gauge-centred deviation, so it is exact at every radius with **no
refit and no change to the file layout**. At and beyond the first knot `env = 1` and it is the plain form.
Below it every `m_k` term cancels and the energy is **exactly the fitted isotropic table**: flat in `r`,
independent of orientation, and so carrying no tangential force at all. Measured over all 3,570 tables
that core plateau is positive everywhere, minimum 10.567 E_up on GLU0-LYS1, so the core stays repulsive.

`m_k` is a product of per-table means, each a fixed weight vector against the stored angular coefficients
(`mean_weight` for a cosine table, `1/count` for an azimuth one, which is why the azimuth's damping was
built to make that mean exact at every polar angle, 4.17). It is a constant per bead pair and product,
and the engine forms it in the kernel rather than at load: the interaction graph has no per-type-pair
load hook, a value derived from `interaction_param` would go stale under `set_param` in M3 training, and
`1 - env` is exactly zero at and beyond the first knot, so a run that never puts two beads inside 0.7 A
never computes a mean.

### 4.21 A parameter test can pass by being dead, and how to tell (2026-12-31)

`tests/node_fd.py` samples 200 slots of a node's parameters at random. On `cg_pair_short` that is 200 of
4,664,016, of which a 10-residue protein makes perhaps 1% live, so it reported **`median err 0.0e+00`
with `bad 0`**: more than half its rows were zero on both sides. That is a vacuous pass, and a zero
median is the signature of one. Two things fix it, and both were needed here.

* **Cut the parameter space, not the test.** The same two-element config with `interaction_param` cut to
  a 2 x 2 x 661 table holding one pair's block and its mirror differences *every* live slot, and runs
  far faster besides, since `set_param` revalidates the whole table on each call.
* **Difference the reference form in float64, not the engine in float32.** The engine's own finite
  difference carries float32 energy noise that swamps a small derivative: at a core pose the median
  relative mismatch is a few percent, all of it under the stencil's noise bound and so unflagged, which
  proves nothing either way. Differencing `stored_table_energy` in float64 at the pose the engine
  reports gives a clean number, and the two agree to **1.53e-06** over 6 pairs x 5 radii. This is also
  the only check that reaches the `1 - env` term of 4.20, since no pair in a real protein sits inside
  0.7 A.

### 4.22 A spline reads one coefficient past the end at the top of its domain (2026-12-31)

`deBoor_lane` and `deBoor_coeff_deriv` take the bin from `int(x)`. A table of `n` coefficients covers
`[1, n-2]`, and at `x = n-2` exactly the bin is one too far: the four coefficients read are
`n-3 .. n`, and the last of those does not exist. The fourth weight there is exactly zero, so the value
is right and the read is merely wrong, which is why this survived every numerical test.

A cosine of `+1` reaches that point exactly, and `cos_polar_a` and `cos_polar_b` are cosines of a line
against a unit vector, so any pose with a bead on the line hits it. Where the table has another table
after it the read stays inside the block. **`polar_b` ends the long-range block**, so there it read past
the parameter array itself, and the parameter derivative *wrote* past `Vec<84>`.

The reproducer is a standalone call of the kernel under AddressSanitizer, which is the only tool that
sees it (the pre-fix and post-fix energies are bit-identical):

```
clang++ -std=c++11 -O0 -g -fsanitize=address -Drestrict=__restrict__ -I src -I /opt/homebrew/include \
    -o pole_kernel pole_kernel.cpp     # heap-buffer-overflow, 0 bytes after the 336-byte block
```

`bounded_deBoor_lane` and `bounded_deBoor_coeff_deriv` hold the bin at the last one and carry the
position within it to 1, which is the same cubic on four coefficients that exist: the basis at a bin's
right end is `(0, 1, 4, 1)/6`, what the next bin gives at its left end, and the slope matches too. Below
the top nothing changes, bit for bit.

Two things this says for the rest of the engine. ff2.1's `PosQuadSplineInteraction` has the same reader
but orders its block angular, angular, radial, radial, so its off-the-end read lands on the next table
and never leaves the allocation: nothing to fix, and nothing that would have shown up as a wrong number
if it had been. And a CPU test cannot find this class of defect at all, because a zero weight hides it;
the CUDA port is where it would have become a fault, so the sanitizer run belongs in the check list for
any new kernel, not the finite-difference test.

### 4.23 At a pole the cosine clamp's derivative is one-sided, and two engines take different branches (2026-12-31)

`cosine_coord` holds its argument in `[-1, 1]` and `cosine_coord_deriv` returns zero outside, which is
ff2.1's convention (`src/bead_interaction.h:76`, "a cosine `angular_coord` holds at +/-1 does not enter
the energy") and the right one: outside the domain the clamped spline is flat, so a nonzero slope there
would disagree with the energy it belongs to. The energy is continuous across `|cos| = 1`; the gradient
is not.

`cos = u . d` of two unit vectors can only leave `[-1, 1]` by rounding, and rounding is enough. A bead
whose direction lies on the line to its partner sits within an ulp of the boundary, and the branch taken
is decided by the last bit. Measured on a two-element ARG-ARG long-range config at 0.70 A with both
directions on the line: the CPU engine's placement output gives `cos_a = 0.99999976`, the device
engine's `cos_a = 1.0000001`, from bead positions that differ in their last bits (the eigensolver and
the placement arithmetic are not bitwise equal between the two, which is known and allowed). The CPU
therefore reports a direction sensitivity of 3.3e-2 E_up and the device exactly zero, and since the
radial force nearly vanishes at that knot, the whole atom derivative differs.

This is not an engine defect and the kernel is unchanged. The evidence that it is the pose and not the
port: at that frame the **CPU against itself**, with the atom coordinates moved by 4 units in the last
place, moves its own derivative by a median of 196% of its RMS over 60 draws, 97% of them above 50%. At
the other poses tried (0.10, 0.35, 3.50 A and the oblique ones) the same measure stays at 1e-4 or below.

What it changes is how `tests/device_v1.py` must be run at such a pose. Its yardstick is already the
right one, the RMS of the same last-bit move on the CPU, but four draws cannot see a branch that flips
on 15% of them. The option added is `--moves N`, the number of draws in that estimate; the pass rule
(error at most `TOL`, or at most `ULP_FACTOR` times the rounding scale) and the default of 4 are
unchanged, and raising the tolerance instead would have hidden a real difference behind a number.

A second rule for the CUDA port came out of the same file. Device code may read a namespace-scope
constant of a builtin scalar type by value, but **not one of array type** (CUDA C++ Programming Guide,
const-qualified variables), and `--expt-relaxed-constexpr` is not in this project's `CMAKE_CUDA_FLAGS`.
The cosine gauge weights were such an array and are read inside the kernel wherever the core envelope
bites, so they are now the local table of a `cosine_mean_weight(j)` function. Any constant vector a new
kernel needs has to be written that way.

### 4.24 The solver has no dynamic range for the CG-DM core, and a stressed frame reaches NaN (2026-12-31)

Found while checking CPU-versus-GPU parity: `tests/device_v1.py` on `ubq_cg.up` reports `potential nan`
at its third frame, the one with 1.0 A of Gaussian noise on every atom. Both engines give NaN, and the
CPU gives it alone, so this is not the port. The node is `cg_pair_short`, and one residue of 68 carries
it.

The mechanism, measured at that frame through the solver's own `edge_energy` log:

* 332 rotamer-pair edges. **9 have a within-edge energy spread above 87.3 E_up**, the point where
  `expf(-x)` reaches the smallest normal float32, the largest 117.4 E_up. **170 rotamer-pair
  combinations have a probability of exactly zero.**
* The spreads come from bead overlaps the noise creates: at that frame an ILE bead sits 0.73 A from a
  GLU bead, inside the 0.7 A core whose plateau runs from 10.6 to 1,243 E_up (`findings.md` 4.20).
* `EdgeHolder::update_beliefs` (`src/rotamer.cpp:505`) multiplies a node's belief by one edge's message
  and normalizes immediately, `cur_node_belief *= rcp(sum(cur_node_belief))`, with the comment "node
  normalization is needed for avoid NaN. FIXME investigate edge scalings that could obviate this". The
  normalization survives a long product but not a single message that is zero in every entry, which a
  partner concentrated on one rotamer and an all-zero row of the probability matrix produce. Then
  `0 * rcp(0)` is NaN, and `max_keep_nan` carries it out, as it is meant to.

How often: on ubiquitin, 1 of 8 random frames at 0.6 A of noise and above, never at the native frame.
It is the energy scale that does it, not the port or the architecture: ff2.1's trained side-chain
tables have no such core, so the same solver never underflows on them.

**No guard was added and none should be.** The fix, if M2 shows a real run reaching it, is the FIXME's:
carry the edge probabilities with their own scale, or the beliefs in logs, so that no product underflows
before it is normalized. That changes ff2.1 bitwise, so it is a deliberate departure to be decided and
verified as one, not a tolerance to widen. What M2 must measure first is whether dynamics at T near 0.85
ever puts two beads inside 1.5 A; the test frames that do it here are 1 A of noise on every atom, which
is not a state the model visits.

One overlap is not the only road in (user, 2026-12-31). Two partners that each give one residue more than
87.3 E_up on *different* rotamers are enough: in linear float32 the two messages arrive as `(1, 0, 0)` and
`(0, 1, 0)`, whose product is zero in every entry, so a pose with no single impossible contact still
reaches `0 * rcp(0)`. That raises the chance a real trajectory finds it, and CG-AA (`DES-Amber`) will have
steeper cores than CG-DM, so the same arithmetic gets worse rather than better with the next parent force
field. The permanent form of the fix is therefore **log-domain belief propagation** (`logsumexp` shifted by
the row maximum), **scoped to `CGShortPairInteraction`** so ff2.1's `PosQuadSplineInteraction` keeps its
linear solver and stays bitwise unchanged at 0 of 4,055 diffs. Decide it on M2's measurement, either
because dynamics hits it or before a full 44-protein panel is spent, not on this one noise frame.

### 4.25 Ordinary dynamics reaches the solver's NaN, and which build survives is decided by rounding (2026-12-31)

M2's two-protein check, which exists to answer what `findings.md` 4.24 left open. The question was whether a
real run ever gets there. It does, and sooner than the noise frames suggested.

* **Ubiquitin's native basin is already inside the underflow regime.** At the native structure, CG-DM's
  short-range solver has **21 rotamer-pair combinations of probability exactly zero**, and the largest
  within-edge spread that is still finite is **103.3 E_up**, which is where float32 runs out entirely
  (87.3 is where its normals end; the subnormals carry the rest). Over 20,000 tu, every saved frame has
  between 20 and 30 such combinations, and on 12 of 1,428 residue-frames a residue loses a rotamer
  outright, the worst being **2 of its 3**. The overlaps that do it are long-range pairs of long side
  chains in particular rotamer states (ARG-ARG at `|i - j| = 30`, closest approach 0.20 A), not sequence
  neighbours: a clash the table is right to forbid and belief propagation is meant to route around.
* **On the cluster the run dies 18 steps from the native structure.** `ubq_cgdm.up` at `T = 0.9420`,
  `dt = 0.015`: frame 1 at `t = 0.13` is healthy (potential -102.28, `KE/1.5kT` 0.790, `CNmax` 1.60 A),
  frame 2 at `t = 0.27` is NaN, and the first 100 tu carry 6,652 bad solves. The same file and seed run
  clean on the Mac for 30 tu and for 20,000 tu, with no bad solve.
* **The two builds agree on everything but the answer.** On the Mac's own 223 frames the cluster engine
  returns a non-finite potential on **37 of 223** and the Mac engine on **none**, deterministically, the
  same at one OpenMP thread and at four. Their inputs agree to float32 rounding: `node_energy` to 3.4e-6
  relative, `edge_energy` to at most 2e-3 E_up on values of 80 E_up, with the same 50 infinite entries and
  the same count of killed rotamers frame by frame. Flush-to-zero was ruled out: subnormals survive a
  multiply after `libupside.so` is loaded and the library pulls in no `crtfastmath.o`, so the CUDA link
  line did not undo the fix `src/CMakeLists_Other.txt:15` documents.
* ff3.0's own config is healthy on the same node, as 4.24 said it would be.

So the defect is in the representation, not in a platform: messages of `exp(-82)` are 300 times the
smallest normal float32, two of them multiply to zero, and `EdgeHolder::update_beliefs` then normalizes a
belief that has nothing left in it. Which build crosses the cliff on which frame is rounding. **The fix is
the log-domain solver** (`logsumexp` shifted by the row maximum), scoped to `CGShortPairInteraction` so
ff2.1's `PosQuadSplineInteraction` keeps its linear solver and stays bitwise unchanged. The panels wait on
it; no guard and no tolerance was touched.

### 4.26 Belief propagation in logarithms, and what it costs (2026-12-31)

The fix 4.24 and 4.25 called for, scoped by a compile-time trait: `CGShortPairInteraction::log_domain` is
true and `PosQuadSplineInteraction::log_domain` is false, so ff2.1 and ff3.0 keep the linear solver and
`tests/regress.py compare` stays at **0 of 4,055**. `NodeHolder` and `EdgeHolder` are templates on that
trait (`src/rotamer.cpp`), and the device solver is the same schedule over the same trait
(`src/device_rotamer.cu`).

**What changes in the log representation.** `prob` holds `offset - energy` rather than
`exp(offset - energy)`. A belief is a sum of logarithms shifted so its largest entry is 0, a message is a
`logsumexp` shifted by its own row maximum, and damping is applied to the shifted log-beliefs, which has
the linear solver's fixed point because the shift cancels in every cavity. A marginal is
`exp(belief - logsumexp(belief))`, kept in its own array since the shifted belief is still needed for the
entropy; the Bethe free energy is then `sum q (log q - log p)` with both logarithms carried, so a rotamer
pair of probability exactly zero contributes exactly zero, which is the limit `q log q -> 0` and not a
surrogate for it. No `1e-30f` and no other floor appears anywhere in the log path.

**The row maximum is the whole trick, and a global shift would not do.** Shifting the joint matrix
`l[i][j] = log p[i][j] + c1[i] + c2[j]` by one constant halves the exponentials but puts the rows back at
`-inf` wherever the node's own cavity is small, which is the `0 * rcp(0)` of 4.24 in another form. Each row
is shifted by its own maximum.

**Exact where the exact answer is known.** Two residues, THR and TRP, hold 3 and 6 rotamers: one edge, on
which belief propagation is exact, so the node's potential is `-log Z` over the 18 rotamer pairs. Scaling
the isotropic radial table opens the spread of those 18 energies from 27 to 3,462 E_up, 34 times the range
a float32 probability has. Measured against float64 `-log Z` of the solver's own reported energies, at bead
separation 4.0 A:

| table scaling | spread of the 18 (E_up) | engine | `-log Z` | difference | largest marginal error | pairs whose probability underflowed |
|---|---|---|---|---|---|---|
| 1 | 27.0 | 0.748883 | 0.748888 | 4.3e-06 | 2.7e-05 | 0 |
| 5 | 160.1 | -24.974258 | -24.974242 | 1.6e-05 | 9.0e-06 | 0 |
| 10 | 333.7 | -62.439445 | -62.439506 | 6.0e-05 | 9.5e-06 | 0 |
| 20 | 681.3 | -143.859787 | -143.859788 | 1.1e-06 | 1.2e-08 | 0 |
| 40 | 1,376.4 | -306.739166 | -306.739167 | 1.1e-06 | 2.7e-24 | 0 |
| 100 | 3,461.8 | -795.377258 | -795.377259 | 1.1e-06 | 1.8e-58 | 0 |

The linear solver put in its place on the same poses is wrong by **8.5, 68.8, 29.3 and 66.9 E_up** at
scalings 5, 10, 20 and 40, with 5 to 17 of the 18 pairs underflowed; at 100 it lands close again by
accident, since all but one pair are gone and the survivor carries the distribution. The test is
`tests/test_rotamer_log_domain.py`, which also reads the two headers and asserts that only the CG kernel
asks for the log solver.

**It agrees with the linear solver where the linear solver still works.** Both converged to `tol = 1e-6`
at one iteration per chunk, the `cg_pair_short` potential and its force on the regression frames:

| frame | linear | log | difference | force, relative | pair combinations underflowed, linear |
|---|---|---|---|---|---|
| `chig_cg` native | -2.6206336 | -2.6206338 | 2.4e-07 | 1.7e-07 | 1 |
| `chig_cg` 0.2 A noise | -4.8651619 | -4.8651609 | 9.5e-07 | 3.1e-08 | 1 |
| `chig_cg` 1.0 A noise | 30.7967396 | 30.7967720 | 3.2e-05 | 5.9e-08 | 10 |
| `ubq_cg` native | -6.2317543 | -6.2317719 | 1.8e-05 | 3.3e-07 | 21 |
| `ubq_cg` 0.2 A noise | 34.3976440 | 34.3976479 | 3.8e-06 | 1.4e-07 | 30 |
| `ubq_cg` 1.0 A noise | 470.8912354 | 471.5948792 | 7.0e-01 | 5.6e-08 | 62 |

In the log build **no combination underflows on any of them**, and the within-edge spreads the linear
build could not see are 136.6, 154.9 and 3,659.6 E_up on chignolin and 1,688.3, 6,260.1 and 31,234.5 E_up
on ubiquitin.

**What it costs.** On ubiquitin, `cg_pair_short` alone: **1.556 ms** against the linear solver's 0.575 ms
at the shipped `tol = 1e-3`, which is **2.7x** the node. Per belief-propagation sweep it is 33 us against
4.85 us, **6.9x**, and the log solver takes about 32 sweeps where the linear one takes 25, because the
deviation test on log-beliefs is the stricter measure. A whole 20,000 tu trajectory of ubiquitin runs
**1,949 s against 878 s**, 2.2x, which is the price of the node being a fifth of the step.

**Where the float32 resolution now sits.** Converged at `tol` 1e-3 and 1e-4 the solver reports no bad solve
on any of the six frames; at 1e-5 one frame does not converge and at 1e-6 two do, because a log-belief of
magnitude 1e4 has an ulp of 1e-3 and the deviation cannot fall below it. The shipped configs use 1e-3 and
the energies are stable to 2e-5 from 1e-4 downwards, so the floor is far from the working point. That is a
measurement of the representation, not a tolerance that was widened to pass anything.

**The run that could not survive a step now survives 20,000 tu.** Ubiquitin's CG-DM config at
`T = 0.9420`, `dt = 0.015`, 20,000 tu, the file that went NaN 0.27 tu in on the cluster. Three seeds on
the Mac and seed 1 again on an A40, against the same three seeds with the linear solver put back:

| solver | where | seed | frames | KE/1.5kT | CNmax | Rg (native 11.5) | TM last / mean | bad solves | pairs of probability zero | wall |
|---|---|---|---|---|---|---|---|---|---|---|
| linear | Mac | 1 | 223 | 0.92-1.21 | 1.93 A | 11.2 A | 0.633 / 0.608 | 0 | 20 to 30 every frame | 878 s |
| linear | Mac | 2 | **98, then NaN** | 0.89-1.21 | 1.86 A | 11.0 A | 0.580 / 0.625 | **750,046** | up to 32, every frame | 571 s |
| linear | Mac | 3 | 223 | 0.85-1.23 | 1.84 A | 10.7 A | 0.166 / 0.380 | 0 | up to 34, every frame | 939 s |
| linear | cluster | 1 | **NaN at frame 2** | | | | | 6,652 in 100 tu | | |
| log | Mac | 1 | 223 | 0.853-1.146 | 1.88 A | 10.3 A | 0.355 / 0.472 | 0 | **0 on all 223** | 1,949 s |
| log | Mac | 2 | 223 | 0.911-1.197 | 1.93 A | 11.1 A | 0.203 / 0.340 | 0 | **0 on all 223** | 1,945 s |
| log | Mac | 3 | 223 | 0.905-1.184 | 1.86 A | 11.1 A | 0.323 / 0.497 | 0 | **0 on all 223** | 1,964 s |
| log | A40 | 1 | 223 | 0.873-1.177 | 1.87 A | 10.7 A | 0.304 / 0.394 | 0 | **0 on all 223** | 1,010 s |

**One of the three linear runs does not reach the end on the Mac either**, and the one that does not
carries 750,046 bad solves before it goes. No log run loses a rotamer on any of 15,164 residue-frames,
where the linear runs lose one on 56 of 6,664 and on 103 of 15,164. The spreads the log solver carries are
far past anything a linear float32 could hold: **70,456, 104,374, 62,989 and 107,151 E_up** within one
edge, at closest bead approaches of 0.09 to 0.18 A, while every linear run reports its largest finite
spread as exactly **103.3 E_up**, which is the ceiling rather than a measurement.

**The TM numbers are seed scatter, not a change of quality.** Over the run the log solver gives 0.472,
0.340, 0.497 and 0.394 and the two linear runs that finish give 0.608 and 0.380: the same spread, and the
0.608 of `findings.md` 4.25 is the top of it rather than a level the fix dropped away from. Two log runs of
the same seed on two engines differ by 0.08, so a 20,000 tu CG-DM trajectory at this temperature is chaotic
at that scale and no single seed separates physics from rounding. CG-DM at zero correction is not expected
to hold the fold, which is what M2's panels are for.

**The CUDA build gains 72 warnings, and they are the branch being eliminated.** nvcc reports
`#128-D loop is not reachable` 36 times at `edge_messages`'s first linear loop and `#177-D variable
declared but never referenced` for `bp_new_beliefs`'s three edge counts, in the instantiation where the
other representation is dead. 664 warnings before, 736 after, no error and no new kind anywhere else. They
are the compiler confirming that `if(LOG)` resolves at compile time, which is what scopes the change to
one kernel; nothing was restructured to silence a diagnostic.

### 4.27 What the CG-DM reference force field is worth at zero correction (2027-01-01)

M2b runs the two panels the ff3.0 release was judged on with `dE_theta = 0`, so the number is what the
physical base earns on its own. Both panels start from the native structure and are scored against it
(`ff3_selection/panel.py`), so this is native stability and not de novo folding. Code
`upside4/m2b_panel.py`, `upside4/m2b_meta.py` and `upside4/m2b_diagnose.py`; jobs and paths in
`remote_jobs.md` row `upside4-m2b`.

**The scorer was checked against the release before it was used on anything.** Run over ff3.0's own panel
files in ff3.0's window it returns mean TM **0.704**, TM > 0.5 **0.940**, CA-RMSD median **1.89** and mean
**2.02 A** on panel44 and **0.760 / 0.982 / 2.71 / 2.83** on mdCATH89, which are the numbers
`checks/ff34_20261130/logs/f34_read_t1_50336166.out` and `checks/ff34_fullval_20261204/read_mdcath.txt`
report, and its size and fold strata reproduce that reader's too (mdCATH 0.722 / 0.779 / 0.780 by size,
0.742 / 0.770 / 0.769 by fold). Fold class here is DSSP's on the native backbone, with the carbonyl O
placed by Upside's own `Infer_H_O` rule, and it puts 88 of the 89 mdCATH domains in the class
`candidates_mdcath.csv` drew them for. Every number below therefore comes from one scorer.

**The result**, frames after `t 2,000` to `t 10,000`, four seeds pooled, CA-RMSD with 10 residues trimmed
from each terminus:

| | panel44 (44 domains) | | | mdCATH89 (89 domains) | | |
|---|---|---|---|---|---|---|
| | CG-DM, T 0.9420 | CG-DM, T 0.8 | ff3.0, T 0.8 | CG-DM, T 0.9420 | CG-DM, T 0.8 | ff3.0, T 0.8 |
| mean TM | **0.365** | 0.511 | 0.704 | **0.438** | 0.551 | 0.760 |
| median TM | 0.343 | 0.504 | 0.728 | 0.432 | 0.553 | 0.779 |
| TM > 0.5 | 0.131 | 0.512 | 0.940 | 0.291 | 0.681 | 0.982 |
| RMSD median (A) | **5.63** | 3.85 | 1.89 | **6.66** | 4.94 | 2.71 |
| RMSD mean (A) | 5.48 | 3.64 | 2.02 | 6.79 | 5.08 | 2.83 |
| Rg / Rg_native | 0.969 | 0.953 | 0.967 | **0.923** | 0.933 | 0.974 |

ff3.0's mdCATH panel ran at `dt 0.009` where every CG-DM arm here runs at the `dt 0.015` the evaluation
was asked for, so its column carries a time-step difference as well; panel44's three columns are all at
0.015.

Paired over domains, CG-DM at 0.9420 minus ff3.0, with a 95% bootstrap interval: panel44 TM
**-0.340 [-0.367, -0.312]** (Wilcoxon p 1e-13), RMSD +3.46 [+3.13, +3.77] A, Rg/Rg_native +0.002
[-0.010, +0.015] (p 0.5); mdCATH89 TM **-0.322 [-0.340, -0.305]** (p 3e-16), RMSD +3.96 [+3.66, +4.31] A,
Rg/Rg_native **-0.051 [-0.064, -0.040]** (p 8e-14).

**Nothing has settled by 10,000 tu.** Read over the whole 20,000 tu instead, panel44 falls to TM 0.331 and
RMSD 6.26 A and mdCATH89 to 0.404 and 7.26 A, with Rg/Rg_native 0.968 and 0.914. The runs are still
losing structure when they stop, so these are upper bounds on what the base holds.

**No fold class or composition is distinguishably worse.** panel44's paired TM loss is -0.313
[-0.362, -0.268] helical, -0.362 [-0.411, -0.316] beta, -0.366 [-0.406, -0.319] mixed; mdCATH89's is
-0.305, -0.338 and -0.324 with intervals of the same width, -0.338 / -0.339 / -0.291 over its three size
bins, and -0.325 against -0.320 between its charge-poor and charge-rich halves. The failure is uniform.

**The one stratified signal is compaction, and it follows charge.** On mdCATH89 the charge-rich half
(above 25% D, E, K, R) loses 0.061 [0.084, 0.042] of Rg/Rg_native against ff3.0 where the charge-poor half
loses 0.041 [0.053, 0.030], and the hydrophobic-rich half (above 39% A, C, I, L, M, F, V, W) loses 0.036
against the hydrophobic-poor half's 0.067. panel44 shows the same two directions.

**Health.** All 1,064 runs (176 + 356 at T = 0.9420 and 176 + 356 at T = 0.8) finite, no NaN anywhere.
`KE / 1.5kT` per domain 1.023-1.064 (mean 1.037) on panel44 and 1.020-1.086 (1.045) on mdCATH89 at 0.9420
(1.021-1.066 mean 1.037 and 1.018-1.091 mean 1.046 at 0.8), against ff3.0's 1.016-1.040 at the same `dt
0.015` and 1.004-1.008 at its `dt 0.009`: the excess is the time step's discretisation, not the force
field's. Largest peptide C-N bond 2.07 A, 2.13 A, 2.02 A and 2.03 A, against ff3.0's 2.03 and 2.00.
Belief propagation failed its convergence test 8,987 times over panel44's 176 runs (51 a run), 59,037
times over mdCATH89's 356 (166 a run), 3,621 times over panel44's T = 0.8 control (176 runs) and 23,903
times over mdCATH89's T = 0.8 control (356 runs), about 4e-5 of the solves; that counter is the iteration
limit and not a NaN, and every frame of every run is finite. ff3.0's panel ran below `--log-level
detailed` and has no such counter, so it is unmeasured there rather than zero.

**What is missing, measured against each domain's own native structure** with the same most-probable-rotamer
rule on both (`upside4/m2b_diagnose.py`, every 100th scored frame):

| | panel44 CG-DM 0.9420 | panel44 CG-DM 0.8 | panel44 native | mdCATH CG-DM | mdCATH native |
|---|---|---|---|---|---|
| closest bead to a foreign backbone atom (A) | 0.44 | 0.52 | 0.96 | 0.42 | 1.04 |
| such pairs under 3 A, per domain | 8.3 | 6.5 | 0.8 | 22.1 | 2.8 |
| domains with any | 44 of 44 | 44 of 44 | 21 of 44 | 89 of 89 | 71 of 89 |
| side-chain neighbours within 10 A | 12.17 | 12.19 | 10.66 | 14.37 | 12.09 |
| opposite-charge contacts under 6 A | 2.57 | 2.51 | 2.57 | 6.06 | 5.20 |
| like-charge contacts under 6 A | 1.23 | 0.92 | 0.50 | 2.17 | 1.06 |

1. **The absent BB-SC table is the specific defect.** A side-chain bead reaches 0.42 to 0.44 A of another
   residue's N, CA or C where the native backbone with the same rotamer rule reaches 0.96 to 1.04, and
   sub-3 A pairs run 10x the native count on panel44 and 8x on mdCATH89, in every domain of both. The M2
   config has no side-chain to backbone nonbonded term at all (`plan.md` M2), and only N, CA, C and CB
   hold two backbones apart, so this is the predicted hole appearing where it was predicted.
2. **The absent burial term shows as uniform over-packing**: 15% more side-chain neighbours than the
   native on panel44 and 19% on mdCATH89, every domain of both, with mdCATH89's radius of gyration down to
   0.923 of native against ff3.0's 0.974.
3. **`Qd`-`Qa` overbinding is not supported as a specific effect.** Opposite-charge contacts rise by 0%
   and 16% while like-charge contacts rise by 147% and 106%, so relative to like-charge contacts charge
   specificity is *weaker* than the native's, 2.1 against 5.1 on panel44 and 2.8 against 4.9 on mdCATH89.
   What the charged beads do is pull everything closer: the charge content tracks the compaction, above.

**The temperature is a third of the gap and none of the damage.** CG-DM at ff3.0's own `T = 0.8` and
10,000 tu recovers TM 0.365 to 0.511 of the 0.704 on panel44 and 0.438 to 0.551 of the 0.760 on mdCATH89,
so 0.146 of panel44's 0.339 gap is temperature and 0.193 is the force field, and 0.113 of mdCATH89's 0.322
against 0.209. But every fingerprint is unchanged at 0.8: neighbours 12.19 against 12.17 (native 10.66),
sub-3 A backbone pairs 6.5 against 8.3 (native 0.8), like-charge contacts 1.8x native against 2.5x. The
structures are wrong for the same reasons at either temperature; the colder run merely leaves them less
time to get there. This is a control and not a result, because at 0.8 the CG-DM tables are not potentials
of mean force.

**No fingerprint predicts which domain loses most.** Spearman of each excess over the native against the
per-domain TM loss is |rho| <= 0.26 with p >= 0.09 on both panels. The three defects are present in every
domain at about the same size, and the variation in loss across domains is not theirs to explain.

### 4.28 Where the three-atom layout is actually written down (2027-01-01)

Before M2c's four-atom layout, both layers were swept for code that assumes three atoms per residue
(`src/*.cpp`, `*.h`, `*.cu`; `py/*.py`, `tests/*.py`, `example/16.MARTINI/*.py`). The result sets the
shape of the work, so it is recorded here rather than rediscovered.

**The engine holds none of it.** There is no `n_atom/3`, `3*residue`, `i/3` or `i%3` anywhere in `src/`.
Every node learns its rows of `pos` from an explicit integer dataset in the config (`id`, `atoms`,
`index1`, `index_pos`, `atom_indices`, ...) and checks it against `pos.n_elem`. Every `3*i` in `src/` is
either an xyz stride, a rotation-matrix index, or a flattened k-atoms-per-element parameter array whose
values came from HDF5. The device nodes take their atom lists from the CPU node's already-HDF5-sourced
parameters through `g.offset_index`, so they inherit whatever the writer says and none of them derives an
atom index from a residue index.

**One engine site is genuinely layout-dependent:** `PivotSampler`
(`src/monte_carlo_sampler.cpp:133-149`). Its data is config-driven but the shape of the move is not: it
rotates `rama_atom[3]` (C) and `rama_atom[4]` (next N) in two explicit blocks, then the contiguous range
`pivot_range`, which the writer sets to `[next N + 1, n_atom)`. At stride 3 that is exactly
`[C_i, n_atom)` with no gap. At stride 4 the residue's own O sits at `4i+3`, between `rama_atom[3]` and
`rama_atom[4]`, so it is in neither the named atoms nor the range, and the constructor's check
(`:56-59`) forbids widening the range to cover it. Every accepted pivot would leave the carbonyl O
behind and shear the peptide plane, with nothing in the acceptance statistics to show it. The two
explicit blocks apply the same transform as the loop, in increasing atom order, so deleting them,
narrowing the check to `rama_atom[0..2]` and emitting `pivot_range = [C_i, n_atom)` is bitwise
identical at stride 3 and correct at stride 4.

**Two engine sites are decisions, not breaks.** `backbone_pairs` carries four reference slots (N, CA, C,
CB) in residue space (`src/backbone_steric.cpp:19,37,53`, `src/device_affine.cu:146`), so an integrated O
joins backbone sterics only if a fifth slot is added. And `Infer_H_O` keeps building the acceptor O from
CA, C and the next N whatever `pos` holds, so a real O row would be a second, unread copy unless the
acceptor side is replaced.

**The writer is where the layout lives.** `py/upside_config.py` holds it in five direct residue-to-atom
maps (`write_affine_alignment:266`, `write_infer_H_O:306`, `write_rama_coord2:339`,
`apply_spatial_transformation:104`, `construct_equilibrium_structure:141`), four bonded writers that
build the chain out of consecutive atom indices and assign equilibria by a three-cycle
(`write_dist_spring:389`, `write_angle_spring:420`, `write_omega_spring1:453`, `write_omega_spring2:521`),
the `pivot_moves` writer (`:2210`), and the layout globals (`:1937` `n_atom = 3*n_res`, `:2017`
`chain_starts`). The bonded four are the ones that fail silently: at stride 4 `arange(n_atom-1)` bonds
C to O to the next N, never writes the peptide C-N bond, and slides every equilibrium by one place
from the first residue on. Outside it, `py/advanced_config.py` carries a duplicate
`write_affine_alignment` (`:110`) and eight `residue*3+1` conversions, `py/mdtraj_upside.py` asserts the
3N shape (`:52`) and rebuilds O itself (`:118-127`), `py/extract_vtf.py` slices `0::3`, and
`py/PDB_to_initial_structure.py:198` is the origin of the three-atom `.initial.npy`.

**Two counts that look like the stride and are not.** `write_rotamer_backbone`'s three hydrophobe layers
(`:1145-1160`) are a dimension of the coverage library's tables, and `tests/index_oracle.py:585` restates
them as a hardcoded 3 inside an otherwise stride-aware oracle. `affine_alignment`'s `atoms` is three
frame atoms per residue by definition. Neither follows the layout.

**The test layer already has the abstraction.** `tests/index_oracle.py:66` carries a `Layout` class
keyed off `'hybrid_control' in inp` with `stride = 4 if hybrid else 3`, and its phi/psi, chain-start,
donor and acceptor oracles are already written in terms of it; `tests/device_dyn.py:74` branches the same
way. An integrated-O config is a third case for both: stride 4 with no BB block. `tests/invariance.py:70`
is the one that fails quietly, fabricating atom names by `% 3` for any config without `particle_class`.

### 4.29 The carbonyl O as a particle: what it costs and what it changes (2027-01-01)

`upside3.md` 7.5's integrated O, built and measured. The three-atom layout stays the default and stays
bit for bit what it was; `upside_config.py --integrated-o` writes the four-atom one. The design, the
spring set and the argument for why that set has its minimum exactly at `Infer_H_O`'s placement are in
`plan.md` M2c; this section is what the checks measured.

**The layout is exact where it has to be.** `tests/regress.py compare` against `runs/m16_baseline/pre_m16.npz`,
with the writer, the pivot fix and the new node all in place: **0 of 4,055 arrays differ, 0 only in A, 0
only in B**. `tests/config_diff.py` over the 28 frozen fixtures rebuilt by the new writer: no dataset and
no attribute differs, apart from the `/input/args` strings that record the paths, the invocation and the
three new option names. `tests/index_oracle.py`: **0 mismatches on all 31 fixtures** (136 to 212 datasets
each), the three four-atom fixtures included. `python -m pytest tests/ -q`: **40 passed**.

Two traps were worth the audit. Writing `/input/pos._v_attrs.atoms_per_residue` unconditionally put a new
attribute on every legacy config, so it is written only under `--integrated-o` and its absence is the
three-atom layout. Building the initial structure in float64 and transforming it there moved
`1dfn_cavity` and `1dfn_unbound` by 3.5e-06 A, because the old path ran `apply_spatial_transformation` on
the float32 `pos` array; the insertion now starts from a float32 array. Index helpers that coerced dtype
(`np.asarray(res)` to `'i'`) changed int64 datasets to int32 with the same values, which `config_diff`
reports as a difference of 0 in N elements; they do not coerce.

**Forces and parameter derivatives are right.** `tests/node_fd.py`: `chig_intgo` 69 lines **bad 0**,
`chig_intgo_hbbb` 75 lines **bad 0**, `1ubq_intgo` 69 lines **bad 0**. `Spring_oop` on frame 0 reports a
median relative error of 1.7e-01 at bad 0 because the native frame is the minimum: there
`Dihedral_oop` is +-3.141592, `E = 2.05e-11` and `max|F| = 3.40e-05`, while the 0.2 A-noise frame gives
`E = 37.9`, `max|F| = 56.2` and a median error of 4.7e-05.

**The springs' minimum is at the placement, measured.** Bonded-only gradient with every O at
`Infer_H_O`'s placement: `max |dE/dO|` is **2.48e-05** E_up/A on chignolin and **2.67e-04** on ubiquitin,
against 1.15e+01 and 3.10e+01 on the backbone atoms of the same frame.

**Plumbing is exact.** With every O set to the placed engine's own `infer_H_O` acceptor position, every
node the two configs share agrees: worst relative difference **1.739e-06** on `chig_intgo` and
`chig_intgo_hbbb`, **6.37e-07** on `1ubq_intgo`. The worst node in each is `rotamer`, whose belief
propagation amplifies float32 rounding; every other node is at or below 3.2e-08. So `protein_hbond`,
`hbond_energy`, `rotamer_backbone` and `bb_env` read the integrated O exactly as they read the placed one.

**CPU and GPU agree.** `tests/device_v1.py` **0 failed** on the Mac host backend over all 12
device-capable fixtures, and **0 failed** on a real beagle3 A40 (job `66618160`) over the same 12: the
three four-atom fixtures (408, 420 and 408 quantities) and nine three-atom ones. Worst errors sit at the
float32 rounding scale (`chig_intgo` 5.05e-06 against a 3.74e-06 scale).

**The fastest bonded mode rises, and no angle stiffness prevents it.** Largest eigenvalue of the bonded
Hessian, by central differences of the analytic gradient: chignolin **767.61** E_up/A^2 with the O placed
against **944.80** integrated (omega 27.706 against 30.738 /tu), ubiquitin **761.14** against **923.42**.
The attribution run separates the terms: the C=O bond alone (`k_O_angle = 0`, `k_oop = 0`) gives
**786.80**, the planarity term adds 0.9 to **787.67**, and the two angles at 175 carry the rest to
**944.80**. A scan of the angle stiffness gives 835.05, 851.79, 869.18, 887.40, 906.73, 927.65 and 944.80
at 60, 80, 100, 120, 140, 160 and 175. The bond by itself raises the spectrum 2.5% because C gains a
bonded neighbour, so the rule "the integrated layout's fastest bonded mode must not exceed the three-atom
layout's" is unattainable and was dropped. What the fixed timesteps need is resolution: steps per fastest
bonded period fall from 15.1 to 13.6 at `dt 0.015` and from 25.2 to 22.7 at `dt 0.009`, both far from the
stability bound (`dt_max` 0.072 and 0.065). The stiffnesses are the backbone's own constants for the same
kind of term, `k_CO = 48` (the cap `upside3.md` 7.5 argues for, met exactly), `k_O_angle = 175`,
`k_oop = 30`.

**Short dynamics** (`upside4/m2c_dynamics.py`), 24 runs of 2,000 tu from the native, seed 1, ubiquitin and
the panel44 domains `3udcA02` and `1w0tA00`, four arms (ff3.0 and CG-DM, each with the O placed and
integrated) at `dt 0.015` and `dt 0.009`, read from t = 500:

* **Every run finite, 0 NaN.** Bad solves are 0 in 23 of 24; the one exception is CG-DM `1w0tA00` at
  `dt 0.009` with the O **placed**, 9 solves, which is the M2b rate on the arm the integrated O does not
  touch.
* **`KE/1.5kT` with the three new degrees of freedom per residue counted**: run means 0.998 to 1.045,
  extremes 0.784 and 1.264. The thermostat reaches kT on them.
* **Bonds stay in their springs**: `C=O` 0.685 to 1.831 A about 1.24 and `C-N` 0.744 to 1.905 A about
  1.30, both about +-4.3 sigma of `sqrt(kT/48)` over 22,500 samples a run, which is what the tail of a
  harmonic well gives.
* **O's spread about the placement** is 0.230 to 0.234 A rms on ff3.0 and 0.249 to 0.259 A on CG-DM,
  split 0.133-0.136 along the bond and 0.187-0.191 across it (0.145-0.150 and 0.201-0.210 on CG-DM), and
  it does not move with the timestep. The along-bond part is `sqrt(kT/48)` (0.129 A at T 0.800), and the
  ratio between the two arms' temperatures is 1.085, which is `sqrt(0.942/0.800) = 1.085`: the O sits in
  a harmonic well at the thermostat's temperature rather than drifting.
* **The H-bond term does not notice on ff3.0**: mean count 24.631 integrated against 24.603 placed over
  the 6 pairs, mean `hbond_energy` -102.491 against -102.497 E_up, per-run differences -0.97 to +1.02
  bonds. On CG-DM the two arms differ by +2.0 bonds and -8.1 E_up, which is trajectory divergence at
  T 0.942, not an energy difference: Check 2 proved the same coordinates give the same energy, and CG-DM's
  structures move far in 2,000 tu (TM 0.38 to 0.74 across these runs).
* **TM** is higher with the O integrated in 10 of the 12 pairs, mean +0.044 on ff3.0 and +0.056 on CG-DM.
  One seed an arm cannot separate that from sampling; the 44-domain panel (`upside3.md` 7.5 item 4) is
  what decides it.

### 4.30 M3a: physical dry-MARTINI BB-SC table closes the sub-3 A clash defect (2027-01-01)

M2b diagnosed the missing side-chain to backbone (`BB-SC`) interaction as the largest physical omission of
zero-correction CG-DM (8.3 to 10x native sub-3 A SC-to-foreign-BB clashes across every domain of both
panels, closest approach 0.42 A). M3a adds this interaction purely from dry MARTINI v2.1 with zero trained
parameters (`py/cg_bb_sc_dm.py` -> `parameters/cg_dm/bb_sc.h5`, C++/CUDA `cg_bb_bead` + `cg_bb_sc`).

**Representation and physical polarity.** Checking `dry_martini_v2.1.itp` across all 14 canonical MARTINI
2.2 side-chain bead types shows `Na`, `Nd`, and `Nda` are identical to every side-chain bead, leaving 5
unique backbone bead types: `P5`, `P4`, `Nda`, `N0`, and `C5`. Rather than relying on static secondary
structure labels, each residue carries a `(h=0, h=0.5, h=1)` triplet stored in the `.h5` file (default
`(P5, Nda, N0)`, `ALA (P4, N0, C5)`, `PRO (Nda, N0, C5)`), smoothly blended at runtime by the residue's
continuous `protein_hbond` occupancy `h in [0, 1]` using quadratic Bernstein weights
`((1 - h)^2, 2h(1 - h), h^2)` with exact `dE/dh` pullback to `protein_hbond`. In dry MARTINI, hydrophobic
side chains strongly prefer H-bonded `N0` over unpaired `P5` (`TRP0-N0` minimum `-3.82 kT` vs `TRP0-P5`
`-0.43 kT`), so burying an unpaired backbone in a hydrophobic core incurs a direct physical penalty.

**Tables (`parameters/cg_dm/bb_sc.h5`).** Because the backbone bead is spherical, each `(BB type, SC state)`
free energy is 3D in `(r, cos_theta, phi)`. Fitting `K = 4` bounded damped-azimuth products (`228` floats
per table, `n_knot_radial = 24`, cutoff `15.4 A`, gauge fold-back and `core_envelope` matching `4.20`,
zero `/correction` dataset beside `/table`) on a deterministic `43 x 21 x 24` ball-quadrature grid took
57.5 s on 8 cores for all `5 x 84 = 420` tables:

* **0 of 420 tables** exceed the 1.5 kT visited-shell PMF cut: median `|W_max| = 0.229 kT`, p90 `0.442`,
  p99 `0.736`, max `0.739 kT` (`Nda-SER1`), deepest over-attraction `-0.062 kT`.
* Min repulsive wall `+2.41 kT`, min core plateau at `r = 0.35 A` `+10.79 E_up`, max `|coeff| = 43.4`.

**Engine verification.**

* `tests/test_cg_bb_sc.py` + Upside 4 pytest suite: **48 passed** (including exact `stored_bb_sc_energy` vs
  engine `cg_bb_sc` `< 5e-6` relative on both 3-atom and 4-atom integrated-O, and `param_deriv` central FD
  median `2.88e-4`).
* `tests/node_fd.py`: **bad 0** on every force and parameter derivative line of both 3-atom (`chig_bbsc.up`)
  and 4-atom integrated-O (`chig_bbsc_intgo.up`) configs.
* `tests/regress.py compare` vs `runs/m16_baseline/pre_m16.npz`: **0 of 4,055 arrays differ**.
* `tests/device_v1.py`: **0 failed** on Mac host backend (`chig_bbsc` 288, `chig_bbsc_intgo` 312) and on a
  real `beagle3` A40 GPU (job `66627452`, `COMPLETED 0:0` in 20 s: `chig_bbsc` 288, `chig_bbsc_intgo` 312,
  `ubq_bbsc` 288, `ubq_bbsc_intgo` 312, legacy `1b43A02` 264; **0 of 1,464 quantities failed**).

**Local ubiquitin 2,000 tu dynamics check (`T = 0.9420`, `dt = 0.015`, seed 1, `t >= 500`):**

| arm | finite | bad solves | `KE/1.5kT` | `CNmax` | `Rg` (native 11.49) | trimmed RMSD | `E` | `minBB` | clashes (< 3 A) | `nbr10` |
|---|---|---|---|---|---|---|---|---|---|---|
| `cgdm_base` (no BB-SC) | True | 1 | 1.009 | 1.87 A | 11.13 A | 2.25 A | -44.4 | 1.75 A | **3.20** | 12.88 |
| `cgdm_bbsc_3` (3-atom) | True | 5 | 1.023 | 1.82 A | 10.78 A | **1.33 A** | -346.6 | **3.38 A** | **0.00** | 14.03 |
| `cgdm_bbsc_4` (integrated-O) | True | 6 | 1.015 | 1.77 A | 10.96 A | **1.64 A** | -214.4 | **3.14 A** | **0.00** | 13.55 |

Sub-3 A BB-SC clashes drop to **0.00/frame** on both 3-atom and 4-atom integrated-O, while `nbr10` rises
from 12.88 to 13.55-14.03 (extra cohesion from dry MARTINI's attractive BB-SC tail), confirming that M3b's
burial correction (`D1` + `D2` + `D2b`) is the right next term.

**44-domain `panel44` zero-correction evaluation (4 seeds x 10,000 tu on `beagle3`, `t = 2,000..10,000`,
all 3 GPU jobs `66627993`, `66627994`, `66631357` COMPLETED `0:0`, all 44/44 domains finite in every seed):**

| arm (`panel44`, `n = 44`) | mean TM (median) | `TM > 0.5` | mean RMSD (median) | `Rg / Rg_nat` | sub-3 A BB-SC clashes (closest) | `nbr10` ratio | `KE/1.5kT` | `CNmax` |
|---|---|---|---|---|---|---|---|---|
| M2b `CG-DM` (no BB-SC), `T=0.942` | 0.365 | - | 5.48 A | 0.969 | 8.3 / dom (0.42 A) | 1.14 | - | - |
| M2b `CG-DM` (no BB-SC), `T=0.80` | 0.511 | - | 3.64 A | 0.953 | 8.3 / dom | - | - | - |
| **M3a `CG-DM + BB-SC` (3-atom), `T=0.942`** | **0.635 (0.651)** | **84.9%** | **2.51 A (2.43)** | 0.946 | **0.0 / dom (2.60 A)** | 1.125 | 1.015-1.059 | 2.07 A |
| **M3a `CG-DM + BB-SC` (3-atom), `T=0.80`** | **0.663 (0.676)** | **93.0%** | **2.27 A (2.18)** | 0.942 | **0.0 / dom (2.81 A)** | 1.132 | 1.013-1.053 | 2.02 A |
| **M3a `CG-DM + BB-SC` (4-atom intgo), `T=0.80`** | **0.663 (0.665)** | **91.9%** | **2.26 A (2.25)** | 0.947 | **0.0 / dom (2.72 A)** | 1.122 | 1.016-1.061 | 1.99 A |
| Released `ff3.0` (trained), `T=0.80` | 0.704 | - | 2.02 A | 0.967 | - | - | - | - |

Paired comparisons (`upside4/m2b_panel.py compare`, 44 domains, 95% bootstrap CI, Wilcoxon `p`):

* **M3a vs M2b at `T=0.942`:** `+0.270 TM` `[+0.242, +0.298]` (`p = 1e-13`), `-2.97 A RMSD` `[-3.27, -2.68]`
  (`p = 1e-13`); beta domains jump `+0.316 TM` (`0.379 -> 0.695`), mixed `+0.308` (`0.353 -> 0.662`), helix
  `+0.227` (`0.341 -> 0.568`).
* **M3a vs M2b at `T=0.80`:** `+0.152 TM` `[+0.124, +0.180]` (`p = 3e-11`), `-1.37 A RMSD` `[-1.65, -1.10]`
  (`p = 5e-12`). Sub-3 A SC-to-foreign-BB clashes fall from `8.3/domain` (closest `0.42 A`, 44/44 domains) to
  **`0.0/domain`** (closest `2.81 A`, cleaner than native `2.40 A`).
* **M3a zero-correction vs released `ff3.0` at `T=0.80`:** `-0.041 TM` `[-0.062, -0.020]` (`p = 3e-4`),
  `+0.25 A RMSD` `[+0.07, +0.42]` (`p = 0.02`). Physical `BB-SC` alone closes ~79% of the M2b-to-`ff3.0` gap
  with zero trained side-chain parameters; on beta domains (`n=9`) zero-correction M3a already reaches
  `0.716 TM` (`100.0% > 0.5`, median RMSD `1.89 A`) vs `ff3.0`'s `0.742` (`p = 0.3`). The remaining `-0.041`
  gap splits cleanly into the two unmodeled physical defects: over-compaction on 44/44 domains (`Rg/Rg_nat`
  `0.942` vs `0.967`, `p = 1e-13`; `nbr10` ratio `1.132`) and high-charge domains (`charged > 27%`: `-0.048 TM`,
  `+0.36 A`, `p = 0.01`; like-charge contacts `2.09x` native vs `charged < 27%` `+0.13 A`, `p = 0.5`).
* **Integrated carbonyl O vs placed carbonyl O on 44 domains (`upside3.md` 7.5 item 4, `T=0.80`):**
  `+0.000 TM` `[-0.012, +0.012]` (`p = 0.8`), `-0.01 A RMSD` (`p = 0.7`), zero GPU speed overhead (`1,687 s`
  vs `1,683 s` per 44-system seed), reduced over-compaction (`Rg/Rg_nat` `0.947` vs `0.942`, `+0.005 [+0.003, +0.007]`,
  `p = 6e-5`), tighter `CNmax` (`1.99` vs `2.02 A`), and fewer bad solves (`2,277` vs `2,494`).

### 4.31 M3b: Stage A zero-init spline correction layer and ConDiv + L4 + N2 GPU trainer (2027-01-01)

M3b builds the additive correction `E_total = E_CG_ref + dE_theta` on top of the immutable reference
tables (`sidechain_pair.h5` and `bb_sc.h5`) and adds the Stage A many-body spline nodes (`upside3.md`
8.3.5) on both CPU and CUDA.

**Separate `/correction` loading and radial-only trainable mask (`py/cg_pair_config.py`, `py/cg_correction.py`).**
`short_interaction_param`, `long_interaction_param`, and `bb_sc_interaction_param` sum `/table + /correction`
at config-write time, leaving `/table` strictly untouched on disk. Only interior radial B-spline knots are
trainable (`inner_freeze = 3` protects the physical `r <= 1.4 A` core and `c[0] == c[2]` slope continuity;
`outer_freeze = 3` holds exact zero value and slope at cutoff). Homotypic F4b pairs tie paired products
`(2m, 2m+1)` so `CGShortPairInteraction::is_compatible` holds identically after every update.

**Subtlety caught by end-to-end FD testing (`tests/test_cg_correction.py`).**
`InteractionGraph<symmetric=true>::get_param_deriv()` writes `edge_param_deriv` into `(t1, t2)` AND
`edge_param_deriv_exchanged` into `(t2, t1)`. On exchange-invariant radial slots, `g[i, j]` already holds
the full unordered-pair derivative for `i != j`, while `g[i, i]` holds `2 * dE/dc` for `i == j`. Using
`0.5 * (g[i, j] + g[j, i])` for `i != j` and `0.5 * g[i, i]` for `i == j` matches end-to-end central FD
through `.h5 -> upside_config -> Upside.energy` to `< 1e-3` across all four groups (`short/f0b`, `short/f4b`,
`long`, `bb_sc`).

**Zero-initialized Stage A many-body nodes (`src/spline.h`, `src/environment.cpp`, `src/device_environment.cu`,
`src/cg_pair_interaction.h`, `src/cg_pair.cpp`, `src/device_cg_pair.cu`, `py/cg_stage_a.py`).**
All four Stage A terms from `upside3.md` 8.3.5 initialize to exact zero energy/force with nonzero gradients:

* **Burial + D2b:** added `DeviceNonlinearCoupling` (`src/device_environment.cu`) so `nonlinear_coupling_environment`
  runs on GPU with `n_restype^2` untied weights (400 for canonical 20 AAs; generalized from hardcoded 20/400).
* **D1 (`bb_burial_pairing_spline`):** 2D clamped cubic B-spline `E(sc_coverage, hbond_pairing)` per backbone
  polar site (`site_type` 0 = NH donor, 1 = CO acceptor), reading `environment_coverage_hb` and continuous
  `protein_hbond` column 6 with exact `dE/dh` pullback and `param_deriv`, CPU + CUDA.
* **D2 (`cg_residue_density` + `cg_density_pair`):** 2D clamped cubic B-spline `E(r_ij, (N_i + N_j)/2)` out
  to 10.5 A (17x6 knots) on prior-merged residue beads outside BP (no cycle). Directly reusable for CG-AA's
  two-limit burial mixing `lambda(N_A, N_B)(W_water - U_dry - dB)`.
* **D3:** wired per-type `(E_alpha, E_beta, E_other)` offsets into `hbond_energy/parameters[12:]`.

**Verification.**

* `tests/test_cg_correction.py` (2/2), `tests/test_cg_stage_a.py` (2/2), `tests/test_train_stage_a.py` (2/2),
  full Upside 4 suite: **54 passed**.
* `tests/node_fd.py` on nonzero 4-atom integrated-O + BB-SC + Stage A config: **bad 0** on every force and
  parameter derivative line (`bb_burial_pairing_spline`, `cg_density_pair`, `nonlinear_coupling_environment`,
  `hbond_energy`, `cg_pair_short`, `cg_pair_long`, bonded/rama).
* `tests/regress.py compare` vs `runs/m16_baseline/pre_m16.npz`: **0 of 4,055 arrays differ**.
* `beagle3` A40 GPU parity & smoke test (`66629908`, `COMPLETED 0:0` in 1m34s, isolated build
  `/project/trsosnic/yinhan/upside4/m3b_build/obj`): `tests/device_v1.py` **0 failed** across all 1,584
  quantities on 4 nonzero Stage A configs (`chig_sa_nz_3` 384, `chig_sa_nz_4` 408, `ubq_sa_nz_3` 384,
  `ubq_sa_nz_4` 408), plus 2-step GPU `train_stage_a.py` ConDiv + L4 smoke test on `chig` + `ubq`
  (`md=19.6/20.0 s`, `KE/1.5kT 0.980-1.035`, `CNmax <= 1.93 A`, `0 bad solves`, `0 NaN`, `STAGE_A_DONE`).

### 4.32 M3c: zero-retraining constant-pH, ligand binding, and CG-AA two-limit burial with zero engine edits (2027-01-01)

M3c validates the architectural payoff of M1.6's no-hardcoded-counts contract and M3b's `cg_density_pair`
node: constant-pH titration, small-molecule ligand binding, and CG-AA (`DES-Amber / TIP4P-D`) two-limit
burial mixing all run natively on both CPU and CUDA (`tests/device_v1.py` **0 failed**) with **zero
changes to `src/`** and **zero retraining of `dE_theta`**.

**1. Zero-retraining constant-pH titration (`py/cg_ph_dm.py`, `tests/test_cg_ph.py` 2/2 passed).**
* Appends physical dry-MARTINI tables for titratable protonation states (`ASH`, `GLH`, `HIP`, `LYN`, `CYM`)
  to a copy of `sidechain_pair.h5` with zero `/correction`, preserving every canonical protein-protein table
  bit-for-bit.
* **Dynamic BP constant-pH (`CYS`/`CYM`):** packs `3 + 3 = 6` `(protonated + deprotonated)` states into
  one 6-state BP node inside `cg_pair_short` and adds the exact Henderson-Hasselbalch 1-body offset
  `+-(pH - pKa) * ln(10)` (unit BP `kT = 1`) to `placement_scalar_cg`. Because `cg_pair_long` runs outside
  BP on the parent residue type (`CYS`), `patch_config_for_dynamic_ph` folds the short-range part of
  `E_long(alt, partner) - E_long(parent, partner)` into `short_param[alt_s, partner_t]` so
  `E_long(parent, partner) + E_short_bp(alt_s, partner_t)` reproduces the full dry-MARTINI interaction inside
  7.0 A. Verified: isolated `GGCGG` matches `1 / (1 + 10^(pKa - pH))` to `< 1e-4` across pH 6..11; facing
  `LYS+` stabilizes `CYM-` while facing `GLU-` destabilizes it; `device_v1.py` **0 failed**.
* **Static protonation swap (`ASP`/`ASH`, 6 rotamers each):** replaces residue/bead types in both
  `cg_pair_short` and `cg_pair_long`. Verified: `E(ASP) - E(ASH)` has exact physical sign near `LYS+` vs
  `GLU-`, and `device_v1.py` **0 failed**.

**2. Zero-retraining small-molecule ligand builder (`py/cg_ligand_dm.py`, `tests/test_cg_ligand.py` 2/2 passed).**
* Represents each rigid small-molecule ligand (`benzene` `3 x SC4`, `benzoate` `3 x SC4 + Qa(-1)`,
  `acetate` `Qa(-1)`) by a 3-atom centred reference triangle `(L0, L1, L2)` appended to `/input/pos`, held
  rigid by 3 `Distance3D + Spring` harmonic bonds (CPU & CUDA native) and registered as a new frame in
  `affine_alignment`. Every ligand bead is placed via `placement_fixed_point_vector_vector` and
  `placement_fixed_point_vector_only_cg` and appended as a 1-state (`n_rot = 1`) bead to `cg_pair_short`
  and `cg_pair_long` with a shared `sequence_id >= n_prot_res + 10` (automatically excluding rigid
  intramolecular self-pairs while keeping all protein-ligand pairs active).
* Verified: exact `0` interaction at 50 A (`< 1e-4 E_up`); benzoate binds `LYS+` (`< -0.5 E_up`), is
  repelled by `GLU-` (`+1.5 E_up` shift), and attracts `PHE`; benzene attracts `PHE` (`< -0.5 E_up`);
  analytical force + off-center torque pullback on all 3 ligand rigid-frame atoms matches central FD
  (`< 5e-3`); `device_v1.py` **0 failed**.

**3. Force-field-agnostic CG-AA two-limit burial builder & BU2 pilot (`py/cg_aa_pilot.py`, `tests/test_cg_aa_pilot.py` 3/3 passed).**
* `compute_bu2_ka` and `passes_bu2_gate` compute bound and McMillan-Mayer excess association constants in
  `M^-1` and gate against Springs & Haake (1977) (`0.37 M^-1` guanidinium-acetate, `0.31 M^-1`
  butylammonium-acetate, factor-2 cut); verified against analytic square-well integrals to `< 2e-3`.
* `fit_d2_two_limit_table` and `write_cg_aa_stage_a_h5` compile any parent FF's `lambda(N_bar) * (W_water(r) - U_dry(r))`
  directly into `stage_a.h5` `d2_density/table` (`17 x 6` clamped 2D B-spline with exact zero cutoff at
  10.5 A, beside exact-zero trainable `d2_density/correction`) and Radzicka & Wolfenden (1988) transfer free
  energies `(1 - lambda(N)) * dG_transfer` into `burial/coeff`.
* Verified in `ue.Upside`: C++ `cg_density_pair` matches Python 2D B-spline evaluation to float32 rounding
  (`< 5e-3 E_up`) and the continuous analytic curve to `~0.02 E_up` (6-knot density spline fidelity) in both
  exposed (`N_bar ~ 0`) and buried (`N_bar ~ 4.15`) geometries; water screening of an `ARG-GLU` salt bridge
  drops cleanly upon burial; `device_v1.py` **0 failed** (360/360 quantities); OpenMM `DES-Amber / TIP4P-D`
  umbrella-sampling driver generates and syntax-compiles cleanly.

**Engineering note (macOS ARM64).** Importing `torch` and `upside_engine` (`libupside.dylib`) in the same
macOS Python process segfaults due to colliding `libomp.dylib` runtimes. Keeping all runtime/config builders
(`cg_ph_dm.py`, `cg_ligand_dm.py`, `cg_aa_pilot.py`, `cg_stage_a.py`, `cg_correction.py`) pure NumPy/SciPy
eliminates this collision across all engine workflows.

### 4.33 M4 prep: exact FD-verified experimental thermodynamic reweighting targets (`I1`, `N3`, `H5`) (2027-01-01)

Added `py/cg_exp_targets.py` (pure NumPy/SciPy, zero engine edits) and wired all three M4 experimental
targets (`upside4.md` 3 Pillar 3) as independent opt-in flags (`--idr-targets`/`--w-idr`,
`--dg-targets`/`--w-dg`, `--hdx-targets`/`--w-hdx`, all default off) inside `upside4/train_stage_a.py` so
each can be switched on one at a time per `upside3.md` 2.2:

* **`I1` (IDR SAXS `Rg`):** exact fluctuation-response gradient `d<Rg>/dtheta = -(1/T) Cov_w(Rg, dE/dtheta)`.
* **`N3` (Tsuboyama `dG_fold` and mutant `ddG`):** exact free-energy difference gradient
  `d(F_unf - F_nat)/dtheta = <dE/dtheta>_unf - <dE/dtheta>_nat` plus Zwanzig reweighting shift helper.
* **`H5` (Ferrari mHDX-MS opening `dG_op`):** uses a strictly frozen geometric `FrozenHDXOpenEstimator`
  decoupled from trainable `stage_a` burial weights (`d(dG_op,i)/dtheta = +Cov_w(O_i, dE/dtheta) / (p_i(1-p_i))`).

Verified in `tests/test_cg_exp_targets.py` (2/2 passed) + `tests/test_train_stage_a.py` (2/2 passed):
end-to-end central finite differences through `.h5 -> upside_config -> Upside.energy -> StageAParamState.project_grad`
on thermally relaxed trajectories agree to `< 2e-3` relative error on all three targets simultaneously
(exciting both pair-table and Stage A many-body parameters), and `train_stage_a.run_step` accepts each
target independently while leaving baseline behavior unchanged when weights are zero.

### 4.34 Stage A `pilot12` diagnostic: Bayesian `1/N` L2 prior scaling defect caught and fixed (2027-01-01)

Inspecting `m3b_pilot12` (`66630041`, 12 fold-balanced `mdCATH` domains on `beagle3`) at Steps 0-6 via
`upside4/stage_a_report.py` turned up two results:

1. **FF-alignment diagnostic confirmed on Step 0:** `salt_bridge` drew the largest mean residue-pair
   correction (`mean_L2 = 0.3506`, led by `ARG-GLU` `0.4089` and `ARG-ASP` `0.3984`), followed by
   `aromatic` (`0.2844`), while `hydrophobic` was smallest (`0.1287`), matching the `BU2` salt-bridge
   defect and M1.5f aromatic residual directly from real protein dynamics.
2. **Over-strong L2 prior caught by Step 6:** between Step 1 and Step 7, `short/f4b` L2 shrank from
   `2.634` down to `0.624` and `short/f0b` from `1.129` to `0.394`, pinning every pair knot to
   `max|c| <= 0.07 E_up` while global terms (`burial`, `d1_bb`, `d3_hbond`) moved cleanly to `0.140 E_up`.
   Root cause: `train_stage_a.py` averaged the ConDiv gradient over `N = len(codes)` domains (`g /= N`)
   while adding `(t0 / sigma^2) * theta` without dividing by `N`, making the effective prior variance
   `sigma^2 / 12` (`sigma_eff = 0.14 E_up`) and crushing rarer residue pairs back toward zero.

Fixed `StageAParamState.adam_step` to use the exact MAP scaling `(t0 / (n_domains * sigma^2)) * theta`
and added `--prune-step-trajs` for longer runs (`tests/test_train_stage_a.py` 3/3 passed). `pilot12`
finishes as the tight-prior control, followed by `pilot12_map` isolating this single fix against it.
