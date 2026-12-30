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
