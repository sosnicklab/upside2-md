# Upside 4: Swappable Reference-FF Spline Base + Zero-Init Many-Body Correction

**Status (2026-12-28): PROTOTYPES v1-v3 EVALUATED; REDESIGN SPEC READY FOR NEXT AGENT.**
- Working branch / directory: `upside4` worktree at `/Users/yinhan/Documents/upside4-md` (linked to `/Users/yinhan/Documents/upside2-md`; `origin/upside4` is at commit `0d0ca5f`, v2+v3 prototype edits remain unstaged locally).
- Companion reference: `/Users/yinhan/Documents/upside2-md/upside3.md` (source of `§7.4`, `§7.5`, `§8.2-§8.6`, `§10`) and `/Users/yinhan/Documents/upside2-md/up.md` (exact HDF5 `.up` and `.h5` schemas).
- Purpose of this document: complete handoff specification for an agent (e.g. Claude 5) to design, implement, verify, and train the redesigned Upside 4 without repeating the failure modes already measured in v1-v3.

---

## 1. Non-Negotiable Rules for Any Implementing Agent

Read `/Users/yinhan/Documents/upside2-md/AGENTS.md` and `/Users/yinhan/Documents/upside2-md/up.md` before editing any code or `.h5`/`.up` file. Enforce every rule below without exception:

1. **NO GUARDS:** Never skip non-finite pairs/gradients, clamp/cap forces or energies, catch blow-ups and continue, or weaken a test threshold so a run finishes. If something produces NaN or diverges, localize and fix the physical/mathematical cause.
2. **Spline tables equal their published form:** Every reference-FF spline table must match its analytic/free-energy functional form (including cutoff switching and reaction-field/shifted-LJ conventions) verified numerically after explicit unit conversion. Never tabulate a bare truncation or ad-hoc smoothing.
3. **Verify before trusting any code or submitting GPU runs:**
   - Every new or edited energy term and parameter derivative must pass 4th-order central finite differences (`tests/node_fd.py` in C++ or `pytest` in Python) to relative error `< 1e-8`, plus SE(3) invariance/equivariance and chirality checks.
   - Any C++ engine change must pass `tests/regress.py compare` showing only intended arrays changed.
   - Every dynamics run must be checked on physical observables (`KE/1.5NkT` near `1.0`, `CNmax`, `Rg`, `TM`, `Q`, swap acceptance, round trips, MBAR), never on exit code 0 alone.
4. **Coherence and Clean Slate:** Write clean unified implementations; do not pile patches on patches, leave commented-out dead blocks, or add legacy fallback toggles. Never modify any `.venv/`.
5. **Version Control:** Leave all edits unstaged and uncommitted until the user reviews them. Never run `git add`, `commit`, `push`, `reset`, or `stash` unless explicitly requested.
6. **Cluster Rules (`~/.claude/midway3.md`, `remote_jobs.md`):**
   - Never run a CPU job on a GPU node (`beagle3`, `gpu`, `gpu2`). Every GPU job must request `--gres=gpu:N` and actually run on the GPU; immediately run `scontrol show job <id> | grep gres/gpu` after every submission and cancel at once if empty.
   - On midway3, ALWAYS pass `--partition=beagle3 --qos=beagle3` (or `beagle3-long`) on the `sbatch` CLI because midway3's profile sets `SBATCH_PARTITION=caslake`, which overrides `#SBATCH`.
   - CPU jobs go to midway2 `broadwl` (via `~/.ssh/cm-mdw2.sock`), never midway3 `caslake` unless requested. Never touch `hdx-hi` / `hdx-urea` on `beagle3-long-prio`.
   - Keep Upside 4 cluster data/runs under `/beagle3/trsosnic/yinhan/upside4-md/` (single-file `.pt`/`.h5` bundles to save inodes; `/project` stays prioritized for active `ff3.0` campaigns).
   - Record all remote jobs ONLY in `/Users/yinhan/Documents/upside2-md/remote_jobs.md`.

---

## 2. Measured Baseline: What Upside 4 Prototypes v1-v3 Proved (Do Not Repeat)

The first PyTorch prototype (`upside4/` on the `upside4` branch) implemented a standalone 3-atom `(N, CA, C)` SE(3)-invariant neural EBM (`568k` params, AF2 local triangle updates, local IPA, AF3 AdaLN-Zero, Boltz-2 PairFormer CFG conditioning + `4*sigma*(1-sigma)` search bridge) trained with Stage 1 force matching + torsional DSM and Stage 2 replay CD on `601` domains (`456 upside456` + `100` mdCATH + `45` PED IDPs).

### Measured Scorecard vs `ff3.0`

| Metric | `ff3.0` (`upside --gpu`) | Upside 4 v1 (`u4_556`) | Upside 4 v2 (`u4_v2_601`) | Upside 4 v3 (`u4_v3_601`) |
| --- | --- | --- | --- | --- |
| `panel44` mean TM | **`0.704`** (`20,000 tu`) | `0.800` (`10 ps`, high friction) | `0.610` (`none`) / `0.625` (`dual`, `30 ps`) | `0.420` (`none`) / `0.416` (`dual`, `30 ps`) |
| `panel44` trimmed RMSD (A) | **`1.89 / 2.02`** | `1.41 / 1.41` (`10 ps`) | `2.46 / 2.41` (`30 ps`) | `3.89 / 3.94` (`30 ps`) |
| Val force RMSE (kcal/(mol*A)) | n/a | `11.16` (phys `12.37`) | `10.9455` (phys `12.31`) | `10.9741` (phys `12.31`) |
| `RNaseHI` T-REMD `acc` | `0.25-0.76` | `0.02` | `0.024` | **`0.422`** (`none`) / `0.395` (`dual`) |
| `RNaseHI` $\sigma$-HREX `acc` / `rt` | n/a | `0.02` / `0` | `0.024` / `0` | `0.019` / `0` |
| `IDR_A1_LCD` globule frac | `0.32-0.61` (`ff2.1/pre31`) | `0.44` (`none`), `1.00` (`dual`) | **`0.00`** (all 3 modes) | **`0.00`** (`Rg = 33.5 A`) |
| `IDR_ACTR` globule frac | `0.68-0.77` (`ff2.1/pre31`) | `0.00` (`6 ps`) | `0.61-0.77` (trapped) | **`0.00`** (`Rg = 18.2 A`, `exp 25.0`) |
| A100 step time (`B=16`, `L=40/76/155`) | microseconds/day | `4.92 / 4.80 / 9.99 ms/rep` | `0.67 / 1.76 / 7.08 ms/rep` | `0.67 / 1.77 / 7.05 ms/rep` |

### Four Root Causes Diagnosed (Why Retuning v3 Is a Dead End)

1. **Incompatible multi-$\sigma$ objectives:** Cartesian all-atom Force Matching at $\sigma = 0$ and wrapped-dihedral Torsional DSM at $\sigma \ge 0.05$ target two different probability distributions. Even after replacing `16*pi` Fourier features in `CondEmbedding` with a smooth polynomial basis in v3, `2RN2` still had a `+377 kcal/mol` energy cliff across $\sigma \in [0, 0.07]$ (`-269 -> +108 kcal/mol`). Tightening `s_min = 0.08 rad` (v2) held natives only by freezing $\sigma$-HREX; loosening `s_min = 0.20 rad` + `cd_margin = 0.35` (v3) leaked into $\sigma = 0$ and melted natives in `30 ps`.
2. **Stage 2 replay MD (`50 fs`) never visited real misfolds:** `25 steps * 2 fs = 0.05 ps` moves atoms `< 0.2 A`, so Stage 2 contrasted native crystals only against fresh random coils, never against `2-6 A` near-native compact misfolds.
3. **High-variance CG force noise on too few force-labeled proteins:** Only `90` of `541` training domains had forces (`410` `upside456` domains were static crystals), with irreducible 3-atom force noise `~10.95 kcal/(mol*A)` (`R^2 ~ 0.21`). Learning basic H-bonds, helices, and core packing from scratch failed on `30 ps` timescales.
4. **Atomistic covalent springs (`k_bond = 700`) + dense `O(L^2)` neural layers cap timescale:** `dt <= 3 fs` at `7 ms/rep` (`L=155`) yields only `~37 ns/day` on an A100, far too slow for folding equilibria or real ConDiv sampling.

### Verified Engineering Lessons to Keep

- **Keep:** Smooth low-order thermodynamic `CondEmbedding` (never `16*pi` Fourier features in `T` or `sigma`; fixed `RNaseHI` T-REMD from `0.024` to `0.422`), exact aqueous Debye-Huckel electrostatics in `PhysicalBaseline` (`I = 150 mM`, `eps_r = 78.3`, `lambda_D = 7.85 A`, `C^2` quintic switch `[32, 40]` A; fixed `ACTR` collapse), PED IDP ensembles in training (`fixed A1-LCD collapse`), `RMSNorm` on frozen Boltz-2 PairFormer `(s, z)` + balanced CFG (`flipped evo dual from -0.06 to +0.015 TM`), and CUDA-Graph `torch.compile(mode="reduce-overhead", dynamic=False)` with `torch._inductor.config.triton.mix_order_reduction = False` + `module load gcc/12.2.0` + `CXX=$(which g++)`.
- **Reusable cluster assets already built under `/beagle3/trsosnic/yinhan/upside4-md/data/`:**
  - `train_u456_mdcath100_idp45.pt` (601 domains, 167.4 MB, 1 inode)
  - `msa_cache.json.gz` (740 targets, median depth 256, 5.4 MB)
  - `evo_boltz2.pt` (740/740 Boltz-2 PairFormer embeddings `s: Lx384, z: LxLx128`, 3.90 GB)
  - Read-only CUDA PyTorch venv: `/beagle3/trsosnic/yinhan/boltz_hdx/.venv` (`module load gcc/12.2.0 python/3.11.9`)

---

## 3. Redesigned Upside 4 Architecture

Unify the user's reference-FF coarse-graining concept ([upside3.md §7.4](file:///Users/yinhan/Documents/upside2-md/upside3.md#L646-L1085)), the remaining structural upgrades in `upside3.md` (`§7.5`, `§8.2-§8.6`), and Upside 4's modern training/sampling stack into one additive Hamiltonian:

$$E_{\text{total}}(x;\,\text{FF},\,\text{pH},\,\text{lig}) = E_{\text{CG}}^{\text{ref}}(x;\,\text{FF},\,\text{pH},\,\text{lig}) + \Delta E_\theta(x)$$

### Pillar 1: Swappable Physical Reference-FF Spline Base $E_{\text{CG}}^{\text{ref}}$ (Zero Trained Parameters)

Every term in $E_{\text{CG}}^{\text{ref}}$ is physically derived from a published reference force field and stored as exact spline tables in `.h5` (strictly separate from the trained correction so $E_{\text{CG}}^{\text{ref}}$ stays auditable against its derivation):

1. **Unified 4-atom `(N, CA, C, O)` backbone ([upside3.md §7.5](file:///Users/yinhan/Documents/upside2-md/upside3.md#L1185-L1254)):**
   - Integrate carbonyl `O` directly as a dynamic particle (physical `C=O` bond, angles, and planarity springs matching Upside's soft CG stiffness `<= 48 E_up/A^2` so CG timesteps `dt = 0.009-0.015 tu` remain valid).
   - Eliminates per-step `O` placement/pullback and deletes the hybrid's frozen-O slot hack; amide `H` remains placed unless benchmarked otherwise.
   - Backbone H-bond geometry, NDRD Ramachandran baseline, and backbone sterics sit in the physical CG base.
2. **Coarse-grained side-chain pair tables from any published FF ([upside3.md §7.4](file:///Users/yinhan/Documents/upside2-md/upside3.md#L646-L1085)):**
   - **Shared conformer & bead definition** (extending `py/martini_build_tables.py`'s `_sidechain_conformers` / `_run_sc_task`): one CG bead per rotamer state (placed at each state's heavy-atom centroid, fixed before derivation) carrying a **bounded local frame (`F4b`)**, where angular spline coefficients are strictly bounded in `[-1, 1]` to prevent false steric wells outside sampled poses.
   - **Two-limit burial mixing (removes water/core double counting):**
     $$V_{\text{SC}}^{\text{ref}}(x, N_A, N_B) = U_{\text{dry}}(x) + \lambda(N_A, N_B)\big(W_{\text{water}}(x) - U_{\text{dry}}(x) - \Delta B\big)$$
     - $U_{\text{dry}}$: pair free energy without solvent (integrating each state's internal conformers).
     - $W_{\text{water}}$: dilute explicit-water pair PMF (no implicit-solvent substitute; `upside3.md §7.4` showed GB reproduces TIP3P overbinding).
     - $\lambda(N_A, N_B) \in [0, 1]$: physical water-accessible contact fraction tabulated as a spline of the rotamer-prior coverage $N$ (computed before BP so there is no cycle; in membrane hybrids, $N$ counts lipid tails too).
     - Burial term $B$: water-to-core (cyclohexane) transfer free energy computed from the same reference FF.
   - **Two initial parent FFs to build and compare:**
     - **`CG-DM` (dry MARTINI side chains) first:** solvent is already implicit in dry MARTINI's shifted-LJ + reaction-field parameters (`1.2 nm` cutoff), so all `210` type pairs are fast numerical Boltzmann integrals with zero umbrella sampling. Also unifies protein-protein and protein-lipid interactions under one parent in the hybrid.
     - **`CG-AA` (`DES-Amber / TIP4P-D`, checked against `ff19SB / OPC`):** chosen after 4 literature reviews in `upside3.md §7.4`. Before full production, run the `BU2` pilot check on guanidinium-acetate (`0.37 M^-1`), butylammonium-acetate (`0.31 M^-1`), water-to-cyclohexane analogue transfer (`Radzicka & Wolfenden`), and NMA dimer in CCl4 vs water. Any additional FF (`CHARMM36m`, `a99SB-disp`, etc.) plugs into the exact same builder interface.
     - **Future polarizable QM-MLIP parent (e.g., D. E. Shaw PENNe, Dec 2026, or open equivalents):** once weights/code for a biomolecular polarizable MLIP (short-range equivariant NN + explicit long-range electrostatics, self-consistent polarization, and dispersion trained on coupled-cluster QM) are available, plug it into the same two-limit `U_dry` / `W_water` / transfer-burial `B` builder, particularly for buried pKa shifts, cation-pi/aromatic packing, and polarizable ligands, and score it against `DES-Amber` and `ff19SB/OPC` via $\|\Delta E_\theta\|$. Keep the builder FF-agnostic so no engine changes are needed when swapping parent FFs.
3. **Zero-retraining physical extensions enabled automatically by $E_{\text{CG}}^{\text{ref}}$:**
   - **pH changes (constant-pH titration):** Build physical CG spline tables for both protonated and deprotonated states (`ASP/ASH`, `GLU/GLH`, `HIS/HID/HIE/HIP`, `LYS/LYN`, `CYS/CYM`) from the same reference FF and add the exact titration chemical potential $\Delta G_{\text{prot}}(\text{pH}) = \pm (\text{pH} - \text{pK}_a^{\text{ref}}) k_B T \ln 10$ to each state's 1-body energy inside Upside's discrete state / BP solver. Because the burial mixing $\lambda(N_A, N_B)$ shifts buried titratable residues smoothly toward $U_{\text{dry}}$, pKa shifts upon burial emerge physically without retraining $\Delta E_\theta$.
   - **Ligand binding:** Build physical protein-to-ligand spline tables $V_{\text{CG}}^{\text{prot-lig}}$ from any small-molecule FF (`OpenFF`, `GAFF2`, `CGenFF`, or `MARTINI 3`) using the exact same conformer Boltzmann-sum + two-limit burial mixing pipeline as `martini.h5` (untrained, physical), allowing a ligand to transition cleanly from bulk water into a buried pocket without retraining the protein correction layer.
   - **Dry-MARTINI membrane hybrid sync:** Rebuild `/sc_table` (`martini.h5`) from the exact same shared conformer definition and `F4b` frame, adding azimuthal dependence $\phi$ where the diagnostic shows error.

### Pillar 2: Zero-Initialized Correction Layer $\Delta E_\theta(x)$ (FF Diagnostic + Many-Body Physics)

Every trainable parameter in $\Delta E_\theta(x)$ initializes to **exact zero** and is trained under an **L2 prior toward zero** (and stored separately from $E_{\text{CG}}^{\text{ref}}$ in the `.h5` file):

- **Quantitative FF Alignment Diagnostic:** Training $\Delta E_\theta$ under identical data and L2 regularization on top of `DES-Amber`, `ff19SB/OPC`, `CHARMM36m`, or `CG-DM` turns the learned correction magnitude $\|\Delta E_\theta\|$ (global, per residue pair, per burial bin, and per secondary-structure class) into an objective score of how well each reference FF agrees with experimental folding, HDX, and IDR data. At equal held-out accuracy, the FF requiring the smallest $\|\Delta E_\theta\|$ is the stronger physical prior.
- **Stage A (Build & Prove First: Pure Spline Correction inside `upside --gpu`):**
  1. **Linear pair-table correction $\Delta V_{\text{pair}}$** on the exact same grid as $V_{\text{CG}}^{\text{ref}}$ (runtime table = $V_{\text{CG}}^{\text{ref}} + \Delta V_{\text{pair}}$; keeps radial coefficients trainable with angular tables fixed at the CG fit so zero-init gradients are nonzero).
  2. **Targeted many-body spline upgrades from `upside3.md §8.3.5`:**
     - **D1:** 2D spline `E(side-chain coverage, H-bond pairing)` replacing backbone desolvation's 1D sigmoid (buried H-bonds stronger than exposed; addresses both large-protein globules and hybrid TM1 opening).
     - **D2 + D2b:** Density-switched side-chain contacts (pair energy modulated by a spline of both residues' prior coverage $N$, AWSEM / AF2-triangle analogue) + 400 untied burial weights.
     - **D3 (per-type only):** Per-type alpha/beta H-bond offsets (strictly NO secondary-structure-dependent cooperativity that rewards helical misfolds; `upside3.md §8.6`).
     - **D4:** Per-type hydrophobic heat-capacity coefficient $\Delta C_p(T)$ for size-dependent $T_m$ and REMD ladders.
     - Optional follow-ups from `upside3.md §8.5`: glycine neighbor-context map (`architecture.md`), conservative membrane lateral pressure $\int P(z)A(z)\,dz$, and `A+` units (`T_ref_K.dat` + `/input/units`).
  - **Why Stage A first:** Runs directly inside the validated batched `upside --gpu` C++/CUDA engine at microsecond folding timescales (100-1000x faster in biological time than PyTorch MD), and every error is interpretable directly from the spline tables.
- **Stage B (Optional: Lightweight `O(L*k)` Equivariant Neural Many-Body Residual $\Delta E_{\text{NN},\theta}(x, T)$):**
  - Only pursue if Stage A's fixed spline forms leave measurable many-body residuals on held-out HDX, large-protein de novo folding, or IDRs.
  - Architecture constraints learned from v1-v3:
    - Strictly **`O(L * k)` k-NN neighbor graph** (`k <= 24`, `r_cut = 12 A`, NO dense `O(L^2)` triangle updates).
    - Smooth low-order thermodynamic `CondEmbedding` in `T` (NO `16*pi` Fourier features).
    - Zero-initialized output projection + L2 prior toward zero, leaving $E_{\text{CG}}^{\text{ref}}$ untouched so pH titration, ligands, and membranes keep working with zero retraining.
    - Keep long-range physics (17.5 A pair table, Debye-Huckel electrostatics, burial mixing) strictly explicit/analytical (matching PENNe's physics-plus-local-NN split), and keep $\Delta E_{\text{NN},\theta}$ strictly local and conservative (scalar energy differentiated to forces; do not use direct derivative/Hessian prediction such as HIP, *Nature Comp Sci* 2026, inside the MD engine).
    - Never use mismatched torsional DSM alongside Cartesian energies.

### Pillar 3: Training Objectives & Sampling (Fixing ConDiv and Upside 4 v1-v3)

Train one unified physical Hamiltonian $E_{\text{total}}(x, T)$ with **no $\sigma$-cliff**:

1. **Compact-misfold negative design (`L4`, [upside3.md §8.3.5](file:///Users/yinhan/Documents/upside2-md/upside3.md#L1747-L1777)):**
   - Maintain a persistent replay buffer of **real coil-collapsed globules** (`T = 0.80`, thousands of `tu` on `upside --gpu`, NEVER 50 fs) alongside native-started replicas so compact non-native traps are explicitly pushed above the native basin.
2. **Large-protein coverage (`L5`) + Class balance (`N2`):**
   - Include `151-500`-residue proteins via 100-residue frozen-context crops (`/input/fix_rigid/atom_indices`, `upside3.md §8.3.5 L5`).
   - Inverse-class-frequency weighting (`N2`, `§8.6`) to eliminate the 4:1 sheet-poor bias that gave `ff3.0` a helix lean on small beta proteins (protein G/L, NuG2, WW domain, gpW).
3. **Experimental thermodynamic targets via MBAR / DiffTRe reweighting (in user priority order from `§1.2`: HDX -> Large Proteins -> IDRs):**
   - **H5 (HDX, [§8.2](file:///Users/yinhan/Documents/upside2-md/upside3.md#L1361-L1486)):** Fit Ferrari et al. 2026 mHDX-MS opening distributions (5,778 domains, holding out Peng's 3 proteins and Ferrari's 13 HDX-NMR domains by family), using a **frozen** "open" estimator definition (`ff2.1` burial weights) and a fixed temperature mapping (`§6.3`) so training cannot cheat by redefining "open" or rescaling `T`.
   - **N3 (Global stability, [§8.6](file:///Users/yinhan/Documents/upside2-md/upside3.md#L2178-L2192)):** Fit Tsuboyama et al. 2023 unfolding $\Delta G_{\text{fold}}$ (~480 natural/designed domains + mutants) via $\partial \Delta G / \partial \theta = \langle \partial E / \partial \theta \rangle_{\text{native}} - \langle \partial E / \partial \theta \rangle_{\text{non-native}}$, providing a real experimental zero and physical mutant signal for side-chain corrections.
   - **I1 (IDRs, [§8.4](file:///Users/yinhan/Documents/upside2-md/upside3.md#L2070-L2091)):** Fit SAXS $R_g$ via $\partial \langle R_g \rangle / \partial \theta = -(\langle R_g \partial V / \partial \theta \rangle - \langle R_g \rangle \langle \partial V / \partial \theta \rangle) / T$ on diverse IDPs (including charge-patterning pairs), strictly holding out the 14-sequence `B0` panel (`ACTR`, `A1-LCD`, `p27 Cv14/Cv78`, etc.).
   - **Accumulation rule (`§2.2`):** Introduce one change at a time against the previous accepted control (never fit everything simultaneously in one opaque run); judge every change on held-out native panels as well as its own target.
4. **Enhanced sampling (no mismatched $\sigma$-cliff):**
   - Production sampling uses batched **`T-REMD` on `upside --gpu`** and, where needed for barrier crossing, **direct physical Hamiltonian tempering** $E_{\text{CG}}^{\text{ref}} + (1 - \lambda)\Delta E_\theta$ (or solute/nonbonded scaling) which is smooth in $\lambda$ by construction.
   - Optional evolutionary or generative acceleration stays strictly outside the sequence-only conservative core: either a zero-bias `4*lambda*(1-lambda)` Boltz-2 PairFormer search bridge on intermediate rungs (already unit-verified unbiased at $\lambda=0$ in `upside4/tests/test_integrator.py`), multi-basin seeding from 10-20 diverse Boltz-2 draws, or a pretrained **Flow Matching** sampler (ODE $dx/dt = f(x, t)$, 10-50 steps) used purely as a fast external seeder or compact-decoy generator for `L4` negative design feeding `upside --gpu` for exact Boltzmann reweighting (never as a replacement for $E_{\text{total}}(x)$ or mixed into its training loss).

---

## 4. Ordered Execution Plan & Pass/Fail Gates for the Next Agent

Execute milestones strictly in order. Do NOT skip a verification gate to start training.

- **M0: Audit & Freeze Baselines (Local / Read-Only):**
  1. Confirm `upside3_gpu` (`/beagle3/trsosnic/yinhan/upside3_gpu`) and `ff3.0` (`parameters/ff_3.0`) reference baselines (`panel44`: `TM = 0.704`, `RMSD = 1.89 A`; `mdCATH89`: `TM = 0.760`, `RMSD = 2.71 A`; Peng 16 native/de novo; 3 HDX proteins; 14-sequence `B0` IDR panel; `glpG` hybrid).
  2. Do not modify `ff3.0` or active `hdx-hi` / `hdx-urea` cluster trees.
- **M1: Unified Reference-FF Spline Builder (`CG-DM` first, then `DES-Amber` / `ff19SB` pilot):**
  1. Build a single clean Python module (reusing `py/martini_build_tables.py`'s conformer code) that defines states, centroid beads, and `F4b` frames once for both `sidechain.h5` and hybrid `martini.h5`.
  2. Implement `CG-DM` (all 210 type pairs via numerical Boltzmann integration over dry MARTINI shifted-LJ + reaction-field) and run the `BU2` exposed checks (`guanidinium-acetate`, `butylammonium-acetate`) and `BU3` shape diagnostic (`F0` vs `F4b`).
  3. Implement the `DES-Amber / TIP4P-D` (and `ff19SB / OPC` comparison) pilot (`BU2` exposed + buried checks, two-limit burial mixing $U_{\text{dry}}$ / $W_{\text{water}}$ / $\lambda(N_A, N_B)$ / transfer burial $B$).
  4. **Gate M1:** Exact spline equivalence to analytic/PMF values; `F4b` bounded angular tables show zero false steric wells on held-out poses (`f4_diag.py` style check); `node_fd.py` `< 1e-8` on all new C++/CUDA frame & spline nodes; `regress.py compare` bitwise clean on legacy paths.
- **M2: Zero-Correction Evaluation (`BU5`) & FF Comparison:**
  1. Evaluate `CG-DM` and `CG-AA` (`DES-Amber`, `ff19SB/OPC`) at **zero correction** ($\Delta E_\theta = 0$) on `panel44` and `mdCATH89` (`KE/1.5kT`, `CNmax`, `TM`, `RMSD`).
  2. Verify the integrated carbonyl `O` check (`upside3.md §7.5`: bonded springs through `node_fd.py`, exact match when `O` sits at placed position, healthy dynamics at `dt = 0.009-0.015 tu`).
- **M3: Zero-Init Spline Correction Layer (Stage A: $\Delta V_{\text{pair}}$ + `D1-D4`) + `L4` Misfold Replay:**
  1. Implement separate storage of $V_{\text{CG}}^{\text{ref}}$ and $\Delta V_{\text{pair}}$ in `.h5` (summed linearly at load), L2 prior toward zero, and `D1` (2D burial-pairing) / `D2` (density-switched contacts) / `D2b` / `D4` with exact parameter derivatives (`node_fd.py` bad = 0).
  2. Train $\Delta E_\theta$ on `upside --gpu` with `L4` coil-collapsed misfold replay + `N2` class balancing (respecting `§7.3`'s control gate).
  3. Compare learned $\|\Delta E_\theta\|$ across reference FFs (`CG-DM` vs `DES-Amber` vs `ff19SB/OPC`) and verify `panel44` `TM >= 0.704` and `mdCATH89` `TM >= 0.760` (strictly matching or beating `ff3.0` on held-out native stability, plus improved beta-protein balance on Peng).
- **M4: Experimental Thermodynamic Targets (`H5`, `N3`, `I1`) & pH / Ligand Validation:**
  1. Add `H5` (mHDX-MS), `N3` (Tsuboyama $\Delta G_{\text{fold}}$), and `I1` (IDR SAXS $R_g$) one at a time via MBAR/DiffTRe reweighting, checking `panel44`/`mdCATH89` after each step (`§2.2` acceptance rule).
  2. Validate **zero-retraining physical extensions**:
     - **pH shift test:** protonated vs deprotonated tables on pH-sensitive peptides / buried-charge benchmarks (e.g., staphylococcal nuclease internal ionizable mutants, His pKa shifts).
     - **Ligand binding test:** coarse-grained `OpenFF`/`GAFF2` small-molecule spline tables on a held-out protein-ligand complex (native pose stability + binding-pocket vs bulk solvation). If flexible-ligand conformer entropy checks are added later, offline Hessian tools (such as HIP) remain optional preprocessing helpers only.
     - **Future parent-FF swap:** once a polarizable QM-MLIP (PENNe or open equivalent) is available, repeat the M2/M3 $\|\Delta E_\theta\|$ and pH/ligand checks against `DES-Amber` and `ff19SB/OPC`.
- **M5: Stage B Decision (Optional `O(L*k)` Neural Residual):**
  - Only if M4 still leaves significant many-body error on held-out HDX, RNase HI de novo folding, or IDR variants, prototype a compact zero-init `O(L*k)` k-NN equivariant residual on top of M4's physical base and require it to strictly beat M4 on held-out metrics at practical GPU speed.

---

## 5. Key File Map for Cold Start

- This spec: `/Users/yinhan/Documents/upside4-md/upside4.md` (mirrored at `/Users/yinhan/Documents/upside2-md/upside4.md`)
- Prior detailed engineering analyses & literature reviews: `/Users/yinhan/Documents/upside2-md/upside3.md` (`§7.4`, `§7.5`, `§8.2-§8.6`, `§10`)
- HDF5 / force-field schema reference: `/Users/yinhan/Documents/upside2-md/up.md`
- Hybrid conformer & spline-table builder to generalize: `/Users/yinhan/Documents/upside2-md/py/martini_build_tables.py`
- Upside 4 prototype codebase & v1-v3 logs/results: `/Users/yinhan/Documents/upside4-md/upside4/` and `/Users/yinhan/Documents/upside4-md/runs/{u4_556_af23_evo,u4_v2_601_fixed,u4_v3_601}/`
- Active cluster job ledger (single source of truth): `/Users/yinhan/Documents/upside2-md/remote_jobs.md`
