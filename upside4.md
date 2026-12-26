# Upside 4: Multi-Scale Equivariant Energy-Based Architecture

**Status (2026-12-26): PROTOTYPE IMPLEMENTED & UNIT-VERIFIED (`upside4` branch at `/Users/yinhan/Documents/upside4-md`).** Local baseline and AF2/AF3+Evo pilots running; ~500-protein head-to-head benchmark against `ff3.0` being prepared.

This document records a root-level redesign of Upside built around the unification of energy-based models (EBMs) and diffusion models. It is deliberately separate from Upside 3 (`upside3.md`, `ff3.0`, and `martini-dev`'s spline-table-only rule): `upside3` stays a clean spline-table release, whereas Upside 4 rethinks the energy functional form, training algorithm, and sampling dynamics from first principles.

---

## 1. Diagnosis: the three root limitations of Upside 2 and 3

Every major open problem in `upside3.md` (large-protein de novo folding, HDX local vs global cooperativity, IDR over-compaction, glycine secondary-structure context, and weeks-long ConDiv training) traces back to three architectural choices from the 2016-2018 design:

1. **Energy root (mostly 1-body and 2-body splines plus a scalar burial count).**
   * Upside approximates many-body packing and solvation through 2-body pair splines, 1-bead discrete rotamers marginalized by loopy belief propagation (BP), and a 1D neighbor count (`sigmoid_coupling_environment`).
   * Because it lacks genuine 3-body and many-body coupling, compact non-native globules recover 87-93% of native side-chain energy without real tertiary packing or cooperative H-bonding (`upside3.md` §8.3.2, §8.3.4).
   * Disordered chains collapse into long-lived globules (ACTR spends 77% of frames collapsed under `ff2.1` and 68% under `pre31`; `upside3.md` §8.4.4).
   * Backbone Ramachandran maps read only a single residue's $(\phi, \psi)$, never its neighbors' conformations (`architecture.md` §2).
   * Fixing these one by one inside the spline framework requires a growing stack of separate patches: D1 (2D burial-pairing table), D2/D2b (density-switched contacts and 400 burial weights), D3 (secondary-structure offsets), F4 (660-coefficient azimuthal pair frames), and glycine neighbor-context coupling.

2. **Training root (short-chain contrastive divergence started at native crystals).**
   * `training/ConDiv.py` runs 2002-era contrastive divergence (CD-$k$): each gradient step requires a 14-replica REMD visit just to estimate the negative-phase expectation $\mathbb{E}_{x^- \sim p_\theta}[\nabla_\theta E_\theta(x^-)]$.
   * Native-started 8,000 tu chains explore only the rim of the native well and never visit distant compact misfolds, leaving spurious globule minima unpenalized (`upside3.md` §8.3.3).
   * Cost scales poorly with chain length (~56,500 SU per CPU epoch on the expanded set, forcing 100-residue frozen-context crops above 150 residues; `upside3.md` §8.3.5 L5).
   * ConDiv has no direct free-energy targets ($\Delta G_{\text{fold}}$, $\Delta G_{\text{HX}}$, or IDR $R_g$).

3. **Sampling root (temperature scaling on one static rough potential).**
   * Standard $T$-REMD scales the entire potential uniformly by $1/T$ without smoothing its short-range roughness.
   * On RNase HI (155 residues, `upside3.md` §8.3.5 L2), the native energy lies 18 $E_{\text{up}}$ below the coil-start globules under `f34_03`, and coil walkers complete 6-9 round trips across the temperature ladder in 2M tu, yet never fold (`TM <= 0.32`): hot rungs melt to unstructured coils and cold rungs drop back into rough non-native globules.

---

## 2. Theoretical foundation: the EBM-diffusion connection

Source notes: `~/Documents/mdfiles/cs/Diffusion_EnergyModels.md` (MIT 6.S184 `[MIT P01-P06]`; Yilun Du `[2026-08-29 BV1es426oEhK]`; 加一分g先生 `[2026-04-21 §1]`, `[2026-04-21b §2]`). Cite the primary papers in Section 7, not the notes file.

Four principles carry directly into Upside 4:

* **Upside is already an EBM.** Its likelihood gradient $\nabla_\theta \log p_\theta(x) = -\nabla_\theta E_\theta(x) + \mathbb{E}_{x' \sim p_\theta}[\nabla_\theta E_\theta(x')]$ lowers energy at data and raises it at model samples (`[2026-04-21 §1]`). Contrastive EBM training only scaled to high-dimensional domains when paired with Langevin sampling and a persistent **replay buffer** of negative samples (Du & Mordatch 2019; Transformer EBM FID 3.82 on ImageNet 256, `[2026-08-29 BV1es426oEhK]` §11.1).
* **CD compares heights; score matching compares forces (`[2026-04-21 §1]`).** Denoising score matching (DSM; Vincent 2011) and **Equilibrium Matching** (EqM; Wang & Du, arXiv 2510.02300, `[2026-08-29 BV1es426oEhK]` §11.2) train an explicit scalar energy $E_\theta$ simulation-free (no MCMC rollouts in training) by regressing $-\nabla_x E_\theta$ onto a denoising or flow vector field.
* **Diffusion is a sequence of spatially annealed EBMs (`[2026-08-29 BV1es426oEhK]` §11.2, §11.4; `[2026-04-21b §2]`).** Smoothing a rough distribution across noise scales $\sigma_1 > \dots > \sigma_K = 0$ creates a sequence of energies $E_1 \to \dots \to E_K$ that removes local traps at large scales while keeping fine detail at small scales. Du's IRED (ICML 2024, arXiv 2406.11179) trains such an energy sequence by combining denoising score matching with a contrastive loss at each scale.
* **Explicit energies compose additively (`[2026-08-29 BV1es426oEhK]` §11.7; `[MIT P04]`).** Summing energies $E_{\text{total}} = \sum_i E_i$ multiplies densities, allowing physical baselines (covalent terms, explicit dry-MARTINI membranes) and optional conditional terms to combine cleanly inside one Hamiltonian.

---

## 3. Why Boltz-2 is kept out of the core force field

Empirical tests in `diffusion_dynamics.md` (Phases 1-3) establish why merging Boltz-2's diffusion module into Upside's core physics fails:

* **Non-conservative score and no thermodynamic scale:** Boltz-2's denoiser outputs per-atom vectors rather than $-\nabla_x E$, has no temperature input, and at `step_scale = 1.0` produces 0.055 A C-N bond scatter and salt bridges 0.3 A too short (`diffusion_dynamics.md` §2.4, §4 Phase 0).
* **Steering and MCMC on frozen Boltz-2 failed:** Feynman-Kac / SMC steering (E1) suffered weight collapse (`log_z` below its provable floor, unfixed at 4,096 particles), matching Du's observation that SMC loses diversity and misses rare states (`[2026-08-29 BV1es426oEhK]` §11.6). Renoise-denoise REMD (T1-T2c) drifted toward protection because Boltz-2's small-noise score is biased.
* **Wrong ensemble balance:** Boltz-2 samples zero unfolded HEEH states in $10^4$ draws (dG Spearman 0.04, $m$ Spearman -0.18) and suppresses Ub psWT core openings (V70 opens once in $5 \times 10^5$ plain samples, >10x too stable; I13, W45, L67 6-15x under experiment). Distilling Boltz-2's sample frequencies into Upside would import those errors.
* **Evolutionary priors bias physical folding:** Core Upside must remain sequence-only and MSA-free (`upside3.md` §8.3.4).

**Optional evolutionary conditioning outside the sequence-only physical core (`use_evo=True`):**
Boltz-2's diffusion module stays out of Upside 4, but its frozen PairFormer + MSA trunk (`boltz2_conf.ckpt`, `skip_run_structure=True`, run once per sequence in ~1 s) outputs coevolutionary single (`s: L x 384`) and pair (`z: L x L x 128`) representations that Upside 4 can exploit in two strictly controlled modes:
1. **Mode `"bridge"` (zero thermodynamic bias at $\sigma = 0$):** Feeds `z` only into an `EvoBridgePotential` scaled by $4\sigma(1-\sigma)$ (`r_cut_bridge = 30 A`), identically zero at $\sigma = 0$ and $\sigma = 1$. Intermediate $\sigma$-HREX rungs use coevolutionary long-range contacts to cross folding barriers quickly, while the $\sigma = 0$ physical rung samples the exact unbiased Boltzmann distribution of $E_{\text{phys}} + E_{\text{EBM}}$ (verified via MBAR on a wrong-way bridge).
2. **Mode `"dual"` (Classifier-Free Guidance evolutionary prior + physical force field):** Injects `(s, z)` into node, edge, and triangle features with learned null tokens ($\varnothing$) and 50% CFG dropout during training. One trained model supports sequence-only physical MD (`evo_mode="none"`), unbiased evolutionary-guided folding (`"bridge"`), and explicit isolation of the evolutionary energy $\Delta E_{\text{evo}}(x) = E(x \mid c_{\text{evo}}) - E(x \mid \varnothing)$ (`"dual"`).
3. **Multi-basin seeding:** Independently, 10-20 diverse Boltz-2 draws can seed Upside REMD / umbrella sampling / MBAR, which needs no proposal density $q(x)$.

---

## 4. The three-pillar Upside 4 architecture

### Pillar 1 (Energy root): Multi-Scale Equivariant Scalar EBM $E_\theta(x, \sigma)$

Keep Upside's 3-atom backbone representation (`N, CA, C` per residue, plus optional integrated carbonyl `O` per `upside3.md` §7.5), and replace the trained spline + BP rotamer stack with a single local, SE(3)-invariant scalar energy conditioned on a smoothing scale $\sigma \ge 0$:

$$E_{\text{total}}(x, \sigma) = E_{\text{phys}}(x) + E_{\text{EBM},\theta}(x, \sigma)$$

* **$E_{\text{phys}}(x)$ (fixed physical baseline):** covalent backbone springs (bonds, angles, $\omega$), backbone sterics, and **explicit dry-MARTINI membrane interactions** (unchanged physical spline tables, never fitted to membrane-protein data).
* **$E_{\text{EBM},\theta}(x, \sigma, T)$ (transferable many-body neural EBM with AF2/AF3 geometric primitives):**
  * Compact 3-layer local SE(3)-invariant residue-frame message-passing EBM (`r_cut = 12.0 A`, $C^2$ quintic cutoff envelope, SiLU activations for smooth double-backward, strictly size-extensive).
  * Reads each residue's rigid right-handed `(N, CA, C)` frame, virtual `H/O/CB` sites, multi-site RBF distances (`CA-CA`, `CB-CB`, `H-O`, `N-O`), relative frame orientations $R_i^\top R_j$, sequence separation, temperature $T$, and smoothing level $\sigma$.
  * **AF2 Local Triangle Multiplicative Updates:** Cutoff-masked ($w_{ik} w_{jk}$) outgoing and incoming third-body contractions on edge embeddings $e_{ij}$, giving explicit 3-body cooperativity for burial, H-bond shielding, and core packing.
  * **AF2 Local Geometric Point Attention (cutoff-masked IPA):** Learned 3D query/key/value points in each residue's local frame, with attention weights and pulled-back 3D value vectors gated by the $C^2$ spatial cutoff.
  * **AF3 / DiT AdaLN-Zero Conditioning:** Adaptive RMSNorm scale/shift and zero-initialized residual gates predicted from $(\sigma, T)$ so every layer starts as an identity perturbation over $E_{\text{phys}}$.
  * Outputs one scalar energy; forces $-\nabla_x E_{\text{total}}(x, \sigma, T)$ are exact autograd gradients, guaranteeing conservation, detailed balance, and exact temperature scaling.
  * Unconditional core (`evo_mode="none"`) is strictly sequence-only (no MSA); optional evolutionary conditioning (`"bridge"` or `"dual"`) is added cleanly via CFG null tokens and the $4\sigma(1-\sigma)$ bridge above.
* **What this unifies:** Because every `(N, CA, C)` triple already defines a complete 3D residue frame, 2-3 message-passing layers naturally capture buried-vs-exposed H-bonds (D1), third-body contact density (D2/D2b), secondary-structure cooperativity (D3), side-chain azimuths and packing without discrete BP rotamers (F4), and neighbor $(\phi, \psi)$ context (glycine, `architecture.md`) in one differentiable functional form.

### Pillar 2 (Training root): Three-Stage Diffusion-to-Thermodynamics Pipeline

Combine simulation-free multi-scale training with global negative design and experimental free-energy calibration:

1. **Stage 1: Simulation-free pretraining across all $\sigma$ (no MD rollouts, no crops up to 500+ residues).**
   * **At $\sigma = 0$ (physical limit):** Coarse-grained force matching on all-atom MD forces: mdCATH (5,398 domains at 320-450 K) plus all-atom IDP trajectories (so disordered ensembles and water-protein balance enter from the start).
   * **At $\sigma > 0$ (annealed funnel scales):** Multi-scale denoising score matching (`[MIT P03]`, `[2026-04-21 §1]`) or Equilibrium Matching (`[2026-08-29 BV1es426oEhK]` §11.2) on bonded perturbations of PDB + AlphaFold + MD structures across 50-500+ residue chains.
2. **Stage 2: Annealed contrastive negative design (IRED + replay buffer; `[2026-08-29 BV1es426oEhK]` §11.1, §11.4).**
   * Sample global negatives from unfolded coils via the model's own $\sigma$-annealed sampler (Pillar 3) and maintain a persistent replay buffer of visited misfolds.
   * Apply contrastive updates (lower native/equilibrium energy, raise non-native compact globule energy) to carve out false minima that score matching and local force matching miss.
3. **Stage 3: Thermodynamic free-energy calibration at $\sigma = 0$ (DiffTRe / MBAR).**
   * Calibrate $E_\theta(x, 0)$ via MBAR reweighting on equilibrium ensembles against experimental observables:
     * **Tsuboyama et al. 2023** unfolding $\Delta G_{\text{fold}}$ (global stability and two-state cooperativity);
     * **Ferrari et al. 2026** mHDX-MS opening distributions (subglobal and local openings; 13 NMR domains and Peng's 3 proteins kept strictly held out);
     * **IDR SAXS panel** $R_g$ and sequence variants (`upside3.md` §8.4.4).

### Pillar 3 (Sampling root): $\sigma$-Ladder Hamiltonian Replica Exchange (HREX)

Because $E_{\text{total}}(x, \sigma_k)$ is an explicit scalar Hamiltonian at every smoothing level $\sigma_1 > \sigma_2 > \dots > \sigma_K = 0$, Upside 4 can run **Hamiltonian Replica Exchange across $\sigma$** (instead of relying on temperature scaling alone or biased diffusion heuristics):

* **High-$\sigma$ rungs:** Smooth, coil-like polymer potential with coarse long-range guidance; chains escape compact traps and cross folding barriers quickly.
* **Bottom rung ($\sigma = 0$):** Exact physical force field $E_{\text{total}}(x, 0)$, sampling the exact Boltzmann distribution $\propto \exp(-E_{\text{total}}(x, 0) / k_B T)$ with exact Metropolis swap acceptance between adjacent rungs.
* **Key mathematical advantage over score-based diffusion samplers:** Exact detailed balance at $\sigma = 0$ requires only that each rung runs valid Langevin/MCMC on its own scalar $E_{\text{total}}(x, \sigma_k)$ and that adjacent rungs overlap in phase space. Intermediate rungs do **not** need exact Fokker-Planck consistency (the Plainer et al. 2025 failure mode in `diffusion_dynamics.md` §2.4), nor any path importance weights (avoiding E1's weight collapse).
* **Mandatory geometric constraint (bonded manifold):** Do **not** define $\sigma$ via unconstrained 3D Cartesian Gaussian noise on `N, CA, C`. Broken covalent bonds at high $\sigma$ carry huge spring energy under $\sigma = 0$ and destroy HREX swap acceptance. Instead, keep covalent bond lengths and angles intact at every rung and define smoothing on the bonded polymer manifold:
  * **Torsional diffusion** on backbone dihedrals $(\phi, \psi) \in \mathbb{T}^{2N}$ (`[2026-04-03 §2]`), paired with softened nonbonded neural interactions as $\sigma$ increases; or
  * **Co-annealed nonbonded smoothing** that smoothly morphs $E_{\text{EBM},\theta}(x, \sigma)$ to zero (reducing to a bonded self-avoiding chain, Upside's SARW) at $\sigma_{\max}$.

---

## 5. Trade-offs, open questions, and risks

1. **Per-step throughput vs Upside 3.** A 2-3 layer local equivariant/frame EBM on GPU will likely be ~10-30x slower per MD step than Upside 3's C++ spline tables (while still ~100x faster than all-atom explicit-solvent MD and ~1000x faster than Boltz-2 diffusion). This trade-off pays off only if many-body physics + $\sigma$-HREX reduces the number of steps needed to fold large proteins and removes the globule trap.
2. **Engine stack and dry-MARTINI integration.** Upside 4 needs a GPU-native differentiable backend (PyTorch/Triton/JAX or custom CUDA/LibTorch kernels) coupled to Upside's integrator and explicit dry-MARTINI membrane tables. How to couple dry-MARTINI lipid-protein interactions cleanly at $\sigma = 0$ (and whether lipids stay at $\sigma = 0$ while protein $\sigma$ anneals) needs design before coding.
3. **Force-matching reference bias.** mdCATH uses CHARMM22*/TIP3P (320-450 K), which is stickier than DES-Amber/TIP4P-D (`upside3.md` §7.4). Stage 1 force matching on mdCATH must be paired with IDP MD in a balanced water model (e.g., DES-Amber/TIP4P-D or a99SB-disp) and Stage 3 experimental calibration so Upside 4 does not inherit CHARMM22* over-compaction.
4. **Bonded-manifold $\sigma$ parameterization.** Torsional DSM on $(\phi, \psi)$ has a nontrivial Jacobian relative to Cartesian Langevin MD unless forces are applied directly in Cartesian coordinates via chain rule through `dihedral(x)` or internal-coordinate updates. Compare torsional-space vs Cartesian-bonded smoothing analytically before training.
5. **Exact temperature dependence and heat capacity.** Like Upside 3, a single-temperature $\sigma = 0$ neural energy lacks explicit hydrophobic heat capacity unless temperature $T$ is an explicit physical input trained across multi-temperature MD (mdCATH's 320-450 K range directly provides this signal).

---

## 6. Minimal proof-of-concept gate (before any full rewrite)

Do not rewrite the C++ engine before passing a small, cheap PyTorch prototype test on the exact systems where Upside 3 currently struggles:

* **Test panel (6 systems):**
  * Large-protein search test: **RNase HI (2RN2, 155 res)** (unresolved in `upside3.md` §8.3.5 L2).
  * HDX / folding balance: **EHEE_rd2_0005**, **HEEH_rd4_0097**, **Ub psWT** (held out from training).
  * IDR collapse test: **ACTR** and **A1-LCD WT-NLS** (`upside3.md` §8.4.4).
* **Prototype scope:**
  * Minimal 3-atom `(N, CA, C)` frame-based EBM (~200k-500k parameters, 2-3 message-passing layers, 12 A cutoff) + fixed covalent backbone springs and sterics.
  * Trained with Stage 1 only (force matching on ~500 mdCATH domains + bonded-manifold DSM/EqM), plus a small Stage 2 replay-buffer pass if globules appear.
* **Three pass/fail checks:**
  1. **Speed:** Measured ms/step and ns-equivalent throughput on 1 A100 against `upside --gpu` (confirming batched REMD is practical).
  2. **Barrier crossing:** Does $\sigma$-HREX fold or visit the native basin of RNase HI from coil (or dramatically outperform $T$-REMD at equal wall time) with healthy swap acceptance across $\sigma$?
  3. **Many-body balance:** Does the prototype reduce ACTR's globule collapse while keeping EHEE, HEEH, and Ub psWT folded at native $Q$ and sampling HEEH's unfolded state?

---

## 7. References

* **Internal records:**
  * `upside3.md` (§7.4 bottom-up side chains, §7.5 carbonyl O, §8.2 HDX, §8.3 large proteins & L2 RNase HI, §8.4 IDRs & B0 ACTR)
  * `diffusion_dynamics.md` (Phases 1-3: Boltz-2 HDX, E1 Feynman-Kac collapse, T1-T2d renoise-denoise bias, BioEmu2 side test)
  * `architecture.md` (glycine neighbor-context limitation)
  * `~/Documents/mdfiles/cs/Diffusion_EnergyModels.md` (MIT 6.S184, Yilun Du, 加一分g先生)
* **Primary papers:**
  * Hinton 2002 (Contrastive Divergence); Vincent 2011 (Denoising Score Matching)
  * Du & Mordatch, NeurIPS 2019, arXiv:1903.08689 (Implicit Generation and Modeling with EBMs; replay buffer)
  * Arts et al., JCTC 2023, arXiv:2302.00600 (Two for One: score-based CG force fields)
  * Du, Mao, Tenenbaum, ICML 2024, arXiv:2406.11179 (IRED: annealed sequence of energies, DSM + contrastive loss)
  * Plainer et al., 2025, arXiv:2506.17139 (Consistent Sampling and Simulation; Fokker-Planck consistency)
  * Wang & Du, 2025, arXiv:2510.02300 (Equilibrium Matching: time-free implicit/explicit EBM)
  * Oarga & Du, NeurIPS 2025, arXiv:2510.20607 (Compositional Energy Minimization)
  * Zhang et al., ICLR 2026, arXiv:2505.23614 (Inference-time DFS/BFS search in diffusion)
  * Thaler & Zavadlav, Nat Commun 2021 (DiffTRe); Tsuboyama et al., Nature 2023; Ferrari et al., Nature 2026 (mHDX-MS)
