# Upside 4 Plan

## Project Goal
Implement and test the Upside 4 multi-scale equivariant energy-based architecture (`upside4.md`) on the `upside4` git branch (`/Users/yinhan/Documents/upside4-md`), and run the 6-system proof-of-concept gate before deciding on a full production rewrite or expanded-set training.

## Resource and Cluster Priority Rules
- All development, verification, and small-scale prototyping run locally on the Mac Studio (Apple M1 Ultra, 64 GB RAM, PyTorch MPS) at zero cluster SU and disk cost.
- On midway2/midway3: `hdx-hi` and `hdx-urea` (and other active non-ff3.1 jobs) have strict priority on SU, disk, and `beagle3-long-prio`. Zero broadwl CPU SU for Upside 4.
- `exp-ff31` (expanded-set ff3.1 training on `beagle3-prio`) has lower priority than Upside 4 per user (2026-12-26). Do not disturb it unnecessarily; when ready for the A100 proof-of-concept training/gate, use a compact single-HDF5 mdCATH dataset (<1-2 GB, minimal inodes) and reuse an existing read-only CUDA PyTorch venv (`/project/trsosnic/yinhan/bioemu2_hdx/.venv`, never modified).

## Architecture and Key Decisions
1. **Standard physical units**: length in Angstrom, energy in kcal/mol, force in kcal/(mol*A), temperature in Kelvin ($k_B = 0.001987204259$ kcal/(mol*K)), mass in amu, timestep in fs (`FORCE_TO_ACCEL = 4.184e-4` A/fs^2 per kcal/(mol*A*amu)).
2. **Backbone representation**: 3 atoms per residue `(N, CA, C)`, shape `(B, L, 3, 3)`, with deterministic differentiable placement of virtual `H`, `O`, and `CB` (non-GLY) and rigid orthonormal local frames $R_i \in SO(3)$ per residue.
3. **Total potential**: $E_{\text{total}}(x, \sigma, T) = E_{\text{phys}}(x) + (1 - \sigma) \tilde{E}_{\text{EBM},\theta}(x, \sigma, T)$, with $\sigma \in [0, 1]$.
   - $E_{\text{phys}}(x)$: physical covalent bonds, cosine-angle springs, periodic cosine $\omega$ planarity (no $1/\sin\theta$ singularity), and smooth $C^2$ backbone steric wall on `(N, CA, C, CB)`.
   - $\tilde{E}_{\text{EBM},\theta}(x, \sigma, T)$: compact 3-layer local SE(3)-invariant residue-frame message-passing EBM (`r_cut = 12.0 A`, $C^2$ cutoff envelope, SiLU activations for smooth double-backward, strictly size-extensive, sequence-only / no MSA), with AF2/AF3 architectural upgrades:
     - **AF2 Local Triangle Multiplicative Updates** (cutoff-weighted outgoing/incoming $w_{ik} w_{jk}$ third-body contraction on edges $e_{ij}$ for explicit 3-body burial/H-bond/packing cooperativity);
     - **AF2 Local Geometric Point Attention (cutoff-masked IPA)** (learned 3D query/key/value points in each residue's rigid frame $R_i$, pulled back to $i$'s local frame with $C^2$ cutoff gating);
     - **AF3 / DiT AdaLN-Zero conditioning** (adaptive RMSNorm scale/shift and zero-initialized residual gates predicted from $(\sigma, T)$).
   - At $\sigma = 1$, $E_{\text{total}} = E_{\text{phys}}$ exactly (bonded self-avoiding polymer). At $\sigma = 0$, $E_{\text{total}}$ is the full physical force field.
4. **Exact CG force mapping for mdCATH**: slice coordinates `(N, CA, C)` with Noid-consistent residue force aggregation (`N + H/N-cap`, `CA + HA + sidechain`, `C + O/C-cap`), which preserves the exact PMF mean force while cancelling stiff internal `C=O`, `N-H`, and `CA-CB` bond forces and SHAKE constraints.
5. **Bonded-manifold multi-scale DSM**: perturb dihedrals $(\phi, \psi)$ on $\mathbb{T}^{2L}$ with wrapped Gaussian noise, reconstruct clash-free bonded chains via differentiable NeRF, and match $-\nabla_\theta E_{\text{EBM}}(\text{NeRF}(\theta_\sigma), \sigma) / k_B T$ to the wrapped-normal score (zero covalent spring interference).
6. **Sampling**: Batched BAOAB Langevin MD and exact $\sigma$-ladder (or joint $(\sigma, T)$) Hamiltonian Replica Exchange (HREX) with velocity rescaling and MBAR free-energy analysis.
7. **Strict Verification Standard (No Guards)**: every energy node verified against 4th-order finite differences, SE(3) invariance/equivariance, double-backward stability, Langevin equipartition, and exact analytical MBAR free-energy recovery on a synthetic double-well test before running proteins.

## Execution Phases
- [x] Phase 0: Create `upside4` git worktree at `/Users/yinhan/Documents/upside4-md`, create local `.venv`, initialize 3-file docs.
- [x] Phase 1: Implement `upside4/constants.py`, `upside4/geometry.py` (frames, dihedrals, virtual H/O/CB, NeRF), and `upside4/physics.py` ($E_{\text{phys}}$); verify with 4th-order FD and SE(3) pytest suite.
- [x] Phase 2: Implement `upside4/model.py` ($E_{\text{EBM},\theta}(x, \sigma, T)$) with AF2 local triangle updates, AF2 local geometric point attention (IPA), AF3 AdaLN-Zero, and evolutionary conditioning (zero-bias $\sigma(1-\sigma)$ `EvoBridgePotential` + CFG dual mode); verify SE(3), chirality, exact forces (4th-order FD), double-backward on CPU & MPS, and zero-bias guarantee.
- [x] Phase 3: Implement `upside4/integrator.py` (BAOAB Langevin + $\sigma$-HREX + MBAR + observables $R_g$, $Q$, C-N bonds, KE/$1.5Nk_BT$); verify equipartition, exact analytical $\Delta G$ recovery on a 10 $k_B T$ double well, and unbiased MBAR under a deliberately wrong intermediate-$\sigma$ evolutionary bridge.
- [x] Phase 4: Implement `upside4/data.py`, `upside4/fetch_mdcath.py`, `upside4/build_dataset.py`, `upside4/train.py`, `upside4/run_train.py`, `upside4/run_gate.py`, and `upside4/eval_panel44.py`; run local `pilot32_base` training and gate readout.
- [x] Phase 5: Run local AF2/AF3 + Evo A/B pilot (`pilot32_af23`), build ~500-protein training set (`upside456` + compact mdCATH + Boltz-2 PairFormer evolutionary features), train on midway3 A100, and evaluate head-to-head against `ff3.0` on the 44-domain CATH panel and 6-system gate.
- [x] Phase 6 (Fix 4 measured benchmark defects & re-benchmark vs `ff3.0`):
  1. **Evolutionary normalization & balanced CFG (`model.py`, `train.py`):** Added `RMSNorm` on Boltz-2 `(s, z)`, balanced 34/33/33 CFG probabilities, and margin-bounded Stage 2 CD (`softplus(e_pos - e_neg + 3.0) + 1e-2*(e_pos^2+e_neg^2)`). Result: `val_force_rmse` `11.16 -> 10.9455`, `panel44_dual` flipped from `-0.06` TM penalty to `+0.015` TM / `+4.1%` TM>0.5 gain over `none`, `Ub_psWT` native improved `1.88 -> 1.59 A`.
  2. **MD throughput & sampling timescale (`model.py`, `integrator.py`, `run_gate.py`, `eval_panel44.py`):** Replaced 4D/5D `einsum` with batched `torch.matmul`, added static-shape CUDA-Graph `compile_for_md(mode="reduce-overhead", dynamic=False)` (with `mix_order_reduction=False` for `L~140`), and validated `dt=3.0 fs, gamma=0.005 fs^-1` (`7.4x` step / `11.1x` ns/day gain at `L=40`, `2.7x` / `4.1x` at `L=76`, `1.4x` / `2.1x` at `L=155`).
  3. **Nonlinear variance-matched $\sigma$-HREX ladder (`integrator.py`, `run_gate.py`):** Implemented `nonlinear_sigma_ladder()` and `adapt_ladder()` (`min_acc > 0.30` and exact MBAR $\Delta G$ in unit test); on full proteins `acc` remained `0.01–0.11` because `cd_margin = 3.0 kcal/mol/res` creates a ~780 kT folding enthalpy gap on 155-res RNase HI.
  4. **IDR training balance (`fetch_idp.py`, `build_dataset.py`):** Added 45 PED disordered ensembles (strictly holding out `ACTR` and `A1-LCD`) into `train_u456_mdcath100_idp45.pt` (601 domains) + 740/740 Boltz-2 PairFormer embeddings; `A1-LCD` `glob` dropped from `0.44` (`none`) / `1.00` (`dual`) to `0.00` in all three modes, while net-charge `-8` `ACTR` still compacts (`Rg=14.2 A`, `glob=0.61`).
- [x] Phase 7 (v3 root-level physics calibration & diagnosis):
  1. Implemented smooth thermodynamic `CondEmbedding`, `s_min = 0.20 rad`, `dsm_energy_reg = 1e-3`, `cd_margin = 0.35`, and exact $C^2$ aqueous Debye-Huckel electrostatics (`27/27` pytest pass).
  2. Ran `66077497` (`u4_v3_train`, COMPLETED), `66077498` (`u4_v3_gate`, COMPLETED: `RNaseHI` T-REMD `acc 0.02 -> 0.42`, `ACTR`/`A1-LCD` `glob = 0.00`), and `66077499` (`u4_v3_eval`, `panel44_{none,dual}.json` completed: `TM 0.420 / 0.416`, `RMSD 3.89 A`; `panel89_none` ran cleanly past `L=175` with `mix_order_reduction=False` to `[80/89]` before 8h timeout).
  3. Diagnosed four structural root causes why the standalone PyTorch prototype trails `ff3.0` (`panel44` `TM 0.42-0.62` in `30 ps` vs `ff3.0` `0.704` over `20,000 tu`).
- [ ] Phase 8 (Handoff to next agent: Redesigned Upside 4):
  - Full architectural specification, measured v1-v3 lessons, reference-FF spline base + zero-init correction layer (FF comparison, pH titration, ligand binding), prior `upside3.md` upgrades (`§7.4`, `§7.5`, `§8.2-§8.6`), and milestones M0-M5 are recorded in `upside4.md` (mirrored in `/Users/yinhan/Documents/upside2-md/upside4.md`). Start there.

## Architecture Addition (Evolutionary Conditioning)
8. **Optional evolutionary conditioning (`use_evo=True`)**: consumes frozen trunk features `(evo_single (L, d_s), evo_pair (L, L, d_p))` extracted once per sequence from Boltz-2's PairFormer (`skip_run_structure=True`, `boltz2_conf.ckpt`, with MSAs where available or single-sequence fallback).
   - **Mode `"bridge"` (exact zero thermodynamic bias)**: feeds `evo_pair` only into `EvoBridgePotential` multiplied by $4\sigma(1-\sigma)$ (`r_cut_bridge = 30.0 A`), identically zero at $\sigma = 0$ and $\sigma = 1$. Guides long-range search at intermediate $\sigma$ in $\sigma$-HREX while preserving exact physical Boltzmann weights at $\sigma = 0$.
   - **Mode `"dual"` (CFG evolutionary prior + physical force field)**: injects `evo_single` and `evo_pair` into node/edge/triangle representations with learned null tokens ($\varnothing$) and 50% CFG dropout (`p_evo_drop = 0.5`) during training, enabling clean isolation of $\Delta E_{\text{evo}}(x) = E(x \mid c_{\text{evo}}) - E(x \mid \varnothing)$ and arbitrary CFG guidance weight $w$.

## Known Errors / Blockers
- `/project` on midway3 is at 98% (108G free) due to `exp-ff31`; store Upside 4 single-file `.pt` data and code under `/beagle3/trsosnic/yinhan/upside4-md` (1.3T free, 681k inodes free, <500 MB and ~30 inodes total).
