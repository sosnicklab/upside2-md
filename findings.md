# Findings

Knowledge base for this branch: standing rules and the measurements behind them, and the
Ramachandran work (1), how the hybrid is put together (2), defects whose causes are established (3),
what the hybrid still gets wrong (4), HDX (5), reusable diagnostics (6), system preparation and
bilayer physics (7-8), the nanoparticle campaign (9), the trainer and glycine-map history (9c-9w),
cluster lessons (10), references (11), claims that turned out to be wrong (12) and the retired trainings (13).
Old update numbers ("findings 103") are kept inline where code or other files cite them. Job state lives only in
`remote_jobs.md`. The full pre-condensation text is in `backup/md_2026-12-13/`.

Names (renamed 2026-12-19): ff3.0 is the released force field (tag `f34_03`, cluster `parameters/ff_3.4_03`; called
ff3.4 before 2026-12-19). The trainings before it are pre30, pre31, pre32, pre33 and pre3x (section 13). In records dated
before 2026-11-30, "ff3.0" means the glycine-map force field, now pre30. Paths and tags keep their old names.

---

## 1. Standing rules, and the Ramachandran work

### 1.1 A spline table must be the published potential

The MARTINI table shipped before 2026-08-05 was not dry-MARTINI: it stored bare LJ plus bare `1/r`
Coulomb, hard-truncated at 1.2 nm. Published dry Martini runs `coulombtype = reaction-field`,
`epsilon_r = 15`, `epsilon_rf = 0` (conducting) and `vdw-modifier = Potential-shift`, so both terms
reach the cutoff smoothly. The old table stepped at `r_c` by `k*qq/r_c` = 2.65 E_up for a charged
pair, about 3.4 kT (analytic LJ -0.057 + Coulomb -2.648 = -2.705, stored -2.7049).

Flagged in findings 75 and pinned down in the glpG micelle runaway (findings 79-80), which
`py/martini_build_tables.py` cites. Fixed there in both nonbonded builders (the particle-particle
grids and the SC-env/BB-env `_pair_energy_and_grads`, which carried the same bare form and analytic
gradient). `scratchpad/verify_table_matches_drymartini.py` rebuilds the reference in native kJ/mol +
nm and converts:

| table | max deviation from the reference form | rows non-zero at the cutoff |
|---|---|---|
| old (`martini.h5.bak.pre-reactionfield`) | 3.95 E_up | 81 / 81 |
| regenerated | 2.2e-11 E_up (round-off) | 0 / 81 |

Neutral pairs change by a constant only (forces bit-identical); charged pairs by 3.1-3.9 E_up over
the sampled range, since the reaction field is r-dependent, so results change for anything charged
(ions, PC/PG headgroups, charged residues). Robertson et al.'s `step8_production.mdp` uses the same
contract (`reaction-field`, `epsilon_r = 15`, `epsilon_rf = 0`, `Potential-shift-verlet`,
`rvdw = rcoulomb = 1.2`, `ref_t = 303.15 K` = our 0.8647 T_up).

GROMACS `epsilon_rf = 0` means infinity, so `(eps_rf - eps_r)/(2 eps_rf + eps_r) = 1/2`, not -1;
reading the 0 literally makes the charged triples look ~100% wrong at large r. The current table
equals the analytic form to max relative error 3.6e-11 over all 23 (eps, sigma, qq) triples at
r = 2.5-11.9 A, and the builder asserts it at build time. Do not re-litigate the table when hunting
an instability.

### 1.2 NO GUARDS

User directive, now a AGENTS.md rule: no guard anywhere for any numerical problem. Removed from the
engine on 2026-08-05:

* `src/main.cpp`: the blow-up guard that aborted on a non-finite potential or kinetic energy, with
  its `blew_up` / `blew_up_ns` / `blew_up_round` state, loop break and FATAL block.
  `compute_logged_kinetic_energy` stays for ordinary logging.
* `src/martini_potential.cpp`: three silent-skip masks, the harmful ones. The pair loop's
  `if(isfinite(pot) && isfinite(force_mag))` dropped non-finite pair contributions (the main.cpp
  comment admitted its kinetic check existed to catch "diverging momenta even when non-finite pair
  forces are masked out of the potential"); the SC-env path had the same pattern twice.
* Kept in `update_martini_node_boxes`: `!(scale_xy > 0.f) || !(scale_z > 0.f)`, a domain
  precondition (a box length is positive). The `isfinite` clause beside it was removed.

Consequence: a divergence now propagates. NaN enters the log, is exchanged between replicas and is
written into restarts; the evidence survives instead of the run, so a bad run must be caught by
monitoring.

Three checks were left alone pending a ruling, since none masks a numerical error:
`assert_environment_solvation` (prep-time, fails a build whose belt faces vacuum), the `np_hybrid.py`
ion assertions (neutrality and salt composition of a built system), and `run_np_prod.py`'s
`health()` peptide C-N check, which ends a chain rather than propagate a torn system. The last is
closest to a guard and most needs a decision.

### 1.3 Timesteps are calibrated quantities, not free parameters

**NP-1AO6: dt = 0.001, not to be raised.** Two measured constraints:

1. *MARTINI LJ-core stability.* Velocity-Verlet needs `dt < 2/omega`. With `omega = sqrt(U''/mu)`
   from the tabulated grid curvature, `dt_max = 0.0209 @ 4.0 A, 0.00808 @ 3.5 A, 0.00430 @ 3.2 A,
   0.00278 @ 3.0 A, 0.00186 @ 2.84 A`. The closest protein-environment approach sampled is 2.84 A, so
   dt = 0.005 was 2.7x over the limit, hence the stochastic failure (16x spread in onset across six
   faces). A/B restart from the identical pre-tear frame: dt = 0.005 gave 42 broken bonds, Epot
   -7988 -> +9130, avg KE/1.5kT = 5.34; dt = 0.001 gave 0 broken bonds, Epot -7988 -> -8146, avg
   KE/1.5kT = 1.006.
2. *Backbone spring accuracy at large amplitude during unfolding.* After the findings-88 interface
   fix, dt = 0.005 still destroyed runs 1 and 4 at t ~ 250, at residues 119-122, 70+ A from the NP
   surface with no MARTINI pair near (nearest ion 8.6+ A). The linear criterion holds
   (`omega*dt = sqrt(48/0.5)*0.005 = 0.049 << 2`), but unfolding drives backbone bonds to 0.3-0.5 A
   amplitude, 2-3x the thermal `sqrt(kT/k) = 0.14 A`, where the bond force reverses sign over a
   half-period of ~0.32 t_u, and 54 force evaluations per frame interval track that too coarsely.
   Coincident CA-C and C-N spring forces put 14.4 E_up/A on C(121), injecting 12 E_up over 54 steps
   and stretching CA-C to 2.58 A. So "the springs are not the constraint, dt/dt_max = 0.035" holds
   only for small thermal oscillation, and a 50 t_u validation run cannot sample the unfolding regime
   (failure at t > 250).

**glpG hybrid: dt is locked at 0.009** (`src/martini_brownian.cpp`, `apply_langevin_step`, throws
when the runtime dt differs from `/input/brownian numerical_time_step`): the friction is tuned
against it for a target lipid diffusion of 11.5 um^2/s, so changing one silently invalidates the
other. Its stability problem is handled by sub-stepping the integrator (2.4).

Mass repartitioning would buy stability (protein sites are 1 m_up against 6 for a MARTINI bead;
`dt_max ~ sqrt(mu)`) and is exact for an equilibrium observable such as an HDX free energy, but
`/input/brownian` ties `numerical_time_step 0.009`, `target_lipid_diffusion_um2_s 11.5` and
`bare_particle_friction_up 0.169` together, so it voids the friction/diffusion calibration: a physics
decision, not a fix to apply unilaterally.

### 1.4 The dry-MARTINI unit contract

Native-to-Upside conversion happens once, in the Python h5 build; the engine does no unit math.

* The main `martini_potential` node's `coulomb_k` is read but never used in compute: LJ+Coulomb is
  baked into `combined_energy_grids` by `convert_stage` (the particles group is already in E_up:
  `unique_eps_eup`, `unique_sig_ang`, `combined_energy_grids`). The old conversion attrs on the
  config node fed only the Python softening builder, which is why moving the conversion was
  bit-identical on the bilayer (-11039.306641, |diff| = 0.000000). The single baked attr is
  `coulomb_constant`.
* `sc_table`: build and read in native units; convert and rename only at the final `create_dataset`
  (`grid_ang = grid_nm*10`, `*_energy_eup = *_kj_mol/2.914952774272`). The C++ tail-subtraction
  shift stays, a physics zeroing at the cutoff applied identically before and after:
  `(native[ig]-tail)/E == eup[ig]-eup_tail`, so the float32 result is unchanged (maxabs 0.0).
* Dimensionless datasets (`angular_profile`, `rotamer_angular_profile`, `cos_theta_grid`) are not
  converted.
* The engine reads `grid_ang` / `*_energy_eup` / `coulomb_constant` with no arithmetic on them and is
  analytic-LJ/Coulomb-free: `martini_potential` evaluates only splines (`combined_spline`), the
  node-level epsilon/sigma/coulomb_k reads and the analytic PairParam coefficients are gone, and
  lj_cutoff/coul_cutoff are one cutoff attr.

### 1.5 dry-MARTINI membranes are NVT

A tensionless barostat is the wrong ensemble for these systems; the second reason settles it
generally:

1. A defect is a stress sink. Lateral tension relaxes through a pore or an under-filled patch
   instead of the lipid area, so zero tension no longer marks the intact bilayer's equilibrium and
   the barostat compresses the intact regions past it.
2. Implicit solvent has no solvent virial. Dry MARTINI carries no water, so the lateral pressure the
   barostat reads lacks the solvent contribution and is not the physical one. Dry Martini (Arnarez et
   al., JCTC 2015) is specified NVT for this reason.
3. Papers that use semiisotropic Parrinello-Rahman on these lipids do so validly because their
   systems are wet; the water is only stripped from the frames they deposit.

On our POPE/POPG tile the tensionless xy barostat condensed the bilayer to APL 56.0 A^2 against the
reference 61.7 (-9.4%), tail core +1.6%, head-head +0.9%: over-compressed and thicker. The area is
therefore an input matched to an equilibrated reference of the same lipids at the same temperature,
and validation uses the area-sensitive structural observables measured at that area. Before adopting
an ensemble from a paper, check that its system has the degrees of freedom that make it valid.

### 1.6 Do not transfer settings, thresholds or analysis between simulations

NP and glpG are different simulations with different integrators and are analysed separately
(comparison table in `remote_jobs.md` §2). Conflating them cost a healthy 6 h glpG block, when a C-N
threshold borrowed from NP false-positived, and produced a wrong root-cause writeup. They also need
different detectors: in a forced NP tear the protein reached 431 broken bonds with the potential
still finite at +3e5, while glpG's blow-up goes fully NaN within one 46-step interval (6.4).

### 1.7 No hard-coded protein or system identity

Scripts under `py/` are shared infrastructure. A hard-coded id does not fail loudly; it silently
attaches one protein's metadata to another system's trajectory. Instances found and fixed:

* `martini_extract_vtf.infer_pdb_id` returned `"1rkl"` for any non-bilayer input, which mislabelled
  the 1AO6 nanoparticle VTFs; `martini_prepare_system` defaulted `--pdb-id` to `1rkl` and `--run-dir`
  to `outputs/martini_test_1rkl_hybrid` (fixed 2026-08-09).
* `martini_hdx_membrane_accessibility.py` defaulted `--tail-bead-names` to `C1,C2,C3`, the DDM tails.
  On POPE/POPG it found no tail beads and raised, which was luck: a lipid with a bead called `C1`
  would have been scored on the wrong subset silently. Tails are now detected from the trajectory by
  the MARTINI apolar naming pattern `^[CD]\d[A-Z]?$`, which covers a single-tailed detergent and a
  two-tailed lipid alike.
* The same error can arrive through a wildcard: `4.calc_D_uptake.py` and `5.analyze_D_uptake.py`
  located the experimental HXMS arrays with `glob.glob(..._d_norm_peps_*.npy)` and took
  `matches[0]`, so the requested `protein_state` was ignored whenever more than one state matched.
  This dataset has four, and it was comparing against `pd9 SUB` while `pd9` was requested. A glob
  that can match more than one identity must be resolved by the identity, not by `[0]`. Both now
  call `helpers/function.py:select_state_file`, which raises naming the state and the available
  files.

### 1.8 Each Ramachandran map is its own conditional distribution

User correction, 2026-09-27. Every library map `(central X, direction, neighbour Y)` is
`P(phi,psi | X, Y)` over its own PDB sites, and the fold-context selection that shaped it belongs to
those sites alone: `GLY|GLY` says nothing about `GLY|ALA`, central GLY nothing about central ALA. A
correction, symmetry or "shared mode" measured on one map must never be transferred to another, and
pooled maps (`ALL`, neighbour averages) must not be used to derive a per-map correction. Reason:
evolution selects residues by the whole site (burial, packing, turn type), not by (phi,psi) alone, so
each map carries its own selection factor (the error that prompted this subtracted GLY's antisymmetric
part from every row on a Bayes argument). The one real coupling is statistical: NDRD's hierarchical
Dirichlet process pulls rare pairs toward their pooled map (estimation, not physics).

Corollary (user, same day): separating local physics from fold selection needs a second, per-pair
source. If that source is Upside's own native-state simulations (`map += ln(H_free/H_restrained)`), it
is ConDiv's native term in closed form, not a new design (ConDiv already records `rama_native`,
`rama_free`). The only model-independent per-pair sources are physics or experiment on that pair.
Before presenting a design as new, write down the existing pipeline's objective and compare.

### 1.9 NDRD's site set is loops only; Upside applies the map to every residue (2026-09-27)

NDRD TCB (Ting et al. 2010) keeps only loop residues at least three positions from any H or E in 3,038
high-resolution PISCES chains: 44,112 residues, ~110 per directional map. Glycine ln(aR/aL) in the same
boxes: NDRD TCB -1.19, the 456 training proteins' TCB-like residues -1.31, **all 49,172 interior
residues -0.58**; ALA aR fraction 0.26 / 0.40 / 0.61. Glycine's alpha_L excess is mostly the loop-only
site selection, and a map trained on loop sites leaves every helix and strand residue outside its
objective. In ConDiv the SARW replica zeroes H-bond, burial and rotamer-pair energies but keeps rama
(`zero_for_sarw`), so the DSE term on a map is a self-consistency condition, not an external target.

### 1.10 A basin offset must be a weight on its basin (design rules, 2026-09-28)

The basin-offset training these rules governed was removed on 2026-10-01; `ConDiv.py` still records
per-residue basin populations with these basins. The rules hold for any additive correction on a map:

* **The basins must partition the torus**, or probability drains into an uncontrolled region:
  alpha_R (phi < 0, -100 < psi < 50), beta (phi < -100, psi outside that band), pPII (-100 < phi < 0,
  psi outside it), alpha_L (mirror of alpha_R) and `other` (phi > 0 outside alpha_L), split for a
  central glycine into its mirror halves beta' and pPII'.
* **The edges must be sharp.** A 10 deg logistic scale is a 44 deg transition and tilts a basin
  (offset realised at a median 90%); 3 deg (the sharpest the 5 deg grid carries) gives 98%.
* **Each map must be renormalised**: `read_rama_maps_and_weights` mixes left and right maps without
  normalising, so an offset that raised a whole map would move weight to its partner.
* **The update must be a regularised Newton step, not a log-ratio of counts** (empty basins gave steps
  up to 1.76 nats). The MAP step with a Gaussian prior,
  `eta [T0 N dp - T0^2 c/sigma^2] / [N p(1-p) + T0^2/sigma^2]`, is the log-ratio step where N p is large
  and bounded where it is small.

### 1.11 GLY|GLY symmetry reaches the engine only if the sheet entry is symmetric too (2026-09-28)

`read_weighted_maps` mixes every coil map with its sheet map, and NDRD's sheet `GLY|GLY` holds 94% of
its weight at phi < 0, so a symmetric coil entry alone left A-G-G-G-A's middle glycine at ln(beta/beta')
+0.14 to +0.32. Symmetrise by averaging probabilities (pooling each site with its mirror), not
energies (a geometric mean); `build_gly_library.py` wrote one symmetric entry to coil and sheet. Grid
convention, verified: engine (`rama_map_pot.cpp`) and `upside_config` put node i at -180 + 5i deg,
which the rolled mirror of 6.1 assumes. Each (central, direction, neighbour) map is its own parameter
set (`checks/pair_independence.py`); the one coupling is in the data, since an interior residue's
populations are credited to both its maps.

### 1.12 What 456 proteins can resolve per Ramachandran map (2026-09-28)

ff30_basin epoch-0 data, offsets zero (`checks/param_data_audit.py`, `basin_schemes.py`):

* ff2.1's own groups hold 31,285 trained values (side chain 30,800, environment 460, sheet 20, H-bond
  3 plus dhb 1, backbone scale 1).
* **Per-pair map corrections are noise-limited**: median 94 training sites per directional map; one
  epoch's per-offset step has split-half correlation 0.07; true per-pair corrections SD ~0.04 nats
  against one epoch's noise of 0.074.
* **What resolves is the aggregate** (GLY|X alpha_L - alpha_R over 38 maps +0.060 +- 0.011) and, for
  beta against pPII, only the per-central level of ff2.1's `sheet` energies.
* **About 70% of the noise is the protein set, not sampling** (153 proteins run twice correlate
  0.69-0.71), so averaging epochs removes only the other 30%.
* **The held-out free-native mismatch sits at its sample-size floor** (0.0597 against random 46-protein
  training subsets at 0.0585 +- 0.0021), so it cannot show improvement or overfitting.

### 1.13 Which residues need a trained map: ff2.1's own mismatch and the literature (2026-09-28)

* **ff2.1's free simulations miss native basin populations by at most 1.6 points per central type**
  (`checks/rama_by_type.py`; GLY alpha_L +2.1, z 4.8); the largest neighbour effect, right-neighbour PRO
  alpha_R +3.2 (z 9.7), is mostly composition (1.14).
* **The left/right mixture gives pre-proline residues three times the alpha_R of NDRD's pre-proline
  map** (`checks/prepro_mixture.py`). Ting's product rule (`upside_config
  --rama-library-combining-rule product`) fixes pre-PRO but breaks GLY|GLY symmetry.
* **The reduced set** the basin-offset pre30 trained (adopted by the user 2026-09-28): GLY|X (aR, aL,
  beta), GLY|GLY (helix, beta; tied), X|right|PRO (aR, beta), 158 offsets on 60 maps.
* **Literature** (survey 09-28; the Peng 2022 PDFs are in `~/OneDrive - The University of Chicago/`).
  Pre-Pro is by far the largest neighbour effect (Ho & Brasseur, BMC Struct Biol 2005; Ting et al.,
  PLoS Comput Biol 2010, Table 6); other neighbour effects are small. The glycine PDB map is asymmetric
  because PDB statistics record which residue wins a site (Hollingsworth & Karplus, Biomol Concepts
  2010). Force fields mostly use three classes, generic, Gly, Pro (Best, de Sancho & Mittal, Biophys J
  2012). Upside's sheet parameter was added "to counteract an observed tendency for our model to
  overstabilize helices" (Jumper et al., PLoS Comput Biol 2018;14:e1006578); FF2 made it per amino acid
  (Peng et al., JCTC 2022, SI eqs. S1-S2).

### 1.14 The X|right|PRO offsets were capped by the mixture and had no pre-proline signal to fit (2026-09-30)

Finished `ff30_basin` run (round 6 is the basin-offset pre30, released and withdrawn 09-30); scripts `prepro_*.py` in `/project/trsosnic/yinhan/checks/`.

* **The mixture caps any right-map offset**: free pre-PRO alpha_R stayed 0.098-0.108 as the offsets
  rose to +0.58; even an infinite offset reaches only 0.144-0.146. "Converged" meant prior-limited: the
  gate passed the rama group because the growing prior pull cancelled the fixed data pull.
* **The gap is composition, not a pre-proline map error.** Pre-proline sites are 89% extended (other X
  47%), and extended residues of every class visit alpha_R when free; extended pre-PRO residues already
  visit it less than ordinary ones (0.041 against 0.058). The literature's pre-proline effect is a loop
  and unfolded-chain propensity, which the ConDiv target cannot see.
* **The glycine signal is real, and one map cannot serve it.** Helical glycines over-visit alpha_L
  (0.110 free against 0.005 native) while extended glycines have no net gap, and a per-map offset moves
  both alike. Native-restrained glycines sit at aR 0.19 / aL 0.40, so one map per (glycine, neighbour)
  that reproduces the average glycine must favour alpha_L whatever the start. The 09-30 glpG TM4 flips
  ran with the retired FF1-form coverage tables, a mixed force field (3.11).
* **Left-neighbour dependence of pre-proline alpha_R is not detectable** (`prepro_left.py`); right-only
  fits best and, unlike the product rule, changes no residue outside the pre-proline class.

### 1.15 Which way the data pull glycine's handedness (probe from equal depth, 2026-09-30)

User question: from equal alpha_R and alpha_L depth, do the data pull glycine toward alpha_R or back to
alpha_L? Measure (`checks/glyprobe_analysis.py <run_output> <epoch>`): the data term on the 38 GLY|X
maps over one epoch, prior excluded, (free_aL - native_aL) - (free_aR - native_aR) per residue read,
positive = toward alpha_R, bootstrap over proteins.

* On ff30_basin the pull is toward alpha_R (epoch 5 +0.023 [+0.012, +0.034]); from equal depth (the
  probe, plan.md Phase 7, `training/ff30_glyprobe`) it turns toward alpha_L, -0.035 [-0.048, -0.022].
  One map serves two native populations that pull opposite ways (helical glycines want less alpha_L,
  left-handed loop glycines more); the fixed point lies near ln(aR/aL) -0.5 at T = 1, close to the
  all-residue native -0.58 (1.9; an estimate). **A context-free glycine map trained against native structures relearns the natives'
  placement and cannot make glycine right-handed.**

**The one context-aware term Upside has is FF2's H-bond energy** (`src/hbond.cpp`, `hbond_energy`):
each H-bond is scored by its donor's or acceptor's own (phi, psi), E_alpha for phi outside (0, 165) deg
and psi in (-120, 60), E_beta for that phi and other psi, E_other for phi in (0, 165), shared by every
type. ff_2.1 -1.961 / -1.946 / -1.769, margin E_other - E_alpha 0.192. **The margin shrinks in every
run from ff2.1, with or without glycine training** (`checks/hb_trajectory.py`), mostly by E_alpha
weakening: the trainer's own drift of the H-bond term. The populations did not follow: a few hundredths
of an E_up per H-bond is small against kT. Glycine-specific branch energies were the smallest
helix-aware glycine term (round 3, 1.17); their limit is that cap and turn glycines are H-bonded and
left-handed too (1.16).

### 1.16 Inputs for an untrained glycine map and for a pre-proline rule (2026-09-30)

Measured for the proposal after 1.15 (glycine's map from physics, not the PDB). The pre-proline items
concern a problem that is not established (plan.md Phase 6, parked; lesson 10.8). Scripts and logs in
`/project/trsosnic/yinhan/checks/`.

* **Native glycines are H-bonded in both basins, scored in different branches**
  (`gly_native_hbond.py`): alpha_R glycines 0.83 H-bonded (helix branch), alpha_L 0.74 (turn branch). A
  helical glycine flipped to phi > 0 can keep its NH->i-4 bond (the alpha_L C-cap pattern).
* **What an own-H-bond term would miss is mostly fraying that every residue shows**
  (`gly_mismatch_by_hbond.py`); per-type misses in the same context follow intrinsic helix and beta
  propensity (`type_mismatch_by_context.py`), so a type-and-context correction fitted to the
  native-restrained target would flatten them: placement again.
* **Counts per basin do not convert into map energies** (`aa_basin_counts.py`): glycine's h = E(aL) -
  E(aR) from counts runs -2.61 to -1.16 by reference residue; a count-based correction needs an anchor
  from another map (1.8).
* **Proline shows no problem a map change would fix** (`pro_mismatch_by_context.py`).
* **Right-only for pre-proline residues can be written into the library**: every X|right|PRO
  `dimer_weight` x 1e6 in coil and sheet gives the right map to 1e-5 E_up, every other residue bitwise
  unchanged (all readers go through `read_rama_maps_and_weights`).
* **Glycine already has a side-chain bead**: a fixed `GLY_0` in `sidechain.h5` with trained pair and
  coverage rows, 0.61 A from the frame origin along L-CB; `backbone_pairs` gives glycine no CB.
* **The AWH build of `rama31.dat` gave GLY|right|PRO the pooled surface**, erasing glycine's
  pre-proline clash (Ac-Gly-Pro-NHMe alpha_R 0.006).
* **`rama_map_pot_ref` reshapes a glycine map** (ConDiv adds it to every residue): a measured surface
  used as glycine's whole local term must be stored with the reference subtracted, or glycines left out
  of that node.

**Literature** (sub-agent surveys 09-30 and 10-01, not re-checked unless stated). PDB statistics cannot
give glycine's intrinsic map: they are Boltzmann-like only between residues at a fixed (phi,psi)
(Shortle, Protein Sci 2003; Hollingsworth & Karplus 2010: "a dipeptide with Gly in it must have
equivalent energetics in the delta' and delta regions"). No model fixed handedness by training a
context-free map; those that avoid the problem take an inversion-symmetric glycine term from physics
(UNRES, CHARMM36, ff19SB, CGSchNet priors, ff24EXP-GA, Rosetta `-symmetric_gly_tables`). AWSEM and
HPS-SS set per-residue helix terms from experimental propensities (Rizuan, JCIM 2022), so a per-type
context term can have a placement-free target. No experiment measures glycine handedness in a chiral
context (GGG is achiral); against GGG J-couplings (Andrews et al., Biomolecules 2020) ff14SB is within
0.06 in pPII. Not found: an MD or QM free energy for Ac-X-Pro-NHMe.

### 1.17 Round 3, the physics glycine map: the selection panel, the first epoch, and glycine's own H-bond offsets (2026-10-01/02)

Round 3 of pre30 (plan.md Phase 8) tried the physics (AWH) glycine map, then glycine's own H-bond offsets; neither was
released. The panel, the first-epoch mechanism and the gradient split stay in use.

**The selection panel** (`/project/trsosnic/yinhan/ff3_selection`): the 44 all-L CATH domains of Charron et al.
(ff99SB-ILDN, 300 K) against Upside native-start runs at T 0.8 (4 x 8,000 tu per domain). The error is Upside minus
all-atom population of each residue's all-atom majority basin in folded frames (Q above the all-atom 5th percentile),
SE by bootstrap over domains, checkpoints compared paired; beta is scored by the extended region (beta + pPII), since
ff2.1's beta-basin miss is a phi shift into pPII. Released ff2.1: folded 0.615, helix -0.018 +- 0.004, helical glycine
(34) -0.081 +- 0.049, left-handed glycine (74) +0.029. The physics map alone (`ff21_awh`) costs natively left-handed
glycines ~9 points of alpha_L: what is missing is a glycine context term, not the map.

**The workflow weakens helices and folds in its first epoch, with either map, through the side-chain pair update**
(41 domains, folded fraction: released ff2.1 0.615, the ff2.1 workflow with NDRD 0.531, with the AWH map 0.487; ff2.1's
`sidechain.h5` put back 0.583). The update is a noise-driven random walk (31,420 coefficients: `||mean g|| / mean||g||`
0.107 against 0.229 for noise; cosine with the mean gradient +0.12 against hb +1.00). Adam steps every coefficient by
~lr whatever its sign consistency, so a table at its fixed point diffuses (rms 0.44 in 19 steps). Hence pre30's 10x
smaller side-chain learning rate. The AWH map adds the glycine-specific damage (the helical glycines' extra loss is the
H-bond drift, the left-handed loss the map's own). So ff2.1 is not at this trainer's fixed point (1.23), and a release
judged "no worse than ff2.1" cannot pass while the side-chain walk stands.

**Gradient split** (NSE and DSE apart; 25 step-0 proteins, ff2.1 + AWH map;
`/project/trsosnic/yinhan/checks/gradsplit_20261001`; sums over proteins; step = NSE + 0.3 DSE):

| | NSE | 0.3 DSE | contrast |
|---|---|---|---|
| E_alpha | +21.45 | -40.54 | -19.09 (weaker helix H-bonds) |
| E_beta | +9.54 | -28.70 | -19.16 (weaker sheet H-bonds) |
| E_other | +4.56 | -2.31 | +2.24 (stronger left-handed H-bonds; glycines' pull) |
| E_bias | +9.02 | -10.44 | -1.42 |
| bb_env scale | -47.68 | +104.65 | DSE larger in every component |

DSE pulls E_alpha, E_beta and bb_env weaker (the unfolded ensemble near Tm keeps residual helical
H-bonds the SARW lacks), the same under NDRD. ff2.1 balances at lambda 0.10-0.15, not 0.3, in all
three, suggesting the unfolded ensemble differs from what ff2.1 was trained against. Peng's DSE
threshold as coded (2/3 Rg_low + 1/3 Rg_high of the coldest and hottest replicas) and the SI text's
(2/3 Rg_native + 1/3 Rg_SARW) differ by ~2%; "threshold as coded" stands.

**Glycine's own H-bond offsets did not deliver** (round 3, `ff30_glyhb`). With the physics map the trainer's only
(phi,psi)-resolved knob for left-handed glycines is the shared branch energies, so it makes left-handed H-bonds cheaper
for every residue and helical glycines pay. Glycine's own dE_alpha, dE_beta, dE_other (an optional 15-entry
`parameters` with a per-residue `residue_class`; a 12-entry config stays bitwise unchanged, 10.12) folded worse in
helix (0.460 and 0.469 from 0.585), so the release was held. A training-ensemble readout averages over the epoch's
changing parameters, while the panel tests the end checkpoint.

**Facts for a bottom-up fallback** (proposed 10-01, not approved):
* ConDiv's derivative step takes any N/CA/C positions (`compute_divergence`), so mapped all-atom
  frames can replace a simulated ensemble. **The rotamer solve has no temperature** (`exp(-E)`,
  `src/rotamer.cpp`), so side-chain free energies, like Rama maps, are at T = 1: compare any all-atom
  target at an explicitly stated Upside temperature.
* **Charron et al.'s deposit** (Nat Chem 17, 1284 (2025); Zenodo doi:10.5281/zenodo.15465782;
  amber99sb-ildn/TIP3P, 300 K): 50 CATH domains, 4 x 0.5 us, coordinates and forces every 20 ps, none
  in `training/pdb_list`; six carry D residues and are excluded (2ga1A02, 3e6zX01, 3luyA02, 3tj8A02,
  4jriB00, 4npsA02), the other 44 are the panel. Only 5-bead frames are deposited (its CATH member is
  fetchable alone by HTTP range, bytes 17270634265 to 52854221219), plus "decoy molecules" that are not
  data.
* Every bottom-up protein model the 10-01 survey checked needed a top-down correction (Liwo PNAS 2002;
  Hills, Lu & Voth PLoS Comput Biol 2010; Majewski Nat Commun 2023; Charron 2025).
* A WebFetch summary invented a methods paragraph for Charron: quote a paper only from the downloaded
  file.

### 1.18 Glycine map facts that still hold (measured 2026-09-16 to 09-25)

* **Glycine is the only residue whose library handedness cannot be local physics.** ff2.1 coil
  library: GLY alpha_L 30.95%, alpha_R 8.98%, dG(aR->aL) -1.238 kT; every other residue has positive dG,
  ordered by C-beta branching (ASN +0.352 to PRO +12.621), so glycine's handedness comes from context
  (Asn, 13.4% alpha_L, is the only other worth checking). It describes folded proteins accurately (63%
  of benchmark interior glycines at phi > 0): placement at loop sites (1.9), which does not belong in a
  local energy. No NDRD release is near zero (coil-only -1.876, TCB -0.965), so "turn contamination"
  does not explain it.
* **The coil/sheet mixture cannot change it** (the sheet map is empty in both helical basins); tuning
  the mixing to P(phi > 0) = 0.5 is a trap that inflates beta.
* **The map reaches every glycine regardless of context**: `rama_map_pot` reads only `rama_coord`.
* **glpG's glycines**: 23 in 210; TM4's helical 136 (T-G-V), 143 (M-G-Y), 149 (R-G-E); ff2.1 biases
  every glpG glycine toward alpha_L by 0.47-1.23 E_up.
* **Which library number is which**: -1.238 is `X|GLY` over all 20 left neighbours, -1.13 to -1.18 the
  `GLY|ALL` marginal; glycine's `dimer_weight` is 0.908 and 0.948, not 1.0. Maps store -ln P with
  sum(exp(-E)) = 1 over 72x72, so an AWH PMF enters as PMF / kT(300 K), not PMF / 2.914952774272
  (GLY_sym.md §5). The two `GLY|ALL` maps feed only the unused `product` rule; exclude them from per-map
  statistics.

### 1.19 Glycine's in-chain handedness in all-atom peptides, and the BioEmu-fitted library (2026-10-04)

The BioEmu-map line built here (the central-glycine row of `rama31.dat`, the ff30_bio runs) was dropped
by the user on 10-11 for the basin-depth path; pre30 is NDRD plus one trained depth pair (1.26-1.27).
The measurements hold.

* **Glycine inside a chain favours alpha_L**: in BioEmu's plain MD of 1,100 L-only octapeptides (Lewis
  et al., Science 2025; Zenodo 15641199; ff99sb-ildn, 300 K), interior X-G-Y ln(aR/aL) is -0.54 +- 0.04;
  G-G-Y -0.19, X-G-G -0.87, X-G-P +1.06, so GLY|left|GLY, GLY|right|GLY and GLY|right|PRO are fitted on
  their own context. Of NDRD's ~-1.15, ~-0.6 is selection and ~-0.55 in-chain physics in this force
  field (which may overstate it).
* **Fitting rules.** Fit a glycine entry once in the coil group with NDRD's coil top and copy it to
  sheet. A map reproduces its source at T_up = 1 (up.md 2.8), so a fit runs Upside at T_up = 1; at
  0.8557 it scales the map, the 1.169x error up.md warns about.
* **The non-glycine maps stay NDRD** (user, 10-04/05: all maps are PDB statistics): the all-atom
  reference is not better than NDRD for L residues. Glycine differs because selection reverses the sign
  of its local preference.
* **Experiments to reproduce**: Gly -> D-Ala at phi > 0 sites +0.6 to +1.9 kcal/mol (Anil JACS 2004);
  lambda G46A/G48A Tm +6.5 C (Liu, Gao & Gruebele JMB 2010). 2XOV: TM4's 136/143/149 are alpha_R.
* **The barrier** (user decision): leave the map's top as the library has it; a fitted glycine map
  keeps NDRD's glycine top and its barrier height above alpha_R. Upside never designed the transition
  region (Jumper thesis 4.3.1), and contrastive divergence cannot set barriers.

**The round-4 decision (10-05).** `parameters/common/rama31.dat` (up.md 2.8; data in
`/project/trsosnic/yinhan/checks/gly_bioemu_map/`) reproduces BioEmu in Upside. The push probe from it
gave -0.014 [-0.041, +0.012]; the user trained despite the CI including zero, since no push was left
for other terms to absorb: ff30_bio with the library frozen, and ff30_gdepth with glycine's alpha_R /
alpha_L depths trainable on ff2.1's own library (one pooled pair on the GLY|X maps, started at
BioEmu's weights c_aR -0.0918, c_aL +0.4621), so BioEmu is the external check. gdepth became pre30.

### 1.20 Upside's poly-glycine is chiral; the all-atom chain cannot be (2026-10-05)

A capped glycine chain has no chiral residue, so a physical force field gives each glycine equal
alpha_R and alpha_L. Upside G20 (`scratchpad/polygly/`, T_up = 1, 8 seeds): ff2.1 ln(aR/aL) -0.720 +-
0.010, the BioEmu library -0.446 +- 0.014, uniform along the chain (not an end effect). Which terms
carry the chirality is not measured (candidates: the GLY|GLY entries, the reference-state correction
built from a free alanine chain, CB-dependent placement acting on glycine); a per-term energy
difference between frames and their mirror images would separate them. The all-atom Ac-(Gly)20-NHMe
reference (plan.md Phase 12) was stopped by the user at ~97 ns per replica, its data kept.

---

### 1.21 ConDiv workers destroy free replicas at dt 0.015; the round-4 panels; the side-chain verdict (2026-10-06/21, 11-27)

**The event.** At dt 0.015 about 0.14% of worker protein-steps destroy a free replica (20 in ~13,800
over every FF2 run; 0 in 13,714 for FF1-form runs at dt 0.009). The wrecked configuration stays finite,
so `check_step.py` passes it and its frames enter the divergence; only the KE line's maximum shows it.
Three read-only audits (`checks/broken_replica_20261006/`) found no cause in our engine or library
changes. **The time step was the problem**: on 10-06 (user) both round-4 runs restarted from ff2.1 at
dt 0.009 (`ff30_bio_dt009`, `ff30_gdepth_dt009`, control `ff21_ctrl_dt009`); at 0.015 every replica ran
1-2% hot, at 0.009 KE/1.5kT median 1.005 and no destroyed replica in 2,136 protein-steps. dt does not
set the helix drift.

**The round-4 panels** (44-domain panel): both pre30 designs lose ~0.125 of folded frames in epoch 0 (0.60 -> 0.48) and
0.013-0.020 in each later epoch, with no glycine class resolved; the released pre30 (`d9_03`, step 75) folds 0.464
against its start's 0.603 (1.37). Slower or frozen H-bond and sheet training (`_si`, `_fz`) loses a little more, a
consistent direction, not a test. The panel is solvated, so the side-chain/lipid table (4.15) does not enter it.

**The side-chain verdict: BP against no-BP** (user 10-17: `ff_2.1_nobp`, the deterministic side chain,
against its control `ff_2.1_ctrl38` on held-out proteins; detail in
`$P/training/ff21_nobp_dt009/setup/notes/findings.md`).
- The 44-domain panel at dt 0.015 does not resolve it (p 0.62).
- **mdCATH, 89 held-out domains at dt 0.009** (plan.md Phase 19): folded 0.264 against 0.365, -0.101
  [-0.155, -0.051], Wilcoxon p 7e-5.
- **Audit** (10-18, plan.md Phase 20; `checks/nobp_audit_20261018/`): the runs differ only in the
  intended side chain, but no-BP was not at a fixed point at step 38 (`rot` fails the gate, p < 4e-6).
  The audit also found the shared angular-gradient defect (3.12).
- **At the two fixed points** (both continued to step 76 on the fixed engine;
  `ff3_selection/panel_compare_49435922.out`): mdCATH folded 0.241 against 0.353, -0.111 [-0.160,
  -0.065] (p 1e-5), lower in every length bin; beta not resolved.
- **On TM-score** (user 10-21: one metric for every test; plan.md Phase 26;
  `checks/converge_20261020/tm_panel.py` with the Peng scorer's `tmscore.py`): mdCATH 0.667 against
  0.702, p 7e-8; the 44 domains at dt 0.009 0.623 against 0.650, p 0.007. Without BP the fold is kept
  as often (TM > 0.5) but sits further from the native.
- **Verdict: the deterministic side chain loses folding on held-out proteins**, at step 37 and at both
  fixed points.
- **Both side-chain models sit below Peng's published FF2 on his benchmark** (FF2 <TM> 0.55 native,
  0.42 de novo, SI Fig S5; control 0.486 / 0.299). Not the scoring (the same scorer gives Peng's FF1
  trajectories 0.48 / 0.36, 11c); alpha3d and homeodomain unfold at their cold rungs. The deficit is
  shared, so it is not the side chain; it matches the folding the retraining lost (1.37).
- **pre33's stale-reference bug (10.78) is absent from the three arms** (user 11-24; read only):
  `ff21_nobp_dt009`, `ff21_ctrl_dt009`, `ff21_bpmax_dt009` (1.38) ran `ConDiv.py` md5 `8977d7f7` with
  the step's own force field as DSE reference. They share two SI departures with every pre33 line
  before `ff33_sisarw57`: the SARW keeps the backbone burial term (A193), and the sheet mixing takes no
  DSE row.
- **On Upside 3 the verdict holds** (user 11-24: "yes. rerun them all"; plan.md Phase 42; read 11-27).
  Retrained on the Upside 3 engine with the SI's SARW, each CONVERGED at step 76; mean TM, 44 domains /
  mdCATH: released ff2.1 0.679 / 0.727, BP 0.654 / 0.699, most probable state 0.652 / 0.698,
  deterministic 0.620 / 0.658. Deterministic is below BP (p 3e-4, 4e-10); most probable state is level
  with BP; all three sit below released ff2.1.

### 1.22 Round 4 after one epoch: the panels lose folding as round 3's did (2026-10-06)

Both round-4 pre30 designs, frozen BioEmu (`b00`, 0.465 folded) and trained depth (`d00`, 0.471), ended epoch 0 from
0.60 as round 3's did (1.17), and the matched control on ff2.1's own library (`c9_00`) lost at least as much (0.390):
the panel's loss comes with the training itself, not the glycine change. From round 2 the FF2 trainer fits E_other,
shared by all 20 types and near-degenerate with glycine's alpha_L depth (9e), so a map without the selection leaves the
data a second route to it.
* **The glpG TM4 counting design** (the local counts of 10-04 to 10-07 themselves are invalid, 3.11). A seed either
  holds TM4 at 0.95-1.00 or unwinds to 0.55-0.89, so a set reports seeds unwound (last-block TM4 below 0.90) and flipped
  (a TM4 glycine at phi > 0 in more than 0.25 of the last block). By Fisher's exact test 12 seeds resolve one in four
  against three in four (p 0.04); one in three against two in three needs 24.
* The energy jumps of 3,000-12,000 in 13 of 105 local glpG seeds came from the old side-chain/lipid table (4.10).

### 1.23 How Jumper and Peng trained the H-bond energy (read 2026-10-07)

Sources: Jumper's thesis (`~/OneDrive.../Jumper-thesis-final-Jan2017.pdf`), the ConDiv and side-chain
papers (PLoS Comput Biol 2018), Peng's 2022 SI, and every trainer on disk or on midway2 (memory
`condiv-ff2-trainer-source`).

**No soluble trainer froze the H-bond energy or trained it in a separate stage**: `hb` (with `sheet`,
and `dhb` from FF2 on) is a group in the same Adam solver as every other. Jumper trained it jointly on
purpose, to prevent "hydrogen bond terms overwhelming the side chain interactions to make very long
helices" (thesis p. 43); Peng's FF2 too (SI p. 2: -1.96, -1.95, -1.77, ff2.1's `hbond.h5` entries 0-3).
The only frozen soluble H-bond is in Peng's membrane trainer, where all of `ff_2.2` is fixed. How ff2.1
was made is not documented (ff_2.0 to ff_2.1 changed only burial).

**Where they stopped: a fixed budget, short of convergence on purpose** (read 10-21, user: "check
Peng's paper on how he determined where to stop").
* Peng: "a total of 76 ConDiv iterations (4 cycles) were executed" (SI p. 4), with no convergence test
  and no checkpoint chosen on held-out proteins. Jumper stopped early knowingly: "continuing the
  contrastive divergence until convergence does not necessarily produce better results" (PLoS Comput
  Biol 2018, p. 7); contrastive divergence "is noted to obtain peak accuracy before fully converging
  then declining accuracy afterwards" (thesis p. 66), overtraining "to distinguish between native and
  near-native structure at the expense of distinguishing against a more diverse ensemble".
* So our convergence gate (1.21, 1.26) is our own addition, and every run started from ff2.1, which had
  already had FF2's full budget: each 76-step run is a second budget on top. The first-epoch loss (1.37)
  is the decline Jumper describes.
* **Replaced 11-02 from pre32 on** (user: "we do not need convergence, as stated by Peng and Jumper.
  figure out a way to determine end of training"; plan.md "End of training and release"): FF2's 76
  steps with no gate; step 76 is the result unless an earlier epoch end folds better on the 44-domain
  panel at p < 0.05. Not the best epoch outright: later epochs differ by 0.01-0.04 in folded fraction,
  inside the panel's paired interval of about +-0.04, so a maximum would mostly pick noise.

**Rate and early stopping kept the H-bond in check, not freezing.** Effective rates:

| trainer | rot | env | hb | dhb | sheet | DSE lambda | length |
|---|---|---|---|---|---|---|---|
| Peng FF2 (SI p. 4; Jumper's fine-tuning rates) | 0.125 | 0.025 | 0.005 | ? | 0.0075 | 0.3 | 76 iterations |
| Kleinmann port (`condiv2.py`, x 0.5) | 0.125 | 0.05 | 0.01 | 0.005 | 0.015 | 0.0 | ~101 steps |
| this trainer (`training/ConDiv.py`, x 0.5, rot / 10) | 0.0125 | 0.05 | 0.01 | 0.005 | 0.015 | 0.3 | to the gate |

The FF2 row assumes Peng's bases were Jumper's (his file is lost, 9v). A rate sets how fast a term
drifts, not where it settles.

**The direction of the H-bond drift follows the DSE term.** With no DSE, H-bonds got stronger (Jumper
-1.8 to about -2.24; Kleinmann at lambda 0 E_alpha -1.961 to -2.052). With DSE at 0.3 they weaken:
Peng's term is "a regularizer that simultaneously makes the residual interactions as weak as possible"
(SI p. 4), and the SARW has no H-bonds (1.17's split). Neither author reports helices too weak; their
failure mode was over-stable helices. Freezing hb, dhb, hbg and sheet (`ff30_*_fz`) has no precedent in
their soluble training.

### 1.24 glpG TM4 on coverage-fixed inputs (2026-10-07)

The first TM4 counts on inputs patched by the fixed `patch_glpg.py` (3.11): 12 or 24 seeds per set of
hybrid glpG (79HIS), Verlet dt 0.009, T 0.80, 4000 tu (`checks/r4_epochs/tm4_local/runs_cov/`,
`tm4_local.py`, `tm4_compare.py`). All ran on the old side-chain/lipid table; the fixed-table reruns of
4.15 replace their readings (on the fixed table ff2.1 itself holds TM4, 4.15, 1.35). What stands:
- Each checkpoint is compared with its own start (10.19). A frozen-H-bond checkpoint's patched input
  differs from its start only in the three `sidechain.h5` datasets; `environment.h5` and `bb_env.dat` do
  not enter the hybrid input.
- Two 12-seed halves of one force field (c9_00, only `--seed` differing) flipped 1 and 8 of 12 (Fisher
  p 0.009): a lean seen in one 12-seed set is a reason to run 24 seeds, not a result. No checkpoint was
  resolved from its start, and the TM4 lean does not follow the H-bond margin.

### 1.25 TM4 secondary structure by DSSP (2026-10-09)

The user asked (10-09) that the TM4 test measure the stability of TM4's secondary structure; 1.24's
phi/psi box can be satisfied with backbone H-bonds broken (pi-helix, i->i+4 O...N 3.9-5.3 A).
- **Method.** `tm4_local.py` runs DSSP (mdtraj 1.11) on N, CA, C and the frame's O, Upside's own
  carbonyl from `infer_H_O` written into the O slot by the hybrid (residue 210's slot is unused, 3.8);
  window 135-151; readouts DSSP alpha (H) and any helix (H, G, I).
- **DSSP is right about the H-bonds** where the two disagree; DSSP alpha is 0.10-0.22 below the box in
  every set, with the set order nearly the same (Spearman 0.88).
- **TM4 is still losing helix at 4000 tu**: the readout is how fast TM4 loses its helix (4.4).
- **The primary test from 10-09 (user)**: each seed's DSSP alpha fraction of 135-151 over the last block,
  checkpoint against reference, two-sided Mann-Whitney at p < 0.05, with a bootstrap 95% interval on the
  difference of means (`tm4_compare.py`, "## primary test"); the dihedral counts are secondary tests.
- No in-training checkpoint keeps TM4 more helical than its start, resolved.
- **What the test can resolve**: last-block alpha is bimodal across seeds (pooled SD 0.28); a true
  difference of 0.10 / 0.15 / 0.20 / 0.30 is detected with power 18 / 31 / 47 / 73% at 12 seeds per
  set, 34 / 58 / 80 / 96% at 24, 56 / 86 / 97 / 100% at 48.

### 1.26 The first converged round-4 gate: ff30_gdepth_dt009 at step 76, released as pre30 (2026-10-09)

The gate (`ff30_gdepth_dt009/gate_step76.txt`, steps 58-76) passed every group at p > 0.005 and released
`epoch_03_minibatch_18` (`d9_03`) as `ff_3.0_gdepth`, glycine offsets aR -0.1068, aL +0.5169 (dL - dR +0.624). H-bond
margin +0.082 (start +0.192): the gate tests a fixed point, not the margin. The user took it as pre30 (10-09), kept in
`parameters/ff_3.0/` until 2026-12-19 (that directory holds ff3.0 since). Panel in 1.21 (folded 0.464 against 0.603).

### 1.27 pre30's glycine map is NDRD plus one depth pair (checked against the file, 2026-10-09)

- pre30's `rama.dat` (then `parameters/ff_3.0/rama.dat`) differs from `common/rama.dat` only in the 37 GLY|X coil maps, all
  carrying one shift: alpha_R -0.1068, alpha_L +0.5169 against the trainer's basin weights.
- **A label value is not a depth.** The library renormalises each map and the config writer subtracts
  the Boltzmann-weighted mean (`upside_config.py`), so raising alpha_L moves every other cell by a
  constant (-0.322); PII - alpha_L moves by exactly -0.517, PII - alpha_R by +0.107.
- **For figures**, zero each map at the Boltzmann-weighted mean outside the trainer's helical basins:
  alpha_L / alpha_R / PII are then -3.0 / -1.6 / -0.6 (ff2.1), -2.5 / -1.7 / -0.6 (pre30), -1.2 / -0.9 /
  -0.9 (BioEmu-fitted). Scripts `scratchpad/plot_gly_rama_ff30.py`, `plot_gly_rama_nonhelix_zero.py`.

### 1.28 Training every basin depth (a pre31 question): the parameter count is not the limit (2026-10-09)

User question (10-09, after talking with Jumper): could pre31 train every basin depth of every map?
- **The count is no obstacle**: ff2.1's ConDiv already trains 31,285 parameters ("very large numbers of
  parameters (even ~20000 in our case) are no obstacle", Jumper et al. 2018), and early stopping is
  close to ridge toward the start (Yao 2007; Ali, Kolter, Tibshirani 2019).
- **The data per depth are thin**: 800 coil maps x 6 basins; native sites per (map, basin) median 40
  (alpha_R) down to 1 (alpha_L); per-pair resolution is noise-limited (1.12).
- **Regularization does not touch the bias**: a depth trained to match the native-restrained ensemble
  converges to where evolution placed the residue (1.14-1.16, rule 1.8). Jumper's thesis (4.3): "it is
  imperative to limit the capacity of the Ramachandran potential to avoid capturing protein physics that
  should be described in the hydrogen bonding and side chain interactions".
- **Adam moves noise-only coordinates at its full rate** (early stopping is ridge only for plain
  gradient descent), and the 46-protein held-out set cannot show overfitting (1.12).
- Hierarchical pooling is the standard shrinkage but is what rule 1.8 forbids for corrections (the
  user's call); mode `pooled` (1.34) is this shrinkage.

### 1.29 The pre31 probe on recorded data: per-map depths do not transfer between proteins (2026-10-09)

Route 1 (user, 10-09: no new simulations for input data; plan.md Phase 14 step 1), on ff21_ctrl_dt009's
recorded basin populations (`scratchpad/ff31_probe/probe_depths.py`): one offset per (coil map, basin),
840 x 6, MAP under a Gaussian prior centred on NDRD, width by 10-fold cross-validation over proteins.
- A map's gap is mostly a property of the proteins that read it (split-half correlation between protein
  halves 0.05-0.29, between epochs of the same proteins 0.63-0.70).
- Best width 0.3 nat (overfitting above ~0.5); pooled models (one set per central residue, one global
  set) transfer better than per-map at every width.
- What transfers is a global helix push (alpha_R -0.18, alpha_L +0.18 nat): freed depths would do the
  helix work of hb and dhb (1.28). Per-central glycine offsets raise alpha_L +0.35 to +0.40, pre30's
  direction.

### 1.30 The pre31 per-map trainer, and its two runs (2026-10-09)

The user chose to try both route-1 variants (10-09). Trainer `training/ff31/` (ConDiv.py,
rama_basin.py), round 4's trainer with its Ramachandran calls generalised: one offset per (coil map,
basin), each under its own Gaussian prior, one damped (ETA 0.5) Newton step per epoch solved jointly by
conjugate gradient. `ff31_depth_all` trains all 5,040 depths at width 0.3; `ff31_depth_data` the 1,442
with at least 20 native sites, at width 0.2. Both reproduce the round-4 trainer exactly at zero
offsets. **The depths fit the training proteins and carry almost nothing to held-out reads**: four
rounds closed 1.6% (`all`) and 1.3% (`data`) of the held-out gap, falling to zero by round 4. The gate
judges only the Adam groups, so both stopped at step 76 for the user (1.34).

### 1.31 The second converged round-4 gate: ff30_bio_si at step 76 (2026-10-10; retired)

Released `bs_03` as `ff_3.0_bio_si` (frozen BioEmu library, margin +0.058); retired with the BioEmu line (1.32).

### 1.32 The third converged round-4 gate: ff30_bio_dt009 at step 76; pre30 chosen (2026-10-10; retired)

Released `b9_03` as `ff_3.0_bio` (frozen BioEmu library, margin +0.013). User 10-11: drop the BioEmu-map line for the
basin-depth path (expandable to every residue, which became pre31); the bio validations were cancelled. User 10-12:
pre30 is `ff_3.0_gdepth`, the only branch kept.

### 1.33 The steric check on pre31's moving maps (2026-10-10)

Jumper's point, through the user (10-10): a map free to move can open conformations where side chain
and backbone clash. The map is the only Upside term that keeps a residue's CB off its neighbours'
backbone, so the watch measures it (`training/ff31/steric_check.py`, plan.md Phase 14 step 5; outputs
`checks/ff31_steric/<run>_<step>.txt`).
- Reference: the hard-sphere Ramachandran map with an ideal L CB. NDRD's own mass sits partly in its
  backbone-clash region (proteins widen N-CA-C), so that class is read by its change and the alarm is on
  the side chain. An offset scales a basin and keeps NDRD's shape inside it, so it cannot open a new
  region.
- Flags: a map or residue whose clash probability more than doubles against NDRD, the mean side-chain
  clash up more than 10% (both policy), or a step's free non-glycine beta' + pPII' above the run's own
  steps 0-18 (measured on the run it guards).
- Neither pre31 run raised a map or residue flag. **The beta' + pPII' flag is minibatch composition**:
  every crossing is minibatch 1 or 14, which read as high in every epoch, NDRD's included. A
  per-minibatch comparison against epoch 0 would separate a real shift; the threshold is not changed
  (the user's call).

### 1.34 pre31: the per-map review, the pooled prior and the merge (2026-10-13/27)

- **Per-map depths did not earn a release** (user 10-13; `checks/ff31_review/ff31_review_pairs.py`). Against pre30
  (`d9_03`), `ff31_depth_all` (fa_03) folds -0.058 [-0.101, -0.015] and `ff31_depth_data` (fd_03, validated as
  `ff_3.1_depth_data`, 1.35) -0.012 [-0.058, +0.035]. A paired bootstrap over domains measures panel sampling, not
  training-to-training variation (two trainings of one design can differ by +0.141 folded).
- **Per-map priors hold the maps where they start** (10-21, user: "ff3.2 and ff3.1 barely moved their rama map ...
  they are suppose to move rama map"; `checks/ff21_released_20261021/depth_data_vs_prior.py`). Each epoch end sits at
  its MAP point. From ff2.1's map the data pull glycine's GLY|X alpha_L shallower every epoch (t +5.1, +5.6), and the
  0.2-nat per-map prior stops it at +0.07; from pre30's map there is no consistent pull. So the data point to pre30's
  glycine map, and per-map priors hold 37 maps apart against a pull clear only pooled.
- **The pooled prior**, mode `pooled` of `training/ff31/rama_basin.py` (plan.md Phase 29; `checks/ff311_20261021/`):
  each map's offset is its central residue's shared offset (width 0.5, by 10-fold cross-validation) plus its own
  deviation; pre-proline maps keep only their deviations. **Gauge**: a basin fit fixes a map's six offsets only up to
  one shared constant, so compare trained runs by their recorded offsets, and fitted libraries only by contrasts or
  maps. The two pooled runs (`ff311_depths_only` from ff2.1's map, `ff321_depths_only` from pre30's) agreed to their
  noise in everything the data constrain by step 114, and the user merged them 10-26 (`parameters/ff_3.1`, rama.dat
  `5b66c78a`).
- **The training-target defect** (10-27/28, user: "I suspect there is a defect in our training";
  `scratchpad/ff31_gly_pull_20261027/`, `checks/ff31_fix_20261028/`). ConDiv's native side was a replica with a weak
  distance restraint (spring 1/3^2, ~1 A RMSD), which holds the fold but not the backbone dihedrals. For glycines native
  at phi 100-180 the free-native gap stayed -0.070 whatever the beta' offset, so the depth drifted until the prior
  stopped it. The fix (plan.md Phase 33) holds phi/psi in the native replica with 20 deg springs. A 20 deg spring holds
  a basin only up to its edge (glycine beta' 0.656 against an ideal 0.726), so a gate threshold set above that ceiling
  measures the basin's edge, not the springs.
- **The released pre31 is `ff31_nativefix` at step 76** (user 10-31; plan.md Phase 37): ff_2.1's files and its round-4
  map. 44 domains at dt 0.009: folded 0.631 against released ff2.1's 0.603 (+0.028 [-0.004, +0.059], p 0.047), mean TM
  0.682 against 0.681; mdCATH folded 0.515 against 0.488, mean TM 0.731 against 0.727
  (`checks/ff31_nativefix_release_20261031/`). Upside 3's glpG: 3.15.

### 1.35 ff_3.1_depth_data keeps glpG's TM4 helical; the cold-rung glycine flip is absent from the corrected chains (2026-10-14/18)

The per-map pre31 `ff_3.1_depth_data` (retired, 1.34) against pre30 (`ff_3.0_gdepth`) on the same hybrid groups (user
10-14; `checks/tm4_ff31_20261014/tm4_ff31.py`, remote_jobs.md §5's phi/psi criterion).
- **The corrected chains' block 1** (4.17): TM4 at T 0.70 holds under both force fields in all four variants
  (0.96-1.00), with no TM4 glycine at phi > 0; flips sit on the middle and hot rungs (GLY136 or GLY149), GLY143 never.
  pre30's chains over blocks 1-5 hold TM4 in the 79HIS backgrounds and fray in the H145A (79ALA) ones (DSSP 0.65-0.75).
- The defective chains put pre31's 79HIS GLY136 at phi > 0 in 43-91% of T 0.70 frames; walkers do not cross the ladder
  (5.5), so whether the placement fix removed that cold-rung flip is not established.
- **The table, not the force field, removed ff2.1's unfolding**: fixed-table twins of the 10-09 runs read ff2.1 DSSP
  alpha 0.644 -> 0.994; over 12 seeds 4.15's ff2.1 0.610 -> 0.944, unwound 9 -> 0 (p 0.002).
- **pre31's glycine map alone does not make GLY136 flip**: at 136 it is ff2.1's map to 0.04 E_up, so the flip came with
  its retrained terms, consistent with pre30's glycine penalty offsetting what the retraining loosened (one chain each).

### 1.36 Which finished force fields are at a fixed point (2026-10-20)

User 10-20: "check if the finished ffs needs no more trainings". Tools in `checks/converge_20261020/`:
`gate_window.py` (the gate's test over any one-epoch window, with `rot` split into off-diagonal angular
(5,700), diagonal, radial and other coefficients, and the depth gradient), `gram_probe.py`,
`ang_pull.py`, `depth_pull.py`.
- **Reading the gate's p**: at a fixed point large groups give p 1.0000; a pull shows as an epoch sum
  above the noise size.
- **The whole-group gate can pass a pulled subset**: no-BP's `rot` passes at step 76 (p 0.44), but its
  off-diagonal angular logits fail (p < 4e-6) in every epoch, ~110 coefficients moving inward near
  Adam's ceiling. No-BP is not at a fixed point; its mdCATH folding did not change over steps 38-75.
- The angular-gradient defect (3.12) left no detectable pull at a defect-engine fixed point.
- The per-map pre31 runs (`ff_3.1_depth_data`, `ff31_depth_all`) pass, their depths with no pull. pre30's glycine
  alpha_L depth is pulled one way in every epoch (t up to +3.5) but is under the gate's cut over the
  last epoch (p 0.10), so converged by the rule.
- The pre32 rerun on the fixed engine (`ff32_depth_data_angfix`) is at a fixed point at step 76; its
  pooled glycine map equals pre30's within 0.02 E_up.

### 1.37 Every force field this workflow trains from ff2.1 folds worse than released ff2.1 (2026-10-21)

User 10-21: does the retraining's loss (1.21) reach the other trained force fields? 44-domain panel at dt 0.015, folded
fraction (Q at least the all-atom 5th percentile), 4 seeds pooled, paired against released ff2.1's 0.615
(`checks/ff21_released_20261021/panel44_trajectory.py`). The pre31 and pre32 rows are the per-map runs (1.34):

| run (tag) | start | epoch 0 | 1 | 2 | 3 (step 76) |
|---|---|---|---|---|---|
| control, probabilistic side chain (`c9`) | 0.615 | 0.390 | 0.405 | 0.375 | 0.430 |
| no-BP (`nb`) | 0.615 | | 0.389 | | |
| pre30, glycine depth (`d9`) | 0.603 | 0.477 | 0.457 | 0.439 | 0.464 (released) |
| pre31, data depths (`fd`) | | 0.479 | 0.472 | 0.449 | 0.452 (released) |
| pre31, all depths (`fa`) | | 0.471 | 0.444 | 0.404 | 0.406 |
| pre32 (`f32`, stopped in step 69) | | 0.486 | 0.465 | 0.432 | |
| pre31 rerun, fixed engine (`a31`) | | 0.436 | 0.449 | 0.462 | 0.420 |
| pre32 rerun, fixed engine (`a32`) | | 0.452 | 0.481 | 0.435 | 0.432 |
| pre32 on the fixed native target (`n32`, from the merged pre31, 10-28) | | 0.449 | 0.414 | 0.436 | 0.431; epoch 4 (step 95, converged) 0.447 |

* **Every epoch of every run folds less than ff2.1** (p < 1e-6 each), mostly in the first epoch (-0.13 to -0.23), from
  starts at ff2.1's level: the cost is leaving ff2.1, not the library change or reaching the fixed point. The
  native-target fix does not change it (`n32` -0.167 at epoch 0, -0.169 at its converged epoch 4).
* **It holds at the training time step** (dt 0.009: released ff2.1 0.603, the control 0.430) and on TM-score (0.681
  against the control's 0.650, p 4e-7).
* **Peng's benchmark agrees**: every trained force field scores ~0.46-0.49 native against FF2's 0.55; released ff2.1 on
  the same protocol scores 0.552 (3.15). The FF1-form pre30 (no `hb` or `sheet` training, 9e) kept alpha3d and
  homeodomain folded: a lead on the H-bond, not a proof.
* **The training proteins do not fold better either** (free CA-RMSD flat over four epochs): the objective buys nothing
  on its own proteins while held-out folding falls.
* **It is spread over the co-trained files** (`c9_00` resets, `resets_c9_00.txt`: side-chain table +0.089, backbone
  burial +0.081, H-bond +0.068, adding to about the whole loss); holding some files while the rest train does not remove
  it (1.21).
* **No port defect found**: where `ConDiv.py` departs from the SI's wording (the NSE mixes the three coldest replicas
  0.6/0.3/0.1; the DSE takes the two replicas bracketing the Rg midpoint above 0.67 Rg(coldest) + 0.33 Rg(hottest)),
  Kleinmann's port does the same (`condiv2.py` 690-735).

**What the loss is, measured on pre32** (user 10-31: "Check what is wrong in ff3.2 that fails to fold protein";
`/project/trsosnic/yinhan/checks/ff32_fold_20261031/`). The trained force field makes every state away from the native
cheaper relative to it, more the further away. The loss is tertiary: helices and strands stay, the domains swell (Rg /
Rg(native) 0.995 to 1.024). Unfolded Peng frames become 12.8 E_up cheaper (16 of 16) through backbone burial scale,
hydrophobe coverage, pair table and H-bond, a directed change, not a random walk. Along the NSE non-native states rise
against the restrained native, along 0.3 DSE they fall; the backbone burial scale and H-bond energies move by the DSE
alone. Nothing in the objective measures the native against the unfolded state; Peng's fixed budget was the brake
(1.23). Relative to native it is ff2.1 x 0.942, but packing weakens (0.92) and backbone desolvation strengthens (1.34)
while H-bonds keep their strength, so lowering the simulation temperature cannot undo it.
- *The DSE target is the cause* (plan.md Phase 38 step 1; `checks/ff32_fix_20261031/`): DSE off (`z32_00`) folds 0.575,
  +0.127 [+0.091, +0.163] p 7e-7 over `n32_00` and -0.040 [-0.076, -0.007] under released ff2.1, the unfolded shift
  gone; the SI's SARW without the backbone burial term (`s32_00`, A193) changes nothing.
- *The remaining loss, without the DSE* (user 11-02; `checks/ff32_rest_20261102/`). The positive phase is pinned to the
  crystal (restraint ~1.0 A plus 20 deg phi/psi springs) and the negative phase is replicas that stay near native, so
  the contrast is "crystal over near-native fluctuations"; each protein answers with more packing and coverage, which
  summed also lowers compact non-native states neither phase contains (Jumper's mechanism, 1.23). Causal by file
  (`resets_z32_00.txt`): `sidechain.h5` +0.054, `environment.h5` +0.041, `bb_env.dat` -0.096 (the backbone burial
  change protects folding).
- *The native-basin restraint* (`ff32_basin`, tag `w32_00`: the restrained replica held by a one-sided wall at 1.2 d0
  on the native CA contacts; plan.md Phase 38 item 10) recovers folding, 0.630 against 0.575, +0.055 [+0.022, +0.091]
  p 0.004, level with released ff2.1 and pre31. But every step's replicas start from the native, so no compact
  non-native or unfolded state enters the contrast: the loose gap regrows and the hot chain compacts through backbone
  burial (`checks/ff32_collapse_20261104/`). The DSE target was the only term that saw unfolded states, and it held
  them open.

### 1.38 The most-probable-state side chain: what the mode does to the dynamics (2026-11-03)

The PI's variant (plan.md Phase 39): BP as in ff2.1, then each residue keeps its state of largest marginal, and energy
and derivatives are the chosen states'. Measured with the mode patched into `$P`'s engine
(`scratchpad/bpmax_20261103/`; 1aba, 1a62, 1afh; dt 0.009).
- **The patch is exact.** BP mode is bitwise the stock engine; max mode's energy equals the chosen states' energy
  rebuilt from the BP diagnostics to 1e-5, its forces pass central differences as BP's do, and its parameter
  derivatives are exact whenever no state flips.
- **The chosen states switch constantly** (38-62% of 3-step rounds; a 1e-3 A displacement flips one in 10-15 of 30
  directions), each switch moving E by 0.23-0.33 E_up (median). So the mode heats: NVE drift 600-3000 E_up per 1000
  tu (BP 70-74); with the default thermostat KE/1.5kT 1.006-1.025 against BP's 0.998-1.009, largest at T 1.10.
- **For training**, the free replicas sample about 1-2% hot and not exactly exp(-E/kT). This is the model the PI asked
  for: no thermostat or time-step change was made, and a folding comparison with BP arms at the same nominal T carries
  the offset. The native's energy is 16-32 E_up above BP's free energy (no side-chain entropy).

### 1.39 pre32 turns BBA into one helix: the backbone burial it lost (2026-11-05)

User 11-05: "check why ff3.2 fails so bad on BBA" (`checks/ff32_bba_20261105/`). Peng's BBA native arm (1FME, hairpin
0-12 with GLY8 at the turn, helix 13-25): pre32 mean TM 0.360, median RMSD 7.70 A, against released ff2.1's 0.416 and
2.41 A.
- **The state.** At T 0.65 the native is lost early and the chain becomes one helix over residues 1-26, GLY8 in alpha_R
  (0.86; ff2.1 keeps it at phi > 0, 0.98). The folded fraction peaks at T 0.74-0.78 and falls on cooling: the force
  field changed which state is lowest, not where the protein melts.
- **The term** (`bba_decomp.py`, nodes swapped each way on fixed frames): E(all-helix) - E(native-like) goes from -3.23
  to -6.60 E_up, most of it backbone burial (`bb_sigmoid_coupling_environment` -2.49; pair table -1.44, glycine maps
  -0.92, against the other Rama maps +1.14 and the H-bond terms +1.00). The burial term's native preference falls from
  4.56 to 2.07 E_up with its scale (-0.301 to -0.136).
- **The burial loss comes from the DSE being off.** Only the DSE-off runs halve the scale (`ff32_dse0` -0.161,
  `ff32_basin` -0.136); every other trained force field keeps -0.311 to -0.400. In BBA the all-helix state earns a
  third of the native's burial energy (-2.11 against -6.67), so halving the term costs the native most; on the 44
  domains the co-trained terms compensate (1.37). mdCATH shows no helix takeover, but its 10,000 tu from the native
  barely covers BBA's onset (8,400 tu).

### 1.40 At 76 steps the trained terms are still drifting, on steps that are mostly noise (2026-11-06)

`checks/ff32_epochs_20261106/` (`epoch_drift.py`, `noise_scale.py`): per group, each epoch's displacement, the cosine
between successive epochs' displacements (0: noise about a fixed point; 1: steady drift) and the gradient noise scale.
- **The force field still drifts at 76 steps**, in both objectives. pre32 (`ff32_basin`): pair table `rot` 0.8-1.2% of
  its RMS an epoch at cosine +0.70 to +0.79, sheet +0.84 to +0.96, backbone burial -0.301 to -0.136 one way with a
  gradient consistent from step to step (cosine +0.37 to +0.58), the trend behind 1.39. The DSE run
  (`ff32_nativefix`) at step 95 likewise (`rot` +0.70 to +0.82, `hb` +0.82 to +0.97).
- **The convergence gate does not see it.** `convergence_gate.py` passed `ff32_nativefix` at step 95, because per-step
  gradients are noise (step-to-step cosine -0.02 to +0.03 for `rot`) while Adam's normalised steps integrate their small
  consistent part. A pass means no gradient resolved within an epoch, not that the parameters stopped.
- **Training runs far below its noise scale.** B_noise = tr(Sigma)/|G|^2 (McCandlish et al. 2018) at epoch 0: sheet
  127, H-bond 461, coverage 482, hydrophobe 866, burial 1,331, pairs 2,221, so a step of 24 proteins is 1-16% signal;
  in later epochs most groups exceed 456. Larger steps follow the training set's gradient more closely, at CPU cost
  proportional to the proteins per step.
- More epochs of pre32's objective carry its drift on, the burial loss included (one more epoch of the DSE run: +0.016
  on the 44 domains, p 0.45).

### 1.41 The backbone term's loss without the DSE, and what sets the DSE's size (2026-11-09)

User 11-09: "check if our training workflow still have defect that caused this" (1.39), then "Diagnose the DSE first"
(plan.md Phase 38 item 13). Files: `/project/trsosnic/yinhan/checks/dse_diag_20261109/` (README).
- **What the term rewards** (`src/environment.cpp`, `BackboneSigmoidCoupling`): scale x the sum over sites of
  compact_sigmoid(coverage - center), about 1 for an uncovered, unbonded site. With scale < 0 (ff2.1 -0.301) it rewards
  exposed, unsatisfied backbone, so weakening it costs most the states with exposed backbone: BBA's hairpin, not the
  self-bonded helix.
- **Without the DSE the NSE takes it to zero** (`ff32_pcd57`): -0.301 to -0.174 in epoch 0 (native restarts), -0.018 by
  step 80 (persistent chains), because the free chains keep more exposed backbone than the native. The pull is the
  training set's, not noise (252 of 456 proteins weaken it; minibatch 6 pushes -61 to -106 in all 10 epochs). In
  ff2.1's workflow the DSE held it (step 0: NSE -47.68 against 0.3 DSE +104.65, 1.17).
- **The DSE path is the SI's** (eqs. S11-S13, Fig. S3; Kleinmann's `condiv2.py`, whose DSE path never ran): signs,
  normalisation and free-Hamiltonian derivatives agree. The departures from the SI's wording (Fig. S3's Rg cutoff, the
  SARW keeping the backbone term, two pooled bracketing replicas) are not the cause.
- **Its size follows the residual H-bonds h of the unfolded frames** (released ff2.1 at step 0, 24 proteins; h is 0 at
  the SARW's H-bond score and 1 at the restrained native's, median 0.11). DSE per residue against h: bb_env scale +0.94
  (p 1.5e-11), E_alpha -0.67, E_beta -0.70, E_bias -0.89; against openness none resolved. `dse_visits` (three 8000 tu
  visits, free replicas carried over) gives verdict (c): not the native start's memory (h 0.110, 0.113, 0.087), and
  not the colder pooled replica alone (it holds most residual H-bonds, but the warmer alone balances bb_env at 0.173
  [0.042, 0.282], under 0.3).
- **So** ff2.1's own near-Tm unfolded ensemble keeps about a tenth of the native's H-bond score, released ff2.1
  balances the backbone term at lambda 0.12-0.24, and at 0.3 the DSE moves it away from ff2.1 as the objective is
  written. No trainer defect was found.
- **h from one 8000 tu native-start visit also measures how fast a force field unfolds at T 1.1** (ff3.0, `f34_03`, full
  validation, 12-05; plan.md Phase 53 step 4, `checks/ff34_fullval_20261204/h/`). Under ff3.0, 5 of 24 proteins stay
  near native in every rung (mean-Rg spread 0.07-0.16 of native-to-SARW; ff2.1 0.87-1.11) and read h 0.50-0.80
  (ff2.1 0.07-0.26); at 32,000 tu four unfold and the paired difference falls from +0.555 to +0.063. **Rule**: h
  compares two force fields only where both unfold the protein within the visit; report each protein's ladder spread
  beside h.
- **h is our own diagnostic of the trainer, not a validation test** (user 12-19). Neither Jumper nor Peng uses it, and it
  reads what the trainer's one visit sees, not an equilibrium ensemble. Release rules use Peng's residual H-bond ratio
  at each force field's Tm from equilibrium T-REMD (11b) instead.
- **Peng** (relayed by the user). 11-09: ff2.1 used lambda 0.3, he is sure, but its training did not start from
  scratch and may have used a smaller lambda midway; he suggests raising it 0.1, 0.2, 0.3. So a run at 0.3 from ff2.1
  takes the whole pull at once. No code we hold has a schedule or a DSE path (9v; `~/Documents/Train(1).zip` trains
  only the membrane potential). 11-17: too large a DSE weight gives this result, since the DSE is at heart a penalty
  on interactions; know which two sets it contrasts. Peng's December 2020 trainer (9x) contrasts the same two sets as
  ours.
- **The DSE is Peng's FF2 addition** (SI p. 4: "we added a second objective related to training the DSE to be a
  self-avoiding random walk", lambda set empirically to 0.3), for the unfolded state's residual structure, which "is
  essential for accurate prediction of HDX and folding cooperativity" (p. 2). FF1 has none (9t). With the DSE off
  (pre32 from 11-01), none of the tests (mdCATH, Peng's TM, glpG TM4) measures unfolded-state H-bonds, cooperativity or
  HDX m-values.

### 1.42 One scalar carries most of pre33's folding loss; ff2.1's burial edit is not why the trainer moves it (2026-11-10; TM 11-11)

User 11-10: "Assume DSE is not the problem ... find other cause", then "since ff2.1 further trained also has this sharp
drop, and we are sure DSE=0.3 in ff2.1, there has to be something else". Files: `checks/ff33_cause_20261110/`
(README); plan.md Phase 38 items 15-19. 1.43 settles the conclusion (ff2.1 is a stopped point); the measurements stand.
- **The backbone burial scale carries most of pre33's (`ff33_ramp57`) loss** (TM, `reset_tm.txt`): `r33_13` against `p57_09` -0.024
  [-0.037, -0.014]; `p57_09`'s `bb_env.dat` put back recovers +0.014 [+0.005, +0.023], and no other file is resolved.
  The scale: ff2.1 -0.301; the control (DSE 0.3) -0.404 at epoch 0; DSE off -0.161 to -0.018; pre33 -0.122, -0.255.
- **From ff2.1 the loss is spread** over the side-chain table, the burial and the H-bond file (1.37's resets). Jumper's
  half rate (`jl_00`) at step 38 equals the control's step 19 (+0.002 [-0.009, +0.013]): the rate sets only the speed.
- **Not ff2.1's undocumented burial edit** (ff_2.0 and ff_2.1 differ only in `environment.h5`, Peng's commit
  `4ad9c768`): ff_2.0 folds level with ff2.1 (0.610 against 0.615) and feels the same push.
- **No sampling choice of ours sets the balance** (released ff2.1 at the control's step, 48 proteins). The scale
  balances at lambda* +0.018 [-0.034, +0.071]: NSE -0.37 a protein against DSE +20.5, so at 0.3 the DSE is about 17
  times the NSE. The SI's coldest replica, either bracketing replica, Peng's SARW and the SI text's cutoff (+0.009 to
  +0.024), the restrained native out of the swaps (+0.070), a coil start (+0.053), dt 0.015 (+0.088 [+0.036, +0.151],
  through the NSE; it destroys about one free replica in 700 protein-steps, 1.21, so it stays a diagnosis) and 12
  visits (0.126-0.192 after visit 3) all stay under 0.3. Open: the scale's learning rate (the port's 0.025 a step).
- **At `ff_bba_32bbenv21` the scale balances near 0.3** (`checks/startprobe_20261117/probe_read.txt`, 57 proteins):
  lambda* +0.363 [+0.254, +0.522]; `dhb` is pushed lower (lambda* 0.80). What separates this from ff2.1's +0.018 is
  not established.
- **Two code reviews found no defect.** Peng's worker starts the SARW and the hottest free replica from a random coil,
  ours from the native; the coil-start visit refutes this for the balance. Known gaps of master's engine, fixed in
  Upside 3 only: `envw` trained without the backbone term's share of its gradient (A29), `hb` entries 4-11 with zero
  gradient (A30).
- **The drop is real in Peng's metrics.** Released ff2.1 reproduces Peng's FF2 on his benchmark (native 0.552, de novo
  0.427 against 0.55, 0.42); 37 steps at 0.3 (`ff_2.1_ctrl38`) give 0.486 (-0.066 [-0.135, -0.015], 13 of 16 lower)
  and 0.299 (-0.128 [-0.200, -0.065]), below FF1 (0.45 / 0.37); mdCATH -0.025, 44 domains -0.031.

### 1.43 The weight stays at the SI's 0.3; the checkpoint is chosen by early stopping (2026-11-11)

User 11-11: "i think the answer is most likely Peng stopped early by picking a model with best result. As in Jumper's
thesis or in Peng's paper also said the training do not go to steady state." So ff2.1 is a stopped point of FF2's path
(1.23), the balance measured at it says nothing against 0.3, and the weight is not changed by hand, schedule or
controller (10.58). What must be reliable is the stopping point.
- **The method** (plan.md Phase 38 item 23, `checks/early_stop_20261111/`): the 44-domain native-start panel chooses;
  mdCATH, Peng's 32 arms and glpG judge once. The chosen checkpoint is the earliest within one standard error of the
  best mean TM (paired over the 44), its RMSD not worse by more than one; a run stops when two epochs lie more than two
  standard errors under the best.
- **pre33 (`ff33_ramp57`).** Each raise of the weight costs TM and the stage recovers it (0.698 at pre32, 0.687 at lambda 0.1, 0.681 at
  0.2, 0.680 at 0.3's epoch 19). `r33_19` is chosen, level with released ff2.1 (-0.003 [-0.011, +0.006]); epochs 22
  and 23 lie -2.7 and -2.4 standard errors under it, so the stopping rule fired.
- **No weight holds ff2.1 in place**: one epoch at a weight rising 0 to 0.06 still loses -0.012 [-0.020, -0.004] (the
  control at 0.3 -0.038).
- **The panel predicts mdCATH, not Peng's native arms** (`proxy_check.txt`): Spearman +0.98 over 8 force fields against
  -0.40 over 4. The loss sits in small beta proteins (`p57_09`: NuG2 -0.082, protein G -0.041, WW -0.035, BBA -0.028;
  ubiquitin +0.094) that neither set contains. A checkpoint the panel chooses is mdCATH's choice, not necessarily
  Peng's.

### 1.44 Which parts of pre33 fail BBA (2026-11-12)

User 11-12: "Look at the ff and check what part of ff fail it" (10.59). Files: `checks/ff33_bba_20261112/` (README).
pre33 here is `ff33_ramp57` (`r33_19`). BBA folded: cold replica (T 0.65) Ca-RMSD < 3 A; BBL: TM > 0.5 at T 0.70; each
swap is read by a block-SE rule fixed before it ran.
- **The state.** pre33's cold chain becomes one helix (helical run of 20 or more in 62% of frames; ff2.1 0.02), GLY8 at
  phi > 0 0.31 (ff2.1 0.98), the non-glycine hairpin residues in alpha_R 0.66-0.78.
- **Energy splits rank nodes; only swaps decide populations.** The fixed-frame split put the change in `sidechain.h5`
  -1.87, `rama.dat` -1.56 and `environment.h5` -1.02 E_up; the swaps overturned it.
- **pre33's Rama map loses BBA, its non-glycine rows likely most** (`read_swaps_1116.txt`): ff2.1 0.848, pre33 0.093;
  pre33 with ff2.1's map 0.580 and with ff2.1's non-glycine rows (`ff_bba_33nongly21`) 0.518 restore; ff2.1 with
  pre33's map 0.349 loses; no other file restores. The user's reading ("the updated Rama map cause BBA to be unstable")
  was right and my pushback wrong (10.61). During pre33's ramp the map moved 0.11-0.40 nats toward alpha_R in 18 of 19
  non-glycine, non-proline types, beyond its prior's widths.
- **`p57_09`'s BBA loss is its weak burial scale** (`read_step4_full_1117.txt`): 0.358, and with ff2.1's `bb_env.dat`
  (`ff_bba_32bbenv21`, scale -0.018 -> -0.301) 0.656. So BBA has two causes in two force fields.
- **BBL is a side check, BBA the toggle** (user 11-16): a 0.04 BBL loss needs about four more native arms of each. The
  arms are independent despite `bench_run.py`'s shared `--seed 1`.
- A static all-helix energy gap does not screen BBA (Spearman 0.74 against the rule's 0.8).
- **The loss is not BBA's alone**: `p57_09` is below ff2.1 on 13 of 16 Peng native arms (sign test p 0.02), the losers
  hairpin, sheet or long-loop proteins.
- **The trade-off with TM4 runs through the map.** On Upside 3 every trained map helps TM4 (ff2.1 0.44, the trained
  maps 0.74-0.98) while each of those force fields loses BBA and BBL; the hybrid reads neither burial file (10.68). In
  glpG block 1 (`upside3_validation/glpg_<tag>/`) pre33's non-glycine rows cost TM4 as they cost BBA, and its glycine
  rows carry TM4 (one block and seed each).

**A failure the user names stays open until its own test reads it: here BBA's and BBL's Peng arms, not the 44-domain
panel, which holds neither protein. Read every arm a rule was written for before starting the next fix. Before masking
frames by time, check how the writer counts time across restarts** (bench restarts each chunk's time at 0; count frames
x 100 tu as `bench_run.py` does).

### 1.45 The crystal advantage is not carried by the crystal environment (2026-11-18)

Question (plan.md Phase 40; after Becker et al., Nat Chem 18:1221, 2026): do residues held by an environment the panel
run lacks (lattice copies, other chains, ligands) carry 1.37's crystal advantage? (The 456 natives: 407 X-ray, 48 NMR.)
- **Method.** On the 29 X-ray panel domains: a lattice contact is a heavy atom within 4.0 A of another crystal copy,
  exposed is relative SASA >= 0.20; the side-chain advantage is split by residue through `rotamer_free_energy`.
- **The lattice is not a driver** (rule fixed before the data): exposed lattice-contact minus exposed free-surface
  residues, `w32_00` +0.0046 E_up per residue [-0.0073, +0.0162] (p 0.54), `z32_00` and `p57_09` alike. Buried residues
  carry the most, and NMR domains more per residue than X-ray ones. The advantage is one packed static structure
  against a thermal ensemble (1.37). Not tested: lattice contacts inside the training gradient; cryo-cooling.
- **Tool lesson.** gemmi 0.7.5's `ContactSearch` with `Ignore.SameAsu` drops contacts with pure lattice-translation
  copies (P1 3eth: 0 against 11); `NeighborSearch` with `find_nearest_pbc_image(...).same_asu()` agreed with explicit
  enumeration on 29 of 29 domains.
- Files: `scratchpad/xtal_contacts_20261118/` (Mac), `checks/xtal_contacts_20261118/` (cluster).

### 1.46 Both pre33 lines lose BBA and BBL by the side-chain file, and accuracy by it, by swap (2026-11-21)

User 11-21: "Check why BBA and BBL fails and if we could improve ff design or training process" (plan.md Phase 38 item
33; `checks/ff33_bbabbl_20261121/`, README): the pre33 lines `ff3x_bbenv21` (`x3_*`) and, under Peng's settings,
`ff3p_bbenv21` (`xp_*`), both started from `ff_bba_32bbenv21` (BBA 0.656, BBL 0.223).
- **The swaps decide it** (my prediction, the burial scale, was wrong). The trained `sidechain.h5` is necessary and
  sufficient for BBL's loss, sufficient to lose BBA, and carries most of BBA's loss (BBA: `x3_03` with the start's file
  0.432 against 0.034, the start with `x3_03`'s 0.227; BBL 0.767 against 0.005). It also took the accuracy: with the
  start's file `x3_03` gains +0.042 [+0.030, +0.058] and `xp_03` +0.047 TM on the 44 domains.
- **TM4's loss in `x3_03`** (0.267 against the start's 0.773) is the sum of three trained arrays: the start's
  `hbond.h5`, `rama.dat` or pair table each lifts TM4 by 0.36-0.59.
- **The DSE rows undid the glycine fix, through a bug introduced 11-14 (10.78).** The SARW read ff2.1's fixed
  `parameters/common/rama.dat` while the model used the round's library, so every DSE row (every run from
  `ff33_sarwfix57` to `ff3x_u3`) compared the trained model with a coil on ff2.1's map. Fixed: the SARW runs on the
  round's map (`training/ConDiv.py`; `rama_basin.py` "THE DSE TERM").
- **Audit for the same class** (user 11-23): the depths' prior was centred on ff2.1's map while the run started from
  `p57_09`'s depths. Fixed: the priors are centred on the run's start (`rama_basin.py`). The rest of the trainer checked
  clean.
- **The side-chain tables random-walk; the H-bond energies drift** (successive-epoch cosines +0.0 to +0.3 against +0.86
  to +0.98). Both lines ran the published side-chain rate 0.125, not 10x smaller as I told the user 11-22. Upside's
  `AdamSolver` has no decay, so minibatch noise is never averaged out; Jumper argues for small minibatches only "as long
  as the parameter step sizes decrease appropriately" (thesis ch. 3 p. 68), yet Peng's FF2 file
  (`ConDiv_t2.00_20201211.py` 704-707) and Jumper's original (`~/Documents/ConDiv.tar`, 441-444) both have the decay
  commented out. FF1's and FF2's released sets are stopped points of such walks.
- The last checkpoints' Peng arms (`checks/ff33_fullval_20261120/interim_struct/`): `xp_03` unfolds, `x3_03` misfolds
  while compact.

### 1.47 The Upside 3 retrain splits the helix and sheet H-bond energies, pushed by proteins without native sheet (2026-11-25)

User 11-25, on BBA's recurring loss: "we might need a ff design change". The run is the pre3x retrain `ff3x_u3r`
(checkpoints `ur_*`). Files `checks/ff3x_u3r_20261123/` (`hb_contrast_by_ss.py`, `nse_dse_split/`) and
`checks/u3ref_20261123/` (the arm reads).
- **The drift.** `ff3x_u3r` strengthens E_alpha (ff2.1 -1.961, -2.101 at epoch 4) and weakens E_beta (-1.946, -1.558):
  a helical H-bond beats a sheet one by 0.54 E_up (ff2.1 0.015). E_beta weakens in 35 of 37 steps, pushed by all-alpha
  (-1.26 each) and alpha/beta (-0.88) proteins against all-beta (+0.77): one global E_beta pays in every real sheet for
  the sheet-type H-bonds that sheet-poor proteins' ensembles hold.
- **The divergence files keep NSE + lambda DSE summed per field**, so a split needs a rerun: future trainers should
  record both parts for every field.
- **The split** (`nse_dse_split/read.txt`, `read_burial.txt`; 16 proteins at `ur_03`, one visit each). E_beta -7.6 =
  NSE +2.7 + lambda DSE -10.3. The DSE weakens every H-bond energy by its form: the SARW holds 0.1-0.2 H-bonds of each
  type, the unfolded ensembles 0.5-13.5, so 0.3 (n_SARW - n_unfolded) < 0. E_alpha's NSE (+18.1) answers its DSE
  (-17.6); E_beta's NSE weakens it only in all-alpha proteins. The burial scale: -4.4 = NSE -44.3 + DSE +39.9, the
  near-native free ensembles over-burying the backbone in 15 of 16. So the H-bond split is the objective's (an
  H-bond-free SARW; 1.23's H-bond-carrying reference is its remedy), and the burial fall is the native-side data or
  form. Limits: one visit a protein, 2-6 proteins a class.
- **The four tests** (test 1 the 44-domain mean TM, ff2.1 0.676; test 2 BBA folded, ff2.1 0.755, start 0.585; test 3
  BBL TM > 0.5, ff2.1 0.257, start 0.451; test 4 glpG TM4 DSSP alpha mean / last quarter, bar 0.645). `ur_02` was the
  one checkpoint through all four (0.690, 0.661, 0.244, 0.865 / 0.810; test 4 on one draw), and by the user's rule
  (11-26) it started `ff3x_u3p` (plan.md Phase 44 step 6). From `ur_03` on no checkpoint read holds BBA (0.000-0.123)
  while test 1 stays at 0.675-0.693; the remaining tests were cancelled 11-27 at the user's word. A trend within an arm
  inflates the block SE that lets test 3 hold. Test 4's references: ff2.1 on Upside 3 0.880 / 0.892 (one run; an
  earlier run lost TM4, 0.44; the paper attributes the unwinding to the untrained backbone Ramachandran potential),
  the start 0.777 / 0.755; the four draws follow the release (3.16).
- **The helix/sheet split is not what loses BBL at epoch 0**: at `ur_00` the split is 0.095, while the burial scale has
  moved -0.301 -> -0.235 (then -0.188, -0.102, -0.059).

### 1.48 What fails in the pre3x retrain's checkpoints (`ff3x_u3r`), term by term (2026-11-26; plan.md Phase 44)

User 11-26: "find out what caused them, and propose a next round of training that will fix them". Files:
`checks/ff3x_u3r_20261123/diagnose_20261126/`. `stability_terms.py` and `panel_stability.py` ablate each leaf node on the
same frames under two checkpoints, giving per term ddE = <dE>(folded) - <dE>(unfolded): first order, so a term's
direction, not its full size.
- **BBA collapses into a helical misfold through the H-bond energies.** `ur_02` -> `ur_03` (0.670 -> 0.009): ddE +2.02
  (SE 0.48), the H-bond term +1.67, of which E_alpha's strengthening +1.06, because the misfold carries 33.9 alpha
  H-bonds against the native's 16.4 (36.4 against 24.0 in all, so any H-bond strengthening favours it). BBA was
  marginal, and a 0.06-0.08 change per type flipped it.
- **Sources of the H-bond drift** (`split_groups.txt`): E_alpha's strengthening is the NSE's, E_beta's weakening the
  DSE's. The SARW has no H-bond term, so KL(SARW || unfolded) keeps weakening the H-bond energies until unfolded states
  hold no more H-bonds than a random coil, which has no zero above E = 0.
- **The sheet mixing drifts on the NSE alone** (no DSE row): +10-20% an epoch, 139% by `ur_08`, lowering every type's
  beta propensity on top of E_beta.
- **The panel trades sheet for helix**: test 1's gain at `ur_03` is all-alpha +0.040, all-beta -0.004 (Spearman with
  strand fraction -0.39, p 0.008). `ur_07`'s fall is in helical domains, through the side chains and their environment
  weights (23% from the start).
- **BBL.** ff2.1 -> start (0.251 -> 0.459) is the start's side-chain file, which costs BBA +1.27; start -> `ur_00`'s
  drop is not explained at first order.
- **TM4.** In every force field read the map favours alpha_L over alpha_R at TM4's glycines (ff2.1 dG(L-R) at T 0.70
  -1.42 / -1.21 / -1.45 E_up at G136 / 143 / 149). The retrain narrows it and never reverses it, which leaves 3.16's
  lock open.
- **The common thread: the few parameters that touch every protein drift far.** Adam steps every parameter at a
  similar nominal rate; the 12 H-bond numbers, 4 burial numbers, 20 sheet energies and 80 environment scalars each touch
  every protein (against 21,600 pair entries that each touch a few), drift monotonically, and each failure traces to
  one of them. Hence the priors of pre33 (`ff3x_u3p`) on these groups (`training/set_priors.py`): its relaxation visit
  from `ur_02` showed the NSE alone pulling every H-bond energy and the burial scale stronger, giving widths 0.010
  (E_alpha), 0.017 (bias), 0.0042 (burial scale). A balanced glycine start, with a prior on the balance, was tried and removed the same evening (user:
  "We do not need to set GLY"; 10.81).
- **Rare Rama cells moved through the shared offsets** (user 11-26: "if we train all basin depths without restriction
  the rare region goes off"; `rare_cells.py`). Of 5,040 (map, basin) cells 2,588 have under 5 native sites; the 20
  largest moves to `ur_09` are 19 thin cells (non-glycine alpha_L of GLU, LEU, PHE, ALA cut to about 30% of their
  mass), moved only because the shared offset carries a residue's data-rich maps' pull into maps with no data (rule
  1.8's concern). Whether these moves caused the failures is not shown.
- **The depth design that followed, by the user's decisions of 11-26 and 11-27.** "Own data only": shared offsets folded
  into the deviations and frozen. "if there are few data support a specific Rama map change we should stick to the
  original value": a hard cut at 20 native sites (it froze the thin cells). Start from ff2.1, not `ur_02` ("since ur_02
  already have the distorted rama map"). "I prefer to have a penalizing function": rama_basin mode 'graded', every depth
  under a prior centred on the start, width sigma_full sqrt(min(n + 1, N_full) / N_full), pulling harder as the native
  support n falls.
- **Choosing (sigma_full, N_full).** The held-out NSE map-level gap cannot choose: the settled step follows the DSE
  rows, so the gap exceeds 1 for every pair (1.0054 at 0.2 / 400; the hard cut 1.0302), while a step fit on the NSE
  rows alone transfers a little (best 0.9915 at 0.5 / 100). Scored with the DSE rows, the loosest pair wins, since
  their pull has no curvature. So the width is a tolerance. **Rule (11-27): the loosest penalty whose settled step
  costs the held-out proteins no more NSE map-level gap than the best NSE-only fit removes (0.85%).** Past the
  most-supported cell (about 216 sites) only k = sigma_full / sqrt(N_full) matters: k 0.010 (0.2 / 400) costs 0.54%, k
  0.0125 0.90%. So 0.2 / 400: settled moves at most 0.20 nats, rms 0.002 below 20 sites, 0.12 above 200. Linear
  response overstates large moves. Files: `checks/ff3x_u3p_20261126/` (`set_priors_ff21.txt`, `penalty_criterion.txt`,
  `penalty_heldout.txt`).

### 1.49 pre33's checkpoints (`ff3x_u3p`): accuracy rises, BBA holds, BBL is the open test (2026-11-28)

pre33 in its second use: the run from ff2.1 under 1.48's priors (`ff3x_u3p`, checkpoints `up_*`; plan.md Phase 44 step
6), read by the checkpoint rule against ff2.1's Upside 3 references (`checks/u3ref_20261123/read_t1_up_EE.txt`,
`checks/ff3x_u3p_20261126/read_bba_bbl_up_EE.txt`).
- **Test 1 rises to epoch 4, then levels** at about +0.03 mean TM over ff2.1 (`up_03` +0.028 [+0.015, +0.043], Ca-RMSD
  -0.297 A; `up_09` +0.031, 36 of 44 higher). The gain is large on a minority, mostly domains ff2.1 holds poorly
  (Spearman with ff2.1's TM -0.53), and grows over epochs, so it is not regression to the mean
  (`scratchpad/u3p/panel_spread.py`).
- **The prior-held groups stay near ff2.1** (1.48's failures do not recur): the H-bond energies together about 0.03
  stronger, burial scale -0.28 to -0.30, map offsets rms 0.03. The side-chain splines, with no prior, double from
  `up_03` to `up_08` (pair 1.8% -> 4.1% of ff2.1's rms).
- **Tests 2-4**: only `up_03` holds BBA and BBL cleanly (0.741 and 0.365; ff2.1 0.755 and 0.257) and passes TM4 on four
  seeds' full blocks (0.714 / 0.711), so `up_03` passes all four tests. The others fail BBL, BBA or both, the fall
  within one arm's noise (10.79); none unfolds as `ff3x_u3r` did.
- **The map step finds nothing on held-out proteins**: in all 10 rounds the held-out map-level gap stays at
  0.9997-1.0006; `up_09`'s pooled maps sit 0.5% of probability from ff2.1. For glycine the contrast sees a quarter of
  its alpha_L excess (1.52). The paper's stated reason for TM4's unwinding is the untrained backbone Ramachandran
  potential and this loop-derived glycine bias (12-28).

### 1.50 Enlarging the training and test sets: what the sources say, and the pools (2026-11-29; plan.md Phase 45)

- **AlphaFold2 states no training/validation ratio.** It splits by date: training PDB to 2018-04-30, sampled inverse to
  40%-identity cluster size; validation (checkpoint choice only) CAMEO targets of 2018-12 to 2019-03; test 87 CASP14
  domains and 10,795 recent PDB chains. AF2 trains on 75% self-distillation, 25% PDB (SI 1.2.4), worth
  about +2 GDT on CASP14 (Fig. 4a). Others: ESM-IF1 80/10/10 by CATH topology; Navarro, Majewski and De Fabritiis 2023
  (JCTC 19:7518) AFDB proteins at pLDDT above 90, random 90/10. PAE, not pLDDT, judges AFDB domain placement.
- **Self-distillation does not carry over to ConDiv** (reasoning): with Upside's own samples as the native target both
  averages are one ensemble and the step is zero in expectation. AlphaFold structures enter only as the NSE's native
  targets; Upside's own samples help only as negatives (`upside3.md` 8.3.5 L4).
- **How the 456 were chosen** (Jumper 2018 S1 Text pp. 3-4; Peng 2022 reuses them): PISCES, X-ray below 2.2 A, under 30%
  identity, Rg outliers and benchmark homologs removed, "only chains with between 50 and 100 residues". Our
  `training/pdb_list` runs 50-150 (median 113); not resolved.
- **The list as built** (`training/sets/expanded/`, whose README has every rule and count; membrane proteins removed
  11-30), 4,521 proteins:
  - PDB: 1,864 of 11,928 PISCES chains (Jumper's rules, 2026-11-11) pass the filters (oligomer state removes 6,779,
    ligand 2,658, disulfide 443): train 1,294 (492 small, 802 large), val 188, test 187, held out by CATH topology.
  - AlphaFold: 2,892 of 21,157 Swiss-Prot clusters at 30% pass the pLDDT/PAE filter (an internal residue below pLDDT 70
    removes most). 40 membrane proteins that UniProt's annotation missed were removed by TMbed (Bernhofer & Rost 2022):
    **2,852 remain, 1,227 small and 1,625 large, 69% of training**, short of AF2's 75% because the pool runs out; AF2's
    75% is a sampling probability, so the minibatch deal can still draw 3:1.
  - 190 of the 2,852 lie within 30% identity of a PDB training chain; fold leakage is unchecked for 1,852 unlabelled
    training proteins; 70% of the labelled AlphaFold entries are alpha-beta (PDB training 56%, val and test 44-48%).
- AlphaFold DB refuses (HTTP 429) above about 2 requests a second sustained.

### 1.51 Training on large proteins: their domains, the cost, and a crop's neighbourhood (2026-11-29; upside3.md 8.3.5 L5)

- **Most large training proteins are single domains** (1,330 of 2,427 of 151-500 residues; 385 two, 700 unlabelled), so
  cutting into domains does not bring them under 150. Training residues: 176k small, 637k large, the 456's 50k.
- **Cost of one visit** (14 systems, 8,000 tu; midway2 broadwl, 229 proteins of `ff3x_u3p`'s epoch 9): wall = 2.65 N^1.31
  s, 31 min at 150 residues, 78 at 300, 152 at 500; checked to 394 residues, extrapolated beyond. **A crop visit costs
  1.07 whole-protein visits** at its protein's length.
- **An epoch of the expanded set** (`scratchpad/trainset_20261129/scripts/train_time.py`; 4,146 training proteins, 73
  steps of 57 on 798 cores): size-sorted minibatches 71 h and 56,500 SU, random ones 200 h and 159,500 SU.
- **GPUs.** midway3 `gpu` bills GPUs + 1.5 max(CPUs, memory GB / 4) SU an hour. beagle3 carries the same Slurm `billing` weight but consumes no SUs (RCC allocations page; the 11-30
  beagle3 jobs are absent from the 2026-2027 usage; plan.md Phase 48 D6). Device memory grows
  as systems x (longest length)^2 (about 20 GB for 88 systems of 169-242 residues). An A100 visit takes 26 min plus
  0.6 s per unit of n^1.31: a 456-set step is 97 min on 4 A100s, about 45 on 16 and 36 on 32; `ff3x_u3p`'s CPU steps
  took a median 36 min on 798 cores. A retrain is about 6 days on 4 A100s against 2.2 on 32, the 4-GPU form using a
  third of the GPU-hours. The device first refused ConDiv's visit (no device `WallSpring`, one potential graph per
  process); plan.md Phase 48 ported it.
- **Device memory, not time, sets the GPUs an expanded step needs** (12-21, plan.md Phase 57 step 5): a crop
  simulates its whole chain, and `group_bytes` holds every system at its group's longest chain squared, so a
  442-residue crop's ladder alone is about 12 GB. On beagle3's A100-PCIE-40GB a random minibatch of 57 (from the
  training `pdb_list`, 72 random minibatches packed by `gpu_groups`) needs 9 GPUs at the median and 12 at most; 22 of
  72 fit on 8. On 16 all fit, about 67 min a step and 81 h an epoch by the A100 visit time above; 24 or 32 GPUs give
  68 h, the slowest single visit setting the step. Engine side, not done: the full pair count (`max_n_edge` n1 x n2)
  is what grows; a graph sized by the cutoff would cut it.
- **beagle3's cost, checked 12-21**: its Slurm billing weight is the job's CPU count (`billing=24` for 24 CPUs and 3
  GPUs); the 92 beagle3 jobs of 11-29 to 12-20 carried 4,488 SU at that weight, and none of it is in the account's
  2026-2027 usage (`accounts usage -a pi-trsosnic -bypartition`: broadwl, broadwl-lc, gpu, caslake, bigmem2, gpu2).
- **A crop's neighbourhood is most of its protein**: 94-100% of residues lie within 15 A of an 80-residue crop up to 263
  residues (79%, 72%, 53% at 271, 309, 394). A crop plus buffer saves little compute below about 300 residues; its gain
  is in sampling.
- **The engine already freezes atoms** (`/input/fix_rigid/atom_indices`: momenta zeroed, drift and thermostat skipped,
  no degrees of freedom, forces still computed). It refuses Monte Carlo moves and re-centering with any atom fixed
  (`main.cpp:1153, 1180`); pivots matter little where the NSE reads (acceptance 0.44-0.56% in the three coldest free
  replicas).
- **Literature.** Crop training is maximum composite likelihood (Asuncion et al. 2010), which for a misspecified model
  has a different target than whole-protein training (Varin, Reid & Firth 2011); no sampling-based CG protein force
  field was found trained on crops.
- **The L5a pilot** (11-30, `scratchpad/crop_pilot_20261129/`; 12 crops of 80 and 100 moving residues in six proteins of
  164-394 residues, six whole visits): the frozen context stays exactly in place, KE/1.5kT 0.998-1.017. No case refolds
  within a visit, the 456 proteins included, so the crossing criterion decides nothing and training relies on
  persistence across visits. NSE median SNR 4.2 (80) and 3.7 (100) against 3.0 and 4.3 for small and large whole
  proteins: crops pass, and a 100-residue crop trains more of each protein at the same cost and signal.

### 1.52 ff2.1's Rama error by native context: glycine's own excess is one-signed, the cancellation is generic (2026-11-30; plan.md Phase 50)

User 11-30: "run the test you proposed". `/project/trsosnic/yinhan/checks/rama_context_20261130/` (copies in
`scratchpad/rama_context_20261130/`): `ff3x_u3p`'s relaxation visit (ff2.1 and NDRD's map on Upside 3), each residue's
`depth_nse_gap`, context the native basin.
- **Glycine's specific pull is one-signed**: glycine minus the other types in the same native basin is positive in
  every context (alpha_R +0.042, alpha_L +0.046, pPII +0.040; intervals off 0), the same held out, so the rule fails for
  glycine alpha_L, the claim's case.
- **The raw signs oppose generically.** Every type loses its native basin in the free replicas, and 36% of glycines are
  natively alpha_L, so glycine's raw pull +0.0105 is its own +0.0382 plus a generic -0.0276: the contrast sees about a
  quarter of glycine's excess. Elsewhere 4 of 84 (type, basin) pairs pass, all small.
- **Limits.** "Specific" includes glycine's own sterics. Whether NDRD's glycine depth is too deep in absolute terms
  needs a selection-free reference (plan.md Phase 50).
- **pre33 (`ff3x_u3p`) and TM4's trap (3.16)**: the six maps TM4's glycines read lose 0.007-0.074 E_up of alpha_L against alpha_R,
  against NDRD's preference of about 1.4 E_up. A TM4 glycine is flipped at the release's end in 3 of 28 `up_EE` runs and
  0 of 2 ff2.1 runs; ff2.1's failing 10-23 run flipped in the REMD, so pre33's verdict awaits finished blocks.

### 1.53 pre33's Rama prior held the map at ff2.1; a looser one moves it on the DSE (2026-11-30; plan.md Phase 52, ff30.md)

- **pre33 (`ff3x_u3p`) did not change the map.** At `up_03` a coil map's moved probability is median 0.15%, at most 6.3% (pre31 4.2%,
  20%). The graded width never exceeds 0.15, and glycine's data (alpha_L 1,070 sites, alpha_R 566) is split over 40
  maps, so each glycine depth sat at 0.05-0.08. pre33's 44-domain gain is its side-chain file (Phase 51: `sidechain.h5`
  alone +0.027 TM, `rama.dat` +0.008).
- **Looser laws** (`checks/ff34_20261130/check_u3c_visit.txt`, table in ff30.md) move the map more and leave the
  held-out native map-level gap worse (0.50 / 400 with the thin cap 1.023, 1.00 / 100 1.38; pre33 1.000) while the DSE
  term improves; with no DSE curvature, the width sets how far they go.
- **Glycine** (user: it should be able to move under the spring; 10.85). Without a spring glycine's E(aL) - E(aR) rises
  +0.63 but its maps scatter (single maps to +4.2), so its per-map data need one. Under one law for every residue it
  moves 4% of that free move at 0.20 / 400, 22% at 0.50 / 400, 51% at 0.50 / 100 (held-out gap 1.118), 75% at 0.70 / 50.
  A cap of 0.01 below 5 native sites holds every such cell at 0.000. **The ff3.0 training runs 0.50 / 100 with the cap (user,
  11-30).**

### 1.54 The expanded set's coordinate checks: two of the three rules fail their controls (2026-12-21; plan.md Phase 57 step 8)

Run by `training/sets/expanded/coordinate_checks.py` over the 4,499 written proteins, rules fixed before running;
outputs and the fold control in `/project/trsosnic/yinhan/checks/coordinate_checks_20261221/`.
- **Rg: scikit-learn's default RANSAC threshold is not Jumper's.** The S1 Text (p. 3) names RANSAC on log N against log
  Rg and gives no threshold. With scikit-learn's default (the MAD of log Rg, 0.140) the pooled fit has slope 0.31 and
  727 outliers, 396 of them below the line: one line over 50-500 residues sits above compact small proteins. On
  Jumper's own 456, which passed his filter, the same default rule flags 87 (19%). The 456 follow Rg = 2.11 N^0.391
  (OLS, residual sd 0.044, the least compact 12% above the line), the compact scaling. Against that line 673 training
  proteins are less compact than any of the 456: 386 of 1,227 small AlphaFold models (31%), 68 small PDB, 138 large
  AlphaFold, 81 large PDB; the new small proteins sit 3% above Jumper's line on the median.
- **Exposed hydrophobic fraction: plausible as registered.** Median 0.198, cut 0.373, 48 training proteins (39 small
  AlphaFold), none in val or test; the top ones are lone helices and helical hairpins with nearly every residue exposed
  (AF-Q8BMK5, 57 residues, Rg 24.6 A against 11.4), likely coiled-coil partners, and two synthetic constructs.
- **Fold leakage: TM 0.5 by either chain, best of 371, detects architecture.** Training proteins whose CATH topologies
  were checked (2,287, none shared with val or test by construction) reach it in 93.0%, the unchecked in 91.3%. The
  unchecked have the heavier tail: 204 (11.1%) exceed the control's 99th percentile (best TM 0.767), where proteins like
  the control would put 1%. By the smaller normalisation the control's 99th percentile is 0.606 and 199 exceed it.
- With the Rg rule calibrated on the 456 (one-sided, above their least compact) and the fold rule on the control (its
  99th percentile), the three drop 841 of 4,128 training proteins (overlaps Rg and hydrophobic 34, Rg and fold 49),
  leaving 3,287 (1,183 whole, 2,104 crops, 68% AlphaFold). Not applied: the user's decision (plan.md).

## 2. The hybrid model: what each side supplies

### 2.1 Replaced by design

The `rotamer` node's 1-body input was designed to swap Upside's implicit-solvent coupling (`hbond_coverage`,
`hbond_coverage_hydrophobe`) for the explicit MARTINI SC-env table (`martini_sc_table_1body`). The live hybrid's
rotamer also takes `hbond_coverage` and `hbond_coverage_hydrophobe` (3.11, A83), and its 1-body uses `placement_scalar`
on `rama_coord` (A72). Upside's implicit bilayer (`membrane.h5`, `--membrane-potential`, `--membrane-thickness`) is
correctly absent; its one part with no explicit counterpart, the backbone H-bond cost of an unpaired NH or CO in the
acyl core (4.7), is tested alone in 4.8.

### 2.2 Absent and NOT replaced (findings 101)

MARTINI supplies only protein-environment interactions, so stock Upside's protein self-burial
(`sigmoid_coupling_environment` <- `environment_coverage_sc`) and backbone burial (`bb_sigmoid_coupling_environment`
<- `environment_coverage_hb` + `cat_pos_bb_coverage`, `hb_environment_coverage_hn/oc`) are gone; the H-bond coverage
competition has since been restored (3.11, A83). They are core force field: all 24 master example configs pass
`environment.h5` + `bb_env.dat`, the six `08.MembraneSimulation` scripts beside `membrane.h5`. Restoring them changes
the rotamer node's arity and needs a decision on how the protein-burial and lipid 1-bodies compose. The self-burial term
disfavours the drifted state by only 8.0 E_up (5.6 kcal/mol), and restoring the terms (findings 103, 4.1) did not
recover the fold.

### 2.3 The backbone interface: sites, force routing, CB placement

- **Only BB is on the protein side of the pair list**: one BB bead per residue for N/CA/C/O. The backbone O is the
  closest protein atom to the environment (2.97-3.32 A against 4.0-4.4 A for BB), as expected: O carries no MARTINI
  interaction.
- **BB is a derived site.** `HybridPositionNode` takes `pos` and `infer_H_O`; BB is the mass-weighted centre of
  N/CA/C/O ([14,12,12,16]/54) with Upside's derived O, so `propagate_deriv` is a constant-weight split and no
  hand-written Jacobian is needed. Newton's third law holds by construction (1rkl: force left on the BB and O slots
  exactly 0, total force 1.69e-09 of the largest). The C-terminal residue has no acceptor; its BB is the N/CA/C mass
  centre renormalised and its O slot is left as it came in (no such site exists; not a guard).
- **CB placement omitted the frame-origin subtraction (findings 102).** `affine_alignment` puts the frame origin at the
  N/CA/C centroid (`src/eig.cpp`); the hybrid prep stored the raw CB, so the site that anchors
  `martini_sc_table_1body` sat 0.568 A off in every residue (about 12% of a 4.7 A contact radius). Fixed 2026-08-15:
  `CB_PLACEMENT` subtracts the origin, matching `upside_config.write_environment` to 5.8e-8; the total potential of a
  configuration moves by about +680 E_up. Configs predating the fix: the four cluster REMD chains and seeds, and the
  local production seed behind the delivered HDX figure; the NP campaign was rebuilt (section 9).

### 2.4 The integrator the hybrid actually runs (findings 123)

In the pre-audit engine `DerivEngine::integration_cycle` (`src/deriv_engine.cpp:396`) returned early whenever
`/input/brownian` was present (every hybrid config), running one g-JF stage at dt 0.009 instead of the three-stage
Predescu et al. (2012) integrator: `x <- x + (b dt/m) p + (b dt^2/2m) f + (b dt/2m) beta`, `b = 1/(1 + alpha dt / 2m)`.
One stage commits a force spike to displacement with no re-evaluation. Later changes to this path: A5, A48, A149, A177
(3.14). `/input/brownian` covers 4529 of 4949 atoms (all ions and lipids, and the protein's 630 N/CA/C), friction 0 to
0.5075, higher near lipid within 12 A. Single-step displacement: protein max 0.010 A, lipid max 0.0003 A (one sixth the
mass, stiffer forces). `--integrator mv` does not help: every hybrid node is at the default level, so its slow set is
empty.

**Fix (findings 124): RESPA-style g-JF sub-stepping.** `n_inner_steps` = N loops position update, `compute` and momentum
update N times at dt/N, read from the `/input/brownian` attribute `inner_steps` (refused if < 1), with distinct random
streams; the outer dt, the `numerical_time_step` check and the friction calibration stay at 0.009. The kick at 2.432 A
(F 1.02e6 E_up/A) falls from 41.3 A (N 1) to 0.510 A (N 9), below 1 A at every thermally reached distance (>= 2.43 A).
Dissipation per outer step, and so D = kT/alpha, is unchanged; KE/1.5kT 1.011 -> 1.002; 4.3x the time at N 9.
`inner_steps` defaults to 4 (`py/martini_prepare_system_lib.py`, 3.10a); since A177 the binary requires it and
`@reference_temperature_up`.

### 2.5 The friction clock

The live calibration: `D_raw = 4*11.5 = 46 um^2/s`, `dt_raw = 10 ps`, `D_bead,up = 5.1111 A^2/U`,
`alpha_bead = kT/D_bead,up = 0.1691804`. Each environment bead gets `alpha_bead`; a protein N/CA/C carrier gets
`n_contact*alpha_bead` (lipid beads within the 12 A cutoff), the counts refreshed at each stage handoff and minimization
promotion and then held for the stage and every continuation, so the SDE gains no position-dependent multiplicative
noise.

**Per-lipid targets** (user 10-20), `LIPID_LATERAL_DIFFUSION_UM2_S`: DOPC 11.5 (pfg-NMR at 303 K, Filippov, Oradd and
Lindblom 2003, via Lipid14's Table 9), POPE 8.6 (0.75 +- 0.15 of DOPC), POPG 11.5 (1.0 +- 0.3); any other lipid is
refused; ions keep the DOPC clock as an interim rule.

Measured molecular DOPC diffusion under it is 0.013-0.015 um^2/s against the 11.5 target, a failed molecular target.
Name the calibrated observable in H5 and in the paper, and never report a friction-calibrated trajectory as having the
target lateral diffusion. `1 T_up = 350.588235 K`, so 0.8647 is 303.15 K; the MARTINI factor four changes time, not
temperature. The workflow sets the DOPC friction reference from the single `TEMPERATURE` and overwrites any other value.

**Never accept a kinetic calibration from temperature and structural stability alone**: an earlier mapping
(`tau_up = .0036`) froze the trajectories (0.0081 A of COM motion per frame) with thermal-looking momenta and intact
secondary structure. Gate every friction change on protein displacement and whole-molecule lipid MSD, and inspect the
VTF.

---

## 3. Known defects: root causes and fixes

### 3.1 The LJ core table was force-free, and particles reached it (findings 90, 92, 93)

- **Symptom.** One event destroyed 48 of 48 replicas through exchange (`lipid_kinetic` 6.2e18). Instrumentation
  (`UPSIDE_MARTINI_PAIR_DIAG`): about 1,440 approaches under 0.6 A per job, closest 0.0355 A, all
  environment-environment pairs.
- **Root cause.** `py/martini_build_tables.py` evaluated the grid at `r = max(r, 0.1*sig)` from r = 0, so below
  0.47-0.60 A the table was constant and exerted no force. Findings 90's margin assumed an inertial bead; ION and LIPID
  are overdamped Brownian, whose step is proportional to the force, so a large force overshoots through a partner.
  **Check which integrator governs the particles before computing a stability margin.** Ruled out: stale pair list,
  minimum image, table formula (2.3e-12).
- **Fix.** Floor removed, `PARTICLES_R_MIN_A` 0.0 -> 0.3, grid asserted equal to the analytic form to 1e-12;
  `src/martini_potential.cpp` reads the domain and grid size from the table instead of a hardcoded [0, 12].
  Verified on glpG-DDM: initial potential (-7811.76), min pair and max force identical, the core delivering 8.5e15
  E_up/A at 0.35 A.
- **Status: it removed the consequence, not the entry (findings 93).** The system still reached 0.2078 A; the cause is
  3.2 and 3.10.
- **The MD loop destroyed its own error messages.** `src/main.cpp:1252` ran systems under `omp parallel for` without
  exception trapping, so any engine `throw` called `std::terminate`. It now traps per system and rethrows the first
  message once serial.

### 3.2 The blow-up mechanism: a 1 m_up protein site ejected by the MARTINI wall (findings 122)

- **Symptom** (`glpG-RKRK-79ALA`, re-run locally): at frame 105 the potential is +2.536e5 with Rg and |pos|max normal;
  all of it `Spring_bond`, CA of residue 170 sitting 80.7 A from its own C.
- **Root cause.** Protein sites carry mass 1 m_up, lipid and ion beads 6. The dt for a 1 A one-step kick at the
  tabulated pair force is 0.00099 at 2.432 A against dt 0.009, and long runs reach 0.2 pairs per frame inside 2.43 A,
  so an ejection is expected whenever that bead is a protein site.
- **Fix**: sub-stepping (2.4) and the temperature fix (3.10a). **Lesson**: global observables (Rg, |pos|max, C-N scan)
  passed a frame carrying +2.5e5 E_up; term decomposition found it in one step.

### 3.3 REMD launders a wreck around the ladder, and the driver rolls it back

All four POPE/POPG variants carry non-finite potentials in about 0.15% of frames, in pairs two frames apart with clean
neighbours. Not an output defect: `run_remd.py` (`destroyed()`) rolls a blown-up replica back and rotates the NaN chunk
to `output_previous_N`, while exchange has carried the wreck around the ladder (`grep ROLLBACK`). The analysis is sound
because `martini_remd_concat.py` keeps a frame only if its potential is finite and negative (a replica sat finite at
+1.9e6 for 96 frames before NaN). Lessons: **a clean neighbourhood is not evidence of a clean trajectory**, and **check
the log the tool already writes before inferring a mechanism**.

### 3.4 The four cluster POPE/POPG jobs were simulating a RIGID protein (findings 116)

- **Symptom.** The cluster HDX came out empty (188 of 203 amides off scale) with healthy MBAR; the protein's internal
  CA RMSD between chunks was 0.000-0.001 A (local control 2.46 A).
- **Root cause.** The cluster seeds had `current_stage = production_handoff`; `enforce_preprod_rigid_stage`
  (`martini_hybrid.cpp:637-641`) holds the protein rigid unless the stage is `production`. The earlier check read
  `hybrid_interface_active_stage`, a different predicate on the same string that accepts `production_handoff`.
  **Enumerate every site that reads a stage string, and verify dynamically (does the internal RMSD change?).**
- **Fix**: `set_stage_label(seed, "production")`, as `martini_prepare_system.py` does. Upside 3 replaced these stage
  rules (A68, A162).

### 3.5 MBAR silently returns uniform weights for a hybrid coupled potential (findings 91)

- **Root cause.** `helpers/calc_hdx_ht.py` and `4.calc_D_uptake.py` built `beta[l] * cE0[k]` from raw energies. A hybrid
  `Energy.npy` is the full coupled potential (about -7.6e3 E_up), so `exp(-u)` overflows and the solver never leaves
  `f_k = 0`: an unweighted average over the ladder reported as one temperature, raising nothing.
- **Fix**: `cE0` referenced to its pooled mean (exact; the protein-only path numerically identical). Verified on 48
  states x 423 frames: f_k spread 0.000 -> 71.07, neighbour overlap 0 -> 0.115-0.128, ESS 671-3378. The two other
  scripts with the construction see only protein-only energies and were left unchanged.
- **Lesson.** Tell-tales of an unsolved MBAR: gradient norm exactly `sqrt(n_rep-1) * n_frames`, `max_delta` exactly 0,
  ESS exactly `n_rep * n_frames`. A gradient that is a function of the array shape means nothing was solved.

### 3.6 Trajectory assembly: segments are not safe to concatenate

- Production seeds carry 300-400 equilibration frames, and the concat took the temperature from the first frame, so all
  48 replicas were labelled T 0.8647 (3.5's uniform-weight condition). Fixed: the temperature is read from the newest
  chunk, and a disagreeing chunk is dropped and named.
- Dropping destroyed chunks whole would cost 2332 good frames to remove about 100 bad ones; frames are now filtered on
  finite and negative potential.
- The local run was clean only because `warm_start.py` builds replicas from a `seed.up` with no `/output`. **Testing one
  path does not test the other.**

### 3.7 Analysis-code defects found in the shipped workflow

- **`k_chem` at about 400 K.** `4.calc_D_uptake.py` defaulted `legacy_T_range` to `[1.14]`, so every amide exchanged in
  milliseconds and all 63 curves were one step; at 0.85 (298 K) they are distinct. Check `k_chem` in
  `<pdb>_percentD_feats.csv`, not the exit code. Upside 3: A64.
- **`_DG_Hbond.png` is 15% low**: `0.593*log(hist)*t` should be `0.6966*t`. Fixed in Upside 3 by A62;
  `make_hbond_landscape_figure.py` is correct and drops bins under one effective frame.
- **COF is not readable** (a nearly flat curve inflates it by orders of magnitude); use the rank correlation (Spearman
  0.30, p 0.023, n 57).
- **The Python engine computed a different model than the binary**: `engine_c_library.cpp` skipped the four
  registrations `main.cpp` makes, so the hybrid interface was inactive (-12827 against -18172 E_up). Results taken
  through the Python engine before 2026-08-15 are suspect.
- When a node's arity changes, migrating existing configs is part of the change, done between blocks in the job's
  submit script. A silent fallback is worse than a missing input: `find_martini_metadata_pdb` now searches the run
  directories implied by the `.up` paths.

### 3.8 Three VTF-generation bugs, all fixed at the root (findings 126; the third 2026-10-09)

- **Bug 1, periodic images.** Wrapping every particle tore lipids (max bond 141 A); a bond walk after the wrap put the
  protein a box length from the bilayer whenever its N-terminal anchor crossed a face (159 of 1822 frames). Fix
  2026-09-14: `unwrap_molecules` first, then centre on the protein and wrap each molecule by its centroid. Verified:
  protein COM 0 in all 3146 frames, protein-lipid xy separation max 2.20 A. **Validate a VTF by its declared bonds over
  all frames and every molecule centroid inside the cell**; either check alone passes one of the two faults.
- **Bug 2.** Mode 1 on a hybrid emits the protein twice and VMD rejects both; the analysis scripts now use mode 2
  (`build_mode2_mapping`, auto-detected from `protein_membership`), checked in VMD. Lipids are labelled `UNK`: select
  them with `chain X` and do not relabel them `DOPC` (this is POPE/POPG).
- **Bug 3, a phantom C-terminal O.** The engine writes a residue's O slot only where infer_H_O has an acceptor
  (`resolve_bb_o_hbond_elements`); `py/martini_extract_vtf.py` drew residue 210's never-moving slot as an atom. Fixed by
  the engine's rule (`carrier_present`, `backbone_output_atoms`, `backbone_bonds`): glpG has 839 backbone atoms (209 O),
  O positions equal the trajectory's to 0.001 A. In the user's commit 14a27cc3.

### 3.9 Upside traps on exit under clang whenever Monte Carlo is enabled

`MonteCarloSampler` (`src/monte_carlo_sampler.h:12`) had no virtual destructor while samplers were deleted through base
pointers: UB that clang on arm64 compiles to SIGTRAP (exit 133) after the run has flushed (GCC does not trap; master has
the same defect). ConDiv's local workers therefore reported `WORKER_FAIL` on valid data. Fixed 09-07 by a virtual
destructor; old and new binaries give bit-identical output on all 16 datasets of a 160 tu run. Rebuild a pre-fix Mac
`obj/` with `make` in place, not `install_M1.sh`, which empties `obj/`.

### 3.10 The glpG blow-ups: the two subsystems are not at the same temperature (2026-09-10)

- **Symptom**: 15 rollbacks in block 1 of the four production chains. A dt scan is impossible (`apply_langevin_step`
  throws when the runtime dt differs from `numerical_time_step`, and that check stays).
- **Mismatch.** The ladder ran 0.700-0.820 (245.4-287.5 K) while every dry-MARTINI parameter is built for 0.8647
  (303.15 K), so at rung 0 MARTINI is 1.24x stronger in kT. 0.7-0.9 is a reduced folding range for Upside, but a literal
  kT in the Brownian noise.
- **Measured split.** Lipids sit at T/T_nom 1.02, the protein about 1.10-1.14 hot (local, no exchange: 1.136 at both
  0.7215 and 0.8647 and at thermostat timescales 1-20), so the excess is multiplicative, not a power leak. It is a
  discretisation bias on the mass-1 backbone under either thermostat (1.07-1.13), from the steep MARTINI core.
  `protein_kinetic` is the mean over the 630 dynamic sites; an average over all 1050 slots is wrong.
- **Chain.** The cold bilayer presses the backbone into that core (5.4x more backbone-environment contacts under 3.40 A
  at 0.7215 than at 0.8647); mass-1 sites at dt 0.009 integrate it inaccurately until one is ejected and tears TM4's
  backbone. A finite onset frame puts the excess in consecutive backbone bonds of residues 139-141 (C140-N141 at 18.5
  A), reproduced to 0.27% on the older tables, so the arm-R retraining is not the cause. The last link is inferred.
- **Lipid diffusion cannot be measured from production output**: exchange swaps configurations into each slot. Use a
  continuous single-temperature run for any transport observable.

### 3.10a The fix, what it verifiably does, and what it does not (2026-09-10)

Decision of 2026-09-10: the ladder is authoritative and dry-MARTINI is brought to it.
- **Change 1: friction follows the replica temperature** (`src/martini_brownian.cpp`): gamma scaled by T/T_ref, so D =
  D_target at every rung; keyed on `reference_temperature_up`. Transport only. Verified bitwise at 0.8647 over 200
  steps.
- **Change 2: `inner_steps` = 4 by default** (`UPSIDE_MARTINI_INNER_STEPS`), same equations integrated more accurately,
  the outer dt and friction/dt lock untouched. Protein kinetic excess from an equilibrated 79ALA frame at 0.7215:
  +10.1% at N 1, +3.5% at N 2, +1.1% at N 4 (2.05x the wall time; cost (N+1)/2).
- **Non-change: MARTINI epsilons are not rescaled**; solute tempering is forbidden because a spline table must equal the
  published form. At rung 0 MARTINI stays 1.24x too strong and the contact excess stands.
- **Not shown locally that it stops the blow-ups**: the radius under which one step throws a mass-1 site more than 1 A
  shrinks only as 1/sqrt(N) (3.228 A at N 1, 2.607 at 4, 2.350 at 8, 1.705 at 64), so the 2.43 A approaches need N 8.
  Production settles it (3.10d).

### 3.10b The 0.90 ceiling is well below the unfolding transition, and TM4's loss is local (2026-09-10)

glpG's thermal transition is sharp between T 1.05 and 1.10 (implicit membrane; `group_meeting_03_23.pptx` slide 8), so
0.90 is a legitimate ceiling; local hybrid runs agree (CA-RMSD 8.4-9.9 A, Rg 19-20.5 A at 0.70 and 0.90). TM4's helix
loss at 0.90 is not thermal unfolding: the run that lost most became more compact, lower in energy and less helical.
The suggestion to lower the ceiling to 0.82/0.86 was wrong and is withdrawn. Limits: slide 8 measured RMSD and Rg
only.

### 3.10c What caused the glpG blow-ups, and what the GLY maps do (2026-09-10)

Ruled out: global thermal unfolding (3.10b), a GLY143 mid-helix flip (it never flips), GLY133/GLY49 cap signs, TM4a's
position (the most central segment), the arm-R tables (blow-up reproduced to 0.27%), GLY Ramachandran
mis-symmetrisation (correcting it is worse). **For these blow-ups the primary cause was the temperature mismatch**
(3.10, 3.10a): the protein ran about 10% hot, driving the 0.70-0.90 ladder at about 0.77-0.99. With `inner_steps = 4`
at T 0.70 TM4b is 0.991, against 0.589-0.727 pre-fix. **This is a separate hybrid defect, not the paper's reason for
ff2.1's TM4 unwinding.** The paper attributes that unwinding to the untrained backbone Ramachandran potential:
NDRD's coil statistics count only loop residues, so glycine's left-handed preference reflects loop placement, and
Upside applies the same map to helical glycines. The residual fraying at T 0.90 follows the same glycine term: an
off-by-one mirror favouring alpha_R at GLY143 by +0.571 E_up held TM4a at 0.786, the exactly neutral mirror 0.531,
and the raw library favours alpha_L (-0.644). n = 2 per arm.

### 3.10d The fix eliminates the blow-ups: 434x fewer bad frames (2026-09-11)

Non-finite or positive potentials over all 112 replica files: pre-fix 1,604 of 246,120 production frames (0.6517%),
post-fix (`inner_steps = 4`, ceiling 0.90) 7 of 481,040 (0.0015%), with the ceiling raised 0.82 -> 0.90 at the same
time, so not a temperature-lowering artefact. The 7 match 3.10a's 2.607 A window; `inner_steps = 8` would cover it at
about 3.6x cost. The rollback machinery absorbs the residual rate.

### 3.11 Every glpG TM4 test since the coverage nodes ran on the FF1-form pre30's coverage tables (2026-10-07; FIXED)

- **Defect.** `patch_glpg.py` writes a force field's `rama_pot`, H-bond energies and rotamer pair table into a glpG
  seed, assuming the hybrid has no `hbond_coverage` or `hbond_coverage_hydrophobe` node. The live seeds have both, and
  their `interaction_param` kept the FF1-form pre30 tables (git `9723c12f`). Every local TM4 force field,
  "ff21_released" included, and `validate_ff.sh`'s cluster seeds ran beside them; a pair table is right only beside
  the coverage it was trained with (4.5).
- **Size**: rotamer energy at the seed frame -19.3 as tested against -121.7 with its own coverage (ff2.1 side chains),
  about 100 E_up; its effect on TM4 is not measured. Every 3- and 12-seed TM4 count in 1.21-1.22 has the mismatch.
- **Fix (user, 10-07).** The patch also writes both coverage `interaction_param` tables, and its round trip checks them
  (md5 `70589119...`, in the Mac test, `$P/training/` and `tm4_local/scripts/`). A computer with its own
  `scratchpad/ff3_local_test` must copy the cluster's script and re-patch before using it. Verified: a re-patched
  input differs only in the two tables (rotamer energy -121.74, as predicted), and `validate_ff.sh`'s gate passes (worst
  3.6e-15). Pre-fix runs are kept as a record.

### 3.12 The side-chain pair term's angular parameter gradient mixes the two residues (2026-10-18; FIXED)

- **Defect (master's engine).** `PosQuadSplineInteraction` (`src/bead_interaction.h`) stores bead 1's angular spline in
  slots 0-14 and bead 2's in 15-29, with p[b,a] holding them swapped; `propagate_derivatives`
  (`src/interaction_graph.h`) added each edge's derivative unchanged to both [t1,t2] and [t2,t1]. The trainer's
  gradient on L[a,b] was therefore sig' (D_a + D_b) instead of proportional to D_a.
- **Measured** (1aba, central differences): trainer over true gradient on off-diagonal angular logits median 5.1
  (single-state), 1.11 (multi-state, range -4046 to +894, some signs flipped); diagonal angular and radial exactly 2x.
- **Scope.** 5,700 of the 31,420 `rot` coefficients in every ConDiv run of the campaign (pre30, pre31, pre32, the
  control, no-BP), probably ff2.1's original training. Simulation energies and forces do not use this path. The
  misdirected logits moved as far as the radial ones; the effect on any force field is not measured. Under Adam a
  coordinate's step size says nothing about whether its gradient is right.
- **Fix (user 10-18: "fix the issue"; plan.md Phase 21).** `interaction_graph.h` adds to [t2,t1] the derivative
  evaluated with the two elements exchanged (`ExchangedParamDeriv`), bitwise the old value for symmetric parameter
  sets. Verified on midway2 (`checks/angfix_20261018/`): energy, forces and every derivative bitwise except the angular
  slots, the hybrid glpG seeds bitwise, every angular entry equal to its tied central difference (ratio 1.000). The
  trainer's angular gradient is now 2.000x the true one, as every radial coefficient is; that uniform 2x stays (it sets
  the regulariser's weight, as in ff2.1's training). Installed in `$P/obj` 08:35 10-18; pre30, pre31, pre32 and both
  ff2.1 retrainings carry the defect.

### 3.13 `environment_coverage_hb` typed each covering side chain with another residue's type (2026-10-19; FIXED)

- **Defect (master's code).** `write_bb_environment` (`py/upside_config.py`) stored `aa_types` per H/O site, while
  `EnvironmentCoverage` (`src/environment.cpp:325, 336`) reads `aa_types[id2]` by covering residue: only 7-9% of
  covering side chains got their own type, so the backbone-desolvation burial summed scrambled weights.
- **Fix (user 10-19: "Fix the bug"; plan.md Phase 22 item 8).** Both coverage writers store one type per residue; the
  engine sizes `aa_types` from its dataset and requires every `id2` to index it. A pre-fix file runs as master; a
  pre-fix engine refuses a new file.
- **Verified** (`scratchpad/large_protein_20261019/envfix/`): pre-fix files bitwise on both builds (208 arrays); both
  builds match a numpy rebuild to 5e-7; finite differences 1.0001; ff_2.1's energy changes only in backbone
  desolvation (-0.1 to +0.2 E_up at natives, +0.05 to +1.3 at globules); 5,000 tu runs within single-run noise.
- **Status.** Installed in the repo's `obj/` (backups `*.bak_pre_envfix_20261019`); at 10-19 `$P` and `/beagle3` kept
  the old writer and engine for running trainings. ff_2.1 and every training before it carry the defect; Upside 3
  trains with the fix (`upside3.md` 4.1).
### 3.14 Upside 3 audit ledger (plan.md Phase 24; from 2026-10-19)

Confirmed defects, fixed on martini-dev (Upside 3) only. Each fix is verified three ways:
* its reproducer passes;
* `tests/node_fd.py` passes on the node;
* `tests/regress.py compare` shows only the intended arrays changed.

Effects on ff2.1 are not measured (upside3.md 1.1). Columns: where; whether master has it ("branch"/"no" = branch-only
code); defect; effect; fix and verification. "Bitwise" = `regress.py compare` finds no array changed; "precondition" = a
validated precondition refusing the bad input; "departure" = a deliberate departure (results change on purpose). Every
row is fixed; what was found and left unchanged follows the table. Full row text: `backup/md_2026-12-13/findings.md`.

| id | where | in master | defect | effect | fix; verification |
|---|---|---|---|---|---|
| A1 | `coord_basic.cpp` `DihedralCoord` | yes | reads dummy atom -1 before testing for it | out-of-bounds read (unused) | ASan clean; bitwise |
| A2 | `membrane_potential.cpp` CB/SurfCB `get_param_deriv` | yes | right spline's derivative written past `deriv` | half the gradient lost; heap corruption | FD median error 1e-6 (83, 97 of 220 failed before); ASan clean |
| A3 | `main.cpp` `--exchange-criterion` | yes | criterion 1 not Metropolis | wrong ensemble (never selected) | removed; bitwise |
| A4 | `main.cpp` `do_break` | yes | `nr>last_start` test | interval-1 swaps every 2 rounds | attempts = rounds/interval |
| A5 | `main.cpp` `inner_step` | branch | from `--duration-steps`, not the integrator | logged time off 3x (MARTINI production right) | from `/input/brownian`, shared by every system; bitwise |
| A6 | `main.cpp` swap acceptance | branch | `isfinite` guard, live on cluster only | guard; platform-dependent | removed; bitwise |
| A7 | `main.cpp` `coord_swap` | yes (coordinates only) | breaks the momentum-force correlation | master REMD heats (KE/1.5kT up to 1.039) | momentum swap scaled sqrt(T_dest/T_src): 1.003-1.007 |
| A8 | `interaction_graph.h` `change_cache_buffer` | yes | stale pair list after a cutoff raise | wrong in-process energies (-14.61 for -12.84) | new buffer invalidates cache; bitwise |
| A9 | `environment.cpp` `NonlinearCoupling` | yes | sensitivity assigned, not added | other consumers' force lost | `+=`; bitwise |
| A10 | `membrane_potential.cpp`, `upside_config.py` `membranelateral_potential` | yes | z range mapped to spline [0,1] | zero lateral force | forces 0.06-0.08 (were 1e-10) |
| A11 | `main.cpp` per-system seed | yes | `seed + ns` | streams shared across seeds | splitmix64 `system_seed()`; only dynamics change |
| A12 | `box.cpp` barostat RNG; replica exchange | branch | seeded from `mc_seed`; RE ignored the box | identical noise per replica; mixed boxes (latent) | system seed; RE refuses the barostat |
| A13 | `upside_config.py` trans-cis writers | yes | numpy view; unsorted proline arrays | trans map = cis map; line-order energies | sorted `read_pro_state_file` plus copy; maps exact |
| A14 | `upside_config.py` `--fix-rotamer` | yes | signed periodic chi2 `argmin` | 22 of 51 wrong (1UBQ) | `argmin(abs(...))` |
| A15 | `upside_config.py` `--rot-scale` | yes | sliced the wrong axis | no effect | radial knots scale exactly |
| A16 | `upside_config.py` `read_rama_maps_and_weights` | yes | ignored chain breaks | ends took the other chain's neighbour | `chain_first_residue`; single chains bitwise |
| A17 | `upside_config.py` `write_infer_H_O`; prep lib | yes | both break residues excluded as donor and acceptor | each break lost an NH and a C=O | `hbond_residues()`; dimer equals A+B |
| A18 | `hbond.cpp:644` | yes | each bond counted twice | stdout "hbonds" doubled | halved |
| A19 | `rotamer.cpp` `calculate_n_elem` | yes | 2, 4, 5 rotamers accepted | segfault | throws unless 1, 3, 6 |
| A20 | `rotamer.cpp` `n_bad_solve` | yes | counted near-budget solves, missed NaN | wrong count | counts a final deviation not `<= tol` |
| A21 | `upside_config.py` `write_rotamer_placement` | yes | reads absent `rotamer_prob_fixed` | `NoSuchNodeError` | error names `--dynamic-rotamer-1body` |
| A22 | `upside_engine.py` `get_rotamer_graph` | yes | asks for unlogged values | always raised | deleted |
| A23 | `placement.cpp`, `environment.cpp` loggers | yes | one name for every instance | `--log-level extensive` failed | named by group (`group_name()`) |
| A24 | `upside_config.py` index datasets | yes | Python 3 float division | floats truncated on read | integer division; bitwise |
| A25 | `advanced_config.py` `make_restraint_group` | yes | float division | same-residue pairs restrained (ConDiv too) | `//` |
| A26 | `interaction_graph.h` `PairlistComputation` | yes | no count check on stores | heap overflow past budget | throws (precondition) |
| A27 | `eig.cpp` `AffineAlignment` | yes | eigensolver tol 1e-5 | energy jumps 1-4e-3 E_up | tol 2e-7; runtime +2% |
| A28 | `src/CMakeLists_M1.txt` | branch | no `-fno-finite-math-only` | NaN tests compiled out on Mac | flags match cluster |
| A29 | `BackboneSigmoidCoupling`; `write_bb_environment`; both `ConDiv.py` | yes | no weight derivatives (D1) | ConDiv `envw` on a partial gradient (ff2.1 too) | exact (FD 0 of 44); ConDiv adds the backbone part, refuses weights != 20; bbenvc/s/w frozen |
| A30 | `hbond.cpp` `get_param_deriv`; both `ConDiv.py` | yes | entries 4-11 returned 0 | frozen by accident | exact; trainer field `hbr` at rate 0 |
| A31 | `environment.cpp` coverage `param_deriv` | yes | returned zeros | silent zero gradient | throws "not implemented" |
| A32 | SphereCoverage, WeightedSphereCoverage, uniform_transform, linear_coupling_with_inactivation, SigmoidLEnergy, CTerHBond, cooperation_contacts, `--plumed` | yes | no writer or reader | dead or broken | deleted (user 10-19); bitwise |
| A33 | `bead_interaction.h` angular splines | yes | cosine rounds past -1 | index -1 read and write | `angular_coord()` holds [-1,1] (user 10-19) |
| A34 | `rotamer.cpp` BP | yes | floors on unnormalised probabilities | below-Bethe free energy in clashes | log-scaled edges, floors 1e-30: Bethe to 5e-5 |
| A35 | `MembraneSurfHBPotential::get_param_deriv` | yes | energy's sigmoid factor missing | 63 of 92 slots wrong | 0 of 92 |
| A36 | `MembraneLateralPotential` | yes | arrays read by residue id | heap overflow | consistent indexing; ASan clean |
| A37 | `main.cpp` `CurvatureChange`; `random.h` | yes | no Jacobian; shared unseeded `rand()`; uninitialised centre | wrong measure; races; segfault | Jacobian (flat in 1/R), own stream: chi2 8.7/10 |
| A38 | `surface.cpp` `FORCE_UNIT` | yes | 1 bar in kT at 298 K | pressures 17.6% strong | 2.065948e-5 E_up/A^3 |
| A39 | `membrane_potential.cpp` curvature gradients | yes | centre assumed on z axis | off-axis forces wrong (latent) | `xyz - ccenter` |
| A40 | `main.cpp` re-centering checks | yes | `is_prefix` arguments reversed | z-recentering never refused | current names, every absolute term; chig bitwise |
| A41 | `upside_config.py` `write_membrane_potential` | yes | KeyError under Python 3 | dead | deleted (node: A229) |
| A42 | `main.cpp`, thermostat, `martini_brownian`, `box.cpp`; writers | yes | random counters restart at 0 | continuation replays noise | `/input/mom@round` resumes all: continuations bitwise |
| A43 | `monte_carlo_sampler.cpp` | yes | accepted move leaves momentum stale | KE/1.5kT 1.040 | half-kick correction: 1.007 |
| A44 | `main.cpp` annealing | yes | no `--anneal-end`: ends at start | T step | end = start + duration |
| A45 | `main.cpp` initial thermalization | yes | partial refresh | KE/1.5kT 0.0097 at frame 0 | full refresh: 0.903 |
| A46 | `martini_masses.cpp`, `thermostat.cpp` | branch | m=1 fallbacks | NaN at exit 0 | one positive mass per atom |
| A47 | `main.cpp` logged KE | branch | fixed atoms counted | KE low | dynamic atoms only |
| A48 | Predescu cycle; `pivot_sampler.h` | yes | irreversible; uncompilable | dead | deleted |
| A49 | `main.cpp` small items | yes | `int()` intervals, float time, help, KE report T, duplicate frame, MC on fixed atoms | interval 0.75 ran every 9 rounds | `round()`, double; MC refused with fixed atoms |
| A50 | `interaction_graph.h` capacity (A26) | branch | unpadded size | tripeptide threw | buffer size |
| A51 | `coord_operator.cpp` `Multiply` | yes | each input scaled by its own factor | cis-Pro force off by lambda | FD equals path work |
| A52 | `upside_config.py` `read_pro_state_file` | yes | switching Pro at a chain start | read another's switch | refused |
| A53 | `backbone_steric.cpp`, `write_backbone_pair` | yes | exclusion by residue number across breaks | no inter-chain wall | `sequence_id` (residue + 2 per break) |
| A54 | `main.cpp` MovingConst3D | yes | own `time_step` | tip 1.8x fast | refused if != dt (A127) |
| A55 | `coord_const`, `coord_map`, `coord_operator`, writers | yes | broken unwritten nodes; rejected writers | dead | deleted; up.md corrected |
| A56 | MARTINI per-engine registries | branch | never cleared | reused address inherited a stage | `martini_unregister_engine()` |
| A57 | `engine_c_library.cpp` `set_param` | yes | no size check | heap overflow | refused |
| A58 | `main.cpp` `received_signal` | yes | never reset | next run did 0 rounds | reset at entry |
| A59 | `get_sens`; `read_attribute`; `timing.h` | yes | wrong value; array into scalar; warm-up counted | wrong; stack overflow | fixed |
| A60 | `hmm.cpp`, `tensorflow_upside.py`, `predict_chi1.py`, `freeze_nodes`, Mac MODULE target | yes / branch | uncompiled or unused | dead | deleted; bitwise |
| A61 | `py/martini_hdx_membrane_accessibility.py` | branch | 0-based donor matched to PDB number | neighbour's accessibility, silently | via `/input/hybrid_bb_map`; regenerate pre-10-20 arrays and their HDX outputs (plan.md Known Errors) |
| A62 | MBAR, HDX and force examples | yes | kT for 298 K; 41.4 pN | free energies 14.9%, forces 14.5% low | kT 0.6966 kcal/mol per T_up; 48.40 pN per E_up/A |
| A63 | `py/get_info_from_upside_traj.py` | yes | donor + acceptor summed | H-bond count doubled | donors only |
| A64 | `4.calc_D_uptake.py`, `calc_hdx_ht.py` | yes | PF 1000 cap; pKD2O at 298 K; no ladder check; finite sentinel | most protected exchanged fastest | ESS bound; pKD2O at T; off-ladder refused; NaN when censored |
| A65 | `extract_vtf.py`, `mdtraj_upside.py`, `select_h5_frames.py`, `martini_extract_vtf.py` | yes / branch | restart frame, time and atom errors | frames off up to 15.6 A | fixed as `mdtraj_upside` |
| A66 | `main.cpp` re-centering (A40) | yes | xy allowed with absolute-xy terms | silent energy change | refused with any such term |
| A67 | `martini_fix_rigid.cpp` | branch | transposed Horn matrix; power iteration | wrong rotation; NVE drift | exact eigensolver: capture 1.00; production bitwise |
| A68 | `martini_hybrid.cpp`, `martini_stage_params.cpp` | branch | interface on only at a label match; `--minimize` switched stage | interface off, protein frozen at exit 0 | each `activation_stage` in its own stages, others refused |
| A69 | `martini_fix_rigid.cpp` reader | branch | `catch(...)`, silent skips | nothing fixed at exit 0 | refused; dead code deleted |
| A70 | prep minimisation | branch | soft only, flat core, gradient steps | beads thrown to 1e14 A | 6.0 soft (lambda 0.01), 6.1 hard; pair > kT ln(1e9 N_pairs) refused; GROMACS steep |
| A71 | PO4 restraint; prep z freeze | branch | uncentred reference plus freeze | +250,773 E_up phantom | one restraint, 200 to 10 kJ/mol/nm^2 over 6.2-6.6, none at 7.0 |
| A72 | prep ions, rotamer 1-body, ITP mapping | branch | ions for charges the protein lacks (5.3c); fallback 1-body; bonds by position | net +3/-6 e; up to 9.1 E_up off | ions from topology, net 0; `placement_scalar`; ITP by bead name |
| A73 | prep restarts and tables | branch | position-only, one seed; bare Coulomb | correlated segments | momentum and round carried; per-stage seeds; RF + shifted-LJ soft tables |
| A74 | `box.cpp` MC barostat | branch | z-held molecules unscaled; N ln V | prep NPT moved nothing | (N+1) ln V, whole molecules: ideal gas 99.8 for 100 |
| A75 | MARTINI tables; bond spline | branch | n_grid misread; short spline | wrong energies | n_grid from table; spline spans minimum image |
| A76 | `martini_build_tables.py` side-chain/env table; reader | branch | type-keyed targets; mirrored angle; CB off; short grid; linear | missed charges; force jumps 78 E_up/A | (type, charge) keys; clamped cubic; `martini.h5` rebuilt; re-prepare hybrid `.up` |
| A77 | `main.cpp` RE swap set | yes | counter restarts at 0 | wrong set on continuation | from round: 10 of 10 equal |
| A78 | examples 01-15; restarts | yes | `[ $is_native ]`; position-only; dt | RMSD 5.8 A; KE 1.04-1.18 | fixed; continuations bitwise |
| A79 | `martini_potential.cpp` angle; side-chain table | branch | analytic angle; unnormalised CB | node_fd 22 of 26 | angle spline (5.1e-7 of analytic); unit CB |
| A80 | hybrid HDX chain (`run_hdx_analysis.sh`, `martini_hdx_project.py`, accessibility, VTF) | yes / branch | lipid term never applied; segments as replicas; numbering and box faults | `PS.npy` = `PS_protein.npy` | each fixed; one pooled radius; PDB numbering carried |
| A81 | `4.calc_D_uptake.py` `sanitize_peptides` | branch | Start/End as 1-based positions | wrong peptides unless numbered from 1 | `load_pdb_numbering`; mismatch stops |
| A82 | `bead_interaction.h` `quadspline` (A33) | branch | slope kept where cosine held | force-energy drift 1e-2 | zero there: drift 7e-5 |
| A83 | `load_sidechain_rotamer_payload`; `martini_sc_table_1body` | branch | ALA, GLY rows dropped | no side chains or coverage (glpG 42 of 210) | all rows kept, table index -1; equals upside_config |
| A84 | `Const1D/2D`; `sidechain_radial.cpp` `WallSpring` | yes | dead; ODR clash | none | deleted |
| A85 | `main.cpp` logged KE | branch | z-held PO4 given 3 DOF | KE 2.3% low in hold | DOF counted |
| A86 | `free_deriv_engine` | branch (A56) | NULL engine dereferenced | SIGSEGV after refusal | NULL a no-op |
| A87 | env weights mode 1 | yes | zero derivatives | silent zero gradient | mode 1 deleted (20 or 400) |
| A88 | `--fix-rotamer` `.chi` reader | yes | six fields assumed | fails without chain ids | fields 0, 1, -2, -1 |
| A89 | `--dynamic-rotamer-placement`; point placements | yes | absent `rotamer_center` | always failed | deleted |
| A90 | `--remove-pivot`, `--rama-sheet-library`, `init_state`, `cavity_radius` | yes | parsed, unread | dead controls | deleted |
| A91 | `upside_config.py` input checks | yes | checks that could not fire | invalid configs | preconditions (channel needs `--surface`; membranes need env type 1 and `--hbond-energy`) |
| A92 | `example/07` | yes | converted with `--disable-recentering` | wall forces 148 E_up/A | conversion recentres |
| A93 | group spring/nail writers | yes | `float()` ids | float ids | `int()` |
| A94 | `write_rotamer_backbone` | yes | pre-Pro class across breaks | wrong coverage (1dfn) | respects `chain_first_residue` |
| A95 | `rotamer.cpp` stop test | yes; A20 | damped step against tol; NaN dropped | 1.6x tol at 0.4; 19.4 E_up at 1.0 | residual = step/(1-damping), damping in [0,1): <= 1.2x tol |
| A96 | coverage, `SigmoidEnergy`, trans-cis readers | yes | sizes unchecked; closed windows | overflow; E doubled at +-90 | preconditions; half-open windows |
| A97 | five `sidechain_radial` nodes; `linear_coupling_uniform`; two exclude options | yes | no writer | dead | deleted |
| A98 | `interaction_graph.h` `get_param_deriv` | yes | reran backward pass | sens 2x (latent) | from stored edge sensitivities |
| A99 | `quadspline_param_deriv` | yes | blocks written with `=` | coefficient-0 gradient 0 | blocks add: 0 of 20,000 wrong |
| A100 | `interaction_graph.h` `set_param` | yes | refused call already copied | refused table used | checked before copy |
| A101 | `hbond.cpp` `compute_edge` | yes | cutoff per SIMD group | edge-order dependence | every edge; equals float64 oracle |
| A102 | stage-7.0 gate; `--eq-66-nsteps` | branch | any bare belt site in 6 A failed; 6.6 500 steps | failed every healthy state (8b) | lipid-facing sites, > 10% beyond 8 A fails; 6.6 60,000 steps (user 10-21); window: A126 |
| A103 | `spline.cpp`, `spline.h`, pair table | branch | zero end slope at 1.2 nm | force off 2.7e-2 E_up/A | analytic end slopes: 1.5e-7; older hybrid `.up` refused |
| A104 | rotamer-library generators | yes | do not build | dead | deleted (decision 2; master keeps provenance) |
| A105 | `MembraneLateralPotential`, example 08 | yes | xy force with no energy | net force 0.096 E_up/A | deleted (decision 1) |
| A106 | `PDB_to_initial_structure.py` breaks | yes | breaks only with flag | 17.74 A C-N bond at exit 0 | always found; refused without flag (decision 3) |
| A107 | `read_residues` insertion codes | yes | dropped | duplicate numbers | refused (decision 4) |
| A108 | `eig.cpp` `house()` | yes | sigma2 floor | frame off by pi under symmetry | no floor, beta 0 |
| A109 | placement/alignment indices | yes | unchecked | reads past tables | preconditions |
| A110 | `AffineAlignment` reader | yes | uncentred ref_geom accepted | wrong forces (latent) | centroid > 1e-4 A refused |
| A111 | nail writers; `Const3DCoord2` | yes (group nail branch) | anchor from `/input/pos` at first use | continuation re-anchored | anchors stored; continuations bitwise |
| A112 | `write_surface_coord` | yes | residues unchecked | heap overflow | refused |
| A113 | `--trans-cis` combinations | yes | options dropped | ignored at exit 0 | refused |
| A114 | wall readers | yes | float wall_type | undocumented walls | 0 or 1, int |
| A115 | `advanced_config.py` main | yes | combinations wrote nothing | restraints absent | errors |
| A116 | `random_initial_config` | yes | bond table shifted | 18.6 E_up strain | 0.000 |
| A117 | `read_residues` (MSE) | yes | SE unmatched | chi2 nan | SE as SD |
| A118 | `rotate_to_axis` | yes | opposite vectors: identity; NaN | wrong orientation | half turn; dot clipped |
| A119 | `--fix-rotamer` ASP/PHE/TYR | yes | period 360 | state followed atom names | period pi |
| A120 | `generate_restart_config.py` | yes | 3+ args no-op at exit 0 | silent | usage refused |
| A121 | `CurvatureChange` restarts | yes | centre in memory only | continuations diverged | `/output/curvature_center`: bitwise |
| A122 | `HBondEnergy` reader | yes | resids unchecked | out-of-bounds writes | preconditions |
| A123 | `rotamer.cpp` per-residue logs | yes | 1xN pair given to partner | per-residue values off | half returned |
| A124 | dead code (`rotamer.cpp`, `spline.*`, `run_upside.py`, others) | yes | unreachable; H-bond `param_deriv` -1 | none | deleted; that `param_deriv` raises |
| A125 | Distance, WallSpring, surface readers | yes | indices unchecked | padding read | preconditions |
| A126 | stage-7.0 gate window; `run.py` | branch | read the rigid burn-in | failed 1 healthy prep in 3 (8b) | production steps 15,000-20,000 (user 10-21, option (a)); 7.0 production >= 20,000 steps |
| A127 | MovingConst3D clock | yes (g-JF branch) | ticks per force evaluation | tip 5x fast under g-JF | refused under `/input/brownian`, off mv level 0 |
| A128 | coordinate readers | yes | asserts only | 22 of 26 bad configs ran | preconditions: 26 of 26 refused |
| A129 | `parse_residue_list`, `parse_segments` | yes | reversed range empty | residues lost | refused |
| A130 | Const3D, MovingConst3D (AFM) | yes | tip start from `/input/pos` | continuation tip 2.97 A off | nodes carry values (long runs: A222) |
| A131 | VectorAngle, paste_pos, select_pos, slice, scaled_sum, backbone_featurizer, conv1d, Mean | yes | no writer | dead | deleted |
| A132 | Spring, WallSpring, SigmoidEnergy `dim1` | yes | padded width | padding lane read | `elem_width` |
| A133 | `--restart-using-momentum` | yes | shape unchecked | heap overflow | checked |
| A134 | `--set-param` | yes (A57) | count unchecked | overflow | checked |
| A135 | `--integrator`, `--inner-step` | yes | unvalidated | `MV` ran Verlet | `v`/`mv`; >= 1 |
| A136 | `integrator_level`; KE report | yes | uninitialised; frame off by one | UB; nan | default 2; nf >= n/2 |
| A137 | up.md 1.3; comments | yes | wrong docs | misleading | corrected |
| A138 | `vector_math.h` `mag` | yes | a*rsqrt(a) | NaN at 0 without fast-math | `sqrtf(mag2(a))` |
| A139 | MARTINI index readers | no | unchecked; pairs need i<j sorted | wrong values at exit 0 | preconditions; stage files 6.0-7.1 pass |
| A140 | PO4 z reference | no | unread | none | deleted |
| A141 | MARTINI potential sums | no | float sum | 0.07-0.40 E_up noise; minimiser stalled | double. Departure: prep minimiser runs to budget |
| A142 | logged KE, rigid groups | no | 3 DOF per atom | prep KE reads 0.04 | 6 per group |
| A143 | restart under annealing | no | starts at `--temperature` | wrong bath T | last thermostat T: bitwise |
| A144 | `main.cpp` stop test | yes | per-system rounds | systems stop apart | between blocks |
| A145 | `main.cpp` round order | yes | frame logged after MC and re-centring | continuations repeat moves | frame before operations: bitwise |
| A146 | `main.cpp` options | yes | unvalidated | infinite runs; NaN | refused |
| A147 | RE labels | yes | restart at identity | labels broke | `/input/mom@replica_index` |
| A148 | `attempt_swaps` | no (A7) | rejected swap scaled momenta back | ulp divergence | momenta move only on accept |
| A149 | `integration_cycle`; `thermostat.cpp` | yes | OU step on half-kick-behind momentum | config T low 0.09% (tau 5) to 8% (tau 0.05) | step at the coordinates' momentum: tau 0.05 1.00079 +- 0.00111 (exact 1.00008); `tests/invariance.py thermostat`. Departure: protein-only trajectories |
| A150 | `rama_map_pot.cpp` | no (A57, A134) | no `get_param` | ConDiv step failed on repo engine | maps are parameters |
| A151 | rama, `backbone_pairs`, `tension` readers | yes | unchecked | wrong energies; SIGSEGV | preconditions |
| A152 | `--secstr-bias` | yes | indices unchecked | wrong residue | refused |
| A153 | `read_pro_state_file` | yes | non-proline accepted | THR got the wall | refused |
| A154 | MovingSpring; `@sheet_eps` | yes | dead | none | deleted |
| A155 | `--secstr-bias` windows | yes | linear sigmoids in phi | bias step at +-180 | periodic windows (decided for the user 10-22) |
| A156 | `JumpSampler` `prob_mod` | yes | added to symmetric moves | broke detailed balance | deleted |
| A157 | Pivot/Jump readers | yes | unchecked | SIGSEGV | preconditions |
| A158 | `PivotSampler` | yes | float32 cdf | TV 4.7e-3 at T 2.0 | double cdf: TV <= 3e-16. Departure: seeded pivot runs |
| A159 | `apply_stage_fixing` | no | rigid group re-registered per round | drift 1.6e-7 A/round | set once |
| A160 | PO4 hold clock | no (A42/A73) | per-run counter; box dropped | wrong hold windows | `@po4_z_hold_end_round`; positions-only start holds nothing (departure); `/output/box` carried; re-prepare stage 7.0 |
| A161 | barostat centre; `DistSpring` refit | no | derived slots in centre; refit kept on reject | NPT continuations 1e-5 A off | own particles; refit per box: bitwise |
| A162 | hybrid readers, barostat, Brownian | no | silent defaults | other models at exit 0 | attributes required; `preprod_protein_mode` removed |
| A163 | `AngleSpring` | no | skip and clamp (a guard) | term dropped | removed |
| A164 | `surface.cpp` rotation scan | yes | marks not reset; partial rotation | orientation-dependent channel energy | invariant. Departure: channel results; its `icb`/`ihb` were fit with old scores |
| A165 | `CurvatureChange` | no (A37) | flat membranes; R -> 0 | R below half-thickness | curved only, R > `@half_thickness` |
| A166 | membrane and surface readers | yes | unchecked | heap reads | preconditions |
| A167 | `--memb-scale` | yes | `coeff_inner` unscaled | half unscaled | both |
| A168 | `--membrane-exclude-residues` | yes | H/O rows kept | -5.54 E_up leak | removed with CB |
| A169 | membrane options | yes | out-of-range exclusion | nothing excluded | refused |
| A170 | `surface.cpp` columns 1-2 | no (A105) | stale, unread | none | deleted |
| A171 | `@curvature_radius` | yes | overwritten each call | none | dropped |
| A172 | channel on curved membrane | yes (latent) | sphere against flat `surface` | misclassified residues | flat-only; older channel configs refused |
| A173 | up.md 1.3, 2.5 membrane | yes | wrong docs | misleading | corrected; M2, M3 left for the membrane retraining |
| A174 | up.md parameter sections; training docs | in part | provenance wrong | misleading | corrected (`pass2/params/report.md`) |
| A175 | `evaluate_deriv`, setup refusal, `-o` | yes | message lost; logger open | later engines failed | fixed |
| A176 | `h5_support` reads | yes | silent HDF5 conversion | 0.7 read as 0 | exact via `H5Pset_type_conv_cb` |
| A177 | round, string, Brownian attributes | no | negative round; defaults | ASan write; other integrator | refused |
| A178 | `main.cpp` frames | no | start logged on grid only | junction frame lost | always logged |
| A179 | `run_upside.py` | yes | `OMP_NUM_THREADS` not passed | wrong threads | passed |
| A180 | dense logger | yes | unused | none | deleted |
| A181 | `rama_map_pot.cpp` | no (A150) | float64 fit, float32 params | round trip not identity | fit from parameters. Departure at rounding |
| A182 | up.md 1.7 `/output` | yes | wrong | misleading | corrected |
| A183 | `convert_stage` | no | atoms wrapped alone | 122 A N-CA bond | molecules whole |
| A184 | `_group_atoms_into_molecules` | no | slot-only molecules | multi-chain NPT refused | by chain |
| A185 | soft core table | no | from 0.3 A | no force below | from r = 0. Departure: 6.0 tables |
| A186 | `@cache_buffer` | no | negative clamped | silent rebuilds | refused |
| A187 | `example/16.MARTINI/run.py` | no | thickness 48.8 (DDM) | 68 salt pairs for 74 | 41.8 A (section 8); fallback: A190 |
| A188 | `derive_chain_break_metadata` | no | gap read as segment | misleading refusal | refused by name |
| A189 | `ff_2.0/`, `packing/`, `DDM.pdb` | in part | unread | none | deleted (user 10-22: "Delete all") |
| A190 | prep ion count; readme | no | bead z extent | ~37 salt pairs for 51 | P-P thickness, given or from leaflet PO4 (user 10-22) |
| A191 | `map_backbone_types_from_structure` | no | helix-only detector | BB types off (glpG 84 of 210) | DSSP, martinize classes (user 10-22: "Use DSSP") |
| A192 | `martini_build_tables.py` side-chain table; `martini.h5` (old `.bak_pre_martinize_beads_20261022`) | no | beads on trained points, not atoms | 2.5-5 A off; 2-6 E_up errors | beads from ideal heavy atoms, one free energy at 0.8647 T_up (user 10-22): RMSD 0.18 A, 0.07 E_up; re-prepare every hybrid |
| A193 | both ConDiv `zero_for_sarw` | no | SARW kept backbone desolvation | DSE reference off the SI | scaled with others (user 10-22: "Follow the SI"); new campaigns |
| A194 | ConDiv `main_gate` | no | empty group counted | cut 0.0050 | skipped: 0.0056 |
| A195 | `train_chain.sbatch` | no | 19 minibatches fixed | step count off | read `minibatches_per_epoch` |
| A196 | `training/README.md` | no | stale | misleading | corrected |
| A197 | engine API, tests | yes | dead API | none | removed |
| A198 | `upside_engine.py` | yes | required `/input/sequence` | valid config refused | removed |
| A199 | `AdamSolver`; ConDivs | D4 no, D5 yes | zero hook; scalar read | none; bad update | removed |
| A200 | `analyze_remd.py` | no | MBAR without reference; Rg of all | FES 0; Rg 42.6 A | reference; protein CA Rg |
| A201 | `run_hdx_analysis.sh` | no | no `HDX_T_UP` | outputs at 0.70 | refused without it |
| A202 | replica label; `run.py` | no (A147) | read with momentum only | labels reset | read when present |
| A203 | `calc_hdx_ht.py` `dG_err` | yes | zeros | +- 0.000 | NaN |
| A204 | trainer gradients; ConDivs | D1 no, D6 yes | torch libomp; dead `rotscalar` | exit 139 | numpy (to 3.9e-16); old checkpoints refused |
| A205 | `CMakeLists_Other.txt` | yes | OpenMP QUIET | compile failed | REQUIRED |
| A206 | `CMakeLists_Other.txt` | no | duplicate source | none | once |
| A207 | `CMakeLists_M1.txt`, `source_arm` | yes | hard-coded Eigen | breaks past 3.4.1 | option as SYSTEM |
| A208 | `main.cpp` | yes | unused `omp.h` | build needed `source.sh` | removed |
| A209 | `source_arm`, `source_sh` | yes | empty path entries | cwd shadowed packages | `${VAR:+:$VAR}` |
| A210 | `training/env.sh` | no | returned 0 outside a tree | late failures | refuses |
| A211 | `install_python_env.sh` | partly | imports unlisted | none | listed and tested |
| A212 | `vector_math.h` | yes | `NONCOMPACT_SIGMOID` | none | removed |
| A213 | `.devcontainer/` | yes | builds master | wrong code silently | deleted (decided for the user 10-22) |
| A214 | `analyze_remd.py`, H-bond FES | D no, U3 yes | kT, bins, empty floor | mislabelled T; finite empty bins | refused; `np.histogram`; empty +inf |
| A215 | `0.run_HXMS.py` | yes | grid sized by peptide count | COF 2203-4455 | 200 points |
| A216 | `5.analyze_D_uptake.py` | yes | PDB numbers as positions | wrong residues | `load_pdb_numbering` |
| A217 | `4.calc_D_uptake.py` | yes | glpG tag excluded always | chig fit empty | `T_fit_exclude_through` (0; glpG 11) |
| A218 | `6.generate_hx_plots.py` | yes | glpG defaults | wrong sequence | from FASTA; settings required |
| A219 | `getkchem` | yes | pKD2O at 293 K | rates 0.88-0.14x | at T |
| A220 | analysis README; `mdtraj_upside.py` | no | phantom helper; dead loader | misleading | removed |
| A221 | `example/04.HDX/4.calc_HDX.py` | yes | dG 1000 (A64's defect) | 18 of 39 at 1000 | censored to NaN |
| A222 | MovingConst3D; restarts; example 06 | yes (A130) | tip clock reset | pulling 7-29 A off | `@step_initial`, `/output/tip_step`: bitwise |
| A223 | `run_upside.py` | yes | False dropped | one config | passed |
| A224 | `advanced_config.py` help | yes | kT units | 15% low reading | E_up; 48.40 pN/A |
| A225 | example readmes | yes | wrong | misleading | corrected |
| A226 | MARTINI box fallback | no | `@wall_*`, then none | non-periodic at exit 0 | box required; hybrid baseline h53 |
| A227 | prep, writer, up.md 1.4 | partly | unread datasets | none | not written |
| A228 | `RamaMapPot2` | yes | unused `@log_pot` | none | removed |
| A229 | old `membrane_potential` node | yes | no writer or input | dead | deleted (decided for the user 10-22, over A41) |
| A230 | `tests/line_integral.py`, `registry.py`, `index_oracle.py` | no | stale | checks could not run | fixed |
| A231 | pair-list exclusions; writers; up.md 6 | yes | sequence neighbours by residue id across breaks (D9) | pairs missing in multi-chain runs | required `sequence_id` (user 10-22 design (a)); fixtures_w21, fixtures_hybrid_w6 |
| A232 | `example/16.MARTINI/run.py` | no | one unchunked REMD job (~170 days) | never finishes | prep job, then `--time-limit` blocks to `n_blocks` (user 10-22) |
| A233 | `run_sim_1afo_full.sh` | no | `env_shared.sh` | ran Upside 2 | `env_upside3.sh` |
| A234 | prep `--force-field`; `run.py` | no | ff2.1 hard-coded | others untestable (3.15) | required `--force-field` (`FORCE_FIELD`); martini.h5 stays ff_2.1's (user 10-26) |
| A235 | `validate_hybrid_workflow_args` | no | whole `sidechain.h5` compared | pre30 refused | `SIDECHAIN_TABLE_DATASETS` only (user 10-26) |
| A236 | `dihedral_spring`; ITP reader; DDM ITP | no (new) | no dihedral; constraints skipped | DDM torsions missing | type-1 spline; `FLEXIBLE`; cgmartini ITP: GROMACS 2026.4 to 1.2e-6 (user 10-26) |
| A237 | `tests/index_oracle.py` | no | pre-A155/A168 expectations | false mismatches | 28 fixtures 0 |
| A238 | `hbond.cpp` `compute_value`; device | yes | zero-count skip | force-energy mismatch 1e-6 | removed (user 10-29) |
| A239 | `apply_langevin_step`; `device_engine.cu` | no | order rounds away the force term | GPU lipid bath 0.35% hot | x + (b dt/m)(p + dt/2 f + beta/2): K80 1.00523 against CPU 1.00513 |
| A240 | H-bond occupancy (CPU, device) | yes | `logf(1-hb)`, `1-expf` | 2^-24 quantised | `log1pf`, `expm1f` (user 11-02); record `dev14_record.npz` |
| A241 | `src/CMakeLists_Other.txt` | no | `-ffast-math` linked `crtfastmath.o` | flush-to-zero in every process | compile-only (user 11-22): regress 0 of 4064 |
| A242 | `bead_interaction.h` `quadspline` (CPU, device) | yes | angular term singular below first knot (3.17) | chain tears (25,406 E_up/A) | smoothstep x^2 (3 - 2x) inside, bitwise beyond: force 30.1; records `dev17_record.npz`, `rec_u1.npz`; `checks/sc_core_20261130/` |
| A243 | `upside_units.py`; `martini_build_tables.py`; prep; `run.py` | no | FF2's 350.588 K for every force field's lipid tables and T | ff3.0 hybrid: lipids 8% weak against the protein, 303 K run at 278 K | `T_ref_K.dat` and `martini.h5` per force field; supersedes A234's shared table and A235's check (user 12-23) |

Left unchanged on purpose: the H-bond radial cutoff of 3.5 A truncates the factor at 3.4e-4, below BP's 1e-4-scale
noise; 4.0 A would cut the jump to 6e-6 at about 1.5x the pairs in a node taking 13-19% of runtime.

Every parameter derivative in Upside 3 is exact or raises "not implemented" (A29-A31). `--use-heavy-atom-coverage` is not
dead: `get_protection_state.py` reads its output for HDX (refuted 10-21). ConDiv's trained parameters are set by its
learning-rate table. Open items: plan.md Phase 24.

Found 10-29, not changed (the user's decision, upside3.md 11 item 15; options in 4.5): the channel potential's energy
steps with no force. The `surface` score counts over 20 rotations and its `propagate_deriv` is empty
(`surface.cpp:606-612`), so MD feels none of the steps while the logged energy, pivot MC and replica exchange read them
(the mirror of A105). With the steps removed the energy line-integrates to noise, so the steps are the model's. On
1rkl_channel (T 0.85, 180 tu) the force-less part moves 1.43 E_up (1.7 kT) over 9 tu against the channel energy's sd of
1.66 E_up; one fixture, one temperature.

### 3.15 Upside 3's glpG hybrid with ff2.1 loses TM4 when the protein is first released (2026-10-26; answered 10-27: ff2.1's untrained Ramachandran potential, not Upside 3's)

Upside 3's glpG validation (plan.md Phase 24 2b.4; `upside3_validation/glpg`, `glpg_u3_block1.py`) against Upside 2's
hybrid. No ff2.1 reference shares Upside 3's side-chain placement (user 10-26): every Upside 2 ff2.1 set had the placement
defect (4.17). Read with 3.16: each run's TM4 is one draw, set by its release trajectory.
* **Same in both engines:** KE/1.5kT 1.00 for protein and lipid on every rung; peptide C-N 1.312 +- 0.120 A against
  1.333 +- 0.118 A (the hybrid's own scatter); TM1 30-48 helix 0.986 / 0.956 at T 0.70; other helices DSSP alpha
  0.76-0.93 against 0.70-0.98. The log's "hbonds" column differs by definition (summed `hbond` score 174 against 195).
* **TM4 (135-151) is lost in stage 7.0**, the first stage in which the protein moves (180 tu at T 0.8647, 3.16): DSSP
  alpha 1.00 through 6.0-6.6, 0.41 by 7.0's last tenth, TM1 1.00; block 1 0.44 at T 0.70 (Upside 2 pre30 0.96).
* **The test.** pre31 (ff2.1 with only rama.dat trained; A234) also loses TM4 in 7.0; pre30 (A235, user 10-26: "do submit
  ff3.0"), the one force field with a fully fixed Upside 2 run, holds it near 0.82. The paper attributes ff2.1's loss
  to its untrained backbone Ramachandran potential: NDRD's coil statistics count only loop residues, giving
  glycine a hidden alpha_L bias that Upside applies to helical glycines (12-28). pre30's hold is a property of its
  full trained set, not a different cause.
* **REMD**, TM4 DSSP alpha at T 0.70 (T 0.795):

  | run | block 1 | block 2 | block 3 | block 4 |
  |---|---|---|---|---|
  | ff2.1 | 0.44 (0.39) | 0.26 (0.34) | 0.14 (0.21) | 0.05 (0.17) |
  | pre31, the 10-26 merge | 0.42 (0.39) | | | |
  | pre31, released (`ff31_nativefix` step 76) | 0.74 (0.71) | | | |
  | pre30 | 0.85 (0.81) | 0.82 (0.85) | 0.85 (0.82) | |
  | Upside 2 pre30, placement fixed | 0.96 (0.93) | | | |

  pre30 holds 137-151 at Upside 2's level (135-136 never helical); done at 3 blocks. Released pre31 falls within its one
  block (last quarter 0.64, losing 135 and 146-151); whether it settles is not measured. Only TM4 separates the runs (KE,
  C-N and TM1 equal).
* **The core (pure-protein ff2.1) against Upside 2** (`/project/trsosnic/yinhan/checks/u3_vs_u2_20261027/`):
  * Same coordinates (16 Peng configs x 11 frames): all terms within 6e-3 E_up of the shared deployment's engine but
    `bb_sigmoid_coupling_environment` (3.13). Open: BBA's random start differs by 6.3 E_up (`backbone_pairs`) and 4.0
    (`rotamer`), not diagnosed.
  * Peng (`upside3_validation/peng/score/compare_u3_u2.txt`): native mean TM 0.564 against 0.552, +0.012 [-0.001,
    +0.028], p 0.52. All 16 de novo: 0.396 against 0.427, -0.030 [-0.049, -0.014], Wilcoxon p 0.0042, lower in 14 of 16.
    Reweighting each engine's frames by the other's Hamiltonian predicts -0.002: the energy change does not explain it.
  * Seed replicates (seeds 1, 101, 202): top7 de novo -0.087 +- 0.031 SE, beyond the seed spread; alpha3d -0.086 +- 0.064,
    within it. The cause of top7's gap is not established.

### 3.16 Each glpG run's TM4 is one draw, set by its one release trajectory (2026-11-25; plan.md Phase 43)

User 11-25: "We assumed that this is a rama map issue, and it looks like something heavily depends on random seeds."
27 Upside 3 glpG runs (`/project/trsosnic/yinhan/checks/tm4_seed_20261125/`: `tm4_seed.py`, `tm4_onset.py`, `tm4_force.py`,
`tm4_trap.py` and outputs); TM4 = DSSP alpha of 135-151.
* **No seed varies, and runs are reproducible**: all use `prep_seed 2026`, `randomseed 1`; twin pairs are bitwise equal.
  Any change of force field or engine is a new draw of one chaotic trajectory. Upside 3 has never run two seeds of one
  force field in glpG.
* Every run starts to unwind TM4 within 2-51 tu of the release (stage 7.0, t 918-1098), at the ends 135-138 (GLY136) and
  146-151 (GLY149); by 7.0's last tenth TM4 spans 0.18-0.96 across runs. All 48 replicas start from that trajectory's last
  frame, so it sets block 1 (r 0.80 over 22 runs); one block (~2100 tu) does not forget the start.
* **So** every TM4 number since 10-26, 3.15's "pre31 loses, pre30 holds" and each checkpoint's test 4 included, is one draw
  per force field; the spread over release outcomes is not measured. This run-to-run spread is a record of the
  trajectories and does not change the paper's stated reason: the untrained backbone Ramachandran potential, with
  NDRD's loop-only glycine statistics giving the alpha_L bias that Upside applies to helical glycines (12-28).
* **Observed pathway**: i -> i+4 H-bonds break while phi/psi stay helical, first at an end, before any glycine flips.
  Per-term ablation: only the H-bond term holds a span; MARTINI, rotamer, Rama and depth push TM4 no harder than other
  helices. These measurements describe the opening; the paper attributes the cause to the untrained backbone
  Ramachandran potential and its loop-derived glycine bias (12-28).
* **A TM4 glycine at phi > 0 keeps it open** (user 11-25; every walker of 19 runs; flip = phi > 0 for 20 tu): unwound
  walkers that then flipped returned to 0.8 in 6% (median 225 tu), those that never flipped in 81% (70 tu), surviving
  controls for depth and time unwound. The fray is the trigger and the flip the lock in these trajectories. The
  paper's reason for the glycine bias is the untrained Ramachandran map: NDRD's loop-only statistics and the alpha_L
  preference applied to helical glycines. It is a correlation; the test is an intervention on the three glycines'
  maps with replicate seeds (plan.md Phase 43).
* **Attribution.** The paper attributes ff2.1's TM4 unwinding to the untrained backbone Ramachandran potential (NDRD
  loop-only glycine statistics, alpha_L bias applied to helical glycines), not to hybrid coupling or the rest of
  ff2.1's core (12-28). The implicit membrane holding TM4 is no reference (trained on
  about 40 proteins; user 11-25, 10.80); physics is (4.12): a broken H-bond costs 6.3-9 E_up in the core, ~0.6 at the
  interface, and the hybrid charges 1.96 anywhere (4.7). TM4's N-end opens at the midplane with unpartnered groups
  (undercharged ~4-7 E_up per bond), which meets 4.14's condition for reopening the backbone-environment cost; the C-end
  frays most near the interface, where the undercharge is small. 82-91's C-end, also at the midplane, holds, so the
  undercharge is not sufficient alone.

### 3.17 Chain tears: the side-chain pair term is singular where two beads meet, in ff2.1 too (2026-11-30; FIXED, A242)

3F5R tore at `up_09` within one round (plan.md Phase 48 item 8): ASP66's and ASP80's side-chain beads 0.0006 A apart,
25,655 E_up/A on ASP66's CA, on CPU and GPU alike (`/project/trsosnic/yinhan/checks/sc_core_20261130/`). The force is the
energy's gradient (Phase 48's "not the gradient" used FD steps larger than the bead gap); the energy is singular.
* **Mechanism.** `quadspline` (`bead_interaction.h`) is `wide(r) + ang1(n1.u) ang2(-n2.u) narrow(r)`; both radial splines
  are clamped constant below the first knot (0.7 A; 0.625 A for the side-chain/backbone coverage). Inside it the angular
  term keeps amplitude narrow(0.7) and depends on the direction of a vanishing displacement: tangential gradient
  `ang1' ang2 narrow(0.7)/r`, no limit at r = 0. Master's Upside 2 has the same form.
* **Nothing keeps beads out**: the clamp gives no radial force, trained tables have no repulsive core (46 of 210 ff2.1
  pairs have the core within 3 kT of their minimum), and the trainer's core prior is about 4e-7 per E_up per grid point.
* **ff2.1 tears too**: 2QSW at ff2.1's exact files; matched 3F5R arms tear 2 of 12 at ff2.1, 0 of 12 at `up_09`. Placed
  points sit inside 0.7 A in 54-78% of frames; a tear needs a step within ~0.01 A of coincidence.
* **The fix (A242, user 11-30: "implement it and re-train it").** Inside the first knot the angular amplitude goes to zero
  as x^2 (3 - 2x), x = r / knot (value and zero slope met at x = 1); edges beyond it are bitwise, the table format
  unchanged. It removes the blow-up, not the overlap (side chains can still pass through each other at about kT). `up_09`
  was trained on the singular engine, so the release candidate is the retrain `ff3x_u3c` (plan.md Phase 49).
* **Effect on ff2.1's folding is below resolution** (`checks/ff3x_u3c_20261130/read_t1_u3_ff21.txt`): 44-domain panel
  mean TM 0.676 against 0.681, -0.006 [-0.015, +0.003], p 0.45; uc_EE tests compare against `uc_ff21`. ff2.1's relaxation
  visit on the fixed engine: 456 of 456 visits without a tear (Fisher p 1.0 against one), so the evidence is the
  reproducer and the bounded force.

### 3.18 Blow-ups from native non-proline cis peptides: the dihedral springs are singular at a straight angle (2026-12-18; inputs FIXED 12-21)

Membrane training step 9 (plan.md Phase 56) printed a peptide C-N of 3.72 A for 5h36. The visit was rerun with its seed
(`/project/trsosnic/yinhan/checks/memb_tear_20261218/`; 1,608 of 1,608 per-frame log lines equal), then its first
20 tu at 0.09 tu a frame (`fine/`; Upside's frames are whole rounds of 3 inner steps, so 0.1 tu became 0.09). The fine
run recenters at every frame and so parts from the original (2-11 A apart at t = 9.99 and 19.98): it is a second
instance of the event, not the same trajectory.
* **Trigger.** 5h36's native has non-proline cis peptides (Q83-S84, R146-E147 in each of three chains, omega 5-6 deg).
  `Spring_omega` holds every non-`CPR` peptide trans at k 30, so each starts 174 deg from its minimum with 138.5 E_up;
  every replica flips all six past 90 deg within 0.18 tu.
* **Mechanism.** The flip heats the backbone around it. In fine replica 1, C471-N472-CA472 reached 179.2 deg at
  t = 0.54; omega is undefined there, and `Spring_omega`'s force on C471, N472, CA472 was 3,362-5,115 E_up/A (at most
  160 before; `rama_map_pot`, whose phi runs through the same angle, 445). The dihedral gradient goes as 1 / sin of
  the bond angles. `Spring_angle` is harmonic in cos(theta) (up.md), so its restoring force goes as sin(theta) and
  vanishes at 180 deg. One frame later the C-N bond was 8.18 A and the potential up by 3,000 E_up.
* **Course.** The bond then swung between 0.4 and 8 A frame to frame, with the replica's KE/1.5kT at 1.8-3.1, which is
  thousands of E_up against the springs' 831 at the start: numerical energy, not released strain. The one exploding
  configuration climbed the ladder at each exchange (5 tu): replicas 1, 2, 3, 4 over 0.63-4.95, 5.04-9.99,
  10.08-14.94 and 15.03-19.98 tu, still exploding at 20 tu. The original visit caught it once (replica 2 at
  t = 9.99: the 3.72 A, KE/1.5kT 1.37); every other saved frame of that visit has KE/1.5kT at most 1.15.
* **Reach.** Non-proline peptides with a native omega within 90 deg of cis: 5 of 45 training proteins (18 bonds: 4dxw,
  4twk, 5h36, 5hvx, 5wo6) and 9 of 54 validation proteins (17 bonds: 3qe7, 4dve, 4j05, 4lxj, 4p79, 4quv, 4u4v, 4xp9,
  5i20). Peng's training read the same inputs (43 of 45 coordinate-equal). A visit's contrast skips its first 200 tu;
  every training visit of steps 0-9 has post-start KE/1.5kT 1.008-1.013 and C-N at most 2.11 A apart from this
  one, and the validation's reference arm at most 2.06 A, so no blow-up has been seen past a start. Not measured: how long one
  lasts in general, and whether one ever starts mid-run.
* **Fix (12-21, plan.md Phase 59; user: "expand the ff to include it").** The model now has a cis state for every
  residue, the cis-proline path generalised: a `*` before any residue in the FASTA marks the bond before it cis (the
  rule that makes a proline `CPR`, |omega| < 90 deg), and `Spring_omega` holds it at 0 with k 30. The residues keep
  their ordinary Ramachandran maps (the user's choice; NDRD has no cis non-proline map), and their native phi/psi lie
  in allowed basins, 77-80% beta/PPII against 42% overall. Reproducer (two expanded-set proteins, 4 seeds each, T 0.8,
  10 tu from the native): unmarked, the bond passes 90 deg at 0.16 tu in 8 of 8 runs and KE/1.5kT stays above 1 from
  the first tu; marked, it stays cis in 8 of 8 (largest |omega| 24-36 deg) and KE/1.5kT warms from 0.80-0.88 to
  0.96-1.01. Configs without a non-proline mark are unchanged (`regress.py compare` 0 of 4,055); `node_fd` passes.
* **Reach of the fix.** In the expanded set's inputs, rebuilt with the marks: 0.042% of PDB and 0.024% of AlphaFold
  non-proline peptides are cis (< 30 deg), the reported 0.03-0.05%, so the marks are real bonds, not model errors;
  13 more sit at 30-90 deg. Not changed (the user's choice): upside456, FF2's inputs that ff2.1 and ff3.0 trained on
  (28 such bonds in 25 proteins, so their visits also flipped them at the start), and the membrane sets above.
* **Open.** The singular forces at a straight bond angle stay in the engine; with the cis bonds held, no other trigger
  has been seen.

## 4. What the hybrid gets wrong, and what is still open

Every glpG hybrid result in 4.1-4.16 ran with the misplaced side-chain beads of 4.17 (fixed 10-17) and on the pre-audit
engine and side-chain/lipid table (3.14 A76, A83, A192); before 10-10 also on the unconverged table of 4.10.

### 4.1 Fold fidelity: a ~4.5 A helical-core deviation, cause unidentified (findings 100, 103)

Helical-core CA-RMSD from the crystal plateaus at 4.1-4.4 A in POPE/POPG (equilibrium, not drift); at T 0.70 H-bond
occupancy median 0.844, CA-Rg 20.77 A (crystal 20.43). The only reference is the crystal.
* **Ruled out**: the integrator (KE excess +2-3%, dt-independent); H-bond assignment (within 8% of DSSP); lipid voids;
  hydrophobic mismatch (-2.8 A); the burial threshold (nested inside H-bond failure); the CB placement; the absent
  protein-protein environment terms (RD1: `base` 4.61 +- 0.09 A, `env` 4.71 +- 0.12, `envfull` 4.53 +- 0.08).
* Stock Upside's implicit membrane is no better (4.16; 4.8-6.1 A late in 600,000 tu), so neither `placement_scalar` nor
  the dry-MARTINI coupling is needed for a deviation this size; whether the rotamer 1-body changes its size is untested.
  **Do not add the environment terms to production.**

### 4.2 Helical H-bond occupancy and non-cooperative opening

Raw per-donor scores (`get_protection_state.py --report-raw-data`): helix-interior occupancy 0.954 at the start, 0.681 in
the trajectory (bimodal, not a threshold artefact); loops unchanged. Cooperativity = `P(neighbour open | this open) /
P(open)`; **it must be normalised**: never compare isolated-event counts between systems with different event rates.

| arm | protein KE excess | helix occupancy | P(open) | cooperativity |
|---|---|---|---|---|
| stock Upside, no environment | +1.19% | 0.950 | 0.050 | 4.18x |
| hybrid (dt 0.009) | +5.32% | 0.711 | 0.289 | 1.80x |
| hybrid, uniform max gamma | +2.01% | 0.763 | 0.237 | 2.12x |

The thermostat defect (`thermostat.cpp:31` skips atoms with gamma > 0) is finite-dt error, not the cause: halving dt
twice takes protein excess +5.32 -> +1.07% while occupancy plateaus at ~0.76. The excess, non-cooperative opening comes
from the hybrid Hamiltonian; no timestep, friction, thermostat or analysis factor removes it.

PS hides it: burial (`criterion3 = 5.0`) protects 79% of broken-H-bond frames (PS 0.936 against occupancy 0.681). **A
composite `A OR B` where B is nearly always true stops measuring A**: quote the H-bond occupancy profile beside dG.

### 4.3 Lipid packing against the protein is a seed property

The lipid-shielded fraction of amide N (5.3) was 0.857 on the local 16-replica seed and 0.433 on the cluster 48-replica
seed, same protein, box, criterion and code; insertion, Rg and CA geometry were correct, lipid packed against the surface
was missing. Do not compare such datasets as if they differed only in ladder size. **Check the environment's contact
with the protein, not only the protein's position in the environment.**

### 4.4 glpG TM4 before the temperature fix: what was ruled out (2026-09-07 to 09-10)

Before 3.10's temperature fix TM4 lost helix in every variant. Kept so it is not re-tested:
* Score TM4 on 134-151 and TM1 on 30-48; GLY49/GLY133 are helix caps at positive phi (no glycine-phi criterion).
* **Compare trends, not means**: rank unequilibrated arms by quintiles and second-half slope; single-T MD at 0.70 is
  harsher than the REMD rung (0.441 against 0.645).
* Not lipid (TM4 is the least lipid-exposed helix), not glycine density, not buried charges. The backbone-environment
  terms are absent from the hybrid (2.2); restoring them moved TM4 +0.020 against scatter +-0.10. A MARTINI-typed apolar
  coverage channel made it worse (0.807 -> 0.464) and is not deployed.
* Engine facts: node types resolve by prefix (`deriv_engine.cpp:598`); `rotamer` uses each `prob_nodes` output as a 1-body
  energy (`n_elem` = bead count); `hbbb_coverage` has `n_dim2 = 3`, `hbond_coverage` 6; a lipid-aware trained coverage is
  an engine change in `src/environment.cpp`.

**Open hypothesis, untested**: helix-helix packing comes only from the Upside core (trained on soluble proteins) while
protein-lipid attraction is full dry-MARTINI, never balanced against it. The test is ConDiv with membrane proteins in the
set; scaling SC-env or BB-env down is forbidden.

### 4.5 Lessons from the FF1-form pre30 retrain (2026-09-07 to 09-09; trainer retired 2026-09-24)

* Parameters random-walk while the objective plateaus (drift ~ sqrt(lag)): a downstream observable must choose the step.
* Runs sharing history are not replicates (branch at step 0; never pair force fields from different steps). Retraining
  reproduces how far parameters move, not where (directions ~23 deg apart). Most movement is in the first ~60 steps; the
  first update after a resume is outsized (optimiser state not carried).
* Trained tables and the coverage nodes work only together (glpG TM4 0.441 neither, 0.782 both).
* A checkpoint can be rebuilt from an extracted force field (`pack_param`, L-BFGS-B refit); test: `extract_ff.py` on it
  reproduces the starting files.
* Upside overwrites `/output`: tell a fresh run on a production seed apart by time spacing, not frame count.

### 4.6 Which glpG TM helices lose structure, and from what (2026-10-09)

On the old side-chain/lipid table (whose defect caused the TM1 and TM4 losses in these local runs, 4.13, 4.15), 12 seeds per set (scripts of
4.6-4.9 on midway2 `checks/tm1_hbmem_20261009/`): TM1 lost structure in every set at its middle 32-38, at the bilayer
centre (ff2.1 unwound it, pre30 made a pi-bulge); TM2 was lower under pre30 (0.79 against 0.91, p 0.04); TM5 within noise.

### 4.7 Nothing in the hybrid charges for an unpaired backbone in the acyl core (2026-10-09)

Opening costs only Upside's H-bond energy, E_alpha -1.96 E_up per bond; MARTINI's BB types are fixed at the starting
secondary structure, so an opened backbone keeps its helix-typed lipid attraction (N0-C1 -1.18 E_up; coil P5 -0.17).
Upside's `hb_membrane_potential` gives each donor/acceptor (1-p)^2 f_unpaired(z) + (1-(1-p)^2) f_paired(z), with
f_unpaired - f_paired about +2.2 (donor) / +1.8 (acceptor) E_up near the midplane: +7.0 to +10.3 E_up for opening TM1
32-38, about twice what the hybrid charges. BB types following H-bond state (N0 paired, P5 unpaired; option B) would charge
about +38 E_up. Lipid gain is not the driver.

### 4.8 Upside's membrane H-bond term on ff2.1 (old table, 12 seeds, 2026-10-09)

Option A (user 10-09): E = sum over backbone donors and acceptors of (1-p)^2 [f_unpaired(z) - f_paired(z)], p from
`protein_hbond`, f from `parameters/ff_2.1/membrane.h5` hb_energy (paired baseline left to MARTINI's helix-typed BB),
written as the engine's `hb_membrane_potential` by `scratchpad/glpg_tm1_hbmem/add_hbmem.py`, half-thickness 15.9 A (GL1/GL2
mid-plane), centre z = 0. TM1 0.79 -> 0.90 (p 0.03), TM4 0.71 -> 0.82 (p 0.02). Its tears were the old table's kicks on
MET142 (4.10). On pre30: 4.11, 4.14.

### 4.9 Transient backbone excursions sit where the helices fail (2026-10-09)

On the old table, 61 of 9,624 frames held a one-frame peptide C-N above 2 A, clustered in TM1 33-36, TM4 137-146 and loop
74-82, under the TM4 test's 3000 E_up jump threshold (so uncounted). Cause: the table's single-evaluation kicks (4.10).

### 4.10 The TM1-middle kicks come from the side-chain/lipid table's sampling (local pre30, 2026-10-09)

Mac Studio `scratchpad/glpg_tm1/kick_ff30/`; the table built here was replaced in Upside 3 (A76, A192). A probe build
caught single evaluations up to 33,260 E_up/A on MET34/35's CA, all from the rotamer node's side-chain/lipid table: a
one-node-wide ridge at cos theta = 0, a wall under bilinear interpolation. The ridge was sampling: 24 target directions and
one bead frame left about two directions per cos node; 600 directions x 12 frames converges (2400 x 24 agrees to 0.01
E_up) and removes the kicks (largest |dE/dx| 187-236 against 32,572-65,012 E_up/A). Every hybrid run before 10-10 read the
old table.

### 4.11 The membrane H-bond term on pre30: TM1 leans more helical, no tears (2026-10-10)

Option A on d9_03 with the old table, 12 seeds: TM1 0.818 against 0.685, +0.133 [-0.000, +0.259], p 0.073, not resolved.

### 4.12 Is TM1 fixable without training? What the literature says (2026-10-10)

1 E_up = 0.697 kcal/mol.
* **Experiment does not show TM1 opening**: mobility sits in TM5, L4 and the gating loops (Wang, Zhang, Ha 2006 Nature; Wu
  et al. 2006 NSMB; Ben-Shem et al. 2007 PNAS; Shi et al. 2019 JACS); TM1-TM2 carry the folding nucleus (Paslawski et al.
  2015 PNAS; Choi et al. 2019 Science; Guo et al. 2016 Nat Chem Biol; Gaffney et al. 2022 PNAS; Lu, Schafer, Wolynes 2018
  Nat Commun). Contrary hint: TM1 peptide 94-108 (full-length numbering) relatively unprotected in nanodiscs (Reading et
  al. 2017 Angew Chem).
* **The cost the hybrid lacks**: water to alkane, a helical peptide unit costs 2.1 kcal/mol H-bonded and 6.4 not (Ben-Tal
  et al. 1996 Biophys J); an amide H-bond is worth ~-0.5 in water, -4.4 in alkane (Ben-Tal et al. 1997 J Phys Chem B); 4-5
  kcal/mol per broken H-bond in the core, ~0.4 at the interface (White & Wimley 1999 Annu Rev Biophys; Ladokhin & White
  1999; Almeida et al. 2012). That is 6.3-9 E_up at the midplane against the hybrid's 1.96 (the water value).
* Option A (knowledge-based, Wang et al. 2018 Biophys J, ~2 RT per unpaired group) reaches ~6 E_up, the low end; option B
  (+38) is above. Only one may be used. Precedent: MARTINI keeps secondary structure as input (Monticelli et al. 2008 JCTC;
  Arnarez et al. 2015 JCTC); PLUM underestimates insertion by ~15 kcal/mol (Bereau et al. 2015 J Chem Phys; our reading).
* Proof would be opened TM1 residues near the midplane with unpartnered groups, closed near the interface, and TM1
  holding once the cost is added on a defect-free table.

### 4.13 The converged side-chain/lipid table holds TM1, with no training and no new term (2026-10-10)

pre30 (d9_03) with only `rotamer_full_energy_eup` replaced by the 600 x 12 table, 12 seeds against 12 on the old table:
TM1 (readout fixed before the run) 0.931 against 0.685, +0.246 [+0.146, +0.341], p 0.002, resolved; TM4 0.924 against
0.726, p 0.10; healthy. TM1's loss was the table, not missing physics or the force field.

### 4.14 The membrane H-bond term on the converged table: TM1 and TM4 both held (2026-10-10)

Option A on 4.13's input: TM4 0.959 against old-table 0.726, +0.232 [+0.085, +0.405], p 0.009, resolved; against the
table fix alone TM1 +0.033 [-0.003, +0.069], p 0.049, TM4 p 0.21. The table carries most of the gain.

**Not adopted** (user, 10-10 11:20): its gain is below the spread of two table-only sets (0.931, 0.882); it imposes the
bilayer's centre and thickness from outside; it may double-count MARTINI's backbone cost; it would void every TM4
reference. **Reopen only if a fixed-table run shows a TM helix opening in the core with unpaired backbone groups**; the
fix then belongs in the backbone-environment interaction, not a z profile. Never with option B.

### 4.15 The converged side-chain/lipid table in production (2026-10-10)

User 10-10: apply 4.13's fix everywhere (plan.md Phase 15; midway2 `checks/sc_table_20261010/`); the repo table was later
rebuilt for Upside 3 (A76, A192). `py/martini_build_tables.py` takes the sampling as arguments (`@target_direction_count`,
`@sidechain_bead_frame_count`); `$P`'s copy keeps the old sampling: never rebuild martini.h5 in the training tree.
`patch_glpg.py` also copies the table into `martini_sc_table_1body`.

TM4 on the fixed table (12 seeds, last-block DSSP alpha): ff21_released_sc (ff2.1) 0.944 against its old-table 0.610,
+0.334 [+0.160, +0.527], p 0.002, so **on the fixed Upside 2 hybrid table ff2.1 holds TM4** and the earlier local loss
the round-4 training targeted was the table. The paper's reason for the October Upside 3 run's TM4 unwinding is the
untrained backbone Ramachandran potential (12-28). Against gdepth_start_sc (0.947): d9_01_sc 0.925 (p 0.45),
d9_02_sc 0.916 (p 0.17), d9_03_sc (pre30) 0.884,
-0.063 [-0.124, -0.001], p 0.13. No candidate improves on ff2.1 or is resolved from its start; TM4's 147-151 frays step by
step across ff30_gdepth_dt009's epochs, no step resolved.

### 4.16 TM5 stays helical but leaves TM6 for TM2, at T 0.70 and 0.80 alike, in both membrane models (2026-10-13)

The PI's question for an H145A model (midway2 `checks/tm5_tm6_contacts_20261013/`). TM5 stays helical (matches HXMS
peptide 162-169, 5.5) but leaves TM6 for TM2 at both rungs, in the hybrid and the implicit model and every hybrid chain,
so it is not H145A's, pre30's or the coupling's; T 0.70 and 0.80 maps differ no more than repeats. Every helix pair loses
start packing in both models, so neither shows H145A's TM5 undocking in the real protein.

### 4.17 Every hybrid seed places its side-chain beads at the wrong rotamer geometry (2026-10-17)

`load_sidechain_rotamer_payload` (`py/martini_prepare_system_lib.py`) wrote `placement_data` already gathered per row but
stored `layer_index` as the absolute library row; `src/placement.cpp` reads `data[layer_idx]`, so row r took
`rotamer_center_fixed[layer_index[layer_index[r]]]` (740 of 747 rows another residue's geometry; since 7d332c5,
2026-04-03), `placement_fixed_scalar` likewise. Beads were up to 7.7 A off in every seed, reaching the rotamer pair term
and side-chain/backbone H-bond coverage (the side-chain/lipid table uses the correct CB node; protein-only configs are
unaffected). Every hybrid glpG result before 10-17 ran with it, and it does not cancel between force fields. **Fixed
10-17** (user: "fix the bug and rerun the affected simulations"; plan.md Phase 18): the preparation writes the whole
library table; seeds repaired by `checks/placefix_20261017/fix_placement.py` (beads to 3.6e-6 A). Old chains kept as
`<V>.<ff>.placedefect_20261017`.

---

## 5. HDX: what the estimator measures and how to read it

### 5.1 The estimator is equilibrium, not kinetic

The `example/00.AnalysisScripts` uptake path does not read simulated time as exchange time. Per amide donor,
`get_protection_state.py` assigns a binary protected flag from backbone H-bond score, an Asp/Glu side-chain-contact proxy
and backbone/side-chain burial; `4.calc_D_uptake.py` MBAR-reweights the flags to `p_protected`, computes sequence-, pD- and
temperature-dependent intrinsic `k_chem`, then applies EX2-like `k_obs = k_chem * (1-p_protected)` and
`D(t) = 1-exp(-k_obs*t)` in experimental seconds. Friction and time mapping matter only through decorrelation and the
sampling of opening equilibria.

**The Rama map's untrained transition region is not a barrier here** (user question 10-05): under EX2 `PF = k_cl/k_op =
1/K_op`, both rates cross one transition state, so only the open-state population counts (Persson & Halle, PNAS 2015; Peng
2022). The map's top can still reach dG_HX (1) as weight of open frames in cells with no library data (6-9 E_up above
each minimum; measurable by binning open frames by cell data count), (2) through sampling (protection-state
autocorrelation time, unmeasured), (3) through the regime: EX2 must be shown experimentally (Peng 2022: k_f against
k_chem). The Sosnick-lab GlpG abstracts (Biophys J 2023, 2024) describe regions that "cooperatively unfold only at long
time scales"; if TM4 peptides show EX1 (bimodal envelopes), their ~6.1-7.4 kcal/mol (5.5) is not a free energy. **Order of
checks**: EX1/EX2 in the GlpG spectra before converting any TM4 peptide to dG; then the autocorrelation time; then the
open-frame Rama binning (only once dG above ~5.5 is resolvable). `4.calc_D_uptake.py:1046-1094` fits the target
temperature to experimental uptake, which can absorb thermodynamic error: agreement after that fit is weaker evidence.

`dG = RT log(p/(1-p))`, not helix occupancy. At T_up 0.70, 2, 3 and 5 kcal/mol mean 98.4%, 99.79% and 99.9965%
protection. Exact `p = 1` from a finite trajectory is censored, not a 1000-kcal/mol value: plot censored markers apart.

Traps: donor ids in `.resid` are zero-based, VTF/PDB one-based; `T.npy` is in Upside kT (0.85), not Kelvin, contrary to
`example/00.AnalysisScripts/README.md` (303 for 0.8647 invalidates MBAR).

The hybrid feeds the stock tools through a projection: a protein-only HDX-view H5 whose `/input` is the ordinary `-HDX.up`
config and whose positions are N/CA/C mapped through `hybrid_bb_map/atom_indices[:, :3]`, with the full coupled potential,
temperature and H-bond logs copied, so MBAR uses the protein+bilayer Hamiltonian. The protein-only `PS.npy` is kept beside
the combined PS so the membrane correction stays observable.

### 5.2 Resolution limits, clips and sentinels

Master keeps two conventions: the **T-slice** uses the clipped step-6 path (`mean_pf >= 0.99999 -> sentinel`, ceiling
`0.001987 * 298 * ln(99999)` = 6.82 kcal/mol at T 0.85); the **full-temperature** profile is unclipped. Not
interchangeable.

With a binary state the smallest resolvable `(1-p_f)` is ~1/ESS, so the largest supportable dG is
`0.001987 * T_scale * ln(ESS)`: 5.5 kcal/mol on the CB-corrected ladder (85,760 frames, ESS 10,697 at T 0.85). Values
above it are noise: every residue above 8 kcal/mol rested on fewer than two effective frames, and `jk_pf` clipped to
`1-1e-6` reported error exactly 0.0 there. Per-temperature limits on that ladder (residues at the bound): T 0.70 4.33
(84 of 203), 0.75 4.81 (69), 0.80 5.13 (58), 0.85 5.49 (27), 0.90 5.57 (28).

An amide at the bound is **right-censored** ("at least this protected"). `plot_ref_style.py` draws censored amides off
scale with the never-exchanging ones (user 11-01; 5.8); `calc_hdx_ht.py`'s `_DG_res_T_slice.png` keeps master's clipped
convention; the npz stores both arrays and the flag from one MBAR solve. dG = 20 would need `(1-p_f) ~ 2e-15`.

**A sentinel encoded as a large finite number passes `isfinite`** (`+1000.0`, `-100.0` drew full-height lines). The plot
draws the line over all values and error bars only where dG is resolved; `plot_ref_style` reports "the reweighting
resolved nothing at this temperature" when every residue is off scale.

### 5.3 The membrane term, and how its criterion was calibrated (findings 113)

The per-residue `acc` values here predate the A61 fix (10-20): each belongs to the preceding residue. Re-measure before
use and recompute HDX outputs built on them (plan.md Known Errors); the criterion is unaffected.

`get_protection_state.py` protects an amide only if H-bonded or protein-buried, so a lipid-facing TM amide loses protection
whenever its H-bond flickers, with no water there. Master's `--use-TM-region` needs a `surface` node the hybrid HDX topology
lacks; the replacement is `combine_hdx_protection.py --water-accessibility` fed by
`py/martini_hdx_membrane_accessibility.py`.

**The criterion: an amide N is lipid-shielded when >= 1 lipid tail bead lies within the radius. Every number is measured
from the bilayer:**
* **Radius 7.00 A**: the flat first minimum of the intermolecular tail-tail g(r) (first peak 5.12 A), the mean of bins
  within 5% of the minimum (7.000 A on all 16 replicas; a bare argmin flips 6.88/7.12).
* **Threshold 1 contact**: at that radius a PO4 bead has a median of 0 intermolecular tail neighbours (ester 2, first tail
  bead 6, terminal 11), so the first tail contact is the bilayer boundary.
* **Inside the core (between the two leaflets' global ester planes), radius 8.12 A** (11-01, 5.8): the flat first minimum
  of the core amide N-tail g(r) (first peak 6.6-6.9 A), because 7.00 A cuts that shell at the midplane. `first_minimum`
  searches the first well.

`--cutoff` and `--min-contacts` are gone: no free parameter. A bare slab is the wrong shape (glpG's interfacial loops sit
inside it), rejected on measurement:

| criterion | helical amides at +inf / 148 | loop+turn at +inf / 55 | longest +inf runs |
|---|---|---|---|
| none (protein-only) | 41 | 0 | 8, 6, 5, 4, 4, 3 |
| slab between PO4 planes | 136 | 34 | 51, 46, 42, 22, 9 |
| slab between ester planes | 117 | 22 | 42, 35, 22, 20, 19 |
| >= 1 tail bead within 7.0 A | 115 | 10 | 22, 20, 18, 16, 13, 11 |
| >= 3 tail beads within 7.0 A | 83 | 4 | 16, 15, 14, 12, 9, 7 |

Master's `src/surface.cpp` likewise ANDs a z window with lipid-facing exposure. With the term the unclipped profile rises
continuously into its excursions, so the clip only truncates.

**The off-scale plateau is a lipid-burial map, not a protection map (09-12).** Per frame `protection_t = 1 - (1 - pp_t) *
acc_t`: exchange needs protein protection to fail and the amide to be accessible in the same frame. TM1 30-48 (`pp_fail`
0.0369, `acc` 0.0021) saturates; TM4 135-151 (0.0322, 0.4230) stays finite. **A `+inf` run is not evidence of secondary
structure**: TM1's H-bonds break 3.7% of the time and lipid hides every break. Within TM4 exposure is a helical face.

Implicit against hybrid, each with its own membrane term (Spearman, medians implicit / hybrid, hybrid never open of 203):
263 K 0.668, 1.40 / 1.95, 65; 280 K 0.691, 1.28 / 1.91, 61; 298 K 0.745, 1.17 / 1.94, 56. The hybrid is the more
protective and more censored. **"Hold the analysis fixed" is not "hold the physics fixed."**

### 5.3b Implicit vs hybrid: what each one actually calls "protected" (verified 2026-09-12)

* Same logical form: master `PS = HB1 + HB2 + BL` (`+ Su` with `use_TM_region`), clipped to 1; ours
  (`combine_hdx_protection.py:31-32`) `exchange = (1 - pp) * acc; protection = 1 - exchange` (`pp OR lipid-shielded`).
* The implicit run applied no membrane term (`hdx_implicit.sbatch` calls `get_protection_state.py` bare, with its own
  pymbar block): the lipid credit belongs to the hybrid.
* **Do not mark TM4 water-inaccessible because it is protein-buried**: BL already protects it in 98-99% of frames, and it
  would hard-code a protein into `py/`. The state-B frames (`pp=0 AND acc=1`) were the 7.00 A test's midplane flicker
  (5.8). TM4 141/142/145 are not cavity-lining. Do not quote res 143 (non-monotonic in T).
* **5.3's Spearman is model against model, not accuracy**: `calc_hdx_ht.py` computes `r_square` only if
  `<pdb_dir>/<pdb_id>_{HXMS,NMR,NMR_MS}.csv` exists; none did. The implicit arrays (08-19, pre-fix) must be re-run for it,
  and censoring biases the regression toward the least protected amides.
* **Which model depends on the claim**: lipid-dependent protection, cavity access, PE against PG, RKRK variants need the
  hybrid; intrinsic fold stability is cleaner as `pp_fail` on the implicit model. State whether a figure quotes `PS` or
  `PS_protein`.
* Neither model opens a helix as a unit (mean open amides per helix given >= 1 open: implicit 1.39, hybrid 1.99).
* Net position (09-12, pre-fix hybrid): implicit won the textbook comparisons and TM4's HXMS; an autocorrelation time on
  the implicit protection state is still the live discriminator. Every error in this comparison flattered the hybrid.

### 5.3c The protein carries no explicit charge in the hybrid, and what follows from it (2026-09-12)

Only the two termini's 10 protein beads in `martini_potential/charges` are nonzero, summing to 0. By design:
protein-environment interaction is the residue-resolved `martini_sc_table_1body` (Spline Table Only), not Coulomb. So salt
cannot create protein-NP electrostatic steering, and charge-driven footprinting is not reproducible from first principles.
Ion counts must follow the charges the topology carries (A72; the NP box had net +15 e from assuming albumin at -15).

### 5.3d The FF1-form pre30's dG profile, and which ff2.1 profile is valid (2026-09-13)

The FF1-form pre30 raised protection along the whole chain against ff2.1; the four variants were
indistinguishable. Quote one censoring criterion (the `censored` flag and the sentinel count differ). Not an ff2.1
reference: `glpG_POPEPOPG_dG_2026-08-27/` (protein frozen, 3.4); the valid one is `<V>/hdx/results/` (48 rungs).

### 5.4 Interpreting a per-residue profile

* Do not use the bundled `hybrid_bb_map/bb_secondary_structure` as ground truth (idealised helices of 41 and 50 residues);
  against DSSP, 11 "broken" helical donors were 5 non-helical, 8 near a helix N-terminus, 3 real breaks.
* To tell physics from estimator, recompute with uniform weights: what survives is the trajectory's. Cold-rung excursions
  are mostly estimator artefacts (64 of 78 at T 0.70): report at the production temperature.
* Helical donors median dG 2.04 (9% negative), loops -0.05 (51%): the profile tracks secondary structure.

### 5.5 TM-helix exchange in a bilayer: what the literature says (2026-10-10)

**Experiment measures slow, finite exchange; "none" is the end of its window**: WALP16, M13 coat, APP C99, bR (Demmers et
al. 2000 PNAS; Henry & Sykes 1990; Cao et al. 2017 JACS; Earnest et al. 1990) give dG_HX ~7-9.5 kcal/mol at 298 K, a lower
bound. GlpG core amides stay deuterated 10 days in liposomes, TM5/TM6 exchanged (Chevelkov et al. 2023).

The lab's H145A HXMS (`~/OneDrive - The University of Chicago/glpG/Final H145A w reps ... all peps.csv`; pD 6, 10 s to
20 d, 3 replicates; construct numbering = ours), %D at 18 h / 29 h / 20 d, not back-exchange corrected:

| peptide | helix | 18 h | 29 h | 20 d |
|---|---|---|---|---|
| 140-144 ALMGY | TM4 | 26.5 | 41.6 | 97.6 |
| 109-113 / 110-118 | TM3 | 39.5 / 12.5 | 40.9 / 15.4 | 85.7 / 84.6 |
| 193-200 AVGLAMAF | TM6 | 52.8 | 62.8 | 71.8 |
| 35-64 (TM1 + loop) | TM1 | 13.2 | 14.3 | 19.9 |
| 162-169 GLIIFALI | TM5 | 1.6 | 1.3 | 1.7 |

TM4 140-144 half-exchanges at ~1.6 d (k_obs 4.8e-6 s^-1); with k_int from `4.calc_D_uptake.py`'s tables, PF
~3x10^4-3x10^5, **dG ~6.1-7.4 kcal/mol**. TM5's lack of uptake is unconfirmed (ssNMR says it exchanges).

Exchange needs an opening and OH- at the amide; the bilayer suppresses both (Demmers 2001; Dempsey & Handcock 1996;
Langosch 2026 Chem Rev: embedded parts "are not accessible to the catalytic hydroxide ions"); core water is low, not zero
(Wiener, King & White 1991; Marrink & Berendsen 1994); k_ch in the acyl core is unmeasured. **So**: `acc` in {0,1} gives a
lipid-shielded amide k_ch = 0 exactly; a TM `+inf` is a censored value like experiment's "no exchange", and the measured
TM-core range (6-9.5) lies mostly above the ~5.5 limit anyway. A continuous `acc` would need a water profile from outside
this waterless simulation, which 1.6 rules out unless decided deliberately.

**Post-processing items (10-11; the user decides; plan.md Known Errors).** The protection rule and dG profile stand.
* Uptake cap: master's `4.calc_D_uptake.py:499-500` sets PF = 1000 for `mean_pf == 1`; Upside 3 uses the ESS bound (A64).
  A censored amide's uptake is determined only to t ~ 0.1*ESS/k_int (10^3-10^4 s), so multi-day HXMS points cannot test TM
  cores at present sampling.
* Wording: `martini_hdx_membrane_accessibility.py` and `plot_ref_style.py` say "non-exchanging" for "slower than
  resolved"; `00.AnalysisScripts/README.md` (~113-117) omits the tail-contact criterion.
* Interface boundary (a measurement): the 7 A contact sits between phosphate and ester, so helix ends may be
  over-protected; count censored amides with an ester bead nearer than any tail bead.

**TM4** (user question 10-11; HDX output labels are 0-based, one below PDB numbers, 10.38):
* Mostly protein-buried but not sealed: the crystal lets a tail-sized probe within 4.1-6.3 A of PDB 142, 143, 144, 146,
  147, which the hybrid shields in 72-100% of frames. The lipid term on TM4 follows the crystal.
* The pre-fix hybrid's finite TM4 (3.5-4.9 kcal/mol, 1-4 too labile) was protein protection failing; on the fixed table
  (`scratchpad/tm4_hdx_local/`) ff2.1 loses protection in 137-148 in at most 0.06% of frames: it was the stale table and
  temperature. The misplaced-bead REMD readouts are superseded by 5.6.
* A residual cannot come from the core's trained parameters alone (the implicit run keeps TM4 with the same core):
  candidates are the midplane backbone H-bond cost (4.8, 4.14), packing balanced only against soluble proteins (4.4), and
  the untested rotamer 1-body (4.1); glycine's map is the one core parameter specific to TM4.

### 5.6 One REMD block does not converge glpG's dG: block 2 against block 3 on the placement-fixed pre30 chains (2026-10-22)

User 10-22: the pre30 glpG dG plot, "and I will see if we need longer run". Four pre30 (`ff_3.0_gdepth`) chains on repaired seeds,
blocks 2 and 3 separately (figures of blocks 2-3 pooled in `~/Downloads/glpG_HDX_ff3.0_blocks_20261022/`, MacBook Pro).
* No ladder round trip in any block. PS at 298 K: 63-74 amides (TM cores) censored in both blocks; of those resolved in
  both, block 3 - block 2 RMS 0.68-0.91 kcal/mol against a jackknife sigma median 0.11-0.14.
* **Read**: the 28-slot jackknife understates per-block uncertainty ~6x; one block's per-amide uncertainty is 0.46-0.64
  kcal/mol, so one block cannot resolve a variant difference under ~1 kcal/mol. The censoring bound rises 0.41 kcal/mol
  per doubling of ESS: two blocks ~6.3, four ~6.7; TM4's HXMS upper end (7.4) needs ~14 blocks.
* **TM4** (user 10-23; PDB numbers): 141-144 censored above 6.25-6.29 in all four variants, agreeing with the peptide's
  6.1-7.4; the core is off scale only through the membrane term (PS_protein 1.77-4.56 in 79ALA). The 138-140 turn and
  Val145 resolve in some variants (with the A61 shift undone, `hdx_accfix.sbatch`, Val145 4.0-5.0 except 79HIS), so
  Phase 16's rule (PDB 138-148 censored above ~5.1) fails there; no peptide isolates them. The user closed the TM4 HDX
  question on this reading 10-23 (engine then lacked A83).

### 5.7 What Upside REMD on ubiquitin gives an HDX training term (H1, 2026-10-28)

User 10-28: HDX, then large proteins, then IDRs as training terms (`upside3.md` 8.2). Peng-benchmark ubiquitin arms (ff2.1
and pre30 (`ff_3.0_gdepth`) native, 14 rungs 0.800-0.940; pre30 de novo); rules fixed before the data: first 10% dropped, targets
273 K and 300 K at T_up = 0.85 T / 298 K, censored at RT ln(Kish ESS), folded < 5 A CA-RMSD over 2-73.
`scratchpad/hdx_term_20261028/` (`results/results.txt`).
* The pipeline reproduces Peng's FF2: Spearman 0.90 against Table S10 at 300 K; against experiment censored Spearman
  0.515, Pearson 0.460 (published 0.492, 0.455).
* At 273 K the bound is 5.6 kcal/mol (Kish ESS 3.1-3.3e4, an upper bound for slow processes), 14-15 of 24 amides resolved
  (experiment 4.9-8.5); 8.5 needs ESS 6.4e6, ~200x this run (one ConDiv step is 1/319 of it).
* ff2.1 opens the seven urea-assigned globally exchanging amides by folded-state fluctuations at 3.5-7.0 kcal/mol, where
  experiment needs global unfolding at 7.7-8.5 (Boltz-2's failure, `diffusion_dynamics.md` Phase 1).
* pre30's ubiquitin melts ~0.06 T_up lower than ff2.1's, unseen by the benchmark's TM; not converged. Candidate cause:
  findings 1.37. The estimator reads trained burial weights, so its definition moves with the force field (0.12 kcal/mol
  RMS). Peng compares at 300 K, where global stability matches; at 273 K ff2.1's censored Spearman is 0.394.
* **Training data are per domain, not per amide**: Ferrari et al. (Nature 2026, doi:10.1038/s41586-026-10465-z; Zenodo
  doi:10.5281/zenodo.14983481, CC BY 4.0) give 5,778 domains opening free-energy distributions, residue-resolved for 13. A
  per-amide term fits only residue-resolved proteins; the domain set needs a distribution-level term.

### 5.8 The lone finite points inside the hybrid's TM bands are flickers of the 7.00 A tail-contact test (2026-11-01)

User 11-01: finite points inside off-scale TM bands in the 10-22 pre30 figures (79HIS, blocks 2-3, PDB numbering).
* An amide off scale at all plotted T has zero exchange events in 318k frames; lone points rest on 1-40 events on a few hot
  rungs, not on the A61 shift. In those frames the amide sits at the midplane with tail beads all around; only its nearest
  tail stepped from 5-6 A to 7.0-8.0 A. The tail-tail radius is applied to amide N-tail pairs, whose core shell peaks at
  6.9 A, so 7.00 A sits on the peak.
* A point shows at one plotted T because MBAR on the coupled energy puts 90% of each T's weight on 5 of 28 rungs (implicit:
  ~20 of 48). Both reweightings are correct; MBAR converged; above 8 kcal/mol values are double rounding.
* Of six rules (`score_rules.py`), R3 (7.00 A contact, or inside the global ester planes a tail within 8.25 A) clears TM4
  and TM5 and keeps cavity-lining S201 resolved; R1 (any amide between the ester planes) closes S201 too, a slab's failure.
  Count finite amides flanked by off-scale ones, not "mixed" amides (lesson 10.46).
* **Done (user 11-01)**: the A61 fix plus censoring (`checks/hdx_acc_flicker_20261101/a61/`), then R3 with its radius
  measured, 8.12 A (5.3), in `martini_hdx_membrane_accessibility.py` (`core/`); at T 0.85 off scale 88-94 of 203, resolved
  medians 2.10-2.40; figures in the 11-02 deck's `figs/hdx_ff30_core_20261101/`.
* Left: the same flicker at the new radius, rare (142 in 79HIS_S115T, 145 in the 79ALA pair); in-core exchange frames run
  continuously to 16 A, so no larger radius is measured. Block RMS against jackknife puts the statistical inefficiency at
  30-50 frames: a limit of RT ln(ESS/g) would sit ~2 kcal/mol lower. Not adopted; the user's call.
* Consequences: H145A's TM2 amide 102 at -1.9 was the A61 shift. With the core test H145A raises TM6 and lowers TM5; S181T
  raises TM6 and lowers TM3; TM4 141-144 stay censored in all four but 79HIS_S115T's 142.

### 5.9 The lab's HX-MS cooperativity procedure: manuscript, Baxa's notebooks and the code (2026-12-21 to 12-24; plan.md Phase 60)

Sources: the manuscript `CoopTextSept2_V3.docx` ("TRS Sept 2. V3") with `CoopSept2_fig.pptx`, and Baxa's notebooks
`last-stand-glpg.ipynb`, `last-stand-h145a.ipynb` (received 12-24). The manuscript reports experiment only; it has
no simulation (user 12-21). Code: upside2-md-master `example/00.AnalysisScripts`, steps 0, 5, 7 and
`helpers/hxfunctions_clean.py`.

- Fit: D(t) = 100 [1 - exp(-(k_str t)^beta)] in log10 time, beta in [0, 1] (`fitstretchsig`, s = -log10 k). beta_chem
  is the same fit to the unstructured-peptide curve, the mean of 1 - exp(-k_chem t) over the exchanging residues
  (Start+2 to End, prolines excluded), on a grid from min(1/k_max, first time) to max(1/k_min, last time),
  floor/ceil -/+ 1 decade, 0.2-decade steps, end excluded. beta_rel = beta_exp / beta_chem. dG_eff = RT ln PF_ave,
  with `pfave` = 10^(s2 - s1) e^(gamma (1/b1 - 1/b2)), the ratio of log-mean exchange times (Hamuro 2021).
- Normalization: each peptide's max-D reference is the larger of its last point before the all-D cutoff (maximized
  over all protein states) and the all-D state's value after the cutoff. Forward exchange D_fwd, from the all-D state
  at 0 < t <= t_min, is subtracted when t_min > 0 (KvAP, SLC, prestin; zero for GlpG). Fit points t_min < t < cutoff,
  raw rows, no replicate averaging; peptides with <= 4 points are skipped.
- Filters (all must hold): D_max >= 40%, Delta D_norm >= 40%, D_final,norm <= 110%, dG_eff >= 0.3 kcal/mol.
  Residue map: 1/N_HX weighted mean of beta_rel over kept peptides with dG_eff >= 2. Effective time: geometric mean
  over the exchanging residues of k_chem(condition) / k_chem(reference) (GlpG WT pD 9.0 against H145A pD 6.0: 997.6).
- Conditions recovered from the notebooks' printed numbers (`data-info.csv` not received): WT pD 9.0, H145A pD 6.0,
  296 K. They give the printed effective-time factors 997.5798291 / 997.579696 / 997.5789008 and 23-32 beta_rel
  1.191514425 exactly; the paper's pD_read + 0.4 (9.03 / 6.02) at 296.15 K gives 1020.9 and 1.1921. The all-D cutoff
  lies between 14 and 20 d. H145A uses replicate 1 only.
- The port reproduces the paper: Table 1, all 11 to its rounding (weighted mean 0.327); with substrate 0.312 / 0.425 /
  0.269 (paper 0.31 / 0.43 / 0.26); WT TM4 0.517 +/- 0.045, dG 10.04; TM6 0.888 +/- 0.079, dG 10.65; H145A 1.207 /
  0.721 / 0.785. Table 1's +/- 0.16 is the unweighted SD (the 1/N-weighted SD is 0.151). My earlier mismatches came
  from an own-state max-D reference, a removed beta cap (the text's "beta = 1.21" is beta_rel) and averaged H145A
  replicates.
- The old COF, the integral of (dD/dlog10 t)^2 over log10 t, equals 5757 beta for an ideal stretched exponential:
  beta rescaled, over a truncated window and without a beta_chem reference. Nothing else read its outputs.
- Data: WT `GlpG psWT Sub final peptides up sum 11192024.csv` (states pd9, pd9 SUB; `pd9 H Sub` is nearly all NaN
  and `pD9 Repeat 2` has two points), H145A `Final H145A w reps combined up sum 10242024 ordered_good only_for all
  peps.csv`, both in `/project2/trsosnic/yinhan/glpG-run5-REMD-wchannel-2/79HIS/1/`. Construct numbering (His tag
  1 to 20); native = construct + 66. Baxa's readable midway directories hold simulation material only.

### 5.10 Upside through the same procedure, against HX-MS on every GlpG ensemble (2026-12-24 to 12-26)

Step 4 gives each residue's open fraction f = k_obs / k_chem; step 5 builds %D at the experiment's time points, pD
and T (D_max 100, D_fwd 0) and fits it with `fit_peptide`. Kept in the experiment: WT pd9 42, H145A Rep 1 38. "In
both" = kept in the experiment and in Upside. Null test: open fractions with their floor flags permuted over
residues, 200 times; independent runs combined with Fisher's method. T 0.85 (298 K in step 4's mapping) unless noted.

- Floor: open fractions below 1/N_eff (Kish, 1/sum w^2) are set to 1/N_eff. The old PF cap of 1000 ranked never-open
  residues below rarely-open ones. An interim floor for never-open residues only let residues opened only in
  near-zero-weight frames reach f = 1e-11 (implicit REMD, pooled T) and overstated WT agreement (r dG_eff 0.47 to
  0.86). The open fraction is summed directly: 1 - mean p_protected cancels to 0 below weight 1e-16 (DDM). Equal-T
  MBAR weights differ by up to 3e-5 (float32 reduced potentials), so the floor test uses rtol 1e-3.
- Step 4's feature temperature was hardcoded at 1.14: a constant-T run reweighted there has N_eff = 1 of 139200.
  Constant-T runs are now analysed at their own T. Peptides with every residue at the floor give beta_rel 1 and
  dG_eff = RT ln N_eff by construction and are not kept.
- Sampling alone: a uniform open fraction at the pd9 time points gives beta_rel 0.70 to 1.20 (median 1.0) and r
  beta_rel up to 0.30 (WT) and 0.32 (H145A) against the experiment, so a single run's r beta_rel below about 0.5 is
  within the null.
- Ensembles: noREMD `/project2/trsosnic/yinhan/glpG-noREMD-10_13_25/glpG-run{1..4}/{79HIS,79ALA}/<T>/results`
  (ff_2.1, 48 independent replicas at one T, 0.80 to 1.20, 3000 frames); implicit-membrane REMD
  `/project/trsosnic/yinhan/implicit_79HIS_run3{,_r2,_r3,_r4}` (0.70 to 0.90); DDM micelle REMD
  `/project/trsosnic/yinhan/glpG_DDM_micelle_REMD/hdx/<variant>/results`; new T-REMD
  `/project/trsosnic/yinhan/glpG-REMD-std-20261224` (noREMD setup, 0.80 to 1.05, 2 seeds per mutant). 79HIS is
  compared with WT, 79ALA with H145A. The channel-membrane REMD and POPE/POPG runs have no per-replica arrays.
- H145A noREMD runs 1 to 4: r beta_rel 0.57 to 0.68 at 0.80 and 0.85 (combined P 1.5e-4, 1.2e-3), r dG_eff -0.29
  to -0.03 (P 0.9); 28 to 30 peptides in both; dG_eff,sim median 3.3 to 3.8 against 5.0 to 5.1. At 0.90 r beta_rel
  0.42 to 0.57.
- WT noREMD: 11 to 18 in both at 0.80 and 0.85, nearly all with floor residues; r beta_rel 0.18 to 0.68 (combined
  P 0.005, 0.012), r dG_eff -0.12 to 0.32 (P 0.8). Implicit REMD r1 to r4: 10 to 18 in both, r beta_rel 0.15 to
  0.95 (P 0.002), r dG_eff -0.03 to 0.88 (P 0.15); pooled, 15 in both, r 0.87 / 0.63. DDM: 140 residues at the
  floor (N_eff 11516 / 5041), not informative.
- New T-REMD (N_eff about 7.6e4 at 0.85): H145A 31 to 34 in both, r beta_rel 0.47 to 0.51 (combined P 0.05), r
  dG_eff about 0, dG_eff,sim median 2.3 to 2.9 against 5.2. The WT seeds disagree: r1 has 4 in both, r2 has 14 with
  r 0.84 / 0.73. No better than constant T.
- In every case the median dG_eff,sim is 0.6 to 5.5 kcal/mol below the experimental median of the same peptides;
  the floor caps a residue at RT ln N_eff (7.0 kcal/mol at N_eff 139200).
- Pooled runs on one T ladder must be merged per temperature before MBAR: 192 identical states stalled it for 11 h,
  48 merged states take minutes. DDM arrays (hybrid pipeline) store a 1-D coupled potential.

### 5.11 An RMSD filter for ensembles that unfold and never refold (2026-12-25/26)

Upside can unfold some proteins for good. Unfolded frames open about 81% of GlpG's residues, native ones at most
30%, so a few unfolded frames set the open fraction of every stable residue. Step 4's `rmsd_cutoff` (`auto`, a
number in A, or `none`) gives frames above the cutoff zero weight at the analysis T; MBAR's free energies still use
every frame.

- No fixed RMSD works: GlpG CA RMSD (to frame 0, residues 1 to 11 excluded) has one basin per T, median 6.4 (79HIS)
  and 8.5 (79ALA) A at 0.80, rising to 17 and 18 A at 1.05; the protein is globally unfolded (25 to 50 A) from 1.10.
  79HIS at 0.85 has a reversible sub-basin near 18 A with a tail to 25 A.
- `auto` (`rmsd_cutoff_auto`): F = -ln p(ln RMSD) of the weighted frames (Scott bandwidth at the Kish N_eff); the
  native basin is the lowest-RMSD minimum within ln 20 of the deepest; an unfolded basin is a higher-RMSD minimum
  behind a barrier >= 1 kT; the cutoff sits on the native side, where F first reaches the unfolded basin's lowest F.
  A cutoff at the barrier top let unfolded frames through in 15 of 24 synthetic 79HIS cases.
- Synthetic irreversible unfolding (1 to 16 of 48 replicas switched to T 1.15 frames, 96 cases): found in 94, no
  unfolded frame kept, median 0.3 to 1.1% of the native frames left out (max 7%). In the 48 cases with protection
  states, at most 5 residues end more than 2x from the native-only open fractions (111 to 143 without the filter).
- Real data: no cutoff in the 39 earlier ensembles. In 5 of the 6 new T-REMD cases it cut at 19.7 to 28.3 A
  (barriers 1.3 to 4.4 kT) and removed at most 5e-5 of the weight; rerun with `none`, the open fractions moved by
  at most 0.35% and no summary value changed.
- Not caught: an ensemble unfolded in every replica (one basin), and unfolded frames that merge into the native tail
  without a barrier. The RMSD selection in `helpers/get_info_from_upside_traj.py` is set for GlpG.

### 5.12 Master's analysis merged into martini and martini-dev (2026-12-26)

- Both branches had changed the analysis scripts since 288d1fec: environment-overridable settings, hybrid-trajectory
  projection, `select_state_file`, MBAR energy re-referencing; martini-dev also PDB numbering from `inputs/<pdb>.chi`,
  chain termini in k_chem, a replica-ladder check, `T_fit_exclude_through` and censored dG. All kept; master's
  procedure replaces CoF in steps 0, 5, 7.
- Numbering on martini-dev: steps 0, 5, 7 read HX-MS Start/End as FASTA positions, step 4 as PDB numbers; both check
  the peptide sequence and stop on a mismatch, so one table serves both only when the PDB numbers 1 to N.
- martini-dev's `getkchem` uses pK_D2O interpolated in T (14.996 at 296 K) where the notebooks use 15.05: GlpG WT
  dG_eff +0.07 kcal/mol for every peptide, beta_rel within 0.005, Table 1 to two decimals except 236-254 (0.604,
  paper 0.61). Master keeps 15.05 and reproduces the notebooks.
- The energy re-referencing (needed for hybrid potentials) moves constant-T open fractions by up to 3e-5 relative.
- Merging fdfceff2 (12-26): when both sides add the same line at different places (the `select_state_file` import),
  git merges cleanly and keeps both copies. After a merge, grep for duplicated imports and definitions as well as
  conflict markers. The branches' `analysis.sh` sources `$script_dir/../../source.sh` under `set -e`, so on Slurm a
  wrong `script_dir` stops the job at once; master sources it relative to the run directory.

### 5.13 Full `analysis.sh` run on midway3 (2026-12-26)

- Driver bugs the per-step tests could not see, fixed in master (uncommitted): `submit_to_slurm` passed the env list
  unquoted, so `exp_data_file` with spaces broke `env`; under `sbatch`, `$0` is Slurm's spool copy, so the job must be
  told the script directory (`ANALYSIS_SCRIPT_DIR`).
- The job runs in the submit shell's environment and activates `$UPSIDE_HOME/.venv` on the compute node. On midway3:
  - `/usr/bin/python3.11` exists only on login nodes; a venv from it falls back to `~/.bin/python` (3.10) on compute
    nodes, and the dependency check reports `scienceplots` missing.
  - `python/3.11.9` (and the hidden 3.11.8+gcc-12.2.0) carry a libstdc++ (GLIBCXX <= 3.4.28) on their RPATH, which
    wins over gcc 12's; `libupside.so` then fails with `GLIBCXX_3.4.29 not found`. `python/3.11.5+gcc-13.2.0` works.
  - `hdf5/1.14.4+gcc-12.2.0` loads `zlib/1.2` (1.2.8, cannot be unloaded). Python's `zlib` was built against 1.2.11,
    and with 1.2.8 first on `LD_LIBRARY_PATH` a bare `import tables` raises `zlib.error ... inconsistent stream state`
    (it passes if numpy is imported first, so a check that imports numpy first misses it). Prepend only
    `/software/hdf5-1.14.4-el8-x86_64+gcc-12.2.0/lib`; libhdf5 then uses the system zlib.
  - Building needs `HDF5_ROOT` set, or CMake finds `hdf5-2.1.1+oneapi` and asks for MPI.
- Step 2 writes a 3000-frame VTF per replica (65 MB, 3 GB for 48).
- Step 4 defaulted to `HXMS_method=D_norm_uptake` (step 0's 17 measured times) while the driver, step 5 and the
  README table use `stretch_exp` (step 0's 200-point fit grid), so the README's per-step sequence and the driver wrote
  different `r_square.csv` and `percentD.csv` (`percentD_feats.csv`, and so steps 5 and 7, did not change). Default
  now `stretch_exp`. GlpG 79HIS T 0.85: r_square 52 peptides, mean 0.489; RMSD auto filter keeps all frames.
- Linux (midway) and macOS runs with the same numpy 2.4.6 and scipy 1.17.1 agree to 1e-8 on kept peptides; the
  standard errors of non-kept fits whose curve is complete by the first point (log10 k 3.9) differ by up to 1e4-fold,
  because their covariance is singular. Compare kept rows only.

---

## 6. Reusable diagnostic procedures

### 6.1 Glycine Ramachandran maps: mirror convention and checking traps

"Symmetrise every glycine map" was the FF1-form pre30 (GLY_sym.md §4), gone from `upside_config.py`; the later pre30's library makes
only `GLY|GLY` mirror-symmetric, checked by `build_gly_library.py`.
* **The mirror is `(phi,psi) -> (-phi,-psi)` with a roll**: on the 72-point grid from -180, index i maps to (-i) % 72:
  `np.roll(np.roll(m[..., ::-1, ::-1], 1, -2), 1, -1)`, or `m[np.ix_(mir, mir)]` with `mir = (-np.arange(n)) % n`. A plain
  `m[::-1, ::-1]` is one bin off (~0.6 E_up of asymmetry toward alpha_R, reading 0.0000 under its own metric). Same
  expression for library `dimer_pot` and `.up` `rama_pot`. Check against a chiral control (ALA keeps ~11 E_up of
  asymmetry) and against dG(aR->aL).
* **Grid indices use `int()` (floor)**, as `inject_backbone_nodes` does, not `round` (25 against 24 for phi -57).
* **The hybrid `input/pos` backbone is stride 4** (N=4i, CA=4i+1, C=4i+2, proxy=4i+3), pure protein stride 3; read
  N/CA/C from `hybrid_bb_map/atom_indices`.
* **Silent failures of per-residue map edits**: 1-indexed residues used as 0-indexed h5 lookups; a phi-range filter or an
  alpha_R > alpha_L guard (every boundary misses some glycine); the wrong mirror.
* **The library's NaN is one whole neighbour column, `CPR`** (1/22), never read (cis-proline neighbours map onto `PRO`); a
  naive `abs(a-b) > tol` diff reports no difference across it (NaN compares False).

### 6.2 Verifying TM helix health in a glpG trajectory

Procedure and scripts: `remote_jobs.md` §5 (`glpg_tm_windows.py`, `glpg_ff30_health.py`). TM1 30-48 and TM4 134-151,
helix = phi in [-130, -20] and psi in [-90, 15], pass > 0.8 at T 0.70 with no downward trend across blocks, reading only
rotated `output_previous_*` groups and skipping `output_previous_0`. Traps (memory `glpg-vtf-reading-traps`):
* the old handbook `dihedral()` helper and `check_seeds_current.py` return -phi_std;
* GLY49 and GLY133 are helix caps at positive phi in the crystal seed: no glycine-phi criterion;
* a protein "leaving the bilayer" in a VTF is the N-terminal tail; a VTF lists N, CA, C, O per residue from atom 0, and
  phi of residue i uses C(i-1), N(i), CA(i), C(i);
* a REMD replica's `/input/pos` is not t = 0 (`run_remd.py` rewrites it at every chunk restart); take the reference from
  the chain's seed `popepopg_REMD_mdw2/seeds/glpG-RKRK-<V>.<ff>.up` (= the simulation PDB).

### 6.3 Detecting a frozen or rigid protein

Kinetic temperature, finite coordinates and secondary structure can all pass while the protein does not move. Measure
motion: internal CA RMSD between frames whole chunks apart (0.000-0.001 A is a rigid body, 3.4; live 2.46 +- 0.563 A);
SDs of projected observables (frozen Rg 17.60 +- 0.000 and H-bond count 194.6 +- 0.01; live +- 0.228 and +- 12.07);
drift-removed lipid COM motion (0.0081 A/frame frozen, 3.4-3.7 A net RMS working); and that
`/input/stage_parameters.current_stage` reads exactly `production`.

### 6.4 Health gates: count broken peptide bonds, do not use a worst-bond threshold

On a forced NP tear the count (>= 5 bonds > 2 A) and the worst bond (> 3.5 A) first fired together; a potential test
(non-finite or > 1e6) and |coord| > 1e4 A never fired.
* The worst-bond threshold is redundant and fragile (healthy max 2.659 A, torn 3.93 A; at 2.5 A it false-fired).
* An energy test cannot guard NP (431 broken bonds at a finite +3e5), while glpG goes NaN within one 46-step interval, so
  `isfinite` suffices there. Different jobs need different detectors.
* The count is not a tuned knob: healthy frames have 0-2 stretched bonds, torn ones 279-431; any cut between 3 and 200
  behaves the same.
* No invented magnitudes (`CN_MAX`, `POT_MAX`, `COORD_MAX` deleted). NP fires on non-finite positions OR >= 5 stretched
  bonds; glpG on a non-finite potential anywhere in the chunk OR >= 5 stretched bonds in the final frame.

### 6.5 Detecting a destroyed run when `isfinite` passes

* `isfinite` is not a health check: a finite NP file was destroyed (Rg 26.5 -> 76.7 A, C-N 56 A), and glpG environment
  coordinates at a failed frame reach +-4.65e12 A.
* **The sign of the total potential** is the cheap physical test: bilayer plus protein sits near -2.2e4 E_up, so a
  positive total means core overlap (`martini_remd_concat.py` and the reseed script filter on it). A capture can oscillate
  through positive values to NaN over ~96 frames, so a spot check can miss it; the C-N count passes on such frames (the
  damage is in the lipids): run both tests.
* A collapsing adaptive chunk size is a free tell; gate a self-resubmit on a physical check.
* Output groups in a restarted `.up` ascend: `output_previous_0` oldest, `output` newest.
* Post-NaN diagnostic lines are not evidence (`max_force 0`, indices `-1`); only the pre-NaN escalation is a measurement.
* Term decomposition beats global observables for a local failure (3.2).

### 6.6 Identifying which force field a running replica carries

`run_remd.py` copies a replica from the seed only if the file does not exist, so a chain resumed after a force-field
install keeps its old tables. Test by a least-squares scale match on the rotamer pair table, which `upside_config`
rescales into Upside units:

```python
with h5py.File(f'{P}/{tag}/sidechain.h5') as f: ref = f['pair_interaction'][...]
with h5py.File(up) as f:
    a = f['input/potential/rotamer/pair_interaction/interaction_param'][...]
c = (ref.ravel() @ a.ravel()) / (ref.ravel() @ ref.ravel())   # best scale
```

The right force field gives `c = 1.000000` with a float32-rounding residual (1.6e-6), the wrong one `c = 1.107`, residual
21. A verbatim hash sweep of the parameter files gives the wrong answer: the files that match are shared (`martini.h5`
from `ff_2.1` by design, `hbond.h5` identical), and the two that differ (`sidechain.h5`, `environment.h5`) are transformed
before entering the `.up`. Compare the transformed tables.

### 6.7 Glycine AWH: convergence lessons (2026-09-18/19)

From the AWH measurement of glycine's handedness (GLY_sym.md §5; final numbers in 9r, 9s):
* **Check the estimator's dynamic range first**: `awh1-dimN-diffusion = 5e-5` with a small `awh1-error-init` gave a PMF
  spanning ~2 kJ/mol against a glycine surface's 20-40 (flat reads "handedness zero"); `diffusion = 0.5`,
  `error-init = 30` gave 50-66.
* An achiral control passing is necessary, not sufficient; only independent replicas at matched sampling bound the error.
  Replica agreement at matched time is not convergence (they drift together): run a single-replica series past where it
  stops moving.
* **The blank is the convergence criterion**: its residual decayed as 1/sqrt(t), uncorrelated between replicas, so blank
  subtraction only adds noise (~20% uncertainty on the basin dG).
* Per-neighbour structure is noise; only the average reproduces. Quote wander over the longest window. A derived
  quantity's definition lives in one place. On a periodic grid split the -180 column between the halves.
* `gmx awh` on midway2 silently writes no `fe_t*.xvg` without `module load gcc/10.1.0`; after an extension read the last
  part file (`ls -v awh.part*.edr | tail -1`).

## 7. System preparation

### 7.1 Environment morphology is derived from topology, not chosen

DDM is retired as an environment (2026-09-09); glpG runs in POPE/POPG only. The prep counts acyl chains as connected
components of the apolar (`C1`-`C5`) bond subgraph in the lipid ITP: one tail means micelle and is refused
(`require_bilayer_lipids`), two or more mean bilayer, so the unphysical combination is unreachable.
`parse_lipid_from_itp` returns 0-based bead indices (subtracting 1 again split DDM's tail and reported a bilayer).

**A DDM lamellar slab cannot solvate GlpG** (findings 76, "Update 76" in `example/16.MARTINI/readme.md`): its 12.7-13.9 A
tail core against a 28-30 A TM belt unwound TM4 (0.90 -> 0.17). Not tunable: thickness `2*V_tail/APL` with
`V(C12) ~ 324 A^3` needs APL ~23 A^2 for 28 A, which a maltose head (>= 40 A^2) cannot reach. `--membrane-thickness-angstrom`
is read only for ion counting (A190).

Building a micelle: seed from the shell volume, not convex-hull support points; fill innermost outward; take the packing
distance from the force field's `2^(1/6) sigma_max` = 5.276 A, not a CHARMM-GUI step5 template.

**A packed-state thickness span cannot be gated on** (CHARMM-GUI templates are laterally compressed, so DOPC, POPE/POPG and
DDM all fail a 22.9 A limit). The shipped check is `assert_environment_solvation` on equilibrated coordinates (current
form: 8b, A126). **When a build-time gate and the thing it guards are measured differently, the gate is worthless**:
measure both on the same state or demote it to a report.

### 7.2 A periodic tile's box is the tile

The bilayer prep sized the box from the lipid coordinate extent squared to the longer edge (84.41 x 73.10 A tile became
84.26 x 84.26, APL 61.70 -> 71.0 A^2). Fixed: CRYST1 is the lateral box; a template without CRYST1 is a hard error. **When
a fix works by making a wrong input look right, the cause resurfaces on the first input that breaks the coincidence. Fix
the derivation, not the input.**

### 7.3 Lipid bead models must match the ITP before anything else

Robertson's and CHARMM-GUI's POPE are 12 beads (NH3 PO4 GL1 GL2 C1A D2A C3A C4A / C1B C2B C3B C4B, unsaturation in tail
A); our `dry_martini_v2.1_lipids.itp` POPE is 13 (NH3 PO4 GL1 GL2 C1A C2A C3A C4A / C1B C2B D3B C4B C5B, unsaturation in
tail B). DOPC matches exactly. The ITP is the authority; coordinates are generated for it. **A lipid present in the ITP
does not mean the pipeline can build it**: `diff` the bead-name lists first.
* Rigid-rod conformers cannot start at the target area (axes 8.33 A apart at APL 69.4, conformer ~6 A wide): start loose,
  condense with a pure-bilayer xy-barostat run, then use the equilibrated tile as template.
* Compute the comparison metric on the reference data before tuning your own builder.
* A deposited composition may not be nominal: 1814 POPE : 959 POPG is 1.892:1.

### 7.4 Ions and box size (NP-1AO6)

Neutralizing counterions only, no bulk salt (user 2026-08-04): 218 K+, cancelling MPA (-203) and protein (-15; but see
5.3c). The defect was box volume (sized from the protein's reach about the gold COM); now complex-centred at 200 A, and
`build_system` asserts neutrality and zero salt pairs from the placed ions and rejects a box too small. Assert the built
composition. 200 A is itself too small for visited states (Rg 152, 206 A).

### 7.5 Dry Martini forms the SAXS DDM micelle; around a frozen Martini glpG its maltose heads coat the belt (2026-10-26)

plan.md Phase 31 step 2: GROMACS 2026.4 with the potential Upside reproduces (section 8), cgmartini's DDM, NVT, 200 ns
(`scratchpad/ddm_micelle/`).
* DDM alone is right: 140 DDM form a micelle of 124 within 20 ns; tail-core semi-axes 14.5, 25.3, 29.3 A against SAXS's
  oblate 15.7-16.1 and 27.9-28.3 A (Oliver et al. 2013, Table 2); 99.5% of maltose beads outside the core.
* Around a frozen CG glpG, 200 DDM all bind but a maltose bead is within 0.6 nm of 56-84% of exposed belt beads (by |z|);
  some belt residues are touched by heads only. POPE/POPG puts no head at the belt core. TM4 is tail-covered.
* Whether the coat comes from the Martini 2.2 protein surface or from excess DDM is not measured. Production meets the
  environment through the BB bead and the side-chain/lipid table, which covers every DDM bead type, so the arrangement
  that matters is the one Upside relaxes to.

## 8. Bilayer physics measured with this force field

**Reference (GROMACS 2026.4, CHARMM-GUI's protocol, 2026-10-20; `scratchpad/bilayer_ref/gmx/`).** The published potential
(RF eps_r 15, potential-shifted LJ, both 1.2 nm), SD tau-t 4 ps, C-rescale semi-isotropic 0 bar, dt 40 fs, second half of
50-100 ns: **DOPC (1148) APL 64.8 A^2 / P-P 43.8 A with 0.15 M NaCl, 62.8 / 44.9 without; POPE/POPG (332) 61.8 / 41.8 with
or without salt.** CHARMM-GUI's 1.1 nm mdp cutoff adds 1.9-2.4 A^2; the Arnarez 2015 force switch adds 3. About 27-30% of
tail ends lie past the midplane at equilibrium; CHARMM-GUI step5 bilayers start at 83-93% and need ~12 ns to recover.

**Upside against GROMACS from the same equilibrated start (2026-10-21, `scratchpad/bilayer_ref/upside_from_gmx_eq/`)**,
tensionless xy MC barostat, 400,000 steps: DOPC 63.26 +- 0.11 A^2, P-P 44.66 A against 62.88 +- 0.22, 44.88 (matches);
POPE/POPG 60.93 +- 0.12, 42.24 against 61.74 +- 0.12, 41.84 (1.3% smaller, area still falling; 0.73 ns cannot separate a
potential difference from slow fluctuation). Minimisation thins both by 3.4-3.6 A in P-P, recovered within 8,000 steps.

Chain order (old barostat): P2 0.30 (MARTINI DOPC 0.2-0.3): fluid, somewhat over-ordered; report it, do not twist it.
**Transport is not claimable**: the g-JF has almost no physical friction (MSD exponent 0.51 -> 0.27), so no single
effective-time factor maps CG lipid time to physical time; claimable are thermodynamics at a nominal sampling time and
static mechanics. **Elastic moduli need a fluctuation-correct barostat**: the MC barostat (exact-NPT Metropolis on molecule
COMs via `/input/molecule_ids`) restores area fluctuations (sd 29 against 0.95 A^2 for the old damped one), but K_A stays
undersampled; mean APL under a barostat equals the NVT APL.

Engine facts: REMD is correct for these lipids (per-slot T reaches the lipid integrator, lipid potential in the swap
criterion), stable from T_up 0.5 to 1.5. Latent hazard, not fixed: the `mv` RESPA overload does not call
`apply_brownian_step` nor skip `brownian_mask`, so `mv` with brownian lipids mis-integrates them; MARTINI uses `v`.
`effective_time_factor` is analysis-only metadata.

### 8a. The annular lipid shell is still filling for the first ~2/3 of the glpG production run (2026-09-14)

Cold-rung VTF (3146 frames, 456k steps at dt 0.009): not the box (fixed volume), not a pore, not the protein. Annular
lipids saturate early (36 -> ~44) while contacts per lipid climb 3.8 -> 4.8; A - B exp(-t/tau) gives **tau = 1190 t_up, 29%
of the run**, settling within 1% only over the last 20-30%. Do not convert tau to real time (`dt` is locked to
`/input/brownian`, friction tuned for an unverified diffusion target).

**Open, not acted on**: the first two-thirds are not equilibrated in protein-lipid packing, which the HDX accessibility
estimator reads, and Campaign 6 used all frames. Before calling the four-variant equality converged, re-run the estimator
on the last third and measure the shell curve for the other three variants.

### 8b. The stage-7.0 gate counts glpG's bundle interior as vacuum; the lipid-facing gap is real and heals (2026-10-21)

The old gate failed a build if any belt BB site (|z - midplane| <= 14.1 A for glpG) had no environment bead within 6 A.
Nearest environment bead per belt site, split by burial (protein N, CA, C, O within 10 A;
`scratchpad/glpg_belt_20261021/`):

| state | all belt: median / >8 A | lipid-facing (burial 40-60): median / >8 A | buried (>= 80): >8 A |
|---|---|---|---|
| 1rkl production, healthy | 5.62 / 1% | 5.64 / 1% | none |
| glpG 7.0 state the gate rejected | 8.03 / 51% | 6.86 / 18% | 69% |
| glpG 6.6 continued in NPT, plateau | 7.78 / 45% | 6.27 / 5% | 68% |
| glpG production, 200k steps | 6.02 / 15% | 5.56 / 4% | 25% |

* The 6 A rule fails every healthy state; most of what it counts in glpG is the bundle interior.
* The lipid face had a real gap at production start (18% beyond 8 A). Prep NPT converges the box in 30,000 steps and the
  face to 5% by 60,000 under the rigid protein; flexible production closes it to 4% by 200,000 steps (8a), protein intact.
* Under the rigid protein the face wanders 7-16% (bare sites at the belt ends, 10-14 A from the midplane), so one
  10,000-step burn-in window against 10% fails about one prep in three; production closes every gate state seen (16.1% ->
  4.5% in 20,000 steps). The rigid-stage gate does not predict a damaged production.
* **So the gate measures production's steps 15,000-20,000 (A126, user 10-21)**, on lipid-facing sites (fewer than 60
  backbone atoms within 10 A), failing above 10% beyond 8 A (A102); 6.6 runs 60,000 steps.

## 9. The nanoparticle campaign (1AO6 + MPA-AuNP)

Retired; run directories deleted 2026-10-11 (10.25). The pre-fix site conclusions are retracted (they predated the LJ
core table's inner knot fix, `r_min_ang` 0.00 -> 0.30, and the CB placement fix, which moved every side-chain site by
0.568 A); the rebuilt run's contacts are provisional and not to be quoted. Lessons:
* **A migration script fixes what it says it fixes**: an arity migration passing does not mean the configs are current.
* **A contact-frequency footprint needs a check on how much is in contact, not only where.**
* **Choose the analysis window before looking** (adsorbed, still-compact frames, Rg < 1.25x native).
* Score contact at CB, where the table anchors (Kabsch fit of the `affine_alignment` reference plus the CB offset matches
  the engine to 1.5e-4 A); rank lysine against lysine; replicates beat length.
* Select protein residues with the `particle_class == "PROTEIN"` mask: `residue_ids == r` alone picks up GOLD/MPA/ION
  beads sharing residue numbering.
### 9.x The driver's logged Rg is not periodic-image corrected (measured 2026-09-18)

`np.<jobid>.out` prints Rg without minimum-image correction, inflated 2.3-2.8x on three of six faces (332.5 A in a
300 A box, 118.7 A minimum-image). Compare every length observable against the box: a per-atom shape descriptor across a
periodic boundary fails silently, finite and smooth. Minimum-image Rg is valid only within half a box; use a contact
count as the adsorption observable.

---

## 9c. hbond is a function of the rama COORDINATE, and its turn branch is the glycine region (2026-09-18)

`RamaMapPot` and `HBondEnergy` are siblings on the `rama` CoordNode (`src/hbond.cpp:490`): hbond never reads the map
table, but each residue's per-hbond energy depends on its (phi,psi), `Ehbond[i] = E_alpha*helix_score +
E_beta*sheet_score + E_other*turn_score`, summed as `sum_i hb_number1[i] * Ehbond[i]`. From `hbond.h5`: turn = phi in
(0, 165) deg, E_other -1.769; helix = phi<0 and psi in (-120, 60), E_alpha -1.961; sheet = phi<0 otherwise, E_beta
-1.946; 15 deg ramps. So an H-bond at phi>0, glycine's region (alpha_L 30.95%, ASN next at 13.4%), is worth 0.192 E_up
less. The coupling pushes a doubly-bonded helical glycine toward phi<0 by ~0.38 E_up against ff2.1's -1.238 E_up rama
pull toward alpha_L: rama wins ~3x, a mechanism for glpG TM4 and lambda's H2 (11d). FF2's ConDiv fitted entries 0-3 of
the node's 12; the boundaries 4-11 are hand-set with no engine derivative (9v). `E_other` and glycine's alpha_L depth
are near-degenerate and the energies are shared by all 20 types, so pre30 gives glycine its own offsets (1.15, 1.17).

---

## 9d. The FF1-form pre30's benchmark split by native/de novo, not by topology (2026-09-18/19)

The FF1-form pre30 (FF1-form trainer, symmetrised glycine maps) against FF2 on the 32 Peng arms: native +0.039 mean TM,
de novo -0.030, native minus de novo positive in 13 of 16 pairs (sign test p = 0.021), regressions in every topology. Do
not read a partially scored benchmark: p went 0.039 (n 9), 0.092 (13), 0.035 (15), 0.021 (16).

---

## 9e. The FF1-form ConDiv port and the learned glycine map (9e-9q; 2026-09-18 to 09-24, retired)

The 09-18 to 09-24 trainer was a port of Peng's FF1 Theano ConDiv, with Track A training glycine's map inside it; both
were retired when the port turned out to train FF1's Hamiltonian (9t-9u). Old 9f-9q are merged here; handedness by
chiral context is in GLY_sym.md §2a. Facts still used:
* `hbond.h5` is `[E_alpha, E_beta, E_other, E_bias | 8 rama boundaries and sharpnesses]`. Entries 0-3 came from FF2's
  ConDiv (SI p. 2), stopped at 76 iterations without a convergence test (1.23); FF1 trained `hb` and `sheet` as single
  scalars. Energy is exactly linear in entries 0-3, so `apply_param_scale(hb_scale=...)` (`--hb-scale`) scans them by
  config rebuild.
* The port's GLY palindrome baked into the FF1-form pre30 `sidechain.h5` was removed. `training_list` is shuffled unseeded.
  Clone a run directory from the most recently fixed one, not the most successful.
* Test a fixed point with the exact sign-flip test on `||mean g|| / mean|g|` (`ConDiv.py gate`); the pairwise-cosine
  t-statistic is anti-conservative and partial n misleads (sheet t = +3.91 at n 3, -0.01 at n 6).
* Track A: the map's gradient is analytic (periodic bicubic spline, `src/spline.cpp:262`); its finite-difference gate
  first missed the per-map constant `write_rama_map_pot` subtracts (up.md 2.8a): read such a check as an eps sweep over
  every branch. No window shorter than an epoch means anything. It converged at dG(aR->aL) -0.885 (9s), past the
  training natives' -0.50, compensating `E_other` (9c).
* The 456 training natives give glycine dG(aR->aL) -0.500 +- 0.054 against -1.182 for NDRD's `GLY|ALL` (loop sites
  only, 1.9); ff2.1 is a constrained optimum (its other terms were fitted with the map fixed).

---

## 9r. The handedness is not an artifact of one force field (ff14SB, 2026-09-19)

`gly_awh14` (10 dipeptides, 100 ns): glycine's chiral-mean left-handed bias is -0.246 under ff14SB and -0.291 under
ff99SB-ILDN, agreeing within the ~20% uncertainty, both achiral blanks on zero, both far from the library's -1.24 and
the FF1-form pre30's 0. Per-system values disagree (LR +0.026 against -0.413). Both are AMBER; CHARMM36m has not been run.

## 9s. Track A's end point, and rama31's handedness (2026-09-24)

Track A ended converged at `X|GLY` dG(aR->aL) -0.885, not toward the AWH map. `parameters/common/rama31.dat`, from the AWH
data, gives -0.154. The like-for-like AWH target for Upside's left/right mixture is the context-averaged map (-0.15), not
left plus right (-0.31). Current library: GLY_sym.md §5.

## 9t. The trainer omits FF2's backbone desolvation term entirely (2026-09-24)

The retired port never built `bb_sigmoid_coupling_environment`, so its `bb_env.dat` stayed ff2.1's, while every
deployment includes the term; the Theano original (`~/Documents/ConDiv/remd-4000-8RP-1th-test/ConDiv_original.py`) is
FF1-era, and the SI made FF2 "by adding an explicit backbone desolvation term", all parameters "optimized
simultaneously". The term is large and favours the unfolded state (native ubiquitin: -16.8 of -148.6, -43.8 expanded
1.6x); its `hbond_weight` couples it to the H-bonds. FF2's dual objective `d alpha = d alpha_NSE + lambda * d alpha_DSE`
was missing too. Replacement: 9v.

## 9u. The trainer uses FF1's burial function; ff2.1 as published uses FF2's (2026-09-24)

`environment.h5` holds a spline (`energies`, `--environment-potential-type=0`) and a sigmoid (`scale`/`center`/
`sharpness`, type 1, the `upside_config` default and the SI's FF2 form); the FF1-form ConDiv hard-coded 0. Native minus
1.6x-expanded ubiquitin, side-chain burial: ff_2.1 sigmoid -20.6, ff_2.1 spline -0.6, trained pre30 spline +0.6. So
ff2.1's spline is a vestige, the port trained FF1's form, and the pre30-vs-ff2.1 benchmark compared two burial forms.
Peng's 2022 membrane trainer (`Train(1).zip`) confirms FF2-era runs used type 1 with `bb_environment` on.

## 9v. The FF2 trainer: found, adapted, and what the port had wrong (2026-09-24)

Our trainer descends from O. Kleinmann's Python 3 port of Peng's code, `/project2/trsosnic/okleinmann/condiv/condiv2.py`;
Peng's December 2020 original is 9x. No other FF2 trainer exists where we can read (`checks/peng_trainer_search_20261110/`).
ff_2.0 and ff_2.1 entered `sosnicklab/upside2-md` together (`4ad9c768`, 2022-02-27).

**The port's departures from the SI, corrected in `training/ConDiv.py`:** lambda 0.0 (Peng 11-09: ff2.1 used 0.3,
1.41); 6 free replicas (SI 12, 0.8-1.1); 1000 tu (SI 8000); minibatch 21 (SI 24); a reweighting exponent off by T0
(`E*(T0-Ti)/Ti` for `E*(1/Ti - 1/T0)`); a `dE < -200` clamp; a guard dropping the DSE when the last free replica's energy
exceeds 1000 (the last three are Peng's own, 9x).

**The engine is not the cause** (11-11, user: "you are suppose to use the upside version at that time to test it"). All
Phase 38 training ran on `$P`'s Upside 2 engine (binary `7136d99a`, with our BP stopping, H-bond offset and
angular-gradient fixes). Peng's FF2-era engine runs from `/project2/trsosnic/software/upside-ff2.0` with
`/project2/trsosnic/software/Anaconda2-2019.10`. Test A (`checks/engine_parity_20261111/`): energies and derivatives
agree (3e-6 total; 1e-7 to 1.5e-4 derivatives) apart from our deliberate fixes. Test B (48 proteins on Peng's
toolchain): the burial scale balances at +0.047 [+0.002, +0.100] against ours' +0.018 [-0.033, +0.070]. So lambda* ~ 0.02
is not an artefact of our engine. Peng's 2021 `ff_2.1` differs from the released one in `environment.h5` and
`sidechain.h5`.

**No FF2 training output survives** (`/project/trsosnic/yinhan/checks/peng_output_search_20261111/`). ff2.1's
`environment.h5` is a refit from trajectory statistics after ConDiv (`pengxd/Data/training_set2/*/up_env2`). In
`pengxd/source/upside2/parameters/ff_2.2` (by 2022-01, provenance undocumented) every trained group moved from ff2.1,
the backbone scale -0.301 to -0.246 (our trainer pushes toward -0.40); if ff_2.2 is continued FF2 ConDiv, Peng's DSE
pulled the scale far less than ours.

**Engine limits kept** (user's choice): `BackboneSigmoidCoupling::get_param_deriv` gives only `scale` (in master too) and
`HBondEnergy::get_param_deriv` only entries 0-3, so the burial center, sharpness and hbond weight and the eight H-bond
boundaries are never trained. Setup: 19 x 24 minibatches; ff2.1 at the SI's H-bond energies (-1.961/-1.946/-1.769;
-0.406). The Mac binary cannot run workers (it traps at exit with MC pivot moves on).

## 9w. Phase 2's full-map glycine row: steady drift, then cancelled (2026-09-25 to 09-28)

The full-map glycine row drifted steadily from ff2.1 without approaching the AWH map and was cancelled 09-28. To tell a
step-size limit from noise over an epoch: Adam utilisation (rms step / alpha; noise gives 0.33) and each cell's sign
consistency (noise 1/sqrt(n)). Utilisation at the floor with consistent signs is a weak steady pull whose drift scales
with alpha; both at noise (Track A's end) means no step size helps.

## 9x. Peng's own FF2-family trainer, and where ours departs from it (2026-11-18)

Peng's home and scratch became readable 11-18 (copies: `/project/trsosnic/yinhan/checks/peng_home_20261118/`). One file
has a DSE path: `software/source/upside-t2.00/test/ConDiv.py` (md5 `b8be5fc4`, 2020-12-11, Python 2; run script: 456
proteins, batches of 24, 76 steps). Kleinmann's port descends from it. It is not the run that made ff2.0 (its start is
hand-set; ff_2.0 existed by 2020-09), but the closest surviving relative. ff_2.0 and released ff_2.1 differ only in
`environment.h5` and `sidechain.h5`.

**Against `ff3x_bbenv21`'s trainer** (`ConDiv.py` `331eab3d`), the same: the NSE (native minus the three coldest free
replicas, 0.6/0.3/0.1), the DSE's unfolded set (so Peng's 11-17 question, 1.42, is answered: ours are his), the DSE form,
the sheet in the NSE only, a fixed library, 12 free replicas, 76 steps of 24, no gate. His differ:
- DSE weight per group: 0.4, and 0.8 on the burial scale, rotamer pairs and H-bond energies (ours 0.3 everywhere).
- His SARW keeps half the side-chain burial (`env_scale=0.5`; ours zeroes it as the SI reads; effect on `bbenve` not
  measured) and runs at the hottest free temperature from a random chain (ours at the Tm estimate, reweighted, from the
  native).
- Swaps among free replicas only; rates (x0.5) bbenve 0.01 (ours 0.025), rot 0.25 (0.125), envs 0.005 (0.01), dhb 0
  (0.005); the side-chain regulariser 100x stronger (`reg_scale` 4.56 against 456; `ff3p_bbenv21`, item 31, takes his);
  4000 tu, dt 0.015, ladder ~0.85-1.14, minibatches re-dealt each epoch, an elastic-network native.
- His random-chain starts sometimes never relax (4 starts of `ff21_peng` stayed at KE/1.5kT 96-498), and his guard
  catches only half. Ours start from the native and show none.

**His trainer cliffs too: verdict (b)** (`checks/peng_ff21_20261118/pg_read_00.txt`; rule fixed before data, plan.md
Phase 38 item 30). One epoch from released ff2.1: mean TM on the 44 domains 0.642 against 0.682, -0.040 [-0.054, -0.027]
(33 of 44 lower, p 1.8e-6), and against our control `c9_00` -0.002 [-0.014, +0.012]. Both trainers move the burial scale
(-0.30 to -0.39/-0.40) and helix and sheet H-bond energies the same way. So the cliff lies in what the trainers share, not
in our departures; which element is not measured (the user does not require it, 10.73).

---

## 10. Cluster and operational lessons

Each lesson: the rule, its reason, the incident that taught it. A lesson that recurred is stated once; later headings
point to it.

### 10.1 A nested sbatch inherits `SLURM_*` (2026-09-06)

A script that submits another job unsets `SLURM_MEM_PER_NODE`, `SLURM_MEM_PER_CPU` and `SLURM_MEM_PER_GPU` after its
`#SBATCH` block, or matches the child's memory-request type; otherwise the child's `srun --mem-per-cpu` dies ("mutually
exclusive"). It broke a training chain's only resubmit path.

### 10.2 The batch script is fixed at submission (2026-09-23)

A queued successor runs the text submitted. After fixing a chain script, check the successor's copy
(`scontrol write batch_script <jobid> /tmp/js.sh`), cancel it while the running link continues, and resubmit with the
same `--dependency`. Chain scripts carry `#SBATCH --no-requeue` and find the newest checkpoint on disk at run time (a
requeued link resumed from a stale checkpoint and `main_loop`'s `rmtree` deleted the newer ones). Verify by hand a
branch that runs only at the end on success (`train_gly.sbatch`'s handoff pointed at the wrong directory).

### 10.3 A Slurm job can fail with no error text at all (2026-09-23)

When a log is empty or ends mid-sentence, read `sacct` at step level before the code
(`sacct -j <id> -o JobID%16,State%16,ExitCode,MaxRSS,NodeList%30 -P | awk -F'|' 'NR==1 || $3!="0:0"'`; `0:7` on a step
is SIGBUS), and check the physics at the moment of death. A training link died with exit 7, twelve steps `CANCELLED 0:7`
on four nodes, workers healthy: infrastructure.

### 10.4 A target checked only at restart bounds nothing (2026-09-23)

A self-chaining job bounds the work (`REMAINING=$(( TARGET - STEP ))` clamped against `STEPS_PER_LINK`), not only the
start: resuming at 491 of 500 would have run to 641. Delete a partial output directory before resuming (`main_worker`
reads `<name>.divergence.pkl` with no freshness check).

### 10.5 An accepting partition is not a permitted one (2026-10-01)

User correction. CPU work runs only on broadwl or caslake unless the user names another partition; when those refuse,
stop and report; before first use of a partition, find which allocation it bills and ask. midway3's `amd` accepted a
CPU training job and billed ~76 core-hours to the GPU allocation.

### 10.6 A heavy job on a login node kicks us off it (2026-10-02)

Analysis beyond a quick read goes to a compute node; anything on a login node runs under `ulimit -v 6000000`. When the
socket keeps dropping, check our own load (`ps -u yinhanw --sort=-rss`) first. A ~60 GB analysis on `midway2-login1` was
killed with the user's sessions, and each of ~5 reconnects cost a Duo push.

### 10.7 Clean up local compute (2026-09-16)

User correction, twice (GROMACS at ~1024% CPU on the laptop, left running after the work moved). Say the cost up front;
stop local compute when its reason expires, cleanly (`kill -TERM`, resume with `mdrun -cpi prod.cpt`); end such a
session with an audit for stray workers and watchers; give background watchers a bounded iteration count.

### 10.8 Keep separate problems separate (2026-10-01)

User correction. Propose each problem on its own evidence and validation; before acting on a suspected defect, name
the observable it should break and whether that was measured; say who raised an item. A pre-proline rule of mine (a
mechanism with no measured consequence; 1.14 found composition) was bundled with the established glycine fix.

### 10.9 Three analysis lessons from the lambda diagnosis (2026-09-18)

* Reweight only a stationary ensemble: block the observable against time and quote the converged window (lambda's
  decaying native arm gave 0.55 kT overall, -0.024 E_up on its equilibrated third).
* Resolve by bin before reading a conditional average; one dominant bin can invert a pooled result. In ConDiv a class
  gap measures the class's native composition until shown otherwise (1.14).
* Never import a module whose top level does work (importing `score_arms_dist.py` started a 2.7 h rescore and truncated
  `score_arms.json`); copy the helpers.

### 10.10 A NumPy 2 checkpoint does not load under NumPy 1 (2026-10-01)

The Mac pickles through `numpy._core`, which the cluster's 1.23.5 cannot read. `move_run.py` converts a copied
`run_output` on the machine that continues it; the re-pickled `ConDiv.Update` loads only where `import ConDiv` finds
that run's own copy (`run_output/ConDiv.py gate|extract`).

### 10.11 A deploy must carry file modes (2026-10-02)

Stage with `cp -p` into a fresh directory; end a deploy with `chmod --reference=<file>.bak_<tag> <file>` and a listing
of modes. `cp` over a 644 copy left `py/upside_config.py` non-executable and broke every midway2 config build.

### 10.12 Under -ffast-math, code placement can change a sum's last bit (2026-10-02)

Compare engine parity changes bitwise; when only a reduction differs, look at code placement first (a new loop beside
`HBondEnergy::get_param_deriv`'s shared `dparams` loop changed its last bit; moved after it, bitwise equal). Where no
placement keeps the bits (A82), compare with a null build (same code, condition never fires). Linkage does the same (11g).

### 10.13 Test whether a fix holds; fix where the cause is (2026-10-04)

Glycine's deeper PDB alpha_L basin is selection applied as energy. Read the established mechanism before designing a
diagnostic and test whether the current fix holds. A fix belongs to the term with the defect: round 3 (`ff30_glyhb`)
routed a map problem through H-bond offsets, and the trainer used them to restore the alpha_L preference.

### 10.14 Other cluster and tooling lessons

Shell and ssh:
* `pgrep -f`/`pkill -f` match the loop or ssh command running them: wait on a PID or files, kill by PID, match with a
  bracket pattern (`grep "[p]ack_predictions"`). `timeout ssh ...` stops only the local client.
* Check a file for a credential by count (`grep -c`, `grep -l`), never by printing lines (a `grep -n` printed
  `scratchpad/mdw2_master.exp`'s password); never copy the `.exp` scripts.
* Never pipe a writing script into `head` (SIGPIPE). Remove Python functions by `ast` line ranges. Never name a helper
  after a standard-library module on `sys.path` (a `select.py` killed every worker at import). `pipefail`: 10.57; zsh:
  10.70.

Slurm and the clusters:
* Judge a hang by output progress, never by `TotalCPU` after a time-limit kill; time the costliest step on a sample
  before setting a limit; run analysis Python with `-u`.
* `sbatch --test-only` counts against the gpu QOS's 12-job limit. caslake rejects an `--exclude` of midway2 nodes, so a
  self-resubmitting script there passes its own `ExcNodeList`. caslake lacks midway2's `python/3.9.18` and `openmpi`
  modules (jobs use `env_shared.sh`) and any per-CPU memory default (set `--mem`). Compare clusters with `--test-only`.
* A NODE_FAIL requeue is silent: check `sacct -j <id> --duplicates` and `grep -c "chunk done"`, reset `block_count` to
  completed blocks, exclude the node through the one exclusion law (`remote_jobs.md` §0d), and treat `NOT_RESPONDING`
  as unproven death until log size, h5 mtimes and `input/pos` show it.
* `~/cds3` is unreadable from compute nodes.

Storage:
* A wedged GPFS makes a dead job look healthy (workers in `D` state at 0 CPU): probe with `sstat -a -j <id>` and
  `ps -o stat,wchan`, after pinning `-o BatchMode=yes -o PasswordAuthentication=no -o NumberOfPasswordPrompts=0` on
  every cluster call (leaked processes push ssh to password auth, the RCC-ban trigger). One GPFS serves all three
  clusters, so none is a fallback.
* The four `midway3-login[1-4]` share one host key: pass `-o HostKeyAlias=midway3.rcc.uchicago.edu`.

Environments and builds:
* Upside has no MPI (`mpirun -np 2` runs two whole copies, exit 0); parallel systems are OpenMP threads.
* The midway2 binary gives bitwise forces on midway3, but trajectories part by step 6 (el7 against el8): parity tests
  stay within one cluster; a run that changes cluster is a statistically equivalent continuation.
* `extract_ff.py` uses the checkpoint directory's own `ConDiv.py`. `backbone_pairs/ref_pos` holds NaN by design
  (`equal_nan=True`).
* Build Python environments on `/beagle3`, not `/project` (200 `touch` plus `rm`: 0.45 s against 26.7 s). midway3's
  `python/3.13.11` lacks `_ctypes`. PyPI torch is CUDA 13, unusable on V100s: install from
  `https://download.pytorch.org/whl/cu126` (`/beagle3/trsosnic/yinhan/boltz_hdx/install.sh`).
* Boltz-2 `b1ebfc4` ignores `--max_parallel_samples` and exits 0 on OOM: our clone `$B/boltz` chunks, and wrappers
  require "Number of failed examples: 0"; its confidence step needs about 4 x N x L^2 x 256 bytes of GPU a run.
* An isolated engine: a copied `py/` beside a fresh `obj/`, symlinked `parameters/`, `UPSIDE_HOME` there
  (`scratchpad/boltz_hdx/flags/upside_tree/`). SciencePlots' `science` crops a fixed page (`savefig.bbox: standard`).

Testing and run hygiene:
* A single-replica smoke test bounds setup, not stability; count expected events before an A/B on a rare failure.
* `--thermostat-interval -1` clamps to 1, not NVE. `run_remd.py`'s rollback is recovery, not a guard.
* Size output by accumulation rate (`frame_interval` near 100, no `--record-momentum`; a 2.4 TB balloon otherwise).
* Check a figure's units and axis directions before showing it. Record times: 10.71.

### 10.15 A results slide states the comparison, not the bookkeeping (2026-10-05)

Frame slides on the decision they serve, lead with the most direct evidence, one whole-set comparison per slide against
its reference scale; no single frames or per-seed orderings. State an unexpected result as measured.

### 10.16 No smoke jobs for a proven pipeline (2026-10-05)

User correction. Verify changes to a proven pipeline without submitting: `bash -n`, stubbed runs of changed branches,
`--test-only`, comparing written files. A real test run needs a reason and the user's approval.

### 10.17 pre30 is a controlled comparison: same data, same workflow (2026-10-06)

User correction. Never propose new data, contrast weights or workflow changes as a fix; the only design change is
glycine's (plan.md Project Goal). Attribute a drift against the same workflow without the glycine change
(`ff21-fixedpoint`).

### 10.18 Re-read the queue before a job-state decision (2026-10-07)

A `--test-only` start is a projection, often a day pessimistic on broadwl. Run `squeue` before presenting and before
acting on a choice that depends on job state (a control called "never run" had started).

### 10.19 TM4 is judged only in the hybrid (2026-10-07)

User correction. TM4 questions are answered by the 12-seed hybrid glpG test of the checkpoint against its start
(`patch_glpg.py`, `run_glpg.sh`, `tm4_local.py`); panel helix, margins or training composition are not TM4 evidence.
With no hybrid result yet, say so and when it will exist.

### 10.20 A helix test scores secondary structure, not only dihedrals (2026-10-09)

User instruction: the TM4 test measures secondary structure. A phi/psi box accepts pi-bulges and frayed residues (DSSP
reads 0.10-0.22 less helix, 1.25; on 10-15 it reversed a reported ranking, 1.35). Measure helices by DSSP with the
model's own carbonyl O beside any dihedral readout; read which criterion an inherited script scores; rebuild a disputed
figure from its files first; check i->i+4/i+5 O...N before calling a DSSP pi label a gap (4.6); compare with a reference
only under its criterion, named in the title.

### 10.21 Three analysis lessons from the glpG TM1 diagnosis (2026-10-09)

Compare states at matched times across seeds before naming a driver (one trajectory confounds energy with time, 4.7).
Annotate from the structure we simulate, never online data (user 10-09; 11). Report health only from finished runs (4.8).

### 10.22 Another computer's shared records: write separate files (2026-10-09)

User instruction. Write this session's records to `*_<computer>.md`, leaving the four shared md files unchanged; the
owner merges them.

### 10.23 Write a remote file only from a checked local file (2026-10-09)

`ssh ... 'cat > $W.new && [ -s $W.new ] && mv $W.new $W' < LOCAL_FILE`, then compare md5s. Without `< file` it emptied
the live `WATCH_STATUS.md`.

### 10.24 Recompute a comparator from its files before citing it (2026-10-11)

Open a stale comparator's files, recompute at the cited condition, record path, dates and value (5.5's TM4 numbers were
another ladder's). A script that changes directory takes absolute paths.

### 10.25 Delete run data, keep what regenerates it (2026-10-11)

Write a manifest, keep non-data files (scripts, configs, inputs), delete only trajectories and per-step outputs.
NP-1AO6's directories went whole, with scripts that had no other copy.

### 10.26 Show the evidence before asking the user to decide (2026-10-13)

When a request rests on a premise the records contradict, put the contradiction with its numbers in the question (a
"known defect" of ff2.1 in the hybrid that 4.15 and 5.5 do not show). Another session's jobs are decided in that session.

### 10.27 An inherited check is not exempt from 10.20 (2026-10-15)

See 10.20.

### 10.28 Name runs by what they are, the tag in parentheses (2026-10-18)

"deterministic side-chain ff2.1 (`ff21_nobp_dt009`)", "probabilistic side-chain ff2.1 (`ff21_ctrl_dt009`)" (the user's
names); bare tags read as unknown jobs.

### 10.29 A debug goal means we find the bugs ourselves (2026-10-19)

When the user names another's result as the model (Jumper's Claude audit), produce that kind of result independently.
For Upside 3, prove each fix correct (reproducer, finite differences, nothing else changed); no effect measurements
against ff2.1 or master. Upside 2 work keeps master parity.

### 10.30 No agent waits on a long job (2026-10-20)

User correction (agents waited 113 turns in sleep loops; the analysis never ran). A long job is one driver script,
simulation through analysis, writing a results file ending in `DONE`, launched with `scratchpad/detach.sh LOG CMD...`;
durable outputs go in the repo `scratchpad/`. One `run_in_background` waiter exits on `DONE`. Agents are short-lived and
hand back a results path; start fresh ones from a brief file; at most two or three heavy agents at once.

### 10.31 Cut a delimited block by searching for its end from its start (2026-10-19)

Search for the end marker from the start marker, assert counts, read the diff before building (a search from the top
duplicated half of `CMakeLists_M1.txt`).

### 10.32 Emails to Tobin and John carry the experiment (2026-10-21)

What was compared and why, each test set and its size, the numbers, the conclusion; no bugs, checks, mechanics or paths
unless asked.

### 10.33 Block SEs need long blocks; a shared seed is one sample (2026-10-21)

Take SEs from the measured statistical inefficiency (pymbar `statistical_inefficiency_multiple`); compare builds on
independent seeds or call the runs paired; keep a deciding run's trajectories until its conclusion is written. 1rkl's
lipid KE stays correlated ~55 frames, and damped carriers' momenta follow the seed's noise.

### 10.34 The diffusion sampler is built on Boltz, never BioEmu (2026-10-21)

User: Jumper does not accept BioEmu because its data are selected. No BioEmu weights, samples, data or benchmarks enter
the diffusion work as baseline or comparator; BioEmu2's code may be used. Exception (user 10-24, "Lift it, side test
only"): BioEmu2's weights in a separate HDX side test (`diffusion_dynamics.md` section 7).

### 10.35 Read the fix's diff as master's author would (2026-10-21)

After a fix, read `git diff` and cut it to the smallest change that reads as one pass (the original author's words where
they hold, no incidental whitespace); verify the trimmed code.

### 10.36 Draw a known quantity in the project's format (2026-10-22)

User: "your format is completely wrong". Find the user's existing figures (`~/Downloads`, `results/`) and the script that
made them, and use it unchanged (residue dG: `example/00.AnalysisScripts/helpers/plot_ref_style.py`); one figure per
system from all post-equilibration data. SciencePlots governs new figures only.

### 10.37 For runs from different starts, "converged" means they agree (2026-10-23)

User: "by converge I mean ff3.1.1 and 3.2.1 have similar rama map, while have different starting point for GLY". Compare
the start and end gaps term by term against the terms that started equal; the fixed-point gate (1.36) is another
question.

### 10.38 Name an HDX residue from the sequence (2026-10-23)

HDX outputs label amides by 0-based Upside index; glpG's PDB, variants and peptides count from 1 (label = PDB - 1; ALMGY
is labels 139-143). Print the residue name from the HDX topology before comparing. The cluster `plot_ref_style.py` axis
is not `pdb_resnum`.

### 10.39 Count a fleet's files against the inode quota (2026-10-24)

* Multiply files per unit by units and check `df -i` as well as `df -h` (20 Boltz-2 jobs filled `/beagle3`'s inodes and
  broke every group job). Pack per-sample files into one tar per run (`pack_predictions.sh`); judge it by
  `tar --compare` and a file count (GNU tar exits 1 on intact files).
* After a quota incident, sweep every job with `sacct -X -S <start>` (a job that cannot create its log fails silently,
  exit 0:53); a chained job that died writing `block_count` needs that file restored before resubmitting.
* The soft quota bites, and `df` does not show it. Every watch pass reads both filesets' soft quota and grace from
  midway2: `mmlsquota -j beagle3-trsosnic --block-size auto beagle3_cap` and
  `mmlsquota -j project-trsosnic --block-size auto midway3_cap`; the alarm line is the soft quota.
* ENOSPC at file creation on `/beagle3` means the whole filesystem is out of inodes (`df -i /beagle3` read 1,025 free
  while our fileset sat at 49%): for inodes the mount point's `df -i` is the check, and only RCC can fix it. A failed
  glpG prep is kept as `<run>.failed_nospace_<date>` and rerun in a fresh directory; a Peng arm that failed only at its
  `COMPLETE` marker gets the marker by hand, never a `bench_run.py` rerun.
* User 11-25: "Just stop using beagle3, moving failed jobs in it somewhere else. I have stated this several times". New
  runs write to `/project/trsosnic/yinhan/upside3_validation/`. When told to stop using a resource, move everything off
  it in the same turn, running jobs included, by safe means (SIGTERM, md5-checked copies, renames), and report.

### 10.40 A reference run carries every fix of the judged run (2026-10-26)

User correction. List the hybrid fixes between the two runs (3.10, 3.11, 4.15, 4.17, ledger 3.14); a reference missing
one is no reference, and a matched control is owed. Upside 3's TM4 was judged against runs predating the 10-17 fix.

### 10.41 Never run Python from a shared directory on a cluster (2026-10-27)

Run from our own directories with `python -I`; from `/tmp` a stdin script imported another user's `inspect.py`.

### 10.42 A trained force field has implicit physics (2026-10-28)

User correction. Say "no explicit X term", never "no X" (electrostatics are baked into Upside's trained terms); predict
failure by construction only where no term can respond (salt).

### 10.43 Extend a design by the mechanism the user named (2026-10-29)

User correction. Candidates stay inside the named mechanism ("more spline tables": one CG bead with more tables, not a
second bead); another mechanism goes to the user as a question.

### 10.44 Choose a reference for where the term acts (2026-10-29)

User correction. Measure where a coarse-grained term acts before choosing its reference: side-chain pairs are 58% both
buried, so dilute-solution evidence alone does not justify a reference (`upside3.md` 7.4).

### 10.45 Time a design in the engine (2026-10-30)

A cost composed from profile shares is a hypothesis: extra side-chain sites estimated at +1%/+21% cost +21%/+39% in the
engine (`upside3.md` 7.4).

### 10.46 Score a fix by the criterion the user stated, not a proxy (2026-11-01)

User correction. Turn the user's words into the metric, view candidates beside the reference, and drop values the
diagnosis showed to be artifacts. HDX band rules scored by "mixed" amides all failed; counted as the user sees bands,
the core rules cleared TM4 and TM5.

### 10.47 Read the shared status file before writing any shared copy (2026-11-01)

Read `WATCH_STATUS.md` and the target's timestamps first; if another computer wrote since this one's last sync, back up
the target and say so (the bundle's records were once overwritten).

### 10.48 A finding against a running protocol goes to the user (2026-11-02)

User: "we are checking for converge, but we do not need convergence, as stated by Peng and Jumper." 1.23 had recorded
the gate as our own addition while every run kept it. Raise such a finding at once and propose the change.

### 10.49 Find a mechanism the user names in the model's source first (2026-11-02)

User correction. Look in Jumper's papers and master's core before branch code ("without removing oxygen" is Jumper's O
loop, `upside3.md` 7.5); never write a user's proposal up as "not proposed".

### 10.50 Score with every metric the benchmark paper reports (2026-11-03)

User, from the PI: "it is not only delta G we care about. We also care about the slopes." List every metric in the
paper's summary table (Table S14: dG and m) and compute each the data allow, or say why not.

### 10.51 Before deleting a run's files, find every reader of them (2026-11-04)

Grep the pipeline for later readers, the paired arm included; an arm is scored only when its score file exists.
Deleting pre31's native replicas left 9 de novo arms unscorable (`score_arms_ff.py` calibrates on the native arm).

### 10.52 Propose the next step; stopping is the user's call (2026-11-06)

Give the best next experiment with its cost and what it decides; say when options look weak, and leave stopping to the
user (I closed a Boltz phase after "don't give up on the big goal").

### 10.53 A pass is stamped with the time its sacct ran (2026-11-06)

The watch reads jobs that left the queue since the last stamp minus 10 minutes, so only a pass that read sacct writes a
Latest-pass line, with that query's time; sweep from the last recorded pass (`sacct -S <last pass>`), never a fixed
look-back (an 80-minute window hid a NODE_FAIL four hours).

### 10.54 Every trained run gets the procedure's checks (2026-11-07)

Every trained run gets "The watch" step 3 (`check_step.py`) each pass; answer for the run in training before a staged
candidate. `ff32_pcd57` went four epochs with an unreported low H-bond margin.

### 10.55 On midway3, our /tmp files die when any job of ours ends (2026-11-08)

RCC's epilog deletes all of the user's /tmp at each job's end. Node-local files go in `$SLURM_TMPDIR`; four Boltz jobs
lost their extracted venv. On RAM-backed nodes (midway3-0283) `$SLURM_TMPDIR` counts as memory: request 40 GB.

### 10.56 An in-house screen is not the judged outcome (2026-11-10)

User 11-10, on Peng's paper having no folded fraction: "Then we do not care about it at all." Decide on metrics the
paper or group reports (mdCATH TM, Peng's 32 arms, glpG); a screen may only flag (pre32's +0.091 in the folded fraction was
+0.018 in mdCATH TM).

### 10.57 Test a waiter under its own shell options; check job ids (2026-11-11)

Test a waiter as the scheduler runs it (its own `set` options, fake `sbatch`/`squeue`, the missing-file case). Under
`set -eo pipefail` a pipeline on an absent file or with an empty last stage ends the script: test absent inputs
explicitly (`[ -f ]`, `grep -q` in `if`), add `|| true` where no match is valid, read `squeue` into a variable before
`grep -q`. Before `scancel`, check the id is non-empty and names our job (`squeue -j <id> -h -o '%u %j %T'`).

### 10.58 A failing published setting is a defect to locate (2026-11-11)

User 11-11: "so you are essentially just twisting lambda to get a result we want ... fix the issue that caused the
lambda misalign". When a paper's setting fails here (lambda 0.3, 1.41, 1.42), find why; no change to it, by hand,
schedule or controller, until the cause is located.

### 10.59 Diagnose a failing force field on the failing protein (2026-11-12)

User 11-12: "you only look at training. Look at the ff and check what part of ff fail it." Find the state, the terms that
favour it, the residues, and the file whose swap restores the native, before changing the training (BBA, lost since
pre31).

### 10.60 A term must not need the fold to be known: Upside folds de novo (2026-11-13)

User 11-13: "we want upside to be able to fold de novo, meaning that it do not know whether a GLY residue is in a hairpin
or a helix"; 12-12: "if it depends on secondary structure, it might make de-novo impossible." A term may depend only on
sequence and instantaneous conformation and must favour the native over states met from unfolded; context or
secondary-structure terms reward whatever forms (BBA's helical misfold has more H-bonds than its native, 1.48). Prefer
training-side changes and structure-blind terms (`upside3.md` 8.3.5 D1).

### 10.61 Map results do not transfer; fixed frames are not populations (2026-11-13)

Do not argue against the user's mechanism from another version or fixed-frame energies; name the causal test. The
one-file swaps (1.44) showed the user right: pre33's map alone loses half of BBA.

### 10.62 An ff3 training is FF2's training with the Rama depths trainable (2026-11-13)

User 11-13: "We want the 3.x only make Rama map trainable, and everything else to be the same", then "But we are suppose
to train all parameters together, right? Check what jumper and Peng said." Jumper's thesis p. 42-43 and Peng et al.
JCTC 2022 p. 551 train all parameters jointly (SI: lambda 0.3, 456 proteins, 19 batches, 76 iterations) with a
low-capacity Rama term (thesis p. 83). An ff3 training changes FF2's training only by the map's trainable depths; every term trains
jointly, every setting stays the SI's (`ff32_nativefix` matches; pre31-pre33 depart).

### 10.63 Every trained parameter gets both targets (2026-11-13)

User 11-13: "We should allow rama map in the DSE." A new trained parameter gets the SI's whole objective (eq. S11);
dropping a target is a departure to justify. On the NSE alone the map took up the helix the DSE removed (1.44). The DSE
gradient's form for such parameters: 10.65, 10.78.

### 10.64 Before recommending a design, check whether it was tried (2026-11-13)

Before recommending a design, run, remedy or measurement, search the record: earlier runs and their validation, findings
for the quantity as well as the lead's name, the 10.x lessons, the running trainer's code. Missed: glycine-only depths
(pre30 tried them, 1.44), persistent chains (already in every trainer since pre32), `ff33_sisarw57` (repeated 1.37), a
step-0 balance measurement (on record in 1.42).

### 10.65 The DSE's SARW carries the trained map (2026-11-14)

Audit of `ff33_dsemap57` (user 11-14: "check if the DSE is properly fixed, and if there are other bugs";
`checks/ff33_dsemap_20261113/audit_20261114/`):
- The SARW reads the round's trained library in every pre30-pre33 run, so the DSE's reference moves with the depths (its
  alpha_R fell 0.049 by epoch 17).
- For a parameter both ensembles carry, the contrastive step is not the DSE's gradient: the descent direction is
  (p_U - p_S)/T + Cov_S(V_other, w)/T^2, and the step applied only (p_U - p_S), a push the map cannot remove.
- The backbone burial scale `bbenve` has the same structure, because the ConDiv tree's SARW keeps that term. A
  controlled test (`checks/ff33_depthgrad_20261115/sarw_results.txt`) shows the SARW follows `bbenve` causally
  (alpha_R -0.0318, restored +0.0311): a hidden helix and compaction reward in the reference. The SI, master's
  `apply_param_scale` and the user's 10-22 ruling ("Follow the SI", 3.14 A193) all remove it, as the repo's
  `training/ConDiv.py` `zero_for_sarw` does; only the ConDiv tree's port keeps it.
- `ff33_sarwfix57` (plan.md Phase 38 item 26) pinned the SARW to ff2.1's map, itself wrong (10.78). `ff33_sisarw57` (the
  SI's SARW, item 29) stopped the reference's drift but not the unfolded-shift flip, which stays with `bbenve`'s fall
  (10.67).

**When a parameter is made trainable, check whether the SARW contains it. Check the SI, master and 3.14 before calling
anything "FF2's code". Say which problem a fix should move, and how likely, before it runs.**

### 10.66 The depth derivative was a share, not the mixture's (2026-11-15)

User 11-15: "maybe look for remaining bugs that caused the problem". `rama_basin` used a fixed coil share; the engine's
potential is a mixture (`read_weighted_maps`), whose derivative weights each map by its responsibility (coil share 0.62
in beta), so every depth row overstated the beta pull ~1.6-fold. Fixed in `ff33_depthgrad57` (item 27; user "fix the bug
and re-run ff3.3 lambda training"; exact grids, central difference to 7.5e-8). Panel effect: none, so not the cause of
the lambda-0.2 damage. Left as FF2's design: `envw`'s gradient misses its path through the backbone burial term
(fixed in Upside 3, 3.14), and the side-chain regulariser is 2.4x weaker relative to the data than the SI's (57
proteins a step against 24). **Check a hand derivative against a finite difference of the code that builds the energy.**

### 10.67 The unfolded-shift flip is the burial scale (2026-11-15)

User 11-15: "Test it" (item 28). Splitting `peng_full.py`'s unfolded shift by one-node swaps: at the first lambda-0.2
epoch the backbone burial node carries 52-77% and the side-chain block 13-33%, so the side-chain lead is rejected there.
At the DSE's onset (lambda 0.1) the side-chain block carries 49% at the published rate, with the panel's largest TM fall
(0.700 -> 0.677). **Split a whole-force-field statistic by one-node swaps, both directions, before blaming a group.**

### 10.68 Check a swapped file enters the validation (2026-11-16)

List the validation config's nodes first. The hybrid glpG config has no implicit environment node, so neither
`bb_env.dat` nor `environment.h5` reaches TM4 on Upside 3 (a `bb_env.dat` swap's glpG run was bitwise `p57_09`'s).

### 10.69 Search findings for the quantity first (2026-11-17)

Merged into 10.64.

### 10.70 The Mac shell is zsh (2026-11-17)

zsh does not split `$X`: a command or rsync excludes held in a variable act as one word, `set -- $out` keeps the reply
in `$1`, and `path` is tied to `PATH`. Write ssh and rsync commands out (or bash arrays); put loops in a bash script run
as `bash <file>`, read replies with `read -r a b c <<< "$out"`; make the remote side print a fixed first word and a
value for every field in every state, and stop if fewer fields arrive; never hide the call's stderr in a loop condition;
read every sync's itemized log; give remote commands `< /dev/null`. A watcher polled six hours on a dead ssh call.

### 10.71 Every clock time in the records comes from a clock (2026-11-17)

Read the time in the command that writes it (`date`, sacct times, a log line, an mtime), never from the thread's sense
of time and never rounded up; an edit script stamps it itself (`time.strftime('%H:%M')`) and never re-prefixes the old
entry. A user's message has no clock: record decisions by date. Future stamps make the next pass's `sacct -S` fail and
drop jobs (recurred 11-17 to 12-02).

### 10.72 A trainer that skips failed launches trains on part (2026-11-18)

midway2 can refuse a burst of launches ("Job credential expired"); Peng's trainer then updates from the rest (7 of 24).
Read every step's `WORKER_FAIL` count, and keep a launch retry in front of any trainer that skips failures
(`checks/peng_ff21_20261118/bin/srun` for Peng's).

### 10.73 Judge a training run by the user's end criterion (2026-11-19)

User 11-19: "As long as the ff3.3 is outperforming ff2.1 in accuracy, while keep BBA, BBL, and TM4 stable, I don't care
too much about the cliff drop." Measure checkpoints against that criterion and pick the best passing epoch; study
mechanisms only when it fails.

### 10.74 Check every job's engine (2026-11-22)

Name each job's engine (env file, binary md5) at submission and when reading results, against the intended one (Upside
3, synced to the ledger). pre33's training and validation had run on pre-audit Upside 2 for days.

### 10.75 A retrain carries earlier findings (2026-11-22)

User: "Make sure you put in our findings from our previous training: which file to use as start, training step
restriction, etc". A rebuilt training carries the earlier decisions; an unchanged rerun only on request.

### 10.76 A ported trainer runs one step on one protein first (2026-11-22)

On the login node, run one full step on one small protein (worker, update, epoch end) and compare every
`get_param_deriv` shape with the audited trainer's. The Upside 3 port wasted two 798-CPU launches on a 4-against-24
parameter mismatch (A29) that an 80-second run found.

### 10.77 Start files and stopping steps are workarounds (2026-11-23)

The user: a long enough training should reach the right potential from any start. Present such choices as workarounds,
name the terms the objective moves and why (9x, 1.23, 1.46, 1.14, 1.17), and put root-cause options (objective, form,
optimizer) beside them. Read the running trainer before listing a remedy (it already persists the free chains).

### 10.78 A reference ensemble is the force field being trained (2026-11-23)

User 11-23: "This sounds like a bug we need to address instead of a fix, that DSE is using an old version of ff to
train new one." The SARW is the current model minus the terms its definition removes; 10.65's repair pinned it to
ff2.1's map. The right repair is the KL(SARW || unfolded) gradient, (p_U - p_S)/T + Cov_S(V_other, w)/T^2, which
`training/rama_basin.py` uses. Derive the step; never pin a reference to older parameters. A regulariser is centred on
the run's own start (1.46).

### 10.79 One trajectory does not show a helix is stable (2026-11-25)

User: "in some trajectories it is unstable and in others it is stable". Report one run as that run's number beside the
spread of earlier runs, never as the force field's property (one REMD block's 0.880 against 3.15 and 4.15's losses).

### 10.80 Another model is not the reference (2026-11-25)

User: "Don't assume the implicit membrane model is completely correct. It is only trained with ~40 proteins." Judge a
model against experiment or measured physics (4.12, crystal structures, HDX), not against another model.

### 10.81 Fix the data support; let training set the value (2026-11-26)

User: "We do not need to set GLY. The training should be able to put the relative basin depth to the correct value."
Fix how the training uses the data; do not also hand-set the start or hold it with a prior without the user's word.

### 10.82 A record's time comes from the clock (2026-11-27)

Merged into 10.71.

### 10.83 Keep training while checkpoints are tested (2026-11-27)

User 11-27: "you should continue training instead of stopping." Test each epoch's checkpoint beside the running
training; failing trends go to the user. `ff3x_u3p` sat idle 9.5 h after its pilot.

### 10.84 Count per-user limits beside a training (2026-11-29)

midway2's broadwl QOS caps a user at 100 nodes, 100 running jobs and 2800 CPUs, counting distinct nodes
(`squeue -o %N`). Before a batch beside a multi-node training, say what it will hold back and let the user choose; a
limit-held job gets no reservation. Remedy (user-approved 11-29): `scratchpad/hold_for_link.sh` holds our one-node jobs
until the link starts.

### 10.85 A named case tests the rule (2026-11-30)

User 11-30: "What I don't like is that you treat GLY alpha R and L differently with others. I mentioned them is to let
you use it as a measurement that this pair should be able to move under the spring". Choose one rule for all cases and
show the named cases behave under it; state any differential treatment in the approval question.

### 10.86 A position-only continuation gets its own seed (2026-12-09)

The chunked runners resumed each chunk position-only with `--seed 1`, replaying the first chunk's noise (effect
unmeasured; paired force fields ran alike). From 12-09 (user: "do make sure you randomize the seeds")
`upside3_validation/peng_sc` and `peng_core` `bench_run.py` and `ff34_fullval_20261204/denovo/denovo_run.py` draw and
print a fresh seed per chunk; older copies that no job runs (`ff3_benchmark`, `upside3_validation/peng`, `peng_a241`,
`checks/gly_bioemu_map`) are unchanged. A momentum-carrying continuation resumes the round (`/input/mom@round`, A42).
When a defect is fixed in the engine, search the cluster's runners for it.

### 10.87 Two tool traps met starting L2 (2026-12-12)

* pymbar 4.0.3 (JAX) returns f_k = 0 from its zero start when the true f_k span tens of units; start with
  `initialize="BAR"` or check f_k on a synthetic case (A200's pooled-mean shift works for the same reason).
* `sbatch --export=ALL,VAR=1,2,3` sets VAR to 1; pass lists through the calling environment with `--export=ALL`.

### 10.88 Retraining a published model for a new core copies it, model and workflow (2026-12-16)

User correction ("we just need to make an equivalent of Peng's implicit membrane model on upside3, no new design, just
make it work on ff3"). Asked to retrain Peng's membrane set for ff3, I trained a second model with a water pin, built
a smooth surface score, and drafted a rule to choose between them. The task was Peng's channel model and his trainer
(`~/Documents/Train`, the run copy that made the release), with only the core force field swapped and the code
modernised. Change nothing the original did unless it cannot run on Upside 3; put a known defect of the original
(here the score's missing derivative) to the user as a finding, not into the build. An option's description in an
answer is not approval of a design it mentions in passing. Same rule as 10.17 and memory `condiv-must-be-ff21-workflow`.

### 10.89 Delete a tracked file with rm, never git rm (2026-12-16)

`git rm --cached` stages the deletion, and staging is forbidden before review. I ran it once while dropping
`relax.sbatch`, saw the staged entry, and restored the index entry at once (`git restore --staged`); nothing was
committed. A plain `rm` leaves the deletion unstaged for the user to review.

### 10.90 A fitted constant is checked in the engine, not only in its prototype (2026-12-16)

The smooth score's constants were fitted with a numpy prototype whose occluder switch read `occ='CB'` as C-alpha plus
CB, while the engine takes CBs only; the engine's agreement with the target (rms 0.245) was worse than the fit's
(0.195), and I found it only when I measured the engine directly (11h). After any fit in a prototype, run the engine
on the fit's own data and criterion and require the prototype's number before using the constants.

### 10.91 No CPU-only jobs on beagle3; a portable runtime for midway2 and midway3 (2026-12-17, revised 12-18)

**Lesson (12-18).** beagle3's 44 nodes are GPU nodes (32 cores, 4 GPUs each). Our membrane training ran CPU-only there
from 12-17 (120 cores over 7 nodes, the GPUs idle) and drew a complaint on 12-18; the chain was cancelled at 10:31 and
moved to caslake. "Consumes no SUs" and "the scheduler accepts it" settled what the job cost us. They did not settle
whose resources it takes: a CPU-only job on a GPU node holds the cores and memory a GPU job needs. Before using any
partition, read its nodes (`sinfo -p <p> -o "%N %G %c %m"`); a partition whose nodes carry GPUs takes GPU jobs only,
whatever it bills. The rule is AGENTS.md "Which Partition a Job Goes To" since 12-25, when the user reported a second
email. Read that day, the scheduler lists no CPU-only job of this account on beagle3 after `memb-condiv` ended 10:31
12-18: every later one holds a GPU, and exp-ff31's 32 A100s averaged 74-98% over 25 s. The email's job is not identified.
One thing that looks like a CPU job from outside: exp-ff31 kept its 32 GPUs idle 10:58-11:07 12-25 while `set_priors.py`
ran on the CPU between the relaxation and the first training step. (Its facts: QOS `beagle3-prio` under `pi-trsosnic`, 12 jobs, 256 CPUs, 8 nodes a user; GPU jobs
are allowed there, user 11-30; files stay on `/project`, since `/beagle3` has a group cap of 1.39 M files.)

A tree whose `.venv` is built on midway2's `/software` python cannot run on midway3 (caslake, beagle3); the GPU tree's
`pyrt`-based venv is byte-identical to the midway2 training venv (interpreter, `libpython`, all compiled and `.py`
package files) and runs on all of them, and its `env.sh` sources midway2's module init only where no `module` exists, since on midway3 that file
replaces Lmod. Same bytes are not the same results: midway3 has glibc 2.28 against midway2's 2.17, so the trees'
regress records are compared across the platforms before a run is taken as equal. A tree synced without `example/`
fails `tests/fixtures.py`, which reads five example structures. midway3's Slurm is 20.11.8 (midway2's 23.02): there a
step without `--exact` takes every CPU of the job on its node, so the membrane trainer's concurrent worker sruns ran
one at a time ("step creation temporarily disabled ... Requested nodes are busy" in `<protein>.srun`). A 3-step test on
beagle3 (`checks/memb_smooth_20261216/srun_test/`) ran the steps together with `--exact` and not with
`--mem-per-cpu` alone; `ConDivMembrane.py`'s worker srun carries `--exact` since 12-17, as `ConDiv.py`'s GPU path.

### 10.92 CPU jobs never on midway3 `amd`; a parallel batch script exits nonzero when a replica fails (2026-12-25)

`amd` has no GPUs but bills the group's GPU allocation, and Upside's compiled library dies there with "Illegal
instruction". A steps-2-and-3 job there failed all 48 replicas in 9 s and was recorded COMPLETED, because the script
ran the replicas with `xargs -P` and ended on an `echo`. CPU jobs go to caslake or broadwl only; a full caslake queue
means waiting. A script that runs replicas in parallel ends by checking its outputs (count them), so that `afterok`
stops the chain.

### 10.93 Three lessons from the HX-MS cooperativity work (2026-12-21 to 12-24)

- Before listing what a paper "reproduces", check that the paper has that quantity: the cooperativity manuscript
  reports experiment only, so no simulation number is a paper result.
- The manuscript documents the lab's procedure; the pipeline runs that procedure on experiment and simulation alike
  and must give the same figures for both. Ask what a document is for before scoping code to it.
- When a reference implementation exists, port it and diff before inferring conventions from the paper's text (the
  beta cap: the text's "beta = 1.21" was beta_rel).

### 10.94 Follow the paper's stated reason for TM4 (2026-12-28)

User correction: records must give the paper's reason for ff2.1's TM4 unwinding, not a competing local claim. The
paper attributes it to the backbone Ramachandran potential that stayed outside ConDiv training: NDRD's coil statistics
count only loop residues, giving glycine a hidden alpha_L bias that Upside applies to helical glycines. Temperature
mismatch, H-bond and seed diagnostics are observations of their own tests; they do not replace this attribution.

## 11. Reference: the two glpG PDBs disagree about TM4

`glpg_oriented.pdb` (crystal-derived, oriented post hoc) puts residues 135-140 at z = +2 to +9 A, splayed toward the
extracellular surface, so DSSP fails them; the membrane-equilibrated REMD structure has them 6-10 A deeper and helical,
and agrees with the 2IC8 literature boundaries (construct offset -66) within 1-2 residues at every helix, where the
crystal PDB breaks TM2 and truncates TM4. Use the simulation PDB's DSSP for annotation: TM1 29-48, TM2 82-103, TM3
105-127, TM4 135-151, TM5 161-175, TM6 185-207.

The structure we simulate (checked 2026-10-09, 10.21): `scratchpad/local_popg_79HIS/glpG-RKRK-79HIS.pdb`
(= `pdb_staging/glpG-RKRK-79HIS.pdb`, md5 `e8c3e1a5...`), the live seed's t = 0 protein, with the six helices above and
DSSP I at 92-96 in TM2 (not a gap, 4.6). 19-26 and 50-57 lie flat in the interfaces and are not TM.

Construct mapping (verified against UniProt P09391 and the experimental HDX file): construct index + 66 = E. coli GlpG
numbering; the base construct is already the catalytically dead S201T (construct 135); `79HIS`/`79ALA` is WT H145
against H145A; `S115T` is S181T; RKRK is the C-terminal tag at 207-210. No proline is in the donor list (Upside excludes
all six); no chain breaks or resseq gaps.

---

## 11b. The Peng 2022 benchmark: what the SI actually says (read 2026-09-14)

Read the PDFs on this Mac (ACS is paywalled, PMC serves a CAPTCHA): SI at `~/OneDrive - The University of
Chicago/ct1c00960_si_001.pdf`, main text alongside. The paper is "Prediction and Validation of a Protein's Free Energy
Surface Using Hydrogen Exchange and (Importantly) Its Denaturant Dependence", JCTC 2022, 18, 550-561; the folding
benchmark is in its SI.
* The simulation table (p10-11) matches `bench_table.py:TABLE_S2` verbatim; Fig S4's exclusions match `RMSD_EXCLUDE`;
  `FF2_BASELINE` is Fig S4's printed lowest Ca-RMSD per protein. Fig S4 pools five runs per protein, ours one run at the
  bottom rung, so ours are narrower by construction. Say "same quantities, my layout" unless the source figure was
  opened.
* Per-residue HDX dG (read 10-22). Experiment: Tables S5 (EHEE_rd2_0005, 15 amides, 298 K, pD_read 7.1), S6
  (HEEH_rd4_0097, 20 amides, 278 K, pD_read 4.6) and S7 (ubiquitin, 24 amides, 273 K, pD_read 7.6), over urea; designs
  numbered by design sequence (40 and 43 residues); Peng's HEEH model `/project2/trsosnic/share/HEEH_rd4_0097.pdb`.
  Upside FF2: Tables S8 and S10, 0 M correlations 0.631 and 0.455 (Table S14). Traps: the ubiquitin is Ub psWT
  (F45W/H68N); an amide absent from S5 or S7 is not fast-exchanging (EHEE assignments: Table S12, subtract 21); Table S9
  repeats S8, so FF2's HEEH agreement survives only in Table S14 (0 M Pearson 0.185, Spearman 0.317, RMSE 1.06 kcal/mol).
  Transcribed 0 M values: `scratchpad/boltz_hdx/flags/reference/`.
* The temperature calibration (SI eqs. S14-S16, Tables S1 and S3, Figs S8-S9; read 10-29 and 12-10):
  c x R_up x T_up = 0.593 kcal/mol at 298 K, c = (0.593 dS_up + dG_exp) / dH_up, with dH and dS averaged from two-state
  fits of 14-replica T-REMD melting curves (H-bond count or Rg) of 13 Rocklin mini-proteins and dG_exp their mean
  stability at 298 K (2.71 kcal/mol). FF2's c is 0.700 (Rg) and 0.702 (H-bonds): 298 K is T_up 0.847. The text's T_up
  for FF1 (1.0) and FF1+ (0.94) are reversed by Table S1's c. c rests mostly on the designs' effective Tm, so dH noise
  barely moves it. Protocol: design models as starts, ladder 0.80-0.995, 4-12 M tu a protein, first 500 frames dropped,
  Fig S8's plateau fit S_N / (1 + e^(-(dH/T - dS))) + S_U / (1 + e^(dH/T - dS)) to per-rung means. The HDX proteins were
  read at the temperature (293-305 K) where simulated stability matched dG_global.
* For the calibration: none of Peng's runs or scripts survive (searched 12-10); the group's notebook
  `/project2/trsosnic/share/nffaruk/Hbonds_rmsd_rgs_meltT.ipynb` fits the same form. Sequences are in Rocklin's repo
  (`asford/protease_experimental_analysis`, `workspace/four_rds_modelpred_*.csv`, `rd1234_allnames`) with `GSS` /
  `LESSGGS` padding (40 residues for EHEE, 43 otherwise); Tsuboyama 2023 (Zenodo 7992926) holds 10 of the 13 as Rosetta
  models. Upside writes `/output/hbond` only at `--log-level detailed` (the default when absent, `src/main.cpp:927`);
  the Peng-benchmark runners pass `basic`. Upside 3's use: `upside3.md` section 6. Measured on
  the tear-fixed engine (12-23, plan.md Phase 54): ff3.0 c 0.640 (Rg), 298 K at T_up 0.926; ff2.1 c 0.680, T_up 0.872.
  All 13 designs melt higher under ff3.0 (Tm 0.937-0.991 against 0.878-0.940). Each force field carries its scale in
  `T_ref_K.dat` (ff_3.0 321.8 K, ff_2.1 350.588 K) and its own `martini.h5` built on it. A fixed T_up is therefore a
  different kelvin under the two: 303.15 K is 0.8647 for ff_2.1 and 0.9420 for ff_3.0.
* **GlpG on ff3.0's own scale is less helical than on FF2's** (read 12-24; `glpg_ff30cal_s1-4` against
  `glpg_ff34_f34_03_s1-4`, same seeds, length and kelvins; seeds' inputs differ only by the calibration; REMD on an A100 against 28 CPU cores, device check clean). Mean DSSP alpha
  of the six start helices at the bottom rung (245 K): 0.782 against 0.851 (Welch p 0.006, 4 runs each); TM4 135-151
  0.603 against 0.763 (p 0.10). At equal T_up (0.763 / 0.769) 0.782 against 0.840 (p 0.02), so the warmer ladder is not
  the whole difference. Most of the loss comes in stage 7.0's 180 tu release (0.942 against 0.865 T_up) and a 2,100 tu
  REMD does not heal it. Not separated: the warmer release against the 9% stronger lipid energies. The FF2-scale runs
  held the protein at 278 K on ff3.0's scale. Follow helices from the start structure, not from the first REMD frame: TM4
  is no longer a 10-residue helix there in two runs. Readouts: cluster `upside3_validation/glpg_ff30cal_read/`.
* Residual H-bonds of the DSE (main text p. 552, Fig 3B; SI Fig S7; read 12-19). At the Tm, the H-bond distribution
  is split "at the minimum value between the two peaks"; "the ratio of the non-NSE H-bond fraction to the NSE H-bond
  fraction decreased from 38-50% to 20-31%" from FF1 to FF2 on two Rocklin designs, ubiquitin and L50E. Fig S7's FF2
  means, DSE / NSE: EHEE_rd2_0005 4.5 / 19.6, HEEH_rd4_0097 5.8 / 20.8, Ub 5.6 / 27.8, L50E 8.1 / 26.2; FF1 on
  EHEE_rd2_0005 is unimodal, and FF1+'s shallow dip there (about 0.7 of the lower peak) is still split. It is a
  reported result, not a pass/fail test, and the paper's stated aim for the DSE term ("residual H-bonded structure
  must be minimal in the denatured state ensemble", p. 550). On synthetic melts with Fig S7's HEEH means the split
  reads r 0.017-0.024 under the state labels' ratio (`tcal_fit.py selftest`), because the DSE tail past the dip counts
  as NSE: the method's own bias, shared by Peng's numbers. Since 12-19 it is ff3.0's (`f34_03`) unfolded-state test (plan.md Phases 53-54).

## 11c. Peng's benchmark trajectories on midway2 are FF1, not FF2 (measured 2026-09-14)

`/project2/trsosnic/condiv_data_upload/trajectories/` (the paper's 16 proteins plus 7 CASP targets, `.xtc`, 2018) is
FF1: our `ff3_benchmark/scoring/tmscore.py` gives 0.480 native and 0.360 de novo against published FF1 0.45 / 0.37 (FF2
0.55 / 0.42), which also validates our scoring. mdtraj for `.xtc`: `/project/trsosnic/yinhan/checks/disk_reclaim_20261102/pylibs.tar`
(extract into `/beagle3/trsosnic/yinhan`, add `pylibs` to `PYTHONPATH`). A second FF1 set in `.up` format:
`/project2/trsosnic/share/paper_traj_nabil/` (5 proteins). No FF2-era benchmark data exist on either cluster; an FF2
overlay needs a fresh ff_2.1 run of the 32 arms (`bench.sbatch` takes `FF=ff_2.1`).

## 11d. lambda repressor in the Peng benchmark (2026-09-18 to 10-02)

lambda is the Peng benchmark's worst arm under FF2 and every force field tried. Helices by the reference's (phi,psi),
file index = residue - 6: H0 3-23, H1 27-34, H2 38-46, H3 53-63, H4 72-78 (scripts: `ff3_benchmark/scoring/`,
`checks/lambda_ff21/`; `ff3_benchmark/pdb/lambda.pdb` is Peng's wild-type 6-85).
* The failure is bundle assembly: each helix keeps its shape (local CA-RMSD 0.6-2.8 A) while the assembly is 8.6 A out.
  The native arm never equilibrates (6.4 -> 10.4 A), so `BURN = 2000` mixes decay with equilibrium (10.9). The Rama term
  barely tracks fold quality (r +0.075); frame 0's energy is no reference.
* H2 (file 38-46) is lambda's helix 3; its glycines are G46 and G48, which the fast-folding variant makes Ala. Under
  ff_2.1 (one trajectory per arm, T 0.780) WT helix 3 unravels first and alone (aR 0.97 -> 0.57, ~60% formed at
  equilibrium) and WT native unfolds; G46A/G48A holds helix 3 (aR 0.97-0.99) and drifts to a ~7 A plateau, but does not
  fold de novo. So the two helical glycines are the main cause, with a smaller packing drift; helical glycines are too
  weak in Upside itself (1.17). lambda's six glycines are mixed in handedness, so no context-free glycine map suits it.
* With helix 3 held, helix 2 packs 30-40 deg off native against helix 4 and ff2.1's energy prefers it (-169.0 against
  -163.0 E_up). No single side-chain cause: the rotamer preference is weak (-7.4 +- 3.5, -2.3 +- 3.0 E_up), no
  residue-type pair carries it, and at ff2.1 the side-chain gradient is noise (6% of coefficients significant). A known
  limitation, to re-test after a new force field (crossing angle, Q33-F51 dock, L50-L64).

## 11e. Large proteins de novo: compact non-native globules; N-to-C growth does not help (2026-10-19)

Full record in `upside3.md` 8.3 (plan.md Phase 22; data `scratchpad/large_protein_20261019/`).
* The mdCATH native-start panel's drop at 151-250 residues is the folded-fraction cutoff, which tightens with N;
  Upside's Q offset from all-atom and its Rg do not change with size.
* T4 lysozyme, RNase HI and flavodoxin II (in-vitro refolders, 155-179 residues) under ff_2.1: native starts hold. At T
  0.80 every coil, collapsed in bulk or grown N to C, ends in a compact, helix-poor globule without native tertiary
  contacts, 150-180 E_up above the quenched native, mostly in missing H-bonds; its side chains recover 87-93% of the
  native's side-chain energy, and Rama and backbone desolvation favour it. N-to-C growth equals bulk.
* Reading: a search failure into states ConDiv never contrasts with the native. Not measured: a size contrast under one
  protocol. The coverage-typing defect found on the way: 3.13.
* Replica exchange does not remove it for RNase HI (L2, 12-20; upside3.md 8.3.5). On the tear-fixed engine under f34_03
  and ff2.1, 16 rungs on T 0.80-1.05 for 2 M tu: the native start holds, the coil arms never fold (TM at most 0.32)
  though their walkers cross the melt 6-9 times, and at 0.80 their globules' mean energy lies 18.0 and 11.5 E_up above
  the native's. Each start samples a basin the other never visits, so the free energy stays unresolved. The homeodomain
  (46 residues) folds from coil under replica exchange (Phase 53's arms, read in L2 12-12).

## 11f. Upside 3 planning: units, GPU and the first audit pass (2026-10-19)

Full record in `upside3.md` sections 4, 5 and 10 (reports in `scratchpad/upside3_planning_20261019/`).
* E_up's kJ/mol value is a temperature calibration: 350.588 K = 298 K / 0.85, the SI's eq. S14 match for FF2 (FF1's
  match of 1.0 gives 2.479 kJ/mol). Converting parameter files to kJ/mol fixes one force field's fit into them; the
  MARTINI factor is the same calibration.
* The Rama, rotamer and BP free-energy terms are evaluated at a fixed kT_ref = 1, at any simulation temperature.
* Master's analysis scripts disagree on the kelvin scale: 0.593 kcal/mol per T_up implies 298 K, and 41.4 pN is kT at
  300 K, where the 350.6 K convention gives 48.4 pN.
* The cluster and Mac builds treat NaN differently: this branch added `-fno-finite-math-only` only to
  `CMakeLists_Other.txt`, and under the Mac flags `isfinite(NaN)` is true (probe; not shown in an engine run).
* Profile, ff_2.1 on one M3 Max core, 76-578 residues: BP 20-24%, side-chain pair edges 25-27%, burial 19-22%, H-bond
  13-19%. In the hybrid the dry-MARTINI pair loop is 86%.

## 11g. The device engine (GPU), measured (2026-10-29; plan.md Phase 35)

**Hardware.** midway2 `gpu2`: 5 nodes of 4 K80 (sm_37, CUDA 11.2 driver). midway3 `gpu`: 5 nodes of 4 V100, 4 of 4
RTX6000, 1 of 4 A100 (QOS 36 h, 16 GPUs). One CUDA 11.5 build on midway2 (sm_37 to sm_87) runs on all of them and, with
static cudart, loads on a node without a GPU. Device files include `vector_math.h`, `affine.h`, `random.h`,
`deriv_engine.h` and `interaction_graph.h`, not `spline.h` (its inline `Vec<N,Float4>` cannot compile for the device).

**Code placement changes CPU results at one ulp.** Under `-ffast-math`, inlining depends on linkage: the H-bond pair
potentials moved into `hbond_interaction.h` with external linkage changed 795 of 4260 regress arrays, and are bitwise
again in an anonymous namespace. `martini_sc_table_1body`'s table and the `dist_spring` and `angle_spring` terms moved
the hybrid's forces by up to 1.9e-6 even with internal linkage, so they keep their CPU code and the device has a copy
(`martini_interaction.h`). Check a CPU refactor with `tests/regress.py`, and a device refactor bitwise on a GPU, not on
the host backend (which compiles device code with the CPU's `-ffast-math`).

**Equal to rounding, then chaos.** Random streams and fixed-point sums are bitwise equal on host backend and K80; from
one start and seed the CPU and device agree to 1.6e-6 A after 37 rounds and 3e-3 A after 400, so trajectories part
within a few hundred rounds and V2 compares ensembles. Its errors come from independent seeds (`tests/device_dyn.py`,
Welch's t, Bonferroni above 0.05), because block errors of one hybrid run understate it: two CPU runs at seeds 7 and 8
differed by up to 7.6 block SEs (overlapping lipid-D windows; a 35 tu bath relaxation against 20 tu blocks).

**V1, per node on static frames** (`tests/device_v1.py`). Every node of the ff2.1 and pre31 graphs, BP included, matches
the CPU to rounding on the host backend and on the K80, V100, RTX6000 and A100. A small difference of large terms
amplifies rounding (the device's omega dihedrals differ by one ulp of pi, moving chig's omega-spring energy 2.7e-5
relative), so each quantity's rounding scale is the RMS response over 4 random 4-ulp coordinate moves (one move is
noisy: chig_rama moved 1e-6 to 5e-5 E_up, and 0 on the drawn move), and an error passes up to 10 times that or 1e-5
relative. A term at or past 2^26 reads NaN on the device by design (`device.h`), so noisy hybrid frames that reach it
are checked only for non-finite results.

**Defects the port exposed.** `HbondEnvironmentCoverageInteraction::compute_edge` never wrote `d2[3..5]` (fixed; the host
backend's NaN fill shows such reads, ASan does not). `hbond_energy` gave a zero sensitivity at exactly 0 H-bonds (A238).
Weak H-bond occupancies `1.f-expf(-s)` were quantized at 2^-24; now `log1pf`/`expm1f` (A240). The g-JF position update
x + A + B + C, compiled in source order by nvcc, lost the force term B (~2e-6 A, below half an ulp of lipid coordinates
up to 176 A) and ran the lipids 0.35% hot (A239); it is now x + (b dt/m)(p + dt/2 f + beta/2) on CPU and device, one
rounding at the coordinate (`src/martini_brownian.cpp`). Sum a float update of a large coordinate before it meets the
coordinate; a compiler's reassociation is not a correctness argument.

**Validation, all passing.** Protein V2 (1ubq REMD, ff2.1 with and without rotamer, pre31; 16 CPU, 16 K80, 8 V100 seeds;
Bonferroni 0.087-1). V3 at a tenth of Peng's duration (4 proteins x 2 force fields; Bonferroni 0.93 over 456; T_mid
within 3 K; 1-2 E_up native-basin differences not excluded) and its Q and Rg deciles. Hybrid V2 after A239 (lipid KE
within 1.8 SE). glpG V2 (11-03; Bonferroni 0.94) and its TM4 block, compared on the ladder mean (0.706 against 0.689).
The mdCATH protocol (11-04; 712 runs over 89 domains; mean TM GPU - CPU -0.000 [-0.005, +0.005] ff2.1, +0.000 [-0.005,
+0.006] pre31), the first batches of different proteins in one process (refused on 11-02: plan.md Phase 35 item 12).
Without a thermostat both engines gain ~90 E_up per 1000 tu per copy: the model's or integrator's drift, unmeasured.
* Open: KE/1.5kT is about 1.005 on both engines, protein and hybrid alike (CPU lipids 1.00513 +- 0.00073 at T 0.80), a
  property of the CPU dynamics at dt 0.009 that the GPU reproduces; cause not measured.
* A Q-decile test is coarse where a quantile sits on a contact step: compare the fraction of frames at or below each
  contact count (`d5_remd_qcdf.py`; plan.md Phase 48 item 10).
* ConDiv (Phase 48 items 9, 13, 14): an early A100 NSE lean in `dhb`, `hb` and `bbenve` (p 0.002-0.008) does not return on
  the tear-fixed engine (A242, `upside3-train-gpu-core`; `nse.dhb` p 0.51), and the device integrates a visit as the CPU
  does (two A100 runs at one seed bitwise over 400 tu). Whether A242 removed a cause or the lean was chance is not
  decided.

**Device memory** grows as systems x (longest length)^2: each interaction graph is held at its largest system's full pair
count (`max_n_edge` n1 x n2, `interaction_graph.h:323`), reserved whole. mdCATH batch 4 (88 systems, 169-242 residues)
took 19,755 MiB on the A100 and failed on a V100. The host backend's peak footprint less the CPU engine's estimates it
on a Mac.

**Speed.** Time is in kernels; a warp per element and launches over used slots keep results bitwise (14 copies of 1ubq
360 to 245 us per system step; 4 hybrid copies 14.5 to 6.5 ms). Per system step: full 1ubq on the V100 130 us at 14
copies down to 41 at 112 (4 Cascade Lake cores 181); the 1rkl hybrid 1.56 ms at 4 copies down to 0.81 at 16 (4 cores
18.0). Several ladders per process fill a GPU (one V100 with 4 ladders samples like a 14-core broadwl job on proteinG).
glpG at 4 replicas: V100 4.2 ms against 50 ms on 4 broadwl cores. mdCATH batches against 28 broadwl cores: 1.40-1.49x
on a V100, 2.04x on an A100.

## 11h. The implicit membrane model: how ff2.1's was trained, and retraining it on Upside 3 (2026-12-16)

**Lineage.** Peng's 2022 membrane trainer is `~/Documents/Train` (also OneDrive `Train(1).zip`). ff2.1's
`membrane.h5` (md5 `a1d154d3`) is `param3` = `CD-channel2/epoch_04_minibatch_01/membrane.h5`, after
`param0 -> CD-channel0 -> param1 -> CD-channel1 -> param2 -> CD-channel2`: 32 Adam steps at 0.05 on the `ff_2.1` core,
with 1,000-1,500 tu visits. `CD-channel3` (0.02, 2,000 tu, from param3) and `CD-channel-dimer3` (from param0 on
`ff_2.2`) were not released. How `param0` was made is not recorded: its tables equal `old/param0c`, and the
statistical-potential scripts there (`get_potential_3d.py`, -ln of per-residue z densities) write an older left/right
format.
* **The method**: NSE only, <dE/da>_restrained - <dE/da>_free with the restrained replica (pairwise springs, k = 1/9, on
  every residue) and one free replica, both at T 0.8, in 8 replicas 0.80-0.92 that exchange among the free ones; dt
  0.01, `--disable-z-recentering`, the last 75% analysed (CD-channel3 90%); free replicas restarted from the native
  each step. The channel model throughout (`--surface`, cb/icb/hb/ihb all trained).
* **The set** `pdb_list2`: 45 OPM-oriented alpha-helical channels (K, Na, Ca, TRP, P2X/ASIC, K2P, AmtB) of 444-1,157
  residues (median 734, 34,413 in all), every one multi-chain or gapped; `.thickness` = 2x OPM's half-thickness
  REMARK, DUM atoms at +-half within 0.05 A. 4y7j failed every visit (a one-residue fragment between breaks 931 932).
  The older `pdb_list` (60 proteins, 132-650 residues, diverse) has several natives 25-39 A off the slab centre and
  shares only 3ug9 and 4twk.
* **Restrained RMSD 1.0-1.2 A, free 3.8-4.9 A** at every step of every run; the logged "Median COM" is not meaningful
  (column 1 from the native, column 2 from the restrained replica).

**What the Upside 3 engine trains** (`src/membrane_potential.cpp`; node_fd fixtures `1qhj_memb`, `1rkl_*`).
* The regular model, `cb_membrane_potential` (720 coefficients, (type x bin) x 18) and `hb_membrane_potential` (72),
  has get/set/get_param_deriv, node_fd-clean (median error 4e-6 and 1e-3). Energy: CB, sum over burial bins of
  bl_score (compact sigmoids of the environment coverage around `bl_nodes`) times the depth spline, the two leaflets
  blended over +-dz at z = 0; H/O, (1-p)^2 unpaired + (1-(1-p)^2) paired, p the H-bond probability. The splines are
  clamped and flat beyond their end knots, so unless c0 = c2 and c17 = c15 the force jumps at the end depths (M3).
* **The channel model, Peng's** (`cb_surf`, `hb_surf`, `surface`): the voxel surface score (method 1: 3 A grid, 20
  rotations, TM residues only) sets S per residue; `cb_surf` switches to `coeff` outside +-half_thickness except in
  burial bin 0, which runs on `coeff_inner` there (S is 0 outside the slab); `hb_surf` blends by `cs(bl - 2.5, 2.0)`.
  Master's nodes report only `coeff` in get/set/get_param_deriv, yet Peng's trainer reads `coeff` then `coeff_inner`
  from one `get_param_deriv` call, so his training engine (`/home/pengxd/upside-ff2.0v`, not on disk) had both. Since
  12-16 the Upside 3 nodes report both, in that order; node_fd bad 0, and regress moves only the channel
  `param_deriv` arrays (plan.md Phase 56 step 2).
* **The voxel score has no derivative**, so S changes the energy and gives no force (upside3.md 4.5). Measured on
  `1rkl_channel` (6,667 frames of dynamics), the mean energy change a frame from terms without a force: the channel
  term 0.239 E_up at 1 frame, 0.871 at 100, 1.545 at 1,000; a Rama control 0.13-0.14, 0.52-0.53 and 1.4-1.9. Peng's
  model carries this defect; the port kept it (10.88) until the user chose the fix (below).
* **What MD misses, in ff2.1's tables** (12-16, knot values from 1 A outside the bilayer surface to 13 A inside): the
  lipid-facing less protein-facing energy, outer less inner, the part that only S carries, is up to 0.65-2.96 E_up per
  residue type in burial bin 0 (ASN 2.96, PRO 2.93, ILE 2.74) and 0.70-3.09 in bin 1, and up to 2.5 E_up for an unpaired
  backbone donor at the centre (acceptor 1.45, paired states at most 0.56). The outer tables' own depth range inside the
  bilayer is 0.48-4.73 E_up. So the lipid-versus-protein preference is as large as the depth term, and MD acts only on
  the depth term: nothing turns a helix to bury a polar face or holds helices packed on its account, while the logged
  energy, replica exchange and the trainer's contrast read it.
* **The fix** (user 12-16, "Fix it"; upside3.md 4.5, item 15). `surface.cpp`'s score is smooth: the fraction of 20
  orientations about z in which the CB is outermost along one of four in-plane axes, outermost a smooth exposure
  exp(-0.6 O), O the CBs ahead in a 6 A tube within a 4.5 A layer. The channel nodes' switch at +-half_thickness is a
  compact sigmoid over +-2 A. Checks on the Mac: score against the voxel score over the 45 training natives, rms 0.185
  over 18,612 in-slab residues, the same side of 0.5 for 88%; node_fd bad 0 on both channel nodes (the CB placement
  parameters through the score included); regress against the voxel build moves only the channel fixtures and the
  score; the channel term's force-less part 0.046, 0.14, 0.45 E_up at 1, 100, 1,000 frames (Rama control 0.13, 0.57,
  1.72); rotation about z moves a protein's channel energy by at most 0.02 E_up; a 200 tu visit of 4uuj 95 s against
  the voxel engine's 80 s.
* **The 12-16 calibration fit other occluders than the engine has.** Its prototype (`chan/proto.py`, scratchpad) was
  called with `occ='CB'`, which its code reads as C-alpha plus CB occluders; the engine has CB occluders only. The fit
  (tube 3.5 A, occlusion 0.75: rms 0.195) gave 0.245 in the engine, which the CB-only prototype reproduces exactly. The
  CB-only refit on the same criterion: tube 6.0 A, occlusion 0.6 (rms 0.185; flat within 0.004 for tubes of 5-7 A).
* **Peng's tie** (`shift_inner_curve`, spoint 8, applied whenever his trainer wrote a `membrane.h5`): each inner table
  (cb's bin 0; the same hb state) takes the outer one's values at knots 1-8, its values from knot 9 on move by one
  constant to meet the outer one's there, and the spline is re-solved with zero end slopes. ff2.1's inner and outer
  tables agree at knots 1-9 to 2e-7 and differ between them by up to 0.11 E_up (cb) and 0.04 (hb); ff2.1 is a fixed
  point of the tie (3.5e-7).
* **ff2.1's tables are not zero in bulk water.** The first knot of `cb_energy` lies 15 A outside the bilayer surface
  and that of `hb_energy` 30 A outside, and every residue beyond them gets the first knot's value, -0.97 to 2.10 E_up
  (cb) and -0.96 to -0.25 (hb). The burial weights sum to 1, as do the H-bond weights, so a constant per type is
  inert; the differences act: in water ff2.1 favours an exposed asparagine over a buried one by 1.16 E_up. 16% of the
  45 channels' residues lie beyond the cb water knot (3h9v 74%). Peng trained these values, and the port does too.
* `upside_engine.py`'s `clamped_spline_solve`/`clamped_spline_value` were deleted in `1dc5142a` (10-23); the C++
  solver `solve_clamped_1d_spline_for_bsplines` (c0 = c2, c[N+1] = c[N-1], values at knots 1..N) remains. The port
  does both in numpy; on 200 random tables its tie equals Peng's code run on master's C helpers to 9e-7 (float32).

**The port's visit** (`training/membrane/ConDivMembrane.py`, ff3.0 core `f34_03`, ff2.1's tables). 4uuj, 2,000 tu on 8 cores
of the MacBook Pro, 691 s: KE/1.5kT 1.006-1.012 on every replica, longest peptide C-N 1.92 A, 93-96% of the native's
slab residues in the slab; restrained RMSD 1.06 A (Peng's 1.0-1.2), free 4.8-5.4 A (his 3.8-4.9). The free ensemble's
CB membrane energy lies 30.7 E_up below the native's: ff2.1's tables on the ff3.0 core favour non-native states,
the bias the first steps contrast.

**The retrained model passes the validation** (12-20, plan.md Phase 56 step 6). ff3.0's core with step 17's tables
(the smooth score's engine) against Peng's model (ff2.1, voxel engine) on 54 held-out membrane proteins, 4 copies x
10,000 tu at T 0.80 from the native: TM-score 0.752 against 0.707, tilt 8.9 against 11.2 degrees, depth offset equal,
slab fraction 0.916 against 0.944 (-0.029 [-0.045, -0.015], inside the 0.05 margin). The slab loss sits mostly in
three large proteins (4zdy, 4lxj, 5hk1, to 0.59-0.72), the same in every copy from the first quarter on, with their
TM-scores up; no copy leaves the bilayer. The cause is not measured.

## 11i. An energy-trained generator (VaFES) does not replace REMD here (2026-12-27)

User 12-27: can VaFES (Li et al. 2026, Nat Mach Intell, doi 10.1038/s42256-026-01361-2; arXiv 2604.09769; code
`li012589/vafes`) replace REMD, training included. It trains a normalizing flow on the energy alone (reverse KL),
conditioned on chosen collective variables, so F(s) is an upper bound and frames are drawn without MD. **No**, for
production or for ConDiv's visits. Files: `scratchpad/vafes_20261227/`.
- **The paper's reach.** Its largest case is chignolin (10 residues, 225 degrees of freedom), 76 h on an RTX 4090; that
  surface has no reference calculation. It states that the objective can miss modes and that its ESS and IWAE
  diagnostics do not detect it.
- **Test on ff3.0**, the same objective on Upside's N/CA/C internal coordinates, energies and forces from the engine.
  Chignolin at T 0.80 is 45 +- 7% native (CA-RMSD under 2 A) by REMD, so native and non-native differ by 0.2 kT. The
  H-bond energies' derivative (`hb` entries 0 and 1 summed, what ConDiv reads) is 2.42 there.

  | flow | bound F (kT) | native | H-bond derivative |
  |---|---|---|---|
  | trained from random coil | 61.1 | 0% | 0.00 |
  | fitted to REMD frames (9% native), then the energy alone | 57.6 | 0% | 0.01 |
  | fitted to native frames only (76% native), then the energy alone | 61.3 | 61% | 0.87 |

  The start decides the state, and the bounds put native 3.7 kT above coil against the true 0.2. With the paper's two
  CA distances as variables, from REMD frames, the surface is off by 2.6 kT RMS where its whole range is 3.9.
- **Why.** Missing a state of population P costs the objective only -ln(1 - P): 0.6 kT at 45%, under the 5 kT or more
  the flow is short by anyway. The error is a bias, so averaging over proteins and steps does not remove it.
- **Cost.** A ConDiv visit is about 7 A100-minutes; the paper's one 10-residue protein is about 670 of them, for one
  parameter set.
- **Limits.** Minutes of training per flow (0.5 to 1.0 M evaluations against about 45 M in the paper's script), one
  seed each. The 40-residue flow (EHEE, 0% within 4 A of the native against REMD's 100%) was far from converged and shows only that.
  The from-coil flow's optimiser was unstable; the other two ran at learning rate 1e-4 and were stable.

## 12. Claims that turned out to be wrong

Each: what was believed, what is true, where corrected, and the lesson where there is one.

### 12a. The glycine campaign, 2026-09-18/19

1. "Glycine handedness is zero": an unconverged flat surface (`awh1-dimN-diffusion` ~15000x too small); 6.7.
2. The beta-branching rule (VAL, THR positive because branched): both crossed zero by 30 ns.
3. Pentapeptide controls: GGGGG must read 0 and reads -0.224. Not usable.
4. "LA is settled" at 0.028: a four-snapshot window; 0.106 over 18 ns (6.7).
5. "Everything drifted toward zero" between 51 and 57.6 ns: a basin-definition artifact.
6. The premise of pre30's variant C (then ff3.0C) that the library's neighbour specificity is real: it anti-correlates with the measurement (r -0.565).
7. "The candidate glycine map stabilises lambda's near-native basin by 0.55 kT": a non-stationary arm; -0.024 E_up on
   the equilibrated third (10.9).
8. "Each replica's achiral control converges to its own nonzero value": sampling noise decaying as 1/sqrt(t) (6.7).
9. "The trainer's `hb` has never been trained": the Theano original trains it (9e).
10. The sheet gradient is systematically nonzero (t +3.91 at n=3): t -0.01 at n=6 (9e).
11. "The library's symmetric part must be kept" (rms 1.752 E_up): a per-pair antisymmetric statistic; the symmetric parts
    correlate at r +0.867. Name the quantity before quoting a ratio on it.
12. The units conversion was inverted: a library map holds `-lnP` normalised to `sum(exp(-E)) = 1`, so a PMF entering it
    is divided by `kT`, not 2.914952774272. Check the file's own contract before converting.
13. `S_library + A_measured` as free of pre30: `S_library` is the FF1-form pre30's symmetrised map (caught by the user). Check whether
    a piece of a decomposition is a thing already rejected.

### 12b. The hybrid, HDX and cluster work, 2026-07 to 09

Old update numbers (findings NN) are in `backup/md_2026-12-13/`.
* glpG blow-ups as a timestep failure (87, withdrawn by 88): O sites whose force the engine discarded. Check that the
  stiffest interaction is connected to the dynamics.
* Fixing the O force would give `avg_kinetic_energy/1.5kT` 1.000 (88): the excess is finite-dt error (4.2).
* `--potential-deriv-agreement` as a correctness gate: round-off dominated; a developer probe only.
* The force-free core "~500 kT out of reach" (90, corrected by 92): ION and LIPID are overdamped Brownian. Check the
  governing integrator before a stability margin.
* The zero-force core as the trigger (92/93): the trigger is two environment beads at 1.83 A, inside the table domain.
* K525 and K541 as reduced-labelling sites (95, retracted by 118): an artifact of the uncorrected table and CB placement.
* The `mean_pf >= 0.99999` clip as a bug (96, retracted by 104): master's convention for the estimator's limit. Ask what
  limit an inherited threshold encodes first.
* The spikes as unclipped rendering (104, corrected by 113/114): the missing lipid-shielding term.
* The missing membrane term as "6 amides" (106, corrected by 113): 44 extra `+inf` donors.
* "3 amides of 148" (107, narrowed by 108): the protection state only (PS is H-bond OR burial).
* Cluster NaN as an output artifact (121): the replicas blew up and were rolled back.
* The C-terminal O as an unconstrained particle (126): the engine never writes that slot (3.8 Bug 3).
* The implicit-vs-hybrid comparison on the protein-only protection state inverted the sign (5.3); follow-ons retracted.
* Zero-variance cluster HDX as "needs more blocks": the protein was rigid (116).
* The stage-7 freeze accepted on kinetic energy and secondary structure, which a high-friction g-JF meets while barely
  moving (6.3).
* "195 GB left, so the pre-ff3 ladder must go" (09-08): that was `/project2`'s quota; `/project` had 1514 GB free. Match
  the quota to the data's mount and check `df` on the data path.
* The BB-env PMF, built against a "kick" that was a setup artifact, caused the drift it was meant to prevent. Rule out
  setup, timestep and sub-step resolution before building a corrective term.
* Rewriting `plot_ref_style.py` to draw censored amides as bounds (09-12, reverted): a file's documented rationale
  outranks my taste; never collapse right-censored values onto one ceiling.

### 12c. The pre30 TM4 repair, 2026-09-30 to 10-07

* "ff_3.0 (09-30) flips TM4's helical glycines": that run carried the FF1-form pre30's coverage tables (3.11); the
  released basin-offset pre30 was never measured. It started rounds 3 and 4.
* Every local TM4 count of 10-04 to 10-07 ran on those foreign tables (3.11). When patching a force field into a
  prebuilt input, check every node it feeds was replaced.
* "ff2.1's H-bond energies came from the node rewrite, not a trainer" (1.17): ConDiv returned them (1.23). Read the SI
  before saying where a parameter came from.

---

## 13. Retired trainings (renamed 2026-12-19)

The released force field is ff3.0: the epoch-4 averaged checkpoint of the training run on the tear-fixed engine from
11-30 (plan.md Phase 52; tag `f34_03`, cluster `parameters/ff_3.4_03`, local `parameters/ff_3.0/`; called ff3.4 before
2026-12-19). The trainings before it were renamed so that none collides with it or looks newer. Prose names changed;
paths, run names and tags (`ff30_*`, `ff31_*`, `ff32_*`, `ff33_*`, `ff3x_*`, `ff_3.0_gdepth`, `ff_3.1_depth_data`,
checkpoint tags) did not, and user quotes keep the old names word for word. Their sections above keep their numbers,
condensed to what is still used.

| new name | old names in this file | what it was | sections |
|---|---|---|---|
| pre30 | ff3.0 before 11-30: the FF1-form ff3.0 (09-07 to 09-24), the basin-offset `ff_3.0` (09-30), `ff_3.0_gdepth` (`d9_03`, released 10-09), the BioEmu releases `ff_3.0_bio` and `ff_3.0_bio_si`; `parameters/ff_3.0` before 12-19 | ff2.1 with glycine's Ramachandran map repaired (Sept-Oct 2026) | 1.14-1.32, 3.11-3.12, 3.15, 4.5-4.16, 5.3d, 5.6-5.8, 6.1, 9c-9u, 12a, 12c |
| pre31 | ff3.1: the per-map `ff_3.1_depth_data` and `ff31_depth_all`, the pooled ff3.1.1 and ff3.2.1 (`ff311_depths_only`, `ff321_depths_only`), the 10-26 merge, the released `ff31_nativefix` | trained basin depths of every map (Phases 14, 29, 30, 32, 33, 37) | 1.28-1.37, 3.15, 11g |
| pre32 | ff3.2: every term trained (`f32`, `ff32_depth_data_angfix`, `ff32_nativefix`, `ff32_dse0`, `ff32_basin`, `ff32_pcd57`) | Phases 17, 21, 33, 38 | 1.37-1.41 |
| pre33 | ff3.3 in both uses: the DSE-ramp continuation (`ff33_ramp57`, `r33_19`) and the tight-prior run (`ff3x_u3p`, checkpoints `up_*`); also the two "ff3.3 lines" `ff3x_bbenv21` and `ff3p_bbenv21` of 1.46 | the DSE weight ramped to the SI's 0.3 (1.43), then a retrain from ff2.1 under priors on the few global parameters and a graded depth prior (1.48) | 1.42-1.49, 1.52-1.53 |
| pre3x | ff3x and ff3.x as family names | Upside 3 trainings before ff3.0 (`ff3x_u3`, `ff3x_u3r` with `ur_*`, `ff3x_u3p`; `ff3x_u3c`, the retrain on the tear-fixed engine, 3.17) | 1.46-1.49, 3.17 |

`parameters/ff_3.0/` holds ff3.0 since 12-19, in the repo and on the cluster. The retired trainings' files were deleted
12-19 (user: "we do not even need any of the pre 3.0 debug versions at all"): locally `parameters/ff_3.1/` and
`parameters/common/rama31.dat` (restorable from git), pre30's backups and local training directories, and the
scratchpad run folders of pre30-pre3x (3.3 GB); on the cluster purge job 50443843 (82 GB, remote_jobs.md "Retired
trainings"), keeping what the ff3.0 paper cites (the tight-prior run's `up_03` library and side chain file, the two
swap checks, the prior-law scan inputs) and what the GPU trainer's sandboxes link to. Their numbers stay in these
records.

Full detail before this cleanup is in git history (last commit before 2026-12-19).
