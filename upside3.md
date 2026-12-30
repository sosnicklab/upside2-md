# Upside 3

**Status (2026-10-29).**
* Names (2026-12-19): ff3.0 is the released force field (tag `f34_03`, cluster `parameters/ff_3.4_03`; called ff3.4
  before 2026-12-19). The trainings before it are pre30, pre31, pre32, pre33 and pre3x (1.4); the GPU below was
  validated on pre31, called ff3.1 then.
* The engine audit (goal 1) closed on 2026-10-22 (4.3); the defect ledger is `findings.md` 3.14. The harness reran
  clean on HEAD on 10-29 (plan.md Phase 24 item 2c).
* Its validation on ff2.1, the gate of stage S1, is running on midway2 (4.4): 29 of 32 Peng arms complete at 08:25
  10-29, glpG REMD block 4 of 4.
* No Upside 3 training has run. Every ConDiv chain so far, Phase 33's included, runs on the pre-audit engine (5.4).
* The GPU (track G) started 10-29 (10.3, plan.md Phase 35): the device engine runs every ff2.1 and pre31 node, BP
  included, and the hybrid's nodes and g-JF dynamics. V1 passes per node, the hybrid's and pre31's included, on the
  Mac's host backend, the K80, V100, RTX6000 and A100; V2 by seeds passes on the K80 and V100 for 1ubq (ff2.1 with
  and without rotamer, pre31) and for the hybrid, whose V2 had found the GPUs running the lipids 0.35% hot, from the
  g-JF position update's force term rounding away (A239, fixed on both engines, 10-30). V3, REMD melting of 4 Peng
  proteins on ff2.1 and pre31 at a tenth of their duration, passes on the V100 (10-31; T_mid within 3 K). glpG's V2
  and TM4 block agree (11-03); the mdCATH panel, batches of different proteins, agrees on both force fields (11-04).
  Complete 11-06 (plan.md Phase 35): the hybrid's stage 7.1, area per lipid, barostat and rigid groups stay on the CPU
  at the user's word ("hybrid preparation can be on CPU").
  **Ready now** by `upside --gpu` in the GPU development tree (`/beagle3/trsosnic/yinhan/upside3_gpu`, on a V100,
  A100 or RTX6000) for soluble proteins on ff2.1 and pre31, one protein or a batch of different ones per process
  (REMD ladders, panels). The hybrid's stage 7.0 REMD runs there too (`run.py` `remd_engine = "gpu"`) and agrees
  with the CPU on V1, V2 and glpG's TM4 block, but its ladder is not closed; its preparation stages and NPT runs
  stay on the CPU. Not yet in the Upside 3 tree (plan.md Phase 35 "Resume here"). How to run it, the examples
  included: 10.5.
  Speed, one GPU with 4 host cores against one 28-core broadwl node: the mdCATH panel's batches of 88-92 proteins 1.4-1.5
  times on a V100 and 2.0 on an A100; a protein REMD with 4 ladders on a V100 as fast as 14 broadwl cores; glpG's
  48-replica REMD 14 times on a V100 and 18 on the A100 (plan.md Phase 35).
* Waiting on the user: the side-chain model and the starting parameters of the base force field (section 7), and the
  other decisions of section 11.
* Proposed 10-29 (user): side-chain pair tables coarse-grained from an all-atom force field, with only a correction
  trained, and the hybrid's side-chain/lipid tables changed with them (7.4). 11-02: a second version coarse-grained
  from dry MARTINI's side chains, to be tried beside it (7.4). Recorded; BU1 waits on the user.
* Proposed 11-02 (user): the carbonyl O integrated as a particle. Jumper's loop places it from N, CA and C at every
  evaluation and pulls its forces back onto them (7.5). Recorded, to be checked and implemented later.
* Not blocked by any other step: S2's cluster sync and training tree (5.4), and the baselines that do not depend on the
  base (H2, B1), each started on the user's word as section 8 records. The units module and G1 wait on the units
  option.

Records: plan.md Phases 21-34 (history and status), `findings.md` 3.14 (ledger), `remote_jobs.md` (cluster jobs).
Files are listed in section 12.

## 1. Scope

### 1.1 What Upside 3 is

martini-dev is Upside 3, a new version that branches off master (user, 10-19). Master is the record of Upside 2 and
the coding-style reference; it is not a parity target and is not changed.

* **A new release, not a patch series on ff2.1** (user, 10-19). No fix is measured against ff2.1 or master for
  attribution. The list of changes, without per-fix effects, is published in the ff3.0 paper's SI (user 12-16; 1.5).
  Each fix is still proven correct (2.1);
  the debug as a whole is validated on ff2.1 runs (4.4), and Upside 3 as a whole at stage S6 (9.1). Master and ff2.1
  stay as released.
* **Clean slate.** No legacy layers, deprecated wrappers or options kept only for compatibility (AGENTS.md).
* **ff2.1 during development.** ff2.1 configs keep running while Upside 3 is developed (user 10-22: "keep ff2.1
  useable for now"). Upside 3 refuses ff2.1 at release (S7, 9.3).

### 1.2 Goals and priorities

The user set five goals on 10-19:

1. **Debug the whole repo.** Find every bug ourselves, as Jumper did with Claude on master; master's code first
   (section 4).
2. **Unit alignment.** Run Upside in standard units without conversion, if that can be done (section 5).
3. **New parameters,** chosen after the side-chain verdict (section 8).
4. **Fold large proteins de novo** (8.3).
5. **GPU support,** with one force field for CPU and GPU, never trained twice (section 10). User 10-29: the GPU
   "should produce the same results as the current ffs, without retraining or training another version of ff".

Two later rulings shape goals 3 and 4:

* User 10-26: the large-protein fix must include a change in the force field's design, not only in its training.
* User 10-28: change what the training fits, "the highest priority is HDX. The one following it is large protein
  performance, then by IDR sequences".

Goals 3 and 4 are therefore one program of training changes (section 8), taken in that order.

Why the stages of section 3 run in their order:
* Every Upside 3 training runs on the audited engine, since each defect found was carried by the trainings that ran
  before it (4.1), and a training is weeks of cluster time.
* The GPU port is written against the audited engine in its final units, so that it is written once. Its target is
  the current force fields (10.2), so it does not wait for the training changes.

### 1.3 The hybrid

The dry-MARTINI hybrid (the Upside protein in an explicit dry-MARTINI membrane) is in the Upside 3 tree but is not
one of the five goals.

* It was audited with the engine: the seven branch-only review units (4.2).
* The user uses it as a validation case (10-22: "glpG hybrid simulation with ff2.1 ... as a validation for our
  entire debug").
* The user asked for hybrid work on Upside 3: the job scripts (10-22, A232) and glpG in a DDM micelle with pre31
  (10-26, plan.md Phase 31).

Whether it is a product goal is open (11, item 14). The answer decides whether the GPU's d2 route is in scope (10.3)
and whether `martini.h5` moves to native units (11, item 2). Its side-chain/lipid tables change with the side-chain
pair tables if 7.4 goes ahead.

### 1.4 Definitions

**Force fields.**

| name | what | where |
|---|---|---|
| ff2.1 | the released force field of the FF2 lineage (Peng 2022), probabilistic (BP) side chains | `parameters/ff_2.1` |
| c9, ff_2.1_ctrl38 | `ff21_ctrl_dt009`, ConDiv's control retraining of ff2.1 (BP); ctrl38 is its step-38 force field | `$P/training/` |
| `ff21_nobp_dt009` | the same with deterministic (no-BP) side chains | `$P/training/` |
| ff3.0 | the released force field (tag `f34_03`, cluster `parameters/ff_3.4_03`; called ff3.4 before 2026-12-19): ff2.1 retrained on the tear-fixed Upside 3 engine, every Ramachandran basin depth under one graded prior (plan.md Phases 52-53, `ff30.md`) | `parameters/ff_3.0`, which holds the release since 12-19 (pre30 before) |
| the base | the starting parameters of Upside 3's training program; not chosen yet (section 7) | |

`$P` is the ConDiv tree `/project/trsosnic/yinhan/upside2-md-mdw2`.

#### Retired trainings (renamed 2026-12-19)

The trainings before ff3.0 were renamed so that none collides with the release or reads as newer. Prose names
changed; paths, run names and tags did not.

| name | called before 2026-12-19 | what it was | where |
|---|---|---|---|
| pre30 | ff3.0 (`ff30_gdepth_dt009`, cluster `ff_3.0_gdepth`) | ff2.1 with glycine's Ramachandran map repaired (Sept-Oct 2026) | `parameters/ff_3.0` until 12-19; git history |
| pre31 | ff3.1, released 10-26 as the merge of ff3.1.1 and ff3.2.1 | its `rama.dat` (`5b66c78a`) carries trained basin depths for every map; the other five files are ff2.1's. Phase 33's `ff31_nativefix` continued it on the fixed native target, depths only | `parameters/ff_3.1`, deleted 12-19 (git history); `$P/training/` |
| pre32 | ff3.2 | every term trained (Phases 17, 21, 33, 38), among them Phase 33's `ff32_nativefix` from pre31 on the fixed native target (user 10-28: "call it ff3.2") and `ff32_pcd57` (`ff_3.2_p57_09`) | `$P/training/` |
| pre33 | ff3.3 | the DSE-ramp continuation `ff33_ramp57` (`r33_19`), then the tight-prior run `ff3x_u3p` (`up_*`, `ur_*`), ff3.0's parent recipe | |
| pre3x | ff3x (family) | Upside 3 trainings before ff3.0: `ff3x_u3`, `ff3x_u3r` and `ff3x_u3p` on the engine before the singularity fix, and `ff3x_u3c`, prepared on the fixed engine and cancelled at its gate (11-30), whose inputs and relaxation visit ff3.0 reused | |

Full detail before this cleanup is in git history (last commit before 2026-12-19).

**Labels.**

| label | meaning | section |
|---|---|---|
| S1-S7, G | the stages of the roadmap and the GPU track | 3 |
| H1-H5 | HDX steps | 8.2 |
| L1-L6 | large-protein steps | 8.3 |
| D1-D4 | the large-protein design changes, inside L6 | 8.3 |
| B0-B2 | IDR baseline steps | 8.4 |
| I1-I3 | IDR candidates | 8.4 |
| BU1-BU6 | bottom-up side-chain pair tables | 7.4 |
| F0-F5 | the side-chain forms of 7.4's diagnostic | 7.4 |
| G1-G5 | GPU steps | 10.3 |
| V0-V3 | the GPU verification ladder | 10.2 |
| A+, B, C, D | units options | 5.2 |
| A1-A237 | the defect ledger (`findings.md` 3.14) | 4 |
| P1, P2 | review units: the 18 that cover master's code, the 7 that cover branch-only code | 4.2 |

**Terms.** An *energy term* is a node of the potential, evaluated from spline tables. An *objective term* is a part of
ConDiv's training objective: the native-state contrast (NSE), the denatured-state contrast (DSE), and the ones section
8 proposes.

### 1.5 Changes from Upside 2

User 12-16: the ff3.0 paper's SI (section S1, `~/Documents/ff3paper/si.tex`) lists the changes briefly, by kind, not
defect by defect. This is the same list with ledger ids (`findings.md` 3.14 unless named). Upside 2 is master
(`288d1fe`); Upside 3 is the engine ff3.0 trained and was tested on, A1-A242 (`upside3-train-core`, upside `20850f77`).

* **Count.** 242 ledger rows plus two found just before the audit (findings 3.12, 3.13): 244, of which 163 are in code
  master also has (161 rows marked "yes", 3.12, 3.13).
* **Added beside master.** The dry-MARTINI hybrid (MARTINI potential, g-JF, box and barostat, preparation, analysis);
  the GPU engine (`src/device_*`, section 10; deployment to the cluster trees open, plan.md Phase 35); the trainer in
  `training/` (plan.md Phase 46).
* **Energies and forces.** 3.13, backbone desolvation's covering types: before A242 the one term that moves on the E_up
  scale at fixed coordinates (median 0.20, max 1.05 E_up; every other term within 6e-3 over 16 Peng proteins x 11
  frames; BBA's random start 6.3 E_up in `backbone_pairs`, open, 4.4). A242, the side-chain core singularity
  (findings 3.17). BP: A34 (floors before normalising), A20 and A95 (stop test). Smaller: A27 and A108 (alignment), A33
  and A82 (angular splines), A101, A238 and A240 (H-bond), A138 (`mag`).
* **Parameter derivatives.** 3.12 (pair angular gradient mixed the residues), A29 (backbone desolvation weights), A30
  (H-bond entries 4-11), A31 and A87 (coverage zeros), A98, A99. Every derivative exact or raising (2.1). A150 and
  A181: the Rama maps are parameters.
* **Sampling.** A7 and A148 (REMD momenta move with the coordinates, scaled by sqrt(T_dest/T_src)); A4, A77 and A147
  (swap schedule and labels); A149 (thermostat); A43 (MC momenta); A156 and A158 (jump and pivot moves); A11 and A42
  (random streams per seed, continuations bitwise); A44, A45 (annealing end, first thermalization).
* **Config writer and trainer.** A25 (restraint pairs within a residue), A116 (random initial structures), A16, A17,
  A53, A94 and A231 (chain breaks), A13, A51 and A52 (trans-cis), A14 and A119 (`--fix-rotamer`); A193 (SARW as the SI
  defines it), A204 (closed-form numpy, older checkpoints refused), A194, A195, A199.
* **Build and I/O** (A28 and A241 branch-only). A28 (Mac NaN tests compiled out), A241 (flush-to-zero in every
  process), A176 (silent HDF5 conversion).
* **The rest.** The hybrid, which the paper uses only for test 4 (A46-A47, A56, A67-A76, A79, A83, A102-A103,
  A139-A143, A159-A163, A183-A188, A190-A192, A226, A232-A236). Not in the paper's runs: membrane terms (A2, A10,
  A35-A39, A105, A164-A172), HDX and analysis scripts (A61-A65, A80-A81, A200-A203, A214-A221). Input preconditions,
  deleted dead code (A32, A48, A55, A60, A84, A89-A90, A97, A104, A124, A131, A154, A180, A189, A229), docs.

## 2. Standards for every step

### 2.1 Engine changes

Every change to the engine or to a config writer follows the audit's method (4.2):

* **A claimed defect counts only after someone other than its finder reproduces it,** with a failing measurement or a
  minimal reproducer. Refuted claims are recorded too.
* **Fixes go in one at a time.** Each needs:
  * its reproducer to pass;
  * its node to pass `tests/node_fd.py` (forces and parameter derivatives against fourth-order differences; a
    flagged direction is settled by `tests/line_integral.py`);
  * `tests/regress.py compare` against the build before the change to show every other path bitwise unchanged.
* **Every parameter derivative is exact or raises "not implemented"** (A29-A31).
* **NO GUARDS, spline tables only, and each table equal to its published form** (AGENTS.md).

### 2.2 Training changes

A training change is a new energy form, a parameter set released from freezing, or a new objective term. Each one:

1. **Answers a measured defect,** with its predicted effect written down before training. A candidate whose defect is
   not yet measured stays a candidate (D4 waits for its measurement).
2. **Goes in the term that carries the defect** (findings 10.13).
3. **Is a spline table read from `.h5`, if it is an energy,** so the GPU kernels can carry it too. New forms are
   allowed: D1-D3 are new forms.
4. **Passes the audit's parameter-derivative harness** before any training.
5. **Runs on the audited engine,** in the Upside 3 training tree (5.4).
6. **Names the parameter groups it trains.** Every other Adam group is held at its start. This is the user's Phase 29
   decision ("every Adam group held at ff2.1"), under which pre31's depth training left the native panels level with
   released ff2.1 (7.3). A change that must co-train the trained tables says so; 7.3 sets what that needs.
7. **Is trained as the only change against a control** (findings 10.17), and is judged on the native panels as well as
   on its own target.

**Accumulating accepted changes (proposal).**
* Changes are accepted one at a time, and the control of each change is the last accepted force field. The accepted
  changes accumulate into the release.
* Candidates of different tracks may train in parallel against the same control. When more than one passes, they are
  combined, and the combination is trained and tested again before it is accepted.
* Precedents (literature read 10-29):
  * a99SB-disp changed its parameters in sequence, each step refit and the final set tested on held-out proteins
    (Robustelli et al. 2018, PNAS, full text). The sequence was a torsion refit, then water dispersion, then the
    backbone O-H Lennard-Jones together with the torsions.
  * CALVADOS 2 tested its cutoff change alone before refitting its lambda set (Tesei and Lindorff-Larsen 2022, Open
    Res Eur, full text in part).
* Not taken: joint fitting of every target at once, as ForceBalance does with a weighted sum and a regularization (Wang
  et al. 2014, J Phys Chem Lett, abstract and manual). A ConDiv training takes weeks, and a joint fit cannot say which
  change caused a loss.
* What the held-out panels catch: Greener 2024 (Chem Sci, full text) fitted 108 parameters jointly on 4 folded and 4
  disordered proteins, and held-out folded proteins lost secondary structure (HEWL, BPTI).

**Acceptance rule (proposal; today only H5 has a threshold).** A change is accepted when:
* its target moves the predicted way, with a 95% interval that excludes zero; and
* on each native panel (2.3), the lower 95% bound of the paired difference against its control is at or above -δ. δ is
  fixed before the training, from the paired difference between two seeds of the control.

### 2.3 Test sets and reading rules

| set | size | observable | used for | where defined |
|---|---|---|---|---|
| 44-domain panel | 44 Charron CATH domains of 50-75 residues, 4 seeds; at each epoch end 176 runs at dt 0.015 | native start: folded fraction (Q at or above the all-atom 5th percentile) and TM-score, against all-atom ff99SB-ILDN at 300 K | native panel; every training's epoch ends | findings 1.37; `ff3_selection/` |
| mdCATH panel | 89 domains, 30 per bin of 50-100, 101-150 and 151-250 residues, 4 seeds | the same, against CHARMM22* at 320 K | native panel; the size trend | plan.md Phase 19 |
| Peng benchmark | 16 proteins, native and de novo, 14-replica REMD on Peng's Table S2 ladders | TM-score; Peng's FF2 0.55 native, 0.42 de novo | the debug validation; folding | findings 11b, 1.21 |
| de novo benchmark | 8-12 single-domain proteins of 50-250 residues with published in-vitro refolding (L1, to be built) | nonlocal Q and RMSD_100 or TM-score from coil, with REMD | large proteins | 8.3 |
| HDX test set | EHEE_rd2_0005, HEEH_rd4_0097, Ub psWT (H3) | censored Spearman of dG_HX; Upside FF2 0.61, 0.43 and 0.32 | HDX | 8.2 |
| IDR panel | 16 SAXS entries, 14 sequences (B0) | Rg against experiment, sequence dependence, pairs | IDRs | 8.4 |
| glpG hybrid | glpG-RKRK-79HIS in POPE/POPG, 48-replica REMD on T 0.70-0.90 | KE/1.5kT, C-N bonds, DSSP per TM helix, TM4 protection | the hybrid | plan.md Phase 24 item 2b |
| ConDiv held-out | 46 of the 456 training proteins (seed 20260928), held out of the depth update only; at its sample-size floor | gradient pull | training diagnostics | `training/ConDiv.py` (`heldout_seed`) |

* **Training sets stay apart from every test set,** checked by family (H4, I1).
* **Convergence follows findings 10.37:** the seeds of one entry must agree, and an entry whose seed spread exceeds its
  distance from experiment is reported as unresolved.
* **Reading rules are fixed before the data.** B0's rules (8.4) are the model.

## 3. Roadmap

| stage | work | waits on | output | gate | detail |
|---|---|---|---|---|---|
| S1 | engine audit; its validation on ff2.1 | nothing | the audited engine, A1-A237 | closed 10-22; validation gate below | 4 |
| S2 | units module; Upside 3 training tree; cluster tree synced | S1; the units module also on the units option (11, item 2) | a training tree running the audited engine and trainer | the tree's build bitwise equal to the locally tested build on the harness fixtures | 5 |
| S3 | base force field: side-chain model and starting parameters; the base's temperature calibration; the control training of 7.3 if a change needs it | S2; the user's choices (11, items 3-4) | the base, the training temperature mapping | 7.3 | 6, 7 |
| S4 | baselines (measurements, no training): H2-H4, L1-L3, B0-B2 | S3; H2, L3 and B1 can run earlier on ff2.1 and pre31 | each track's target numbers | each baseline's reading rules | 8 |
| S5 | training changes, one at a time: H5; L4-L6; I1-I3; the rest | S4, per track | accepted changes | 2.2 | 8 |
| S6 | validation and Upside 3's own calibration | S5 | the Upside 3 force field, its calibration, rebuilt MARTINI tables | 9.1 | 9 |
| S7 | release: Upside 3 refuses ff2.1 | S6 | Upside 3 | 9.3 | 9 |
| G | GPU, G1-G5 | G1: S1 and the units option; G2-G5: G1 | the current force fields on the GPU, with the CPU's results | V0-V3 | 10 |

**S1's validation gate (proposal; the records name the comparators but set no threshold).**
* Peng, native starts: the paired TM-score difference against the released-ff2.1 arms has an interval that includes
  zero. Measured 10-27: +0.012 [-0.001, +0.028].
* Peng, de novo: the difference lies within the spread of the seed replicates (running), or is diagnosed.
* glpG: KE/1.5kT, C-N bonds and TM helicity as Upside 2's, except TM4, whose loss the paper attributes to ff2.1's
  untrained backbone Ramachandran potential and its loop-only glycine alpha_L bias (findings 3.15; 12-28).

**What runs in parallel.**
* S2 needs no decision but the units option.
* S4's baselines run alongside each other: H3 and L2 on midway2, B1 and B2 on the Mac.
* S5's trainings follow 2.2's accumulation rule.
* G runs beside S2-S7. A term that S5 accepts is ported when it is accepted (10.3).

## 4. Engine audit (S1)

### 4.1 Defects known before the audit

Defects that trained force fields carry, found before the audit:
* the BP stop test (`rotamer.cpp`, the belief deviation without `fabs`; Jumper's report, fixed 2026-09-26): ff2.1 and
  pre30;
* findings 3.12, the pair term's angular parameter gradient (`interaction_graph.h`): every ConDiv run before 10-18;
* findings 3.13, `environment_coverage_hb`'s covering-residue types: ff2.1 and every training so far (below).

**The 3.13 defect** (fixed 2026-10-19).
* `environment_coverage_hb` gave each covering side chain the type of the H/O site whose index equals its residue
  number. So only 7-9% got their own type, and each NH/CO's burial summed scrambled weights (0.56 ASP to 2.12 TRP).
* The same code is in master; it does not depend on size.
* On ff2.1 the effect is small: backbone desolvation -0.1 to +0.2 E_up at the natives and +0.05 to +1.3 at the
  globules, no other term moving, native-start dynamics within single-run noise. So it is not a cause of the
  large-protein failure (8.3).
* ff2.1 and every training so far ran with it; Upside 3 trains with it fixed. Fix and verification: findings 3.13,
  `envfix/` (section 12).

**The first pass** (10-19, `audit_report.md`) seeded the audit. It found:
* build flags that compiled `isfinite` out on the Mac only;
* an AddressSanitizer read of atom -1 in `DihedralCoord`;
* three bugs in `Concat`;
* candidates in `CurvatureChange` and the thermostat;
* 708 compiler warnings with no real bug beyond `Concat`'s;
* no test suite. The harnesses of 4.2 are now `tests/`.

Its items went into the audit's units. The confirmed ones are ledger entries, for example A1 (`DihedralCoord`), A25
(`make_restraint_group`), A28 (the Mac build flags), A29-A30 (the incomplete backbone desolvation and H-bond parameter
derivatives), A37 (`CurvatureChange`), A55 (`Concat`), A62 and A64 (the HDX analysis factors), and A68 (the hybrid
stage-string trap).

### 4.2 Method

1. **Harnesses first:**
   * fixtures covering every `advanced_config` option, plus a regenerated hybrid seed;
   * per-node finite differences of forces and of parameter derivatives, with tie maps, against a float64 oracle;
   * a numpy oracle of each writer's index meaning;
   * a bitwise regression harness, so a fix is shown to change only what it means to;
   * a sanitizer and build-flag matrix;
   * invariance and statistical tests: equipartition, MC detailed balance, replica exchange on a harmonic ladder.
2. **Units of review.**
   * P1, 18 units covering every master file exactly once: engine graph, coordinate nodes, placement, BP, interaction
     graph and splines, H-bond, environment, local backbone terms, membrane, driver and replica exchange, MC, I/O,
     config writers, parameter glue, analysis, examples, build, and shipped parameters.
   * P2, 7 units covering the branch-only code: MARTINI potential, hybrid coupling, g-JF integrator, box and
     barostat, hybrid preparation, hybrid analysis, and ConDiv.
   * A writer/reader registry lists 80 node prefixes, so each node is reviewed from its C++ reader and its Python
     writer together. Findings 3.13 and 4.17 were writer/reader mismatches; findings 3.12 sat in a parameter-derivative
     path that energies and forces never use.
3. **Two independent reviewers per unit.** The trained nodes go first: interaction graph, environment, BP, H-bond,
   placement, config writer.
4. **Claims, fixes and verification** as 2.1.

### 4.3 Closure

A unit closes when:
* both reviews are in;
* every node passes force and parameter finite differences and the invariance tests;
* the sanitizers are clean; and
* every registry pair is checked.

Every unit closed on 10-22 (`scratchpad/upside3_audit/closing/`; plan.md Phase 24 item 2a). On 10-29 the harness
reran on HEAD on the Mac Studio (plan.md Phase 24 item 2c):
* regress was bitwise against the 10-27 records;
* the invariance tests passed;
* the index oracle was clean after its own fix (A237);
* node_fd's flagged directions line-integrated to noise, once the channel potential's steps were removed (4.5).

### 4.4 Validation of the debug on ff2.1

User 10-22: "submit Peng 16 validation protein with ff2.1 and glpG hybrid simulation with ff2.1, on midway2, as a
validation for our entire debug".
* Both run on the Upside 3 tree (`/beagle3/trsosnic/yinhan/upside3`).
* The comparators are the released-ff2.1 arms on the pre-audit binary and Peng's FF2 (Table S2, Fig S4).

Results so far (findings 3.14 "The core against Upside 2", 3.15; 10-27):
* **Hamiltonian at identical coordinates.** Only `bb_sigmoid_coupling_environment` (the 3.13 fix) moves at the E_up
  scale (median 0.20, max 1.05 E_up).
* **Peng, native starts.** Mean TM 0.564 against 0.552, +0.012 [-0.001, +0.028], Wilcoxon p 0.52. The engines agree.
* **Peng, de novo.** On 9 of 16 (10-27) 0.437 against 0.461, -0.025 [-0.051, -0.003], p 0.051, carried by top7
  (-0.108) and alpha3d (-0.071). On all 16 (11-02) 0.396 against 0.427, -0.030 [-0.049, -0.014], p 0.0042, lower in
  14 of 16, so the gap is broad, not two arms.
  * Reweighting each engine's frames by the other's Hamiltonian predicts -0.002, so the energy change does not explain
    the gap.
  * The seed replicates (seeds 1, 101, 202) measure the run-to-run spread.
* **Open:** on BBA's random start `backbone_pairs` differs by 6.3 E_up and `rotamer` by 4.0, not diagnosed.
* **glpG.** It matches Upside 2 except TM4, which ff2.1 loses on Upside 3 already in preparation stage 7.0 (DSSP alpha
  0.44 at T 0.70 against 0.93-0.96).
  * pre30 holds TM4 on Upside 3 (0.88 at the end of stage 7.0). The paper attributes ff2.1's loss to its untrained
    backbone Ramachandran potential, whose loop-only glycine statistics give an alpha_L bias applied to helical
    glycines (findings 3.15; 12-28).
  * pre31 holds it less well: 0.74 at T 0.70 in its one REMD block, falling within it (pre30 0.85 over
    three blocks; findings 3.15).
  * Which force field the hybrid's HDX uses is the user's call.

State at 08:25 10-29 (`remote_jobs.md`): 29 of 32 Peng arms complete; glpG blocks 1-3 done and block 4 running,
blocks 2-3 not read.
S1's gate is in section 3.

### 4.5 Open engine items

| item | what | blocks | where |
|---|---|---|---|
| U1 | DONE 11-22 (findings 3.14 A241): `-ffast-math` on compile lines only, so no cluster build sets flush-to-zero; two midway2 builds compared, 0 of 4064 regress arrays differ | every Upside 3 training shares the U1 build | plan.md Phase 41 |
| U2 | `sse2neon.h` is an unpinned Homebrew header whose defaults set the Mac's `_mm_rcp_ps` accuracy | Mac builds' reproducibility | same |
| U4 | the g-JF round evaluates the forces once more than it needs, about 20% of a hybrid's cost; skipping it needs to know that nothing moved the coordinates since the last evaluation | performance only; after correctness work | same || cluster tree | the Upside 3 tree carries A231, A234 and A235; A236 (`dihedral_spring`) and A237 are local only | S2 | `remote_jobs.md` |
| BBA | 6.3 E_up in `backbone_pairs` on one random start | S1's gate if it bears on the de novo gap | 4.4 |
| channel potential | DONE 12-16 (item 15): the energy steps with no force (below) removed by a smooth score and a smooth slab switch | the membrane retraining (plan.md Phase 56) | findings 3.14, after the ledger; findings 11h |
| container | A213 deleted `.devcontainer/`; a container for Upside 3 is written when there is a runtime to test it on | nothing | plan.md Phase 24 |

**Items of the running Upside 2 campaign that await a NO GUARDS ruling** (11, item 13):
* `run_remd.py` rolls NaN replicas back and continues, a guard under NO GUARDS. It is kept unchanged so that glpG
  stays comparable across campaigns, and it is not in the repo.
* The HDX analysis items of findings 5.5.
* Three checks in the hybrid code.

**The channel membrane potential** (`--channel-membrane-potential`).
* **Cause** (master's voxel score, replaced 12-16). Its `surface` score counted the orientations, of 20 about the
  membrane normal, in which a residue's CB faces the lipid, on voxels. The score had no derivative (master's
  `Surface::propagate_deriv` is empty), so `cb_surf_membrane_potential` and `hb_surf_membrane_potential` changed
  their energy with no force behind the change. MD felt none of it, while the logged energy, pivot MC and replica
  exchange read it, the mirror of A105.
* **Along each CB placement parameter** on 1rkl_channel: 88-149 steps over node_fd's stencil range, single steps up to
  1.4 E_up. With the steps removed the energy line-integrates to noise, so the derivatives are right.
* **In dynamics** (10-29; 1rkl_channel at T 0.85, dt 0.009, 180 time units, positions every step):
  * The score changes on 19,988 of 20,000 steps, a median of 8 of 31 residues per step.
  * The part of the channel energy no force carries changes by 0.22 E_up rms per step, 0.88 over 0.9 time units and
    1.43 (1.7 kT) over 9 time units. The channel energy's own standard deviation over the run is 1.66 E_up.
  * A smooth term on the same frames (`rama_map_pot`, Simpson's rule per step) leaves 0.012 and 0.33 E_up at the
    same lags.
  * The energy is exactly invariant under xy translation, as a flat membrane's must be.
  * One fixture at one temperature (`channel_steps.py`, `channel_simpson.py`, section 12).
  * Again 12-16 on the MacBook Pro, a frame every 3-step round, each term's force-less part by the trapezoid rule:
    0.24, 0.87 and 1.55 E_up accumulated over 1, 100 and 1,000 frames, against 0.13-0.14, 0.52-0.53 and 1.4-1.9 for
    `rama_map_pot` on the same frames.
* **Decided 12-16: smooth** (item 15; user: "Fix it"). `surface.cpp`'s score is now smooth, fit to the voxel score
  over the 45 membrane training channels (rms 0.185 over in-slab residues, the same side of 0.5 for 88%), and the
  channel nodes' switch at +-half_thickness is a compact sigmoid over +-2 A, the knot spacing of `cb_energy`, so away
  from the slab's faces the model is Peng's. node_fd bad 0 on both channel nodes, the score's path into the CB
  placement included; regress against the voxel build moves only the channel fixtures and the score; on
  1rkl_channel the channel term's force-less part is 0.046, 0.14 and 0.45 E_up over 1, 100 and 1,000 frames (voxel
  score 0.24, 0.87, 1.55), below the smooth Rama control's 0.13, 0.57 and 1.72; turning a protein about z moves its
  channel energy by at most 0.02 E_up. The voxel engine survives only in the cluster tree that runs the membrane
  validation's reference arm.

## 5. Foundations (S2): units and the training tree

### 5.1 Units: what was found (`units_report.md`)

**Upside's units are reduced.**
* kT at T_up = 1 is 1 E_up; lengths are in A; every backbone atom has mass 1 m_up (12 g/mol).
* The implied time unit is 1 A x sqrt(12 g/mol / 2.915 kJ/mol) = 0.203 ps, so dt 0.009 is 1.83 fs. Master's README
  says Upside times "should not be interpreted as picoseconds".
* The hybrid runs its own calibrated clock of 40 ps per step, whose origin is not recorded.

**The kJ/mol value of E_up is a calibration, not a unit.**
* 350.588 K is 298 K / 0.85, Peng's temperature calibration of FF2 (section 6). kB x 350.588 K = 2.915 kJ/mol is the
  E_up of AGENTS.md's table.
* Writing the parameter files in kJ/mol would bake one force field's fit into every number, and a retrained Upside 3
  needs its own calibration.
* The MARTINI conversion factor is this same calibration: the hybrid's protein-lipid balance depends on it.
* Some terms are evaluated at a fixed reference kT at any simulation temperature (6.1). Any change of units keeps them
  there.

**Where units sit in the code.**
* In C++: 45 implicit sites in 20 files. Its one explicit constant, `FORCE_UNIT`, was corrected in A38 and deleted
  with its only user in A170.
* In Python: about 67 groups of sites in about 30 files.

**Defects found.**
* Fixed in the audit: the conflicting kelvin conventions (0.593 kcal/mol and 41.4 pN per E_up/A, which imply 298 K and
  300 K; A62), and up.md's `/output` errors (A182).
* Left for the units work: `martini_prepare_system_lib.py` hard-codes `*10.0`, bypassing the explicit length
  conversion, and several conversion literals are duplicated.

### 5.2 Options

| | engine | parameter files | dry-MARTINI conversion | ConDiv and past results | old `.up` files |
|---|---|---|---|---|---|
| A+: reduced units inside, standard units at every input and output | unchanged, bitwise | unchanged | stays, with the factor taken from the force field's recorded calibration | unchanged | run as before |
| B: kJ/mol, K, A, amu | about 28 sites; not a coherent set (the time unit is 0.1 ps) | every energy x 2.915 | length factor only | learning rates rescaled; every E_up number relabelled | converter and format marker |
| C: GROMACS units (nm, ps, kJ/mol, amu, K) | about 42 sites, every length included | energies and lengths | none, except the calibration | as B | as B |
| D: kcal/mol, A | as B | as B | still both factors | as B | as B |

**Recommended: A+.**
* Conversion moves out of the engine into one units `Config` module. Each force field records its calibration
  (`T_ref_K`) in its parameter directory, every `.up` file carries `/input/units`, and input and analysis take and
  report K, kJ/mol or kcal/mol, bar and pN through that module.
* The recommendation rests on the calibration (kJ/mol in the files would carry one force field's fit). It does not
  rest on A+ leaving the engine bitwise unchanged, which a new release no longer requires.
* C is the coherent target only if Upside 3 is retrained from scratch with no comparison to ff2.1, or if the hybrid
  becomes the main product. Even then, the kT_ref terms keep an explicit reference temperature.
* The choice is the user's (11, item 2). Under C the engine's sites change, and G1 waits for them.

### 5.3 Plan (A+)

1. [ ] The units module and `/input/units`. Begun 12-23 for the hybrid: `py/upside_units.py` reads `T_ref_K.dat` (both
   force fields have one), and the table builder, the preparation and `run.py` take E_up and T_up from it;
   `/input/units` and the other sites remain. Each force-field directory carries its calibration record (`T_ref_K`,
   from its measured c, section 6). The same record is what S7 checks (9.3).
2. [ ] Every Python site moved onto the module.
3. [ ] The hard-coded `*10.0` and the duplicated literals (5.1).
4. [ ] Verification:
   * engine bitwise on the 8-config x 3-frame test;
   * each derived constant equal to the literal it replaces to 1e-12, choosing explicitly where repo literals
     disagree (14.521180763676 is off by 1.3e-7 relative);
   * configs regenerated by the old and new writers byte-identical in `/input`.

### 5.4 The Upside 3 training tree

**State.**
* The Upside 3 training tree is `/project/trsosnic/yinhan/upside3-train` (11-22, plan.md Phase 41): the Mac's
  engine at A240 built with U1 (libupside.so `7630ed8e`), no git tree, the trainer in its `training/`.
* Every ConDiv run is in `$P/training/`. `$P/obj` is the pre-audit build plus only the 3.12 fix (md5
  `7136d99a`/`3d9c6366`; `remote_jobs.md` 0b), so every training so far, Phase 33's included, ran on the pre-audit
  engine.
* The audited trainer (A193-A199, A204; torch replaced by closed-form numpy, the 86 dead `rotscalar` coordinates
  removed) refuses older checkpoints. So the audited engine goes only to a tree no running campaign reads, and Upside 3
  campaigns start fresh (`remote_jobs.md` 0b).
* The Upside 3 tree on `/beagle3` is rsynced without `training/` and serves validation (AGENTS.md "Shared Upside
  Deployment").

**Steps.**
1. [ ] Decide U1 (4.5).
2. [ ] Sync A236, A237 and later to the Upside 3 tree, and build on midway2 (AGENTS.md "Compiling Upside on the
   cluster").
3. [ ] The training tree, a tree of its own:
   * the repo's `training/` with the audited trainer;
   * a fresh midway2 build that passes the audit harnesses and is bitwise equal to the locally tested build on their
     fixtures;
   * installed by rename and carrying file modes (findings 10.11).
4. [ ] If S3 keeps Phase 33's native target, move its `add_native_rama_restraint` from the runs' own `ConDiv.py`
   (md5 `54383004`) into the repo's trainer, through 2.1.

## 6. Temperature scale (S3, S6)

### 6.1 What sets temperature in Upside

* kT at T_up = 1 is 1 E_up.
* **Some terms are evaluated at a fixed reference kT, at any simulation temperature:**
  * the Ramachandran `-ln P` and its reference state;
  * the sheet weights;
  * the rotamer `-ln p` and the BP free energy (`rotamer.cpp`);
  * `weighted_pos` (`environment.cpp`).

  Any change of units keeps them at kT_ref; replacing kT_ref with kB T_sim would change the model.
* **No other energy depends on temperature.** The hydrophobic effect's heat capacity, which grows with N, is absent
  (D4).

### 6.2 Peng's calibration of FF2

Peng et al. 2022, J Chem Theory Comput 18:550, "Prediction and Validation of a Protein's Free Energy Surface Using
Hydrogen Exchange and (Importantly) Its Denaturant Dependence". SI section "Temperature calibration and Stability
prediction", read 10-29 from the local PDF (findings 11b gives its path).

* **Eq. S14:** c x R_up x T_up = 0.593 kcal/mol at 298 K, with R_up = 1. c is kcal/mol per E_up.
* **Eq. S16:** c = (0.593 dS_up + dG_exp) / dH_up.
  * dH and dS come from two-state fits of T-REMD melting curves (H-bond count or Rg) of 13 Rosetta-designed
    mini-proteins (Table S1), averaged.
  * dG_exp is their mean measured stability at 298 K, 2.71 kcal/mol.
* **For FF2,** c is 0.700 (Rg) and 0.702 (H-bonds), so 298 K is T_up 0.593 / 0.700 = 0.847. The text says 0.85; Fig.
  S9's caption says 0.86.
* **FF1 and FF1+.** The text maps 298 K to T_up 1.0 for FF1 (which makes E_up 2.479 kJ/mol) and 0.94 for FF1+, but
  Table S1's c gives 0.95 and 1.0, the reverse.
* **What is matched.** The observable is global stability, not Tm and not HDX. The main text calls it the single
  Upside temperature that best reproduces the experimental stabilities, with a mean error of 1.3 kcal/mol (<dTm> 7 K;
  literature agent, full text).
* **HDX readings.** Peng then read each HDX protein at its own temperature (293-305 K), chosen so that the simulated
  stability matched the HDX-derived dG_global (literature agent, full text).

### 6.3 The three mappings

1. **The training mapping (S3; proposal).**
   * Why: HDX and IDR targets are measured in kelvin, so the mapping from kelvin to T_up is fixed before H5 trains
     (8.2, condition 3). A term trained at a temperature chosen to match stability learns nothing about stability.
   * How: measure the base's c by eqs. S14-S16, then read every target at T_up = 0.593 (T_K / 298 K) / c_base.
   * The mapping stays fixed through S5, so a term that changes stability changes the model's stability instead of
     the temperature scale.
2. **Upside 3's own calibration (S6).** The released force field's c is measured the same way.
   * Measured for ff3.0 (12-23, plan.md Phase 54): c 0.640 [0.630, 0.650] (Rg), 298 K at T_up 0.926 [0.913, 0.941],
     so T_ref_K 321.8 [316.5, 326.5]. ff2.1 on the same engine: c 0.680, T_up 0.872, T_ref_K 341.6.
   * Its `T_ref_K` is in its parameter directory (`T_ref_K.dat`, 12-23), and its own `martini.h5` is built on that scale,
     since the dry-MARTINI conversion uses the same calibration. ff2.1 keeps 350.588 K and its tables.
3. **Per-experiment readings.** Peng's practice, a temperature per protein matched to dG_global, removes global
   stability from the comparison and answers a different question. It may be reported beside the fixed mapping, never
   in its place. H1 read ubiquitin at 273 and 300 K.

Two points bear on the mappings:
* **HEEH_rd4_0097** is one of the 13 calibration proteins and one of the three HDX test proteins (H3). Proposal:
  report c with and without it.
* **B0's IDR runs** used T_K / 350.588, the FF2 mapping. Whether a linear mapping holds from 278 to 298 K is unproven,
  and B1 tests it on ACTR (8.4).

### 6.4 Steps

1. [ ] The base's c (S3): 14-replica T-REMD of Peng's 13 mini-proteins under the base, two-state fits, eq. S16. Peng's
   ladders and lengths are in his SI. Running since 12-10 for ff2.1 on the tear-fixed engine (plan.md Phase 54).
2. [x] Upside 3's c (S6), the same procedure on the release candidate, and the MARTINI tables on it: done for ff3.0
   (`f34_03`) 12-23 (plan.md Phase 54).

## 7. The base force field (S3)

### 7.1 The side-chain model

Measured 10-20 and 10-21 on Upside 2, again 11-27 on Upside 3 (findings 1.21):
* **At the two fixed points** (both continued from step 38, at step 76): mdCATH folded fraction 0.241 for
  deterministic (no-BP) side chains against 0.353 for probabilistic (BP).
  * The difference is -0.111 [-0.160, -0.065], Wilcoxon p 1e-5, lower in 54 domains and higher in 18.
  * Folded falls in every length bin.
* **On TM-score at the fixed points:** mdCATH 0.667 against 0.702, and the 44 domains 0.623 against 0.650.
* **At matched length,** earlier: 0.264 against 0.365.
* **Verdict:** the deterministic side chain loses folding on held-out proteins.
* **On Upside 3** (retrained 11-24 to 11-27, plan.md Phase 42, findings 1.21): the verdict holds. Mean TM, 44
  domains / mdCATH: BP 0.654 / 0.699, most probable state 0.652 / 0.698, deterministic 0.620 / 0.658, released ff2.1
  0.679 / 0.727. The deterministic side chain is below BP on both panels (-0.034, p 3e-4; -0.041, p 4e-10); the
  most-probable-state side chain is level with BP (p 0.57, 0.45).

Every force field of that time (pre30, pre31, the Phase 33 runs) uses BP. The choice is the user's (plan.md Phase 25:
"Choosing the side-chain model for Upside 3 ... is the user's"), and it has not been made (11, item 3). The GPU needs
the BP kernels whichever model is chosen, because the current force fields use BP (10.3).

### 7.2 The starting parameters

The candidates were released ff2.1, pre31 and a Phase 33 result (11, item 4); ff3.0 started from ff2.1's five files
and `common/rama.dat` (`ff30.md`). What the retired candidates showed, all trained on the pre-audit engine:
* **pre31** is level with released ff2.1 on the native panels: mean TM +0.006 [-0.001, +0.012] on the 44 domains and
  +0.005 [-0.001, +0.012] on mdCATH, and above the control on both (+0.037, +0.031). On Upside 3, glpG loses TM4
  under pre31 as under ff2.1 (A234; findings 3.15).
* **pre30** holds glpG's TM4 on Upside 3.
* **Phase 33's pre32** after round 1 (10-28): glycine's pair back at pre30's balance, its H-bond margin +0.059 (under
  the +0.10 line), its epoch-0 panel folding 0.449, -0.167 [-0.206, -0.129] against released ff2.1.

Their parameters could start Upside 3, but none is an Upside 3 training.

### 7.3 The trainer's fixed point

* **findings 1.37:** every force field this workflow trains from ff2.1 with its co-trained tables folds worse than
  released ff2.1, by 0.13 to 0.23 folded fraction on the held-out panels.
* **Phase 28** found no port defect. The loss is spread over three co-trained files: the side-chain table gives back
  +0.089, the backbone burial +0.081 and the H-bond +0.068. The learning rates set its speed, not its size, and the
  training proteins do not fold better either.
* **Why.** Peng and Jumper stopped on a fixed budget short of convergence on purpose, Jumper having seen accuracy fall
  when training continued (findings 1.23). So each retraining from ff2.1 is a second budget on top of FF2's.
* **Phase 33's native target does not cure it:** pre32's epoch 0, above.
* **The user's Phase 29 decision** holds every Adam group at ff2.1 and trains only the new parameters. Under it,
  pre31's depths left the panels level with ff2.1 (7.2).

Consequences for Upside 3:
* **A change that trains only its own parameters** (2.2 rule 6) is compared against its start. No control training is
  needed for the trainer's loss.
* **A change that co-trains the trained tables inherits the loss** unless the trainer is changed. Examples: an
  objective term that moves the burial or pair tables, D1 (replacing backbone desolvation's sigmoid), or pre32's
  all-term design. Phase 33's pre32 is the measurement of that case.
* **Proposal (S3's gate):** before the first change that co-trains the trained tables, a control training of those
  tables on the audited engine is read on the held-out panels. If it loses as findings 1.37's runs did, those changes
  wait for the trainer.
  * L4 is the leading candidate for the trainer's fix: its hypothesis, the short-run bias of native-started 8,000 time
    unit runs, is the same.
  * Every trainer change needs the user's word (plan.md Phase 28: every candidate fix departs from the FF2 workflow
    the project fixes; findings 10.17).

### 7.4 Side-chain pair tables from an all-atom force field (proposed 10-29)

User 10-29: "What we have now is a top-down approach, but it should be the same if we take the existing ffs (e.g.
amber), and do coarse graining process like what we did in hybrid model, and generate a spline table. The training
part should be working on the correction for this CG spline table." A large, branched side chain "is simply CG into
the same spline table as small, simple SC", although it "can have elasticity, rotation, etc., which can be over simplified"; "Doing CG first can
help us find which SC needs more spline tables than simple ones". Then: "you need to make corresponding change in
hybrid spline table as well."

**The model today.**
* Each side chain is one bead per rotamer state: a fixed position and unit direction in the residue's backbone frame
  (`sidechain.h5` `rotamer_center_fixed`, 86 states). ALA and GLY have 1 state; CYS, ILE, LEU, LYS, PRO, SER, THR and
  VAL 3; the other ten 6. The states and their phi/psi-dependent prior come from Dunbrack's library (up.md 2.1).
* Two beads interact through one table per residue-type pair, shared by every state of both residues
  (`pair_interaction (20,20,54)`; `src/bead_interaction.h` `quadspline`):
  V(r, t1, t2) = V_iso(r) + A1(cos t1) A2(cos t2) V_ang(r), radial knots 0.7 A apart, cut off at 7 A.
  * Of the six coordinates of two side chains' relative pose, the form keeps three: the distance and each direction's
    angle to the line between the beads. It has no dependence on the twist between the two directions or on either side
    chain's rotation about its own direction.
  * Its angular dependence is a single product of one function of each angle.
* The tables are top-down: PDB maximum likelihood, deliberately not matched to atomistic energies (Jumper et al. 2018,
  findings 1.17), then trained with every other term by ConDiv (FF2).
* So are the beads. They started near the side chain's centre of mass, directed along CB-CG, and "are updated during
  the optimization of the potential" (Jumper et al. 2018, full text). The fit in `sidechain.h5`'s `program_text`
  trains `placement_fixed_point_vector_only` with the pair, coverage and hydrophobe tables and writes it as
  `rotamer_center_fixed`. The beads lie away from the points master's `src/compute_rotamer_centers.cpp`
  (`get_beads`) defines, on average by 2.7 A for ARG's guanidinium, 2.5 A for TRP's six-ring and 2.1 A for GLU's
  carboxyl.
* The states partition Dunbrack's rotamers to minimise the side-chain atoms' positional variance, at most 6 per
  residue because belief propagation's cost grows with the square of the state count (Jumper et al. 2018, SI).

**The proposal.**
* **The CG table.** The pair table is derived by coarse-graining an all-atom force field, as the hybrid's
  side-chain/lipid tables are derived from dry MARTINI (up.md 2.6). It is a free energy, and its spline must equal it
  at every node, as for every table (AGENTS.md). A second version derives it from dry MARTINI's side chains (CG-DM,
  "A second version" below).
* **One CG bead per side chain** (user 10-29: "Try to avoid adding a second bead to each SC. The ending SC should still
  be CG beads, but there should be addtional spline tables to represent it under different orientation, etc."). Each
  rotamer state stays one bead. A side chain that one table cannot describe gets more tables on that bead.
* **The correction** (user 10-29: "The correction could be simply a spline table of same dimention. If CG is exact,
  the correction table will be all 0s.").
  * Training learns a table of the CG table's dimension and grid, starting at zero. Its departure from zero, pair by
    pair, is the CG table's error in a protein.
  * The file keeps the two apart, so the CG table stays checkable against its derivation. The runtime table is their
    sum, exactly, because a spline is linear in its coefficients.
  * A correction that starts at zero must be linear in its parameters, since a product of zero tables has zero
    gradient. Where the CG table is a sum of products (below), the correction has the same terms with their angular
    tables held at the CG fit's, and trains their radial tables.
  * Proposal: train it under an L2 prior toward zero, as pre31's basin offsets were trained against NDRD (plan.md
    Project Goal), so that it stays zero where the data do not pull.
* **The diagnostic.** The derivation gives each pair of side chains its free energy over the full relative pose. Today's
  form is fitted to it and the residual read, pair by pair. Side chains whose residual is large get more tables; the
  rest keep today's.
* Every bottom-up protein model the 10-01 survey checked needed a top-down correction (findings 1.17: Liwo 2002,
  Hills 2010, Majewski 2023, Charron 2025), which is the split proposed here.

**What the hybrid's construction gives, and what it lacks for this.** The hybrid's `/sc_table`
(`py/martini_build_tables.py`, `_sidechain_conformers` and `_run_sc_task`):
* builds each state's conformers: ideal geometry at the state's library (chi1, chi2) rows, chi3 and chi4 at their
  wells, syn-pentanes left out, equally weighted;
* maps them onto martini22 beads;
* tabulates, at 0.8647 T_up, the free energy of one target bead over the conformers and the rotations about the CB
  vector, exp(-F/kT) = sum_c w_c <exp(-E_c/kT)>, on (r, theta) about the CB.

For two side chains in water, two things differ:
1. **The solvent.** Dry MARTINI holds its solvent in its parameters, so the direct Boltzmann sum is the free energy.
   An all-atom pair in water needs the water sampled (umbrella sampling or free-energy perturbation over the pose), or
   an implicit-solvent model that approximates it. This is the cost of the derivation.
2. **The pose.** A target bead is a point, so r and theta about the CB are its whole pose. Two side chains on two
   backbone frames have six coordinates, and the bead form keeps three.

**Routes to the CG table.**

| route | what is computed | gives | limits |
|---|---|---|---|
| A, dilute pairs (the hybrid's construction; UNRES) | two side chains in water, each held in one rotamer state; their free energy over the relative pose | the pair free energy per state pair; the diagnostic directly | a pair in water, not in a packed core, so many-body effects are left to the correction; 3,741 state pairs over 210 type pairs; the side chain's own interactions must be separated from the backbone's (analogues, as UNRES does, or subtraction) |
| B, force matching on all-atom protein trajectories (MS-CG; ultra-CG for discrete states) | the all-atom forces projected onto the CG model | the best pairwise approximation to the many-body free energy over the sampled ensembles | fits every CG term at once, so the pair table is not obtained apart from burial; the rotamer state is a discrete coordinate (ultra-CG); mdCATH's all-atom forces are CHARMM22*, and whether Charron's Amber deposit keeps all-atom forces is not verified (below) |

Route A is the user's construction. Route B is a check against protein ensembles.

**The diagnostic.** For a residue pair and a state pair, the reference distribution over the relative pose is
p(x) ~ exp(-F(x)/kT) within the cutoff. Each form is fitted by relative entropy, and its residual is read as the
relative entropy per contact and as the Boltzmann-weighted RMS error in kT.

A dense grid over the six pose coordinates is ruled out three ways:
* **Storage.** It would hold 12 x 15^5 = 9.1 million float32 coefficients per state pair, 136 GB over the 3,741
  state pairs, the same in memory as on disk.
* **Speed.** Each evaluation would read 4^6 = 4,096 coefficients, against today's 16.
* **Data.** No simulation fills 9.1 million nodes per state pair.

So every form is today's with more terms: a sum of products of one-dimensional spline tables, the additional tables
the user describes. Every form keeps one bead per state; what grows is the number of tables, the coordinates they
span, or the number of states:

| form | what the tables add | for | precedent |
|---|---|---|---|
| F0 | today's: V_iso(r) plus one product A1(t1) A2(t2) V_ang(r), one set per type pair | the baseline | COFFDROP's distance-only tables miss TRP-TRP orientations |
| F1 | a set per state pair; the bead's position and direction a mapping from the all-atom side chain, fixed before the derivation | states that differ in more than their placement | ultra-CG's state-wise pair potentials |
| F2 | more product terms in (t1, t2) | shapes one product cannot make: head-to-head and side-to-side minima at different r | UNRES VII's head-to-side asymmetry |
| F3 | terms in the twist between the two bead directions (UNRES's phi) | pairs whose free energy depends on the relative twist | UNRES's PMFs in (r, t1, t2, phi) |
| F4 | a second direction on the same bead, the normal of its planar group, so the bead carries a frame; terms in each side chain's rotation about its bead direction, the last two coordinates | ring stacking (PHE, TYR, TRP, HIS); guanidinium, amide and carboxylate planes | UNRES IV: one spheroid fails at short range for the rings and MET; Jumper 2018: the direction "could be the unit vector normal to the ring" |
| F5 | more states, each one bead (LYS's 3 states cover chi2-chi4, ARG's 6 cover chi3-chi4) | side chains that move within one state | UNRES VI: four head-group positions for the salt bridge |

* **F4 completes the pair.** Two beads that each carry a frame have the whole relative pose, so with enough terms an F1
  set in F4's coordinates holds a dilute pair's free energy, each state's internal motion integrated into it. What it
  cannot hold is many-body, and that is the correction's.
* **F5 is the many-body part that states can carry.** A table integrates a state's internal motion separately for each
  neighbour, as if the side chain could take a different conformer for each. With neighbours A and B, the free energy
  over finer states s is -kT ln sum_s p_s exp(-(F_sA + F_sB)/kT), against F_A + F_B for the merged state. The gap is
  computable from the finer states' tables, with no new simulation, and belief propagation closes it once those states
  are separate.
* **Not taken (user 10-29): a second bead.** Where UNRES V gives a charged side chain two sites, and martini22 and
  Martini 3 give LYS and ARG two beads and the aromatics three to five, here the side chain keeps one bead. Its tables
  carry the shape (F2-F4) and its states the motion (F5). The user asked the same day whether sites would be smaller
  without slowing the simulation, and ruled on 10-30: "if more than 1 bead can make it more accurate and faster, then
  yes." The measurement against that rule is under "Tables against sites" below.
* A residue climbs the ladder until its residual falls under a threshold fixed before the data.
* Each step has a cost: F5 belief-propagation time, quadratic in the states; F2-F4 spline evaluations per pair; F1
  table memory. Each needs its GPU kernel (10.3) and passes 2.1's harness.

**A geometric screen (10-29; geometry only, not the diagnostic).** Each state's conformers as the hybrid builds them
(ideal geometry, equal weights, not a force field's distribution; `scratchpad/sc_bottomup_20261029/`). "Reach" is the
largest heavy-atom distance from the Upside bead over states. "Distal motion" is the RMS displacement, within one
state, of the last martini22 bead. "Plane turn" is the range, within one state, of the angle between the planar
group's normal and the bead direction, averaged over states.

| residue | states | conformers | heavy atoms | martini22 SC beads | reach (A) | bead to centroid (A) | distal motion (A) | plane turn (deg) |
|---|---|---|---|---|---|---|---|---|
| ARG | 6 | 63 | 7 | 2 | 5.70 | 1.78 | 2.25 | 61 |
| LYS | 3 | 51 | 5 | 2 | 3.96 | 0.42 | 2.20 | |
| TRP | 6 | 36 | 10 | 4 | 4.65 | 1.82 | 1.61 | 64 |
| HIS | 6 | 36 | 6 | 3 | 2.67 | 0.33 | 0.75 | 16 |
| MET | 6 | 21 | 4 | 1 | 5.22 | 1.84 | 0.53 | |
| ILE | 3 | 9 | 4 | 1 | 2.28 | 0.24 | 0.32 | |
| GLN | 6 | 108 | 5 | 1 | 3.26 | 1.28 | 0.31 | 43 |
| LEU | 3 | 9 | 4 | 1 | 1.90 | 0.48 | 0.30 | |
| GLU | 6 | 108 | 5 | 1 | 3.22 | 1.37 | 0.29 | 71 |
| TYR | 6 | 18 | 8 | 3 | 3.52 | 0.39 | 0.23 | 32 |
| PHE | 6 | 18 | 7 | 3 | 3.42 | 0.60 | 0.20 | 33 |
| ASN | 6 | 36 | 4 | 1 | 2.66 | 0.63 | 0.02 | 29 |
| ASP, CYS, PRO, SER, THR, VAL | 3-6 | 3-18 | 2-4 | 1 | 0.96-2.86 | 0.19-1.09 | 0.00 | ASP 18 |

Heavy atoms count the CB. "Bead to centroid" is the distance from the Upside bead to the state's mean heavy-atom
centroid, averaged over states.

* **Elasticity.** Within one state, LYS's amine and ARG's guanidinium move 2.2 A RMS and TRP's far ring 1.6 A. Every
  other side chain moves under 0.8 A. LYS's three states hold 51 conformers, the chi2-chi4 combinations, on one bead
  each.
* **Size.** ARG and MET reach 5.7 and 5.2 A from their bead and TRP 4.7 A, against the table's 7 A cutoff. For ARG,
  MET and TRP the fitted bead is 1.8 A from the heavy-atom centroid. In the CG table the bead is a mapping fixed before
  the derivation (F1), not a fitted parameter.
* **Rotation.** Within one state the planar groups turn by 61-71 degrees against the bead direction (ARG, GLU, TRP)
  and by 29-43 (GLN, PHE, TYR, ASN). The bead direction does not fix the plane, and no state carries the rotation
  about its direction.
* **Reading.** ARG, LYS and TRP are the first candidates for F3-F5, then MET, GLU, GLN, PHE, TYR and HIS. ALA, CYS,
  SER, THR, VAL, PRO, ASP and ASN are rigid within a state and are the likeliest to keep one bead. The screen chooses
  which pairs the pilot computes; the diagnostic decides.

**Tables against sites (user 10-29: "136GB seems very large. Is it the estimated file size? if we allow multiple bead
in SC could it be smaller while not bring down the simulation speed?"; 10-30: "if more than 1 bead can make it more
accurate and faster, then yes").** Measured on the Mac Studio with ff2.1 configs of ubiquitin (76 residues) and
carbonic anhydrase II (2CBA, 258 residues), one thread (`scratchpad/sc_bottomup_20261029/speed/`, 10-29, and
`sites/`, 10-30). Today's step, sampled over 15 s of dynamics:

| part of the step | ubiquitin | CA II | grows with |
|---|---|---|---|
| side-chain bead pairs: pair list, spline kernel, sums into the state-pair matrices, derivative scatter | 25.4% | 25.4% | bead pairs |
| belief propagation | 33.5% | 31.6% | state pairs within the cutoff |
| environment coverage | 17.1% | 18.4% | the beads it reads |
| H-bond coverage | 9.4% | 12.0% | the beads it reads |
| the rest | 14.5% | 12.6% | |

* Within the bead-pair share, the spline kernel is a third, and summing each pair into its state-pair matrix
  (`EdgeHolder::add_to_edge`) another third. Per pair (`bench.cpp`, the engine's headers, 4-wide), today's
  `quadspline` takes 9.8-10.5 ns, one radial spline 3.0 ns, and each further spline about 2.3 ns.
* On 10-29 I composed step costs from these shares and recommended sites on an estimate of +1% and +21%. Measured in
  the engine below, the same sites cost +21% and +39% (findings 10.45).

**Sites run in today's engine.**
* The file format has the slot. `rotamer_start_stop_bead`'s third column is a bead count per state (1 for every
  residue in ff2.1). `upside_config.py` gives each bead its own type (`ARG_0`, `ARG_1`) and a state's beads one id.
  The engine sums each bead pair's energy into its state pair, and each bead's 1-body into its state.
* `build_sites.py` writes test libraries with sites for ARG, LYS, TRP, TYR and PHE, and their ff2.1 configs. A state's
  first site carries the rotamer 1-body and the H-bond coverage tables, the others zero. The environment coverage
  reads only first sites, so burial still counts one point per state.
* With every site at ff2.1's bead and the pair tables split evenly over the site pairs, energies and forces equal
  ff2.1's to 3e-5 on both proteins, at the native and three perturbed structures (`check_split.py`). With one site
  per martini22 bead at each state's conformer mean, the rotamer node passes `tests/node_fd.py`.

Martini22's sites for the five (ARG and LYS 2, TYR and PHE 3, TRP 4), within the 7 A cutoff at the native structures
(`count_edges.py`):

| | ubiquitin | CA II |
|---|---|---|
| beads | 296 to 377 | 1,004 to 1,484 |
| bead pairs | 2,926 to 4,630 (1.58x) | 11,291 to 26,556 (2.35x) |
| state pairs within the cutoff | +10% | +24% |
| today's pairs that involve one of the five | 36% | 49% |

**Step time** (`time.sh`, `profile_all.sh`, `compose.py`; one thread, 22 s each, load 1.4-4):

| design | ubiquitin | CA II |
|---|---|---|
| today | 343.6 us | 1,444 us |
| sites for the five, today's kernel on every site pair (measured) | +21% | +39% |
| sites for the five, isotropic site tables (composed) | +14% | +33% |
| one bead: F2 on the pairs that involve the five, today's form on the rest (composed) | +2% | +4% |
| the same with F3 (composed) | +6% | +6% |
| the same with F4 (composed, a lower bound) | +17% | +21% |
| one bead: F2, F3, F4 on every pair (measured against the probe control) | +6%, +13%, +46% | +10%, +16%, +45% |

* **The other forms run as probe engines:** today's engine with the pair kernel replaced by one that evaluates the
  form's number of splines (`probe/bead_interaction.h`).
  * The control, the probe at today's spline count, runs within 1.4% (ubiquitin) and 2.5% (CA II) of today's
    engine. Today's engine rerun at the end is within 0.3%.
  * F4's probe evaluates its splines but not the second direction's gather and scatter or the azimuths' arithmetic,
    so its cost is a lower bound.
* **Composed:** each run's step is split by its sampled profile into bead pairs, belief propagation, coverage and the
  rest.
  * A one-bead form adds its measured bead-pair increase in proportion to the pairs it applies to.
  * The isotropic site design puts the site pairs on the isotropic kernel and the pairs between two one-bead
    residues on today's.
* **Where the sites spend it,** with today's kernel:
  * their bead pairs cost 59% (ubiquitin) and 97% (CA II) more;
  * belief propagation 5% and 19% more;
  * the coverage nodes 14% and 24% more, because the H-bond coverage reads every site.
  * Without the coverage growth they cost +17% and +32%.

**Shape** (`shape_fit.py`; steric only, a proxy for BU3's diagnostic, not the diagnostic).
* **The reference.** Two side chains, each in its most probable state, at 100,000 uniformly random relative poses
  with the beads within 7 A. Their heavy atoms (CB onward, the hybrid's conformers) repel by WCA at united-atom contact
  distances, epsilon 1 kT, and W = -ln <exp(-U)> over both states' conformers. It has no attraction, solvent or
  backbone.
* **The fit.** Each form is fitted to W by relative entropy on half the poses. It is read on the other half as the
  fraction of the null model's relative entropy left; lower is better.
* **The bead forms** put the bead at the state's heavy-atom centroid with ff2.1's direction.
* **F4** gives each bead a frame: its direction, and the backbone N-C vector made perpendicular to it. Within one
  state that is the ring normal's frame up to a fixed turn, since both are fixed in the backbone frame. Its two
  azimuth tables per product are periodic, 12 coefficients each, 660 coefficients in all.
  * Unregularised, it fits the fitted half of every pair, but on the held-out half of MET-LEU it leaves 0.41 and of
    TRP-ILE 44 (`shape_fit_f4.*.txt`).
  * **The failure is a false well** (`f4_diag.py`). At a held-out pose where the side chains overlap (W of 25,000 kT
    in MET-LEU, 6.5e7 in TRP-ILE), the fit lies 7.6 and 31 kT below its lowest energy on the fitted half. The nearest
    fitted pose is 0.11 and 0.16 away, in coordinates scaled to their ranges. A product of six tables can reach there
    with no fitted pose to stop it.
  * **F4s** is F4 under a smoothness penalty on every table, its weight chosen by 2-fold cross-validation within the
    fitted half. It fixes TRP-ILE but not MET-LEU.
  * **F4b** bounds every angular table in [-1, 1] through its coefficients, which a cubic B-spline cannot leave, so no
    product exceeds its radial table. It generalizes on both pairs: held-out 0.053 on MET-LEU and 0.088 on TRP-ILE,
    fitted 0.051 and 0.084.
* **S** puts one site per martini22 bead at the state's conformer mean, with one radial table per site pair. **S7**
  cuts those tables at 7 A, as the engine does.

| pair | F0, today | F2 | F3 | F4s | S7, sites | coefficients F4s, S7 |
|---|---|---|---|---|---|---|
| VAL-LEU | 0.134 | 0.127 | 0.127 | 0.035 | 0.167 | 660, 12 |
| LEU-ILE | 0.133 | 0.127 | 0.127 | 0.039 | 0.161 | 660, 12 |
| MET-LEU | 0.090 | 0.079 | 0.077 | 1.97 (fitted half 0.040); F4b 0.053 | 0.183 | 660, 12 |
| LYS-VAL | 0.177 | 0.169 | 0.170 | 0.043 | 0.167 | 660, 24 |
| ARG-LEU | 0.227 | 0.216 | 0.216 | 0.050 | 0.127 | 660, 24 |
| ARG-PHE | 0.295 | 0.288 | 0.289 | 0.068 | 0.121 | 660, 72 |
| PHE-PHE | 0.251 | 0.250 | 0.250 | 0.050 | 0.103 | 660, 108 |
| TYR-LEU | 0.246 | 0.241 | 0.240 | 0.074 | 0.155 | 660, 36 |
| TRP-ILE | 0.262 | 0.254 | 0.255 | 0.057 | 0.159 | 660, 48 |
| TRP-TRP | 0.302 | 0.297 | 0.297 | 0.066 | 0.077 | 660, 192 |

Outside F4 unregularised and MET-LEU's F4s, the fitted and held-out halves agree within 0.007. Two runs on different
pose samples (`shape_fit.txt` and these) agree within 0.005.

* **The missing coordinate is each side chain's rotation about its bead direction.** Three products (F2), or four
  with the twist (F3), take at most 0.013 off what F0 leaves. The azimuths (F4s) cut F3's by 3.2-5 times on every pair
  where F4s generalizes, small side chains included.
* **Sites carry less than F4s on every pair where F4s generalizes:** they leave 1.2 times as much on TRP-TRP and
  1.8-4.8 times on the other eight. They carry more than F0-F3 for PHE, TYR, TRP and ARG, and about as much for LYS.
* **The rule's answer: one bead stays.** Sites are less accurate than the one-bead form with a frame for all five
  residues. They are also slower than it on CA II (+33% to +39% against at least +21%), and faster only on ubiquitin
  with isotropic tables (+14% against at least +17%).
* **What F4 still needs** (BU3):
  * bounded angular tables (F4b) or another constraint, so that no fit places a well where its data do not reach;
  * the frame in the placement node, a second direction per state, so the pair kernel reads 9 coordinates per bead
    in place of 6;
  * its cost settled: +46% if every pair takes it. Which pairs need it, and whether fewer products carry the
    azimuths, is the diagnostic's to decide.
  * The proxy has no backbone, which hides part of each side chain's surroundings, so the gain for small side
    chains may be smaller in a protein.

| form | coefficients per state pair | file, unique pairs, float32 |
|---|---|---|
| F0, today | 54, per type pair | 45 KB |
| F1 | 54 | 0.8 MB |
| F2, three products | 138 | 2.1 MB |
| F3, four products with the twist | 240 | 3.6 MB |
| F4, eight products in five angles (12-knot azimuths) | 660 | 9.9 MB |
| sites on the martini22 map, isotropic tables | 12 per site pair | 24 KB (a type per residue's site) to 0.5 MB (a type per state's site) |
| dense six-dimensional grid | 9.1 million | 136 GB |

* **File size decides nothing.** Every proposed form is under 10 MB; the 136 GB was the dense grid.
* **The wall screen (10-29) shows where the shape lies.** A probe heavy atom is placed against each state's conformers
  (`sc_wall_screen.py`, the median over conformers), and the distance at which it touches the side chain moves over
  directions by:

| bead | 2.1 A or more | 1.5-2.0 A | under 1.5 A |
|---|---|---|---|
| the trained `rotamer_center_fixed` | MET 4.4, TRP 3.9, ARG 3.6, TYR 3.1, PHE 3.0, GLU 3.0, GLN 3.0, ASP 2.8, PRO 2.7, HIS 2.2, LYS 2.1 | ILE, LEU, ASN, VAL | THR, CYS, SER |
| each state's heavy-atom centroid, F1's mapping | ARG 2.8, TYR 2.8, TRP 2.6, PHE 2.4, LYS 2.1 | HIS, GLU, ILE, GLN, MET, LEU, THR, VAL | PRO, ASN, ASP, CYS, SER |

* The directions are a polar angle and an azimuth about the bead direction. F0-F3 see only the polar angle, so the
  wall's motion with the azimuth is what the shape fit finds them missing.
* Within one state, the walls of ARG, LYS and TRP also spread 0.7-0.9 A RMS over conformers. That is their
  elasticity, which neither sites nor frames carry (F5's).

**What the literature found (10-29).** Notes, each claim marked full text or abstract, are in
`scratchpad/sc_bottomup_20261029/` (`lit_bottomup.md`, `lit_data_mapping.md`).
* **UNRES ran route A** (Makowski, Liwo, Scheraga et al., J Phys Chem B 2007-2017, papers I-VII; IV-VII full text).
  * Method: AMBER with TIP3P at 298 K; umbrella sampling of side-chain analogue pairs; PMFs binned in
    (r, t1, t2, phi) at 60 degrees. The form is one spheroidal Gay-Berne site per side chain plus a cavity term.
  * Where one site failed, as the F table records: the rings and MET (IV); the charged side chains (V); the salt
    bridges (VI).
  * Charged or polar side chains against nonpolar ones bind head-to-side and side-to-head differently, more so the
    larger the side chain, and the symmetric form cannot carry it (VII, 144 pairs). Upside's A1 A2 product can be
    asymmetric, but it has no phi.
  * Electrostatics: IV-VI cut them off at 9 A; only VII used PME. VII's potentials were "preliminarily tested" and
    needed recalibration on proteins.
* **A dilute pair PMF is UNRES's first-order factor.** A factor of higher order is nonzero wherever the averaged-out
  variables, such as the water of a packed core, are shared, and a pair table cannot hold it (Liwo et al. 2001 J Chem
  Phys, abstract; 2014 J Mol Model, full text). This is what the correction has to absorb.
* **The environment moves the pair.**
  * Force matching gave the same salt-bridge minimum -10 kJ/mol from Trpzip and -37 kJ/mol from a dipeptide solution.
    Its pairwise landscape gave non-native states energies close to the native's (Hills, Lu, Voth 2010 PLoS Comput Biol,
    full text: OPLS/SPC at 498 K, up to four sites per side chain).
  * At a POPC-water interface, ionizable pairs change pair by pair, some stronger and some weaker, which no single
    dielectric change describes (Yuzlenko, Lazaridis 2011 J Phys Chem B, full text in part).
  * No study found computes one pair's PMF both in water and inside a protein core with the same force field.
* **Discrete internal states** have a bottom-up theory, ultra-coarse-graining (Dama et al. 2013, Davtyan et al. 2014,
  Dama et al. 2017, J Chem Theory Comput, abstracts). In its rapid-local-equilibrium limit, state-wise pair potentials
  are mixed by state probabilities (Jin et al. 2022 J Chem Theory Comput, full text). Upside sets its state
  probabilities by belief propagation over the pair energies instead, and how the two map onto each other is not
  worked out.
* **The diagnostic must look past g(r).** Some pair potential reproduces any pair g(r) exactly (Henderson 1974, as Jin
  et al. 2022 state it), so a form's error shows only in the angular distribution or in many-body observables. The
  diagnostic's relative entropy is Shell's (J Chem Phys 2008, abstract).
* **Data.**
  * Charron's deposit holds 1,245 capped mono- and dipeptide dimers in amber99sb-ildn/TIP3P, umbrella-sampled along
    their centre-of-mass distance, with forces every 1 ps (SI, full text). Whether the archive keeps their all-atom
    forces, or only the 5-bead map as for its CATH member (findings 1.17), is not verified.
  * mdCATH stores all-atom coordinates and forces every 1 ns for 5,398 domains at 320-450 K, in CHARMM22*/TIP3P
    (full text).
  * COFFDROP simulated all 231 capped amino-acid pairs for 1 us each (coordinates).
  * No orientation-resolved pair set exists for ff14SB or ff19SB; UNRES's is the only all-pair, orientation-resolved
    Amber set found.

**Buried and exposed pairs (user 10-29: "One thing to note for the ff is that we are calculating the SC-SC
interaction in exposed (solution) condition, while in simulation they are usually inside protein.").** Measured on
the 30 native structures of `scratchpad/large_protein_20261019/code_audit/pdb_dl/` (`contact_burial.py`: first
chain; a contact is two side chains with heavy atoms within 4.5 A; buried is relative SASA under 0.20):

| contacts | n | both buried | one buried | both exposed |
|---|---|---|---|---|
| all | 9,698 | 52.5% | 29.1% | 18.4% |
| nonlocal, abs(i-j) >= 3 | 8,128 | 57.6% | 27.8% | 14.7% |
| nonpolar with nonpolar, nonlocal | 3,722 | 79.7% | 16.7% | 3.5% |
| charged with charged, nonlocal | 529 | 14.0% | 32.5% | 53.5% |

With buried at relative SASA under 0.10, 39.1% of nonlocal contacts have both buried and 29.5% neither.
* **What a pair's free energy in water holds.** Its direct interaction, plus a part that water makes: the hydrophobic
  attraction, the desolvation barrier and solvent-separated minimum, and water's screening of charges and H-bonds. In
  a core no water makes that part, and the neighbours that replace water are explicit beads with their own tables.
  Used there, the water part counts the hydrophobic effect a second time beside the burial term, and screens buried
  charges as water would.
* **The error falls where the pairs are.** Nonpolar pairs, whose water free energy is mostly water's part, are 80%
  both buried and 3.5% both exposed. Charged pairs, whose water free energy is mostly water's screening, are 54% both
  exposed, where a water table applies.
* So a table derived in water is the exposed limit, right for about one nonlocal contact in seven.

**What the table should be (proposal; question 2).**
1. **Water everywhere,** as planned until now. The correction, one table per state pair, then learns an average over
   contexts, weighted toward the core, and errs on the surface.
2. **Two limits, mixed by burial.** The table is derived with water and without it, and the runtime table mixes them
   by the two residues' burial: V = U_dry + lambda(N_A, N_B) (W_water - U_dry - dB).
   * U_dry is the pair's free energy with no water, each state's internal motion integrated; W_water is the dilute
     pair's free energy in water.
   * dB is the burial term's own change for the pair in dilute water. So the model gives W_water exactly for a dilute
     pair and U_dry in a core.
   * lambda runs from 1 (both exposed) to 0 (both buried) as a function of the coverage N that the burial term already
     reads. It is physical, not fitted: the fraction of a contact's water-accessible surface left, measured against N
     on all-atom structures and tabulated as a spline.
   * It adds tables, not beads, and its coordinate exists before belief propagation. `environment_coverage_sc`
     weights each bead by its rotamer prior (`weighted_pos` reads `placement_scalar`), not by the BP marginals, so the
     rotamer node can take it as an argument without a cycle.
   * The burial term becomes each side chain's transfer free energy from water into a core, which the same force
     field computes for the side-chain analogue. Question 3's double count is then removed by construction; this
     makes the burial term bottom-up too.
   * The precedent is IMM1 (Lazaridis 2003 Proteins 52:176, doi:10.1002/prot.10410; abstract and the CHARMM
     documentation). It gives each atom a solvation that depends on depth in the membrane, between water outside
     and cyclohexane inside, with the nonpolar phase fitted to water-to-cyclohexane transfer. Its strengthening of
     electrostatics inside is an empirically adjusted parameter.
   * Open in it: U_dry for charged pairs. A core is not a uniform medium, and no single dielectric describes how
     ionizable pairs change at a bilayer interface (Yuzlenko, Lazaridis 2011, above). So the dry limit of a salt bridge
     needs its own derivation. Nonpolar and H-bonding pairs have a defined dry limit.
   * In the hybrid, lambda must count the lipid tails as burial too. Otherwise two lipid-facing side chains inside the
     bilayer get water's table.
3. **Force matching on protein trajectories** (route B) gives the protein-averaged table. It gives the burial
   dependence only if N is a coordinate of the fit.

Recommendation: 2, starting with the nonpolar pairs, whose dry limit is defined and which are 80% buried.

**The all-atom reference: DES-Amber with TIP4P-D (chosen 10-29).** User 10-29: "Find the best ff to use for me."
Two reviews, `ff_association.md` and `ff_proteins.md` in the same directory, each claim marked full text, SI or
abstract. For side chains in water the nonbonded parameters and the water model decide the answer; backbone torsions
barely enter.

What every candidate gets wrong:
* **Salt bridges are too strong** in every fixed-charge set without corrections. The guanidinium-acetate association
  constant is 0.37 M^-1 by experiment and 0.94-11.65 M^-1 across force fields: 4.52 in ff99SB-ILDN/TIP3P, 2.23 with
  TIP4P-Ew (Debiec et al. 2014 J Phys Chem B, full text).
* **Cation-pi goes the other way.** Uncorrected CHARMM36m and ff14SB underbind it (Liu et al. 2021, abstract), and only
  CHARMM36 has published corrections.
* **Force fields disagree by the depth of a well.** Over 46 orientation-fixed analogue pairs, CHARMM36m binds 0.2
  (nonpolar), 0.6 (polar) and 0.8 kcal/mol (salt bridges) more than a99SB-disp on average, and up to 2.9 for Arg-Glu
  (Gong, Zhang, Chen 2024 J Phys Chem B, full text).
* **One integral target does not fix the shape.** Two corrections fitted to the same osmotic data differ by up to 2
  kcal/mol at contact (Yoo, Aksimentiev 2018 Phys Chem Chem Phys, full text).

| candidate | for | against |
|---|---|---|
| **DES-Amber, TIP4P-D** (Piana et al. 2020 J Chem Theory Comput; SI full text, main text abstract) | the only force field fitted to osmotic coefficients of salts and amino acids, the integrated pair free energies (SI Table S3: Ala, Ser, Lys, Val within 0.05); ionic charges scaled by 0.9 and charged-group LJ refitted; none of nine complexes dissociates in 20 us. Independent: the only one of 20 models that reproduces COR15A's NMR relaxation (Rindfleisch et al. 2025 J Chem Theory Comput, full text); the only one without persistent, too-tight salt bridges between ProTalpha and its folded partner (Bugge et al. 2025 Nat Commun, full text) | residual errors at 2 M: Arg 0.59 against 0.695 (too associated), Thr 1.08 against 0.98; complex free energies off by up to 7 kcal/mol; no aromatic, amide or cation-pi test; no small-solute test outside its authors'; not in OpenMM (official Desmond files, an unofficial GROMACS port) |
| ff19SB, OPC (Tian et al. 2020, full text) | closest to ubiquitin's weak self-association (Kd 4.4 mM) among four force fields (Abriata, Dal Peraro 2021, full text); errors independent of the D. E. Shaw lineage; in OpenMM and AmberTools | no small-solute association data in OPC; ff99SB-lineage side chains, whose salt bridges are 6x too strong in TIP4P-Ew; IDPs too compact: alpha-synuclein Rg 18.4 A against 22.9 A for a99SB-disp in the same protocol (Pedersen et al. 2023 Proteins, full text) |
| CHARMM36m with NBFIX, CUFIX and cation-pi corrections, CHARMM TIP3P | the only family with cation-pi corrections tested against experiment; best on amides | too sticky: ubiquitin aggregates (Abriata 2021); charged pairs stronger than a99SB-disp (Gong 2024); IDP Rg error 22% (Robustelli 2018) |
| a99SB-disp, TIP4P-D | IDP Rg error 6% over nine IDPs (Robustelli 2018) | association too weak: ubiquitin stays monomeric, barnase-barstar dissociates; salt bridges in GB1 25-68% populated where NMR finds none (Ahmed et al. 2018, full text) |
| ff99SB-ILDN or ff14SB, TIP3P | the 44-domain panel's reference (2.3) | guanidinium-acetate 12x; ubiquitin aggregates; IDPs collapse |

* **Why DES-Amber.**
  * Upside's errors already run toward compaction: IDRs 11-15% too compact (8.4), and the large proteins' non-native
    globules (8.3.4). A sticky reference would add to both.
  * DES-Amber is the one fitted to side chains' pair free energies in water.
  * In independent tests it neither aggregates nor loses its complexes, and it gets a charged complex right.
  * It is Amber's lineage: a99SB-ILDN, then a99SB-disp.
* **Its known errors.** Arg is too associated, Thr too repulsive, and cation-pi is untested, likely weak as in every
  fixed-charge set. These are pair-specific errors for the correction table to absorb, and its size will show them.
* **The evidence above is for the exposed limit** (user 10-29, "Buried and exposed pairs"). Osmotic coefficients and
  association constants are measured in water. For buried pairs a third review (`ff_buried.md`, each claim marked)
  found:
  * **The dry limit of apolar pairs is one model across the Amber line.** In the parameter files (DESRES's, checked
    against OpenMM's), Ala, Val, Leu, Ile, Phe, Tyr, Trp, Cys and Pro carry the same LJ and charges in DES-Amber,
    a99SB-disp, ff99SB-ILDN, ff14SB and ff19SB. ff19SB changed only the sulfur and thiol-H LJ (from GAFF2). So for
    the pairs that are 80% buried, DES-Amber against ff19SB/OPC is a choice of the water leg only.
  * **DES-Amber's own changes are untested out of water.** It changed:
    * Asn/Gln amide and Ser/Thr hydroxyl charges;
    * Met: the S charge -0.27 to -0.47 and its sigma 3.56 to 3.80 A, which is in the 0.9-scaled release and is not
      described in its SI;
    * the LJ of the His polar H;
    * the backbone;
    * the charged groups, whose 0.9 scaling weakens a dry salt bridge by 19%, where electronic-screening corrections
      would ask for about 0.75.
  * **Transfer from water to cyclohexane**, the burial term's quantity under option 2 (the reviewer's arithmetic on
    the SI of Zhang et al. 2018 J Chem Inf Model, 16 analogues), RMSE and mean signed error in kcal/mol:
    * ff14SB/TIP3P 0.57 and -0.05, ff99SB-ILDN 0.59 and -0.05;
    * CHARMM27 1.15 and -0.75, OPLS-AA/L 0.97 and -0.66.
    * The Amber figure is partly two errors cancelling, hydration and cyclohexane solvation both too weak.
    * No data for DES-Amber, a99SB-disp, ff19SB or CHARMM36m. In a water-model scan on fb15, TIP4P-D makes the
      analogues slightly more hydrophilic.
  * **Buried mutations** (Gapsys et al. 2016 Angew Chem, barnase, 119 mutations; split by burial by the reviewer).
    * Every force field errs 0.1-0.45 kcal/mol more on buried sites than exposed, and all underestimate how much
      buried mutations destabilize.
    * Buried hydrophobic changes: CHARMM36 0.71-0.72 kcal/mol, Amber99sb*-ILDN 1.06.
    * The ranking flips on staphylococcal nuclease.
    * No such test exists for DES-Amber, a99SB-disp, ff19SB or CHARMM36m.
  * **DES-Amber's own folding enthalpies** are 11-27 kcal/mol too small for seven fast folders (its SI Table S15).
  * **Reading.** The buried evidence does not move the choice. DES-Amber and ff19SB share the dry apolar pairs.
    CHARMM36's edge on buried barnase sites is small and protein-dependent, and its family is the stickiest in water.
    The buried condition needs its own checks in the pilot.
* **Implicit water (user 10-30: "check if implicit water ff exist and can work here").** A fourth review
  (`ff_implicit.md`, each claim marked; literature and documentation, no simulation) found none that can be the
  reference, so W_water stays in explicit water.
  * **In water, GB is a copy of TIP3P.** GB-Neck2's mbondi3 radii and GBSW's and GBMV2's were fitted to TIP3P pair
    PMFs, and TIP3P-family water overbinds guanidinium-acetate 2.5-12 times (above).
  * **Measured pair errors.** Before refitting, an Arg-Glu salt bridge is about 3.5 kcal/mol too strong in GB-Neck2
    against TIP3P (Nguyen et al. 2013), and propylguanidinium-ethylacetate is -19 (AGBNP1) and -6.5 kcal/mol (AGBNP2)
    against -8.5 in explicit water (Gallicchio et al. 2009). No continuum model has the solvent-separated minimum. No
    implicit-solvent association constant for any of the pilot's pairs was found.
  * **Buried atoms, the condition the tables act in.** Pairwise GB makes buried atoms' Born radii too small: on
    myoglobin standard pairwise GB puts the pair term 33% too large and the self term 26% too negative against Poisson
    (Onufriev et al. 2002). OBC's buried radii are "still much smaller" than Poisson's (Mongan et al. 2007), GB-Neck2's
    less so (Nguyen et al. 2013), and GB-Neck2's carboxylate pKa errors grow with burial (thioredoxin Asp26, -3.7 at 8%
    exposure). EEF1 and IMM1 neutralize ionic side chains, with solvation parameters that "were largely arbitrary"
    (Lazaridis 2014). IMM1's interior rule, epsilon = r^0.85, was adjusted to insertion energies, and by the
    reviewer's arithmetic makes pairs only 1.2-1.3 times stronger than in its water.
  * **Proteins.** Over eight IDPs the scaling exponent is 0.38 (ff14SBonlysc with GB-Neck2) and 0.33 (a99SB-disp with
    GB-Neck2) against 0.60 by experiment (Greener 2024). HDGB, GBSW and IMM1 deviate from explicit bilayer pair PMFs
    (Mirjalili, Feig 2015). PRIMO, a coarse-grained model fitted to GBMV, inherited its errors. Machine-learned implicit
    solvents are surrogates of TIP3P or TIP5P.
  * **Pairings.** No implicit model is fitted with DES-Amber; ff19SB with GB is unvalidated; GB99dms, a99SB-disp's
    refit, over-expands IDPs (0.79).
  * **Where one can serve:** the electrostatic part of U_dry for charged and polar pairs (option 2 above), by
    Poisson-Boltzmann or an accurate GB (GBMV2, GBNSR6) in a low-dielectric host. The result depends on the host's
    dielectric, which theory does not fix, so it is checked first against buried charges in staphylococcal nuclease:
    an apparent dielectric of 10 or more for internal groups (Karp et al. 2007), and a buried Glu-Lys pair 2.6 A apart
    worth 5 kcal/mol (an apparent dielectric near 25, inferred by the reviewer). U_dry of nonpolar pairs needs no
    solvent model: it is the solute potential, the same Lennard-Jones in implicit and explicit models.
* **The pilot checks it before use (BU2; the rule is a proposal, fixed before the data).**
  * **Exposed limit:** the guanidinium-acetate and butylammonium-acetate association constants, computed by
    Debiec's protocol, against 0.37 and 0.31 M^-1 (Springs, Haake 1977, as Debiec et al. tabulate them).
  * **Buried limit:**
    * the water-to-cyclohexane transfer free energies of the analogues, against Radzicka and Wolfenden 1988. For
      the apolar analogues only the water leg differs between the two force fields.
    * the N-methylacetamide dimer's free energy in CCl4 against water, about -0.9 to -2.4 against +3.1 kcal/mol by
      experiment (Klotz, as Ben-Tal et al. 1997 compile it; methods in CCl4 differ by 1.5).
  * ff19SB/OPC computes the same quantities and the pilot's pairs, so the reference's own spread is measured.
  * DES-Amber stays the reference unless ff19SB/OPC is closer on the sum of |ln(K_sim/K_exp)| over the two
    constants. If both are off by more than a factor 2 on guanidinium-acetate, the pilot stops for the user. It also
    stops for the user if the buried checks rank the two force fields the other way from the association constants.
  * The GROMACS port is used only after its energies on a test pair equal those of the official Desmond files.

**A second version from dry MARTINI's side chains** (user 11-02: "besides SC table built from AA ff, we can try
another version starting with dryMARTINI SC"; to be tested and implemented later). Two CG tables are built on the one
side-chain definition and read by the same diagnostic: CG-AA from DES-Amber (above) and CG-DM from dry MARTINI.
* **Its construction is the hybrid's, with a side chain as the target.** `_run_sc_task` tabulates one state's
  conformers, as martini22 beads, against one environment bead. For CG-DM the target is a second side chain's
  martini22 beads over its own conformers. The Boltzmann sum runs over both conformer sets and the relative pose, and
  each bead pair interacts by dry MARTINI's published form (AGENTS.md: potential-shifted LJ and reaction field, to
  1.2 nm), as in every hybrid table.
* **No water to sample.** Dry MARTINI holds its solvent in its parameters, so the sum is the free energy (item 1 of
  "For two side chains in water" above). CG-DM is a numerical integral of the kind `/sc_table`'s build already does,
  with no umbrella sampling. So it can cover all 210 type pairs, and BU3's diagnostic can read every pair, where
  CG-AA's pilot reads a chosen few.
* **One parent in the hybrid.** Under CG-DM the side chains meet each other and the lipids through one force field,
  which removes the hybrid's two parents (below).
* **What it carries, to be measured rather than assumed.**
  * The shape is martini22's: one bead for most side chains, 2-4 for ARG, LYS, HIS, PHE, TYR and TRP (the screen
    above). The diagnostic then measures how well the one-bead forms carry martini22's shape, not the all-atom one.
  * Dry MARTINI's solvent sits in every bead pair's LJ, so CG-DM is a water-everywhere table (question 2). In a core
    it counts the hydrophobic effect beside the burial term (question 3), as CG-AA's water table would.
  * How well it gives side-chain association in water is not known here. BU2's exposed checks apply to it unchanged:
    the guanidinium-acetate and butylammonium-acetate association constants, computed for dry MARTINI's beads of
    those groups, against 0.37 and 0.31 M^-1.
  * Its temperature is question 4's. Its native units are converted once at h5-build time, with the factors passed
    explicitly, as for `martini.h5` (AGENTS.md, the dry-MARTINI unit contract).
* **How the two are compared (proposal).** Each is read on the native panels with no correction (BU5), then given its
  correction (BU6). A correction's departure from zero is its parent's error in a protein, pair by pair (above), so at
  equal native panels the parent with the smaller correction is the better one. CG-DM is the cheaper build, so it can
  also carry the pipeline first (the shared definition, the diagnostic, the engine's new forms, the correction's
  training) while CG-AA's sampling runs.

**The corresponding change in the hybrid (user 10-29).** The side-chain/lipid table describes the same coarse-grained
side chain as the pair table, so the two change together.
* **One side-chain definition for both builders.** States, conformer ensembles and their weights, beads and
  directions are defined once and read by both. `/sc_table` takes its states from `sidechain.h5` today, and the
  engine checks `rotamer_count` against it (up.md 2.6). A residue that gets more states (F5) gets them in `/sc_table`
  too, from the same conformer code. A bead that carries a frame (F4) defines `/sc_table`'s azimuth as well.
* **The conformer weights.** If the pair derivation weights each state's conformers by the all-atom force field,
  `_sidechain_conformers` takes the same weights in place of equal ones.
* **The same diagnostic for `/sc_table`.** Its form is (r, theta) about the CB with the azimuth averaged, so it does
  not see chi1, and states that differ only in chi1 get nearly the same table (up.md 2.6). The full (r, theta, phi)
  free energy in the residue frame is compared with its azimuthal average, per state and target, and phi is added where
  the difference is large.
* **Physical, untrained.** The side-chain/lipid table keeps no trained correction (AGENTS.md: everything outside the
  Upside core is physical). Only the pair table's correction is trained, on soluble proteins.
* **Two parents.** In the hybrid the side chains then meet each other through an all-atom force field's free energy
  and meet the lipids through dry MARTINI's. That is the case today too (trained pair tables against dry MARTINI), and
  question 2 below decides whether the pair table carries water-mediated free energy into the bilayer. Under CG-DM
  both come from dry MARTINI.
* **The other consumers of the beads** change with any new placement or state set: `hbond_coverage`,
  `hbond_coverage_hydrophobe` and the burial couplings (`sigmoid_coupling_environment`,
  `bb_sigmoid_coupling_environment`) all read `placement_fixed_point_vector_only` (`py/upside_config.py`).

**Open questions, for the pilot and the user.**
1. **The route**, A, or A with B as a check. A samples water explicitly, since no implicit model can be the reference
   (10-30, "Implicit water" above). Implicit models keep two possible uses: Poisson-Boltzmann or an accurate GB for
   the electrostatic part of U_dry, after its check on buried charges, and GB as a pre-screen of which pairs need more
   tables, which is untested.
2. **The reference condition** (user 10-29: most contacts are buried, "Buried and exposed pairs" above). The choices
   are water everywhere (UNRES's choice), two limits mixed by burial (recommended), or force matching. The free
   energy in water puts the hydrophobic effect and the screening of salt bridges into the pair table wherever the pair
   is: in a core, in the bilayer. Pair free energies at a bilayer interface also differ from water's pair by pair, so
   in the hybrid the same choice decides what the pair table carries into the bilayer.
3. **Burial.** The pair table and the burial term carry the hydrophobic effect together today, co-trained.
   * With water everywhere, a CG pair table cannot be put into ff2.1 or pre31 beside their burial term without
     counting part of it twice. So the correction's training co-trains burial, and 7.3's gate applies.
   * With two limits, the burial term is the transfer free energy and the split holds by construction, but the burial
     term is re-derived as well.
4. **Temperature.** The CG table is a free energy at one temperature, as the hybrid's is at 0.8647 T_up. For the pair
   table that is the training temperature of 6.3. Free energies at two temperatures would give the enthalpy and
   entropy that 8.3.4 finds absent from every term; a later option.
5. **Units.** The all-atom force field's units are converted once at h5-build time, with the factors passed explicitly,
   as the dry-MARTINI contract does (AGENTS.md).
6. **The rotamer 1-body** stays Dunbrack's PDB statistics. Those carry packing selection, as the Ramachandran map
   carries fold selection (findings 1.15-1.16), so with a CG pair table they may count packing twice. Not part of this
   plan; a measurement for after the pilot.
7. **The stage.** Whether the CG pair table is the base's (S3), before every training change, or a design change in
   S5 beside D1-D4 (8.3.4 lists more beads per side chain among the large changes).
8. **Sites** for ARG, LYS, TRP, TYR and PHE: answered on the steric proxy by the user's rule of 10-30 ("Tables
   against sites" above). One bead stays, since a bead with a frame (F4) is more accurate than sites for all five.
   BU3 applies the same rule on the all-atom free energy.
9. **The parent** (user 11-02). Whether CG-DM is the pipeline's first build, a candidate beside CG-AA, or both, and the
   rule that picks between them (proposal under "A second version" above).

**Steps (BU1-BU6).**
1. [x] Recorded, with the geometric screen (10-29).
2. [ ] **BU1.** The user's choices: questions 1, 2, 7 and 9, and the diagnostic's threshold.
3. [ ] **BU2.** The pipeline, from `martini_build_tables.py`'s conformer code: the shared side-chain definition; the
   reference's check (above); then route A on a pilot of pairs chosen from the screen to span it, with seeds that
   agree (2.3). CG-DM for every type pair from the same code, with the exposed checks on dry MARTINI's beads.
4. [ ] **BU3.** The diagnostic, F0 to F5, on CG-AA's pilot, CG-DM's pairs and `/sc_table`. It decides the forms,
   with F4 fitted so that it places no well where its data do not reach, and applies the user's rule on sites
   (10-30) against the best one-bead form.
5. [ ] **BU4.** Every pair, in the forms BU3 chose, for each parent kept; `/sc_table` rebuilt on the same definition;
   the engine's new forms through 2.1 and 2.2.
6. [ ] **BU5.** Each CG table read on the native panels with no correction, under question 3's burial decision.
7. [ ] **BU6.** Each correction trained as the only change against a control (2.2), behind 7.3's gate; the parents
   compared by their corrections ("A second version" above).

### 7.5 The carbonyl O: placed or integrated (proposed 11-02)

User 11-02: "there is oxygen remove and add back in each integration cycle. Check if we can do everything without
removing oxygen", and: "in jumper's original paper, the backbone remove and add O in each step. it is not only in
hybrid". To be checked and implemented later.

**The model today, Jumper's inner loop** (Jumper et al. 2018, both PLoS Comput Biol papers, Fig 1; thesis 4.4):
* Each residue is N, CA and C. At every force evaluation the carbonyl O and the amide H "are deterministically
  placed" from them: x_O = x_C + 1.24 A d_O, with d_O = unitvec(unitvec(C - CA) + unitvec(C - N_next)), so O lies in
  the plane of CA, C and the next N (`infer_H_O`, written by `upside_config.write_infer_H_O`).
* The forces on O, H and the side-chain beads are "pulled back" onto N, CA and C by the chain rule, and the dynamics
  run on N, CA and C alone (Steps 5-6).
* So O has no degrees of freedom of its own: it is left out of the integration and rebuilt at every evaluation, in
  every config. The C-terminal residue has no O. The hybrid adds only a frozen O slot in `pos` that
  `martini_hybrid_position` overwrites (up.md 5).

**What reads the placed O.** Every term built on `infer_H_O`'s acceptors, which give each O's position and its C=O
direction d_O (`py/upside_config.py`):
* the backbone H-bond (`protein_hbond`, and the H-bond energy on it);
* side-chain coverage of the backbone (`write_rotamer_backbone`), which uses d_O's angle (thesis 4.4: d_H and d_O "are
  used to assess angular components of both hydrogen bonding and side chain interactions");
* backbone desolvation's coverage (`write_bb_environment`);
* the membrane potentials' backbone terms (`write_membrane_potential3`, `write_membrane_potential4`);
* the hybrid's BB centre (`martini_hybrid_position`).

**What integrating O takes** (the check is whether every item works):
* **The layout.** Each residue carries N, CA, C and O in `pos`, the hybrid's layout today, so the two layouts become
  one. The first O comes from the PDB; a random start places it once. `infer_H_O` then places only H, and a node reads
  O and d_O = unitvec(O - C) from `pos` for the terms above. The C-terminal residue's O needs a rule, since the
  placement has no next N there.
* **Bonded terms.** O needs a C=O bond, angles to CA and to the next N, and a planarity term, none of which the core
  has. They are physical springs with no trained part, so they are fixed before any test, not tuned to it. Their
  stiffness bears on the timestep, and the timesteps in use (0.009 in training, 0.015 on the 44-domain panel; 1.4,
  2.3) do not move to suit them. Upside's protein atoms have unit mass, so a bond no stiffer than the backbone's
  (`--bond-stiffness`, 48 E_up/A^2) adds no faster motion.
* **The ensemble.** A placed O is a function of N, CA and C. An integrated O adds three degrees of freedom per residue
  and spreads about its placed position: along a bond as stiff as the backbone's, sqrt(kT/k) = 0.13 A at T 0.85, on
  top of what the placement inherits from N, CA and C. Every term above then averages over that spread, while the
  H-bond and coverage tables were trained with O at its placement. So the change is a deliberate departure (2.2): it
  is read on the native panels against the placed O, and if they lose, those tables are retrained with it, behind
  7.3's gate.
* **The rest of the engine.** Pivot moves (the moved range takes the O), replica exchange, the logged trajectory (O
  logged as integrated, where `mdtraj_upside.py` rebuilds it today), ConDiv's native structures and frames, the
  readers of the three-atom layout in `py/` and `example/`, and the GPU's `device_infer_h_o` and H-bond inputs.
* **The H.** Jumper places H the same way. The user named O; whether H follows is part of the check.
* **The hybrid.** Its O slot becomes a dynamic particle, and the code that holds the slot fixed each round and
  overwrites it at every evaluation is deleted: the O half of `active_protein_proxy_fixed_atoms` and of the barostat's
  `hybrid_derived_slots`, and `martini_hybrid_position`'s O. BB stays derived, from N, CA, C and the integrated O. If
  O stays placed, the hybrid's frozen O slot can still be dropped from `pos`, a smaller cleanup that leaves the model
  unchanged.
* **Cost** decides little: the integrator and thermostat are 1.1-1.5% of an evaluation and the springs part of
  3.4-4.8% (10.1). Integrating O adds a third more integrated atoms and the new springs, and removes the O placement.

**The check (proposal; nothing is run).**
1. The bonded terms and the node that reads O from `pos`, each through `tests/node_fd.py`.
2. With O at its placement, every term that reads O equals today's: a test of the plumbing, with no physics in it.
3. Short dynamics on a few native-panel proteins at the timesteps in use: O's spread about its placement, the H-bond
   count and energy, KE/1.5kT with the new degrees of freedom counted, and the C-N and C=O bond lengths.
4. The native panels against the placed O (2.2). If they lose, whether to retrain the tables that read O goes to the
   user.

### 7.6 Steps

1. [ ] The user chooses the side-chain model and the starting parameters (11, items 3-4).
2. [ ] The base's c (6.4 item 1), which fixes the training mapping.
3. [ ] The baselines of S4 on the base (section 8).
4. [ ] If a change co-trains the trained tables: the control training and its gate (7.3).
5. [ ] The bottom-up pair tables, BU1-BU6 (7.4), at the stage the user sets.
6. [ ] The check of the integrated carbonyl O (7.5), and the user's decision on it.

## 8. Training changes (S4, S5)

### 8.1 Candidates and order

| track | step | kind | answers | stage | waits on | status |
|---|---|---|---|---|---|---|
| HDX | H1 | baseline, ubiquitin under ff2.1 and pre30 | | S4 | | done 10-28 |
| HDX | H2 | baseline, ubiquitin under pre31 | | S4 | pre31's arms complete | open |
| HDX | H3 | baseline REMD of the three HDX test proteins | | S4 | the base | open |
| HDX | H4 | training data | | S4 | the user (data use, 11 item 9) | open |
| HDX | H5 | objective term | the folded state's openings (H1) | S5 | H3, H4, the training mapping | open |
| large | L1 | the de novo benchmark and the base's run on it | | S4 | the base | open |
| large | L2 | REMD free energies, globule against native | | S4 | the base | open |
| large | L3 | 8.3's measurements repeated with pre31 | | S4 | pre31's validation | open |
| large | L4 | decoys through a replay buffer | no negative design (8.3); de novo states in training (8.6) | S5 | L1, L2 | open |
| large | L5 | training past 150 residues on crops | the training range | S5 | L1, its pilot | open |
| large | L6 | design changes D1-D4 | the trap | S5 | L2, L3 | open |
| IDR | B0 | baseline under ff2.1, pre31 and the SARW | | S4 | | done 10-28 |
| IDR | B1 | ACTR at 298 K | the temperature mapping | S4 | | open (Mac) |
| IDR | B2 | longer sampling or REMD | the unresolved entries | S4 | the user's choice | open |
| IDR | B0 on the base | | | S4 | the base | open |
| IDR | I1 | objective term, IDR size | residue specificity (B0) | S5 | B2; after HDX and large proteins | open |
| IDR | I2 | the DSE target | not indicated by B0 | | | |
| IDR | I3 | local backbone balance, with D3 | undecided (B0) | S5 | B1, B2 | open |
| balance | N1 | baseline: the helix lean and what the checkpoint tests miss | | S4 | Peng's DONE; the temperature calibration | interim read 12-12 |
| balance | N2 | class-balanced contrast | the helix lean (N1) | S5 | N1 at DONE; the user (11 item 19) | open |
| balance | N3 | objective term, measured stabilities | the helix lean and the temperature scale (N1) | S5 | the temperature calibration; H4's data use; its cost | open |
| other | | 8.5 | | S5 | a measured defect each | |

Order within S5 is the user's priority: HDX, then large proteins, then IDRs. The balance track (8.6) is not yet placed
in it (11, item 19). Inside large proteins, L2's branches set D1-D4's order (8.3). The trainer's gate (7.3) comes before any change that co-trains the trained tables.

### 8.2 HDX

User 10-28: change what the training fits, with HDX first, large-protein performance second and IDR sequences third.
The energy's functional form stays spline tables; the change is in the objective, terms added to ConDiv's contrast.

**Why ConDiv does not fit HDX.**
* An amide's dG_HX is the free energy of the state in which it is open, -RT ln K_op. ConDiv's objective holds no free
  energy.
* NSE asks that free replicas started at the native stay where the native-restrained replica is. DSE asks that
  unfolded frames match a chain with no attractions.
* Neither sets how stable the fold is or which part of it opens first, so HDX agreement is whatever that fixed point
  leaves. Upside FF2 on Peng's three proteins: censored Spearman 0.61, 0.43 and 0.32.

**The terms.** Each is built from the per-frame dV/da the engine already returns (`ConDiv.py` `compute_divergence`).
* **HDX, per measured amide i** at the experiment's temperature, with MBAR weights over the replica ladder:
  d dG_i / da = <dV/da>_open,i - <dV/da>_closed,i, a contrast of the same kind as NSE.
  * The loss is sum_i (dG_i - dG_i,exp)^2.
  * An amide the model censors enters one-sided.
* **Global stability** is the same contrast between unfolded and folded frames. Folded and unfolded are read with the
  native panels' Q cutoff (2.3).
* Each term names the parameter groups it trains (2.2 rule 6).

**The data, and what a per-amide term can use** (literature read 10-29).
* **Ferrari et al.** Ramos Ferrari AJ, Dixit S, ... Guttman M, Rocklin GJ, "Large-scale discovery, analysis and
  design of protein energy landscapes", Nature 2026, doi:10.1038/s41586-026-10465-z; bioRxiv 2025,
  doi:10.1101/2025.03.20.644235.
  * Intact-protein mHDX-MS gives a distribution of opening free energies for each of 5,778 domains of 28-64 residues.
  * The authors write that the measurements "do not resolve which rates stem from which residues". Site-resolved data
    come from HDX-NMR on 13 domains.
  * 4,464 of the domains overlap Tsuboyama's set.
  * The data are public on Zenodo (doi:10.5281/zenodo.14983481, CC BY 4.0, 81 GB, registration requested).
  * Read: the preprint in part and the Zenodo record; the Nature page was not opened.
* **Tsuboyama et al. 2023** (Nature 620:434, full text in part): about 776,000 unfolding free energies by cDNA display
  proteolysis.
  * Coverage: 331 natural and 148 designed domains of 40-72 residues and their mutants, at room temperature, with a
    dynamic range of about 5 kcal/mol.
  * Data: Zenodo record 7992926.
* **So the per-amide term fits residue-resolved data only:** Peng's three proteins, which are the test set, and
  Ferrari's 13 HDX-NMR domains.
* **For the 5,778 domains, a domain-level term (proposal):** the model's distribution of opening free energies per
  domain against the measured one, with global stability from Tsuboyama. Its form is still to be designed.
* **Precedent.**
  * HDX has been used to reweight simulated ensembles: Best and Vendruscolo 2006, Structure (secondary source); HDXer,
    Bradshaw et al. 2020, Biophys J (abstract); Wan et al. 2020, JCTC (abstract).
  * For one protein, HDX fitted a protein-specific coarse-grained model's interaction strengths (Zhu, Li and Wang
    2021, Chin Phys B, AICG2+ on IkBa, abstract).
  * No transferable force field trained on HDX was found; the search was not exhaustive.

**Conditions, from H1** (ubiquitin, findings 5.7):
1. **Its own sampling.**
   * One ConDiv step (12 x 8000 tu) is 1/319 of the REMD that resolves ubiquitin's amides to 5.6 kcal/mol at 273 K.
   * So each HDX protein gets its own REMD, reused across updates by reweighting to the new parameters while its ESS
     holds (DiffTRe, Thaler and Zavadlav 2021; CALVADOS, Tesei et al. 2021), and rerun when the ESS falls.
2. **Signal only below the bound.**
   * Resolving experiment's 8.5 kcal/mol at 273 K would take about 200 such runs.
   * So the term acts on local and subglobal openings, and on small, marginally stable domains: HEEH_rd4_0097 at
     2.2-4.3 kcal/mol, and the 28-64-residue domains of Ferrari et al.
3. **A fixed temperature mapping** (6.3 item 1).
   * Peng reads FF2 at 300 K against an experiment at 273 K, at the temperature where the model's global stability
     matches. A term trained at a chosen temperature therefore learns nothing about stability.
4. **A frozen definition of open.**
   * The estimator reads the trained burial weights. ff2.1 to pre30 moves dG by 0.12 kcal/mol RMS through the
     definition alone.
   * The estimator keeps ff2.1's tables, also after D2b retrains the burial weights, so training cannot redefine
     "open" instead of changing the ensemble.
5. **A ladder that mixes.** Each protein's ladder spans its own measured transition, with walkers making round trips
   across it. pre30's ubiquitin ladder makes 3 round trips and its dG is not converged.

**What the term has to move, by H1.**
* ff2.1 opens the seven amides experiment assigns to global unfolding by fluctuations of the folded state: 3.5-7.0
  kcal/mol, against 7.7-8.5.
* pre30's ubiquitin melts about 0.06 T_up lower than ff2.1's, which the benchmark's bottom-rung TM-score hides.
* So the term must raise the folded state's opening free energies at those amides while holding global stability.

**H1's readout:**
* the pipeline reproduces Peng's FF2 (Spearman 0.90);
* a full benchmark REMD resolves 14-15 of the 24 measured amides at 273 K (bound 5.6 kcal/mol);
* the "open" definition alone shifts dG by 0.12 kcal/mol (condition 4).

**Steps** (user 10-28: "record the plannings. We will run it later"; none starts without the user's word).
- [x] H1 (10-28): ubiquitin on the Peng-benchmark REMD; findings 5.7, `scratchpad/hdx_term_20261028/` (section 12).
- [ ] H2: H1's readout on pre32's ubiquitin arms, once both hold a COMPLETE file. No new run.
  * The arms are those of pre32's Peng validation, `/beagle3/trsosnic/yinhan/ff3_benchmark/runs/ubiquitin_{native,denovo}_ff_3.2_p57_09`
    (submitted 08:57 11-08; the first candidate `ff_3.2_w32_03`'s were deleted with its validation, user 11-08),
    and their replicas are kept until H2 is read. pre31's arms cannot serve: its native arm's replicas were deleted
    11-04 after scoring (pre31 is transitional, user 11-04).
  * H1's rules are kept unchanged, and H2 is read against H1's ff2.1.
  * It feeds the choice of the base (7.2). The script edits it needs are in section 12.
- [ ] H3: Upside 3 REMD of EHEE_rd2_0005, HEEH_rd4_0097 and Ub psWT, each under ff2.1 and under the base, from the
  native, on the Upside 3 tree (`env_upside3.sh`) through midway2.
  * **Reading.** With H1's rules, at each experiment's temperature on the training mapping (EHEE 298 K, HEEH 278 K,
    Ub 273 K), and at Peng's comparison temperatures.
  * **Protocol: Peng's for FF2** (SI pp. 12-13; Table S3):
    * EHEE and HEEH: 14 replicas on 0.80-0.995, 4,000,000 tu, the first 500 frames dropped.
    * Ub: three independent runs, 14 replicas on 0.80-1.02, at least 2,400,000 tu each, the first half dropped.
    * Frames every 100 tu in all of them.
    * The ladder changes only if a force field's transition leaves the range, and the change is recorded.
  * **Inputs.**
    * Peng's design models: `/project2/trsosnic/share/HEEH_rd4_0097.pdb` and
      `/project/trsosnic/yinhan/bioemu2_hdx/inputs/EHEE_rd2_0005_ref.pdb`.
    * Ub psWT: `/project/trsosnic/yinhan/bioemu2_hdx/inputs/1UBQ_psWT_ref.pdb`, 1UBQ with residues 45 and 68
      renamed, as Peng started from 1UBQ.
  * **Cost, estimated from H1's arm.** That arm (one node, 14 CPUs, 55 us per system-step) took six 10.5 h chunks for
    2.43M tu. So each Ub run is about 60 node-hours, and EHEE and HEEH about 50 each at half the size and 1.6 times
    the length: about 280 node-hours per force field, about 570 for both.
  * **Running.** Through the benchmark's `bench_run.py` chunking, or an equivalent driver, with the jobs recorded in
    `remote_jobs.md`.
  * **Purpose.** It gives the baseline a trained term must beat, and the three proteins stay held out of training.
    No Upside run of EHEE or HEEH exists on either cluster.
- [ ] H4: the training data.
  * Ferrari et al.'s 5,778 domains (public on Zenodo; the records say the user requested them through the authors'
    form, as for `diffusion_dynamics.md` Phase 2 E2). How they enter the objective is 11, item 9.
  * Tsuboyama et al. 2023 for global stability, processed into per-domain targets with the folded and unfolded
    definitions above.
  * Families are checked against H3's test set.
- [ ] H5: the HDX term in the trainer, after H3, H4 and the training mapping (6.3).
  * It must reach censored Spearman at least FF2's on H3's three proteins, with a block bootstrap
    (`diffusion_dynamics.md` Phase 2 E4's rule), and pass 2.2's acceptance rule on the native panels.
  * The Boltz add-on of `diffusion_dynamics.md` Phase 2 uses the same data and test, and both routes are read on one
    rule.

### 8.3 Large proteins

Investigation: plan.md Phase 22, 2026-10-19.

#### 8.3.1 The problem

Upside folds large proteins de novo poorly (user, 10-19).
* **Jumper 2018** (PLoS CB e1006578): all 20 test proteins under 100 residues come within 5 A of the native from an
  unfolded start. The CASP11 targets of 115-178 residues do not, and T0855-D1 (115) never found its fold. ConDiv's
  short runs "optimiz[e] only over fluctuations in or near the native well".
* **Peng 2022** (FF2, JCTC 18:550): reversible folding only for the 40- and 43-residue mini-proteins. Ubiquitin (76)
  did not refold within a CPU-week because of long-lived misfolded states.
* **Nothing above 150 residues has been trained or benchmarked de novo.** The 456 training proteins are 50-150 residues
  (median 114), the 44-domain panel 50-75, the Peng de novo set at most 92.

#### 8.3.2 What was measured (ff2.1)

**The native-start size trend is the metric.**
* On the 89-domain mdCATH panel, ff_2.1_ctrl38 folds 0.42, 0.44 and 0.24 of frames in the 50-100, 101-150 and 151-250
  bins. "Folded" is Q at or above the all-atom 5th percentile, a cutoff that tightens with N as the all-atom Q spread
  narrows.
* Upside's mean Q sits about 0.13 below all-atom in every bin and its Rg at 1.01 of native. With a fixed-offset cutoff
  the trend disappears.
* So Upside holds large natives; the problem is reaching them.

**De novo test** (ff2.1 released, 60,000 tu per run, Mac Studio).
* **Proteins.** T4 lysozyme 2LZM (164 residues), RNase HI 2RN2 (155) and A. vinelandii flavodoxin II 1YOB (179, apo
  chain) all refold in vitro without a ribosome. The engrailed homeodomain 1ENH (54) is the control.
* **Starts.**
  * native, with the panel's anneal (T 0.05 to T over t 96-400);
  * bulk, a random-dihedral chain with the same anneal;
  * vectorial: 30 residues annealed for 2,000 tu, then 5 residues added every 1,000 tu at T (each new segment PPII
    and turned away from the chain), then the full chain to 60,000 tu.
* **Quench.** Every last frame was quenched for 1,000 tu at T 0.3.
* **Measures.** Q is the CA native-contact fraction (|i-j| >= 4, d < 8 A, formed below 1.2 d0; nonlocal Q only
  |i-j| > 12). H-bonds are counted from H and O placed on the backbone (H...O < 2.5 A), which reproduces the crystal
  counts.

T 0.80, native x3, bulk x6, vectorial x6:

| | Q_end native / bulk / vectorial | nonlocal Q de novo, max | helical H-bonds de novo / native start | E_quench native / best of 12 de novo |
|---|---|---|---|---|
| 1ENH (54) | 0.74 / 0.43 / 0.40 | 0.20 | 0.64 | -271 / -264 |
| 1YOB (179) | 0.60 / 0.10 / 0.09 | 0.07 | 0.62 | -805 / -703 |
| 2LZM (164) | 0.62 / 0.15 / 0.15 | 0.11 | 0.36 | -793 / -684 |
| 2RN2 (155) | 0.68 / 0.11 / 0.11 | 0.09 | 0.56 | -736 / -645 |

T 0.88 and 0.95, native x1, bulk x3:

| T | 1ENH | 2LZM | 2RN2 |
|---|---|---|---|
| 0.88 | native melts (Q 0.64 to 0.17, Rg 1.9x native); coils <= 0.11 | native partly holds (0.48); coils 0.14-0.16 | native holds (0.66, nonlocal 0.62); coils 0.05-0.08 |
| 0.95 | all unfolded | all unfolded | native melting (0.26); coils <= 0.05 |

* **No coil forms native tertiary structure at any of the three temperatures.**
* At T 0.80 every de novo run ends in a compact, helix-poor globule: Rg 0.9-1.3 of native for the large proteins and
  1.1-1.7 for the control. T4 lysozyme's globules carry 1.5-5x the crystal's nonlocal, sheet-type H-bonds.
* Native starts keep crystal helix and H-bond content. Their Q drifts by up to about 0.2 over 60,000 tu and mostly
  plateaus.

**Energy by term, quenched globule minus quenched native,** bulk / vectorial, each the mean over the last 10 frames of
every quench (6, 6 and 3 runs), in E_up. The terms sum to the engine total.

| term | 1ENH | 1YOB | 2LZM | 2RN2 |
|---|---|---|---|---|
| H-bond | +34 / +50 | +115 / +118 | +140 / +142 | +160 / +144 |
| rotamer (side-chain free energy) | +23 / +32 | +35 / +39 | +42 / +23 | +24 / +37 |
| side-chain burial | +2 / +3 | +20 / +20 | +13 / +15 | +13 / +15 |
| Rama | -5 / -5 | -7 / -19 | -20 / -27 | -19 / -32 |
| backbone desolvation | -4 / -7 | -17 / -17 | -18 / -19 | -16 / -15 |
| total (bulk / vectorial) | +49 / +73 | +155 / +150 | +179 / +159 | +163 / +149 |

* Most of the gap is backbone H-bonds the globule never forms.
* The globule's side chains recover 0.87 (1ENH), 0.91, 0.90 and 0.93 of the native's side-chain energy (rotamer plus
  burial, bulk), so collapse costs little.
* Rama and backbone desolvation favour the globule, by 24-47 E_up in the large proteins.

**The co-translational hypothesis does not explain these failures.**
* The hypothesis is the user's: folding is co-translational (S. Fried, JHU: about a third of E. coli proteins do not
  refold in vitro), so a thermodynamic force field cannot fold large proteins from a denatured chain.
* Here N-to-C growth equals bulk collapse in every measure (slightly worse on the homeodomain), and all three large
  proteins refold in vitro without a ribosome.
* It may hold for obligately co-translational folders. The growth here has no ribosome tunnel or surface, and its rate
  (200 tu per residue) is not mapped to real time.

**Not shown by these runs:**
* the globules' free energy against the native's (only energies were compared; L2 measures it);
* a size contrast under one protocol: the control does not fold at constant T in 60,000 tu at any of the three
  temperatures, so the size dependence rests on Jumper 2018 and the user's observation;
* generality: four proteins, one force field, constant temperature.

#### 8.3.3 Reading

For these in-vitro refolders, Upside's failure is search.
* RNase HI's native is stable at T 0.88, and its coils do not find it at 0.80 or 0.88.
* Upside ranks the native 150-180 E_up below the globules on average, and 90-110 below the best of them.
* Yet the chain collapses on side-chain burial, which already pays 87-93% of the native's side-chain energy. Inside the
  globule it cannot form native H-bonds, and Rama and backbone desolvation reward the non-H-bonded compact backbone.

Mechanisms, ranked by the evidence (literature in `lit/review.md`, code in `code_audit/audit.md`):

1. **No negative design against compact misfolds.**
   * ConDiv contrasts a native-restrained replica with 12 free replicas started at the native (8,000 tu, T 0.8-1.1)
     and an expanded self-avoiding-walk ensemble.
   * Compact non-native globules never enter the contrast, and their number grows with N (Bryngelson and Wolynes
     1987).
   * AWSEM (T_f/T_g, Davtyan 2012) and OPEP (energy gap, Sterpone 2014) handle this with decoys.
2. **The training range and weighting.**
   * Training stops at 150 residues.
   * Each protein's contrast is summed, not normalised per residue (`ConDiv.py` `run_minibatch`), so 110-150-residue
     proteins dominate.
   * The fixed 12-replica ladder loses acceptance with N: 0.63 / 0.55 / 0.49 across the training bins, 0.40 predicted
     at 200.
   * Airas and Zhang 2025 found that adding larger structures to training is what fixed size transfer.
3. **Backbone desolvation acts as a surface term.**
   * It rewards exposed NH and CO (scale -0.30).
   * The native's exposed fraction falls from 0.27 (50-100 residues) to 0.19 (251-400), while almost every group of an
     unfolded chain is exposed, so its pull toward unfolded grows with N.
   * Here it also favours the globules, by 15-19 E_up.
4. **Weak cooperativity.** Jumper 2018 reports a transition "not fully cooperative"; additive pair terms fail the
   calorimetric two-state test (Chan 2000).

Ruled out, or not size-dependent:
* explicit size terms or neighbour-list capacities (none exist);
* BP convergence (14-28 iterations from 76 to 271 residues);
* the burial window (the same coverage range at every size, residues above it rising from 5.3% to 10%);
* the pivot sampler (it loses efficiency with N but cannot bias);
* the 3.13 defect (4.1).

#### 8.3.4 The force field term by term (2026-10-26)

User 10-26: review every term and every possible design change, not one term.
* Each term is read on 8.3.2's T 0.80 quenched end states. "Globule" means the bulk and vectorial ones, and ranges
  are over the three large proteins.
* Scripts and their `*_T080.txt` outputs are in `scratchpad/large_protein_20261019/analysis/`.

**Every number in this subsection is ff2.1's,** run on the 10-19 engine, before the audit's fixes, from configs
written before findings 3.13's fix.
* L3 repeats them with pre31 on the audited engine (user 10-27), and the candidates are re-ranked on those numbers
  before any is trained.
* pre31 differs from ff2.1 only in its Ramachandran library, so the Ramachandran row and D3 are the most likely to
  move; the engine fixes can move any row.

**What the trap is.**
* The globule is 150-180 E_up above the native, so it wins on entropy if at all. It is stable against the unfolded
  chain, and the chain does not leave it.
* A design change can **widen the native's lead** (needed if L2 finds the globules ahead in free energy), or **make
  non-native compact states less stable relative to the unfolded chain while the native keeps its stability** (needed
  if the native wins but coils do not reach it).
* The trap's depth is the side-chain energy a globule collects without native structure.

**Every term, globule against native.** The term gaps are 8.3.2's; everything else was measured on 10-26.

| term (node) | form | globule minus native | what the end states show |
|---|---|---|---|
| H-bond (`hbond_energy`) | one energy per bond by its residue's Rama class (-1.96, -1.95, -1.77), plus a bias on the per-peptide count; no dependence on burial or on neighbouring bonds | +115 to +160 | the globules form 0.36-0.62 of the native start's helical bonds; 2LZM's form 1.5-5x the crystal's nonlocal, sheet-type bonds |
| side-chain free energy (`rotamer`, with its pair table, rotamer 1-body, `hbond_coverage` and `hbond_coverage_hydrophobe`) | BP over one-bead rotamers; pair splines in r and two angles, to about 7 A | +23 to +42 | with burial, the bulk globules keep 0.90-0.93 of the native's side-chain energy, at 0.54-0.72 of its hydrophobic/polar segregation (CB counts within 8 A) |
| side-chain burial (`sigmoid_coupling_environment`) | per residue, a sigmoid of the type-weighted side-chain count within 9 A; 20 weights shared by every centre type | +13 to +20 | all from hydrophobic residues, whose coverage is 3.4-3.6 against 4.1-4.7; polar residues' burial energy is equal within 3.1 E_up; the hydrophobic share of a hydrophobic residue's coverage is 0.57-0.62 against 0.61-0.70 |
| backbone desolvation (`bb_sigmoid_coupling_environment`) | per NH/CO, -0.30 x sigmoid(side-chain coverage + 2 x pairing - 2) | -15 to -19 | the globules have 0.33-0.48 more unpaired groups per residue, mostly exposed; buried and paired groups are 0.41-0.47 per residue against 0.74-0.80; buried and unpaired 0.17-0.21 against 0.09-0.16 |
| Ramachandran (`rama_map_pot`, `rama_map_pot_ref`, sheet mixing) | per residue, a neighbour-dependent coil-library map at kT_ref, with trained basin offsets (pre31) | -7 to -32 | native-helical residues spend 0.44-0.49 of globule frames in the strand/PPII basin; by type the order follows Chou-Fasman (Spearman +0.64 over 15 types, p 0.01; ILE, VAL 0.62-0.64), but even GLU, ALA and LYS spend 0.34-0.49 |
| backbone sterics, covalent springs | walls between N, CA, C and CB; bond, angle and omega springs | small | not a design question |
| absent: electrostatics beyond the pair table | | | Debye-Huckel between charged CBs beyond 7 A (eps_r 80, Debye length 10 A): native and globule within 1 E_up, inside the globules' own spread of 0.8-2.7 |
| absent: burial beyond 9 A | | | hydrophobic/polar segregation at 14 A: the bulk globules keep 0.56-0.72 of the native's, as at 8 A (0.59-0.72); vectorial ones 0.48-0.55 against 0.54-0.61 |

**Kinetics, from the bulk runs: the chain does not collapse before forming helices.**
* For the first 2,000-5,000 tu it stays at 1.5-2.0x the native Rg with 0.12-0.40 of its helical bonds.
* It then collapses, to 1.1-1.3x by 20,000 tu, with 0.32-0.54.

**What the forms cannot express.**
* Burial and pairing are interchangeable in backbone desolvation: a buried H-bond gains 0.3 E_up over an exposed one,
  and a buried unpaired group pays nothing beyond the lost exposure reward.
* No side-chain energy depends on how dense a contact's surroundings are; the burial term counts side chains, not
  which ones.
* No term couples neighbouring residues' conformations. The maps condition only on the neighbours' identity, so helix
  nucleation and propagation come only from the H-bond geometry.
* No energy depends on temperature except through the kT_ref terms (6.1). The hydrophobic effect's heat capacity,
  which grows with N, is absent.

**Not taken, by measurement:**
* a penalty for buried unpaired NH/CO alone (0.01-0.11 groups per residue);
* burial beyond 9 A (no better at 14 A than at 8 A);
* long-range electrostatics (within 1 E_up beyond 7 A);
* a desolvation barrier in the pair table, meant to slow collapse, which does not outrun helix formation here.

**Not testable on end states, and large changes:**
* richer side-chain pair forms for finer packing, such as a frame on each bead (F4); 7.4's diagnostic decides which
  side chains need them, and a second bead is taken only if it is more accurate and faster (user 10-30);
* a backbone frame-frame orientation term (AlphaFold2's residue frames). The side-chain beads' angular pair term
  already carries residue orientation, and 2LZM's non-native ladders are the only hint.

**Not taken: structure priors.**
* MSA or language-model contacts keep AlphaFold2 accurate on large proteins, but would make Upside a structure
  predictor and bias its pathways.
* Diffusion samplers (Boltz) as Monte Carlo moves have no proposal density for the acceptance test, and import a
  structure prior too.

**Not planned: a co-translational protocol.** It did not help here, and the large test proteins fold in vitro without
one.

#### 8.3.5 Steps

**Baselines (S4).**

1. [ ] **L1. The de novo benchmark.**
   * 8-12 single-domain proteins of 50-250 residues with published in-vitro refolding, over the alpha, beta and
     alpha/beta classes, the four of 8.3.2 included.
   * Scored by nonlocal Q and a size-normalised RMSD (RMSD_100) or TM-score, from coil, with replica exchange; ladders
     as H3's condition 5.
   * The base's run on it is the baseline every later change is scored on.
2. [ ] **L2. Replica exchange on RNase HI and the homeodomain** (f34_03 and ff2.1 on the tear-fixed engine; the
   homeodomain read 12-12, RNase HI 12-20; plan.md Phase 55, `upside3_validation/l2/README.md`).
   * Protocol: from coil and native starts, on a ladder that spans each protein's transition (H3's condition 5).
     * RNase HI: 16 replicas on 0.800-1.050 (the top raised from 1.00: ff2.1's native was only partly unfolded at 0.95
       in 8.3.2, and f34_03 unfolds more slowly), 2 M tu an arm, about 1,800-2,700 SU an arm on midway2.
     * The homeodomain: Phase 53's Peng arms (ladder 0.87-1.00, 3.1 M tu) stand in. The reason recorded against them,
       native-start TM 0.19-0.31 at the bottom rung, was the old engine's. On the tear-fixed engine the native arms
       hold (TM 0.52-0.54) and the de novo arms fold (0.49-0.53) under both force fields, so the ladder spans the
       transition.
   * Force field: the base. It is not chosen; f34_03 is the likely one, and ff2.1 runs beside it as on Phases 53-54.
   * Estimator: MBAR over each arm's ladder gives dG = G_N - G_G at the bottom rung, with a bootstrap over 10 time
     blocks of the second half.
     * Native basin: TM-score at least 0.5. The panel's Q cutoff comes from an all-atom trajectory these proteins
       lack, and the group judges folding by TM.
     * Compact non-native basin: TM under 0.5, Rg within 1.3x native, nonlocal Q (|i-j| > 12) below 0.2.
     * The homeodomain is read at 0.87. A native lead there carries to 0.80 while the globules' mean energy stays
       above the native's, since d ln(P_N/P_G)/d(1/T) = <E>_G - <E>_N.
   * Three branches, each needing both starts on the same side of zero:
     * native favoured: the funnel shape is the target, and D2 goes first;
     * globules favoured: the energy ranking must change, and D1 goes first;
     * unresolved: sampling is extended, and no design change is chosen on it.
   * Ubiquitin under pre30 was the small-protein case of the same search failure (de novo never below 4.4 A in 7.2 M
     tu, while the native start refolds), on the old engine.
   * **The homeodomain, read 14:05 12-12: native favoured under both force fields** (`l2/l2_homeodomain.txt`; dG at
     T 0.87 in E_up, second half, 95% block interval):

     | force field | native start | coil start | <E>_G - <E>_N (native / coil start) |
     |---|---|---|---|
     | ff2.1 | -4.03 [-4.34, -3.80] | -3.87 [-4.31, -3.44] | +10.1 / +14.7 |
     | f34_03 | -4.21 [-4.41, -4.04] | -2.27 [-2.58, -2.04] | +12.8 / -1.3 |

     * Both coil arms fold within their first tenth (bottom-rung native fraction 0.31-0.40 in the first block, then
       0.56-0.78). Health: every frame finite, KE/1.5kT 1.000-1.015.
     * Under ff2.1 the two starts agree and the misfolds sit 10-15 E_up above the native, so the lead carries to 0.80.
     * Under f34_03 the starts disagree. From its first tenth on, the coil arm holds 0.56-0.63 native and 0.02-0.07
       compact misfold (TM 0.32-0.39, native Rg, no native nonlocal contact), which the native arm never visits
       (0.00-0.01). Those misfolds reach the native's energy (minimum -172 against -174; reweighted mean 1.3 below).
       So the carry to 0.80 is not shown for that arm; extrapolating with a constant gap gives about -2.0 there.
     * Reading: for the homeodomain the 8.3.2 failure was search at constant T, and replica exchange resolves it. That
       f34_03 reaches low-energy misfolds that ff2.1 does not is one protein's post hoc observation (8.6, L4) and
       decides nothing. A 0.80 arm is the user's call.
   * **RNase HI, read 04:00 12-20: unresolved under both force fields** (`l2/l2_2RN2.txt`, exchange
     `l2/l2_2RN2_swaps.txt`; dG at T 0.80 in E_up, second half, 95% block interval):

     | force field | native start | coil start | <E>_G (coil start) - <E>_N (native start) |
     |---|---|---|---|
     | ff2.1 | -4.28 [-10.05, -3.62] | > 6.12, native basin unvisited | +11.5 |
     | f34_03 | -19.98 [-25.30, -19.08] | > 6.12, native basin unvisited | +18.0 |

     * The coil arms never fold: TM at most 0.31 (ff2.1) and 0.32 (f34_03) at any rung. At 0.80 they sit wholly in
       compact globules (P_G 0.999-1.000; bottom-rung Rg, ff2.1 then f34_03, 16.0 and 14.3 A against the native's
       15.1, nonlocal Q 0.03 and 0.05). Their bound is one frame's weight, a statement about sampling, not about the
       globules' stability.
     * The native arms hold (ff2.1 then f34_03: bottom-rung TM median 0.56 and 0.55, raw native fraction 0.97 and
       0.86) and visit globules only on the hot rungs: under f34_03 none below T 0.908 and most at 0.974-1.005; under
       ff2.1 most at 0.856-0.908, 12 frames at the bottom rung. Those are melt-region globules (f34_03's native-arm
       <E>_G -251 against the coil arm's -412.5), so the native-start dG weighs the native against a basin the coil
       arms' cold globules are not part of. As in the homeodomain's f34_03 arms, each start samples a basin the other
       never visits.
     * Exchange: each arm's weakest pair sits just above its native arm's melt (ff2.1 0.10-0.13 at T 0.89-0.93,
       f34_03 0.25-0.29 at 0.990-1.005; others 0.27-0.76). Walkers made 1-9 round trips bottom to top and back an arm
       in 2 M tu. The coil arms made 6 and 9: their walkers melt and return cold into globules. Every frame finite,
       KE/1.5kT 1.000-1.012.
     * Reading: by the branches, sampling is extended and no design change is chosen on RNase HI. The globules' mean
       energy at 0.80 lies above the native's under both force fields, so the energy ranking holds on average; whether
       the globules' entropy outweighs it at 0.80 is what these arms cannot say. How to extend (longer arms, more
       coil walkers, another sampler) is the user's call.
3. [ ] **L3. Repeat 8.3.2 and 8.3.4 with pre31,** once its validation is in (plan.md Phase 30 item 4; user 10-27).
   * The same four proteins and protocol (`sim/landscape.py`: native x3, bulk x6, vectorial x6 at T 0.80, 60,000 tu,
     then quench), on the audited engine with configs from the current writer.
   * The 8.3.2 energy-by-term table first, then the six 8.3.4 scripts. The two that read the engine run with the
     current `py/upside_engine.py` in place of `eng_1019`.
   * Each 8.3.4 row is read against ff2.1's. A design candidate keeps its place in the order only if its target still
     holds.
   * If the base is not pre31, the same is read on the base.

**Changes (S5).** Each is trained as the only change, scored on L1 and on the native panels (44-domain, mdCATH), and
accepted by 2.2's rule. L4 and L5 combine with any change of L6.

4. [ ] **L4. Compact misfolds as negative examples, through a replay buffer.**
   * **Mechanism.** Each training protein keeps a buffer of its own states: globules collapsed from coil under the
     current force field (the bulk protocol at T 0.80, then quench), and its free replicas' end states from earlier
     visits. Some of the 12 free replicas start from the buffer instead of the native, and the buffer refreshes from
     their end states, so decoys are made once, not every epoch.
   * **Basis.** This keeps ConDiv's objective and reduces the short-run bias Jumper 2018 names (free replicas started
     at the native explore only its well). It is the standard remedy in energy-based model training: persistent CD,
     Tieleman 2008; replay buffer, Du and Mordatch 2019; Nijkamp et al. 2020.
   * **De novo.** L4 is how de novo folding enters training. A visit cannot fold a chain from coil (no training visit
     of the crop pilot refolds within 8,000 tu, plan.md Phase 47 item 2), but its free phase can hold the states a coil
     reaches, which findings 10.60 requires the force field to rank below the native and the native-started visit
     never samples. ff32_pcd57's persistent chains (plan.md Phase 38 item 12) were not this test: they started at the
     native and moved only from 2.41 to 2.74 A median CA-RMSD, while the backbone burial scale fell in 16 steps as far
     as it had in 76 without them; read that scale every epoch here too. Decoys come only from the training proteins'
     own collapses, never from validation runs (Peng's 16, the de novo mdCATH 30), which stay held out.
   * **Knob.** The share of buffer starts, set on held-out proteins.
   * **Alternative form.** An explicit native-against-decoy gap term next to the SARW term (11, item 8). Its standard
     form is the energy-landscape criterion: the native's gap below the decoys over their energy spread, delta E /
     Delta E, which sets T_f / T_g (Goldstein, Luthey-Schulten and Wolynes 1992, PNAS 89:4918), as the contact
     parameters of Papoian et al. 2004 were optimised.
   * **Targets.** The native-globule gap per residue; the globule's side-chain energy fraction (0.87-0.93); Rama plus
     desolvation favouring globules (24-47 E_up).
   * **Hypothesis, not tested.** findings 1.37's loss (training buys nothing on its own proteins while held-out folding
     falls) may come from the same bias, since a native-started 8,000 tu run carries little folding information. So
     L4 is also the leading candidate for the trainer's loss (7.3).
5. [ ] **L5. Train past 150 residues, on crops in a frozen native context** (design 11-29; its measurements and
   sources in findings 1.51). This is the physical form of AlphaFold2's 256-residue crops: the ladder, the
   reweighting and the run length stay those of a small protein, whatever the chain's length.
   * **Data.** The expanded set's 2,427 large training proteins of 151-500 residues (`training/sets/expanded/`). 1,330
     are single domains, so cutting at domain boundaries does not bring them under 150. Large val and test proteins
     are tested whole.
   * **The crop.** One contiguous window of M moving residues per protein (M 100, from L5a), at a seeded
     random position, so that across the set every kind of residue environment is cropped. It stays fixed for the
     run, so the persistent free replicas continue the same crop. Every other residue's N, CA and C are frozen at the
     native through `/input/fix_rigid/atom_indices`; their side chains are still solved by BP. The whole protein is
     kept: up to about 260 residues, 94-100% of it lies within 15 A of the crop, so trimming to a shell saves nothing.
   * **Why it is sound.** CD that resamples a block given the rest is maximum composite likelihood (Asuncion et al.
     2010). It is consistent when the model is right, and a frozen native context is an exact conditional of the
     model. A crop never sees a rearrangement of the whole chain, and pseudo-likelihood overweights local dependence.
     So the 1,719 small proteins trained whole stay in every epoch, and compact misfolds come from L4.
   * **The visit.** NSE only:
     * the native-restrained replica walls the native C-alpha contacts that touch the crop;
     * the 12 free replicas run on the same ladder;
     * there is no SARW and no DSE (13 systems), so the depths take their DSE from the small proteins;
     * MD only, with re-centering off. The engine refuses both with fixed atoms (`main.cpp:1153, 1180`), and pivots
       are accepted under 0.6% in the replicas the NSE reads;
     * RMSD, Rg, basin populations and the depths' native-site counts are taken over the crop's residues.

     The contrast is summed as for a whole protein, each moving residue counting once (the composite likelihood's
     weighting). The crop bounds an example's weight, so no per-residue normalisation is added.
   * **L5a, the pilot,** run 11-30 on midway2 broadwl (the Mac was busy), on the large natives already on disk
     (`code_audit/natives/`, 151-394 residues), before any trainer code:
     1. a writer for `/input/fix_rigid/atom_indices`; frozen atoms bitwise unchanged over a run;
     2. crops of 80 and 100 residues in about six proteins of 160-400, as the 13-system crop visit of 8,000 tu:
        - the crop's CA-RMSD drift;
        - swap acceptance;
        - replica round trips between the coldest and hottest rungs (Huang et al. 2007: acceptance can be high while
          replicas stay segregated);
        - whether the hot rungs melt the crop without pivots;
     3. the crop contrast's size and noise per moving residue, against the small proteins' in ff3x_u3p's divergence
        files.

     It was to pass if replicas cross between the crop's folded and melted states within 8,000 tu and the contrast
     per residue carries a signal-to-noise like the small proteins'. Result (findings 1.51): the frozen context held
     exactly; the contrast's SNR (median 4.2 and 3.7 at 80 and 100 residues) and its norm per residue match or exceed
     the small proteins' (3.0); no visit refolds within 8,000 tu, the 456 proteins' included, so the crossing test
     separates nothing, and crop ladders make more round trips than whole ones. M is 100: the same total signal and
     cost per visit as 80, over more of each protein.
   * **Trainer code, after L5a.**
     * In the set: a crop (start, end) per large protein.
     * In `ConDiv.py`: the frozen indices in every config, the wall over the crop's contacts, no SARW for crops, MD
       only, analysis over the crop.
     * In `rama_basin.py`: native sites over the crop's residues.
     * In the build: size-sorted minibatches dealt AlphaFold:PDB 3:1, and `MB_PER_EPOCH` and `--ntasks` for the set.
   * **Cost.** An epoch of the expanded set, 4,146 proteins in 73 steps of 57 on ff3x_u3p's 798 cores, takes about
     71 h and 56,500 SU with size-sorted minibatches (findings 1.51); random minibatches would take 200 h, since
     nearly every step would wait on a protein near 500 residues. A crop costs a whole-protein evaluation (1.07 times
     one over the pilot's 12 crops), so the crops are 83% of it. The relaxation visit is one more pass. With 260,115
     SU on 11-30, a run of ff3x_u3p's 10 epochs (about 620,000 SU) does not fit on the CPU; GPU visits (plan.md Phase
     48) would cost about a third. The number of epochs, or a subset per epoch, is set by the budget, and that is the
     user's call.
6. [ ] **L6. Force-field design changes D1-D4,** in the order below. Each is a spline table or the parameters of one,
   with exact parameter derivatives through the audit harness before any training (2.2).
   1. **D1. Backbone polar groups: one table of burial and pairing.**
      * **Form.** A 2D spline E(side-chain coverage, pairing) per NH/CO replaces backbone desolvation's sigmoid of a
        sum. It gives the H-bond a dependence on burial and sets the four corners (exposed or buried, paired or
        unpaired) separately.
      * **Physics.** Backbone H-bonds in nonpolar surroundings are worth more than exposed ones (amide-to-ester
        mutations: Deechongkit et al. 2004, Nature 430:101; Gao et al. 2009, Nat Struct Mol Biol 16:684).
      * **Target.** Buried paired groups, 0.74-0.80 per residue in the native against 0.41-0.47, the largest
        structural contrast measured. The buried-unpaired corner alone differs by at most 0.11 per residue (0.01-0.02
        in 1YOB).
      * **Reach.** The same table answers 8.3.3's third mechanism and is the soluble side of the hybrid's TM1 opening
        (findings 4.7).
      * **Risk.** It mainly widens the native's lead, but it also rewards the globules' non-native ladders, so it is
        judged on 2LZM.
      * **Training.** It replaces a trained table, so it co-trains (7.3).
   2. **D2. Contacts that depend on their surroundings.** This is the force-field form of AlphaFold2's triangle
      updates (a pair's energy depends on the third bodies around it), established as AWSEM's density-switched
      contacts (Papoian et al. 2004, PNAS 101:3352; Davtyan et al. 2012).
      * **Form.** Each side-chain pair energy is scaled by a spline of the two residues' `environment_coverage_sc`.
        That coverage uses the rotamer prior, not the BP solution (`code_audit/audit.md` 1a), so it is fixed before
        BP runs and adds no circular dependence.
      * **Target.** The 0.90-0.93 side-chain energy at 0.54-0.72 segregation: the globules' hydrophobic contacts sit
        at coverage 3.4-3.6 against 4.1-4.7.
      * **Effect.** It makes the trap shallower, because a contact made at core density counts more than one made in
        a loose globule.
   3. **D2b. Who covers a residue.**
      * The burial node already reads 400 weights (`number_independent_weights` 400). ff2.1 trains 20 shared ones, and
        untying them by centre class needs no engine change.
      * Backbone desolvation keeps its own 20 weights, since its writer refuses unequal rows.
      * Target, modest: the hydrophobic share of 0.57-0.62 against 0.61-0.70.
   4. **D3. Secondary-structure balance in compact states.** The order by type is right, but the offset toward
      strand/PPII is not.
      * **Form.** Per-type alpha/beta energies through `hbond.h5`'s residue-class offsets, which the engine already
        reads (up.md 2.2) and no file uses. They depend only on the residue's type and its current phi/psi, as the
        Rama map does. A nearest-neighbour term on consecutive residues' helix scores (Lifson-Roig-like nucleation and
        propagation) is not taken: it rewards whatever helix is forming (findings 10.60; 8.6).
      * **Prerequisite step, D3a:** a reference for the right offset, taken before training. Either the helicity of
        these proteins' isolated helix peptides, all-atom compact states (mdCATH high-temperature frames), or the
        temperature calibration's dG per design against experiment, by class (8.6, N1).
   5. **D4. Temperature-dependent burial.**
      * **Form.** A heat-capacity coefficient per type on the burial and pair energies.
      * **Reach.** It bears on the size dependence of T_m and on replica ladders (`lit/review.md` 1), less on the trap
        at fixed T.
      * **Timing.** It belongs with the temperature calibration (section 6). There is no measurement yet, so by 2.2
        rule 1 it stays a candidate until one is made.

**Order.**
* First, L3 re-measures 8.3.4 with pre31. The rules below apply to its numbers, not to ff2.1's.
* By L2's branch:
  * globules ahead in free energy: D1 first (the largest contrast), then D2b;
  * native wins but coils do not reach it: D2 first (the trap's depth), then D3;
  * unresolved: no design change is chosen until L2 resolves.
* Either way, D4 goes with the temperature calibration.
* The changes are made one at a time, each against the control, and scored as above. Every training so far has lost
  0.13-0.23 folded fraction on leaving ff2.1 (findings 1.37); 7.3 sets what a co-training change needs first.

### 8.4 Disordered regions

User 10-28: "for upside3, investigate the possibility of enhancing intrinsic disordered region simulation accuracy";
then "record everything in upside3.md. We will implement this later." IDRs are third in the user's order. Literature:
`lit/review.md` (section 12), with the basis of every claim marked.

#### 8.4.1 What a disordered chain gets from the model

* **Training never sees one.**
  * The 456 proteins are folded. NSE contrasts native-started free replicas with the restrained native.
  * DSE (lambda 0.3) contrasts a near-Tm replica's unfolded frames (Rg above 0.67 Rg_coldest + 0.33 Rg_hottest) with a
    SARW replica at the ladder's hottest temperature. The SARW is Upside with the H-bond, burial, H-bond coverage and
    side-chain pair energies scaled to 0 (`training/ConDiv.py` `zero_for_sarw`).
  * The SARW's only excluded volume is the backbone's, and its only sequence dependence is the Ramachandran maps.
  * Peng 2022 calls the DSE a regularizer giving "the minimum interaction energy that can still generate both a stable
    NSE and a disordered DSE".
* **The SARW is the high-denaturant end.**
  * PNt is 51.3 A in water and 62.0 A in 4 M Gdn, which equals 1.9 A x 334^0.6 (Riback 2017).
  * FhuA's plug and reduced RNase A sit 12% and 7% below their 2 M Gdn sizes.
  * The DSE acts only on near-Tm frames, so how far it shapes a disordered chain at 298 K is measured in B0, not
    assumed.
* **Electrostatics are implicit in the trained terms** (user 10-28).
  * There is no explicit electrostatic term and no ionic-strength input. Charge effects are carried by the trained
    terms, among them the side-chain pair table to about 7 A.
  * No explicit electrostatic term is added (user 10-28): it would count the trained terms' electrostatics twice. So
    salt dependence is outside the model, and a charge-dependent error is fixed through the trained terms and the
    objective.
* **Local structure** comes from the NDRD coil-library maps (loop segments of folded proteins; per-map depths trained
  in pre31) and the H-bond energies, both fitted on folded proteins.

#### 8.4.2 Prior work with Upside

No paper compares Upside with an IDP's SAXS or NMR data in water.
* **Jumper 2018:** thermally unfolded training proteins against 1.9 A N^0.6, 15% smaller at the heat-capacity peak
  and 10% larger at high temperature.
* **Riback 2019:** the folding model by REMD at 280-320 K on PNt and five other unfolded proteins gives nu 0.4-0.6 with
  temperature, and Rg proportional to Ree. PNt's measured Rg is not compared.
* **Jeon et al. 2026** (PNAS 123:e2518125123): Upside2 REMD frames pooled over T 0.7-1.1 were the best single library
  for chemical-shift reweighting of 413 BMRB IDRs, and carried transient helices that CALVADOS2's lacked. Pooled over
  temperatures, this shows that Upside reaches the conformations, not that its weights at 298 K are right.

#### 8.4.3 What made other models right for IDPs (`lit/review.md` section 2)

1. **The protein-solvent balance,** the first-order error in all-atom, Martini and residue-level models alike, and
   almost always over-compaction.
   * In the a99SB-disp benchmark, force fields changed on the water side had mean IDP Rg errors of 9-13%, against
     22-36% for the rest and 6% for a99SB-disp.
   * a03ws scales protein-water LJ by 1.10, and Martini 3 scales protein-water by 1.10.
   * In Upside this balance sits in the burial, backbone desolvation and side-chain pair attraction.
2. **Local backbone statistics, which couple to collapse.**
   * Martini3-IDP cut its Rg error from 1.06 to 0.39 nm through bonded terms alone.
   * In a99SB-disp and ff19SB, helicity and compaction compensate each other.
   * C36m removed spurious alpha_L.
3. **Residue specificity,** such as Arg against Lys and Tyr against Phe (HPS-Urry, Mpipi, CALVADOS's per-residue
   lambda).
4. **Debye-Huckel at the experiment's ionic strength,** in every residue-level model with good Rg. This is not open
   to Upside (8.4.1).

How folded proteins were protected:
* Residue-level models hold folded domains by restraints or rigid bodies. That is not open to Upside, which folds de
  novo with one energy.
* a99SB-disp's water change melted helices and folded proteins until the backbone carbonyl-amide LJ and the torsions
  were refit.
* SOP-IDP needs folded-protein energy scales 1.7-4.6 times its IDP ones.

So an IDR change is trained in the same objective as the native terms, and judged on the native panels as well.

Fitting to ensemble data has two precedents:
* **FB-HPS** (Dannenhoffer-Lafage and Best 2021) fitted 20 lambda by gradient descent on d<Rg>/dlambda =
  -(<Rg dU/dlambda> - <Rg><dU/dlambda>)/kT, with an L2 prior toward its start. That is I1's estimator.
* **CALVADOS** fits by Bayesian reweighting. It reuses frames while their effective fraction stays above 60%, under a
  prior over 70 hydrophobicity scales.

#### 8.4.4 B0, the baseline

Mac, `scratchpad/idp_20261028/`, launched 10-28 11:56.

* **Panel** (`panel.fasta`; table, sources and flags in `lit/review.md` 3.1-3.2): 16 SAXS entries of 24-441 residues,
  14 distinct sequences and conditions. They span net charge -43 to +15, kappa 0.08-0.78, proline 0-15% and aromatics
  0-15%:
  * Hst5, ACTR, Ash1;
  * p27 Cv14 and Cv78: same composition, 29.4 and 22.1 A;
  * PTMA;
  * A1-LCD* at 50 and 500 mM;
  * A1-LCD WT-NLS, -12F+12Y, WT+NLS and +7K+12D;
  * alpha-synuclein, CoRNID, PNt and tau 2N4R.

  Seven constructs are CALVADOS 2's curation, not checked against their primary papers.
* **Runs.**
  * Constant T = T_K / 350.588, the FF2 mapping (6.3), from a random-dihedral chain.
  * Pivot MC every 5 tu, dt 0.009, 30,000 tu per seed, t < 5,000 dropped.
  * Batch A is ff2.1 x 6 seeds and the SARW x 3; batch B is pre31 x 6.
  * The two A1-LCD* entries share one set of runs.
* **Readout.**
  * `results.txt`: CA sqrt(<Rg^2>), the quantity a Guinier or MFF fit estimates, with the seed SE and both halves; nu
    from R(|i-j|) for |i-j| > 5; per-residue helicity (inside four or more consecutive alpha residues) and PPII.
  * `stat_ineff.txt`: the Rg autocorrelation time and n_eff.
  * CA Rg sits a few percent below an all-atom Rg, unmeasured here.
* **Pilot** (alpha-synuclein, 35.5 +- 1.0 A measured):
  * ff2.1: 35.6 and 31.0 A in two seeds, tau 340-1,300 tu, 2,500 tu block means 24-40 A.
  * SARW: 40.1 A, tau 110 tu.
* **Reading rules, fixed before the data.**
  * **Summary set.** The summary statistics use the 14 entries other than A1-LCD*. A1-LCD* is out of scope for salt
    and reported apart.
  * **Global offset:** the geometric-mean ratio Rg/Rg_exp, with a bootstrap over entries. It is called an offset if
    its 95% interval excludes 1.
  * **Sequence dependence beyond length:** Pearson r of log(Rg/N^0.6), model against experiment, and the rms log
    error after the offset is removed.
  * **Pairs,** against the measured ratios:
    * Cv78/Cv14: 0.753.
    * +7K+12D / WT+NLS: 1.131.
    * -12F+12Y / WT-NLS: 0.943.
    * WT+NLS / WT-NLS: 0.936.

    A pair is reproduced if its ratio lies on the measured side of 1 and within 2 combined SE.
  * **SARW:** its ratio places each force field between the training's DSE target and experiment.
  * **ACTR helicity:** read per region against the NMR helices. A number is compared only once the wild type's
    helicity is taken from Iesmantavicius 2014 Fig. 1.
  * **Convergence** follows findings 10.37 (2.3).
* **Routing.**
  * An offset with good sequence dependence points to the protein-solvent balance: I1, and I2 if the error leans
    toward the SARW.
  * Wrong pairs or a poor r point to residue specificity in the trained terms: I1 with variants in its training set.
  * Wrong helicity points to I3.

**B0 result: ff2.1, pre31 and the SARW** (batch A finished 10-28 16:10, batch B 19:37; `read_b0.py` applies the rules
above, output `read_b0.txt`).
* **Mechanism.** Under both force fields some disordered chains spend long stretches as collapsed globules, with Rg
  within 1.3 times 2.2 A N^0.38. Fraction of frames, ff2.1 / pre31:
  * ACTR, at 278 K: 77% / 68%.
  * The A1-LCD variants: 32-61% / 35-50%, except +7K+12D at 5% / 6%.
  * PNt: 16% / 23%. CoRNID: 2% / 18%. Alpha-synuclein: 8% / 5%.
  * p27, PTMA, Ash1 and tau: at most 1%.

  The switch between globule and coil is slow. For these entries the Rg autocorrelation time is 730-2,250 tu, against
  50-180 tu for the SARW. So their seeds disagree: under ff2.1, PNt seeds span 23.9-51.6 A and alpha-synuclein seeds
  20.0-33.7 A.
* **Offset.**
  * ff2.1: 0.886, 95% bootstrap 0.79-0.99.
  * pre31: 0.850, bootstrap 0.77-0.95.
  * SARW: 1.20, bootstrap 1.11-1.30.

  Both force fields have an offset by the rule, a compaction of 11-15%.
* **Sequence dependence beyond length.**
  * ff2.1: r 0.46, rms log error 0.21 after the offset.
  * pre31: r 0.49, rms log error 0.20.
  * SARW: r 0.34, rms log error 0.16.

  The misses whose seeds agree go opposite ways:
  * ACTR: 14.1 A (ff2.1) and 14.5 A (pre31) against 26.3 A.
  * p27 Cv78: 32.0 A and 30.9 A against 22.1 A.
* **pre31 against ff2.1.** Entry by entry, pre31's seed range overlaps ff2.1's, with two exceptions:
  * CoRNID: 31.3 A (seeds 25.0-40.0) against ff2.1's 47.7 A (43.6-50.2) and 47.0 A measured.
  * Hst5: 12.3 A against 13.0 A, measured 13.8 A.

  Apart from these two, pre31's trained map depths leave disordered-chain dimensions where ff2.1 had them.
* **Pairs.**
  * Cv78/Cv14: 1.056 +- 0.023 (ff2.1) and 1.076 +- 0.045 (pre31) against 0.753. Both are on the wrong side of 1: the
    charge-segregated variant stays as expanded as the mixed one.
  * The A1-LCD pairs carry model SE of 0.07-0.12 against measured differences of 6-13%, so this sampling cannot
    resolve them.
    * -12F+12Y/WT-NLS falls within 2 SE under both force fields.
    * WT+NLS/WT-NLS is on the wrong side under ff2.1 (1.081 +- 0.094) and within 2 SE under pre31 (0.900 +- 0.088).
    * +7K+12D/WT+NLS is within 2 SE under ff2.1 (1.284 +- 0.120) and 2.2 SE high under pre31 (1.368 +- 0.107).
  * The SARW reproduces no pair, which is expected from a model without side-chain pair energies.
* **SARW placement.**
  * For A1-LCD, PNt, alpha-synuclein and tau, both force fields sit below experiment and the SARW above it.
  * For Cv78, both sit between them, and Cv14 is near experiment in both.
  * Where the SARW matches experiment (Hst5, ACTR, Ash1, PTMA), both are smaller.

  So the force-field error does not lean toward the SARW.
* **ACTR helix 1** (1044-1054 in Iesmantavicius 2014's text numbering; their Fig. 1 labels the same residues one
  higher). The wild type's secondary structure propensity, read from their Fig. 1b, is 0.39 at 278 K.
  * ff2.1: 0.33 +- 0.10, with seeds 0.00-0.73.
  * pre31: 0.25 +- 0.08, with seeds 0.00-0.50.
  * SARW: 0.05.

  Each collapsed chain holds its own helix content, so helix 1 is unresolved under both force fields. Batch A's
  reading of "close to measured" came from the seed mean alone and is withdrawn. The other ACTR helices are not
  compared.
* **Convergence.** Unresolved by the rule (seed range above the miss): 11 of 16 ff2.1 entries (n_eff 53-580) and 10 of
  16 pre31 entries (n_eff 39-413). Every SARW entry is resolved except ACTR and Ash1, which sit on experiment.
* **Routing.** Both force fields make the same sequence-dependent error: ACTR and the A1-LCD variants collapse, and the
  charge-segregated Cv78 does not compact. By the rules this points to residue specificity in the trained terms, that
  is, I1 with variants such as A1-LCD and p27 in its training set. I2 is not indicated. I3 is undecided, since helix 1
  is unresolved.
* **Open.**
  * ACTR is the only entry at 278 K (T 0.793), so its collapse may come from the temperature mapping rather than the
    sequence (B1).
  * The A1-LCD pairs, ACTR's helicity and the unresolved entries need longer sampling or REMD before they can be read
    (B2).
  * ACTR's 26.3 A is CALVADOS 2's value. The local copy of Kjaergaard 2010 holds only the abstract, so its SAXS source
    is unchecked (`lit/review.md` 3.2).

#### 8.4.5 Candidates

I1 and I2 change what training fits; I3 changes the local backbone terms, sharing D3's forms. Each follows 2.2's rules.

* **I1. An IDR size term in ConDiv's contrast.**
  * The loss is sum_k (<Rg>_k - Rg_exp,k)^2 / sigma_k^2, with gradient d<Rg>/da = -(<Rg dV/da> - <Rg><dV/da>) / T,
    from the per-frame dV/da that `compute_divergence` already returns.
  * Each training IDP needs its own sampling, since its Rg decorrelates over 10^2-10^3 tu and one step's 8,000 tu is
    too short. The sampling is reused by reweighting while the effective fraction holds (CALVADOS's 60%), and rerun
    when it falls.
  * An L2 prior holds the parameters toward the start (FB-HPS).
  * The training IDPs span composition, patterning and length, since FB-HPS found that a missing class biases the fit,
    and they are kept apart from B0's test entries.
  * The native terms stay in the same contrast.
  * Intrachain distances (PRE) can be added to the loss later.
* **I2. The DSE target.**
  * The SARW pulls near-Tm unfolded frames toward high-denaturant dimensions. It is also the Sosnick lab's picture of
    an expanded denatured state with minimal residual structure, and it serves HDX (Peng 2022).
  * B0 decides whether it is a suspect. If ff2.1 sits at SAXS in water, the SARW is not hurting disordered chains. If
    disordered chains come out expanded toward the SARW, the target is weighed against I1.
  * A target from measurements in water is the alternative. The DSE is an ensemble contrast and SAXS gives one number
    per protein, so that form is still to be designed.
  * B0's answer: neither case holds. Both force fields sit on the compact side of experiment, away from the SARW, so
    the SARW target is not what puts disordered chains off.
* **I3. Local backbone balance.**
  * Helicity of IDRs comes from the map depths, which pre31 trains, and from the H-bond energies. Its design is shared
    with D3 (8.3.5).
  * B0's answer: pre31's map depths leave dimensions where ff2.1 had them, except CoRNID and Hst5. ACTR helix 1 is
    unresolved, because the seeds of the collapsed chain range 0.00-0.73.
  * Targets: ACTR's helix-1 series, eight mutants at 23-69% helicity and the wild type at 0.39, at 278 K (5 C)
    (Iesmantavicius 2014). Reading it needs ACTR expanded and sampled first (B1, B2).
  * Also: per-residue helix and strand populations from BMRB chemical shifts, reweighted as in Jeon 2026.
* **Not taken:** an explicit electrostatic term (user 10-28, double counting); restraints on folded parts.

#### 8.4.6 Steps

Recorded 10-28; the user will take them up in a later session.

- [x] B0: the baseline above, read and recorded (10-28 11:56-19:37, MacBook Pro).
- [ ] B1. ACTR's temperature (Mac, about 30 min including the re-analysis). Run ACTR at 298 K under ff2.1 and pre31
  with 6 seeds each, and read it against the 278 K runs.
  * If ACTR opens at 298 K, the collapse comes from the T_K / 350.588 mapping, which reaches every IDP measured below
    298 K.
  * If it stays collapsed, the cause is the sequence.

  The test compares the model with itself, so it needs no measured Rg at 298 K. The new entry is kept out of
  `read_b0.py`'s summary set.
- [ ] B2. Sampling, before I1, whose targets need the same sampling. The seed spread falls as the square root of run
  length, so 4x longer runs (120,000 tu) halve it.
  * Running the whole panel that long takes about 13 h per force field on the Mac. PNt would still be marginal, with a
    seed range of 23-28 A against a 12-14 A miss.
  * REMD on midway2 is the alternative for the long chains.
  * The choice is the user's (11, item 10).
- [ ] B0 on the base (S4), once it is chosen.
- [ ] I1-I3: designs and the training IDP set, after B0 and in the user's order (after HDX and large proteins). B0
  points to I1.

How to rerun or extend B0 is in section 12.

### 8.5 Other candidates

* **Parameters held frozen today:** H-bond entries 4-11, and backbone desolvation's centre and sharpness.
  * They have exact derivatives since A29-A30 and are held frozen by the trainer (`hbr` at learning rate 0; `bbenvc`,
    `bbenvs`), so training them needs no new term.
  * No measured defect is assigned to them yet (2.2 rule 1).
* **The glycine context term** (`architecture.md`; proposed, not approved, not started).
  * Glycine's antisymmetric map part would depend on the neighbours' phi/psi.
  * Its trigger has not fired: TM4's helical glycines still flipping, or natively left-handed glycines losing
    alpha_L, under every round-4 candidate. pre30 holds TM4.
  * `architecture.md` predates Upside 3 (10-07; it still requires master parity).
* **The side-chain model's own parameters,** which follow the choice of 7.1, and the bottom-up pair tables of 7.4.
* **The implicit membrane model** is retrained in plan.md Phase 56 (12-16) as Peng's channel model with his trainer,
  on f34_03 (user: "no new design, just make it work on ff3"), with the channel score's missing derivative fixed
  (4.5, item 15: a smooth score, and the switch at +-half_thickness spread over +-2 A). The end slopes of `cb_energy`
  and `hb_energy`, which A173 left to a retraining, are Peng's and stay. A lateral-pressure term is still open, if one is wanted after
  A105 deleted `membranelateral_potential` (a force with no energy): it would be a new energy, the integral of
  P(z) A(z) dz over the protein's cross-section (plan.md Phase 24 item 5.1).

### 8.6 Secondary-structure balance and de novo folding

The full validation of ff3.0 (`f34_03`; plan.md Phase 53) found a lean toward helix that the checkpoint tests do not see.
Every change here obeys findings 10.60: an energy may depend only on the sequence and the instantaneous conformation,
and it must favour the native over the states a chain meets on its way from coil. So each is judged on a de novo test
as well as the native panels.

**N1. What was measured (S4).**
* **Retraining leans toward helix.** On Peng's native arms (62 of 64 scored 12-12, interim, ubiquitin de novo
  pending), f34_03's change against ff2.1 in the fraction of frames at TM > 0.5 follows each native's strand fraction
  (DSSP of `ff3_benchmark/pdb`, NuG2 given protein G's): Spearman -0.55, p 0.03. Strand-containing proteins lose
  (protein L 1.00 to 0.67, protein G 0.90 to 0.60, NuG2 0.98 to 0.76, gpW 0.48 to 0.11, WW domain 0.15 to 0.04) and
  helical ones gain (BBL 0.25 to 0.71, lambda 0.06 to 0.17). Post hoc, one run per arm. The same lean was measured in
  pre32, pre3x (`ff3x_u3r`) and pre33 (`ff3x_u3p`) (findings 1.44, 1.48, 1.49). Its measured causes (1.47, 1.48): the NSE strengthens
  E_alpha; the DSE weakens E_beta against an H-bond-free SARW; the sheet mixing rose 139% on the NSE alone; and
  sheet-poor training proteins outvote sheet-rich ones about 4 to 1.
* **The checkpoint tests cannot see it.** Test 1 and mdCATH contain no small beta proteins, and test 1 does not
  predict Peng's native arms (Spearman -0.40, findings 1.43). The checkpoint rule has no de novo test, so f34_03 was
  chosen without one.
* **De novo folding fails at 57-100 residues too,** under both force fields: on the de novo mdCATH domains 22 of 30
  stay under mean TM 0.3 in each (plan.md Phase 53 item 5). In Peng's arms cspA, protein L and (under ff2.1) protein G
  hold the native from a native start but never reach it from coil; NTL9 and lambda are unstable even from the native.
  f34_03's de novo arms gain on alpha3d (+0.28 TM), top7 (+0.19) and BBL (+0.10) and lose on gpW (-0.11) and the WW
  domain (-0.06), interim mean +0.038 over 15.
* **Read at DONE:** the class split on all 64 arms; the temperature calibration's dG(298 K) per design against
  experiment, by class (HHH against EHEE, HEEH and EEHEE, plan.md Phase 54), which says whether f34_03's helical
  designs are too stable relative to its beta designs.

**Changes (S5).**
* **N2. A class-balanced contrast.** Each training protein's contribution is weighted by the inverse frequency of its
  structural class, or beta-rich proteins are added from the expanded set (plan.md Phase 45). The energy function is
  unchanged; only the values training settles on move. Target: N1's class split at zero with no loss on helical
  proteins.
* **N3. Measured stabilities as a target.** dDeltaG/dtheta = <dE/dtheta>_native - <dE/dtheta>_non-native, from
  replica exchange started from coil and reweighted, against measured DeltaG (Tsuboyama et al. 2023: about 480 natural
  and designed domains of 40-72 residues and their single mutants; their use is H4's decision). The non-native side
  is every visited state outside the native basin, compact misfolds included, so the term ranks the native above
  what a coil reaches. It is H5's global-stability contrast taken out as its own term. Unlike the DSE, which can only
  weaken H-bonds (findings 1.47), it has a measured zero; it supplies D3a; and the mutants give the side-chain tables
  a physical signal against their random walk (findings 1.40). The temperature calibration's pipeline (plan.md Phase
  54) is its measurement. Its cost is the open problem: the 26 full melts take about 29,800 SU, so a training step
  needs short runs near each domain's T_m, or replicas carried between steps.
* **L4 is the route for de novo folding into training** (8.3.5), and **D3** keeps only its per-type form.

**Not taken.** An H-bond cooperativity term with separate helix (consecutive i->i+4) and sheet (ladder-neighbour)
couplings, proposed 12-12 for the HDX and TM4 misfits. It rewards whatever run is forming, and BBA's helical misfold
already carries more H-bonds than its native (36.4 against 24.0, findings 1.48). User 12-12: "if it depends on
secondary structure, it might make de-novo impossible" (findings 10.60). The weak cooperativity it aimed at (8.3.3
item 4; findings 5.3b) stays open; D1, which couples each NH/CO to its burial without reference to type, is the
nearest allowed form.

## 9. Validation, calibration and release (S6, S7)

### 9.1 Validation

The native panels must not lose and the de novo benchmark must gain. Read against released ff2.1, the release
candidate is tested on every set of 2.3:

* native panels (44-domain, mdCATH), by 2.2's paired rule against released ff2.1, not only against the last
  control;
* L1's de novo benchmark and the Peng benchmark;
* H3's HDX test set by H5's rule, and the IDR panel by B0's rules;
* glpG, which runs on the protein force field: KE, C-N, DSSP per TM helix, TM4;
* the GPU ladder's V3 on the release candidate, if the GPU exists by then (10.2).

### 9.2 Calibration

Upside 3's own c (6.3 item 2, 6.4 item 2), with its `T_ref_K.dat` and `martini.h5` in the force field's parameter
directory. Done for ff3.0 12-23 (plan.md Phase 54 step 9); a later release needs the same.

### 9.3 Refusing ff2.1

* **The user's words.** 10-19: "Later in the stage we should make it refuse to run ff2.1 (not yet ...)". 10-22: "keep
  ff2.1 useable for now". The records say nothing of how.
* **When.** At release, after S6. Until then H3, B0's comparisons and S1's validation run ff2.1 on Upside 3.
* **Constraint.** pre31 and pre32 share five files with ff2.1, so a refusal by file content would refuse them too.
* **How (proposal, 11 item 11).**
  * Each Upside 3 force-field directory carries the units record of 5.3 item 1 (`T_ref_K.dat`). ff2.1's
    directory has one too while the hybrid still runs it, and loses it when the refusal comes.
  * The config writer requires it and copies it into `/input/units`, and the engine refuses a config without
    `/input/units`.
  * The check is by directory, so the shared files are not caught.

## 10. GPU (G)

### 10.1 Measured (`gpu_report.md`)

Per force evaluation, ff2.1 native starts, one Apple M3 Max core, the 10-19 source; 3 evaluations per step.

| term | 1ubq 76 | 2qke 108 | glpG 210 | 1AO6 578 |
|---|---|---|---|---|
| BP solve | 23.9% | 21.8% | 20.3% | 21.6% |
| side-chain pair edges and edge table | 26.8% | 26.2% | 25.7% | 25.3% |
| burial and environment | 18.9% | 19.5% | 21.5% | 20.7% |
| H-bond | 13.2% | 14.5% | 17.6% | 19.0% |
| side-chain placement | 6.4% | 6.8% | 5.9% | 4.7% |
| Rama, sterics, springs | 4.5% | 4.8% | 4.4% | 3.4% |
| integrator and thermostat | 1.5% | 1.5% | 1.4% | 1.1% |
| untimed (rotamer derivative scatter) | 4.8% | 4.7% | 3.1% | 4.1% |
| ms per evaluation | 0.262 | 0.338 | 0.750 | 2.63 |

* **No single hot spot.** The protein model has none, so a speed-up needs nearly every node on the GPU. The hybrid is
  different: in 1rkl in DOPC (3,812 particles) the dry-MARTINI pair loop is 86% of 17.5 ms per step, and every Upside
  protein node together 1.5%.
* **One system cannot fill a GPU.** An evaluation is about 150 kernel launches at 3-5 us each, about the CPU's whole
  0.75 ms for glpG. So the GPU must run many systems per launch: replica-exchange ladders, or a test panel's runs
  together (the 44-domain panel's 176).
* **Already suited:** the graph is static, all arithmetic is float32, one OpenMP thread runs per system, and the RNG
  is counter-based Threefry, which runs under CUDA.
* **Not suited:** BP's data-dependent iteration count, its per-node products of edge messages, and per-step
  allocations and map lookups in several nodes.

### 10.2 The standard: the current force fields, with the CPU's results

User 10-29: the GPU "should produce the same results as the current ffs, without retraining or training another
version of ff". So:
* It runs the force fields the CPU engine runs (ff2.1 and pre31 when it was validated, 1.4) from the same parameter files. No force
  field is trained for it, retrained on it, or adjusted to it.
* Its reference is the audited CPU engine. The pre-audit engine's results differ from it by the audit's fixes, which
  the GPU does not reproduce.
* It computes energies and forces. The trainer may sample its visits on it (plan.md Phase 48, user 11-30), but the
  parameter derivatives (about 1/1000 of the simulation's cost) stay on the CPU and are not ported, so a force field
  trained with either engine is one force field for both.

"The same results" means what it means between today's CPU builds, which already run the force field on numerically
different backends without retraining:
* the Mac and cluster builds differ in their reciprocal square-root refinement, and differed in the finite-math flag
  until A28;
* between el7 and el8, forces are bitwise equal but trajectories differ from step 6.

So trajectories cannot match step for step. Each evaluation matches to rounding, and the ensembles match within
sampling error. A GPU is a third backend under that standard. It uses:
* the same spline coefficient arrays, fitted on the host and uploaded, never refitted;
* BP's same initialisation, damping, tolerance, stop test and synchronous schedule, each system stopping at its own
  test (another schedule can reach another fixed point, a model change);
* float32 kernels with deterministic fixed-point force accumulation;
* the same Threefry streams.

The tolerance has a precedent. The user ruled that the BP stop-test fix needs no retraining. That fix changed
static-frame energies by a median of 7.5e-4 E_up, forces by 8e-5 of their RMS, the ConDiv gradient by 0.1%, and REMD
T_mid by at most 0.002. The GPU should sit well inside that. The open build items U1 and U2 (4.5) are of this kind.

Verification ladder:
* **V0.** Every parameter array, table, index and RNG key on the device is bitwise equal to the host's.
* **V1. Per node, on static frames** (about 20 proteins x 10 frames, including misfolded globules and hybrid frames):
  energy within 1e-5 relative; force RMS within 1e-5; BP compared at a tight tolerance and at the production one.
* **V2. Short dynamics:** KE/(1.5 kT), drift, C-N bond and angle distributions, per-term means; lipid diffusion and
  area per lipid in the hybrid. Each engine runs at several seeds and the error comes from their spread, since block
  averages of one hybrid run understate it (findings 11g).
* **V3. Ensembles,** on ff2.1 and pre31: REMD melting on the Peng set (the `bp_validation` harness), Q and Rg
  distributions, the mdCATH panel, glpG TM4.

**Status, 11-04 (plan.md Phase 35; findings 11g).** Soluble proteins on ff2.1 and pre31 are validated and closed
(user 11-03): V0 by construction (10.3); V1 on every node of the standard configs, 16 Peng proteins x 10 frames and
mixed batches, on the K80, V100, RTX6000 and A100; V2 of 1ubq by seeds, with and without rotamer and on pre31, and its
energy drift; V3's melting at a tenth of the Peng duration (4 proteins, user 10-30) and its Q and Rg distributions.
The mdCATH panel, the first dynamics of batches of different proteins, agrees (11-04): 356 runs per force field
in 4 batches of 88-92 systems, against the same runner on the CPU engine, mean TM-score GPU - CPU -0.000 [-0.005,
+0.005] (ff2.1) and +0.000 [-0.005, +0.006] (pre31), the folded fraction and Q equal too. The scope: dynamics of
one protein or a batch of different proteins per process; configs with an unported node are refused by name; V3
resolves a native-basin potential difference down to 1-2 E_up. Device memory grows as a batch's systems times its
longest protein's length squared (every interaction graph holds the largest system's full pair count): 88 systems
of up to 242 residues need about 20 GB, an A100, and of up to 166 about 10 GB, a V100. The hybrid: 1rkl's V1 and V2 and glpG's V1 and V2 pass, and glpG's TM4
REMD block agrees with the CPU's on the ladder mean; stage 7.1, area per lipid, rigid groups and the barostat stay on
the CPU (user 11-06, "hybrid preparation can be on CPU"), which completes the GPU work (10.5: how to run it).

### 10.3 Route

| route | effort (estimate) | risk |
|---|---|---|
| a. a CUDA copy beside the CPU code | 4-8 person-months | high: two implementations drift apart |
| b. one implementation of each potential, compiled for CPU and GPU | 6-10 person-months | medium: CPU parity has to be re-proved |
| c. many systems per kernel launch | 2-3 more person-months | medium; needed by any route for a speed-up |
| d. OpenMM plugin, or a JAX/PyTorch rewrite | 4-12 person-months | high: OpenMM has no BP, no derived coordinates and no batching, and its refitted splines would be another force field (10.2); a rewrite is a second implementation |
| d2. GPU for the dry-MARTINI pair loop only | 1-2 person-months | low; the hybrid only, at most about 7x |

**Decided 10-29 (user: "start implementing GPU for upside3"; plan approved): b with c, built as follows** (plan.md
Phase 35 tracks it; the approved plan is `~/.claude/plans/swift-roaming-floyd.md`).
* The CPU engine stays the reference and the host. A device engine (`device_engine.h`) is built from the constructed
  CPU nodes of every system of a run, so it reads the same parameters and spline coefficients (V0 by construction).
  Each node's `make_device` hands its data to its device implementation (`device_nodes.h`, `device_<family>.cu`).
* One batch is every system of an `upside` process, flattened: each node's elements of all systems in one array,
  every index offset into its input's array, so one launch per node evaluates every replica. Pairs never cross
  systems; parameter tables are shared, and a run whose systems differ in them is refused.
* The pair potentials (`IType::compute_edge`) and the 4x4 eigensolver are written once in the lane type (`Float4` on
  the CPU, `float` on the device; `edge_params.h`, `hbond_interaction.h`, `environment_interaction.h`,
  `bead_interaction.h`, `eig4.h`); scalar helpers carry `UPSIDE_HD`. Node loops are per backend.
* The device files compile as C++ without CUDA (the host backend), so the device path is tested on the Mac.
* Sums from many threads are 64-bit fixed point, so a GPU run repeats bit for bit; a non-finite term reads back NaN.
* `upside --gpu` integrates on the device and returns the state to the CPU engines at frames, pivot moves and replica
  exchange.
* The hybrid (10-29): `martini_potential` keeps the CPU's candidate table, its non-zero pairs with the hybrid's static
  filters applied once on the host, rather than a class-by-class index: the same pairs by construction, and glpG's
  table is 8.3 M pairs. Each skin cache is a slab per particle of all its candidates, so it has no capacity to exceed.
  The g-JF step, masses and fixed and z-fixed atoms run on the device; rigid groups (the preparation stages) and the
  barostat are refused.

1. [x] G1: refactor the CPU engine into the single-source form, bitwise equal to the audited CPU engine, with the
   audit harnesses as its test (plan.md Phase 35 items 2-3; regress 0 of 4260 arrays).
2. [x] G2, prototype: side-chain pair edges, environment coverage and H-bond coverage on the GPU, batched. Go/no-go:
   one GPU evaluates a batch of 336 systems of ConDiv's protein size (24 proteins x 14 replicas) in about 2 ms, which
   matches 336 broadwl cores. Production supplies batches of that size: a panel's runs together (the 44-domain
   panel's 176, mdCATH's 356) or several REMD ladders. Built, but the speed target is not met: on proteins one V100
   with 4 ladders samples as fast as 14 broadwl cores (V3; full 1ubq 41 us per system step at 112 copies, findings
   11g), BP's solve the largest share. The hybrid gains far more: glpG's 48 replicas on one V100 run 14 times one
   28-core broadwl node.
3. [x] G3, the remaining nodes of the current force fields, and the hybrid's but rigid groups and the barostat.
4. [x] G4, the BP kernels, which every current force field needs.
5. [ ] G5, the ladder V0-V3: soluble proteins closed 11-03 and batches of different proteins (the mdCATH panel)
   11-04; glpG's V2 and TM4 block agree; the hybrid's stage 7.1, area per lipid, rigid groups and barostat open
   (10.2's status).

* **Where development happens.** The CPU engine stays the reference, and development happens on the Mac against the
  host backend (the Mac's GPU cannot run CUDA).
* **d2** is a separate option, worth taking only if the hybrid is in Upside 3's scope (1.3).
* **Terms added later.** A term that S5 accepts is ported when it is accepted, and passes the same ladder on the force
  field that carries it. The GPU does not wait for S5.

**BP is the hardest part of the work.**
* With BP, the rotamer node is about half the protein time and holds the three hardest kernels. It is also the only
  node whose CPU-GPU difference can exceed rounding, because rounding can move the iteration at which the stop test
  fires; V1 compares it at two tolerances for that reason.
* Every current force field uses BP, so G4 is needed whichever side-chain model S3 chooses. A deterministic side chain
  is an ordinary pair term; it would save about a quarter to a third of the GPU effort only for a force field built
  on it, and that is no reason to choose it: it folds worse (7.1).

### 10.4 Hardware

Measured 10-29 (findings 11g); the user's GPUs are midway2 `gpu2` and midway3 `gpu`, not beagle3 (10-29).
* **midway2 `gpu2`:** 5 nodes of 4 Tesla K80 (sm_37), driver 460.32 (CUDA 11.2), Broadwell hosts; QOS 4 GPUs, 36 h, 10
  jobs; billing counts CPUs only; the V100 node is down. The K80 needs CUDA 11 (`cuda/11.5`). Fit for correctness
  testing, not for speed.
* **midway3 `gpu`:** 5 nodes of 4 V100, 4 of 4 RTX6000 (one more down), 1 of 4 A100, Cascade Lake hosts; V100 driver
  535 (CUDA 12.2); QOS 36 h, 16 GPUs, 4 nodes, pi-trsosnic. Short jobs start by backfill within the hour despite a
  day-long estimate.
* **One binary:** CUDA 11.5 on the midway2 login node, SASS for sm_37, 60, 70, 75, 80, 86 and PTX; it runs on both
  drivers and, with the CUDA runtime linked statically, still loads on CPU-only nodes.
* **beagle3** (22 nodes of 4 A100, 18 of 4 A40, pi-trsosnic allowed) is not used.

### 10.5 Running on a GPU

* **The binary.** `upside --gpu` needs a build with `-DUPSIDE_CUDA=ON` (`src/CMakeLists_Other.txt`). On midway2 and
  midway3 that is the GPU tree: `source /beagle3/trsosnic/yinhan/upside3_gpu/env_upside3_gpu.sh` sets `UPSIDE_HOME`,
  `PATH` and the Upside 3 venv, on either cluster. The device is the first of `CUDA_VISIBLE_DEVICES`.
* **What runs.** Dynamics of one protein or a batch of different proteins per process, REMD ladders included, on
  ff2.1 and pre31 (10.2), and ConDiv's visits. Several proteins' ladders may share one exchanging process, since
  replica exchange needs equal atom counts only within each swap pair (11-30). `WallSpring` runs on the device
  (11-30). A config holding an unported node is refused by name (`Const3D`, `MovingConst3D`, the membrane and other
  restraint terms, `SigmoidEnergy` and the other trans-cis nodes), as are rigid groups, the barostat and
  `--curvature-changer-interval`; run those on the CPU. The training tree for GPUs is
  `/project/trsosnic/yinhan/upside3-train-gpu` (its own `training/env.sh`, both clusters).
* **The examples.** Each example that the device runs has `engine = "cpu"` or `"gpu"` among its settings (01, 02,
  03, 04, 05, 10, 11, 12, 13, 15; 06-09 use refused nodes). With `"gpu"` the scripts that submit their own job
  take one task, 4 cores and one GPU from `gpu_partition`, which is also the QOS: `gpu` on midway3 (V100, RTX6000,
  A100), `gpu2` on midway2 (K80, and one V100 node). The ones that run upside in place (01, 05, 12, 15, and the
  `0.run.sh` scripts) are run inside a GPU allocation, for example
  `srun --account=<account> --partition=gpu --qos=gpu --gres=gpu:1 --cpus-per-task=4 --time=01:00:00 python 0.run.py`.
  Source the GPU environment first: the jobs inherit the submitting shell's `UPSIDE_HOME`.
* **The hybrid** (`example/16.MARTINI/run.py`): `remd_engine = "gpu"` runs each REMD block on one GPU of
  `cluster`'s GPU partition, and the preparation stays on the CPU, which is where rigid groups and the barostat run.

## 11. Decisions for the user

**Answered.**
* 10-19: Upside 3 is a new release, with no fix measured against ff2.1 (1.1). martini-dev is Upside 3, fixes go only
  there, and master is not changed. ff2.1 keeps running for development, and Upside 3 later refuses it. The audit
  starts at once (plan.md Phase 24).
  * So the restraint-pairing defect needed no ruling of its own: it was fixed in Upside 3 like every other confirmed
    defect (A25).
* 10-21 and 10-22: the audit's own decisions are in plan.md Phase 24 item 5.
* 10-28: HDX first, then large proteins, then IDRs (1.2). No explicit electrostatic term (8.4.1).
* 10-29: the GPU produces the current force fields' results, with no retraining and no force field of its own
  (10.2).
* 10-29: start implementing the GPU, route b with c (10.3); test on midway2 `gpu2` and midway3 `gpu`, not beagle3;
  the hybrid may be ported too.
* 10-29: side-chain pair tables coarse-grained from an all-atom force field, with a correction trained (7.4). Each
  side chain stays one CG bead, with more tables for orientation and the like instead of a second bead. The
  correction is a table of the CG table's dimension, zero if the CG is exact. The all-atom reference, chosen at the
  user's request, is DES-Amber with TIP4P-D, checked by the pilot.
* 10-30: sites only "if more than 1 bead can make it more accurate and faster" (user). On the steric proxy a bead with
  a frame (F4) is more accurate than sites for ARG, LYS, TRP, TYR and PHE and costs less on CA II, so one bead stays
  (7.4). No implicit-water model can be the all-atom reference.
* 12-16: the ff3.0 paper's SI lists the changes from Upside 2 briefly, by kind (1.5).

**Open, by stage.**

| # | stage | decision | section |
|---|---|---|---|
| 1 | S1 | the debug validation's gate (proposal in section 3) | 3, 4.4 |
| 2 | S2 | units: A+ (recommended) or C; and whether `martini.h5` moves to native units, with conversion at config time, which would change the AGENTS.md unit contract | 5.2 |
| 3 | S3 | the side-chain model: BP (folds better, 7.1) or deterministic | 7.1 |
| 4 | S3 | the starting parameters (ff2.1, pre31, a Phase 33 result), and which native target the Upside 3 trainer keeps | 7.2, 5.4 |
| 5 | S3 | the gate for changes that co-train the trained tables, and what follows if the control loses | 7.3 |
| 6 | S5 | the accumulation and acceptance rules (proposals) | 2.2 |
| 7 | S5 | the large-protein program as a whole, proposed to the user 10-19 and not yet approved (`remote_jobs.md`) | 8.3 |
| 8 | S5 | L4's form: the replay buffer (proposed) or the gap term | 8.3.5 |
| 9 | S5 | HDX: the training mapping (6.3); how Ferrari et al.'s domain-level data enter (8.2); the base for H3 follows item 4 | 6.3, 8.2 |
| 10 | S4, S5 | IDRs: whether to design I1 and when; Mac time on B1, and B2's form (longer runs or REMD) | 8.4 |
| 11 | S7 | the refusal design (proposal) | 9.3 |
| 12 | G | answered 10-29: b with c, built (10.3); GPUs midway2 `gpu2` and midway3 `gpu` under pi-trsosnic, not beagle3; the hybrid in scope; the `hbond_energy` exact-zero test removed (A238) | 10 |
| 13 | | the items of the running Upside 2 campaign that await a NO GUARDS ruling | 4.5 |
| 14 | | the hybrid's scope: a product goal, or a validation case | 1.3 |
| 15 | | answered 12-16: smooth (user: "Fix it"); the score fit to Peng's voxel score and the slab switch spread over +-2 A, Peng's tables and trainer kept (plan.md Phase 56) | 4.5 |
| 16 | S3 or S5 | the bottom-up side-chain pair tables: the route; the reference condition (water everywhere, or two limits mixed by burial); the diagnostic's threshold; the stage; the parent, all-atom, dry MARTINI or both (user 11-02) | 7.4 |
| 17 | S3 or S5 | the carbonyl O: placed, as in Jumper's loop, or integrated (proposed 11-02; after its check) | 7.5 |
| 18 | S5 | the checkpoint rule's tests: small beta proteins' native stability (NuG2, protein G, protein L, WW domain, gpW; plan.md Phase 38 item 23) and a de novo test on Peng arms ff2.1 folds from coil (for example protein B, homeodomain, gpW, NuG2; about 1,000 SU an arm on average, plan.md Phase 42 item 9) | 8.6 |
| 19 | S5 | the balance track: N2 and N3, and their place in S5's order; N3's data use goes with item 9 | 8.6 |

## 12. Records and files

`scratchpad/upside3_planning_20261019/` (MacBook Pro; gitignored): the planning reports for goals 1, 2 and 5.

| path | what |
|---|---|
| `audit_report.md`, `audit_work/` | defect inventory, audit units, writer/reader registry (`registry.txt`), warning, cppcheck and sanitizer logs, the parameter-derivative prototype (`harness/param_fd2.py`), the finite-math probe (`probe/fm.cpp`) |
| `units_report.md`, `units_work/` | every unit site with file:line, the parameter-file table, options and verification |
| `gpu_report.md`, `gpu_work/` | profile scripts and logs, replica scaling, the hybrid profile, `web_notes.md` with the sources of every documentation claim |

`scratchpad/upside3_audit/` (MacBook Pro; gitignored): fixtures, baselines, build trees, reviewer outputs (`pass2/`),
and the closing checks (`closing/`); plan.md Phase 24 "Resume here" lists them.

`scratchpad/hdx_term_20261028/` (MacBook Pro; H1):

| path | what |
|---|---|
| `fetch.sh`, `run.sh`, `build_inputs.sh`, `meta.py`, `flags.sh`, `analyze.py`, `fig.py` | copy of the arms from midway2; driver; HDX topologies from `1.config.py`; per-frame energy, walker and CA-RMSD; the stock estimator per replica; MBAR readout with its rules in the docstring; figure |
| `results/results.txt`, `results/ubq_dG_measured.png`, `results/summary.npz` | the readout of findings 5.7 |
| `data/`, `results/*__top_*` (2.0 G) | the three arms (`/beagle3/trsosnic/yinhan/ff3_benchmark/runs/`), copied by `fetch.sh` (their trajectories deleted 11-16, `scratchpad/CLEANUP_20261116_manifest.txt`; `fetch.sh` copies them again); flags and raw estimator arrays, regenerated by `run.sh` |

Copies of the scripts and the readout: `/project/trsosnic/yinhan/checks/handoff_20261026/scratchpad/hdx_term_20261028/`.

**Running H2.** Replace the arm and force-field names in `fetch.sh`, `build_inputs.sh`, `flags.sh`, `run.sh` and
`analyze.py` (`ARMS`, `DENOVO`). The HDX topology takes `parameters/ff_3.1` (pre31's; deleted 12-19, restorable from git). Then run `fetch.sh` and `run.sh`.

`scratchpad/idp_20261028/` (MacBook Pro; B0):

| path | what |
|---|---|
| `lit/review.md`, `lit/panel.fasta`, `lit/make_panel.py`, `lit/dl*/` | literature review with the basis of each claim; the panel's sequences and SAXS values; its builder (`python make_panel.py lit`); the full texts, the CALVADOS 2 tables and Bremer 2022's SI it read |
| `run_idp.py`, `panel_run.py`, `stat_ineff.py`, `read_b0.py` | one run from a sequence (ff directory or the ConDiv SARW); the panel driver with its analysis (two batches); the Rg statistical inefficiency of the models `results.txt` has analysed; B0's reading rules |
| `panel.fasta`, `results.txt`, `results.npz`, `stat_ineff.txt`, `read_b0.txt`, `panel.log` | the panel as run; B0's readout and per-residue arrays; the reading by the rules; the driver's log |
| `runs/`, `pilot/` | trajectories (one directory per sequence); the alpha-synuclein pilot (`conv_pilot.py`, `pilot.txt`) |

**Resume here (B1, B2 or a rerun of B0, from a cold session).**
* **Where the data are.** Everything is in `scratchpad/idp_20261028/` on the MacBook Pro only. It is gitignored, with
  2.6 GB of trajectories. A session on another computer copies it first, or reruns B0, which takes about 7.7 h on 11
  workers.
* **Environment.** Run `source .venv/bin/activate && source source.sh` from the repo root. `panel_run.py`,
  `stat_ineff.py` and `read_b0.py` need `UPSIDE_HOME`.
* **Adding an entry.**
  * Add it to `panel.fasta`; the header is `name|Rg_A|err_A|T_K|ionic_strength_M|reference`.
  * `panel_run.py` skips finished runs, so the rerun simulates only the new entry's seeds, then re-analyses every
    entry and rewrites `results.txt`.
  * Launch it detached with `scratchpad/detach.sh LOG python panel_run.py`. It takes 11 workers, and the Mac has 10
    performance cores.
  * Wait with one background waiter for the `DONE` line.
* **Longer runs.** Changing `DURATION` marks every run unfinished, and `run_idp.py` has no continuation, so every run
  restarts from a random coil. Longer runs therefore go in their own directory.
* **After any batch.** Run `python stat_ineff.py` and then `python read_b0.py`, and record the result in 8.4.
  `stat_ineff.py` covers only the models on `results.txt`'s `# seeds:` line, because files of a running batch are
  locked.

`scratchpad/sc_bottomup_20261029/` (the Mac Studio; 7.4): `sc_geometry_screen.py` and its output
`sc_geometry_screen.txt`, the geometric screen; `bead_def_check.py` and its output, the beads against master's
`get_beads`; `lit_bottomup.md` and `lit_data_mapping.md`, the literature notes; `ff_association.md` and
`ff_proteins.md`, the force-field reviews, `ff_buried.md`, the third, for buried pairs, and `ff_implicit.md`, the
fourth, on implicit water (its downloads were in the session scratchpad and are not kept); `sc_wall_screen.py` and
its outputs `sc_wall_screen.txt` (trained beads) and `sc_wall_screen_centroid.txt` (`--centroid`), the wall screen;
`contact_burial.py`, the burial of native contacts; `speed/`, behind "Tables against sites": the configs
(`build.py`), the step profile (`profile.sh`, `parse.py`, the `sample` reports), the kernel benchmark (`bench.cpp`,
compiled with the engine's flags and `-Isrc -Isrc/include -I/opt/homebrew/include`) and the pair counts
(`count_pairs.py`). `sites/`, the 10-30 measurements behind the same section:
* `build_sites.py MODE OUT_DIR NAME...`, the libraries with more than one bead per state and their ff2.1 configs
  (`split`, the exactness check, read by `check_split.py`; `martini22`, the timed sites);
* `count_edges.py`, the pair counts;
* `time.sh`, the clean step times;
* `profile_all.sh`, the probe runs, and `compose.py DIR`, the designs composed from them. The probe engines are
  `probe/bead_interaction.h` over a copy of `src/`, built by `probe/build.sh` and `probe/build_f4.sh`; their builds
  sat in the session scratchpad;
* `shape_fit.py OUT_TXT FORMS PAIR_INDEX...`, the steric shape fit. Its outputs are `shape_fit.txt` (F0-F3 and S, one
  run, 10-30 morning), `shape_fit_f4.*.txt` (F0-F4 and S, per pair) and `shape_fit_f4s.txt` (F0-F3, F4s, S and S7,
  gathered from the per-pair files);
* `f4_diag.py PAIR_INDEX...`, F4's false wells and the bounded F4b, with its logs `f4_diag.4.log` and
  `f4_diag.9.log`.

`scratchpad/large_protein_20261019/` (the Mac Studio; 5 G, the `.up` trajectories deleted 11-15 for disk):

| path | what |
|---|---|
| `sim/landscape.py`, `sim/common.py` | native, bulk and vectorial runs with quench |
| `sim/analyze_landscape.py`; `analysis/{ss_check,hb_check,terms}.py` | Q, Rg, quench; helix, local and nonlocal Q; H-bonds; energy by term |
| `analysis_T0{80,88,95}.txt`, `analysis/*_T0{80,88,95}.txt` | outputs |
| `runs_T080`, `runs_T088`, `runs_T095` | run configs, logs and arrays (trajectories deleted 11-15; rerun `sim/landscape.py` to regenerate) |
| `envfix/` | the 3.13 fix's builds (pre and fixed), `coverage_test.py`, `compare.py`, `fd_test.py`, `dyn_check.py`, `input_diff.py` |
| `lit/review.md`, `code_audit/audit.md` | literature review, code audit |
| `analysis/{buried_unpaired,burial_composition,longrange_burial,electrostatics,helix_to_strand,collapse_vs_helix}.py`, `analysis/*_T080.txt` | the term-by-term review (8.3.4); the first two need `analysis/eng_1019/`, the engine binding that matches the 10-19 `obj/` build |

The channel-potential measurement of 4.5 (10-29, Mac Studio session scratchpad, not kept in the repo):
`channel_steps.py` runs the fixture and evaluates the channel terms per frame; `channel_simpson.py` gives the
force-less part by Simpson's rule against `rama_map_pot`.
