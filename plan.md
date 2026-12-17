# ff3.0: repair glpG TM4 by fixing glycine's Ramachandran map within ff2.1's own training workflow

## Project Goal

Train ff3.0 from ff2.1 with ff2.1's own training workflow (Peng et al. 2022 SI), modernised only, changing only
glycine's design. The test is whether glpG's TM4 stays helical in the hybrid dry-MARTINI glpG system under the
in-training force field (findings 10.19).

**Why glycine.** TM4 (134-151) holds the helical GLY136, 143 and 149. NDRD's glycine map is a statistic over loop sites
in folded proteins, so its alpha_L excess is fold selection, not local physics (ln(aR/aL) -1.19 in NDRD against -0.58
over all residues of the 456 training natives, 1.9), and folded-protein data cannot separate the two (1.15-1.16). So
glycine's map comes from a source where no fold selects, and its placement in folds from the non-local terms.

**Fixed by the user.** ff2.1's training data and workflow are kept so old and new compare directly (10.17); a drift is
attributed against a control trained the same way, never fixed by retuning the workflow; TM4 is judged only by the
hybrid glpG test, not by the soluble panel, the H-bond margin or the training set (10.19). TM1 (user 10-09) is lost under
every force field (4.6) and is handled in the hybrid by correct physics, without retraining (Phase 13).

**Names.** ff3.0 is ff_3.0_gdepth (user 10-12 00:25: "since ff3.0 is working, it is the only branch we need (and its
expansion to all residues)"), on the basin-depth path (user 10-11 23:50: "we decided to go with basin depth training
path (as it is expandable to all residues)"). ff3.1 (user 10-09, after talking with Jumper) trains every basin depth of
every map as offsets from NDRD under an L2 prior, with no new input simulations (route 1 of findings 1.28; Phase 14);
ff3.2 (user 10-15) was the same started from ff3.0 (Phase 17). Since 10-31 ff3.1 is the fixed-target retrain
`ff31_nativefix` (Phase 37; before it the 10-26 merge of Phases 29-30), and ff3.2 is the all-term training (Phase 33,
then `ff_3.2_w32_03`, below); superseded sets are kept as `.bak_pre_*`. Dropped 10-11/12, because on the fixed
side-chain/lipid table ff2.1 holds TM4 (4.15): the BioEmu-map line (ff30_bio, ff30_bio_dt009, ff30_bio_si; ff_3.0_bio,
ff_3.0_bio_si), ff30_gdepth_si, the H-bond-frozen arms, polygly and the local TM4 test (remote_jobs.md §1 "Finished
runs"). TM4 HDX is closed (Phase 16).

## Architecture and Key Decisions

**Release only from one complete training run** (user 11-21: "eventually you need to run the entire training process.
You cannot train and swap and publish it"). Swapped or mixed files (`ff_sw_*`) only locate a cause; the fix goes into
the trainer, and the candidate is that retrain's checkpoint, read by the checkpoint rule and the full validation.

**Success criterion, relaxed** (user 11-22: "If it is about the same accuracy as ff2.1 it is acceptable"): test 1 is no
worse than released ff2.1 (the 44-domain mean TM difference interval not wholly below 0), with BBA, BBL and TM4 held as
before. **Staged training is allowed within ff3.x** (user 11-22: "Train all parameter jointly does not need to be start
from the 1st step. Even Jumper himself trained SC first then everything else"), if a later stage trains everything
jointly.

**Trainer.** `training/ConDiv.py`, O. Kleinmann's Python 3 port of Peng's FF2 trainer restored to the SI (9v): per
protein and step one native-restrained replica, 12 free replicas at T 0.8-1.1 and one SARW replica; 8000 tu, second half
analysed; contrast NSE + 0.3 * DSE; 456 proteins in 19 minibatches of 24. Departures from the port, each justified in
the docstring: dt 0.009 (user 10-06; the port's 0.015 destroyed free replicas, 0.009 none in 2,136 protein-steps, 1.21);
side-chain rate 10x smaller (user 10-02; the 31,420-coefficient pair table random-walks under Adam, 1.17). Other rates
are the port's (`alpha_scale` 0.5, so `hb`, `dhb`, `sheet` and burial run at twice the SI's rate, 1.23); the SI-rate arm
lost as much folding, so rates set speed, not the loss (Phase 28).

**ff2.1's parameter set** (user 09-24): rot (pair, coverage, hydrophobe); burial (20 x 3 sigmoid parameters, 400
weights); the backbone-desolvation scale; the three H-bond energies and the second-H-bond term; the 20 sheet values.
Untrained as in ff2.1 (no engine derivative): the backbone term's center, sharpness and hbond weight, `hbond.h5`
entries 4-11.

**gdepth, ff3.0's glycine design** (user 10-04/05; 1.19): NDRD with one pooled glycine alpha_R / alpha_L depth pair on
the 37 GLY|X maps, started at BioEmu's alpha_R / alpha_L weights (the only place BioEmu enters), trained per epoch by a
damped Newton step on free against restrained populations under a 1-nat Gaussian prior on NDRD. **Control** (user
10-06): `ff21_ctrl_dt009`, ff2.1's own `rama.dat`, same trainer, target 38, no gate.

**End of training** (revised 11-02): FF2's fixed budget of 76 steps, no convergence test (user 11-02: "we do not need
convergence, as stated by Peng and Jumper"; Jumper stopped early because contrastive divergence peaks before it
converges, 1.23). Step 76's checkpoint is the result unless an earlier epoch end folds significantly better on the
44-domain selection panel (paired, p < 0.05). mdCATH, Peng's 16 proteins and glpG judge and never choose; the release
is the user's. Runs before `ff32_dse0` were stopped by `convergence_gate.py` (to step 114 or 13 epochs).

**ff3.2 is the target; ff3.0 and ff3.1 are transitional** (user 11-05: "ff3.1 and ff3.0 no longer matters, if the ff3.2
validation is positive. they are transitional"). ff3.2 (`ff_3.2_w32_03`) is judged against released ff2.1 alone by Phase
38 item 10 (c): mdCATH TM, Peng's TM and glpG's TM4. If positive, ff3.0 and ff3.1 drop out (ff3.1's Peng scoring and
its scorer fix are not done); until the verdict they are the fallback and their running arms and kept replicas stay.

**Retired** (detail in findings): `bio`, glycine's maps by iterative Boltzmann inversion on BioEmu's octapeptides
(`parameters/common/rama31.dat`, 1.19); the H-bond/sheet-frozen arms (folded less, 1.21, 1.37); the SI-rate arms; the
local TM4 test (recipe remote_jobs.md "Round-4 watch" step 4; 1.22, 1.25); the full-map glycine row (Phase 2);
per-pair basin offsets, the 09-30 ff_3.0 (alpha_L at every glycine, 1.14-1.15); the AWH glycine map plus glycine H-bond
offsets, `ff30_glyhb` (1.17); Ting et al.'s product rule (breaks GLY|GLY symmetry, 1.13); a glycine design through
H-bond terms (user 10-04: a map defect is fixed on the map); the pre-proline correction, parked (1.16).

## Execution Phases

### Done or closed (detail in findings and progress.md)
- Phase 1: the trainer validated on ff2.1 (09-24; 9v).
- Phase 2: the full-map glycine row, cancelled 09-28 (9w).
- Phases 3-5: the basin-offset ff_3.0, released and withdrawn 09-30 (1.14-1.15); its glpG "TM4 glycines flipped"
  result is of a mixed force field (seeds kept FF1-form coverage tables, 3.11).
- Phase 6: pre-proline, parked.
- Phase 7: glycine handedness probe: from equal depth the data pull glycine back toward alpha_L (1.15).
- Phase 8: round 3, `ff30_glyhb`, stopped 10-04 (1.17).
- Phase 9: repo cleanup, 10-01/02; `training/` has five files; the cluster keeps the old layout (remote_jobs.md "Where
  things are").
- Phase 10: round 3's local glpG test; its TM4 counts used pre-fix inputs and are invalid (3.11).

### Phase 11 - round 4 (BioEmu and frozen arms dropped 10-11, user)
Closed (findings 1.19-1.26, 1.31-1.32). **ff30_gdepth_dt009 is ff_3.0** (user 10-09: "pull ff30_gdepth_dt009 down
locally as ff3.0"): `parameters/ff_3.0/` holds the six released files, md5-identical to `$P/parameters/ff_3.0_gdepth`
and `d9_03`; `martini.h5` and `membrane.h5` stay ff_2.1's. Still used from round 4: the automatic validation (gate,
`validate_ff.sh`, `after_training.sbatch`), `patch_glpg.py`'s coverage fix (3.11), `check_step.py` and midway2's node
exclusions (`/project/trsosnic/yinhan/slurm/midway2.args`, remote_jobs.md §0d). The local TM4 test resolved no
checkpoint from its start; at 12 seeds a true 0.10-0.15 difference is detected 18-31% of the time (1.25), so a lean in
one 12-seed set calls for 24 seeds. Retired by the user 10-11 ("we have a working ff and we are trying to expand it").

### Phase 12 - poly-Gly: all-atom Ac-(Gly)20-NHMe as Upside's reference (STOPPED 2026-10-11, user; started 10-05, PI's suggestion)
Stopped at ~97 ns per replica: its question (the glycine map behind TM4's flips) was settled by the table fix (4.15).
The capped chain is achiral (alpha_R = alpha_L); Upside's G20 is chiral, ln(aR/aL) -0.72 (ff21_released) and -0.45
(bio_start) (1.20). Data in `/project/trsosnic/yinhan/polygly/` (213 MB); resumes from `prod.cpt` if needed.

### Phase 13 - glpG TM1: hold it in the hybrid by correct physics (STARTED 2026-10-09, user)
Rule (user 10-09): no retraining, no scaling or disabling of BB-env or SC-env, no tuned parameters, no guards. TM1's
middle (32-38) sits at the bilayer centre; opening it costs only the soluble-calibrated H-bond energy (4.6-4.7).
1. [x] Readout: last-block DSSP alpha of 29-48, Mann-Whitney against the 12 local d9_03 seeds, bootstrap interval.
2. [x] Impulse localised (4.9-4.10): the `martini.h5` `sc_table`, sampled on 24 directions x 1 bead frame, had one-node
   ridges giving spikes up to 33,260 E_up/A on CA34/CA35.
3. [x] Root fix: the table at 600 directions x 12 frames (`kick_ff30/sc_table_vectorized.py`); production since Phase 15.
4. [x] Fixed ff3.0, 12 seeds (4.13): TM1 0.931 against 0.685, p 0.002; TM4 0.924 against 0.726, p 0.10.
5. [x] Option A, the membrane backbone H-bond term (`hb_membrane_potential`): TM1 +0.033 over the fixed table, p 0.049
   (4.11, 4.14); not adopted (user 10-10). Option B (bead type following H-bond state) cannot be combined with A (4.12).
6. [x] Deleted the probe build and its source (`scratchpad/glpg_tm1/src_probe`, `obj_probe/`) 12-13.

### Phase 14 - ff3.1: every basin depth of every map, under an L2 prior (STARTED 2026-10-09, user)
Retired (`.bak_pre_merge_20261026`). Each coil map got one offset per basin of `rama_basin.py`'s six under its own prior
on NDRD, no pooling across maps (rule 1.8), by the damped Newton step (MAP), not Adam (1.28).
1. [x] Probe on ff21_ctrl_dt009's populations (1.29): cross-validated width 0.3 nat; per-map depths transfer less well
   than pooled ones; what transfers is a global alpha_R deepening.
2. [x] Trainer `training/ff31/` (1.30).
3. [x] `ff31_depth_all` (5,040 depths, prior 0.3) and `ff31_depth_data` (1,442, prior 0.2), from ff2.1, target 76.
4. [x] Review 10-13 (1.34): `all` worse than ff_3.0_gdepth (folded -0.058), `data` ties it (-0.012).
5. [x] **Steric watch** (user 10-10, after Jumper; 1.33): Upside has no excluded volume between a CB and its
   neighbours' backbone, so the map keeps them apart; `training/ff31/steric_check.py` (`checks/ff31_steric/`) scores
   each step's library against a hard-sphere map. No flag but `data`'s step 39 (scatter).
6. [x] fd_03 validated as `ff_3.1_depth_data` (user 10-13: "Use Peng validation set and glpG TM4 to validate ff3.1"):
   TM4 helical in all four chains (1.35); Peng arms scored (1.37).

### Phase 15 - the side-chain/lipid table at converged sampling, in production (DONE 2026-10-10, user)
Phase 13's table fix in the force-field files (user 10-10): the same potential at 600 x 12 sampling instead of 24 x 1
(4.10, 4.15; up.md 2.6). `py/martini_build_tables.py` builds it (24 x 1 reproduces the old table);
`parameters/ff_2.1/martini.h5` rebuilt, since rebuilt again by the audit (Phase 24 item 5.6); `patch_glpg.py` copies the
table into a seed. `$P/py/martini_build_tables.py` stays old (campaign rule; `checks/sc_table_20261010/`).

### Phase 16 - glpG TM4 HDX on the fixed table (CLOSED by the user 2026-10-23)
Closed by the user 10-23 ("Ok. Close the question"). HDX residue numbers are labels, PDB - 1 (10.38). The pre-fix
lability (ff2.1, 09-04, 5.3) does not reproduce on the fixed table (5.5). On the placement-fixed ff3.0 chains (5.6) the
peptide's 142-144 are censored above 6.25 in 79ALA and 79ALA_S115T, agreeing with HXMS's 6.1-7.4, but the closing rule
(user 10-14) fails in every variant once the A61 accessibility shift is undone (138-140 turn, Val145, 148). The fraying
moves to the Upside 3 glpG run (Phase 24 2b 4). HDX on ff3.1 dropped (user 10-23: "Yes. Drop it"). REMD lesson (5.5):
a finite TM4 dG needs ~3e5 independent frames per rung.

### Phase 17 - ff3.2: ff3.1's depth training started from ff3.0 (STOPPED 2026-10-18 in step 69; rerun in Phase 21)
User 10-15: "same as ff3.1, except that it starts with ff3.0 instead of ff2.1". The trainer's base library is
`upside_input/rama.dat`, so its printed "NDRD" means the base library. Stopped for the angular-gradient defect, rerun as
`ff32_depth_data_angfix`, retired as `.bak_pre_merge_20261026`.

### Phase 18 - the hybrid side-chain placement defect: fix and rerun glpG (STARTED 2026-10-17, user)
Findings 4.17: the hybrid prep stored `placement_data` gathered per row but `layer_index` as the absolute row, so beads
sat at `rcf[li[li]]`. User 10-17: "fix the bug and rerun the affected simulations". The layout is upside_config's (full
86-row table, absolute row; engine unchanged); only the two `placement_data` datasets are repaired, in the seeds too
(`popepopg_REMD_mdw2/seeds/`, backups `.bak_pre_placefix_20261017`). Fixed in `py/martini_prepare_system_lib.py`
(`load_sidechain_rotamer_payload`) and its cluster copies (`checks/placefix_20261017/`); all 10 chains rerun.
7. [x] TM4 over blocks 1-5 of ff3.0's four chains (11-04, 1.35): frays in 79ALA backgrounds, holds in 79HIS.

### Phase 19 - a second native-state panel from mdCATH (DONE 2026-10-17, user)
User 10-17: "find something new into the validation set". 89 mdCATH domains (`ff3_selection/mdcath_candidates/`,
rules in its README; 1gqoB00 excluded), dt 0.009, panel in `ff3_selection/{domains,aa,runs}_mdcath/`. The reference is
mdCATH's 320 K, so only paired comparisons between Upside force fields hold. Result (1.21): no-BP folds 0.264 against
0.365 (-0.101 [-0.155, -0.051], Wilcoxon p 7e-5); ff_2.1 keeps the probabilistic side chain.

### Phase 20 - audit the no-BP training protocol, then close the branch (STARTED 2026-10-18, user)
Closed. The read-only audit (1.21 "Audit") found the protocol correct and the shared angular-gradient defect (3.12);
no-BP and its control were then trained to their fixed points (Phases 21, 25).

### Phase 21 - fix the angular-gradient defect and retrain what it touches (STARTED 2026-10-18, user)
User 10-18: "fix the issue and continue training if needed. also check if other on-going training also have the
defect, resolve them as well. re-run the validations if necessary." Fixed in `src/interaction_graph.h` (3.12): the
[t2,t1] derivative is evaluated at p[t2,t1] with elements exchanged; only the pair term's angular entries change. The
trainer's uniform 2x on pair coefficients stays. Installed in `$P` 10-18 (`checks/angfix_20261018/`); ff3.2 and ff3.1
rerun from step 0 (`*_angfix`). ff3.0 and ff2.1 were trained with the defect and are not retrained unless the user
asks. Validations: `mdc_nobp_03` 0.241 against `mdc_ctrl_03` 0.353, p 1e-5 (1.21); the reruns' epoch-end panels in
1.37 (Phase 27 item 5).

### Phase 22 - why de novo folding fails on large proteins (STARTED 2026-10-19, user)
User 10-19, with the hypothesis that folding is co-translational (S. Fried: about a third of E. coli proteins do not
refold in vitro). Training proteins are 50-150 residues.
- Items 1-7 (11e): on 2LZM, 2RN2, 1YOB and the 1ENH control at T 0.80, compact non-native globules sit 150-180 E_up
  above native and vectorial growth equals bulk; no coil folds at T 0.88 or 0.95.
- Item 8: `environment_coverage_hb`'s covering-residue types fixed (user 10-19: "Fix the bug"; 3.13). Old files run
  bitwise as master; ff_2.1 and every training so far ran with the defect.
- Item 9: findings and proposal in `upside3.md`.
**Review.** The failure is search into compact misfolds ranked above the native. Proposed for the user: misfolds as
ConDiv negatives, training past 150 residues, replica exchange for large benchmarks. Not measured (needs replica
exchange): the globules' free energy against the native's.

### Phase 23 - plan Upside 3 (STARTED 2026-10-19, user)
User 10-19: five goals (a whole-repo debug, unit alignment, new parameters after the side-chain verdict, large proteins,
GPU with one force field for both backends); plan in `upside3.md` (units 3: A+ recommended, reduced units inside,
standard units at every input and output). Decided 10-19: Upside 3 is a new release; each fix is proven correct, none is
measured against ff2.1 or master. Decided 10-29: the GPU "should produce the same results as the current ffs, without
retraining or training another version of ff" (`upside3.md` 10.2).
4. [ ] The user's decisions (`upside3.md` 11); the audit is Phase 24.
5. [ ] **Training terms for HDX, then large proteins, then IDRs** (user 10-28, that priority; `upside3.md` 8.2): added to
   ConDiv's contrast from the engine's per-frame dV/da; the energy stays spline tables.
   - [x] H1 (5.7): the pipeline reproduces Peng's FF2 on ubiquitin; ff3.0's ubiquitin melts ~0.06 T_up below ff2.1's.
   - [ ] H2-H5 (`upside3.md` 8.2; baselines 8.3.5, 8.4.6). H2 reads ff3.2's ubiquitin Peng arms (replicas kept until
     read; ff3.1 has none); H3, H4 need new runs or data; H5 waits on them and the temperature mapping (6.3, 11 item 9).
6. [x] `upside3.md` restructured into one ordered design (user 10-29: "make it logical and ordered, and fill in the gap
   between steps"): stages S1-S7 and track G; labels H1-H5, L1-L6, B0-B2, I1-I3; proposals for the user in section 11.

### Phase 24 - Upside 3 audit: find and fix every bug (STARTED 2026-10-19, user)
User 10-19: "the fix only goes into upside 3. You can modify on current branch (martini-dev) as this will be the 'upside
3'. Later in the stage we should make it refuse to run ff2.1 (not yet ...)." Code concise, in master's style (never
example 00's). Method `upside3.md` 4.2; defect ledger findings 3.14.

**Resume here ("continue upside3 progress"; state 2026-10-22, item 2b to 11-02).** Working files are in the gitignored
`scratchpad/upside3_audit/`. Open, in order: item 2b (glpG's TM4 HDX readout; the cause of the Peng de novo gap), then
stage S2 (`upside3.md` section 3), then the open points of item 2c, item 5's remaining user decisions and the starting
membrane below. Refusing ff2.1 is S7, at release (`upside3.md` 9.3); until then ff2.1 stays usable (user 10-22: "keep
ff2.1 useable for now").
1. [x] `obj/` holds every fix to A231 (earlier binaries `obj/*.bak_a<N>`). Baselines `w56_obj.npz` on `fixtures_w21`
   (older fixture sets are refused in part) and `h53_obj.npz` on `fixtures_hybrid_w6`.
2. [x] Pass 2: all 18 P1 and 7 P2 units reviewed twice (`pass2/<unit>/report.md`); fixes A108-A225 in the ledger.
   Decided for the user 10-22: torch replaced by closed-form numpy gradients (one OpenMP runtime per process); the 86
   dead `rotscalar` coordinates removed, so older checkpoints do not resume in a newer tree (remote_jobs.md 0b).
2a. [x] Closing criteria (`upside3.md` 4.3) met 10-22 (`closing/`): invariance; node_fd on 30 configs; ASan + UBSan
   clean; registry 44 of 50 node types matched (the 6 others named in `pass2/registry/report.md`).
2b. [ ] Validation of the debug on midway2 (user 10-22: "fix D9 with (a). submit Peng 16 validation protein with ff2.1
   and glpG hybrid simulation with ff2.1, on midway2, as a validation for our entire debug"); runs finished 11-02
   (remote_jobs.md §1 line 3).
   1. [x] D9 by design (a), A231: a required per-element `sequence_id`, the exclusion key of sequence-distance nodes.
   2. [x] The Upside 3 tree `/beagle3/trsosnic/yinhan/upside3` with `env_upside3.sh` (CLAUDE.md "Shared Upside
      Deployment"), separate because running campaigns read the shared deployment.
   3. [ ] Peng: 16 proteins x {native, denovo} by `ff3_benchmark/bench_run.py`'s protocol, ff_2.1, in
      `/beagle3/trsosnic/yinhan/upside3_validation/peng/`, against the released-ff2.1 arms on the pre-audit binary.
      Scored (3.15): native level with Upside 2 (+0.012 [-0.001, +0.028]); de novo lower, -0.030 [-0.049, -0.014],
      p 0.004, in 14 of 16. Seed replicates (`peng_seeds/score/seed_spread.py`): top7 -0.087 +- 0.031, beyond its seed
      spread; alpha3d -0.086 +- 0.064, within it. Open: the gap's cause is unproven.
   4. [ ] glpG-RKRK-79HIS through `example/16.MARTINI/run.py`, rewritten for Upside 3 (A232; user 10-22: "the job
      scripts should also be updated to support it"): the prep as a job, then 4 REMD blocks of 48 replicas on T
      0.70-0.90, each stopped at `--time-limit` and queueing the next; `run_sim_1afo_full.sh` sources the Upside 3 tree
      (A233); the campaign's `run_remd.py` stays Upside 2. Read (3.15): ff2.1 loses TM4 already in prep stage 7.0 and
      over 4 blocks (DSSP 0.44 to 0.05; Known Errors); ff3.0 holds it (0.85, 0.82, 0.85). Open: TM4's protein
      protection at 298 K (`pp_fail`, dG under PS_protein) with HDX through the fixed analysis code (A61), Phase 16's
      follow-up; it waits on the user's choice of force field.
2c. [x] Protein harness rerun on HEAD (Mac Studio, 10-29): regress 0 of 4064 arrays moved; invariance PASS; index
   oracle clean after A237 (`upside3.md` 11 item 15); the hybrid fixtures are MacBook-only, not rerun. Open from the
   build review (`pass2/build/report.md`): U1, the cluster binaries set flush-to-zero and denormals-are-zero in every
   process that loads the library (`set_fast_math`; remote_jobs.md 0b); U2, `sse2neon.h` is an unpinned Homebrew header
   whose defaults set the Mac's `_mm_rcp_ps` accuracy. B9: `.devcontainer/` deleted (A213); a container is written when
   there is a runtime to test it on. Performance, after correctness work: U4, the g-JF round evaluates the forces once
   more than needed (about 20% of a hybrid's cost; skipping it needs proof that nothing moved the coordinates:
   barostat, rigid fit, MC, exchange).
3. [x] glpG protocol (8b): the gate measures production's steps 15,000-20,000 (A126, user 10-21 option (a)); `run.py`
   starts REMD from the gated production's last frame.
4. [x] The open fixes of 10-21 (A103-A125) and D9 (A231), in the ledger and `obj/`.
5. Decided 10-21 (user: "make decisions for me, do whatever test you need to"; evidence in each ledger row):
   1. `membranelateral_potential` deleted (A105): an xy force with no energy, its forces not summing to zero. A
      lateral-pressure term would be a new energy, the integral of P(z) A(z) dz over the cross-section (`upside3.md` 8.5).
   2. The rotamer-library generators deleted (A104); master keeps them as provenance.
   3. Chain breaks (A106): a reused single-chain input directory now fails loudly; re-run the converter with
      `--record-chain-breaks`.
   4. Insertion codes refused by `PDB_to_initial_structure.py` with a request to renumber (A107).
   5. `--secstr-bias` (A155; user 10-22: "make decision for me"): one periodic phi window for both basins and psi windows
      of the same form, each the original 10 degree edge sigmoids summed over periodic images.
   6. Decided by the user 10-22 (all four as recommended), with backbone bead types by DSSP (user: "Use DSSP"; A191):
      the side-chain/environment table rebuilt from ideal-geometry heavy atoms by martinize's martini22 centres at
      0.8647 T_up (A192; `martini.h5` md5 7496dd90, old `martini.h5.bak_pre_martinize_beads_20261022`); dead content
      deleted (A189); ion count from the P-P thickness (A190). Live cluster hybrid files are re-prepared before Upside 3
      runs them (remote_jobs.md 0b).
   Still with the user: `upside3.md` 11.
6. [x] Git is the user's; `tests/` and `example/15.SpatialTransformation/calc_rmsd.py` are committed (checked 12-13).

**Revised decisions** (CLAUDE.md Development Rules, 10-19): martini-dev is Upside 3 and master is not changed; ff2.1
runs for development until refusal; the harness is `tests/`, its outputs in `scratchpad/upside3_audit/`.

**Harness and pass 1 (10-19 to 10-21).** `tests/` (`fixtures.py`, `node_fd.py`, `regress.py`, `line_integral.py`,
`invariance.py`, `index_oracle.py`, `registry.py`; `upside3.md` 4.2); sanitizer build
`scratchpad/upside3_audit/build_asan`. Pass 1 fixed A1-A101; kept on purpose: the H-bond 3.5 A cutoff (3.14). Hybrid prep (A70-A73, A102, A126): every MD stage at dry-MARTINI's Langevin
friction (mass / 4 ps); per-lipid diffusion targets (user 10-20) in `LIPID_LATERAL_DIFFUSION_UM2_S`: DOPC 11.5, POPE
8.6, POPG 11.5 um^2/s (2.5); ions keep the DOPC clock for now.
**Starting membrane** (8, 8b): the prep's box jump is the overlapped leaflets separating, as in GROMACS; no engine
defect. Decision: the prep starts from a GROMACS-equilibrated membrane of the same potential. From it
(`scratchpad/bilayer_ref/upside_from_gmx_eq/`) Upside holds DOPC; POPE/POPG ends 1.3% smaller and 0.4 A thicker, still
drifting at 0.73 ns. Open: [ ] a longer POPE/POPG run to settle the 1.3%; [ ] equilibrated membranes as the prep input.

### Phase 25 - are the finished force fields done training; the side-chain verdict (DONE 2026-10-20, user)
User 10-20: "check if the finished ffs needs no more trainings (converge, etc)". By the gate's rule the released and
finished force fields need no further training, and the angular defect left no detectable pull (1.21, 1.36). Reported
exceptions: ff_3.0_gdepth's glycine alpha_L depth drifts +0.015 nats a round; no-BP's ~110 angular coefficients are not
at a fixed point. Verdict: the deterministic side chain folds 0.241 against 0.353 on 89 held-out domains; the choice
for Upside 3 is the user's.

### Phase 26 - the side-chain comparison on one metric, TM-score (DONE 2026-10-21, user)
User 10-21: "I prefer to use a single metric (TM score?) for all tests". TM as Peng's benchmark scores it
(`ff3_benchmark/scoring/tmscore.py`; per domain, 4 seeds pooled; `checks/converge_20261020/tm_panel.py`). No-BP minus
control (1.21): mdCATH -0.034 (p 7e-8), 44 domains -0.026 (p 0.007), Peng natives -0.029 (p 0.18), de novo +0.010
(p 0.49).

### Phase 27 - released ff2.1 on the same three tests (STARTED 2026-10-21, user)
User 10-21: "run validation with released ff2.1 so we know if we should keep ff2.1 or not". Files
`ff3_selection/params/ff21_released`; each test's own protocol, dt 0.009 (`checks/ff21_released_20261021/`).
1. [x] Panels `mdc_ff21_released` and `p44_ff21_released`.
2. [x] Mean TM, released ff2.1 / control / no-BP: 44 domains 0.681 / 0.650 / 0.623 (1.37); mdCATH 0.727 / 0.702 / 0.667.
3. [x] Peng (`peng_ff21.txt`), bottom-rung mean TM, released / ctrl38 / no-BP: native 0.552 / 0.486 / 0.457, de novo
   0.427 / 0.299 / 0.309 (Peng's FF2 0.55, 0.42).
4. [x] Every run of this workflow folds 0.13-0.23 less than `ff21_released`, most of it in epoch 0 (1.37).
5. [x] The same with the epoch-end panels and Peng's arms of ff_3.0_gdepth and ff_3.1_depth_data: findings 1.37.
6. [ ] Review: keep ff2.1, or a retrained force field, by the three tests.

### Phase 28 - is retraining's folding loss a workflow defect (STARTED 2026-10-21, user)
User 10-21: "is this a defect in our training workflow? can you fix it?" Rule: attribute before fixing; no workflow
change without the user (every candidate fix departs from the FF2 workflow, 10.17); a port defect against the SI is
fixed directly. Found (1.37): no single file restores folding (side-chain table +0.089, backbone burial +0.081, H-bond
+0.068, together about all of the 0.225 lost); no port defect; the loss holds at dt 0.009; every run from ff2.1 is a
second budget on top of FF2's (1.23). Depth runs ended at their starting maps because each depth's prior balances the
data, while glycine's pull is consistent only pooled (1.34). Item 5's fix options were answered by Phase 29.

### Phase 29 - ff3.1.1 and ff3.2.1: the depth training with a pooled prior (STARTED 2026-10-21, user)
User 10-21: "apply the fix and train ff3.1.1 and ff3.2.1". Mode `pooled` of `training/ff31/rama_basin.py`: c_mb =
q_X(m),b + d_mb, a shared offset per central residue (rule 1.8; width 0.5 by cross-validation, 1.34) plus the map's
deviation. **Revised decision (10-21 13:40, user: "besides rama map not moving bug, try to resolve the accuracy lost bug
as well in this run"):** every Adam group held at ff2.1 (`checks/ff311_20261021/freeze_groups.py`), only the depths
train: ff3.1.1 from NDRD, ff3.2.1 from ff3.0's map (`ff311_depths_only`, `ff321_depths_only`). At step 76 (1.34) the
glycine alpha_L gap went 0.517 to 0.179; continued in Phase 30.

### Phase 30 - merge ff3.1.1 and ff3.2.1 into ff3.1 and validate it (STARTED 2026-10-23, user)
Closed; the merge was replaced 10-31 (Phase 37). User 10-23: "train 3.1.1 and 3.2.1 further until they agree, then we
can merge them into one (overwrite 3.1) and run validation on it".
1. [x] Both runs continued to step 114.
2. [x] Agreement read 10-26: glycine's shared-offset gap met (0.072 against 0.084), the map rule not (0.092), short by
   ff3.0's fixed +0.063 shift (1.34); user 10-26: "merge into ff3.1 now".
3. [x] Released 10-26 as `ff_3.1` (mean of the two runs' offsets; rama.dat `5b66c78a`, other five ff_2.1's).
4. [x] Validation: panels level with released ff2.1 (mean TM +0.006 [-0.001, +0.012] on 44 domains, +0.005 [-0.001,
   +0.012] on mdCATH); glpG on Upside 3 loses TM4 in preparation (3.15). Its Peng arms were cancelled unscored 10-31
   (Phase 37 item 2).

### Phase 31 - glpG in a DDM micelle with ff3.1 on Upside 3 (STARTED 2026-10-26, user)
User 10-26: "setup a DMM simulation for glpG, which we did experiment on ... DMM should be single layer instead of
bilayer ... run it with ff3.1"; "you should implement the missing dihedral that is needed". Decisions: the single layer
is a micelle (a planar DDM layer's 11-14 A core cannot cover glpG's 28.2 A belt, 7.1); DDM is the official Martini 2
topology `martini_v2.0_DDM_01.itp` (md5 `0d587b39`), its head constraints as the file's `-DFLEXIBLE` bonds; the empty
SAXS micelle (aggregation number 135-155) cannot hold glpG's belt, a 16 A tail annulus holds 150-200 DDM.
1. [x] `dihedral_spring` (3.14 A236), V = k (1 + cos(n phi - phi_s)), equal to GROMACS on 600 DDM dihedrals; built
   locally only (`obj_dihedral/`); the cluster's Upside 3 tree takes it at step 4. Owed with step 3: DDM in the
   hybrid's own integration (KE/1.5kT, bond lengths, dihedral distributions against GROMACS on the same complex).
2. [ ] The glpG-DDM complex by local self-assembly (user 10-26: "charmm-gui fails to build micelle this size. Let's
   build it locally"): GROMACS 2026.4 on the Mac with Upside's potential (8: RF eps_r 15, shifted LJ to 1.2 nm, `sd` at
   303.15 K), NVT, the prep's oriented CG glpG fixed, 200 DDM in a shell around its belt, run until the bound number and
   coverage stop changing, then free detergent removed (`scratchpad/ddm_micelle/`). The 200 ns run (7.5): all 200 bound,
   tails cover 95% of the belt, but maltose heads lie against the belt (A37, V41, V122, A190, V194, A197, M198, V201
   touched by heads only), unlike POPE/POPG; not yet used. DDM alone gives the SAXS micelle (7.5), so the arrangement to
   judge is the one Upside relaxes to (step 3).
3. [ ] The preparation's micelle path: today bilayer-only (`require_bilayer_lipids` refuses a single-tail detergent; the
   xy barostat, tiling and ion slab assume a bilayer). A micelle runs NVT; DDM needs its own measured diffusion target
   for the friction calibration; the belt solvation gate applies as it is.
4. [ ] glpG-DDM with ff3.1 on Upside 3: preparation and REMD, read as the POPE/POPG run (KE, C-N, DSSP per TM helix,
   TM4).

### Phase 32 - debug the ff3.1 training: does it recover ff3.0's glycine pair (STARTED 2026-10-27, user)
User 10-27: "I suspect there is a defect in our training ... assuming we did everything correct it should converge to a
correct rama map (ff3.0) for GLY". Test with a known answer: ff3.1.1 with glycine parameterised as ff3.0 (only its shared
alpha_R and alpha_L train), in two minibatch orders; pass if both pulls fall under |t| 2 for two epochs and the pair,
averaged over both runs' last two rounds, is within 0.1 of ff3.0's (alpha_R -0.107, alpha_L +0.517)
(`checks/ff31_debug_20261027/`).
1. [x] Built 10-27. 2. [x] Submitted to step 76.
3. [x] **Verdict 11-04: failed.** The pair reached aR +0.036, aL +0.397 (0.143 and 0.120 off); alpha_L still rises and
   is pulled, alpha_R has no pull. Cause not located; Phase 33's native-target defect is a candidate, unproven. Not rerun
   (decided 11-04 at the user's delegation, "decide for me what needs to be run"): on the fixed target ff3.2's glycine
   pair after round 3 is within 0.1 of ff3.0's (Phase 38 item 11); rerun only if it moves away.

### Phase 33 - fix the training's native target; ff3.1 retrained on it, and ff3.2 with every term trained (STARTED 2026-10-28, user)
User 10-28: "try a version with everything trainable, start with current ff3.1, call it ff3.2. Fix ff3.1 according to
your plan, still call it ff3.1 ...". **The defect** (1.34): ConDiv's native replica (weak distance restraint, ~1 A RMSD)
holds the fold but not the backbone dihedrals (own-basin occupancy 0.98 for alpha_R down to 0.49 for glycine beta' and
0.004 for non-glycine beta'), so where it leaves the native a depth's gap need not close and its offset drifts. **The
fix:** the native replica alone also holds each phi and psi by a periodic harmonic spring, width 20 deg at T0 (k = T0 /
sigma^2); every <dV/da> is still evaluated under the free Hamiltonian (`ConDiv.py` `add_native_rama_restraint`, md5
`54383004`). From the merged ff3.1: `ff31_nativefix` holds every Adam group, `ff32_nativefix` trains them
(`checks/ff31_fix_20261028/`).
1-3. [x] Restraint checked, built and submitted 10-28.
4. [x] Step-0 gate (glycine beta' natives at least 0.75): FAIL, out of reach: 0.656 / 0.660 against a 20 deg spring's
   ceiling of 0.726 (1.34). User 10-28 "proceed with your best decision": both continue; the threshold is not changed.
5. **ff3.2 has priority over ff3.1** on every scheduling or reading conflict (user 10-28, after Jumper's and Peng's
   statements that ConDiv trains all interaction parameters jointly: Jumper thesis p. 42-43, 65-66; Peng 2022 p. 551,
   SI p. 3).
6. [x] Rounds read (1.34). ff3.2 reached ff3.0's glycine pair in round 1 and settled by step 95 at -ln(P_aL / P_aR)
   -0.439 (ff3.0 -0.598); its H-bond margin fell under the +0.10 line (user 10-28 "proceed with your suggestion":
   training continued); the gate failed at 76 on `dhb` alone, passed at 95. ff3.1 (user 10-31: "Check the basin depth
   difference for alpha l and r in GLY for ff3.1") settled at step 76 at -0.545; round 4 md5 `7693f10a`.
7. [x] ff3.2's epoch-end panels (`n32_EE`; 1.37): at epoch 4 -0.169 [-0.215, -0.126] against released ff2.1, level
   with the earlier all-term runs; the fix does not cure epoch 0's loss.
8. [x] ff3.2 extended to step 95 (user 10-30: "Go ahead and continue training ff3.2"). Rule fixed 10-30: full
   validation only if the last panel is level with released ff2.1. `n32_04` is not, so ff3.2 stopped 10-31 (1.37).
9. [x] What is wrong in ff3.2's folding (user 10-31: "Check what is wrong in ff3.2 that fails to fold protein"; 1.37
   "What the loss is"; `checks/ff32_fold_20261031/`): every non-native state gets cheaper relative to the native
   (unfolded frames by 12.8 E_up on the 16 Peng proteins), about half through the two scalars the DSE moves, the rest
   through the side-chain tables; no code defect (A193's SARW fix is missing from this run's trainer); no temperature
   compensates it.
   [ ] The causal test, for the user to decide (departs from the SI's lambda only as a diagnostic): one epoch from ff2.1
   at lambda 0 against `c9_00` (0.390), judged by the 44-domain panel and `peng_full.py`'s unfolded shift. If lambda 0
   keeps ff2.1's folding, the DSE's weight is the cause.

### Phase 34 - disordered regions in Upside 3: how accurate, and what could improve them (STARTED 2026-10-28, user)
Status only; the record and its "Resume here" are `upside3.md` 8.4 and section 12 (user 10-28: "record this ... I will
work on it later in another session"). Decided by the user 10-28: no explicit electrostatic term (the trained terms
already carry it); salt dependence is outside the model.
1. [x] Literature and the SAXS panel (`scratchpad/idp_20261028/lit/`).
2. [x] B0: ff2.1 and ff3.1 are both 11-15% too compact, collapse ACTR and A1-LCD and leave Cv78 too expanded. Routing:
   I1 with variants; I2 not indicated; I3 undecided.
3. [ ] B1 (ACTR at 298 K, about 30 min on the Mac) and B2 (longer sampling or REMD; the user's choice), as in 4.2's Steps.
4. [ ] I1-I3, in the user's order (`upside3.md` 8.1), on the user's word.

### Phase 35 - Upside 3 on the GPU (track G; STARTED 2026-10-29, COMPLETE 2026-11-06, user)
User 10-29: "start implementing GPU for upside3. The target is to be able to use GPU to run simulations with CPU trained
ffs, without any additional training or modifications. You can add GPU support for hybrid as well. The target GPU to use
is the GPU partition on midway2 and midway3, and on similar clusters"; tests on midway2 `gpu2` and midway3 `gpu` only.
Standard `upside3.md` 10.2; design 10.3 and `~/.claude/plans/swift-roaming-floyd.md`: the CPU engine stays the reference
and host; one batch is every system of a process; the potentials' math is shared through `UPSIDE_HD`, loops per backend;
the device files also compile as C++ (host backend) for tests on the Mac; 64-bit fixed-point accumulation; one CUDA 11.5
binary from midway2 for K80 to A100.

**Complete 2026-11-06** (user: "hybrid preparation can be on CPU. Also modify the scripts in examples so they can run on
GPU on midway2 or midway3. After that you can mark upside3 GPU as complete"). By 10.2's ladder (findings 11g) the GPU
runs soluble proteins on ff2.1 and ff3.1, one protein or a batch of different proteins per process, with the CPU's
results; glpG's hybrid production REMD agrees with the CPU's; hybrid preparation, stage 7.1, rigid groups and the
barostat stay on the CPU. A config with an unported node (`Const3D`, `WallSpring_*`, membrane and restraint terms) is
refused by name. Speed: glpG's 48 replicas 850 tu an hour on a V100, 1,100 on an A100, against 60 on a 28-core broadwl
node; mdCATH batches 1.4-2.0 times a 28-core node.

**Resume here ("resume GPU jobs"; state 2026-11-06, Mac Studio).**
- Running: nothing (remote_jobs.md line 5).
- Code: HEAD `be8f652` as of 11-04 (g9b); device code in `src/device*.{h,cu}` and the ported nodes' `make_device`.
- GPU tree `/beagle3/trsosnic/yinhan/upside3_gpu`: `obj` = `obj_g9b` (upside md5 `959ee66d`), with `obj_g9a`
  (`e928f0fa`), `obj_g8a` and earlier builds beside it. `scratchpad/gpu_work/sync.sh` sends the tree; the tree's
  `build_gpu.sh TAG` builds on the midway2 login node. Before `sync.sh`, compare `scratchpad/gpu_work/configs` with the
  cluster's `checks/configs` by md5 (the cluster's hold the released ff3.1's and `glpg.stage_7.0.up`, which the Mac
  lacks); send single files by `scp`.
- Tools in the gitignored `scratchpad/gpu_work/` (11-02 state bundled in
  `/project/trsosnic/yinhan/checks/handoff_gpu_20261102/`): `build_home.sh` / `regress_home.sh` build and regress a copy
  of the tree (the repo's `obj/` lacks the device API; `dev16_home` is g9b, `dev15_home` g9a); `regress_hybrid.sh`;
  `hyb_dyn/pair.sh` (one hybrid trajectory on both engines); `make_subset.py` (`configs/`); `ff31_configs.py`;
  `deadzone_repro.py` (A239); `g0/` job scripts (`v1.sbatch`, `v2run.sbatch`, `v2cmp.sbatch`, `diag.sbatch`,
  `v3_run.py`, `v3.sbatch`, `v3_analyse.py`, `bitwise.sbatch`, `glpg_tm4.sh`); `mdc/` (source of the GPU tree's
  `checks/mdc/mdc_run.py`).
- Checks for any change: CPU changes by `regress_home.sh` against `dev14_record.npz` (4260 arrays; it replaced
  `dev12_record.npz`); device nodes by `tests/device_v1.py` on the host backend and on a GPU; a change meant to keep
  results by a bitwise `--gpu` trajectory (`g0/bitwise.sbatch`).
- Examples (11-06): `engine = "cpu"` or `"gpu"` in 01-05, 10-13 and 15 (06-09 use refused nodes); with `"gpu"` a job takes
  one task, 4 cores and one GPU of `gpu_partition` (QOS `gpu` on midway3, `gpu2` on midway2), or adds `--gpu` inside a
  GPU allocation. `example/16.MARTINI/run.py` has `cluster` (midway2 or midway3) so prep and REMD blocks run on one
  cluster. Checked only by stub runs; no example has run on a GPU node since the edit.
- Left, a deployment: the GPU code into the Upside 3 tree once its campaigns end (never while they run), then a rebuild
  on midway2 and `regress.py compare` against the tree's build.
- The hybrid's CPU validation (Phase 24 item 2b 4, Phase 37; remote_jobs.md line 3): the TM4 HDX readout waits on the
  user's choice of force field.

Items (all done; detail in findings 11g and `upside3.md` 10):
1. [x] G0 probe: one binary on K80 and V100, fixed-point sums bitwise.
2. [x] G1 infrastructure (`device.h`, `device_engine`, `upside --gpu`, `tests/device_v1.py`, CMake `UPSIDE_CUDA`).
3. [x] G2 bonded and backbone nodes and the device interaction graph. 4. [x] G3 placement, environment, coverage.
5. [x] G4 rotamer BP (`device_rotamer.cu`). 6. [x] V2 of 1ubq (`tests/device_dyn.py`) on K80 and V100.
7. [x] G6 the hybrid (`device_martini.cu`): CSR adjacency over the CPU's candidate table (revised 10-29); V2 found A239
   (the g-JF position update's force term rounded away; now x + b dt/m (p + dt/2 f + beta/2) on both engines). Rigid
   groups, the barostat and stage 7.1 not ported (user 11-06, "hybrid preparation can be on CPU").
8. [x] `hbond_energy`'s exact-zero skip removed (user 10-29: "fix the issue"; A238).
9. [x] G5 speed: `lanes_for`, `AccumLocal`, `slots_for`, warp-shuffle `block_scan`, fused BP passes, all bitwise.
10. [x] The ladder on g7b (user 10-30, "run them"): V1 on every GPU type; V2 of 1ubq by seeds; V3 at a tenth of each
    Peng native duration (user 10-30), Bonferroni 0.93 over 456 comparisons.
11. [x] The soluble rest (user 11-02: "continue the validation", "Soluble remainder"): V3's Q and Rg distributions pass;
    V1 at scale (16 Peng proteins x 10 frames, BP at 1e-3 and 1e-6) failed on g7b at weak H-bonds and passes on g8a
    after A240 (user 11-02: "fix the bug you find"; `log1pf`, `expm1f` in both engines); V2's energy drift passes, both
    engines gaining about 90 E_up per 1000 tu without the thermostat (cause not measured, Known Errors).
12. [x] (c) the production workflows on the GPU (user 11-02: "plan that, while still monitoring"): mixed batches (step
    1, g9a); `run.py`'s `remd_engine` and glpG's V1 (step 2); glpG V2 by seeds, Bonferroni 0.94 (step 3); glpG TM4 REMD
    agrees, its T 0.70 difference being which configurations occupy the cold rungs (step 4); mdCATH, 89 domains x 4 per
    force field: mean TM GPU - CPU ff2.1 -0.000 [-0.005, +0.005] p 0.86, ff3.1 +0.000 [-0.005, +0.006] p 0.91, with
    the host loop parallelised over systems (`main.cpp` `for_each_system`, build g9b) (step 5); reported 11-04 (step 6).

### Phase 36 - side-chain pair tables coarse-grained from an all-atom force field (STARTED 2026-10-29, user)
Status only; the record is `upside3.md` 7.4. User 10-29: derive the SC-SC spline table from an all-atom force field,
"like what we did in hybrid model", train only "the correction for this CG spline table"; "you need to make
corresponding change in hybrid spline table as well".
1. [x] Investigated (`scratchpad/sc_bottomup_20261029/`). Decided by the user 10-29: each side chain stays one CG bead,
   with more spline tables for orientation, never a second bead (10.43); the correction has the CG table's dimension.
2. [ ] BU1: the user's remaining choices (`upside3.md` 11 item 16): route, reference condition, threshold, stage.
3. [x] All-atom force field: DES-Amber with TIP4P-D, ff19SB/OPC second, checked in the pilot against salt-bridge,
   transfer and NMA-dimer data.
4. [x] The user's 10-29 points: buried contacts dominate, so two limits mixed by burial are proposed (10.44).
5. [x] The user's 10-30 points: sites cost +21-39% and one bead with a frame (F4) is more accurate (10.45), so one bead
   stays; F4 needs a fit with no false well (MET-LEU) and a second placement direction (BU3). W_water stays explicit.

### Phase 37 - deploy the fixed-target ff3.1 and validate it (STARTED 2026-10-31, user)
User 10-31: "Deploy ff3.1, run validations (Peng, glpG, and other tests we ran)". **Since 10-31 ff3.1 is
`ff31_nativefix` at step 76** (Phase 33 item 6); the merge is retired as `.bak_pre_nativefix_20261031`
(`checks/ff31_nativefix_release_20261031/`).
1. [x] Extracted: rama.dat md5 `7693f10a`; the other five files equal ff_2.1's, so released as ff_2.1's files.
2. [x] Released md5-verified to the four trees (`$P`, the shared Upside 2 deployment, the Upside 3 tree,
   `ff3_selection/params`) and the Mac repo, after cancelling the merge's running Peng chunks and collector; the merge's
   runs, scores and glpG directory moved aside with the same suffix.
3. [x] Validation submitted 10-31: panels `p44_ff31nf`, `mdc_ff31nf`, Peng's 32 arms, glpG on Upside 3.
4. [x] Read (1.34, 3.15): 44 domains fold 0.631 against released ff2.1's 0.603 (+0.028 [-0.004, +0.059]), mdCATH 0.515
   against 0.488 (+0.027 [+0.000, +0.053]); mean TM level. glpG keeps TM4 through preparation (DSSP 0.95; merge 0.36);
   REMD block 1 holds it at 0.74 at T 0.70, between ff3.0's 0.85 and the merge's 0.42. Peng's collector was cancelled
   11-13 at 23 of 32 scored (user 11-13: "cancel current ff3.1, 3.2 and 3.3 validations, since we know their training
   is flawed"), so `peng_ff31.txt` is never written.
### Phase 38 - fix the all-term training's folding loss, then continue ff3.2 (STARTED 2026-10-31, user)
User 10-31: "Fix the folding issue and continue working on ff3.2". The loss (findings 1.37 "What the loss is"): the
trained terms make every state away from the native cheaper, about half through the two scalars the DSE target moves.
Fix the cause in the training, never by a temperature or by freezing terms (Phase 33 item 9). Jobs: `remote_jobs.md`
only.

**Status (checked 12-13 against `remote_jobs.md` and Phase 41): no open action.** Every run here trained on the Upside
2 builds. The ff3.1-3.3 validations were cancelled 13:48 11-13 (user: "cancel current ff3.1, 3.2 and 3.3 validations,
since we know their training is flawed"); item 32's validation stopped 10:33 11-22 (Upside 2 cannot serve an Upside 3
verdict); the ff3.3 run dirs were deleted 11-30 (user: "ff3.3 did not work"). The work continues in Phase 41.

**Outcome.** The DSE target at the SI's lambda 0.3 carried about three quarters of the loss (Step 1). The rest, the
side-chain tables favouring the crystal (items 8-9), was answered by the native-basin wall (item 10) and persistent
free chains (item 12): ff3.2 `p57_09` beat released ff2.1 on the 44-domain panel and mdCATH but lost Peng's BBA,
the backbone burial scale falling to near 0 without the DSE (findings 1.39). Any continuation from released ff2.1 at
lambda 0.3 loses mean TM in its first epoch (the cliff); no trainer defect, sampling choice, start, rate, time step or
engine explains it (items 13, 15-18, 21), Peng's own trainer cliffs the same, and the user stopped the search 11-19
(item 30). Both ff3.3 lines from `ff_bba_32bbenv21` failed (items 24, 31, 32);
their trained side-chain file carries the BBA, BBL and accuracy loss (item 33). Methods set here: rules fixed before
the data; mean TM-score and Ca-RMSD in place of the folded fraction (item 19); a validation set chooses, a test set
judges once (item 23); BBA as the debug toggle, BBL a side check, glpG TM4 by the 0.645 rule (item 24).

- **Resume here (11-02/11-03 handoff; done).** 1. [x] Epoch 1 read (item 6); midway2-[0316-0327] excluded at the
  user's word 11-02 (busy cores at 1.2 GHz). 2. [x] The basin arm met (a) and (b) (item 10). 3. [x] Adopted by the user
  11-03 ("Ok. Proceed"): ff3.2 is `ff32_basin` trained on from step 19 to 76 (item 11), `ff32_dse0` to 76 as the
  comparison and fallback. 4. [x] Judged by item 10 (c) (item 11), then replaced by item 12.
- **Step 1, the causal test.** Two one-epoch arms built as `ff32_nativefix` (Phase 33 build.sh), one change each,
  against its epoch 0 `n32_00` (0.449 folded): `ff32_dse0` (dse_weight 0) and `ff32_sarwsi` (the SI's SARW, A193's
  fix). DSE off (`z32_00`) folds 0.575, +0.127 [+0.091, +0.163] over `n32_00` and -0.040 [-0.076, -0.007] under
  released ff2.1, unfolded shift +3.80 E_up (`n32_00` -11.9); the SI's SARW 0.446, level. The DSE target carries about
  three quarters of the loss, the SARW's backbone burial none (findings 1.37).
- **Step 2, the fix:** item 4.
- **Step 3, the remaining loss** (user 11-02: "find the source of the remaining loss and try to resolve it"): items
  8-10, `/project/trsosnic/yinhan/checks/ff32_rest_20261102/`.

1. [x] Step 1's arms built 10-31 (`/project/trsosnic/yinhan/checks/ff32_fix_20261031/`), each trainer one change from
   md5 `54383004`, initial checkpoints equal to `ff32_nativefix`'s.
2. [x] Submitted 10-31; each `after_training.sbatch` submits its panel (`z32_00`, `s32_00`) and `peng_full.sbatch`.
3. [x] Read 11-01 (`paired_npz.py`): the result under Step 1.
4. [x] **Step 2, decided by the user 11-01** ("Proceed to continue work on ff3.2. Double check it is training all
   parameters, not holding anything fixed"): ff3.2 is `ff32_dse0` continued, every term trained, the DSE target off (a
   departure from FF2's dual target, the user's); tags `z32_EE`. `ff32_nativefix` (`n32_EE`) stopped, the comparison.
5. [x] **Parameter check** (`checks/ff32_fix_20261031/params_check.txt`): every group the engine gives a gradient for
   trains and moved in epoch 0 (side-chain tables `rot`, rate 0.0125; environment centre, scale, sharpness, weights;
   the backbone burial scale; H-bond entries 0-3; the 14 sheet values; the Rama depth offsets, pooled). Held because
   the engine returns no derivative, as in FF2: the backbone burial centre, sharpness and H-bond weight (commented out
   in `BackboneSigmoidCoupling`), the coverage geometry (`param_deriv` "not implemented"), H-bond entries 4-11, the
   hydrophobe and rotamer bead positions. Basin offsets without 20 native sites stay at NDRD.
6. [x] **`ff32_dse0` from step 19 to 76, one epoch a link** (user 11-02, replacing the convergence gate). Each epoch:
   panel `z32_EE` (dt 0.015), `peng_full`, `rg_check_ff32_dse0.txt` (free-replica Rg against `ff31_nativefix`), read
   for folding against released ff2.1, the unfolded shift, the Rg ratio (unfolded chains must not keep compacting) and
   glycine's depths (`gly_depths.py`). `z32_01` 0.578 (-0.038 [-0.072, -0.005] under released ff2.1), the Rg check
   failing (0.957 of epoch 0's at T 1.1); `z32_02` 0.599, level. Replaced as ff3.2 by item 11.
7. [x] **The epoch rule**: step 76 unless an earlier epoch folds better at p < 0.05; a chosen epoch below released ff2.1
   is not deployed (Phase 33's rule), otherwise the full validation (mdCATH, Peng, glpG). Used in items 11 and 12.
   Glycine 11-02 (user: "check ff3.2 basin depth difference between GLY alpha L and R, and whether it keeps protein
   folded"): pooled alpha_L - alpha_R -1.064 -> -0.877 after round 1 (released ff3.1 -0.781); `z32_00`'s native-basin
   retention level with released ff2.1 in every class.
8. [x] **Where the remaining loss is** (findings 1.37 "The remaining loss"): tertiary, a directed change of the
   side-chain coverage and burial tables that favours the crystal over the thermal native and, as a side effect,
   compact non-native states no replica of the target presents (`decomp.py`, `decomp2.py`, `crystal_view.py`).
9. [x] **Causal** (`resets_z32_00.txt`): resetting the side-chain file (+0.054) or the burial (+0.041) each brings
   `z32_00` level with released ff2.1; the backbone burial reset costs -0.096; H-bond, sheet and library change nothing.
10. [x] **The fix: the native-basin restraint** (user 11-02, chosen over persistent free replicas and no change; a
    departure from FF2's restraint). The native-restrained replica is held in the native basin as the panel defines
    it, not at the crystal: a one-sided wall (the engine's pair `WallSpring`, `advanced_config` `pair_wall`) at 1.2 d0
    on every native CA contact (|i-j| >= 4, d0 < 8 A; `panel.py` `native_contacts`), zero inside and the old
    restraint's 1/3^2 outside, replacing the random backbone elastic network. The 20 deg phi/psi springs stay (they
    keep the glycine target and the chirality the distances cannot). Inside the basin the replica samples the free
    Hamiltonian, so the NSE becomes native basin against free ensemble, the gradient of log P(folded). Trainer
    `ConDiv_basin.py` (`0213050c`); arm `ff32_basin` (tag `w32_00`).
    - **Decision rule, fixed before any result** (user 11-02: "double check we are not forcing ff3.2 to produce the
      result we want. all edits should make sense, not just to twist parameter to generate results we want"). (a)
      Mechanism, independent of folding: the restrained replica leaves the crystal pin and stays in the basin, and the
      crystal's and the loose frames' advantage both shrink. (b) Folding on the 44 not lower than `z32_00`. Only both
      carry the arm on, as the user decides. No variant of the wall (1.2, 8 A, stiffness) is tried on any outcome; a
      failure is recorded, not tuned. (c) Whatever ff3.2 becomes is judged on mdCATH TM, Peng's TM and glpG's TM4
      against released ff2.1, never used to choose; the 44-domain panel's ff3.2 numbers are optimistic.
    - Read 03:05 11-03 (findings 1.37 "The fix"): (a) met, the restrained replica at 1.23-1.53 A (old 0.85-0.91), the
      crystal's advantage -1.76 E_up (`z32_00` -3.69); (b) met, folded 0.630 against 0.575 (+0.055 [+0.022, +0.091]),
      level with released ff2.1.
11. [x] **ff3.2 under the restraint: `ff32_basin` from step 19 to 76** (user 11-03). Folded `w32_00`-`02` 0.630 /
    0.633 / 0.674 against released ff2.1's 0.615, glycine alpha_L - alpha_R -0.774 by round 3 (released ff3.1 -0.781);
    but the loose gap (-0.40 to -1.20 E_up) and the hot chain's compaction (Rg 0.943 to 0.880 of `ff31_nativefix`'s)
    grew, states the contrast never contains because free replicas restart at the native (findings 1.37 "Why the two
    diagnostics grow"). User 11-04 chose no change ("proceed with your suggestion, but make sure the mistakes can be
    corrected later"): checkpoints, round libraries and trainer archived read-only in
    `checks/ff32_checkpoints_20261104/` (README with the arm recipe); nothing into `parameters/` before a validation
    passes. `w32_03` chosen 11-04 (`checks/ff32_epoch3_20261104/summary.txt`), 0.645, level with released ff2.1.
    Validation of `ff_3.2_w32_03`: mdCATH TM +0.012 [+0.006, +0.018]; glpG TM4 0.977; Peng (interim, 32 arms) level,
    -0.004 [-0.017, +0.009], losing BBA and the WW domain, the backbone burial scale having fallen -0.301 -> -0.136
    with nothing in the contrast to hold it (findings 1.39). Cleared 11-08 (user: "you can clear the previous version
    of ff3.2's validation"); readouts, panel `runs/w32_03` and TM series `converge_20261020/tm_runs/mdc_w32_03` kept.
12. [x] **ff3.2 with persistent free chains: `ff32_pcd57`, staged as `ff_3.2_p57_09`** (user 11-06: "fix the ff3.2,
    train it and re-do the validations"). Why: every free replica restarted at the native and the contrast takes its
    second half, so the free ensemble never held the non-native states the trained terms make cheaper, and nothing
    pushed them back up. Fix (first of the 11-04 fix list): persistent contrastive divergence (Tieleman 2008); the
    objective stays the free ensemble at T0, only its sampling changes. Each protein's 12 free replicas start from their
    own final frames of its previous visit (`<code>.free_final.npy`; a missing or mis-shaped file raises); epoch 0, the
    restrained and the SARW replicas start at the native. `checks/ff32_pcd_20261106/`.
    - **Revised before any data: 57 proteins a step, 80 steps** (Jumper's suggestion; findings 1.40: a step of 24 is
      1-16% signal). Driver `ConDiv_pcd57.py` (`c0277e8d`), tags `p57_EE`, 8 steps an epoch, 16-step links.
    - Rule (fixed 11-06): (a) free replica 1's median CA-RMSD higher in epoch 1 than epoch 0; (b) folding at step 80
      not below `w32_03`; item 7's epoch rule; (c) item 11's full validation. No variant tried on any outcome; the
      backbone burial scale is read, never set.
    - Result: (a) passes (2.414 to 2.736 A). `p57_09` folds 0.706, +0.091 [+0.041, +0.141] over released ff2.1 and
      +0.062 over `w32_03`. Against that, the loose gap widened every read epoch (to -2.085 E_up), and the backbone
      burial scale fell to -0.0176, a seventeenth of ff2.1's -0.301. The watch's flags, first read 11-07: the H-bond
      margin under +0.10 in epochs 1-4 (the user not told until then) and a STERIC FLAG (free non-glycine beta' +
      pPII' 0.0043 against 0.0042); trained on by the rule.
    - Validation (`checks/ff32_p57_validate_20261108/`): mdCATH TM +0.018 [+0.012, +0.025] over released ff2.1, above
      on every length and class subset; glpG TM4 0.773, its N-terminal turn 135-138 lost; Peng's first 6 arms each
      0.007-0.043 under released ff2.1. Cancelled 11-13 (Status); `peng_p57.txt` never written.
13. [x] **Why the DSE target costs folding** (user 11-09: "Diagnose the DSE first"; `checks/dse_diag_20261109/`,
    findings 1.41). The DSE path is the SI's; the cutoff, the SARW's backbone term, the wall and persistent chains are
    ruled out. The DSE per residue follows the unfolded frames' residual H-bonds h (p 1.5e-11), not their Rg. The
    three-visit run `dse_visits` gave verdict (c): h does not fall over visits, and the warmer replica alone balances
    under 0.3 (0.173 [0.042, 0.282]). Released ff2.1 balances the backbone term at lambda 0.12-0.24 under this trainer,
    so the DSE at 0.3 is the SI's objective acting on ff2.1's own unfolded ensemble; no trainer defect.
14. [x] **ff3.3: ff3.2 continued with the DSE raised 0.1 -> 0.2 -> 0.3, `ff33_ramp57`** (Peng 11-09, relayed: ff2.1
    used 0.3, did not start from scratch, may have used a smaller lambda in the middle; the user chose the schedule,
    start and name). `checks/ff33_ramp_20261109/`. From `p57_09`'s step 80: 0.1 in epochs 10-12, 0.2 in 13-15, 0.3 in
    16-19, tags `r33_EE`. The DSE's readout h (residual H-bonds of the unfolded state at Tm, 24 proteins, paired):
    ff3.2 +0.112 [+0.038, +0.194] over released ff2.1. The folding gate was dropped by the user 11-10, Peng's paper
    using no folded fraction ("Then we do not care about it at all. This means ff3.3 is still on the way, run its
    validation after the training"). `r33_13` (0.2) folded -0.159 under `p57_09`, its unfolded shift flipped negative
    on 16 of 16. Validation of `ff_3.3_r33_19` (`checks/ff33_validate_20261110/`): h -0.109 [-0.197, -0.028] against
    ff3.2, level with ff2.1 (the DSE brought the unfolded state back); mdCATH TM -0.006 [-0.013, +0.000] against
    released ff2.1, -0.025 against ff3.2; glpG TM4 0.555; Peng BBA native 0.366 (ff2.1 0.416). Cancelled 11-13 at 6
    of 32 Peng arms; redo item 25.
15. [x] **What else could cost ff3.3 its folding** (user 11-10: "Assume DSE is not the problem causing the folded ratio
    in ff3.2, try to find other cause"; `checks/ff33_cause_20261110/`). The resume is exact; the burial scale reversed
    at step 81, the first with the DSE. One-file resets on `r33_13`: only `p57_09`'s `bb_env.dat` restores (+0.135
    [+0.086, +0.189]); in TM (`checks/fold_vs_tm_20261110/reset_tm.txt`) the scale is the one resolved block, about
    60% of the loss; ff2.0's edit is not a cause. At ff2.1 the NSE pulls -47.68 and 0.3 DSE +104.65 on this scale
    (findings 1.17), so its balance is the difference to find.
16. [x] **Released ff2.1 need not be this objective's fixed point** (user 11-10: "since ff2.1 further trained also has
    this sharp drop, and we are sure DSE=0.3 in ff2.1, there has to be something else that cause this"). FF2 ran a
    fixed budget short of convergence (findings 1.36-1.37), and ff_2.0 -> ff_2.1 changed `environment.h5` alone. Each
    rule fixed before its data; none is the difference:
    - The edit: `ff20_released` folds level with ff2.1 and feels the same first-step push.
    - Sampling (48 proteins, every replica apart): ours balances the scale at lambda* +0.018 [-0.034, +0.071]; every
      variant (the SI's coldest replica, either bracketing replica, Peng's SARW, the SI's cutoff) +0.009 to +0.024; the
      native out of the swaps +0.070 [+0.012, +0.138].
    - The start (code review, findings 1.42: Peng's worker starts the SARW and the hottest free replica from a random
      coil, ours from the native): (a) the coil-start visit +0.053 [-0.001, +0.120]; (b) `ff21_coilstart`, one epoch:
      `cs_00` mean TM -0.044 [-0.058, -0.032] under released ff2.1, level with the control `c9_00_tr`.
    - (c) `ff21_jumperlr` (user: "try Jumper's learning rate"), every rate halved: `jl_00` -0.029 [-0.039, -0.019]
      under ff2.1, `jl_01` level with `c9_00_tr`: the rate sets only the speed.
    - Left: the anneal, the visit length, or FF2 stopping short of its fixed point.
17. [x] **Second review of the training code** (user 11-10): no new defect (findings 1.42 "Second review"); A29 and
    A30 are master's, so FF2's too. One difference left untested, the time step (item 18).
18. [x] **The time step's visit** (dt 0.015, a diagnosis only: it destroys about one free replica in 700
    protein-steps, findings 1.21): lambda* +0.088 [+0.036, +0.151], about a quarter of the gap to 0.3.
19. [x] **Does the folded-fraction drop show in Peng's and Jumper's metrics** (user 11-10: "the only metric we care
    about are Peng's and Jumper's metrices"). Yes: the control at step 37 (`ff_2.1_ctrl38`) on Peng's 16, native
    0.486 against released ff2.1's 0.552 (-0.066 [-0.135, -0.015]), de novo 0.299 against 0.427; on the 44, `c9_00_tr`
    mean TM -0.038 [-0.047, -0.030]. **The folded fraction is retired**; mean TM-score (`tm_panel.py`, Peng's scorer)
    and Ca-RMSD (`panel_rmsd.py`) replace it. References `ff21_released_tr` (0.682, 2.25 A) and `c9_00_tr` (0.644),
    TM series in `checks/fold_vs_tm_20261110/tm_runs/`.
20. [x] **Constrained DSE** (user 11-11; design and rule in `constrained_dse.md`): the DSE weight as the Lagrange
    multiplier of h <= h_target (ff2.1's), dual ascent from 0. Screen `ff21_dsecon` (`checks/dsecon_20261111/`):
    VERDICT partial; the constraint bound, `dc_00` -0.012 [-0.020, -0.004] under released ff2.1 and +0.026 over the
    control. No weight between about 0.05 and 0.3 holds ff2.1 in place (findings 1.43). A measurement only since item
    22.
21. [x] **The Upside that trained FF2 against ours** (user 11-11: "Since Peng were using upside2, you are suppose to
    use the upside version at that time to test it"). Every Phase 38 measurement ran on `$P`'s Upside 2 (findings 9v);
    Peng's engines are `share/pengxd/upside-v1.96` (2020-09) and `software/upside-ff2.0` (2021-08)
    (`checks/engine_parity_20261111/`). Static parity: the derivatives that set the balance (backbone burial 1e-7,
    H-bond 3e-7) equal Peng's; the larger differences are our deliberate fixes (findings 3.12). Item 16's visit on
    Peng's 2021 binary: the scale balances at +0.047 [+0.002, +0.100], wholly under 0.3; the engine is not the
    difference.
22. [x] **ff3.4: ff3.2 under the constrained DSE, `ff32_dsecon57`** (user 11-11: "if the training repair validation
    passes, we will use ff3.4 as the official version"). **Rejected by the user 17:50 11-11 as a parameter twist** ("so
    you are essentially just twisting lambda to get a result we want. What you really need to do is to fix the issue
    that caused the lambda misalign"; findings 10.58): the constraint meets a chosen h and leaves the cause in place.
    Cancelled and deleted (user: "delete ff3.4"); scripts in `checks/dsecon_k32_20261111/`.
23. [x] **Early stopping on a validation set, in TM-score and Ca-RMSD** (user 11-11: "i think the answer is most likely
    Peng stopped early by picking a model with best result ... we need to find a way to reliably do it, do make the
    model has best validation score (TM score and RMSD), without testing so many stopping points"). ff2.1 is a stopped
    point of FF2's path, not a balance point of 0.3 (findings 1.23). `checks/early_stop_20261111/` (`select_epoch.py`).
    - Three sets: training (the 456); validation, which chooses (the 44-domain native-start panel at dt 0.015, in TM
      and Ca-RMSD); test, which judges once (mdCATH 89 TM, Peng's 32 arms, glpG TM4). Validation numbers of the chosen
      checkpoint are optimistic and never reported as quality (findings 10.56).
    - Rule: at each epoch end, mean TM paired over the 44; choose the earliest checkpoint within one paired SE of the
      best seen, Ca-RMSD not worse than the best's by more than one SE; stop when two consecutive epochs lie more than
      two SE under the best, or at 76 steps.
    - Applied (user 11-11: "make sure we have a trained ff with lambda=0.3, with best ff performance possible"): ff3.3
      `r33_19` chosen, level with released ff2.1 (-0.003 [-0.011, +0.006]). An extension to step 192 (user: "maybe
      extend ff3.3 a bit, as the score is still rising") fired the rule at epochs 22-23, `r33_19` again; the second
      extension was not run. `ff34_lam03_57` (ff3.2's run from its start at 0.3) was cancelled the same night (user: "I
      don't care about ff3.4 now as it is not a proper fix").
    - **Proxy check** (findings 1.43): the panel predicts mdCATH (Spearman +0.98) and not Peng's native arms, where
      every ff3.x sits 0.009-0.016 under ff2.1; carried by small beta proteins (NuG2, protein G, WW, gpW, BBA) neither
      panel contains. Left for the user: whether to add such proteins to the validation set.
24. [x] **Which part of the force field fails BBA** (user 11-12: "I think it is because you only look at training. Look
    at the ff and check what part of ff fail it"; findings 10.59, 1.44; `checks/ff33_bba_20261112/`).
    - Step 1: the energy split toward all-helix spreads over four nodes. Steps 2 and 2b, one-file swaps on Peng's BBA
      native arm (restores if the cold replica's folded fraction, RMSD < 3 A at T 0.65, is above the midpoint of
      ff2.1's and ff3.3's): the Rama map's non-glycine rows; ff2.1's non-glycine rows restore ff3.3
      (`ff_bba_33nongly21` 0.518). Step 3, BBL: not decisive.
    - Step 4: `ff_bba_32bbenv21` (`p57_09` with ff2.1's `bb_env.dat`, scale -0.0176 -> -0.3014) restores BBA (0.656)
      and passes the BBL side check, Peng mean TM level with ff2.1.
    - Step 5. **TM4 rule**: glpG on Upside 3, block 1, T 0.70, DSSP alpha over 135-151; holds if the mean and the last
      quarter both exceed 0.645 (midpoint of ff2.1's 0.44 and ff3.0's 0.85). `33nongly21` holds (0.747 / 0.773; its
      BBA near the line, +0.6 block SE): ff3.3's glycine rows carry TM4. glpG's hybrid config has no implicit
      environment node, so `bb_env.dat` never enters it (findings 10.68).
    - **Decided 17:40 11-16** (user: "if you think ff3.3 is already good enough on BBL, keep it as a side check, and use
      BBA as the main debug toggle"): BBA decides; BBL is a side check against ff2.1 (fails at two block SE). Every BBA
      verdict carries its margin in its own block SE; within two is near the line and not built on until repeated.
      Fast loop: BBA's arm, then glpG TM4, then Peng's 16 once on the final candidate.
    - The trainer first (user 11-17: "Debug the trainer first"): the visit length is unresolved
      (`checks/visitlen_20261117/`); at `ff_bba_32bbenv21` the scale's push at 0.3 is not resolved (lambda* 0.363
      [0.254, 0.522], `checks/startprobe_20261117/`).
    - Peng's FF2 trainer, read 11-18 (findings 9x, `checks/peng_home_20261118/`): `upside-t2.00/test/ConDiv.py`
      (2020-12-11) shares our DSE sets, NSE and 76 steps; it differs in DSE weights (0.4, 0.8 on bbenve, rot, hb), the
      SARW (half side-chain burial, hottest rung, random start), rates (bbenve 0.01, dhb frozen), swaps and 4000 tu.
    - **`ff3x_bbenv21`** (user 11-17: "Build and start tonight"; `checks/ff3x_bbenv21_20261117/`): `ff33_sisarw57`'s
      trainer (`331eab3d`), 24 proteins a step, 76 steps, lambda 0.3, from `32bbenv21` with `p57_09`'s depths.
      **Success criterion** (user 01:16 11-19, who calls this run ff3.3: "As long as the ff3.3 is outperforming ff2.1
      in accuracy, while keep BBA, BBL, and TM4 stable, I don't care too much about the cliff drop"). **Checkpoint
      rule** (that README): test 1 the 44-domain panel against `ff21_released_tr`; tests 2-3 BBA and BBL arms against
      the start's; test 4 TM4. Test 1 fails at every checkpoint (mean TM 0.628-0.655 against 0.682) as the burial scale
      weakens from -0.3014 (-0.1918 at the end); tests 2-4 in item 32.
25. [x] **ff3.3 with the Rama map under the DSE: `ff33_dsemap57`** (user 11-13: "We should allow rama map in the DSE",
    findings 10.63; "restore the published rate. remove backbone angle restraint, and fix the temperature mismatch";
    `checks/ff33_dsemap_20261113/`); schedule (user 11-13) lambda 0 in epochs 10-11, then 0.1/0.2/0.3. Audit 11-14
    (findings 10.65): the SARW read the trained map, so the DSE's reference moved with the depths. Stopped at step
    144; fixed in item 26.
26. [x] **The SARW on ff2.1's map: `ff33_sarwfix57`** (user 11-14: "fix them and re-do the ff3.3 DSE training part";
    `checks/ff33_sarwfix_20261114/`). **Watch rule** (fixed before data, `monitor_sarwfix.py`): (1) health (no error
    line, a DSE target from at least 50 of 57, SARW ESS median at least 100 of 400); (2) the SARW's alpha_R moves at
    most 0.015 from epoch 12 in any epoch; (3) a panel is still wrong if it gains nothing resolved over the flawed run
    and loses resolved against ff3.2. Check 2 failed at epoch 14 (the SARW following `bbenve`, findings 10.65);
    panels within +-0.005 of item 25's; the unfolded shift flips at epoch 15 (lambda 0.2) in both. Stopped at 128.
27. [x] **The depths' exact derivative: `ff33_depthgrad57`** (user 11-15: "fix the bug and re-run ff3.3 lambda
    training"; findings 10.66; `checks/ff33_depthgrad_20261115/`). The bug: `rama_basin` took dV/dc on a coil map's
    basin depth as a fixed share (1/2, or 1 at a terminus) times the basin weight w_b; the engine's map is a mixture,
    so the derivative is R_coil(x) r_slot(x) (w_b(x) - <w_b>_map). The coil share is 0.62 in beta, so every depth row
    overstated beta about 1.6-fold and moved the update's fixed point, in every ff3.x run with trainable depths. Fix:
    exact per-residue derivative grids on the engine's periodic cubic spline (`rama_basin_depthgrad.py`). Reading
    note: `rama_rounds.txt`'s gap columns halve at round 13 without a physical change; compare rounds on `held_left`.
    No panel changed (none of `g33_EE - s33_EE` resolved): the bug was real but not the lambda-0.2 flip or the TM loss.
    Panel limits: dt 0.015 against training's 0.009, and intervals over domains only cannot resolve one epoch against
    another below a run's epoch scatter (0.672-0.689).
28. [x] **Which block turns the unfolded shift at lambda 0.2** (user 11-15: "Test it"; `checks/sc_block_20261115/`):
    node swaps on fixed frames reject the side-chain-rate lead. The backbone burial node carries most of the flip in
    all three runs (-7.79 of -10.36, -5.85 of -11.36, -8.05 of -10.52), its scale `bbenve` falling through zero under
    the DSE. Not tested: whether either block costs TM.
29. [x] **The SI's SARW: `ff33_sisarw57`** (user 11-15, "Ok. Proceed."; `checks/ff33_sisarw_20261115/`). The SARW's
    backbone burial term scaled to zero with its H-bond, side-chain burial and rotamer terms, as the SI ("without
    H-bonds, side chain and solvation terms"), master and the repo's trainer have it (findings 3.14 A193, user 10-22
    "Follow the SI"); driver `4aa5c842`. The reference holds, but `b33_15` still flips (14 of 16 negative): the lead
    is rejected (findings 10.65), `bbenve`'s DSE push coming from the SARW being more exposed than the unfolded state.
    Stopped at step 130 (user 11-16: "Stop now"); the trainer is `ff3x_bbenv21`'s base.
30. [x] **ff2.1 continued by Peng's own trainer: `ff21_peng`** (user 11-18: "check Peng's setting on ff2.1 continued
    training, to see if it still cliff down on a further training"; findings 9x). His 2020-12 file
    (`ConDiv_t2.00_20201211.py`) on his Python 2 and `upside-v1.96`, frozen in `checks/peng_ff21_20261118/`, four
    changes only (his run script's 24 a step, paths, an srun log flag), from released ff2.1. Purpose (user 11-18): "we
    care about finding the source of 'cliff down' of accuracy for first step after ff2.1. Once we find that, we can
    resolve the issue in current ff3.3 trainer, even if that means we start using Peng's trainer and debug it and
    re-run everything." **Verdict (b), cliff**
    (`pg_read_00.txt`, rule fixed before data): `pg_00` -0.040 [-0.054, -0.027] under released ff2.1, level with
    `c9_00_tr`. Peng's trainer cliffs as ours does; the cliff lies in what both share. User 01:16 11-19: "I would
    assume Peng was trying out lambda and picked a best result ... I don't care too much about the cliff drop": the
    search stops; chain cancelled.
31. [x] **A second ff3.3 line at Peng's settings: `ff3p_bbenv21`** (user 11-19: "use Peng's original settings (steps
    and others), and start from ff3.2 where it makes BBA, BBL and TM4 correct"; "Make rama map trainable, and script
    should based on our version, but training setting should be the same as Peng's"; `checks/ff3p_bbenv21_20261119/`,
    tags `xp_EE`). `ff3x_bbenv21`'s trainer and start with Peng's weights, rates, regulariser (100 times ours), 4000 tu,
    ladder, native elastic network, native starts, re-dealt minibatches, free-only swaps and SARW. Kept from ours, each
    a measured defect or a forbidden guard in his: dt 0.009, exact reweighting, no DSE-dropping guard, the SARW from
    the native on ff2.1's map. Test 1 fails at every checkpoint (`xp_00`-`xp_03` -0.039 to -0.064 mean TM).
32. [x] **Full validation of both lines' last checkpoints** (user 11-20: "run the full validation for both. put BBA, BBL
    and TM4 at top so we read their results first"): `ff_3.3_x3_03`, `ff_3.3_xp_03`; `checks/ff33_fullval_20261120/`,
    TM4 reads `checks/ff33_bbabbl_20261121/tm4/`. Tests 2-4 (BBA / BBL / TM4; start 0.656 / 0.223 / 0.773):
    - ff3.x: BBA holds only at `x3_00` (0.699, then 0.013-0.189); BBL fails at every checkpoint (0.066 to 0.005); TM4
      holds only at `x3_02` (0.788). `x3_03` fails all four.
    - Peng's line: BBA and BBL hold at `xp_01` and `xp_02` (0.622 / 0.300, 0.819 / 0.543) and fail at `xp_00`, `xp_03`;
      TM4 holds only at `xp_03` (0.836). One TM4 run each gives no noise estimate.
    - h holds for both; mdCATH TM against released ff2.1 fails for both, `x3_03` -0.033 [-0.043, -0.023], `xp_03`
      -0.059 [-0.070, -0.049]. The rest stopped 11-22 (Status).
33. [x] **Why both ff3.3 lines lose BBA and BBL** (user 11-21: "Check why BBA and BBL fails and if we could improve ff
    design or training process"; `checks/ff33_bbabbl_20261121/`, findings 1.46). Item 24's method; the swap arm
    decides. The user chose swaps (1)-(3) 11-21, declining the averaged run.
    - Splits rank the side-chain file first in all nine (the prediction, backbone burial, was wrong). Swaps (final
      15:15 11-22): the start's `sidechain.h5` in `x3_03` restores BBA (0.432) and BBL (0.767), `x3_03`'s in the start
      loses both, the start's in `xp_03` restores both. The file is necessary and sufficient for the ff3.x line's BBL
      loss and necessary for Peng's line's.
    - Accuracy: the start's side-chain file adds +0.042 [+0.030, +0.058] mean TM to `x3_03` (then level with released
      ff2.1) and +0.047 to `xp_03`: the trained side-chain moves cost 0.04-0.05 TM. A frozen-side-chain run is so
      expected to avoid the loss, not to beat ff2.1.
    - TM4: TM4's glycines lose about 40% of the start's alpha_R preference. Swaps into `x3_03`: the start's
      `rama.dat` (0.795 / 0.743) or `hbond.h5` (0.858 / 0.903) restores TM4; the pair table (0.626 / 0.428) and
      `rama.dat` with `sheet` (0.668 / 0.624, near the line) do not: every trained array carries part, the H-bond file
      the most. The Upside 3 retrain (Phase 41) holds the side chains in its first
      epoch and trains them 10x slower after.
### Phase 39 - the most-probable-state side chain: BP picks one state per residue (STARTED 2026-11-03, user)
Outcome: done. On both panels the arm folds level with full BP and above the fixed-state arm; Peng's benchmark reads
it level with both. Mode checks: findings 1.38.

User 11-03, the PI's request: keep only each residue's most probable BP state and retrain. Design delegated ("decide
them for me, and go ahead and implement and deploy it"); the engine change must not be git-committable: it lives only
in `scratchpad/bpmax_20261103/` (git-ignored) and the tree `/project/trsosnic/yinhan/upside2-md-bpmax`. Each residue
takes s* = argmax of its node marginal (per residue, not max-product BP's joint MAP); E is the raw 1-body and pair
energy of the chosen states, sensitivities 1 for them and 0 otherwise. Run `ff21_bpmax_dt009` repeats
`ff21_ctrl_dt009` / `ff21_nobp_dt009` with their engine history (user 11-03: "the program should be the same state as
the other tests"; steps 0-37 on `obj_preangfix`, 38 on `obj_angfix`).

1-4b. [x] Patch (`rotamer_bpmax.patch`, Upside 2's `rotamer.cpp`) and checks (findings 1.38): BP mode bitwise the stock
   build; max mode runs 0.8-2.4% hot under the thermostat, NVE drift 8-40x BP's, a property of the model.
4c. [x] Step 76 reached 11-05 (24 of 24 proteins every step); gate CONVERGED, smallest p 0.033.
5. [x] Panels at the fixed point, dt 0.009 (`/project/trsosnic/yinhan/checks/bpmax_fixedpoint_20261104/`; mean TM, 4
   seeds, Wilcoxon). 44 domains 0.652: level with the BP control 0.650 (+0.003 [-0.006, +0.011] p 0.51), above the
   fixed state 0.623 (+0.029 [+0.012, +0.046] p 0.0023), below released ff2.1 0.681 (p 3.6e-06). mdCATH 0.696: level
   with the control 0.702 (p 0.25), above the fixed state 0.667 (+0.028 [+0.017, +0.039] p 1.5e-06), below ff2.1 0.727
   (p 7.1e-10). The probability weighting buys nothing measurable; letting the state follow the environment does. All
   three retrained arms sit below ff2.1 by the same margin, so that gap is the retraining's.
6. [x] Peng's benchmark (user 11-06: "run the remaining validation for ff21_bpmax_dt009"; `ff_2.1_bpmax38`, kept only in
   the bpmax tree, where it cannot run as BP; `checks/bpmax_peng_20261106/`). Read 11-14: **Peng disagrees**: level
   with `ff_2.1_ctrl38` (native -0.011 [-0.049, +0.022], de novo -0.012 [-0.038, +0.011]) and also with `ff_2.1_nobp`
   (native +0.018 [-0.032, +0.065], de novo -0.022 [-0.060, +0.018]); below released ff2.1 on both starts (native
   -0.078 p 0.021, de novo -0.140 p 0.00058), as are ctrl38 and nobp.

### Phase 40 - does the crystal environment carry the crystal advantage (DONE 2026-11-18: no; findings 1.45)
User 11-18 (after Becker et al., Nat Chem 2026; "proceed as you suggested"): is the trained change's crystal advantage
(Phase 38 item 8) carried by residues held by an environment the panel run lacks (lattice, other chains, ligands)? Rule
fixed before the data. Read 11-18: **the lattice is not a driver** (`w32_00`, 22 domains: D +0.0046 E_up per residue
[-0.0073, +0.0162], p 0.54; `z32_00`, `p57_09` and entry contacts the same). Nothing changes in ff3.x or Upside 3's
plan. Files `checks/xtal_contacts_20261118/` (README).

### Phase 41 - every training and validation on Upside 3 (STARTED 2026-11-22, user)
User 11-22: "Update so everything runs on upside 3, both training and validation." Why: ff3.3 was trained and tested
for accuracy, BBA and BBL on pre-audit Upside 2 builds, and for TM4 on an Upside 3 tree at A231 (findings 10.74).

**Decisions in force.**
* One Upside 3 source state, two trees built alike: validation `/beagle3/trsosnic/yinhan/upside3`, ConDiv training
  `/project/trsosnic/yinhan/upside3-train` (midway2). Two, because no tree may change under a running job; their builds
  must give bitwise-equal `tests/regress.py` records on the same fixtures.
* Checkpoint references are measured on Upside 3 before any checkpoint is read. The Upside 2 trees (`$P`, the shared
  deployment) stay as the record of runs made on them; no new job uses them.
* Training code out of git (user 11-22), reversed 11-29 by Phase 46.
* A retrain carries the earlier trainings' findings (user 11-22: "Make sure you put in our findings from our previous
  training: which file to use as start, training step restriction, etc"; findings 10.75): side chains held in epoch
  0, then trained at 10x below the published rate (findings 1.46, 1.17, 1.40); 57 proteins a step, 8 steps an epoch,
  10 epochs; lambda 0.3; each epoch end judged by the checkpoint rule. (Start: ff_bba_32bbenv21 with p57_09's map for
  `ff3x_u3`/`ff3x_u3r`; ff2.1 from `ff3x_u3p` on, Phase 44 step 6.)

**Steps.**
1. [x] User 11-22: U1 (`upside3.md` 4.5) is the compile-only fix, `-ffast-math` on compile lines only, so the library
   no longer sets flush-to-zero in processes that load it; the Upside 2 full validation stopped.
2. [x] Training tree at A240 with U1 (ledger A241): upside `17d672a0`, libupside.so `7630ed8e`, no `set_fast_math`;
   regress over the 28 audit fixtures 0 of 4064 arrays differ from the old flags; `.venv` from python/3.9.18;
   `training/env.sh` midway2 only. Open, not a blocker: one `node_fd.py` check borderline on the cluster (chig_rama,
   the rotamer hydrophobe-coverage derivative, 1.1% off, 1.3x the FD noise; passes on the Mac; likely x86 reciprocal
   approximations, as U2).
3. [x] Trainer outside git (`checks/ff3x_u3_20261122/`): ff3x_bbenv21's `ConDiv.py` with the audited-Python changes
   (A199, A204) and A29's backbone read. Training inputs stay FF2's (A106, A107, A117 not applied).
4. [x] Validation tree synced 11-23 without `--delete` (replaced files in `bak_a231/`), built `obj_a241` (upside
   `4aaa2a5a`, libupside.so `51fabcb2`), regress equal to the training tree's.
5. [ ] Validation tools on Upside 3 (`checks/u3ref_20261123/`, README), each test's protocol the Upside 2 rule's with
   only the engine changed: test 1 `ff3_selection/panel_u3.sbatch` (dt 0.015, 4 seeds; the Upside 2 tree's
   `training/` appended to `PYTHONPATH` after Upside 3's `py/` for `rama_basin`); tests 2-3
   `upside3_validation/peng_a241/` and `read_bba_bbl_u3.sbatch`; test 4 `upside3_validation/glpg_<tag>/run.py`;
   `submit_ckpt_ur.sh EE` (about 1,700 CPU-hours a checkpoint). The fixed-engine copies are Phase 49 item 5b.
6. [x] References on A241: test 1 mean TM ff2.1 0.676 (Upside 2 0.682). Costs: a 44-domain panel about 45 min on 28
   CPUs; a BBA or BBL native arm about 25 h on 14 CPUs; a glpG prep plus block about 36 h on 28 CPUs.
7. [x] `ff3x_u3` failed first at the backbone burial derivative, read at 4 parameters where Upside 3 has 24 (the
   interface check compared Python, not the engine's parameter layout; findings 10.76); cancelled 11-23 for 7b.
7b. [x] **The DSE reference bug** (user 11-23: "a bug we need to address ... DSE is using an old version of ff to train
   new one"; findings 1.46, 10.78): the SARW read ff2.1's `rama.dat` while the model read the round's library, so on
   glycine the DSE rows undid the fix (also in both ff3.3 lines). Repair in force: the SARW config is the step's own
   force field minus the SI's terms (`zero_for_sarw`); for parameters the SARW carries (map depths, sheet mixing) the
   DSE step is the derivative of KL(SARW || unfolded), (p_U - p_S)/T + Cov_S(V_other, w)/T^2 (10.65), contrastive for
   the rest; user 11-23: a relaxation visit before the first update, and parameter averaging. Run `ff3x_u3r`
   (`checks/ff3x_u3r_20261123/`) finished 11-26: test 1 passes at every epoch, `ur_02` alone passes all four
   (findings 1.47).
8. [ ] Records: CLAUDE.md ("Shared Upside Deployment", the training tree), `upside3.md` 5.4, `remote_jobs.md`.
9. [ ] BBA's recurring loss (user 11-25: "we might need a ff design change to accomendate for failures like BBA";
   findings 1.47).
   - [x] Split at `ur_03` (`checks/ff3x_u3r_20261123/nse_dse_split/`): E_beta's weakening is the DSE's (an H-bond-free
     SARW against unfolded ensembles that keep a few H-bonds; NSE +2.7, lambda DSE -10.3), pushed by proteins without
     native sheet; the burial scale's fall is the NSE's (NSE -44.3, lambda DSE +39.9). Taken up in Phase 44.
   - [ ] The next trainer records NSE and DSE separately for every field.
10. [x] Test runs on `/project`, not `/beagle3` (findings 10.39: `/beagle3`'s inode table runs out; user 11-25, "Just
   stop using beagle3, moving failed jobs in it somewhere else"): arms and glpG runs under
   `/project/trsosnic/yinhan/upside3_validation/`; the Upside 3 tree on `/beagle3` stays (reads create no files).

### Phase 42 - the three side-chain arms retrained on Upside 3 (STARTED 2026-11-24, panels done 2026-11-27, user)
User 11-24: "yes. rerun them all" (findings 1.21): on Upside 3 (BP and side-chain derivatives changed: A34, A95, A98,
A99), does the deterministic side chain still fold worse than BP, and is the most-probable-state side chain still
level with it (`upside3.md` S3)? The October protocol (trainer `8977d7f7`, from released ff2.1, fixed map, 76 steps
then the gate) with three changes: the Upside 3 engine from step 0, the trainer's Upside 3 interface, the SARW as the
SI defines it (A193; user 10-22, "Follow the SI"). Arms `ff21_ctrl_u3`, `ff21_nobp_u3`, `ff21_bpmax_u3` (own tree
`/project/trsosnic/yinhan/upside3-bpmax`, patch out of git; `make_device` refuses the mode, so a GPU run cannot
silently run BP). Files `/project/trsosnic/yinhan/checks/sc_u3_20261124/` (README).

1-6. [x] Trainer `deb7240d`, builds and checks as on Upside 2; all three gates CONVERGED at step 76 (11-26/27).
7. [x] Panels read 11-27 (mean TM, paired, Wilcoxon). Released ff2.1 is unchanged by the engine (0.679 against 0.681 on
   44 domains, p 0.51; 0.727 against 0.727 on mdCATH), and each arm is level with its October run (p 0.45-0.98) but
   nobp's mdCATH (0.658 against 0.667, p 0.0065). On Upside 3: nobp below ctrl (44 domains -0.034 [-0.051, -0.018]
   p 0.00032; mdCATH -0.041 [-0.051, -0.031] p 4.2e-10); bpmax level with ctrl (-0.002 [-0.013, +0.008]; -0.002
   [-0.007, +0.003]) and above nobp (+0.032, +0.039); every retrained arm below released ff2.1, p < 1e-4. **Result:**
   Upside 2's verdict holds on Upside 3.
8. [x] Records 11-27: findings 1.21, upside3.md 7.1.
9. [x] Peng's benchmark for the three arms and released ff2.1 at A241 (user 11-27: "Continue in them anyway", then
   "Arms + ff2.1 on A241"). Files `/project/trsosnic/yinhan/upside3_validation/peng_sc/` (README); jobs and state in
   remote_jobs.md "Line 1". Force fields staged as `ff_2.1_ctrlu3`, `ff_2.1_nobpu3` (validation tree) and
   `ff_2.1_bpmaxu3` (only in `upside3-bpmax/parameters/`; elsewhere it runs as BP). 126 arms and the collector
   submitted 11-27 (writes `peng_sc.txt` ending DONE).
   * [x] **Read 12-15** (`peng_sc.txt` DONE 18:37 12-12, 128 of 128). Health first: every arm's final frames finite;
     KE/1.5kT on the last chunk ctrl 0.999-1.011, ff2.1 0.997-1.010, bpmax 1.008-1.041 (its by-design range); the six
     nobp arms that ended a frame short (BBA, WW domain, homeodomain, both starts) read on `output_previous_0`,
     1.003-1.008. Rule: nobp - ctrl native -0.053 [-0.096, -0.004] p 0.021, de novo -0.042 [-0.082, -0.004] p 0.083,
     below 0 on both starts; bpmax - ctrl de novo +0.005 [-0.030, +0.040], level, but native -0.026 [-0.057, -0.00005]
     p 0.16, whose interval ends below 0 by 5e-5 (reproduced to five decimals with the scorer's seed). So by the rule's
     letter Peng agrees on the deterministic side chain and disagrees on bpmax, which reads lower than ctrl on the
     native start. Every Upside 3 arm is below released ff2.1 on both starts (ctrl native -0.069 [-0.117, -0.031], de
     novo -0.066 [-0.128, -0.022]). Chunks before 00:35 12-09 ran `--seed 1` (findings 10.86).
   * Rule, fixed before the data (`compare_sc.py`): mean TM at the bottom rung, native and de novo apart, paired over
     16 proteins, 95% bootstrap interval, Wilcoxon p; an interval holding 0 reads level. The panels' verdict holds on
     Peng if nobp's interval against ctrl lies below 0 on either start and bpmax is level with ctrl; otherwise Peng
     disagrees and is reported so.

### Phase 43 - why glpG TM4's fate changes from run to run (STARTED 2026-11-25, user)
User 11-25, shown ff2.1's TM4 at 0.88 in one run and 0.44 -> 0.05 in another (findings 10.79): "it looks like
something heavily depends on random seeds." Every glpG run starts all 48 REMD replicas from the last frame of one
stage 7.0 preparation trajectory. Scripts `/project/trsosnic/yinhan/checks/tm4_seed_20261125/`.

1-2. [x] Over 27 runs (findings 3.16): runs are bitwise reproducible; the release trajectory sets block 1 (r 0.80 over
   22 runs); walkers unwind and return within a block, too slowly to forget the start. So each run is one draw of TM4.
3. [x] What makes TM4 unstable (user: "can you find out what exactly caused TM4 to be unstable?"; findings 3.16): no
   local term, glycine flip, geometric strain or depth effect singles it out; its broken state is favoured.
4. [ ] Next, for the user: (a) read-only, TM4's collective motion when it frays (tilt, slide, packing); (b) the
   intervention: about 16 seeds per arm from one stage 7.0 start, one build and machine: ff2.1 as is, and ff2.1 with
   only TM4's three glycines' own maps changed at phi > 0 (a diagnostic, not a release), measured by how often a
   glycine flips and locks TM4 (`tm4_trap.py`); (c) TM4's equilibrium from independent starts; (d) against
   experiment, not another model (findings 10.80): TM4's N-end opens at the midplane, where the hybrid undercharges a
   broken H-bond by about 4-7 E_up (findings 4.12), which meets 4.14's condition for reopening the
   backbone-environment cost (the user's decision); the C-end is judged against glpG's HDX. The slim copies
   (`slim/`, 5.3 G) go when this phase ends.

### Phase 44 - what fails or degrades in ff3x_u3r's checkpoints, and the next training (STARTED 2026-11-26, user)
User 11-26: "find out what caused them, and propose a next round of training that will fix them? Even a ff re-design
is OK for me."

1-4. [x] Diagnosis (findings 1.48; `checks/ff3x_u3r_20261123/diagnose_20261126/`): BBA's collapse is the H-bond
   energies' drift (NSE on E_alpha, DSE on E_beta); test 1's gain is helical at the sheet's cost.
5. [x] Proposal approved 11-26 ("Approve the design. Make it, and wait for TM4 to see whether we use ur_02 as our
   starting ff."). The causes are in the objective, so they are fixed there (lesson 10.77):
   - (a) priors centred on the start for H-bond energies and bias, sheet mixing, backbone burial and the environment
     scalars, widths from the measured tolerances (BBA flipped at 0.06-0.08 E_up per H-bond type);
   - (b) the DSE acts only on parameters its reference carries (the map depths); its rows for terms the SARW lacks push
     those terms to vanish from unfolded states;
   - (c) a balanced glycine start, withdrawn (step 6);
   - (d) test 4 over 4 release seeds for every checkpoint (user 11-28: "All, and each new epoch"); tests 2-3 also
     read the arm's last half. One checkpoint is taken at the end as the model (user 11-29); a checkpoint whose
     validation is worse than a later one's is pruned, its numbers kept (`checks/ff3x_u3p_20261126/pruned/README.md`);
   - (e) probes, then a 2-epoch pilot, then 80 steps.
6. [ ] The run `ff3x_u3p` (`/project/trsosnic/yinhan/checks/ff3x_u3p_20261126/`, README). Design as settled 11-26/27:
   - Start ff2.1 with the map at NDRD, not `ur_02` (user: "since ur_02 already have the distorted rama map").
   - Glycine not set (user: "We do not need to set GLY. The training should be able to put the relative basin depth to
     the correct value"; lesson 10.81).
   - Depths under a penalty, not frozen (user: "I prefer to have a penalizing function"): `rama_basin.py` mode
     'graded', every (map, basin) depth under a Gaussian prior centred on ff2.1 with sigma_mb = sigma_full
     sqrt(min(n_mb + 1, N_full) / N_full); (0.20, 400) kept 11-27 at the user's "decide the best depth penalty for me",
     as a tolerance, since no held-out score can choose (findings 1.48).
   - Finished 11-30 (80 steps; findings 1.49). The model choice (user 11-30: `up_09` adopted directly if tests 2-4 pass
     and test 1 beats ff2.1; `up_03` passes all four and beats ff2.1) is overtaken: ff3x_u3p trained on the singular
     engine, so the candidate moved to the fixed engine (findings 3.17; Phase 49), now ff3.4 (Phases 52-53).

### Phase 45 - enlarge the training and test sets (STARTED 2026-11-29, user)
User 11-29, after Jumper's visit: enlarge both sets drastically, AlphaFold structures allowed if filtered by pLDDT and
PAE; the PI: larger proteins cannot enter blindly. User: "do not download them yet. prepare a list of proteins we plan
to use only." Adds data on purpose (memory `same-data-same-workflow` does not bind it). Work dir
`scratchpad/trainset_20261129/`; rules and counts in findings 1.50.

1-2. [x] AF2 states no train/validation ratio; 75% is its share of self-distillation examples.
3. [x] Decisions (user 11-29 "ok. build it"): AF structures as training natives only, val and test experimental; mix
   75% AF / 25% PDB per size class; whole CATH topologies held out, about 80/10/10, never a chain within 30% of the
   456; small 50-150 residues whole, large 151-500 as crops (Phase 47), tested whole; filters monomeric, no ligand,
   membrane or disulfide, standard residues, AF by pLDDT and PAE (user: "make sure you filter them").
4. [x] The list, 4,521 proteins (`training/sets/expanded/`): PDB train 1,294, val 188, test 187; AlphaFold 2,852, so
   the mix is 69% AF (the pool runs out).
5. [ ] Checks that need coordinates, after the user allows downloads: Jumper's log Rg / log N outliers, exposed
   hydrophobic surface (unannotated oligomers), Foldseek fold leakage for the 1,852 training proteins with
   `fold_checked` false, the crop and context choice for large proteins.
6. [ ] For the user: draw AF and PDB 3:1 in the minibatch deal, or train on the pools as they are (69%).
7. [x] Soluble only (user 11-30): TMbed drops 40 AlphaFold membrane proteins. Open for the user: BAX (val) and two
   pore-forming toxins (test), crystallized water-soluble, stay unless dropped.

### Phase 46 - the trainer in the repo, with two training sets (STARTED 2026-11-29, user)
User 11-29: "Let's put the training code on the repo. ... just keep a pdb list in the repo. We will publish 2 models
with 2 training sets, one with original upside training set (settled by Jumper), and another is our expanded one
(with AF structures)." A publishable cleanup of the trainer only, logic unchanged.
1-5. [x] `training/` holds ff3x_u3p's `ConDiv.py` and `rama_basin.py` (docstrings only changed), `build_run.sh`,
   `seed.py`, `set_priors.py`, `relax.sbatch`, `train_chain.sbatch`, README; sets `training/sets/upside456/`
   (`pdb_list`, `minibatches`) and `training/sets/expanded/`. Verified 11-29 on midway2 against ff3x_u3p's state
   (`checks/repo_trainer_20261129/`). Edits unstaged.
6. [ ] Training the expanded set: large proteins as crops (Phase 47), inputs from the listed structures, a minibatch
   size and `MB_PER_EPOCH`. Waits for the user.

### Phase 47 - training on large proteins, as crops in a frozen native context (STARTED 2026-11-29, user)
User 11-29: "Investigate how we can train on large proteins." Design `upside3.md` 8.3.5 L5; findings 1.51. A large
protein trains as one fixed contiguous crop of moving residues, the rest frozen at the native by `/input/fix_rigid`
(1,330 of the 2,427 are single domains, so domain cuts do not get them under 150; a crop's 15 A neighbourhood is 94-100%
of a protein up to about 260 residues, so trimming saves nothing). Crop visits NSE only, MD only, re-centering off
(the engine refuses Monte Carlo moves and re-centering with fixed atoms); small proteins stay whole with their DSE.
1. [x] Investigation: visit wall = 2.65 N^1.31 s.
2. [x] L5a pilot (11-30): frozen context exact; crop contrast SNR at or above the small proteins'; crop ladders make
   2-45 round trips where whole ones make none; a crop visit costs 1.07x the whole-protein fit. M = 100.
3. [ ] Trainer code for crops (L5's list), verified as Phase 46's was.
4. [ ] The schedule against the budget, the user's call: an epoch is about 71 h and 56,500 SU on 798 cores with
   size-sorted minibatches; 80 steps plus relaxation about 118,000 SU; ten epochs about 620,000 SU, not on the CPU;
   GPU visits (Phase 48) about a third.

### Phase 48 - the ConDiv trainer on the GPU (STARTED 2026-11-30, user)
State: validated, and cleared on the tear-fixed engine (item 14); not used for production by the 12-02 decision (item
13); beagle3 consumes no SUs (D6, item 11). Moving ff3.4's training to the GPU is the user's decision.

User 11-30: "the trained ff should work on both GPU and CPU, without a separate version for CPU and GPU". Plan
`~/.claude/plans/cozy-sparking-sundae.md`. **Revised decision** (upside3.md 10.2 said training stays on the CPU): a
visit's sampling may run on the GPU, parameter derivatives stay on the CPU; one `ConDiv.py` and one config layout, so
every checkpoint is one force field for both. Reason: an expanded-set epoch is about 60,000 SU on the CPU, batched GPU
sampling about a third.

1. [x] Engine: `WallSpring` on the device; replica exchange checks atom counts per swap pair; CPU results unchanged.
2. [x] Configs: native-basin nodes on all 13 exchanging systems; the SARW in its own GPU process.
3. [x] `ConDiv.py`: `run_visit_cpu` / `run_visits_gpu`, `worker <engine>`, `gpu_groups` packing by n_res^1.31 under a
   device-memory model; `CONDIV_ENGINE`, `CONDIV_DEADLINE`.
4. [x] Scripts: GPU tasks from `slurm.args`, `RUN_DIR/engine`, links that end on time (`CONDIV_DEADLINE`).
5. [x] Tree `/project/trsosnic/yinhan/upside3-train-gpu` (old engine), CUDA build `obj_g10`; `training/env.sh` for
   midway2, midway3 and beagle3 (midway3 inherits Lmod's `module`; sourcing midway2's init file there replaces it).
6. [x] D1 Mac: regress and visits bitwise; `device_v1.py` 0 failed.
7. [x] D2 cluster: CPU path regress 0 of 4,064 differ; V1 0 failed of 85 configs on five GPU types; device memory
   within the model.
8. [x] D3 visits (3 CPU against 7 GPU runs): all 31 quantities agree. The GPU runs' 3F5R clash is a tear the CPU engine
   makes too (4 of 19 GPU visits against 2 of 15 CPU, Fisher p 0.67): a force-field defect of both engines (findings
   3.17), handed to Phase 49. Tear state kept in `checks/gpu_trainer_20261130/localise_r4_gpu01/inspect/` (236 M).
9. [x] D4 one step passed 11-30; a lean found after the rule was CONFIRMED 12-02 under a rule fixed first
   (`d4_signed.txt`: `nse.dhb` p 0.020, `nse.bbenve` p 0.051); no mechanism found (item 13).
10. [ ] D5 epoch 0 on the GPU (11-30 to 12-01): no ladder over 1,000 E_up; parameters stay close to ff3x_u3p's; node
    parity passes; REMD `mean` passes, `dist` fails as fixed on one WWdomain decile (one native contact apart). The
    rule is not changed after the result; deferred with item 13's replication.
11. [x] D6 beagle3 billing and QOS, read and reported before any beagle3 training (reported 12-17). QOS `beagle3` 32
    GPUs, 256 CPUs, 8 nodes a user, 2-day wall, at most 4 GPUs a job (midway3 `gpu` allows 16); `beagle3-long` 128 CPUs,
    4 days. beagle3 consumes no SUs: RCC's allocations page lists it among the private partitions that "do not consume
    service units", and the 32 beagle3 jobs of 11-30 (`pi-trsosnic`, QOS `beagle3-prio`, 1,273 SU at their Slurm
    `billing` weight) are absent from the account's 2026-2027 usage, which lists `gpu` and `gpu2`. Slurm still records
    the usage (UsageFactor 1), so it can weigh on fairshare. The partition takes group accounts (`pi-trsosnic`), not
    `beagle3-users`.
12. [x] A step over several beagle3 jobs' GPUs (user 11-30: "proceed"): a Slurm heterogeneous job, `slurm.args` listing
    up to 8 components of 1 node and 4 A100s joined by ` : `; `ConDiv.py` `gpu_slots` gives each group's srun
    `--het-group=k`; `train_chain.sbatch` takes the deadline from the earliest component's end. All components start
    together, so a link waits for 8 free nodes. Test passed 11-30.
13. [x] D4's lean (user 12-02: "continue debug to address the CPU and GPU difference"): CPU against `--gpu` from one
    start and seed agree to rounding and part by chaos; `--gpu` twice is bitwise equal; no mechanism found.
    **Decided 12-02 (user: "go with your recommendation")**: no replication now; ff3.4 trains on the CPU trainer
    (`upside3-train-core`, A242's `bead_interaction.h` `376df060`) and the GPU trainer is not used for production. The
    replication (4 CPU and 4 GPU arms of D4's step 0, the same one-sided rule, cut 0.025; about 1,650 SU plus four
    4-A100 jobs), D5's decile and a replicate epoch run when the GPU trainer is wanted, on a GPU tree with A242.
14. [x] Both signals on the tear-fixed engine (user 12-02: "yes. keep working on get it resolved";
    `/project/trsosnic/yinhan/checks/gpu_core_20261202/`).
    - a. Tree `/project/trsosnic/yinhan/upside3-train-gpu-core`, CUDA build `obj_g11` (upside `9a384f45`).
    - b. CPU path regress against `sc_core_20261130/rec_core.npz` 0 of 4,064 differ; V1 86 configs, 0 failed.
    - c. R1, D4's step on 8 new sandboxes: not confirmed (`nse.dhb` p 0.51, `nse.bbenve` p 0.43).
    - d. R2, WWdomain's REMD: not confirmed (one-sided p 0.78); `mean` and `dist` pass.
    - Outcome 12-03: CPU and GPU agree on the tear-fixed engine; the GPU trainer is cleared on these grounds. Whether
      the old engine's lean and decile were real stays undecided (that engine is retired).

### Phase 49 - the side-chain core singularity: fix the engine, retrain on the CPU (STARTED 2026-11-30, user)
Outcome: engine fixed (A242); the `ff3x_u3c` retrain was replaced by ff3.4 (Phase 52), which trains and is tested on
this engine. The tears (findings 3.17) come from `quadspline`'s angular term keeping its amplitude inside the first
radial knot (force ~ 1/r); ff2.1 has it too. User 11-30: "yes. implement it and re-train it. Use CPU as the GPU training
is still debuging." The fix: inside the first knot the angular amplitude is multiplied by x^2 (3 - 2x); pairs beyond
it are unchanged, so ff2.1 files keep working. No core prior (memory `ff3x-map-only`; a separate decision).

1. [x] Engine edit (`quadspline`, `quadspline_param_deriv`; `bead_interaction.h` md5 `376df060`); ledger A242.
2. [x] Mac checks: every moved regress array holds a core edge; 0 bad force directions at the tear state (18 before).
3. [x] Training tree `/project/trsosnic/yinhan/upside3-train-core` (CPU build upside `20850f77`, U1's flags): from the
   tear state the old engine tears in 4 rounds, the fixed one holds 2000.
4. [x] `ff3x_u3c`: relaxation visit finished 11-30 with no tear; gate held by the user and cancelled; ff3.4 reuses the
   visit.
5. [x] Tests on the fixed engine (memory `keep-training-while-testing`). The fix moves dynamics broadly, so tests 1-3
   compare against ff2.1 rerun on it; test 4 is absolute (0.645). Check dir
   `/project/trsosnic/yinhan/checks/ff3x_u3c_20261130/`.
   - a. Test tree `/project/trsosnic/yinhan/upside3-core` (the Upside 3 tree with only `bead_interaction.h` replaced;
     `env_upside3_core.sh`): regress against the training engine's `rec_core.npz` 0 of 4064 differ.
   - b. Test script copies: `ff3_selection/panel_u3c.sbatch`, `read_t1_uc.sbatch` (reference `uc_ff21`),
     `upside3_validation/peng_core/`, `read_bba_bbl_uc.{sbatch,py}`, `submit_tm4_uc.sh`, `submit_ckpt_uc.sh EE`.
   - c. ff2.1 references on it: panel `uc_ff21`, the BBA and BBL arms.
   - d. At each epoch end `submit_ckpt_uc.sh EE` once, after a disk check (48 G an epoch; ask the user below 150 G).
   - e. `uc_EE` reads: none (run cancelled); the same tests read ff3.4's checkpoints (Phase 52 step 5).

### Phase 50 - does ff2.1's Rama error cancel across native contexts? (STARTED 2026-11-30, user)
Outcome: done 11-30; the mechanism fails for glycine alpha_L (findings 1.52). User 11-30: "run the test you proposed",
for the claim that NDRD carries fold selection a context-free map cannot train out, which needs the map's error to
cancel across native contexts. Rule fixed before the data. Glycine alpha_L's own part is positive in every context,
training and held-out; the raw opposite signs are the free replicas' generic loss of native basins. Next, the user's:
the absolute test needs a selection-free glycine reference (Phase 43 step 4(b), or all-atom maps). Files
`/project/trsosnic/yinhan/checks/rama_context_20261130/`.

### Phase 51 - which trained group carries ff3.3's test 1 gain? (STARTED 2026-11-30, user)
Outcome: the side-chain file. User 11-30: "yes. let's run the cheap runs first". The engine alone is accuracy-neutral
(Phase 42 item 7). Six swaps of one `up_03` file into ff2.1, on test 1's panel (`checks/swap_u3p_20261130/`): read
11-30, sidechain.h5 alone +0.027 TM, rama.dat alone +0.008, unresolved (findings 1.53). Reverse swaps not run.

### Phase 52 - ff3.4: ff2.1 retrained on the tear-fixed engine with a weaker Rama prior (STARTED 2026-11-30, user)
User 11-30, shown that ff3.3 left the Rama library at ff2.1 and that its gain is the side-chain file: "the spring
pulling the rama map is too strong ... re-train from ff2.1, but do not pull this hard ... allow the points on rama map
we knew is defective (GLY alpha L and R) ... very few data points like PRO beta, PRO alpha L ... held tighter"; "I want
to merge this train with tear debug"; "make this run ff3.4". Design and check: `ff34.md` (repo root).
1-4. [x] Glycine's own shared offsets withdrawn (user 11-30: "you treat GLY alpha R and L differently with others ...
   use it as a measurement"; findings 10.85). Decisions (user 11-30): the thin cap under 5 sites at 0.01; the law
   0.50 / 100 for every residue. Run `upside3-train-core/training/ff34`, chain released 17:04 11-30.
5. [x] Each epoch's four tests read (`ff34.md` "Resume here"). `f34_03` passes all four and beats ff2.1 on test 1 (TM
   +0.023 [+0.011, +0.037], Ca-RMSD -0.205 [-0.350, -0.076] A). `f34_05` to `f34_09` fail BBA. `f34_02` and `f34_04`
   each waited on one TM4 seed; ff34_fullval_todo.md (12-04) records both passing all four, none of the three
   dominating.

### Phase 53 - the full validation of ff3.4 `f34_03` on the tear-fixed engine (STARTED 2026-12-04, user)
User 12-04: "we most likely will adapt f34_03. It gives best TM score and RMSD, and holds all test cases. Start running
full validation set for it"; scope "Full suite + ff2.1 refs". Session checklist: `ff34_fullval_todo.md` "Resume here".

**Decisions.**
* Every run on the tear-fixed engine (`upside3-core`, `env_upside3_core.sh`; h on `upside3-train-core`, whose engine
  regresses bitwise equal to it, Phase 49 item 5a). The fix moves dynamics broadly, so ff2.1 is rerun there as the
  reference; ff2.1 runs from Upside 2, A231 or A241 are not compared.
* The suite is ff3.3's (Phase 38 item 32) minus what the checkpoint tests already measured on this engine (BBA and BBL
  native, glpG TM4): Peng's other 30 arms per force field with a collector; the mdCATH panel (89 domains, dt 0.009)
  with TM and Ca-RMSD; h, the unfolded state's residual H-bonds (24 proteins), through an Upside 3 port of `unf_hb`.
* Cost: Peng about 62,000 SU for the 60 arms (149,544 SU left on 12-04); mdCATH about 185 SU a panel; h about 100 SU a
  force field.
* **Rule, fixed before any result** (ff3.3's, item 32): against ff2.1 on this engine, mdCATH mean TM (paired over
  domains), Peng's native and de novo mean TM (16 proteins each, paired, his scorer) and h (24, paired). f34_03 passes
  if no TM interval lies wholly under 0 and h's interval does not lie wholly above 0. mdCATH Ca-RMSD is reported
  beside it and decides nothing. The user decides the release on the result.
* Check dir `/project/trsosnic/yinhan/checks/ff34_fullval_20261204/` (README, `submit.sh plan|apply`); Peng's runs in
  `upside3_validation/peng_core/runs/`; panels `ff3_selection/runs_mdcath/mdcuc_{ff21,f34_03}`.

**Steps.**
1. [x] Peng: 60 arms and the collector submitted 14:35 12-04 (`submit.sh plan`: 64 of 64 jobs pass `--test-only`).
2. [x] mdCATH: both panels and the read (`read_mdcath.sbatch`, afterok both), submitted 14:35 12-04.
3. [x] h: the Upside 3 port (`h/README.md`, through ff3.4's own trainer: native-basin wall only, SARW reweighted to the
   unfolded rungs), checked on 3a02 at 1000 tu (no assert, finite, KE/1.5kT 0.986-1.026, SARW weights bitwise the
   trainer's); both force fields submitted 22:42 12-04.
4. [x] Read by the rule, complete 12-15: mdCATH and Peng pass, h fails, so f34_03 fails the rule on h alone; the
   release is the user's.
   * **Peng, read 12-15** (`peng_f34_03.txt` DONE 09:58 12-14, 64 of 64 scored). Health first: every arm's final
     frames finite, KE/1.5kT on the last chunk 0.999-1.016. Rule: native -0.009 [-0.037, +0.020] p 0.71 (f34_03 0.548,
     ff2.1 0.556, lower in 8 of 16), de novo +0.036 [-0.005, +0.084] p 0.19 (0.418, 0.382); neither interval lies
     wholly under 0, so Peng passes. The native arms ran `--seed 1` in every chunk (next item).
   * **Peng's seeding changed mid-run, 01:18 12-09** (user: "do make sure you randomize the seeds", then "go with your
     recommendation"; findings 10.86; the check dir's README "Corrections"). Every chunk had run `--seed 1` from round
     0, replaying the first chunk's noise; peng_core's `bench_run.py` now draws a fresh seed per chunk. The native arms
     and every chunk started before then ran seed 1; the 16 de novo arms still running take fresh seeds from their
     next chunk, both force fields alike. The readout says so beside the table.
   * **h, read 23:40 12-04: f34_03 fails by the rule.** 24 of 24 proteins in both, KE/1.5kT 0.998-1.018, all finite;
     ff2.1 median 0.125, f34_03 0.180, paired +0.118 [+0.021, +0.222], higher in 14 of 24 (`h/unf_hb_ff_3.4_03.txt`).
     Not part of the rule: in 1ean, 1slj, 2ia7, 2xom and 4etn, f34_03's hottest replica (T 1.1) stays near the native
     over the 8000 tu visit (mean-Rg spread 0.07-0.16 of the native-to-SARW range; ff2.1 0.87-1.11), so those
     "unfolded" frames are near-native (h 0.50-0.80, ff2.1 0.07-0.26); they carry +2.78 of the +2.83 summed difference.
   * **h's long-visit diagnostic, read 02:35 12-05** (user: "do what you recommended"; `h/long/read_long.txt`,
     `h/README.md`): the five at 32000 tu, criteria fixed before the result. f34_03 unfolds 1slj, 2ia7, 2xom and 4etn
     (spread 0.94, 0.76, 0.69, 0.79), so 8000 tu was too short; 1ean (0.33) meets neither criterion, still opening.
     ff2.1's T 1.1 replica opens within 4000 tu, f34_03's after 8000-24000 tu. The five's paired h difference falls
     from +0.555 to +0.063 (still positive: 1ean +0.242, 2xom +0.177, the two least unfolded). ff2.1's own h also
     moves with visit length, so 8000 tu is not converged for either. Post hoc: with these five at 32000 tu the
     24-protein difference is +0.015 [-0.031, +0.062]. So the h failure comes from slower unfolding within 8000 tu;
     whether that is higher stability or a higher barrier is not measured. It decides nothing under the rule; the
     user decides.
   * **mdCATH, read 00:00 12-05: f34_03 passes.** Mean TM 0.760 against ff2.1's 0.730, paired +0.030 [+0.022, +0.038]
     over 89 domains (higher in 70; every size and fold class above 0); Ca-RMSD beside -0.335 [-0.450, -0.227] A. 356
     of 356 runs finite in each, KE/1.5kT median 1.007 and 1.006. `rmsd_mdcath.py` was fixed 23:50 at the user's word
     (md5 e4ce7f08; its health line had divided by frame 0's temperature); the rerun changed only the health lines.
   * **Peng interim by class, read 12-12 beside the rule** (62 of 64 scored; post hoc; user: "read the validations and
     find where we can potentially improve our ff design"): f34_03's native-arm change follows strand fraction
     (Spearman -0.55, p 0.03: protein L, protein G, NuG2, gpW, WW lose; BBL, lambda gain), the helix lean every retrain
     has shown. Recorded with the design follow-ups (N1-N3, L4 for de novo, D3's form) in `upside3.md` 8.6. It decides
     nothing; the rule's read waits for DONE.
5. [x] De novo mdCATH, beside the rule (user 12-05: "Can we add de novo mdcath jobs as well?", then "Full small third"
   and "Report beside"; `checks/ff34_fullval_20261204/denovo/README.md`): the 30 domains of 50-100 residues, both force
   fields, as Peng arms (14-replica REMD, ladder 0.800-1.000, 2 M tu, his de novo scoring against the panel's native)
   on the panel's Hamiltonian, one seeded random chain per domain for every replica of both. Read rule fixed before any
   result (paired mean TM interval; if both stay unfolded it says nothing about folding). **Read 23:50 12-08**
   (`denovo/denovo_f34_03.txt`, 60 of 60, KE/1.5kT 1.002-1.008): mean TM 0.274 against 0.271, paired +0.003 [-0.014,
   +0.020] p 0.37; second half +0.008 [-0.012, +0.028]. No resolved difference, and both stay unfolded (22 of 30
   domains under mean TM 0.3 in each), so it says little about folding.
6. [ ] De novo 44-domain panel, beside the rule (user 12-15 at the next deck's domain panels: "We probably need de novo
   for it", then "All 44, 1 M tu"; `checks/ff34_fullval_20261204/denovo44/README.md`): step 5's design on all 44 Charron
   domains (50-76 residues), both force fields, 88 arms, at 1 M tu, half step 5's length, for the allocation (2 M tu
   would cost about 48,400 SU against about 40,800 free). Cost about 24,200 SU, from sacct of step 5's 60 arms (10.7 SU
   per residue per arm at 2 M tu, less 138). Read rule fixed before any result, as step 5's. Login-node sandbox and
   `submit.sh plan` (88 of 88 `--test-only`) passed 12-15. **Submitted 21:27 12-15** at the user's go (50422591-50422678,
   remote_jobs.md); read when all 88 are COMPLETE.

### Phase 54 - ff3.4's temperature calibration by Peng's method (STARTED 2026-12-10, user)
User 12-10: "look into Peng's previous work on how he did the temperature scaling for trained ff and actual unit, and do
it for our ff3.4". This is `upside3.md` 6.4 steps 1 (the base, ff2.1, on the engine) and 2 (the release candidate).
Peng's method and what survives of it: findings 11b.

**The method, as the SI states it and Figs S8-S9 show it.**
* 13 Rocklin 2017 designs with measured stability at 298 K (Table S1, mean 2.71 kcal/mol). Each: 14-replica T-REMD from
  the design model, FF2 ladder 0.80-0.995, 4-12 M tu (Table S3), dt 0.009, a frame per 100 tu, exchange every 10 tu;
  the first 500 frames dropped.
* Melting curves are the per-rung mean Rg and mean H-bond count, each fitted to
  S(T) = S_N / (1 + e^(-(dH/T - dS))) + S_U / (1 + e^(dH/T - dS)), constant plateaus, dG(T) = dH - T dS (E_up, k_B 1).
* c = (0.593 <dS> + <dG_exp>) / <dH> over the 13 (eq. S16), and 298 K is T_up 0.593 / c. FF2: c 0.700 (Rg) and 0.702
  (H-bonds), so T_up 0.847; Fig S9's 0.85 is the same match. The per-protein correlation (FF2 Pearson 0.59) sets
  nothing.

**Decisions.**
* Force fields: `f34_03` (`upside3_validation/parameters/ff_3.4_03`) and ff2.1 as the control on the same engine (user
  12-10). ff2.1 tests whether the pipeline reproduces Peng's 0.70 (6.4 step 1). If the user releases another
  checkpoint, that one is calibrated instead.
* Engine: the tear-fixed `upside3-core` (`env_upside3_core.sh`), as Phase 53.
* Ladder: Peng's FF2 range for both, 14 rungs spaced linearly in T^2 as his Table S2 ladders are. Fixed before any
  result: a protein whose fitted Tm lies in the top two rungs, or whose top rung has not reached the unfolded plateau,
  is rerun on a ladder extended upward and reported as such.
* Starts: the design chains (40 residues for EHEE, 43 for the rest, without the library's `GSS` / `LESSGGS` padding),
  as Peng's own `share/HEEH_rd4_0097.pdb` and `EHEE_rd2_0005.pdb` are. Ten are the Rosetta design models in Tsuboyama
  2023's Zenodo 7992926 (`AlphaFold_model_PDBs.zip`; HEEH_rd4_0097's CA coordinates equal Peng's file);
  EHEE_rd2_0303, HHH_rd1_0092 and HHH_rd3_0006 are ESMFold models (local `esmfold_v1`; mean pLDDT 0.92, 0.89, 0.81;
  DSSP topology as designed) of the sequences in Rocklin's repo (`asford/protease_experimental_analysis`). The start
  only sets the first frame: neither observable uses a native, and every replica crosses the transition.
* Logging at `detailed` (Upside's default, as Peng's script ran): the H-bond count is `/output/hbond`, which the Phase
  53 runner's `basic` does not write.
* Readout, fixed before any result (`tcal/README.md`): dH, dS per design and observable; c, T_up(298 K), the kelvin per
  T_up (298 c / 0.593) and E_up = k_B x that kelvin for Rg and H-bonds; 95% intervals by bootstrap over designs and over
  10 time blocks a melt; the fit from each half of the kept frames as the convergence check; coverage at both ends
  (native fraction at the bottom rung and unfolded fraction at the top rung each at least 0.9). Beside: each design's
  dG(298 K) against experiment (Pearson, Spearman), c without HEEH_rd4_0097 (6.3), ff2.1 against Peng's FF2, f34_03
  against ff2.1. Health: finite, KE/1.5kT near 1 on each rung.
* No parameter file changes in this phase. A released force field's T_ref_K and the MARTINI tables' rebuild, if c
  moved (6.3 item 2), are later steps for the user.

**Cost.** Melts measured 17.6-25.2 tu/s on 14 CPUs (slowest EHEE_rd1_0284 and EHEE_rd1_0407, 18). At Peng's FF2
durations (78.9 M tu over the 13) about 29,800 SU for both force fields (balance 74,491 SU on 12-10); the 4 M melts take
5-6 chunks of 10.5 h, EHEE_rd1_0284 (11.07 M) 17 and ends last, about 7.1 days of running after its start.

**Steps.**
1. [x] Peng's method read (SI, his midway trees, the group's notebook; findings 11b).
2. [x] The user (20:35 12-10): f34_03 and the ff2.1 control at Peng's FF2 lengths (Table S3); estimated then at about
   24,600 SU.
3. [x] Inputs: 13 chains and start models, convention checked against Peng's files (`tcal/pdb/`).
4. [x] `upside3_validation/tcal/` (README, `tcal_table.py`, `tcal_run.py` from peng_core's runner, `tcal.sbatch`,
   `submit.sh plan|apply`; peng_core untouched). Login-node sandboxes (ladder in every file, finite, KE/1.5kT
   0.97-1.05, resume exact, start equal to the PDB, H-bond energies those of the Phase 53 arms; `/output/hbond` written
   at `detailed` and read by `py/get_info_from_upside_traj.py`). 26 of 26 pass `--test-only`; submitted 20:42 12-10
   (jobs in remote_jobs.md).
5. [x] `tcal_fit.py selftest`: synthetic melts at Table S1's FF2 dH and dS give back every Tm within 0.0033 and c 0.697
   [0.686, 0.709] against 0.700, the same on the Mac and midway2. c rests mostly on the designs' effective Tm: 0.593
   <dS> / <dH> is 0.662 of FF2's 0.700, so dH's noise (12% a design) barely moves it.
6. [ ] When all 26 are COMPLETE: `tcal_fit.py` on a compute node, read by the README; record in `upside3.md` 6,
   findings 11b, remote_jobs.md.

### Phase 55 - L2: the native against compact misfolds in free energy, RNase HI and the homeodomain (STARTED 2026-12-12, user)
User 12-12: "Can you run L2 now?", then "f34_03 + ff2.1" and "2 M tu". The method is `upside3.md` 8.3.5 L2; its
branches set D1-D4's order (8.3) and how urgent L4 is (8.6).

**Decisions.**
* Force fields f34_03 and ff2.1 on the tear-fixed engine (`upside3-core`), as Phases 53-54.
* **Homeodomain: read from Phase 53's finished Peng arms** (both starts and force fields; ladder 0.870-1.000, 3.1 M tu).
  `upside3.md`'s reason they could not stand in (native-start TM 0.19-0.31 at the bottom rung) was the old engine's; on
  this one the native arms hold (TM 0.52-0.54) and the de novo arms fold (0.49-0.53). Read at 0.87. A native lead there
  carries to 0.80 while the globules' mean energy stays above the native's, since d ln(P_N/P_G)/d(1/T) = <E>_G - <E>_N;
  the read reports that gap. Any other outcome makes a 0.80 arm the user's call.
* **RNase HI: four new arms**, 2RN2 from 8.3.2's targets (155 residues), from coil and from native under each force
  field. 16 replicas on 0.800-1.050 spaced linearly in T^2; the top is raised from L2's 1.00 because ff2.1's native was
  only partly unfolded at 0.95 after 60,000 tu (Q 0.26, 8.3.2) and f34_03 unfolds more slowly (Phase 53 h). 2 M tu
  each, dt 0.009, frames every 100 tu, exchange every 10, a fresh seed per chunk; the Peng arms' Hamiltonian
  (`bench_run.py`'s options). The coil start is `random_initial_config` seeded by the name, one chain for every replica
  of both force fields.
* Cost: measured over the first 9.7 h at 3.5-5.2 tu/s (native f34_03 slowest, compact at every rung), so about 8,800
  SU for the four, the last arm done about 12-19 to 12-20. Balance 63,215 SU on 12-12, about 18,600 committed.
* **Read, fixed before any result.**
  * Basins: native, TM-score at least 0.5 to the native (Peng's scorer and residue mapping; L2's Q cutoff needs an
    all-atom trajectory these proteins lack, and the group judges folding by TM). Compact non-native: TM under 0.5, Ca
    Rg within 1.3x the native's, nonlocal Q (native Ca contacts under 8 A with |i-j| > 12, formed within 1.2x their
    native distance) under 0.2.
  * Each arm's second half; MBAR over its ladder (pymbar 4, on the Mac from per-frame arrays extracted on midway2)
    gives dG = G_N - G_G at the read temperature, 95% interval from a bootstrap over 10 time blocks. A basin no frame
    of an arm visits is reported as a bound, from one frame's weight.
  * Branch per protein and force field: native favoured if both starts' intervals lie wholly below 0, globules
    favoured if both lie wholly above, otherwise unresolved.
  * Health beside it: every frame finite, KE/1.5kT per rung, exchange acceptance per neighbouring pair.

**Steps.**
1. [x] `upside3_validation/l2/`: README, the runner (from the de novo mdCATH runner), its job, `submit.sh plan|apply`,
   the starts; login-node sandbox (config, start, resume, finite, KE/1.5kT); `--test-only`; submitted 13:04 12-12.
2. [x] The extractor (midway2) and the MBAR read (Mac); the homeodomain read 14:05 12-12 (`upside3.md` L2): native
   favoured under both force fields by the rule. ff2.1's starts agree (-4.03 and -3.87 E_up at 0.87); f34_03's do not
   (-4.21 and -2.27), because its coil arm keeps a compact misfold population at the native's energy that the native
   arm never visits, so the carry to 0.80 is not shown for f34_03. A 0.80 arm is the user's call.
3. [ ] RNase HI read when the four arms are COMPLETE; recorded in `upside3.md` 8.3.5, findings and remote_jobs.md.

### Phase 56 - the Upside 3 implicit membrane model: Peng's, retrained on ff3 (STARTED 2026-12-16, user)
User 12-16: "We still need implicit membrane model for upside 3. You should start its training now" (base f34_03,
Peng's 45 channels, 2,000 tu), then "complete implicit set from Peng work that worked for ff2.1 should be re-trained
for ff3 and make it work", and the correction that governs the phase: "we just need to make an equivalent of Peng's
implicit membrane model on upside3, no new design, just make it work on ff3" (findings 10.88). Settings: his run
CD-channel3, from ff2.1's `membrane.h5` as released (user's answer 12-16).

**What exists** (findings 11h). ff2.1's `membrane.h5` is step 14 (epoch 4 minibatch 1) of Peng's channel-model run
CD-channel2 (1,500 tu, 150 frames, first 25% dropped, Adam 0.05, `ff_2.1` core); CD-channel3 continued from it at
2,000 tu, 200 frames, first 10% dropped, Adam 0.02, for 17 steps, until every worker failed at the 18th. Both: 8
replicas at T 0.80-0.92, replica 0 held by a restraint group (spring 1/9), the contrast replica 0 against replica 1
under the free Hamiltonian, 45 OPM alpha-helical channels in 3 random minibatches of 15.

**Decisions.**
* **Peng's model and trainer, the core swapped, the code modernised** (user 12-16). `training/membrane/ConDivMembrane.py`
  is his CD-channel3 `ConDiv.py` in Python 3 on Upside 3; its docstring lists each modernisation: Upside 3's
  interfaces (restraint group from `advanced_config`, `--chain-break-from-file`, the spline tie in numpy); no lookahead
  (his Adam's `update_for_d_obj` returned zero); seeded shuffles; a failed worker fails the step (NO GUARDS; Peng's
  stepped past it); `rama_param_deriv` off; recorded health in place of his histogram COM.
* **Engine**: the channel nodes report `coeff_inner`'s derivative after `coeff`'s, as Peng's training engine must
  have, since his trainer reads both from one call; master's nodes report `coeff` alone.
* **The channel score's defect is fixed** (user 12-16: "Fix it", after "If there is not too much work to validate it,
  I tend to fix it"). Peng's voxel score has no derivative, so its steps changed the energy without a force
  (upside3.md 4.5, item 15); in ff2.1's tables the lipid-facing less protein-facing energy inside the bilayer is up to
  0.7-3.0 E_up per residue type (cb) and 2.5 (unpaired backbone H), as large as the depth term (findings 11h), and MD
  felt none of it. The fix: the smooth lipid-facing score built 12-16 (fit to the voxel score over the 45 channels)
  and the slab switch at +-half_thickness made a compact sigmoid over +-2 A; Peng's tie, trainer and settings are
  unchanged. Built and trained in a new cluster tree; `upside3-train-memb` keeps the voxel engine for the validation's
  reference arm.
* **Validation** (user 12-16: "The trained ff does not need to be better than Peng's"): `training/membrane/validate.py`.
  The new force field (f34_03, retrained tables) against Peng's (ff2.1 core and tables) on 54 held-out membrane
  proteins (`val_list`: Peng's earlier 60-protein list and glpG, less 7 sharing a chain of 30% or more identity with a
  training chain), Peng's production protocol (example 08 `1.channel.run.py`: native start, T 0.80, 4 copies x
  10,000 tu, no exchange, engine dt, bilayer fixed). Observables per protein after 2,000 tu: TM-score, slab fraction,
  depth offset, tilt of the membrane normal. Pass: for each, the paired 95% bootstrap interval of new less reference
  stays inside its margin on the worse side (TM-score 0.05, slab fraction 0.05, depth 2 A, tilt 5 degrees), and every
  run of both is finite with no peptide C-N beyond 2.5 A. Margins approved by the user 12-16; the rule binds.
* **Compute: beagle3 CPUs, files on `/project`** (user 12-17: the CPU training as recommended, then "Use beagle3 CPU,
  but avoid their harddisk"; 17 steps, CD-channel3's length). The membrane line (sandbox, regress gate, validation
  arms, training chain) runs on beagle3, which consumes no SUs; tcal, l2, d44 and tg stay on broadwl. Both membrane
  trees use the GPU tree's portable runtime (`env.sh`, `pyrt` and `.venv` on `/project`, byte-identical to the midway2
  training venv), and `/beagle3`, capped at 1.39 M files for the group, holds none of the line's files.
* **Dropped 12-16, never run**: the regular "Model A" run (cancelled in the queue), the switch deletion, the water pin, gap tethers, persistent free replicas, Polyak averaging, and the A/B comparison rule.

**Steps.**
1. [x] Inputs (`training/membrane/build_inputs.py`, 12-16): 43 of 45 coordinate-equal to Peng's to 0.01 A; 6eid and
   7l1e now keep their retinal lysine (`LYR` read as LYS in `PDB_to_initial_structure.py`); 4y7j's lone C-terminal
   D243 removed (a one-residue segment, which Upside refuses; Peng's runs failed 4y7j at every visit). Every
   protein's in-slab C-alphas centre within 3.5 A of z = 0. Cluster copy: `upside3-train-core/training/membrane_inputs`.
2. [x] Engine (12-16): `coeff_inner` in `get_param`, `set_param` and `get_param_deriv` of `cb_surf_membrane_potential`
   and `hb_surf_membrane_potential`. node_fd bad 0 on both nodes' forces and parameter derivatives (`1rkl_channel`,
   `1rkl_channel_m0`); regress compare against HEAD (9055708f): only the 12 channel `param_deriv` arrays change, by the
   added inner part, their `coeff` part bitwise for hb and within 1 ulp for cb (-ffast-math reassociation); every
   force, energy and output bitwise. `rotamer.cpp` gains `<unordered_map>`, which gcc needs since bafa4e6d removed
   timing.h (no regress array changes).
3. [x] Trainer port, local checks (12-16): its tie equals Peng's code on master's C spline helpers to 9e-7, and
   ff2.1's tables are a fixed point of it (3.5e-7). Pipeline of 3 steps at 200 tu on 4uuj and 4bw5 across an epoch
   boundary: each visit on the previous step's tables, every written file tied to 1e-15 with zero end slopes, outer
   steps 0.02 (inner up to 0.06, the tie carrying the outer change through the solve), the raw state kept as Peng's.
   One full step on 4uuj (2,000 tu, 691 s on 8 cores of the MacBook Pro): KE/1.5kT 1.006-1.012 on every replica,
   peptide C-N at most 1.92 A, 93-96% of the native's slab residues in the slab, restrained RMSD 1.06 A (Peng's
   1.0-1.2), free 4.8-5.4 A (his 3.8-4.9); the free ensemble's CB membrane energy 30.7 E_up below the native's, the
   bias of ff2.1's tables on f34_03 that the training contrasts. The 45-protein initialize gives 3 minibatches of
   11,065-12,035 residues, each with one protein of 1,140-1,156 residues.
4. [x] Cluster, voxel engine: `upside3-train-memb` re-synced and rebuilt, its regress record against
   `upside3-train-core` passed 12-17 (only the 12 channel `param_deriv` arrays change, as on the Mac; remote_jobs.md
   §1 note); it now carries the validation's reference arm. The training moves to the fixed engine
   (step 5).
5. [ ] The score fix (decision above). Mac, done 12-16 (findings 11h): the smooth score in `surface.cpp` and its
   writer (CB occluders, tube 6 A, occlusion 0.6; refit after the first fit used other occluders, lesson 10.90), the
   switch over +-2 A in both channel nodes. node_fd bad 0; regress against the voxel build moves only the channel
   fixtures and the score; the channel term's force-less energy 0.046/0.14/0.45 E_up at 1/100/1,000 frames, below
   the Rama control; agreement with the voxel score rms 0.185 (88% same side); one 200 tu trainer visit of 4uuj
   healthy, 20% slower. Docstring, README, up.md, upside3.md updated. Cluster: `upside3-train-memb-smooth` built 12-16.
   On beagle3 from 12-17 (decision above): its regress gate against the voxel tree (`memb-regress-b3`) and the
   full-settings sandbox step, then the chain of 17 steps in `training/memb_channel_f34` (remote_jobs.md). The trees
   lacked the five structures `tests/fixtures.py` reads under `example/`, copied from the repo 12-17. The trainer's
   worker srun gained `--exact` 12-17 (findings 10.91): without it midway3's Slurm 20.11 ran the workers one at a
   time. Regress gate on beagle3 passed 12-17 (remote_jobs.md). The sandbox step passed 12-17 (KE/1.5kT 1.009-1.012,
   C-N at most 2.02 A, restrained RMSD 1.04-1.39 A, slab fractions 0.91-0.98; 1.94 h, set by 4y7j), and the chain
   was submitted 10:33 12-17: 17 steps of about 1.9 h, done about 12-18 night.
6. [ ] Validation (decision above). Set up 12-16: `heldout.py`, `val_list`, `validate.py` (run, compare),
   `validate.sbatch`; inputs from current OPM files by `build_inputs.py` (4xp9's ligand 1WE and 3wmg's macrocyclic
   peptide chain B removed from the copies read). Local checks: TM-score equal to the validated reference code at
   stride 1 and within 3e-5 at the stride used; the trainer's refactored config writer gives a config equal to the old
   one; 2XOV at 600 tu under Peng's model and under f34_03 with ff2.1's tables healthy, compare end to end. The
   reference arm runs on `upside3-train-memb/validation`, on beagle3 from 12-17 (remote_jobs.md memb-val). The new arm runs once training
   ends.

## Known Errors / Blockers

* **The GPU trainer is cleared for production** (Phase 48 items 11, 14): CPU and GPU agree on the tear-fixed engine,
  and beagle3 consumes no SUs (D6, 12-17). Moving ff3.4's training to the GPU is the user's decision.
* **Pending job, not started (user 11-25):** a JCTC article on the Rama map story, released with Upside 3 once the
  ff3.x training and its validation are done; start only when the user asks (memory `rama-map-jctc-paper`).
* **Upside 3 protein runs do not conserve energy without the thermostat** (11-02, Phase 35 item 11; findings 11g):
  1ubq at T 0.85 gains about 90 E_up per 1000 tu per copy (KE/1.5kT 1.12-1.14) on the CPU and the V100 alike.
  Production runs carry the thermostat. Not diagnosed; candidates are BP's early stop at tol 1e-3, cutoff jumps such as
  the H-bond's (findings 3.14 below A239), and dt 0.009. First test: `device_dyn.py nve` on the CPU at BP tol 1e-6 and
  at a smaller dt.
* **Upside 3's glpG hybrid with ff2.1 loses TM4 in preparation stage 7.0** (findings 3.15): the loss is ff2.1's own
  (ff3.0 holds TM4 on Upside 3). Which force field the Upside 3 hybrid HDX uses is the user's call; no Upside 3 hybrid
  HDX result is read before.
* **Every pre-audit hybrid dry-MARTINI result carries these defects** (audit 10-20; fixed in the repo, findings 3.14
  A70-A76 and A83; Phase 24); the cluster trees running the campaign are unchanged: the side-chain/lipid table treated
  NC3 (+1) as neutral, read its angle mirrored and placed the CB 0.57 A off; the NPT barostat never scaled a lipid
  (NPT stages 4.6 ps against CHARMM-GUI's 10 ns); the rotamer 1-body is not ff2.1's (the live glpG seeds in
  `popepopg_REMD_mdw2/seeds/` carry `placement_fixed_scalar`, master's ff2.1 workflows use `--dynamic-rotamer-1body`);
  CHARMM-GUI's bead overlaps were never removed and the PO4 restraint's reference sat 53 A off in z
  (`scratchpad/relax_popepopg.sh` calls the deleted `prepare --mode bilayer`); the ion count neutralised charges the
  protein does not carry (net +3 e 1rkl, -6 e glpG); every ALA and GLY side chain was missing from the side-chain node
  (A83). `parameters/ff_2.1/martini.h5` was rebuilt 10-20 (md5 `cc90a933...`; old kept as `martini.h5.bak_20261020`)
  and 10-22 (Phase 24 item 5.6). Every prepared hybrid `.up` must be re-prepared; the patched engine refuses the old
  table and, since A103, any stage file without `combined_energy_end_slopes`.
* **Hybrid HDX lipid accessibility from the pre-audit `martini_hdx_membrane_accessibility.py` is shifted by one
  residue** (findings 3.14 A61, fixed in the repo 10-20): each amide got its N-terminal neighbour's accessibility. The
  shared deployment's copy (`/beagle3/trsosnic/yinhan/upside2-md/py`, md5 `ca115325`) is that version, so every hybrid
  HDX run through it carries the shift (the 10-14 and 10-17 TM4 readouts, the 10-22 ff3.0 figures; findings 5.6). The
  10-22 ff3.0 sets were regenerated 11-01 (`checks/hdx_acc_flicker_20261101/a61/`, `core/`; findings 5.8); their work
  dirs still hold the shifted arrays. To regenerate the rest (on the cluster, by the campaign's drivers):
  * `/project/trsosnic/yinhan/popepopg_REMD/<V>/hdx*/results/<V>_popg_remd_<i>_ACC.npy` and the same arrays in
    `popepopg_REMD_mdw2/<V>.<ff>*/hdx_sc600x12_*/results/` (for the 10-22 set `acc_shift_corrected/` undoes the shift
    for every amide whose next residue is a donor);
  * the combined `_PS.npy` (`_PS_protein.npy` stays valid);
  * every calc_hdx_ht output there (`_dG_profiles.npz`, `.csv`, `_ranked.csv`, `_<T>.csv`, PNGs);
  * anything `scratchpad/local_popg_79HIS/acc.sh` produced; findings 5.3's `acc` values.
  Drivers calling the deleted `example/00` helpers need repointing: `hdx_cluster.sbatch` and three
  `scratchpad/np_slurm/*.sh` (`get_info` is now `py/get_info_from_upside_traj.py`; the `write_hybrid_energy` step is
  dropped, since the projection copies the coupled potential and the MBAR consumers subtract the mean).
  `scratchpad/local_popg_79HIS/{hdx,acc}.sh` are retired.
* **Results carrying since-fixed defects, not rerun.** Every ConDiv run before 2026-10-18 08:35 trained the side-chain
  pair term's off-diagonal angular coefficients on a mixed gradient (findings 3.12: ff2.1's retrainings to step 37,
  ff3.0, ff3.1, ff3.2; no pull at ff3.0's or the control's fixed point, Phase 25). Every hybrid glpG result before
  2026-10-17 ran with misplaced side-chain beads (findings 4.17; Phase 18).
* **Older glpG TM4 sets.** Every count before 2026-10-07 11:22 is invalid (findings 3.11). Every hybrid run before
  2026-10-10 08:39 used the under-sampled side-chain/lipid table (findings 4.10, 4.15): their comparisons with each
  other stand, their absolute TM1 and TM4 values do not, and they are not compared with `_sc` sets. `patch_glpg.py`
  carries both fixes (md5 `97ca3294...`); another computer must update its local copy before use (remote_jobs.md
  "Setting up the next computer").
* **Total-potential jumps in local glpG runs** (findings 1.22): 13 of 105 pre-fix seeds, one blow-up; likely the old
  table's kicks (findings 4.10), unproven. Check the `_sc` sets for them; do not drop frames. One-frame backbone
  excursions below the 3000 cut sit where the helices fail (findings 4.9).
* **The TM1 term is not adopted** (user 10-10; findings 4.14). Its f was trained in Upside's implicit membrane and is
  anchored at z = 0; any later test watches the protein's depth against the explicit bilayer (`analyze_hbmem.py`).
* **midway2-login2's `/project` hangs** (since 10-07). Route `/project` work through login1 (remote_jobs.md §8).
* **The cluster's `training/` keeps the pre-10-02 layout.** Do not sync the repo's `training/` over it.
* **`run_remd.py` rolls back NaN replicas and continues**, which the NO GUARDS rule forbids; kept unchanged so glpG
  stays comparable across campaigns. Whether to remove it is the user's call.
* **CPU work runs on midway2 broadwl** unless the user names another partition: midway3 caslake, or beagle3, which
  consumes no SUs and runs the membrane line at the user's word (12-17, Phase 56; files on `/project`, none on
  `/beagle3`). No `amd` or GPU partitions for CPU work, and not `broadwl-lc` (its nodes cannot see `/project`). GPU
  work runs on midway2 `gpu2`, midway3 `gpu` and beagle3 (production allowed, user 11-30; billing read 12-17, Phase 48
  item 11).
* **HDX post-processing items await the user's decision** (user 10-11; findings 5.5, 5.8): three docstring/README
  statements that call TM helices non-exchanging, and the tail-contact criterion. Revised 11-01 (user: TM4 and TM5
  still show finite points with censoring alone): inside the hydrocarbon core an amide is shielded when a tail sits
  inside its own tail shell (the first minimum of the core amide N-tail g(r), 8.12 A on glpG); outside the core the
  7.00 A contact stays; censored amides stay off scale. Done 11-01 for the four ff3.0 sets and slides 17-18; three
  single-event TM4 points remain, and whether the resolution limit should count correlated frames (RT ln(ESS/g),
  about 2 kcal/mol lower) is the user's call. The Upside 3 tree holds the pre-core accessibility script until the next
  sync. Upside 3 replaced the PF = 1000 uptake cap by the per-temperature ESS bound with censored amides (A64, 10-20;
  master unchanged). Do not compare uptake with the HXMS data before the remaining items are settled.
* **lambda's helix 2 / helix 4 misorientation** is a known ff2.1 limitation with no single side-chain cause (findings
  11d); re-tested after ff3.0, not trained against.
