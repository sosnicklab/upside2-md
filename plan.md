# Upside 3 and ff3.0: repair ff2.1's Ramachandran map within its own training workflow, on the audited engine

## Project Goal

Release Upside 3 (the audited engine, its GPU backend, the hybrid dry-MARTINI membrane) with ff3.0: ff2.1 retrained by
ff2.1's own training workflow (Peng et al. 2022 SI), modernised only, on Upside 3's tear-fixed engine, with every
Ramachandran basin depth trained under a prior loose enough for the map's known defects to move (Phase 52). ff3.0 is tag
`f34_03`, cluster `upside3_validation/parameters/ff_3.4_03`, repo `parameters/ff_3.0/` since 12-19 (called ff3.4 before
2026-12-19; Phase 58). Paper: "Upside 3 and ff3.0: A Trained Ramachandran Potential and Explicit Membranes". Full
validation Phase 53, temperature calibration Phase 54.

**Why the Ramachandran map.** The work began at glpG's TM4 (134-151), which holds the helical GLY136, 143 and 149.
NDRD's glycine map is a statistic over loop sites in folded proteins, so its alpha_L excess is fold selection, not local
physics (ln(aR/aL) -1.19 in NDRD against -0.58 over all residues of the 456 training natives, 1.9), and folded-protein
data cannot separate the two (1.15-1.16). This is the paper's reason for ff2.1's TM4 unwinding: the backbone
Ramachandran potential stayed outside ConDiv training, its NDRD coil statistics count only loop residues, and the
resulting glycine alpha_L bias is applied to helical glycines. pre30 repaired glycine alone, by a pooled depth pair; the trainings after it
moved every basin depth (pre31 to pre33); ff3.0 trains every depth under one graded prior, wide where native sites are
many and tight where they are few, with glycine's pair the measurement of whether the prior is loose enough, not a
design of its own (user 11-30; findings 10.85). The ff3.0 paper drops the TM4 result claim, not the motivation: its
introduction gives this glycine-bias reason for the unwinding (Phase 43; 12-28).

**Fixed by the user.** ff2.1's training data and workflow are kept so old and new compare directly (10.17); a drift is
attributed against a control trained the same way, never fixed by retuning the workflow; TM4 is judged only by the
hybrid glpG test, not by the soluble panel, the H-bond margin or the training set (10.19). TM1 (user 10-09) is lost
under every force field (4.6) and is handled in the hybrid by correct physics, without retraining (Phase 13).

**Names (renamed 2026-12-19, Phase 58).** ff3.0 is the release above. The trainings before it are `pre30` (glycine's map
repair), `pre31` (basin depths of every map), `pre32` (every term trained), `pre33` (pre32 continued under the DSE, then
its Upside 3 successors) and `pre3x` (the Upside 3 trainings before ff3.0): table under "Retired trainings" below. The
basin-depth path was chosen 10-11 (user: "we decided to go with basin depth training path (as it is expandable to all
residues)"). TM4 HDX is closed (Phase 16).

## Architecture and Key Decisions

**Release only from one complete training run** (user 11-21: "eventually you need to run the entire training process.
You cannot train and swap and publish it"). Swapped or mixed files (`ff_sw_*`) only locate a cause; the fix goes into
the trainer, and the candidate is that retrain's checkpoint, read by the checkpoint rule and the full validation.

**Success criterion, relaxed** (user 11-22: "If it is about the same accuracy as ff2.1 it is acceptable"): test 1 is no
worse than released ff2.1 (the 44-domain mean TM difference interval not wholly below 0), with BBA, BBL and TM4 held as
before. **Staged training is allowed within the ff3 trainings** (user 11-22: "Train all parameter jointly does not need
to be start from the 1st step. Even Jumper himself trained SC first then everything else"), if a later stage trains
everything jointly.

**Trainer.** `training/ConDiv.py`, O. Kleinmann's Python 3 port of Peng's FF2 trainer restored to the SI (9v), as
ff3.0's training ran it (one unused line apart, Phase 57); its docstring justifies each departure. Per protein and step
one native-restrained replica, 12 free replicas at T 0.8-1.1 and one SARW replica; 8000 tu; contrast NSE + 0.3 * DSE.
Kept from the earlier trainings: dt 0.009 (user 10-06; the port's 0.015 destroyed free replicas, 0.009 none in 2,136
protein-steps, 1.21); the side-chain rate held in epoch 0, then 10x below the SI's (user 10-02; at the published rate
the pair table random-walks under Adam, 1.17, 1.46); 57 proteins a step, 8 steps an epoch, 10 epochs (1.40); the
native-basin wall and persistent free chains (Phase 38 items 10, 12); the SARW as the step's own force field less the
SI's terms, its DSE on the map depths alone (Phase 41 step 7b, Phase 44 step 5); priors centred on the start, a
relaxation visit, and each epoch's parameters averaged (Phases 41, 44). Other rates are the port's (`alpha_scale` 0.5,
so `hb`, `dhb`, `sheet` and burial run at twice the SI's rate, 1.23); the SI-rate arm lost as much folding, so rates set
speed, not the loss (Phase 28).

**ff2.1's parameter set** (user 09-24): rot (pair, coverage, hydrophobe); burial (20 x 3 sigmoid parameters, 400
weights); the backbone-desolvation scale; the three H-bond energies and the second-H-bond term; the 20 sheet values.
Untrained as in ff2.1 (no engine derivative): the backbone term's center, sharpness and hbond weight, `hbond.h5`
entries 4-11.

**pre30's glycine design, gdepth** (user 10-04/05; 1.19; retired): NDRD with one pooled glycine alpha_R / alpha_L depth
pair on the 37 GLY|X maps, started at BioEmu's alpha_R / alpha_L weights (the only place BioEmu entered), trained per
epoch by a damped Newton step on free against restrained populations under a 1-nat Gaussian prior on NDRD. ff3.0 gives
glycine no design of its own (findings 10.85). **Control** (user 10-06): `ff21_ctrl_dt009`, ff2.1's own `rama.dat`, same
trainer, target 38, no gate.

**End of training** (revised 11-02 and 11-26): a fixed budget, no convergence test (user 11-02: "we do not need
convergence, as stated by Peng and Jumper"; Jumper stopped early because contrastive divergence peaks before it
converges, 1.23): FF2's 76 steps of 24, ff3.0's 80 of 57. Each epoch's averaged checkpoint is read by four tests, test 1
the 44-domain panel against ff2.1, tests 2-3 BBA and BBL, test 4 glpG TM4 by the 0.645 rule (Phase 38 item 24, Phase 44
step 5); the validation set chooses and the test sets judge once (Phase 38 item 23); the release is the user's
(`f34_03`, 12-04).

**ff3.0 is the release** (user 12-04: "we most likely will adapt f34_03. It gives best TM score and RMSD, and holds all
test cases"; named 12-19, Phase 58). It is judged against released ff2.1 on the tear-fixed engine by Phase 53's rule:
mdCATH mean TM and Peng's native and de novo mean TM pass; the unfolded-state test, Peng's residual H-bond ratio at Tm
since 12-19, passes (Phase 54, final read 12-23). The earlier targets (pre32 from 11-05, then pre33) are retired.

**Retired designs** (pre30's era; detail in findings): `bio`, glycine's maps by iterative Boltzmann inversion on
BioEmu's octapeptides (`parameters/common/rama31.dat`, 1.19); the H-bond/sheet-frozen arms (folded less, 1.21, 1.37);
the SI-rate arms; the local TM4 test (recipe remote_jobs.md "Round-4 watch" step 4; 1.22, 1.25); the full-map glycine
row (Phase 2); per-pair basin offsets, pre30's 09-30 form `ff_3.0` (alpha_L at every glycine, 1.14-1.15); the AWH
glycine map plus glycine H-bond offsets, `ff30_glyhb` (1.17); Ting et al.'s product rule (breaks GLY|GLY symmetry,
1.13); a glycine design through H-bond terms (user 10-04: a map defect is fixed on the map); the pre-proline correction,
parked (1.16).

## Retired trainings (renamed 2026-12-19)

Until 12-19 these trainings carried the names in the second column, which now collide with, or read as newer than, the
released ff3.0. Prose uses the new names; tags, run names and paths keep their spelling.

| new name | old names here | what it was | phases |
|---|---|---|---|
| `pre30` | the old ff3.0: `ff_3.0_gdepth` (run `ff30_gdepth_dt009`, `d9_03`), its 09-30 basin-offset form, `parameters/ff_3.0` before 12-19 | ff2.1 with glycine's map repaired by one pooled alpha_R / alpha_L depth pair (Sept-Oct 2026) | 1-11, 13, 16, 18 |
| `pre31` | ff3.1, ff3.1.1 and ff3.2.1 (merged 10-26), the fixed-target ff3.1 `ff31_nativefix` | basin depths of every map trained, the other terms at ff2.1 | 14, 29, 30, 32, 33, 37 |
| `pre32` | ff3.2 (`ff32_*`, `ff_3.2_w32_03`, `ff_3.2_p57_09`) | every term trained, on Upside 2 | 17, 21, 33, 38 |
| `pre33` | ff3.3: the DSE-ramp continuation (`ff33_ramp57`, `r33_19`), the two lines from `ff_bba_32bbenv21` (`ff3x_bbenv21`, `ff3p_bbenv21`), then the Upside 3 runs (`ff3x_u3r`, `ur_*`; `ff3x_u3p`, `up_*`) | pre32 continued under the DSE, then ff2.1 retrained on Upside 3 under tight priors | 38, 41, 44, 51 |
| `pre3x` | ff3x as a family | Upside 3 trainings before ff3.0: `ff3x_u3`, `ff3x_u3r` and `ff3x_u3p` on the engine before the singularity fix, and `ff3x_u3c`, prepared on the fixed engine and cancelled at its gate (11-30), whose inputs and relaxation visit ff3.0 reused | 41, 44, 49 |

**ff3.1 is the expanded set's force field** (user 12-21: "let's make large dataset trained ff ff3.1, and we might
publish it with the paper or on next paper"; Phases 45-47, 57). The name was pre31's before 12-19: every `ff_3.1_*`
and `ff31_*` path on the cluster is pre31's, and the new force field's runs and directories carry `expanded` in their
names (release directory `parameters/ff_3.1`, free in every tree on 12-21).

What ff3.0 keeps from them is listed under "Trainer" above: the native-basin wall and persistent free chains (pre32),
the DSE reference fix and the priors (pre33), the side chains held in epoch 0 (pre33's side-chain finding), and the
methods of Phase 38 (rules fixed before the data, mean TM-score and Ca-RMSD, the validation and test sets, BBA, BBL and
the TM4 rule). Their phases below keep their headings and numbers and are condensed. Full detail before this cleanup is
in git history (last commit before 2026-12-19).

## Execution Phases

### Done or closed (detail in findings and progress.md)
Phases 1-11 built pre30.
- Phase 1: the trainer validated on ff2.1 (09-24; 9v).
- Phase 2: the full-map glycine row, cancelled 09-28 (9w).
- Phases 3-5: pre30's first, basin-offset form (`ff_3.0` of 09-30), released and withdrawn 09-30 (1.14-1.15); its glpG
  "TM4 glycines flipped" result is of a mixed force field (seeds kept FF1-form coverage tables, 3.11).
- Phase 6: pre-proline, parked.
- Phase 7: glycine handedness probe: from equal depth the data pull glycine back toward alpha_L (1.15).
- Phase 8: round 3, `ff30_glyhb`, stopped 10-04 (1.17).
- Phase 9: repo cleanup, 10-01/02; the cluster keeps the old layout (remote_jobs.md "Where things are").
- Phase 10: round 3's local glpG test; its TM4 counts used pre-fix inputs and are invalid (3.11).

### Phase 11 - round 4 (BioEmu and frozen arms dropped 10-11, user)
Closed (findings 1.19-1.26, 1.31-1.32). Round 4 produced pre30: `ff30_gdepth_dt009` at `d9_03` (user 10-09: "pull
ff30_gdepth_dt009 down locally as ff3.0"), md5-identical to `$P/parameters/ff_3.0_gdepth` and the repo's
`parameters/ff_3.0/` until 12-19 (git history); `martini.h5` and `membrane.h5` stayed ff_2.1's. Dropped 10-11/12,
because on the fixed side-chain/lipid table the local Upside 2 ff2.1 hybrid holds TM4 (4.15): the BioEmu-map line (`ff30_bio*`, `ff_3.0_bio*`),
`ff30_gdepth_si`, the H-bond-frozen arms, polygly and the local TM4 test (remote_jobs.md §1 "Finished runs"). Still
used: the automatic validation (gate, `validate_ff.sh`, `after_training.sbatch`), `patch_glpg.py`'s coverage fix (3.11),
`check_step.py` and midway2's node exclusions (`/project/trsosnic/yinhan/slurm/midway2.args`, remote_jobs.md §0d).
Lesson (1.25): at 12 seeds a true TM4 difference of 0.10-0.15 is detected 18-31% of the time, so a lean in one 12-seed
set calls for 24 seeds. Retired by the user 10-11 ("we have a working ff and we are trying to expand it").

### Phase 12 - poly-Gly: all-atom Ac-(Gly)20-NHMe as Upside's reference (STOPPED 2026-10-11, user; started 10-05, PI's suggestion)
Stopped at ~97 ns per replica: its question (the glycine map behind TM4's flips) was set aside when the table fix made
the local ff2.1 runs hold TM4 (4.15); the paper's reason for ff2.1's TM4 unwinding is the untrained backbone
Ramachandran potential (12-28).
The capped chain is achiral (alpha_R = alpha_L); Upside's G20 is chiral, ln(aR/aL) -0.72 (ff21_released) and -0.45
(bio_start) (1.20). Data in `/project/trsosnic/yinhan/polygly/` (213 MB); resumes from `prod.cpt` if needed.

### Phase 13 - glpG TM1: hold it in the hybrid by correct physics (STARTED 2026-10-09, user)
Rule (user 10-09): no retraining, no scaling or disabling of BB-env or SC-env, no tuned parameters, no guards. TM1's
middle (32-38) sits at the bilayer centre; opening it costs only the soluble-calibrated H-bond energy (4.6-4.7).
1. [x] Readout: last-block DSSP alpha of 29-48, Mann-Whitney against the 12 local d9_03 seeds, bootstrap interval.
2. [x] Impulse localised (4.9-4.10): the `martini.h5` `sc_table`, sampled on 24 directions x 1 bead frame, had one-node
   ridges giving spikes up to 33,260 E_up/A on CA34/CA35.
3. [x] Root fix: the table at 600 directions x 12 frames (`kick_ff30/sc_table_vectorized.py`); production since Phase 15.
4. [x] pre30 on the fixed table, 12 seeds (4.13): TM1 0.931 against 0.685, p 0.002; TM4 0.924 against 0.726, p 0.10.
5. [x] Option A, the membrane backbone H-bond term (`hb_membrane_potential`): TM1 +0.033 over the fixed table, p 0.049
   (4.11, 4.14); not adopted (user 10-10). Option B (bead type following H-bond state) cannot be combined with A (4.12).
6. [x] Deleted the probe build and its source (`scratchpad/glpg_tm1/src_probe`, `obj_probe/`) 12-13.

### Phase 14 - pre31: every basin depth of every map, under an L2 prior (STARTED 2026-10-09, user)
Retired (`.bak_pre_merge_20261026`). User 10-09, after Jumper: each coil map got one offset per basin of
`rama_basin.py`'s six under its own prior on NDRD, no pooling across maps (rule 1.8), by the damped Newton step (MAP),
not Adam (1.28); trainer `training/ff31/` (1.30).
- Step 1, the probe (1.29): cross-validated width 0.3 nat; per-map depths transfer less well than pooled ones; what
  transfers is a global alpha_R deepening.
- Steps 3-4 and 6 (1.34-1.35, 1.37): `ff31_depth_all` (5,040 depths) folded worse than pre30 (-0.058), `ff31_depth_data`
  (1,442) tied it, and its `fd_03`, validated as `ff_3.1_depth_data` (user 10-13), kept TM4 helical in all four glpG
  chains.
- Step 5, the steric watch (user 10-10, after Jumper; 1.33), read by later runs (Phase 38 item 12): Upside has no
  excluded volume between a CB and its neighbours' backbone, so the map keeps them apart;
  `training/ff31/steric_check.py` scores each step's library against a hard-sphere map.

### Phase 15 - the side-chain/lipid table at converged sampling, in production (DONE 2026-10-10, user)
Phase 13's table fix in the force-field files (user 10-10): the same potential at 600 x 12 sampling instead of 24 x 1
(4.10, 4.15; up.md 2.6). `py/martini_build_tables.py` builds it (24 x 1 reproduces the old table);
`parameters/ff_2.1/martini.h5` rebuilt, since rebuilt again by the audit (Phase 24 item 5.6); `patch_glpg.py` copies the
table into a seed. `$P/py/martini_build_tables.py` stays old (campaign rule; `checks/sc_table_20261010/`).

### Phase 16 - glpG TM4 HDX on the fixed table (CLOSED by the user 2026-10-23)
Closed by the user 10-23 ("Ok. Close the question"). HDX residue numbers are labels, PDB - 1 (10.38). The pre-fix
lability (ff2.1, 09-04, 5.3) does not reproduce on the fixed table (5.5). On the placement-fixed pre30 chains (5.6) the
peptide's 142-144 are censored above 6.25 in 79ALA and 79ALA_S115T, agreeing with HXMS's 6.1-7.4, but the closing rule
(user 10-14) fails in every variant once the A61 accessibility shift is undone (138-140 turn, Val145, 148). The fraying
moves to the Upside 3 glpG run (Phase 24 2b 4). HDX on pre31 dropped (user 10-23: "Yes. Drop it"). REMD lesson (5.5):
a finite TM4 dG needs ~3e5 independent frames per rung.

### Phase 17 - pre32: pre31's depth training started from pre30 (STOPPED 2026-10-18 in step 69; rerun in Phase 21)
User 10-15: "same as ff3.1, except that it starts with ff3.0 instead of ff2.1" (pre31, pre30). The trainer's base
library is `upside_input/rama.dat`, so its printed "NDRD" means the base library. Stopped for the angular-gradient
defect, rerun as `ff32_depth_data_angfix`, retired as `.bak_pre_merge_20261026`; from 10-28 the name went to the
all-term training (Phase 33).

### Phase 18 - the hybrid side-chain placement defect: fix and rerun glpG (STARTED 2026-10-17, user)
Findings 4.17: the hybrid prep stored `placement_data` gathered per row but `layer_index` as the absolute row, so beads
sat at `rcf[li[li]]`. User 10-17: "fix the bug and rerun the affected simulations". The layout is upside_config's (full
86-row table, absolute row; engine unchanged); only the two `placement_data` datasets are repaired, in the seeds too
(`popepopg_REMD_mdw2/seeds/`, backups `.bak_pre_placefix_20261017`). Fixed in `py/martini_prepare_system_lib.py`
(`load_sidechain_rotamer_payload`) and its cluster copies (`checks/placefix_20261017/`); all 10 chains rerun.
7. [x] TM4 over blocks 1-5 of pre30's four chains (11-04, 1.35): frays in 79ALA backgrounds, holds in 79HIS.

### Phase 19 - a second native-state panel from mdCATH (DONE 2026-10-17, user)
User 10-17: "find something new into the validation set". 89 mdCATH domains (`ff3_selection/mdcath_candidates/`,
rules in its README; 1gqoB00 excluded), dt 0.009, panel in `ff3_selection/{domains,aa,runs}_mdcath/`. The reference is
mdCATH's 320 K, so only paired comparisons between Upside force fields hold. Result (1.21): no-BP folds 0.264 against
0.365 (-0.101 [-0.155, -0.051], Wilcoxon p 7e-5); ff_2.1 keeps the probabilistic side chain.

### Phase 20 - audit the no-BP training protocol, then close the branch (STARTED 2026-10-18, user)
Closed. The read-only audit (1.21 "Audit") found the protocol correct and the shared angular-gradient defect (3.12);
no-BP and its control were then trained to their fixed points (Phases 21, 25).

### Phase 21 - fix the angular-gradient defect and retrain what it touches (STARTED 2026-10-18, user)
User 10-18: "fix the issue and continue training if needed. also check if other on-going training also have the defect,
resolve them as well. re-run the validations if necessary." Fixed in `src/interaction_graph.h` (3.12): the [t2,t1]
derivative is evaluated at p[t2,t1] with elements exchanged; only the pair term's angular entries change; the trainer's
uniform 2x on pair coefficients stays. Installed in `$P` 10-18 (`checks/angfix_20261018/`). pre32 and pre31 were rerun
from step 0 (`*_angfix`); pre30 and ff2.1, trained with the defect, were not retrained (no pull at their fixed points,
Phase 25). Validations: `mdc_nobp_03` 0.241 against `mdc_ctrl_03` 0.353, p 1e-5 (1.21); the reruns' epoch-end panels in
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
   - [x] H1 (5.7): the pipeline reproduces Peng's FF2 on ubiquitin; pre30's ubiquitin melts ~0.06 T_up below ff2.1's.
   - [ ] H2-H5 (`upside3.md` 8.2; baselines 8.3.5, 8.4.6). H2 reads pre32's ubiquitin Peng arms (replicas kept until
     read; pre31 has none); H3, H4 need new runs or data; H5 waits on them and the temperature mapping (6.3, 11 item 9).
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
   2. [x] The Upside 3 tree `/beagle3/trsosnic/yinhan/upside3` with `env_upside3.sh` (AGENTS.md "Shared Upside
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
      over 4 blocks (DSSP 0.44 to 0.05; Known Errors); pre30 holds it (0.85, 0.82, 0.85). Open: TM4's protein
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

**Revised decisions** (AGENTS.md Development Rules, 10-19): martini-dev is Upside 3 and master is not changed; ff2.1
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
exceptions: pre30's (`ff_3.0_gdepth`) glycine alpha_L depth drifts +0.015 nats a round; no-BP's ~110 angular
coefficients are not at a fixed point. Verdict: the deterministic side chain folds 0.241 against 0.353 on 89 held-out
domains; the choice for Upside 3 is the user's.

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
5. [x] The same with the epoch-end panels and Peng's arms of pre30 (`ff_3.0_gdepth`) and pre31
   (`ff_3.1_depth_data`): findings 1.37.
6. [ ] Review: keep ff2.1, or a retrained force field, by the three tests.

### Phase 28 - is retraining's folding loss a workflow defect (STARTED 2026-10-21, user)
User 10-21: "is this a defect in our training workflow? can you fix it?" Rule: attribute before fixing; no workflow
change without the user (every candidate fix departs from the FF2 workflow, 10.17); a port defect against the SI is
fixed directly. Found (1.37): no single file restores folding (side-chain table +0.089, backbone burial +0.081, H-bond
+0.068, together about all of the 0.225 lost); no port defect; the loss holds at dt 0.009; every run from ff2.1 is a
second budget on top of FF2's (1.23). Depth runs ended at their starting maps because each depth's prior balances the
data, while glycine's pull is consistent only pooled (1.34). Item 5's fix options were answered by Phase 29.

### Phase 29 - pre31's pooled arms: the depth training with a pooled prior (STARTED 2026-10-21, user)
Closed; merged in Phase 30. The answer to Phase 28's finding that per-map depths end at their starting maps: mode
`pooled` of `training/ff31/rama_basin.py`, c_mb = q_X(m),b + d_mb, a shared offset per central residue (rule 1.8; width
0.5 by cross-validation, 1.34) plus the map's deviation. Revised 10-21 13:40 (user: "besides rama map not moving bug,
try to resolve the accuracy lost bug as well in this run"): every Adam group held at ff2.1
(`checks/ff311_20261021/freeze_groups.py`), only the depths train, one arm from NDRD (`ff311_depths_only`) and one from
pre30's map (`ff321_depths_only`). At step 76 glycine's alpha_L gap went 0.517 to 0.179 (1.34).

### Phase 30 - merge pre31's two pooled arms and validate the merge (STARTED 2026-10-23, user)
Closed; the merge was replaced 10-31 (Phase 37). User 10-23: train both arms until they agree, then merge them and
validate. Both ran to step 114; read 10-26, glycine's shared-offset gap met (0.072 against 0.084) and the per-map rule
not (0.092), short by pre30's fixed +0.063 shift (1.34); merged at the user's word 10-26 and released as `ff_3.1` (the
mean of the two runs' offsets; rama.dat `5b66c78a`, the other five ff_2.1's). Item 4, the validation: panels level with
released ff2.1 (mean TM +0.006 [-0.001, +0.012] on 44 domains, +0.005 [-0.001, +0.012] on mdCATH); glpG on Upside 3
loses TM4 in preparation (3.15); its Peng arms were cancelled unscored 10-31 (Phase 37 item 2).

### Phase 31 - glpG in a DDM micelle with pre31 on Upside 3 (STARTED 2026-10-26, user)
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
4. [ ] glpG-DDM with pre31 on Upside 3: preparation and REMD, read as the POPE/POPG run (KE, C-N, DSSP per TM helix,
   TM4).

### Phase 32 - debug the pre31 training: does it recover pre30's glycine pair (STARTED 2026-10-27, user)
User 10-27: "I suspect there is a defect in our training ... assuming we did everything correct it should converge to a
correct rama map (ff3.0) for GLY" (pre30's). Test with a known answer: pre31's pooled arm with glycine parameterised as
pre30 (only its shared alpha_R and alpha_L train), in two minibatch orders; pass if both pulls fall under |t| 2 for two
epochs and the pair, averaged over both runs' last two rounds, is within 0.1 of pre30's (alpha_R -0.107, alpha_L +0.517)
(`checks/ff31_debug_20261027/`). **Verdict 11-04: failed** (aR +0.036, aL +0.397; alpha_L still rises and is pulled,
alpha_R has no pull). Cause not located; Phase 33's native-target defect is a candidate, unproven. Not rerun (decided
11-04 at the user's delegation, "decide for me what needs to be run"): on the fixed target pre32's glycine pair after
round 3 is within 0.1 of pre30's (Phase 38 item 11).

### Phase 33 - fix the training's native target; pre31 retrained on it, and pre32 with every term trained (STARTED 2026-10-28, user)
User 10-28: an all-term version started from the merged pre31, and pre31 refit on the fixed target. **The defect**
(1.34): ConDiv's native replica (weak distance restraint, ~1 A RMSD) holds the fold but not the backbone dihedrals
(own-basin occupancy 0.98 for alpha_R down to 0.49 for glycine beta' and 0.004 for non-glycine beta'), so where it
leaves the native a depth's gap need not close and its offset drifts. **The fix:** the native replica alone also holds
each phi and psi by a periodic harmonic spring, width 20 deg at T0 (k = T0 / sigma^2), every <dV/da> still evaluated
under the free Hamiltonian (`ConDiv.py` `add_native_rama_restraint`, md5 `54383004`); arms `ff31_nativefix` (Adam groups
held) and `ff32_nativefix` (all trained), `checks/ff31_fix_20261028/`. The springs stayed under the native-basin wall
(Phase 38 item 10) until the 11-13 run (Phase 38 item 25: "remove backbone angle restraint"); ff3.0's trainer has the
wall alone.
- Item 4: the step-0 gate (glycine beta' natives at least 0.75) failed out of reach (0.656 / 0.660 against a 20 deg
  spring's ceiling of 0.726); user 10-28, "proceed with your best decision": both continued, the threshold unchanged.
- Item 5: the all-term arm has priority on every conflict (user 10-28, after Jumper's and Peng's statements that ConDiv
  trains all interaction parameters jointly: Jumper thesis p. 42-43, 65-66; Peng 2022 p. 551, SI p. 3).
- Item 6: both reached pre30's glycine pair (-ln(P_aL / P_aR): pre32 -0.439 by step 95, pre31 -0.545 at step 76 with
  round 4 md5 `7693f10a`; pre30 -0.598).
- Items 7-8: pre32's epoch-4 panel -0.169 [-0.215, -0.126] under released ff2.1, the fix not curing epoch 0's loss; by
  the rule fixed 10-30 (full validation only if the last panel is level with released ff2.1) pre32 stopped 10-31 (1.37).
- Item 9 (user 10-31; 1.37 "What the loss is"; `checks/ff32_fold_20261031/`): every non-native state gets cheaper
  relative to the native (unfolded frames by 12.8 E_up on the 16 Peng proteins), about half through the two scalars the
  DSE moves, the rest through the side-chain tables; no code defect; no temperature compensates it. Taken up in Phase
  38.

### Phase 34 - disordered regions in Upside 3: how accurate, and what could improve them (STARTED 2026-10-28, user)
Status only; the record and its "Resume here" are `upside3.md` 8.4 and section 12 (user 10-28: "record this ... I will
work on it later in another session"). Decided by the user 10-28: no explicit electrostatic term (the trained terms
already carry it); salt dependence is outside the model.
1. [x] Literature and the SAXS panel (`scratchpad/idp_20261028/lit/`).
2. [x] B0: ff2.1 and pre31 are both 11-15% too compact, collapse ACTR and A1-LCD and leave Cv78 too expanded. Routing:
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
runs soluble proteins on ff2.1 and pre31, one protein or a batch of different proteins per process, with the CPU's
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
  cluster's `checks/configs` by md5 (the cluster's hold the released pre31's and `glpg.stage_7.0.up`, which the Mac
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
    force field: mean TM GPU - CPU ff2.1 -0.000 [-0.005, +0.005] p 0.86, pre31 +0.000 [-0.005, +0.006] p 0.91, with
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

### Phase 37 - deploy the fixed-target pre31 and validate it (STARTED 2026-10-31, user)
User 10-31: "Deploy ff3.1, run validations (Peng, glpG, and other tests we ran)". The fixed-target pre31 is
`ff31_nativefix` at step 76 (Phase 33 item 6): rama.dat md5 `7693f10a`, the other five ff_2.1's, released md5-verified
10-31 to the four cluster trees and the repo's `parameters/ff_3.1/` (deleted from the repo 12-19, Phase 58; cluster
copies untouched); the merge retired as `.bak_pre_nativefix_20261031` (`checks/ff31_nativefix_release_20261031/`). Item
2: the merge's running Peng chunks were cancelled first. Read (1.34, 3.15): 44 domains fold 0.631 against released
ff2.1's 0.603 (+0.028 [-0.004, +0.059]), mdCATH 0.515 against 0.488 (+0.027 [+0.000, +0.053]), mean TM level; glpG keeps
TM4 through preparation (DSSP 0.95; the merge 0.36) and REMD block 1 holds it at 0.74 at T 0.70, between pre30's 0.85
and the merge's 0.42. Peng's arms were cancelled 11-13 at 23 of 32 scored (user: "cancel current ff3.1, 3.2 and 3.3
validations, since we know their training is flawed").

### Phase 38 - fix the all-term training's folding loss, then continue pre32 (STARTED 2026-10-31, user)
Closed. User 10-31: "Fix the folding issue and continue working on ff3.2". The loss (findings 1.37 "What the loss is"):
the trained terms make every state away from the native cheaper, about half through the two scalars the DSE target
moves; it is fixed in the training, never by a temperature or by freezing terms (Phase 33 item 9). Every run here
trained on Upside 2 builds. The validations were cancelled 11-13 (user: "cancel current ff3.1, 3.2 and 3.3 validations,
since we know their training is flawed") and the pre33 run dirs deleted 11-30 (user: "ff3.3 did not work"); the work
moved to Upside 3 (Phase 41). Methods set here and kept for ff3.0: rules fixed before the data; mean TM-score and
Ca-RMSD in place of the folded fraction (item 19); a validation set chooses, a test set judges once (item 23); BBA as
the debug toggle, BBL a side check, glpG TM4 by the 0.645 rule (item 24). The items, condensed:
- Step 1 (items 1-3), the causal test: with the DSE off (`z32_00`) epoch 0 folds +0.127 [+0.091, +0.163] over `n32_00`;
  the DSE target at the SI's lambda 0.3 carries about three quarters of the loss, the SARW's backbone burial none
  (1.37).
- Items 4-7: pre32 continued as `ff32_dse0`, every term trained and the DSE off (user 11-01, a departure from FF2's dual
  target). Item 5's parameter check: every group with an engine gradient trains; held as in FF2, for want of an engine
  derivative, the backbone burial centre, sharpness and H-bond weight, the coverage geometry, H-bond entries 4-11 and
  the hydrophobe and rotamer bead positions. One epoch a link in place of the convergence gate (item 6, user 11-02); the
  epoch rule, step 76 unless an earlier epoch folds better at p < 0.05 (item 7).
- Items 8-9 (1.37 "The remaining loss"): the rest is tertiary, a directed change of the side-chain coverage and burial
  tables that favours the crystal over the thermal native; resetting either brings folding level with released ff2.1.
- Item 10, the native-basin restraint (user 11-02), in every later trainer: the restrained replica is walled into the
  native basin (a one-sided `WallSpring` at 1.2 d0 on every native CA contact, |i-j| >= 4, d0 < 8 A), so the NSE
  contrasts the native basin with the free ensemble. Its rule was fixed before any result (user 11-02: "double check we
  are not forcing ff3.2 to produce the result we want. all edits should make sense, not just to twist parameter to
  generate results we want"): (a) mechanism, (b) folding, (c) the outcome judged on mdCATH TM, Peng's TM and glpG's TM4
  against released ff2.1, never used to choose. (a) and (b) met.
- Item 11: `ff32_basin`, `w32_03` chosen 11-04, its glycine pair within 0.1 of pre30's; `ff_3.2_w32_03` validated mdCATH
  TM +0.012 [+0.006, +0.018] over released ff2.1 and glpG TM4 0.977, Peng level but losing BBA and the WW domain as the
  backbone burial scale fell -0.301 -> -0.136 (1.39).
- Item 12, in every later trainer: persistent free chains (Tieleman 2008) and 57 proteins a step (Jumper's suggestion;
  1.40: a step of 24 is 1-16% signal). `ff_3.2_p57_09` folds +0.091 [+0.041, +0.141] over released ff2.1 and gains
  mdCATH TM +0.018, but its burial scale fell to -0.0176, glpG TM4 to 0.773, and Peng's first arms sat under ff2.1.
- Item 13 (1.41): the DSE per residue follows the unfolded frames' residual H-bonds h, not their Rg; the DSE at 0.3 is
  the SI's objective acting on ff2.1's own unfolded ensemble, no trainer defect.
- Item 14: pre33 (`ff33_ramp57`), pre32 continued with lambda raised 0.1 -> 0.2 -> 0.3 (Peng 11-09, relayed; the user's
  schedule). `ff_3.3_r33_19` brought h back to ff2.1's level, but mdCATH TM -0.006 [-0.013, +0.000] under released
  ff2.1, glpG TM4 0.555, BBA native 0.366 against ff2.1's 0.416.
- Items 15-18, 21: the first epoch of any continuation from released ff2.1 at lambda 0.3 loses mean TM (the cliff); no
  trainer defect, sampling choice, start, rate, time step or engine explains it (Peng's 2021 binary balances alike, item
  21); the backbone burial scale is the one resolved block, about 60% of pre33's loss (item 15).
- Item 19 (user 11-10: "the only metric we care about are Peng's and Jumper's metrices"): the folded fraction is
  retired; mean TM-score (`tm_panel.py`, Peng's scorer) and Ca-RMSD (`panel_rmsd.py`) replace it.
- Item 20: the constrained DSE (`constrained_dse.md`; 1.43): no weight between about 0.05 and 0.3 holds ff2.1 in place;
  a measurement only since item 22.
- Item 22: pre32 (`ff32_dsecon57`, `ff34_lam03_57`; called ff3.4 on 11-11, deleted). `ff32_dsecon57`, pre32 under the
  constrained DSE, was rejected by the user as a parameter twist ("so you are essentially just twisting lambda to get a
  result we want. What you really need to do is to fix the issue that caused the lambda misalign"; findings 10.58) and
  deleted (user: "delete ff3.4"); `ff34_lam03_57`, pre32's run from its start at 0.3, was cancelled the same night
  (user: "I don't care about ff3.4 now as it is not a proper fix").
- Item 23, early stopping on a validation set (user 11-11; 1.23, 1.43, 10.56): three sets, training (the 456),
  validation, which chooses (the 44-domain native-start panel, TM and Ca-RMSD), and test, which judges once (mdCATH,
  Peng's 32 arms, glpG TM4); the panel predicts mdCATH (Spearman +0.98) and not Peng's small beta proteins.
- Item 24 (user 11-12 to 11-19; 1.44, 10.59): BBA decides as the debug toggle, BBL is a side check (user 11-16); the TM4
  rule: glpG on Upside 3, block 1, T 0.70, DSSP alpha over 135-151, holds if the mean and the last quarter both exceed
  0.645 (the midpoint of ff2.1's 0.44 and pre30's 0.85). `ff_bba_32bbenv21` (`p57_09` with ff2.1's `bb_env.dat`)
  restores BBA and starts both later pre33 lines, whose success criterion the user set 01:16 11-19: "As long as the
  ff3.3 is outperforming ff2.1 in accuracy, while keep BBA, BBL, and TM4 stable, I don't care too much about the cliff
  drop".
- Items 25-29: the map under the DSE (`ff33_dsemap57`), the SARW on ff2.1's map (`ff33_sarwfix57`), the depths' exact
  derivative (`ff33_depthgrad57`; 10.66: the fixed-share derivative overstated beta about 1.6-fold in every run with
  trainable depths) and the SI's SARW (`ff33_sisarw57`, A193): none removed the lambda-0.2 flip of the unfolded shift,
  which the backbone burial node carries (item 28).
- Item 30 (user 11-18; findings 9x): Peng's own trainer, continuing ff2.1 (`ff21_peng`), cliffs as ours does; the user
  stopped the search 11-19.
- Items 31-32: pre33's two lines from `ff_bba_32bbenv21`, our settings (`ff3x_bbenv21`, `ff_3.3_x3_03`) and Peng's
  (`ff3p_bbenv21`, `ff_3.3_xp_03`), fully validated (`checks/ff33_fullval_20261120/`): test 1 and mdCATH TM fail for
  both, and no checkpoint holds BBA, BBL and TM4 together. Phase 53's suite is this one's.
- Item 33 (1.46): the trained side-chain file carries both lines' BBA and BBL loss and costs 0.04-0.05 TM; every trained
  array carries part of TM4's loss, the H-bond file the most. Hence the Upside 3 retrains hold the side chains in epoch
  0 and train them 10x slower after (Phase 41).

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
[-0.0073, +0.0162], p 0.54; `z32_00`, `p57_09` and entry contacts the same). Nothing changes in
the ff3 trainings or Upside 3's plan. Files `checks/xtal_contacts_20261118/` (README).

### Phase 41 - every training and validation on Upside 3 (STARTED 2026-11-22, user)
User 11-22: "Update so everything runs on upside 3, both training and validation." Why: pre33 was trained and tested for
accuracy, BBA and BBL on pre-audit Upside 2 builds, and for TM4 on an Upside 3 tree at A231 (findings 10.74).

**Decisions in force.**
* One Upside 3 source state, two trees built alike: validation `/beagle3/trsosnic/yinhan/upside3`, ConDiv training
  `/project/trsosnic/yinhan/upside3-train` (midway2). Two, because no tree may change under a running job; their builds
  must give bitwise-equal `tests/regress.py` records on the same fixtures. The tear-fixed pair is Phase 49's.
* Checkpoint references are measured on Upside 3 before any checkpoint is read. The Upside 2 trees (`$P`, the shared
  deployment) stay as the record of runs made on them; no new job uses them.
* A retrain carries the earlier trainings' findings (user 11-22: "Make sure you put in our findings from our previous
  training: which file to use as start, training step restriction, etc"; findings 10.75): side chains held in epoch 0,
  then trained at 10x below the published rate (findings 1.46, 1.17, 1.40); 57 proteins a step, 8 steps an epoch, 10
  epochs; lambda 0.3; each epoch end judged by the checkpoint rule. ff3.0 starts from ff2.1 (Phase 44 step 6).

**Steps** (pre3x detail condensed; git history has it).
1-4. [x] U1 (user 11-22; `upside3.md` 4.5) is the compile-only fix, `-ffast-math` on compile lines only, so the library
   no longer sets flush-to-zero in processes that load it (ledger A241). Both trees built at A240 with U1 (validation
   build `obj_a241`), their regress records equal, 0 of 4064 arrays differing from the old flags; `training/env.sh`
   midway2 only. Open, not a blocker: one `node_fd.py` check borderline on the cluster (chig_rama, the rotamer
   hydrophobe-coverage derivative, 1.1% off, 1.3x the FD noise; passes on the Mac; likely x86 reciprocal approximations,
   as U2).
5. [ ] Validation tools on Upside 3 (`checks/u3ref_20261123/`, README), each test's protocol the Upside 2 rule's with
   only the engine changed: test 1 `ff3_selection/panel_u3.sbatch` (dt 0.015, 4 seeds; the Upside 2 tree's `training/`
   appended to `PYTHONPATH` after Upside 3's `py/` for `rama_basin`); tests 2-3 `upside3_validation/peng_a241/` and
   `read_bba_bbl_u3.sbatch`; test 4 `upside3_validation/glpg_<tag>/run.py`. The fixed-engine copies are Phase 49 item
   5b.
6. [x] References on A241: test 1 mean TM ff2.1 0.676 (Upside 2 0.682). Costs: a 44-domain panel about 45 min on 28
   CPUs; a BBA or BBL native arm about 25 h on 14 CPUs; a glpG prep plus block about 36 h on 28 CPUs.
7. [x] `ff3x_u3` failed first at the backbone burial derivative, read at 4 parameters where Upside 3 has 24 (the
   interface check compared Python, not the engine's parameter layout; findings 10.76).
7b. [x] **The DSE reference bug** (user 11-23: "a bug we need to address ... DSE is using an old version of ff to train
   new one"; findings 1.46, 10.78): the SARW read ff2.1's `rama.dat` while the model read the round's library, so on
   glycine the DSE rows undid the fix (also in both pre33 lines of Phase 38). Repair in force since: the SARW config is
   the step's own force field minus the SI's terms (`zero_for_sarw`); for parameters the SARW carries the DSE step is
   the derivative of KL(SARW || unfolded), (p_U - p_S)/T + Cov_S(V_other, w)/T^2 (10.65), contrastive for the rest until
   Phase 44 step 5 (b); a relaxation visit before the first update, and parameter averaging (user 11-23). Its run
   `ff3x_u3r` passed test 1 at every epoch, `ur_02` alone all four (findings 1.47).
8. [ ] Records: AGENTS.md ("Shared Upside Deployment", the training tree), `upside3.md` 5.4, `remote_jobs.md`.
9. [ ] BBA's recurring loss (user 11-25: "we might need a ff design change to accomendate for failures like BBA";
   findings 1.47). Split at `ur_03` (`checks/ff3x_u3r_20261123/nse_dse_split/`): E_beta's weakening is the DSE's, the
   burial scale's fall the NSE's; taken up in Phase 44. Open: the next trainer records NSE and DSE separately for every
   field.
10. [x] Test runs on `/project`, not `/beagle3` (findings 10.39: `/beagle3`'s inode table runs out; user 11-25, "Just
    stop using beagle3, moving failed jobs in it somewhere else"): arms and glpG runs under
    `/project/trsosnic/yinhan/upside3_validation/`; the Upside 3 tree on `/beagle3` stays (reads create no files).

### Phase 42 - the three side-chain arms retrained on Upside 3 (STARTED 2026-11-24, panels done 2026-11-27, user)
User 11-24: "yes. rerun them all" (findings 1.21): on Upside 3 (BP and side-chain derivatives changed: A34, A95, A98,
A99), does the deterministic side chain still fold worse than BP, and is the most-probable-state side chain still level
with it (`upside3.md` S3)? The October protocol (from released ff2.1, fixed map, 76 steps then the gate) on the Upside 3
engine with the SI's SARW (A193); arms `ff21_ctrl_u3`, `ff21_nobp_u3`, `ff21_bpmax_u3` (own tree
`/project/trsosnic/yinhan/upside3-bpmax`, patch out of git; `make_device` refuses the mode, so a GPU run cannot silently
run BP). Files `/project/trsosnic/yinhan/checks/sc_u3_20261124/` (README).
1-6. [x] Trainer `deb7240d`; all three gates CONVERGED at step 76 (11-26/27).
7. [x] Panels read 11-27 (mean TM, paired, Wilcoxon). Released ff2.1 is unchanged by the engine (0.679 against 0.681 on
   44 domains, p 0.51; 0.727 against 0.727 on mdCATH). On Upside 3 nobp is below ctrl (44 domains -0.034 [-0.051,
   -0.018] p 0.00032; mdCATH -0.041 [-0.051, -0.031] p 4.2e-10), bpmax level with ctrl and above nobp, every retrained
   arm below released ff2.1 (p < 1e-4): Upside 2's verdict holds on Upside 3.
8. [x] Records 11-27: findings 1.21, upside3.md 7.1.
9. [x] Peng's benchmark for the three arms and released ff2.1 at A241 (user 11-27;
   `/project/trsosnic/yinhan/upside3_validation/peng_sc/`, README; `peng_sc.txt` DONE 12-12, 128 of 128), read 12-15 by
   the rule fixed before the data (`compare_sc.py`: bottom-rung mean TM, native and de novo apart, paired over 16
   proteins, 95% bootstrap interval; the panels' verdict holds on Peng if nobp's interval against ctrl lies below 0 on
   either start and bpmax is level with ctrl). nobp - ctrl native -0.053 [-0.096, -0.004], de novo -0.042 [-0.082,
   -0.004]; bpmax - ctrl de novo +0.005 [-0.030, +0.040], native -0.026 [-0.057, -0.00005], an interval ending below 0
   by 5e-5 (reproduced with the scorer's seed). So by the rule's letter Peng agrees on the deterministic side chain and
   disagrees on bpmax. Every Upside 3 arm is below released ff2.1 on both starts (ctrl native -0.069 [-0.117, -0.031],
   de novo -0.066 [-0.128, -0.022]). Chunks before 00:35 12-09 ran `--seed 1` (findings 10.86).

### Phase 43 - why glpG TM4's fate changes from run to run (STARTED 2026-11-25, user)
User 11-25, shown ff2.1's TM4 at 0.88 in one run and 0.44 -> 0.05 in another (findings 10.79): "it looks like
something heavily depends on random seeds." Every glpG run starts all 48 REMD replicas from the last frame of one
stage 7.0 preparation trajectory. Scripts `/project/trsosnic/yinhan/checks/tm4_seed_20261125/`.

1-2. [x] Over 27 runs (findings 3.16): runs are bitwise reproducible; the release trajectory sets block 1 (r 0.80 over
   22 runs); walkers unwind and return within a block, too slowly to forget the start. So each run is one draw of TM4.
3. [x] What makes TM4 unstable (user: "can you find out what exactly caused TM4 to be unstable?"; findings 3.16):
   the paper's reason is the untrained backbone Ramachandran potential: NDRD's loop-only glycine statistics give a
   hidden alpha_L bias that Upside applies to helical glycines. Local-term and strain diagnostics did not identify a
   separate cause, and the broken state is favoured.
4. [ ] Next, for the user: (a) read-only, TM4's collective motion when it frays (tilt, slide, packing); (b) the
   intervention: about 16 seeds per arm from one stage 7.0 start, one build and machine: ff2.1 as is, and ff2.1 with
   only TM4's three glycines' own maps changed at phi > 0 (a diagnostic, not a release), measured by how often a
   glycine flips and locks TM4 (`tm4_trap.py`); (c) TM4's equilibrium from independent starts; (d) against
   experiment, not another model (findings 10.80): TM4's N-end opens at the midplane, where the hybrid undercharges a
   broken H-bond by about 4-7 E_up (findings 4.12), which meets 4.14's condition for reopening the
   backbone-environment cost (the user's decision); the C-end is judged against glpG's HDX. The slim copies
   (`slim/`, 5.3 G) go when this phase ends.
   (b) ran 12-16 as the TM4 glycine-map test (three arms of 16 seeds; remote_jobs.md Line 2) and was closed 19:31
   12-17 by the user with 31 of 48 complete; the ff3.0 paper drops the TM4 result claim and keeps the motivation with
   the untrained-Ramachandran-potential attribution (12-28). Interim read of the 31:
   `checks/tm4_glytest_20261216/interim_20261217/`.

### Phase 44 - what fails or degrades in `ff3x_u3r`'s checkpoints, and the next training (STARTED 2026-11-26, user)
User 11-26: "find out what caused them, and propose a next round of training that will fix them? Even a ff re-design is
OK for me."
1-4. [x] Diagnosis (findings 1.48; `checks/ff3x_u3r_20261123/diagnose_20261126/`): BBA's collapse is the H-bond
   energies' drift (NSE on E_alpha, DSE on E_beta); test 1's gain is helical at the sheet's cost.
5. [x] Proposal approved 11-26 ("Approve the design. Make it, and wait for TM4 to see whether we use ur_02 as our
   starting ff."). The causes are in the objective, so they are fixed there (lesson 10.77); all but (c) are in ff3.0's
   recipe:
   - (a) priors centred on the start for H-bond energies and bias, sheet mixing, backbone burial and the environment
     scalars, widths from the measured tolerances (BBA flipped at 0.06-0.08 E_up per H-bond type);
   - (b) the DSE acts only on parameters its reference carries (the map depths); its rows for terms the SARW lacks push
     those terms to vanish from unfolded states;
   - (c) a balanced glycine start, withdrawn (step 6);
   - (d) test 4 over 4 release seeds for every checkpoint (user 11-28: "All, and each new epoch"); tests 2-3 also read
     the arm's last half. One checkpoint is taken at the end as the model (user 11-29); a checkpoint whose validation is
     worse than a later one's is pruned, its numbers kept (`checks/ff3x_u3p_20261126/pruned/README.md`);
   - (e) probes, then a 2-epoch pilot, then 80 steps.
6. [x] The run `ff3x_u3p` (pre33; `/project/trsosnic/yinhan/checks/ff3x_u3p_20261126/`, README), whose design ff3.0
   keeps but for the depth law (Phase 52) and the engine (Phase 49):
   - Start ff2.1 with the map at NDRD, not `ur_02` (user: "since ur_02 already have the distorted rama map").
   - Glycine not set (user: "We do not need to set GLY. The training should be able to put the relative basin depth to
     the correct value"; lesson 10.81).
   - Depths under a penalty, not frozen (user: "I prefer to have a penalizing function"): `rama_basin.py` mode 'graded',
     every (map, basin) depth under a Gaussian prior centred on ff2.1 with sigma_mb = sigma_full sqrt(min(n_mb + 1,
     N_full) / N_full), here (0.20, 400), kept 11-27 at the user's "decide the best depth penalty for me" as a
     tolerance, since no held-out score can choose (findings 1.48).
   - Finished 11-30 (80 steps; findings 1.49): `up_03` passed all four tests and beat ff2.1, but the run trained on the
     singular engine, so the candidate moved to the fixed engine (findings 3.17; Phase 49): ff3.0 (Phases 52-53).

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
5. [x] Checks that need coordinates (done 12-21, Phase 57 step 8; findings 1.54). Downloads allowed by the user 12-19 ("start downloading the complete training
   set"): all 4,521 rows to `/project/trsosnic/yinhan/trainset_expanded/` (fileset 538 G, 494k inodes free; visible
   to both clusters), by `training/sets/expanded/fetch_structures.sh`, each file checked against its row by
   `check_structures.py`. Then: Jumper's log Rg / log N outliers, exposed hydrophobic surface (unannotated
   oligomers), Foldseek fold leakage for the 1,852 training proteins with `fold_checked` false, the crop and context
   choice for large proteins.
6. [x] The pools as they are, no 3:1 draw (user 12-21, accepting the recommendation): 68% AlphaFold after the checks.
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
13); beagle3 consumes no SUs (D6, item 11). ff3.0 was trained on the CPU; training on the GPU after it is the user's
decision.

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
    **Decided 12-02 (user: "go with your recommendation")**: no replication now; ff3.0 trains on the CPU trainer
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
Outcome: engine fixed (ledger A242); ff3.0's training (Phase 52) trains and is tested on this engine. `ff3x_u3c` (pre3x)
was prepared on the fixed engine and cancelled at its gate (11-30); ff3.0 reused its inputs and relaxation visit. The
tears (findings 3.17) come from `quadspline`'s angular term keeping its amplitude inside the first radial knot (force ~
1/r); ff2.1 has it too. User 11-30: "yes. implement it and re-train it. Use CPU as the GPU training is still debuging."
The fix: inside the first knot the angular amplitude is multiplied by x^2 (3 - 2x); pairs beyond it are unchanged, so
ff2.1 files keep working. No core prior (memory `ff3x-map-only`; a separate decision).
1-3. [x] Engine edit (`quadspline`, `quadspline_param_deriv`; `bead_interaction.h` md5 `376df060`). On the Mac every
   moved regress array holds a core edge, and the tear state has 0 bad force directions (18 before). Training tree
   `/project/trsosnic/yinhan/upside3-train-core` (CPU build upside `20850f77`, U1's flags): from the tear state the old
   engine tears in 4 rounds, the fixed one holds 2000.
4. [x] `ff3x_u3c`, prepared on the fixed engine and cancelled at its gate (11-30) by the user: its inputs and relaxation
   visit (ff2.1 on the fixed engine, no tear) were reused by ff3.0's training.
5. [x] Tests on the fixed engine (memory `keep-training-while-testing`;
   `/project/trsosnic/yinhan/checks/ff3x_u3c_20261130/`). The fix moves dynamics broadly, so tests 1-3 compare against
   ff2.1 rerun on it; test 4 is absolute (0.645).
   - a. Test tree `/project/trsosnic/yinhan/upside3-core` (the Upside 3 tree with only `bead_interaction.h` replaced;
     `env_upside3_core.sh`): regress against the training engine's `rec_core.npz` 0 of 4064 differ.
   - b. Test script copies: `ff3_selection/panel_u3c.sbatch`, `read_t1_uc.sbatch` (reference `uc_ff21`),
     `upside3_validation/peng_core/`, `read_bba_bbl_uc.{sbatch,py}`, `submit_tm4_uc.sh`, `submit_ckpt_uc.sh EE`; ff2.1's
     references on it, panel `uc_ff21` and the BBA and BBL arms. These tests read ff3.0's training checkpoints (Phase 52
     step 5).

### Phase 50 - does ff2.1's Rama error cancel across native contexts? (STARTED 2026-11-30, user)
Outcome: done 11-30; the mechanism fails for glycine alpha_L (findings 1.52). User 11-30: "run the test you proposed",
for the claim that NDRD carries fold selection a context-free map cannot train out, which needs the map's error to
cancel across native contexts. Rule fixed before the data. Glycine alpha_L's own part is positive in every context,
training and held-out; the raw opposite signs are the free replicas' generic loss of native basins. Next, the user's:
the absolute test needs a selection-free glycine reference (Phase 43 step 4(b), or all-atom maps). Files
`/project/trsosnic/yinhan/checks/rama_context_20261130/`.

### Phase 51 - which trained group carries pre33's test 1 gain? (STARTED 2026-11-30, user)
Outcome: the side-chain file. User 11-30: "yes. let's run the cheap runs first". The engine alone is accuracy-neutral
(Phase 42 item 7). Six swaps of one `up_03` file into ff2.1, on test 1's panel (`checks/swap_u3p_20261130/`): read
11-30, sidechain.h5 alone +0.027 TM, rama.dat alone +0.008, unresolved (findings 1.53); reverse swaps not run. It led to
ff3.0's weaker Rama prior (Phase 52).

### Phase 52 - ff3.0: ff2.1 retrained on the tear-fixed engine with a weaker Rama prior (STARTED 2026-11-30, user)
User 11-30, shown that pre33 (`ff3x_u3p`) left the Rama library at ff2.1 and that its gain is the side-chain file: "the
spring pulling the rama map is too strong ... re-train from ff2.1, but do not pull this hard ... allow the points on
rama map we knew is defective (GLY alpha L and R) ... very few data points like PRO beta, PRO alpha L ... held tighter";
"I want to merge this train with tear debug"; "make this run ff3.4". Design and check: `ff30.md` (repo root).
1-4. [x] Glycine's own shared offsets withdrawn (user 11-30: "you treat GLY alpha R and L differently with others ...
   use it as a measurement"; findings 10.85). Decisions (user 11-30): the thin cap under 5 sites at 0.01; the law
   0.50 / 100 for every residue. Run `upside3-train-core/training/ff34`, chain released 17:04 11-30.
5. [x] Each epoch's four tests read (`ff30.md` "Resume here"). `f34_03` passes all four and beats ff2.1 on test 1 (TM
   +0.023 [+0.011, +0.037], Ca-RMSD -0.205 [-0.350, -0.076] A). `f34_05` to `f34_09` fail BBA. `f34_02` and `f34_04`
   each waited on one TM4 seed; ff30_fullval_todo.md (12-04) records both passing all four, none of the three
   dominating.

### Phase 53 - the full validation of ff3.0 (`f34_03`) on the tear-fixed engine (STARTED 2026-12-04, user)
User 12-04: "we most likely will adapt f34_03. It gives best TM score and RMSD, and holds all test cases. Start running
full validation set for it"; scope "Full suite + ff2.1 refs". Session checklist: `ff30_fullval_todo.md` "Resume here".

**Decisions.**
* Every run on the tear-fixed engine (`upside3-core`, `env_upside3_core.sh`; h on `upside3-train-core`, whose engine
  regresses bitwise equal to it, Phase 49 item 5a). The fix moves dynamics broadly, so ff2.1 is rerun there as the
  reference; ff2.1 runs from Upside 2, A231 or A241 are not compared.
* The suite is pre33's (Phase 38 item 32) minus what the checkpoint tests already measured on this engine (BBA and BBL
  native, glpG TM4): Peng's other 30 arms per force field with a collector; the mdCATH panel (89 domains, dt 0.009)
  with TM and Ca-RMSD; h, the unfolded state's residual H-bonds (24 proteins), through an Upside 3 port of `unf_hb`.
* Cost: Peng about 62,000 SU for the 60 arms (149,544 SU left on 12-04); mdCATH about 185 SU a panel; h about 100 SU a
  force field.
* **Rule, fixed before any result** (pre33's, item 32): against ff2.1 on this engine, mdCATH mean TM (paired over
  domains), Peng's native and de novo mean TM (16 proteins each, paired, his scorer) and h (24, paired). f34_03 passes
  if no TM interval lies wholly under 0 and h's interval does not lie wholly above 0. mdCATH Ca-RMSD is reported
  beside it and decides nothing. The release was the user's call: `f34_03` adopted 12-04, named ff3.0 12-19.
* **Revised 12-19, after h's result (user: "check if [h] is claimed by Jumper or Peng, if not we do not need it", then
  "ok"): h leaves the rule.** It is our own measure (Phase 38 item 13, 11-09), which neither Jumper nor Peng uses, and
  from one native-start visit it mixes residual structure with unfolding speed (step 4). The rule's unfolded-state
  test is now Peng's own, the residual H-bond ratio at Tm (JCTC 2022 Fig 3B, S7), read from Phase 54's melts and fixed
  before any of their results (Phase 54 step 6); f34_03 fails it if the paired interval lies wholly above 0. h's
  numbers stay in the record beside and decide nothing.
* Check dir `/project/trsosnic/yinhan/checks/ff34_fullval_20261204/` (README, `submit.sh plan|apply`); Peng's runs in
  `upside3_validation/peng_core/runs/`; panels `ff3_selection/runs_mdcath/mdcuc_{ff21,f34_03}`.

**Steps.**
1. [x] Peng: 60 arms and the collector submitted 14:35 12-04 (`submit.sh plan`: 64 of 64 jobs pass `--test-only`).
2. [x] mdCATH: both panels and the read (`read_mdcath.sbatch`, afterok both), submitted 14:35 12-04.
3. [x] h: the Upside 3 port (`h/README.md`, through ff3.0's own trainer: native-basin wall only, SARW reweighted to the
   unfolded rungs), checked on 3a02 at 1000 tu (no assert, finite, KE/1.5kT 0.986-1.026, SARW weights bitwise the
   trainer's); both force fields submitted 22:42 12-04.
4. [x] Read by the original rule, complete 12-15: mdCATH and Peng pass, h fails, so f34_03 failed that rule on h
   alone. Under the 12-19 rule (Decisions) f34_03 passes: Phase 54's residual H-bond ratio, f34_03 - ff2.1, is -0.003 [-0.050, +0.041] over 13 designs (final, 12-23); the release is the
   user's.
   * **Peng, read 12-15** (`peng_f34_03.txt` DONE 09:58 12-14, 64 of 64 scored). Health first: every arm's final
     frames finite, KE/1.5kT on the last chunk 0.999-1.016. Rule: native -0.009 [-0.037, +0.020] p 0.71 (f34_03 0.548,
     ff2.1 0.556, lower in 8 of 16), de novo +0.036 [-0.005, +0.084] p 0.19 (0.418, 0.382); neither interval lies
     wholly under 0, so Peng passes. The native arms ran `--seed 1` in every chunk (next item).
   * **Peng's seeding changed mid-run, 01:18 12-09** (user: "do make sure you randomize the seeds", then "go with your
     recommendation"; findings 10.86; the check dir's README "Corrections"). Every chunk had run `--seed 1` from round
     0, replaying the first chunk's noise; peng_core's `bench_run.py` now draws a fresh seed per chunk. The native arms
     and every chunk started before then ran seed 1; the 16 de novo arms still running take fresh seeds from their
     next chunk, both force fields alike. The readout says so beside the table.
   * **h, read 23:40 12-04: f34_03 fails by the original rule** (beside since 12-19). 24 of 24 proteins in both, KE/1.5kT 0.998-1.018, all finite;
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
6. [x] De novo 44-domain panel, beside the rule (user 12-15 at the next deck's domain panels: "We probably need de novo
   for it", then "All 44, 1 M tu"; `checks/ff34_fullval_20261204/denovo44/README.md`): step 5's design on all 44 Charron
   domains (50-76 residues), both force fields, 88 arms, at 1 M tu, half step 5's length, for the allocation (2 M tu
   would cost about 48,400 SU against about 40,800 free). Cost about 24,200 SU, from sacct of step 5's 60 arms (10.7 SU
   per residue per arm at 2 M tu, less 138). Read rule fixed before any result, as step 5's. Login-node sandbox and
   `submit.sh plan` (88 of 88 `--test-only`) passed 12-15. **Submitted 21:27 12-15** at the user's go (50422591-50422678,
   remote_jobs.md). All 88 COMPLETE and read 19:55 12-17 by the ff3_paper session (`denovo44_f34_03.txt` md5
   17c89402; all 88 finite, KE/1.5kT 1.002-1.008): f34_03 - ff2.1 mean TM -0.002 [-0.016, +0.012], p 0.89, no
   difference. Scores drawn on the deck's slides 20-21 (`figs/ff34/denovo44_scores/`).

### Phase 54 - ff3.0's temperature calibration by Peng's method (STARTED 2026-12-10, user)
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
* **Residual H-bond ratio at Tm, Phase 53's unfolded-state test since 12-19** (Peng's Fig 3B and S7; fixed 12-19 in
  `tcal/README.md` before any H-bond of the melts was read; findings 11b). Per melt, the rung nearest the H-bond fit's
  Tm; its H-bond counts after the drop in bins 1 H-bond wide, smoothed [1, 2, 1] / 4; split at the deepest bin, a bin's
  depth being its density over the lower of the highest bins on either side (side peaks from 0.1 of the highest bin);
  bimodal if that depth is below 0.8 (Peng's figure: his FF1+ dip is about 0.7, his unimodal FF1 has none), else split
  at the fitted plateaus' midpoint and flagged. r = mean count at or below the split (DSE) over the mean above it
  (NSE). Paired f34_03 - ff2.1 over the designs that pass coverage under both,
  95% interval by bootstrap over designs and 10 time blocks a melt; f34_03 fails if it lies wholly above 0, and the
  verdict is final only at 13 of 13. Beside: each melt's r and means, the bracketing rungs, the halves, and
  HEEH_rd4_0097 against Peng's FF2 5.8 / 20.8 = 0.28.
* No parameter file changed while the calibration was measured. ff3.0's T_ref_K and its MARTINI tables followed at the
  user's word (step 9).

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
6. [x] The residual H-bond ratio (Decisions), installed 02:35 12-19 before any melt was extracted (`results/` absent):
   the rule in `tcal/README.md` (md5 cc62ce32), the code in `tcal_fit.py` (3b90c2af; backups
   `.bak_pre_hbratio_20261219`). `selftest` on 26 synthetic H-bond melts at Fig S7's HEEH means: split within 0.72
   H-bonds of the density minimum, r within 0.0034 of the ratio there, a unimodal case flagged; the method reads
   0.017-0.024 under the state labels (its own bias, findings 11b). Null check beside: 20 pairs of alike synthetic
   force fields, the interval held 0 in 20. `read()` run end to end on synthetic melts (extract replaced) and the new
   functions in midway2's env (python 3.9.18, numpy 1.23.5).
7. [x] The final read, 15:16 12-23 (50466912, submitted by the ff3_paper session; `tcal_result.txt` md5 c8b9e60a), all 13
   designs covered under both force fields, every rung finite with KE/1.5kT 1.003-1.007. ff3.0: c 0.640 [0.630, 0.650]
   Rg, 0.645 [0.632, 0.657] H-bonds, so 298 K is T_up 0.926 [0.913, 0.941] / 0.919 [0.903, 0.938], 1 T_up is 321.8 K and
   E_up 2.676 kJ/mol (Rg). ff2.1: c 0.680 / 0.682, T_up 0.872 / 0.869. Halves agree within 0.004 (ff3.0). Residual H-bond
   ratio, f34_03 - ff2.1: -0.003 [-0.050, +0.041], f34_03 passes (Phase 53). Shared rung 0.995: EEHEE_rd3_1049's two runs
   DIFFER (Rg 16.75 against 12.73, 5 block SE; H-bonds 5.33 against 12.60), the other six agree within 3; by the README it
   decides nothing, and without that design c moves by at most 0.001. dG(298 K) against experiment over the 13:
   Pearson 0.31 for ff3.0, 0.44 for ff2.1 (beside). First read, 12-19 (ff3_paper session):
   all 26 COMPLETE 07:03; the first read crashed in the H-bond ratio. f34_03 melts 7 of 13 designs above the FF2
   ladder (not covered on either observable); ff2.1 covers all 13. ff2.1 read by the script's own functions
   (`tcal/diag_20261219/`): c 0.680 [0.670, 0.687] Rg, 0.682 [0.672, 0.690] H-bonds, 298 K at T 0.872 / 0.869.
8. [x] Coverage reruns (user 12-19 "repair the temperature calibration"; chose high-T rungs only, about 4,500 SU,
   over a full 20-rung rerun, about 12,800, with 21,306 SU left). README "Coverage reruns", fixed before any of their
   frames: 7-replica T-REMD on 0.995-1.073 (the FF2 ladder's T^2 spacing continued) for the 7 f34_03 designs at
   Table S3's times, joined to the first run's 14 rungs, the 0.995 rung an overlap check. `tcal_fit.py` reads
   per-melt ladders, the ratio only where covered, calibration over covered designs (INTERIM below 13 of 13);
   `selftest` unchanged on the FF2 ladder plus a Tm 1.000 case (Mac). Backups `*.bak_pre_hi_20261219`. Submitted
   14:01 12-19 by `submit_hi.sh apply` (50441466-50441472, all R; configs identical to the first run's apart from
   path strings); the last, HHH_rd3_0008, COMPLETE 15:06 12-23; read in step 7.
9. [x] ff3.0's scale in the hybrid (user 12-23: "yes", to T_ref_K 321.8 K and the MARTINI rebuild).
   Code: `parameters/<ff>/T_ref_K.dat` is the only source of the scale (`py/upside_units.py`); each force field has its
   own `martini.h5` (ledger A243). Checks 12-23: ff2.1's tables rebuild to the installed ones (4e-13, side-chain
   table 1.7e-6 relative, float32) and a short 1rkl preparation is unchanged to rounding; ff3.0's tables are ff2.1's
   times 1.0894600, its preparation runs at 0.942 T_up. glpG (user "yes rerun them", on beagle3 GPUs): the paper's
   four ff3.0 runs only, at the same kelvins and seeds (303.15 K; ladder 245.41-315.53 K, T_up 0.7626-0.9805); the
   other epochs' and ff2.1's runs stand. Jobs: `remote_jobs.md` row glpg-ff30cal. Read 12-24
   (findings 11b): healthy, but less helical than the old runs; ff3paper's paragraph rewritten. Open (user): whether to
   separate the cause (warmer release or stronger lipid energies).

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
3. [x] RNase HI read 04:00 12-20 (`l2/l2_2RN2.txt`, exchange `l2_2RN2_swaps.txt`; `upside3.md` L2): unresolved
   under both force fields. The native starts hold (f34_03 -19.98 [-25.30, -19.08], ff2.1 -4.28 [-10.05, -3.62] E_up
   at 0.80, weighed against hot-rung globules only); the coil arms never fold (TM at most 0.32) and sit in compact
   globules at 0.80 whose mean energy lies 18.0 (f34_03) and 11.5 (ff2.1) E_up above the native's. Coil walkers made 6
   and 9 round trips through the melt and came back into globules each time. By the branches, sampling is extended
   and no design change is chosen on it; how to extend is the user's call. The extractions needed 16 cores and 5 h
   (README "Operate").

### Phase 56 - the Upside 3 implicit membrane model: Peng's, retrained on ff3 (DONE 2026-12-20, user)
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
* **Compute: midway3 caslake CPUs, files on `/project`** (17 steps, CD-channel3's length). **Revised 12-18**: the line
  ran on beagle3's CPUs from 12-17 (user: "Use beagle3 CPU, but avoid their harddisk"; no SUs), until a complaint
  12-18 that CPU-only jobs sat on beagle3's GPU nodes. The GPU trainer cannot take it: the membrane nodes
  (`cb_surf_membrane_potential`, `hb_surf_membrane_potential`, the channel score) have no device implementation and
  `ConDivMembrane.py` no GPU path. User 12-18: "if you think we have enough SU on midway2/3, run them there"; caslake
  was chosen over broadwl for its start estimate (same day against a day later), faster cores, and beagle3's platform
  (el8, glibc 2.28), on which steps 0-9 ran. The remaining 7 steps and the new model's validation arm cost about
  2,900 SU of 24,966 (12-18). Both membrane trees use the GPU tree's portable runtime (`env.sh`, `pyrt` and `.venv`
  on `/project`), and `/beagle3` holds none of the line's files.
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
5. [x] The score fix (decision above). Mac, done 12-16 (findings 11h): the smooth score in `surface.cpp` and its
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
   was submitted 10:33 12-17. Steps 0-9 ran on beagle3 (1.65-2.3 h each); the chain was cancelled during step 10 at
   10:31 12-18 and resumed on caslake from step 9's checkpoint (decision above; remote_jobs.md). The cross-platform
   regress compare of 12-17 found last-bit differences only, so the move changes the trajectories' chaos and not the
   model. The chain finished 08:00 12-19, 17 of 17 steps; steps 10-16 read healthy (KE/1.5kT 1.009-1.014, C-N at
   most 2.09 A, 5h36 at 1.99 and 1.96 A in its two later visits). The model is step 17's `membrane.h5`.
6. [x] Validation (decision above). **PASS, 08:25 12-20** (`upside3-train-memb-smooth/validation/compare_f34_03_memb.txt`,
   md5 b140e8ab; findings 11h). New less reference over the 54 proteins, 95% interval: TM-score +0.045 [0.034, 0.057],
   slab fraction -0.029 [-0.045, -0.015] (margin 0.05), depth -0.05 [-0.27, 0.17] A, tilt -2.28 [-3.31, -1.26]
   degrees; every run of both finite, peptide C-N at most 2.08 A, KE/1.5kT 1.005-1.008. The slab loss is mostly 4zdy,
   4lxj and 5hk1 (527-650 residues: 0.84-0.94 to 0.59-0.72), in all four copies from the first quarter on and steady,
   their TM-scores higher than the reference's; not diagnosed, and the rule's mean decides. Installed 12-22
   (user: "put it in the release folder, and make sure the example file can call it") as `parameters/ff_3.0/membrane.h5`
   (md5 69a78e2d; the repo only, no cluster tree). `example/08.MembraneSimulation/1.channel.run.py` now names ff_3.0 and
   its `rama.dat`; a 100 tu run of it is healthy, its config arrays bitwise the validation writer's. The other membrane
   examples use the plain or curved potential, untested with these tables, and stay on ff_2.1. Set up 12-16: `heldout.py`, `val_list`, `validate.py` (run, compare),
   `validate.sbatch`; inputs from current OPM files by `build_inputs.py` (4xp9's ligand 1WE and 3wmg's macrocyclic
   peptide chain B removed from the copies read). Local checks: TM-score equal to the validated reference code at
   stride 1 and within 3e-5 at the stride used; the trainer's refactored config writer gives a config equal to the old
   one; 2XOV at 600 tu under Peng's model and under f34_03 with ff2.1's tables healthy, compare end to end. The
   reference arm ran on beagle3, complete 12-18 (54 of 54, 455 core-hours). The new arm, model `f34_03_memb`
   (f34_03's core and step 17's `membrane.h5`), runs on caslake from 01:05 12-20 (remote_jobs.md memb-val) in a
   validation directory of its own, `upside3-train-memb-smooth/validation/`: the channel score is the engine's, so
   each arm runs on the engine its tables were trained on, Peng's on the voxel tree and the new model on the
   fixed-score tree. The two directories' `validate.py`, `validate.sbatch`, `env.sh`, `val_list` and `upside_input/`
   are md5-equal; their trainer copies differ only in docstrings and srun's `--exact`.

### Phase 57 - the expanded set: split and inputs, the trainer tested on beagle3 GPUs, its disk use (STARTED 2026-12-19, user)
User 12-19: "1. split the training and validation dataset for expanded dataset we downloaded on midway. 2. test and
debug training on beagle3. 3. Make sure the training do not overflow too much disk quote, maybe delete trajectories
after each round of training?" Continues Phases 45-47; the GPU trainer is Phase 48's. The force field this set trains
is ff3.1 (user 12-21; "Retired trainings" above); 12-21 the user asked for the beagle3 test ("do the beagle3 test").

State found 12-19: the download is complete in `/project/trsosnic/yinhan/trainset_expanded/` (803 M; 1,669 mmCIF,
2,852 AlphaFold models). `check_structures.py`: one row fails (2XSKA, 93 observed residues against the list's 95);
17 entries have no legacy PDB file (mmCIF only, which the check reads). Trajectories are already deleted at the end of
each visit (`analyse_visit`); what a step leaves is measured on ff3.0's CPU run: 162 MB and 299 files, of which
`checkpoint.pkl` 67 MB, the 57 engine logs 57 MB, the 57 `divergence.pkl` about 35 MB. The repo's `ConDiv.py` is ff3.0's
run's but for one unused line; the GPU tree `upside3-train-gpu-core` (CUDA build `obj_g11` of ff3.0's source; `py/`
equal to `upside3-train-core`'s) still holds the `rama_basin.py` and `set_priors.py` that predate ff3.0's training,
and ff3.0's depth law was set by a cluster script (`checks/ff34_20261130/seed_ff34.py`), not by the repo's `seed.py`.

**Decisions (user 12-19, from the options put to them):** the list's own split ("Use existing split"); the crop code
before any beagle3 test ("Write crop code first", Phase 47 item 3); prune what no later step reads ("Prune what no
step reads"); the test on 2 beagle3 nodes, 8 A100s. Mine: the test set is 3 minibatches of 57 so that two epochs,
the previous-visit read and the pruning all run within hours; files on `/project`, none on `/beagle3`; ff3.0's depth law
(0.50 / 100, capped at 0.01 under 5 sites).

**Decisions (user 12-21, answering the five open points):**
1. "allocate the GPU for me": mine. **32 A100-40GB (beagle3's per-user cap: 8 nodes of 4, one heterogeneous job of 8
   components) and minibatches of B = 129** (32 steps an epoch). Under the device-memory model and findings 1.51's A100
   visit time (random deals, `checks/beagle3_expanded_20261221/set/gpu_need_b.py`): B 129 needs 20 GPUs at the median and 23 at most,
   steps 66-79 min, an epoch 39 h; B 172 needs all 32 for its worst minibatch, steps up to 158 min; B 86 on 24 GPUs,
   54 h an epoch; B 57 on 16, 81 h. A100 rather than A40: only the A100's visit time is measured. Recalibrated by the
   test's walls before the full run (step 9).
2. "start from ff3": ff3.1 starts from `parameters/ff_3.0` (five files, `rama.dat` `4058b86c`), the test too, so
   `seed.py` centres every prior on ff3.0.
3. "the more proteins we use in each step the better" (Jumper): B from the set's deal, not a constant (step 7). The
   gradient is summed over a minibatch and the priors and depth rounds are counted once an epoch
   (`steps_per_round = n_mb`), so B sets the Adam steps an epoch and the gradient's noise, not the data-prior balance.
4. "Do them before the full run": Phase 45 step 5's coordinate checks (step 8).
5. "We picked the ff3 checkpoint by TM score and RMSD": ff3.1's checkpoints are judged by ff3.0's TM-score and
   C-alpha RMSD tests (step 10).

**The crop design** (`upside3.md` 8.3.5 L5, the L5a pilot's code in `scratchpad/crop_pilot_20261129/pilot_crop.py`):
* The set's `pdb_list` gains a column: `-` for a protein trained whole, `start-end` (1-based, inclusive, in the
  prepared input's residues) for a crop of 100 residues at a seeded position (the pilot's rule). `Target.crop` holds
  it, None for whole proteins.
* A crop visit is 13 systems (restrained and 12 free; no SARW, so no DSE): every config lists the frozen residues' N,
  CA, C in `/input/fix_rigid/atom_indices`; the restrained replica walls the native contacts that touch the crop
  (`add_native_basin_restraint` with the moving mask, which for a whole protein selects every contact as now); MD
  only and re-centering off (the engine refuses both with fixed atoms). RMSD and Rg over the crop.
* The depths: native sites (`rb.init_state`) and NSE rows (`rb.accumulate_nse`) over the crop's residues; a whole
  protein's mask is all residues, so its counts and rows are unchanged.
* GPU groups hold one kind (one schedule a device process): `gpu_groups` splits the GPUs between whole and crop
  proteins, the split whose slowest group is fastest among those that fit device memory.
* Whole-protein results must not move: configs, native sites, rows and groups bitwise equal before and after.

**Steps.**
1. [x] Inputs: `training/sets/expanded/build_inputs.py` writes what the trainer reads (`<code>.fasta`, `.initial.pkl`
   in FF2's (3N, 3, 1) layout, `.chi`) from the mmCIF chain (PDB) or the model over `region` (AlphaFold), through
   `PDB_to_initial_structure.read_residues`; refuses a chain break; checks the sequence and length against the row;
   reports native non-proline cis peptides (Known Errors). Ran 12-19 (job 50441059) into
   `trainset_expanded/upside_input/{train,val,test}/`, one row a protein in `build.tsv`: written train 4,128, val 185,
   test 186 (7 renumbered for insertion codes); refused 22 (19 sequence differs from the list, all PDB; 2XSKA for its
   selenocysteine; one CD/DD1 atom-name clash; one backbone gap). Native non-proline cis peptides in 209 training
   proteins (188 large), 13 val, 6 test: the Known Error, still the user's decision. Read 12-20.
2. [x] Crop code (12-21): `ConDiv.py` (`Target.crop`, `moving_residues`, `fix_context`, the wall's moving mask,
   `crop_schedule`, `pack_groups`/`gpu_groups`, the window's analysis, `pdb_list`'s crop column), `rama_basin.py`
   (`init_state` and `accumulate_nse` take the moving mask), `seed.py`, `set_priors.py`;
   `sets/expanded/write_pdb_list.py` wrote `sets/expanded/pdb_list` (4,128: 1,714 whole, 2,414 crops of 100 at the
   pilot's seeded position; its counts equal the list's small/large split); `up.md` 1.4 documents `/input/fix_rigid`.
   Mac checks against the trainer before crops (cluster md5 `a59cf1f3` / `870a87f2`), scripts in
   `scratchpad/crop_check/` (session scratch): native sites, NSE and DSE rows, GPU groups at four device sizes and
   45 configs (10,143 nodes) bitwise equal, args aside; one visit's 22 divergence fields and final frames bitwise
   equal on shared trajectories (a boolean residue index first moved `mean_rg` by 1 float32 ulp, by memory order, so
   whole proteins are read unindexed); seeded checkpoints equal but for `Target.crop` and step 3's design. Crop visit
   (1WV3A 74-173 of 186, 1,000 tu, CPU): 13 systems, 258 frozen atoms moved 0, KE/1.5kT 0.99-1.02 on every system,
   rows (100, 12), no DSE; its epoch-0 visit continues the relaxation's final frames.
3. [x] A set of any size: `train_chain.sbatch` counts the run's `minibatches` lines (copied by `build_run.sh`);
   `seed.py` sets ff3.0's depth design (0.50 / 100, at most 0.01 under 5 sites), as `checks/ff34_20261130/seed_ff34.py`
   did.
4. [x] Pruning (`ConDiv.py` `prune`, after each checkpoint): the previous step's `checkpoint.pkl` unless it ended an
   epoch; the previous visit's `free_final.npy` and `*.up.output`. Fake run directory on the Mac: what stays is as
   designed; the test run checks it again.
5. [x] GPU tree: `upside3-train-gpu-core/training/` set to the repo's 12-21 (old as `.bak_pre_crop_20261221`,
   md5-checked; `remote_jobs.md` 1b), after Phase 59 step 4's cis sync; beagle3 nodes and A100 memory read before
   submitting. Read 12-21: 22 A100 and 22 A40 nodes, 4 GPUs and 32 cores each; the A100s are
   A100-PCIE-40GB. **A random minibatch of the expanded set needs 9 A100-40GB at the median and 12 at most**
   (`gpu_groups` under the device-memory model, 72 random minibatches; 22 fit on 8): a crop simulates its whole chain,
   so a 442-residue crop's ladder alone is about 12 GB. On 16 GPUs all fit, about 67 min a step and 81 h an epoch by
   findings 1.51's A100 visit time (24 or 32 GPUs: 68 h, the slowest protein's visit sets the step). The GPU path on
   the Mac's host backend (crop group 1WV3A + 1IAPA, whole group 1sb6 + 1twu, 100 tu): 26 device systems a group,
   KE/1.5kT 0.95-1.04, frozen atoms moved 0, crops no DSE, whole proteins DSE.
6. [x] (superseded) beagle3 test, 2 nodes x 4 A100s (the user's 12-19 choice kept): 3 minibatches of 57, 71 whole proteins and
   100 crops in the set's proportions, the first seeded draw (draw 32 of seed 20261221) whose minibatches all fit 8
   A100-40GB (chains 52-489; predicted steps 2.0-2.4 h, about 20 h with the relaxation). Submitted 12-21 as one job
   (`remote_jobs.md` row exp-gputest: relaxation, `set_priors.py`, the chain's link to 6 steps, a health read of every
   visit before pruning); held before it started and rebuilt from ff3.0 (decision 2; seeded checkpoint `a602b0c4`,
   round 0 ff3.0's map), released, then cancelled unstarted 12-21 when the user asked for the full run (step 9),
   whose relaxation and first steps are read by the same health checks. Run dir kept, never run. Health per step: finite, KE/1.5kT near 1, no peptide C-N past 2.5 A, frozen atoms fixed,
   no ladder over 1,000 E_up; step wall and disk after each step against the projection.
7. [x] The minibatch size from the deal (decision 3; 12-21): `initialize` takes the set's `minibatches` file
   (`ConDiv.py initialize <init_param_dir> <upside_input_dir> <pdb_list> <minibatches> <output_dir>`) and refuses one
   whose line sizes differ by more than one (so no protein is left out to make them equal; B vs B + 1 changes a step's
   sum by under 1%) or that does not hold exactly `pdb_list`'s proteins without a chain break; the unseeded
   random deal, its truncation to multiples of 57, the `minibatch_size` constant and `seed.py`'s re-deal and recount
   are gone. Checked on the cluster (`checks/beagle3_expanded_20261221/deal_check/`), old trainer against new by
   `build_run.sh`: upside456 from ff2.1 with ff3.0's inputs, and the test set from ff3.0, seeded checkpoints equal in
   every field once run paths are mapped (the Adam state compared by its fields), `rama_round_00.dat` byte-equal; a
   short deal and one of 58/57/56 refused, 57/57/56 accepted; the test run's own checkpoint (pre-deal trainer)
   reproduced by the final code. GPU tree synced (`remote_jobs.md` 1b, old as `.bak_pre_deal_20261221`).
8. [x] Data checks before the full run (decision 4; Phase 45 step 5), the rules fixed 12-21 before any result was
   computed, run by `training/sets/expanded/coordinate_checks.py` over the 4,499 written proteins (all three splits):
   * **Rg** (Jumper 2018 S1 Text p. 3: "random sample consensus linear regression [...] to identify outliers based on
     the relationship between log Nres and log Rg", no threshold given): Rg over each `.initial.pkl`'s N, CA, C (what
     the trainer simulates, a crop's whole chain); scikit-learn `RANSACRegressor` at its defaults (linear, residual
     threshold the median absolute deviation of log Rg), `random_state=0`, log N against log Rg, the three splits
     pooled; an outlier lies outside the consensus set, on either side.
   * **Exposed hydrophobic surface** (unannotated oligomers): the chain alone (the PDB entry's chain, standard
     residues, Biopython's altloc (highest occupancy); the AlphaFold model over `region`), heavy atoms, Biopython Shrake-Rupley (probe 1.4 A);
     a residue exposed at relative SASA 0.25 or more against Tien et al. 2013's theoretical maxima; hydrophobic the
     Kyte-Doolittle positive residues (I V L F C M A); f_h = exposed hydrophobic / exposed residues; an outlier has
     f_h above the pool's median + 3 x 1.4826 x MAD.
   * **Fold leakage**: Foldseek `da3e1228`, `easy-search --exhaustive-search 1 --alignment-type 1` (TM-align), queries
     the written training proteins with `fold_checked` false, targets the written val and test proteins, both as
     their prepared N, CA, C; a leak when the TM-score normalised by either chain (qtmscore or ttmscore) is 0.5 or
     more (the same-fold level).
   A training protein flagged by any rule leaves `pdb_list`; val and test proteins flagged by the first two are
   recorded for when those sets are used.
   **Ran 12-21 on the Mac (4.8 min; findings 1.54; outputs in `checks/coordinate_checks_20261221/`).** The hydrophobic
   rule flags 48 training proteins, plausibly (lone helices, hairpins). The Rg and fold rules fail their controls: the
   Rg default flags 19% of Jumper's own 456 and mostly compact small proteins (727 in the pool); the fold rule flags
   93.0% of the 2,287 CATH-checked training proteins, which share no topology with val or test (unchecked 91.3%).
   Proposed, calibrated on those controls: Rg one-sided above the least compact of the 456 on their line
   (Rg = 2.11 N^0.391), 673 training proteins; fold above the control's 99th percentile (best TM 0.767), 204. With the
   hydrophobic rule they drop 841, leaving 3,287 (25 minibatches of 131-132). **User 12-21: "Go with your
   recommendation, start training, debug and monitor. Make sure it is on beagle3, and we have enough space on hard
   drive."** So: the three rules as calibrated (in `coordinate_checks.py`), the pools as they are (Phase 45 step 6:
   no 3:1 draw), and the full run started on beagle3 in place of the test (65635188 cancelled unstarted 12-21: it
   would have held 2 of the user's 8 beagle3 nodes for 20 h; the run's relaxation and first steps are read by the
   same health checks).
9. [x] The full run, submitted 12-21 (`remote_jobs.md` row exp-ff31, job 65637053): `coordinate_checks.py` with the calibrated rules
   reproduces the 841 (table `sets/expanded/coordinate_checks.tsv`); `write_pdb_list.py` wrote `pdb_list` (3,287:
   1,183 whole, 2,104 crops, 68% AlphaFold) and `minibatches` (25 of 131-132, the pools as they are, user 12-21); input
   dir `trainset_expanded/ff31_input` (hard links and ff3.0's `rama.dat`); run `upside3-train-gpu-core/training/expanded_ff31`
   from ff3.0 (seeded `d3e402cf`; 329 proteins held out of the depth updates; 1,987 of 5,040 depths capped under 5
   sites). This deal needs 19-27 A100-40GB a minibatch under the model, so 32 (8 nodes): steps 70-84 min, an epoch
   32 h, 10 epochs 14 days (28 GPUs: 77-98 min). `start_chain.sbatch` runs the relaxation, `set_priors.py` and the
   chain to 250 steps. Disk at submission: /project 605 G and 563k inodes free; projected 25-30 G and 100-160k files
   for 10 epochs after pruning, to be measured on the first steps.
   - [x] The trainer is ff3.0's (checked 12-21 against the f34 run, `upside3-train-core/training/ff34`; script
     `checks/beagle3_expanded_20261221/dump_state.py`). ConDiv.py's and rama_basin.py's diffs are crops (whole proteins
     unchanged), the deal from a file, the cis-aware `read_fasta`, the GPU groups' split and `prune`; the protocol
     constants are equal (lambda 0.3 every epoch, the depths alone take the DSE, the SARW on the round's map with the
     H-bond, burial and rotamer terms zeroed, side chains held in epoch 0 then 0.0125, T 0.8-1.1, dt 0.009, 8000 time
     units, the native-basin wall, 10% held out); set_priors.py differs by the crop mask. The seeded checkpoints agree
     in every setting: depth mode graded, 0.50 / 100, at most 0.01 under 5 sites, the same Adam rates, priors centred on
     the start (ff3.1: ff3.0's six files, byte-equal; depth offsets 0); only the data differ (3,287 proteins, 25
     minibatches, 329 held out). Engine source equal between the two trees; the GPU build is the run's sampler.
   - Sharing beagle3 (user 12-21 "put bioemu2 first"): the run takes this account's whole beagle3-prio allowance (8
     nodes, 32 GPUs, 256 CPUs), so the ff3paper BioEmu2 Ferrari campaign (55 one-GPU jobs) runs first and the run
     waited on it by an `afterany` dependency. All 55 completed by 22:15 12-21, and the run has waited for 8 whole
     A100 nodes since then, first among beagle3's eligible jobs. No other beagle3 job of this account goes on while it
     waits or runs, since one holds its start and each 48 h relink.
   - [ ] Monitor: health of every relaxation and step directory before it is pruned; walls and memory against the
     models; disk and files per step; debug anything that fails (NO GUARDS).
10. [ ] Checkpoint tests (decision 5): ff3.0's four (`checks/ff34_20261130/submit_ckpt_f34.sh`), on the same CPU test
   tree (`upside3-core`): test 1 the 44-domain panel's mean TM-score and C-alpha RMSD (`read_t1_f34.sbatch`), read
   against ff3.0's own panel (`ff3_selection/runs/f34_03`) because ff3.1 starts from ff3.0 and must beat it (ff3.0's
   was read against ff2.1's, `uc_ff21`); tests 2-3 BBA's and BBL's Peng native arms; test 4 the four seeded glpG TM4
   releases. Copied with names and paths only once the run exists: with the run's 25 minibatches an epoch's force
   field is `epoch_EE_minibatch_24/averaged/` and the burial-scale check reads 25 logged values.
11. [ ] Report: the run's health and walls, the epoch cost on 32 GPUs, disk per step, the data checks' results.

### Phase 58 - name the release ff3.0 and retire the earlier trainings (DONE 2026-12-19, user)
User 12-19: "since we have set this as 3.0, you should change where it says 3.4, including pptx and all md file, and
cleanup these failed trainings before 3.4". The user's choices: rename the names and the release directory, keep
historical paths and tags; the cleanup covers the repo and the records. Cluster data is untouched.
- Names: the checkpoint `f34_03` of the training called ff3.4 (Phase 52) is ff3.0, the released force field; the
  trainings before it are `pre30`, `pre31`, `pre32`, `pre33` and `pre3x` ("Retired trainings" above). Paths, run, job
  and Slurm names and tags keep their spelling (`f34_03`, `ff_3.4_03`, `training/ff34/`, `ff34_fullval_20261204`,
  `glpg_ff34_*`): they name real files, and Phase 54's seven coverage reruns read `ff_3.4_03` until about 12-27.
- Epochs: the records and tags count from 0 (`f34_03` is the fourth epoch, 32 steps); the paper and slides count from 1
  (epoch 4).
- Files (plain `mv` and copies, unstaged): `ff34.md` renamed `ff30.md` and `ff34_fullval_todo.md` renamed
  `ff30_fullval_todo.md`; `parameters/ff_3.0/` replaced by ff3.0's six files, copied from the cluster's `ff_3.4_03` and
  md5-checked (rama.dat `4058b86c`); `parameters/ff_3.1/` deleted (restorable from git); pre30's two `.bak_armM` files
  moved to `backup/retired_pre30_params_20261219/`, and the local training directories `training/ff30_gly_local`,
  `gly-sym`, `glyprobe_bio1_local` and `glyprobe_bioT1_local` to `backup/retired_pre30_training_20261219/`.
- Records: the names in this file changed throughout, the "Retired trainings" section added, and the phases about
  retired trainings (11, 14, 17, 21, 29, 30, 32, 33, 37, 38, 41, 42, 44, 49, 51 and the early list) condensed under
  their old headings and numbers, which other files cite.
- Purge (user 12-19: "The ff3.0 should point to current deployed (ff3.4) from now on, and maybe we do not even need any
  of the pre 3.0 debug versions at all, check if you can completely delete them"; chose: cluster "Delete, keep
  paper-cited", HDX hold "Delete them too", local "Delete both", `ff_3.0` dirs "Copy ff3.0's files"). Every cluster
  `parameters/ff_3.0` (nine trees) now holds md5-checked copies of `ff_3.4_03`. Deleted locally: `parameters/ff_3.1`,
  `common/rama31.dat`, the `backup/retired_pre30_*` moves, `training/baseline`, the pre30-pre3x scratchpad run folders
  (3.3 GB); GroupMeetings/next's pre-3.0 files (83 MB, its glycine-map scripts now ff2.1 and ff3.0 only). Cluster:
  readers repointed, then purge job 50443843 (82 GB; remote_jobs.md "Retired trainings" lists what stays: the files the
  ff3.0 paper cites and the GPU sandboxes' link targets). The records keep their history sections.

### Phase 59 - native non-proline cis peptides held cis (DONE 2026-12-21, user)
User 12-20: "fix the non-proline cis peptide first, maybe by expand the ff to include it" (findings 3.18; before Phase
57's beagle3 test). The user's choices: the residues beside such a bond read their ordinary Ramachandran maps ("Ordinary
maps": ff2.1's NDRD library has no cis non-proline map); the marks go into the expanded set and every new preparation,
not upside456 or the membrane sets ("Expanded set + new preps"), so ff3.0's and the membrane model's inputs stay as they
were trained on.

Measured 12-20 (`/project/trsosnic/yinhan/checks/cis_20261220/`): non-proline |omega| < 30 deg in 130 of 312,044 PDB
peptides (0.042%) and 125 of 521,168 AlphaFold ones (0.024%), the reported 0.03-0.05%; 13 more at 30-90 deg; the rest
of |omega| < 150 is trans's tail (120-150). upside456 has 28 at |omega| < 90 in 25 proteins (not changed). The
residues beside a cis bond sit in allowed basins, 77-80% beta/PPII against 42% overall.

**Design.** Upside's cis-proline path, generalised: a `*` in the FASTA before any residue marks the peptide bond before
it cis, by the rule that already makes a proline `CPR` (|omega| < 90 deg of the residue before). `CPR` stays the
cis-proline residue type, with its own maps; the cis state is a separate per-residue flag. `Spring_omega` holds a cis
bond at 0 with the same k (30) as trans and `CPR`; the device engine already takes per-bond targets, so no engine change.
`/input/sequence` is unchanged.

**Steps.**
1-2. [x] Code (12-21, unstaged): `upside_config.read_fasta` returns the sequence and the cis flags (`*` before any
   residue), and both omega writers take their targets from the flags; its five callers in `training/` take the
   sequence. `PDB_to_initial_structure.py`: `Residue.cis`, the FASTA written by `fasta_code` (the unused `aa_num` and
   the `*P` entry of `three_letter_aa` removed; `one_letter_aa['CPR']` is `P`). `build_inputs.py` writes and counts
   from the flags.
3. [x] Checks on the Mac (`scratchpad/cis_20261220/`; the Mac engine rebuilt from the unchanged source first, since
   its 10-27 build lacked current symbols and `obj/`'s CMake cache pointed at Homebrew's Eigen 5 (reconfigured to
   `eigen@3`), the old binaries kept as `obj/*.bak_oct27_20261221`): the 28 fixtures' FASTA
   files equal (1dfn's `*P` included), configs differ only in recorded paths, `regress.py compare` 0 of 4,055 arrays.
   `node_fd` on two marked configs 0 bad, `Spring_omega` included. Reproducer AF-Q94758-F1 (P48-T49) and 4HHXA
   (V39-G40), 4 seeds each, T 0.8, 10 tu: unmarked, past 90 deg at 0.16 tu in 8 of 8; marked, cis in 8 of 8 (largest
   |omega| 24-36 deg), KE/1.5kT 0.96-1.01 over 5-10 tu (findings 3.18).
4. [x] Cluster (12-21): `upside3-train-gpu-core`'s two `py/` files and its `training/{ConDiv,rama_basin,seed,
   set_priors}.py` set to the repo's (the old trainer files cannot read the new `read_fasta`; this is also Phase 57
   step 5's trainer sync, to be repeated after the crop code), old as `.bak_pre_cis_20261221`. Trainer configs of
   1a62, 1aba and 1cqy (upside456; 1aba and 1cqy with `*P`) and two expanded proteins bitwise equal before and after but
   for recorded paths and three options the repo removed; a marked FASTA moves only `Spring_omega/equil_dist` at its
   bond. `trainset_expanded/build_inputs.py` set to the repo's. The rebuild (job 50450854, 3:05 on 14 broadwl cores)
   wrote `upside_input/`, the 12-19 build kept as `upside_input.bak_pre_cis_20261221`; `compare_build.py`: `build.tsv`
   equal, every `.initial.pkl` and `.chi` of the 4,499 proteins byte-equal, every FASTA equal once its new marks are
   removed, and the marks exactly the 268 expected non-proline bonds, in 228 proteins.
5. [x] Records: `up.md` (`Spring_omega`, the FASTA mark), findings 3.18, `training/README.md` and the expanded README,
   Known Errors, `remote_jobs.md`.
6. [x] ff3.0 unaffected (user 12-21: "make sure the added code does not affect the released ff"). No file under
   `parameters/` changed. FASTA level, PASS: the 879 FASTA files of ff3.0's inputs, selection and validation sets on
   both filesystems (619 distinct) read identically by the new reader, cis flags only at CPR, so a config built from
   any of them is unchanged (`checks/cis_20261220/ff30_fasta_check.txt`). A fresh preparation from structure would mark
   31 proteins: 25 of upside456 and 6 mdCATH validation domains (1dglA00, 1nf8A00, 2c3gA00, 3a57A00, 3waqA00,
   4cu9A00); Peng's benchmark, tcal and l2 none. Config level, PASS (job 50451341, 12-21): ff3.0's 456 trainer configs
   built by ff3.0's tree (`upside3-train-core/py`) and by the cis-mark code equal in every `/input` dataset and
   attribute outside `/input/args` (`checks/cis_20261220/cfg_all.py`, NaN-aware; its first run compared NaN as unequal,
   every glycine's `ref_pos` CB).

### Phase 60 - HX-MS cooperativity analysis in upside2-md-master (STARTED 2026-12-21, user)
User 12-21: "We are removing the CoF analysis, and replace it with analysis described in
~/Downloads/CoopTextSept2_V3.docx and ~/Downloads/CoopSept2_fig.pptx." The work is in the published 2.x tree
`/Users/yinhan/Documents/upside2-md-master`, folder `example/00.AnalysisScripts`, not in this repo. It is the lab's
HX-MS procedure (stretched-exponential fit: beta_exp, beta_chem, beta_rel = beta_exp / beta_chem, dG_eff, per-residue
beta maps, multi-state uptake overlays). User 12-24: it is "the analysis procedure we use for experiment, and the
simulation should reproduce the same figures". Knowledge in findings 5.9 to 5.11; midway data in `remote_jobs.md`
"Finished runs". Its notes live here (user 12-26), not in upside2-md-master.

Decisions:
- Baxa's notebooks (`last-stand-glpg.ipynb`, `last-stand-h145a.ipynb`) are the reference; step 0 equals a port of
  them to 4e-15. Shared math in `helpers/hxfunctions_clean.py` (`fit_peptide`, `max_d_reference`, `forward_d`,
  `chem_time_grid`, `pfave`, `rmsd_cutoff_auto`); filter thresholds are constants there, so experiment and simulation
  share them. beta in [0, 1], log10 time; each state fitted from its raw rows (H145A replicate 1 only).
- The simulation goes through the same procedure: step 4 supplies only each residue's open fraction
  f = k_obs / k_chem; step 5 computes %D at the experiment's time points, pD and T (D_max 100, D_fwd 0) and fits it
  with `fit_peptide` as state `Upside`; step 7 draws it in every figure.
- Step 4 floors open fractions at 1/N_eff (Kish) with an `at_floor` flag, in place of the PF cap of 1000; Upside
  peptides with every exchanging residue at the floor are not kept. Constant-T runs are analysed at their own T,
  REMD and pooled runs at `analysis_T`.
- RMSD filter (user 12-25: "Find a way to set up this RMSD automatically. It should be different for different
  proteins. If automatic setup is impossible, just set it as a parameter"): `rmsd_cutoff` = `auto` | A | `none`;
  frames above it get zero weight at the analysis T. The plan put the auto cutoff at the barrier top; it leaked
  unfolded frames in 79HIS and moved to the native side (findings 5.11).
- Config by module-level `os.environ.get(...)  # checkme`, as in the other scripts. Figures SciencePlots with basic
  colours; SciencePlots added to `install_python_env.sh`.
- The README covers Upside only (user 12-26: other MD engines are their users' responsibility); the `gromacs*`
  helpers stay gitignored.

Items:
- [x] P0 to P4, P6: COF removed (`hxfunctions_clean.cof`, the unused `helpers/function.py` routines, step 5's COF
  code); step 0 fits and CSVs; new `7.plot_cooperativity.py`; step 5 experiment against simulation; README, analysis.sh.
- [x] P8 notebook alignment; P7 simulation through the procedure; P10 RMSD filter; P11 README usage guide.
  Bugs fixed on the way: step 4 indexed a scalar T (since 095ea303); analysis.sh word-split `workflow_env` and did
  not pass `pD_corr` to step 4; steps 2 and 3 overwrote `pdb_id`, `sim_id`, `n_rep`; step 4's legacy time-grid
  fallback raised TypeError (3 placeholders, 4 arguments) without step 0 outputs (removed: the first glob covers it).
- [x] P9 Upside against HX-MS on every GlpG ensemble on midway (45 cases), plus new T-REMD 0.80 to 1.05 (findings 5.10).
- [ ] P5 deferred (scope 12-21): SI Fig 2 proteome beta_chem and the idealized curves of Figs 1 to 3.
- [ ] Publication review (user 12-26: "do you think it is ready to be published"). Checked 12-26: pyflakes (one real
  bug, the legacy fallback, fixed), README file references, no private paths or CoF remnants. The user committed and
  pushed it to master (840e5887, 12-26). The full driver run is done (below); its fixes await review and commit.
- [x] Merge master into `martini` (e2a8a933) and `martini-dev` (f3984cfc), pushed 12-26 (user: resolve
  and merge, then push). Resolutions are in the merge commit messages and findings 5.12. Tested on GlpG 79HIS T 0.85 (steps 0,
  4, 5, 7) against master: martini equal (step 4 open fractions within 3e-5); martini-dev differs only through its
  temperature-dependent pK_D2O.
- [x] Master's step 4 loaded the first `*_time_peps_*.npy` match (another state's, `pd9 H Sub`), so
  `r_square.csv` compared 0 peptides. 12-26 (user: fix it): `select_state_file` ported to master's steps 4 and 5
  (uncommitted). Local check: r_square now 49 peptides, every other CSV byte-identical.
- [x] Full `analysis.sh` run from trajectories (user 12-26): midway3 job 66025096, caslake, steps 0 to 7 in 31 min,
  exit 0 (tree and environment in remote_jobs.md, setup lessons in findings 5.13). Steps 2 and 3 equal the earlier
  per-step arrays for all 48 replicas; with the driver's settings, steps 0 and 4 to 7 match a local run to 1e-8
  except fit errors of 10 non-kept, ill-conditioned peptides; Table 1 WT 247-258 0.137, 249-258 0.602, 236-254
  0.609. Fixes found by it, all in master and uncommitted: quoted Slurm env list, `ANALYSIS_SCRIPT_DIR`, step 4's
  `HXMS_method` default `stretch_exp` (was `D_norm_uptake`, against the README table, step 5 and the driver), README
  Slurm section (compute-node Python, libstdc++, zlib).
- [x] Merge master fdfceff2 (the full-run fixes) into `martini` (fff7478c), `martini-dev` (98b559fe) and `upside4`
  (2dd7e17b, new local branch tracking origin), 12-26 (user). Conflicts in `analysis.sh` and `helpers/function.py`
  resolved as in the commit messages; the auto-merge's duplicate `select_state_file` import removed. Fake-sbatch test
  (spool copy): pre-merge job stops at `env`, merged branches run every step with the full file name; steps 4 and 5
  on GlpG match master's r_square. Pushed 12-26 at the user's request. Master README "Two things" -> "Three" (uncommitted).
- [x] Group-meeting slides 25-28 on these changes (`GroupMeetings/next/update_next_hxms.py`, 12-26).

Validation targets (manuscript, native numbering), all reproduced to the paper's rounding except substrate 249-259
(0.269 against 0.26): WT TM4 206-210 beta_rel 0.52 +/- 0.04, dG 10.0; TM6 258-265 0.89 +/- 0.08, dG 10.7; H145A
TM3 175-183 1.21, TM4 0.72, TM6 0.78. Table 1 (WT): 155-170 0.18, 184-205 0.23, 187-205 0.32, 190-202 0.33,
225-232 0.23, 236-254 0.61, 238-266 0.45, 242-255 0.26, 247-258 0.14, 249-258 0.60, 249-259 0.34. With substrate:
190-202 0.31, 236-254 0.43, 249-259 0.26.

## Known Errors / Blockers

* **HX-MS analysis (Phase 60)**: `data-info.csv` not received from Baxa. GlpG pD 9.0 / 6.0 and 296 K were recovered
  exactly from the notebooks' printed numbers, the all-D cutoff only to between 14 and 20 d, and t_min = 0 is assumed;
  prestin, KvAP and SLC need their own values. Step 4's experimental T search reweights a constant-T run to other T
  (N_eff about 1), so its T_optimal means nothing there (steps 5 and 7 do not use it). Upside's dG_eff is 0.6 to 5.5
  kcal/mol below the experiment in every GlpG ensemble (findings 5.10).
* **Native non-proline cis peptides in the inputs that were not re-marked** (findings 3.18; Phase 59): a FASTA `*`
  now holds such a bond cis, and the expanded set and every new preparation carry the marks. upside456 (28 bonds in 25
  proteins) and the membrane sets (5 of 45 training, 9 of 54 validation proteins) keep their old FASTA files by the
  user's choice (12-21), so `Spring_omega` still flips those bonds trans at a visit's start, where the one measured
  blow-up lived; the training contrast skips the first 200 tu. The engine's singular forces at a straight bond angle
  are not changed.
* **The GPU trainer is cleared for production** (Phase 48 items 11, 14): CPU and GPU agree on the tear-fixed engine,
  and beagle3 consumes no SUs (D6, 12-17). ff3.0 was trained on the CPU; training on the GPU after it is the user's
  decision.
* **JCTC article in draft (asked 11-25, started 12-15):** "Upside 3 and ff3.0: A Trained Ramachandran Potential and
  Explicit Membranes", in `/Users/yinhan/Documents/ff3paper` (its own plan.md); its ff3.0 calibration waits on Phase
  54's high-T rungs (memory `rama-map-jctc-paper`).
* **Upside 3 protein runs do not conserve energy without the thermostat** (11-02, Phase 35 item 11; findings 11g):
  1ubq at T 0.85 gains about 90 E_up per 1000 tu per copy (KE/1.5kT 1.12-1.14) on the CPU and the V100 alike.
  Production runs carry the thermostat. Not diagnosed; candidates are BP's early stop at tol 1e-3, cutoff jumps such as
  the H-bond's (findings 3.14 below A239), and dt 0.009. First test: `device_dyn.py nve` on the CPU at BP tol 1e-6 and
  at a smaller dt.
* **Upside 3's glpG hybrid with ff2.1 loses TM4 in preparation stage 7.0** (findings 3.15): the paper attributes the
  loss to ff2.1's untrained backbone Ramachandran potential, whose loop-only glycine statistics give an alpha_L bias
  applied to helical glycines (pre30 held TM4 on Upside 3). Which force field the Upside 3 hybrid HDX uses is the
  user's call; no Upside 3 hybrid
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
  HDX run through it carries the shift (the 10-14 and 10-17 TM4 readouts, the 10-22 pre30 figures; findings 5.6). The
  10-22 pre30 sets were regenerated 11-01 (`checks/hdx_acc_flicker_20261101/a61/`, `core/`; findings 5.8); their work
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
  pre30, pre31, pre32; no pull at pre30's or the control's fixed point, Phase 25). Every hybrid glpG result before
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
* **CPU work runs on midway2 broadwl** unless the user names midway3 caslake (the membrane line, 12-18, Phase 56). No
  `amd`, GPU partitions or beagle3 for CPU work (beagle3's CPU-only jobs drew a complaint 12-18; findings 10.91), and
  not `broadwl-lc` (its nodes cannot see `/project`). GPU
  work runs on beagle3 if it is available (user 12-25), else midway2 `gpu2` or midway3 `gpu` (billing read 12-17,
  Phase 48 item 11).
* **HDX post-processing items await the user's decision** (user 10-11; findings 5.5, 5.8): three docstring/README
  statements that call TM helices non-exchanging, and the tail-contact criterion. Revised 11-01 (user: TM4 and TM5
  still show finite points with censoring alone): inside the hydrocarbon core an amide is shielded when a tail sits
  inside its own tail shell (the first minimum of the core amide N-tail g(r), 8.12 A on glpG); outside the core the
  7.00 A contact stays; censored amides stay off scale. Done 11-01 for the four pre30 sets and slides 17-18; three
  single-event TM4 points remain, and whether the resolution limit should count correlated frames (RT ln(ESS/g),
  about 2 kcal/mol lower) is the user's call. The Upside 3 tree holds the pre-core accessibility script until the next
  sync. Upside 3 replaced the PF = 1000 uptake cap by the per-temperature ESS bound with censored amides (A64, 10-20;
  master unchanged). Do not compare uptake with the HXMS data before the remaining items are settled.
* **lambda's helix 2 / helix 4 misorientation** is a known ff2.1 limitation with no single side-chain cause (findings
  11d); re-tested after pre30, not trained against.
