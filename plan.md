# ff3.0: repair glpG TM4 by fixing glycine's Ramachandran map within ff2.1's own training workflow

## Project Goal

Train ff3.0 from ff2.1 with ff2.1's own training workflow (Peng et al. 2022 SI), modernised only.
The one design change is glycine's. The test is whether glpG's TM4 stays helical in the hybrid
dry-MARTINI glpG system, under the in-training force field (findings 10.19).

**Why glycine.** TM4 (residues 134-151) holds three helical glycines: GLY136, 143 and 149. Upside
applies NDRD's glycine Ramachandran map as a local energy at every glycine. That map is a
statistic over loop sites in folded proteins, so its alpha_L excess is fold selection (glycine is
placed wherever a fold needs alpha_L), not local physics: ln(aR/aL) is -1.19 in NDRD against -0.58
over all residues of the 456 training natives (findings 1.9). Data from folded proteins cannot
separate the energy from the selection (findings 1.15-1.16). So glycine's map comes from a source
where no fold selects anything, and its placement in folds has to come from the non-local terms.

**Fixed by the user.** ff2.1's training data and workflow are kept, so the old and the new force
field compare directly (findings 10.17). A drift is attributed against a control trained the same
way without the glycine change, never fixed by retuning the workflow. TM4 is judged only by the
hybrid glpG test; the soluble selection panel, the H-bond margin and the training set's composition
are not TM4 evidence (findings 10.19).

**TM1** (user, 10-09). glpG's TM1 loses structure under every force field, ff2.1 included
(findings 4.6). It is addressed in the hybrid itself, by correct physics and without retraining
(Phase 13).

**ff3.1** (user, 10-09, after talking with Jumper). Train the relative depth of every basin of every
Ramachandran map, not only glycine's pair, as offsets from NDRD under an explicit L2 prior, with no
new input simulations (route 1 of findings 1.28; Phase 14). ff3.2 (user, 10-15) was the same training
started from ff3.0 (Phase 17). Since 10-26 "ff3.1" means the merge of ff3.1.1 and ff3.2.1, the depth
training under a pooled prior with every other term held at ff2.1 (Phases 29-30); the earlier ff3.1 and
ff3.2 sets are retired as `.bak_pre_merge_20261026`.

**The basin-depth path, not the BioEmu map** (user, 10-11 23:50: "we decided to go with basin depth
training path (as it is expandable to all residues)"). **ff3.0 is ff_3.0_gdepth** (user, 10-12 00:25:
"since ff3.0 is working, it is the only branch we need (and its expansion to all residues)"). Dropped
10-11/12: the BioEmu-map line (ff30_bio, ff30_bio_dt009, ff30_bio_si; released ff_3.0_bio, ff_3.0_bio_si),
the SI-rate twin ff30_gdepth_si (stopped at step 72 before its gate and deleted), the H-bond-frozen arms,
polygly and the local TM4 glycine-flip test; the BioEmu line and the frozen arms were deleted with their inputs
and derived products (remote_jobs.md §1 "Finished runs"). The reason: on the fixed side-chain/lipid table
ff2.1 holds TM4 (findings 4.15). TM4 HDX is closed (user, 10-23; Phase 16).

## Architecture and Key Decisions

**A force field is released only from one complete training run** (user 11-21: "eventually you need to run the
entire training process. You cannot train and swap and publish it"). Swapped or mixed files (`ff_sw_*`) are
diagnostics that locate a cause; a fix goes into the trainer, and the candidate is that retrain's checkpoint, read
by the checkpoint rule and the full validation.

**Success criterion, relaxed** (user 11-22: "If it is about the same accuracy as ff2.1 it is acceptable"): test 1 for
the next run is no worse than released ff2.1 (the 44-domain mean TM difference interval not wholly below 0), with
BBA, BBL and TM4 held as before. **Staged training is within ff3.x** (user 11-22: "Train all parameter jointly does
not need to be start from the 1st step. Even Jumper himself trained SC first then everything else"): groups may be
held for a stage if a later stage trains everything jointly.

**Trainer.** `training/ConDiv.py` is O. Kleinmann's Python 3 port of Peng's FF2 dual-target trainer,
restored to the SI (findings 9v). Per protein and step it runs:
- one native-restrained replica, 12 free replicas at T 0.8 to 1.1 and one SARW replica;
- 8000 time units, with the second half analysed;
- contrast NSE + 0.3 * DSE;
- 456 proteins in 19 minibatches of 24.

Every difference from the port is justified in the file's docstring.
- **dt 0.009** (user, 10-06): Upside's standard step, as in master, the FF1 trainer and the Peng
  benchmark. The port's 0.015 destroyed free replicas, and dt 0.009 has destroyed none in
  2,136 protein-steps (findings 1.21).
- **Side-chain learning rate 10x smaller** (user, 10-02): the 31,420-coefficient pair table
  random-walks under Adam's normalised step (findings 1.17).
- **Learning rates otherwise the port's** (`alpha_scale` 0.5). This makes `hb`, `dhb`, `sheet` and
  the burial groups twice the rate the SI implies (fine-tuning x 0.25; findings 1.23). The SI-rate arm
  (every group but rot at the SI's rate, hb 0.005) lost as much folding: the rates set speed, not the
  loss (Phase 28).

**ff2.1's parameter set** (user, 09-24):
- rot: pair, coverage, hydrophobe;
- burial: 20 x 3 sigmoid parameters and 400 weights;
- the backbone-desolvation scale;
- the three H-bond energies and the second-H-bond term;
- the 20 sheet values.

Left untrained, as in ff2.1, because the engine returns no derivative for them: the backbone term's
center, sharpness and hbond weight, and `hbond.h5` entries 4-11.

**ff3.0's glycine design, gdepth** (user, 10-04/05; findings 1.19): ff2.1's own NDRD library with one
pooled glycine alpha_R / alpha_L depth pair on the 37 GLY|X maps. It starts where the maps hold BioEmu's
alpha_R / alpha_L weights, the only place BioEmu enters, and is trained per epoch by a damped Newton step
on free against restrained populations, with a Gaussian prior of 1 nat on NDRD. The claim tested:
training on the original data alone keeps TM4 stable.

**Control** (user, 10-06): `ff21_ctrl_dt009` has ff2.1's own `rama.dat`, the same trainer, and
target 38 (the half-trained point), with no gate. It separates the workflow's own drift from the
glycine change.

**End of training and release** (user, 10-01/05; end of training revised 11-02). Training runs FF2's fixed
budget of 76 steps and has no convergence test (user 11-02: "we do not need convergence, as stated by Peng
and Jumper"; Peng's SI: 76 iterations, no test; Jumper stopped early on purpose because contrastive
divergence peaks before it converges; findings 1.23). Step 76's checkpoint is the result, unless an earlier
epoch end folds significantly better on the selection panel (44 all-L CATH domains against all-atom; paired,
p < 0.05). mdCATH, Peng's 16 proteins and glpG judge and are never used to choose; the release is the
user's. Runs before ff3.2 (`ff32_dse0`) were stopped by `convergence_gate.py`, a fixed-point test that
trained on to step 114 or 13 epochs; their records stand.

**ff3.2 is the target; ff3.0 and ff3.1 are transitional** (user 11-05: "ff3.1 and ff3.0 no longer matters, if the
ff3.2 validation is positive. they are transitional"). ff3.2 (`ff_3.2_w32_03`) is judged against released ff2.1 alone,
by Phase 38 item 10 (c): mdCATH TM, Peng's TM and glpG's TM4. If that validation is positive, ff3.0 and ff3.1 drop out:
their unfinished work (ff3.1's Peng scoring and the scorer fix it needs) is not done and their columns are not
reported. Until the verdict they are the fallback, so their running arms and kept replicas stay.

**Retired round-4 arms and tests** (detail in findings):
* `bio`: glycine's maps fitted bottom-up to BioEmu's plain-MD octapeptides by iterative Boltzmann
  inversion in Upside (`parameters/common/rama31.dat`), frozen in ConDiv (findings 1.19).
* H-bond and sheet frozen (user, 10-07; `ff30_bio_fz`, `ff30_gdepth_fz`, `ff21_ctrl_fz`): stopped 10-09
  23:09, once the dt 0.009 training kept TM4 stable; they folded less than their twins (findings 1.21, 1.37).
* SI-rate arm (user, 10-07; `ff30_bio_si`, `ff30_gdepth_si`): above.
* The local TM4 test (findings 1.22, 1.25, 3.11): glpG 79HIS in the POPE/POPG hybrid seed patched by
  `patch_glpg.py`, T 0.80, 4000 tu, dt 0.009, 12 seeds; primary readout each seed's last-block DSSP alpha of
  135-151, two-sided Mann-Whitney at p < 0.05 with a bootstrap interval (user, 10-09 03:20). Recipe:
  remote_jobs.md "Round-4 watch" step 4. Retired 10-11 23:10 (Phase 11).

**Retired designs** (one line each; detail in findings):
* Full-map glycine row (Phase 2): failed the convergence gate at every checkpoint.
* Per-pair basin offsets on the NDRD maps, the ff_3.0 released 09-30: favoured alpha_L at every
  glycine; noise-limited per pair (1.12, 1.14-1.15).
* Physics glycine map (AWH dipeptides) plus glycine H-bond offsets, round 3 (`ff30_glyhb`): panels
  lost helix; the offsets went left-handed (1.17).
* Ting et al.'s product combining rule: breaks GLY|GLY symmetry (1.13).
* A design through H-bond terms for glycine (user, 10-04): a map defect is fixed on the map.
* Pre-proline correction: parked; no simulation failure behind it (1.16).

## Execution Phases

### Done or closed (detail in findings and progress.md)
- Phase 1: the trainer validated on ff2.1 (09-24; 9v).
- Phase 2: the full-map glycine row, cancelled 09-28 (9w).
- Phases 3-5: the basin-offset ff_3.0, released 09-30 and withdrawn the same day (1.14-1.15).
  - Its glpG validation ran on live seeds that kept the FF1-form ff_3.0's coverage tables (3.11),
    so its "TM4 glycines flipped" result is of a mixed force field.
- Phase 6: pre-proline, parked.
- Phase 7: the glycine handedness probe. From equal depth the data pull glycine back toward alpha_L
  (1.15).
- Phase 8: round 3, `ff30_glyhb`, stopped 10-04 (1.17).
- Phase 9: repo cleanup for redistribution, 10-01/02. `training/` has five files; the cluster keeps
  the old layout (remote_jobs.md "Where things are").
- Phase 10: the local glpG test of round 3. Its TM4 counts used pre-fix inputs and are invalid
  (3.11).

### Phase 11 - round 4 (BioEmu and frozen arms dropped 10-11, user)
Round 4 trained gdepth, bio, the frozen and SI-rate arms and the control on midway2 broadwl from 10-06 at
dt 0.009 (the dt 0.015 runs were stopped and restarted, otherwise identical). Record: findings 1.19-1.26,
1.31-1.32.
- **ff30_gdepth_dt009 converged and is ff_3.0** (gate 10-09 08:54, findings 1.26; user, 10-09 10:40: "pull
  ff30_gdepth_dt009 down locally as ff3.0"). `parameters/ff_3.0/` holds the six released files, its own
  `rama.dat` included, md5-identical to `$P/parameters/ff_3.0_gdepth` and to `d9_03`. `martini.h5` and
  `membrane.h5` are not trained and stay ff_2.1's.
- ff30_bio_si (gate 10-10 02:25) and ff30_bio (10-10 16:46) converged and were released as ff_3.0_bio_si and
  ff_3.0_bio, then dropped with the BioEmu line (findings 1.26, 1.31, 1.32). The frozen arms stopped 10-09
  23:09; their TM4 and panel results stand (findings 1.21-1.25).
- Built for round 4 and still used: the automatic validation (gate, `validate_ff.sh`, `after_training.sbatch`),
  `patch_glpg.py`'s coverage fix (findings 3.11), the per-step checks (`check_step.py`, the KE scan, the
  glycine readouts) and midway2's node exclusions as one law (`/project/trsosnic/yinhan/slurm/midway2.args`,
  remote_jobs.md §0d).
- The local TM4 test (findings 1.24-1.26): no in-training checkpoint is resolved from its start; d9_02 leaned
  highest (0.765 against gdepth_start's 0.657, p 0.58) and the released d9_03 is 0.726 (p 0.64); bz_02 against
  its twin b9_02 was the only resolved primary test, just (0.856 against 0.694, p 0.046, one of 32 tables). At
  12 seeds a true 0.10-0.15 difference is detected 18-31% of the time (findings 1.25), so a lean in one 12-seed
  set is a reason for 24 seeds (c9_00's two halves differed at p 0.009). On the fixed side-chain/lipid table
  ff2.1 itself holds TM4 (0.944 against 0.610 on the old table, p 0.002), every start reads alike and no
  released candidate improves on it (findings 4.15); the user retired the test 10-11 23:10 ("we have a working
  ff and we are trying to expand it").

### Phase 12 - poly-Gly: all-atom Ac-(Gly)20-NHMe as Upside's reference (STOPPED 2026-10-11, user; started 10-05, PI's suggestion)
With neutral caps the chain is achiral, so alpha_R = alpha_L exactly at equilibrium: a reference for the
glycine map's own handedness. amber99sb-ildn / TIP3P at 300 K on midway2 (files and README in
`/project/trsosnic/yinhan/polygly/`; Upside runs and analysis in the Mac's `scratchpad/polygly/`): collapse,
7.5 nm dodecahedron production boxes, then a planned 4 x 1 us. Upside G20 under ff21_released and bio_start is
chiral, ln(aR/aL) -0.72 and -0.45 (findings 1.20). Stopped by the user at ~97 ns per replica (10-11 23:05): the
question it served, the glycine map behind TM4's glycine flips, was settled by the side-chain/lipid table fix
(findings 4.15). The data are kept (`polygly/`, 213 MB), and the chain resumes from `prod.cpt` if the glycine
map's own handedness is ever taken up.

### Phase 13 - glpG TM1: hold it in the hybrid by correct physics (STARTED 2026-10-09, user)
Hold glpG's TM1 in the hybrid without retraining the force field (user, 10-09): no scaling or disabling of
BB-env or SC-env, no tuned parameters, no guards. Diagnosis (findings 4.6-4.7): TM1's middle (32-38) sits at the
bilayer centre and loses structure in every force field, ff2.1 included; lipid gain is not the driver. Opening it
costs only Upside's soluble-calibrated H-bond energy, since the hybrid has no cost for an unpaired backbone NH or
CO in the acyl core and its MARTINI backbone typing is fixed at the starting secondary structure. Local work on
the Mac Studio in `scratchpad/glpg_tm1/` (from midway2's `checks/tm1_hbmem_20261009/`).
1. [x] TM1 readout: each seed's last-block DSSP alpha of 29-48, two-sided Mann-Whitney against the 12 local d9_03
   seeds (`ff3_local_test/runs/`), resolved at p < 0.05, with a bootstrap 95% interval.
2. [x] The impulse localised (findings 4.9-4.10): the side-chain/lipid table (`martini.h5` `sc_table`) was
   sampled on 24 directions and one bead frame, and its one-node ridges give single-evaluation spikes up to
   33,260 E_up/A on CA34/CA35. Found with a read-only probe build (`scratchpad/glpg_tm1/src_probe`, `obj_probe/`).
3. [x] Fixed at the root: the table at converged azimuthal sampling (600 directions x 12 frames,
   `kick_ff30/sc_table_vectorized.py`); in production since Phase 15.
4. [x] Fixed ff3.0, 12 seeds (findings 4.13): TM1 0.931 against 0.685, p 0.002, resolved; TM4 0.924 against
   0.726, p 0.10; no evaluation above 1000 E_up/A.
5. [x] Option A (user, 10-09 13:45): Upside's membrane backbone H-bond term, its H-bond-state-dependent part only,
   through the engine's existing `hb_membrane_potential` node (half-thickness 15.9 A, the GL1/GL2 mid-plane of our
   own bilayer; `scratchpad/glpg_tm1_hbmem/add_hbmem.py`). On ff3.0 and the fixed table (findings 4.11, 4.14) TM1
   0.964 (p < 0.001) and TM4 0.959 (p 0.009); against the table alone TM1 +0.033 (p 0.049), TM4 p 0.21. ff2.1 +
   term's tears were the table's kicks on MET142 (findings 4.8). Not adopted (user, 10-10 11:20). Option B, each BB
   bead's MARTINI type following its H-bond state, would charge about +38 E_up for the opening, and the literature
   forbids combining it with A (findings 4.12).
6. [ ] Delete the probe build and its source.

### Phase 14 - ff3.1: every basin depth of every map, under an L2 prior (STARTED 2026-10-09, user)
Route 1 of findings 1.28 (user, 10-09: no new simulations for input data). Each coil map (central, direction,
neighbour) gets one offset per basin of `rama_basin.py`'s six (alpha_R, alpha_L, beta, pPII and the two phi > 0
extended regions; five free per map after renormalisation), trained on that map's own reads under its own Gaussian
prior centred on NDRD, with no pooling across maps (rule 1.8), by the damped Newton step with the prior, the MAP
(ridge) estimate, not Adam (findings 1.28: Adam moves noise-only coordinates at its full rate). Risks recorded
before the probe (findings 1.28): the depths can learn native placement and absorb H-bond and side-chain physics,
which a prior does not prevent; 46 held-out proteins sit at the sample-size floor (1.12), so the width needs
cross-validation over many folds. This set is retired: ff3.1 is now Phase 30's merge.
1. [x] Probe on ff21_ctrl_dt009's recorded basin populations, no job (findings 1.29): cross-validation finds a
   finite width (0.3 nat), but per-map depths transfer less well than pooled ones, and what transfers is a global
   alpha_R deepening.
2. [x] Trainer `training/ff31/` (findings 1.30).
3. [x] `ff31_depth_all` (5,040 depths, prior 0.3) and `ff31_depth_data` (1,442, prior 0.2) from ff2.1 with every
   offset at 0 (user, 10-09 23:05), target 76, no gate.
4. [x] Reviewed 10-13 (user; findings 1.34): `all` is worse than ff_3.0_gdepth (folded -0.058, paired), `data`
   ties it (-0.012, not resolved); the depth rounds closed 1.6% (`all`) and 1.3% (`data`) of the held-out gap
   (findings 1.30).
5. [x] **Steric watch** (user, 10-10 21:10, after Jumper: a moving map may open conformations where the side
   chain and backbone clash; findings 1.33). Upside has no excluded volume between a residue's CB and its
   neighbours' backbone, so the map is what keeps them apart. `training/ff31/steric_check.py` (deployed
   `checks/ff31_steric/`) scores each step's library against a hard-sphere Ramachandran map and reads the free
   ensembles' non-glycine phi > 0 populations. No flag but `data`'s step 39, shown to be scatter.
6. [x] fd_03 validated as `ff_3.1_depth_data` (user, 10-13 12:00: "Use Peng validation set and glpG TM4 to
   validate ff3.1"; `all` is not validated): TM4 helical in all four glpG chains (findings 1.35), Peng arms scored
   (findings 1.37). The chains were rerun after the placement fix (Phase 18); the set moved aside as
   `.bak_pre_merge_20261026` (Phase 30).

### Phase 15 - the side-chain/lipid table at converged sampling, in production (DONE 2026-10-10, user)
The user's word (10-10 08:30): apply Phase 13's table fix to the force-field files so future simulations run
with it. The fix is a sampling density, not a parameter: the same potential, Boltzmann average and grids, at 600
target directions x 12 side-chain bead frames instead of 24 x 1 (findings 4.10, 4.13, 4.15; up.md 2.6). The
membrane H-bond term is not part of it. Done:
- `py/martini_build_tables.py` computes the per-sample loop as arrays, 600 x 12 by default; at 24 x 1 it
  reproduces the old table.
- `parameters/ff_2.1/martini.h5` rebuilt (md5 `2e612261...`, old kept as `.bak_pre_sc600x12_20261010`); since
  rebuilt by the audit (Known Errors; Phase 24 item 5.6).
- `patch_glpg.py` (md5 `97ca3294...`) copies martini.h5's table into a seed; TM4 sets ran as `<tag>_sc`.
- Cluster: martini.h5 in `$P` and `/beagle3/.../upside2-md`, the builder in `/beagle3`, `patch_glpg.py` in
  `$P/training/` and `tm4_local/scripts/` (`checks/sc_table_20261010/`); `$P/py/martini_build_tables.py` stays
  old (campaign rule).
- TM4 references on the fixed table: ff2.1 holds TM4, every start reads alike, and none of the three released
  candidates is resolved from its start (findings 4.15).

### Phase 16 - glpG TM4 HDX on the fixed table (CLOSED by the user 2026-10-23)
The only pre-fix hybrid HDX set (ff2.1, 09-04) gave TM4 3.5-4.9 kcal/mol against the H145A peptide 140-144's
6.1-7.4, through protein protection failing (`pp_fail` 0.032 on 135-151 at the T 0.85 rung, findings 5.3); it
predates the 09-10 temperature fix and the 10-10 table (findings 5.5). Residue numbers here are HDX labels,
PDB - 1 (findings 10.38). Closing rule (user, 10-14): resolved if labels 137-147 (PDB 138-148) stay censored
above ~5.1 at 298 K and 148-151 fray no more than locally; HXMS stays a sampling limit. The HXMS peptide's
amides 142-144 are labels 141-143.
- Local ff2.1 on the fixed table, T 0.85, 12 seeds (`scratchpad/tm4_hdx_local/`; findings 5.5): TM4 137-148
  lose protein protection in at most 0.06% of frames at 298 K, against 10-25% in the pre-fix set, and 142-144
  never exchange (dG > 5.8, the frame-count bound). The pre-fix lability does not reproduce on current inputs.
- ff2.1 REMD on the fixed table (`glpG-RKRK-79HIS.ff_2.1_sc`): cancelled by the user 10-14 01:11 in block 2;
  files kept, HDX not run (remote_jobs.md §1 "Finished runs").
- Block-2 REMD readouts of ff_3.0_gdepth and ff_3.1_depth_data (findings 5.5; tools in
  `checks/hdx_ff30_20261014/`, recipe remote_jobs.md §1 "TM4 HDX on ff_3.1_depth_data: the recipe"): run on the
  misplaced-bead chains (findings 4.17), so replaced by the repaired chains below. Block 2's walkers do not cross
  the ladder (each rung's frames come from the few walkers near it), and a finite TM4 dG, as HXMS gives, needs
  ~3e5 independent frames per rung.
- The placement-fixed ff3.0 chains, blocks 2-3 (Phase 18; findings 5.6), in PDB numbers at 298 K:
  - The peptide's 142-144 are censored above 6.25 in 79ALA, the experiment's variant, and in 79ALA_S115T, in the
    10-22 figures and with the A61 accessibility shift undone (`hdx_accfix.sbatch`): the model agrees with
    HXMS's 6.1-7.4. In the 79HIS variants 142 resolves at 5.43 and 4.00 once the shift is undone.
  - The closing rule fails in every variant once the shift is undone: the 138-140 turn, Val145 (4.02 in 79ALA)
    and 148. No HXMS peptide isolates those residues (143-154 mixes nine amides).
  - The core is censored only through the membrane term (PS_protein: 79ALA's 142-144 at 1.8-4.6), on an engine
    without A83's ALA and GLY side chains.
- **Closed by the user 22:15 10-23** ("Ok. Close the question"), after being told (and after a first misreport
  of label 144 as a peptide amide) that TM4's dG is not expected to come down and on the measured peptide does
  not. The rule's fraying and the weak protein protection move to the Upside 3 glpG run (Phase 24 2b 4), which
  has A83 and the other hybrid fixes. No corrected figures are drawn: the 10-22 set carries the A61 shift, and
  its seven amides before a proline or the chain end would need their accessibility recomputed. HDX on ff3.1's
  repaired chains was dropped by the user 22:50 10-23 ("Yes. Drop it").

### Phase 17 - ff3.2: ff3.1's depth training started from ff3.0 (STOPPED 2026-10-18 in step 69; rerun in Phase 21)
The user's word (10-15): "same as ff3.1, except that it starts with ff3.0 instead of ff2.1". It was
ff31_depth_data's run (mode `data`; trainer byte-identical, ConDiv.py `df3e2497...`, rama_basin.py
`235a1bf7...`) with ff_3.0_gdepth's six released files as the start, in `$P/training/ff32_depth_data`
(`checks/ff32_deploy_20261015/`). The trainer takes its base library from `upside_input/rama.dat` and its Adam
groups from `init_param/`; the offsets start at zero on ff3.0's library and each depth's prior is centred there,
so the trainer's printed "NDRD" and the steric check's "against NDRD" mean the base library. Stopped by the user
08:33 10-18 in step 69 for the angular-gradient defect and rerun as `ff32_depth_data_angfix` (Phase 21); its
readouts to step 68 and panels f32_00-02 are the defect side. Retired with the old ff3.1 set
(`.bak_pre_merge_20261026`).

### Phase 18 - the hybrid side-chain placement defect: fix and rerun glpG (STARTED 2026-10-17, user)
Findings 4.17: the hybrid preparation stored `placement_data` gathered per row but `layer_index` as the absolute
library row, so the engine placed every side-chain bead at `rcf[li[li]]`. User 10-17: "fix the bug and rerun the
affected simulations". Decisions:
- **The layout is upside_config's (and master's):** `placement_data` is the full library table (86 rows; the
  1-body scalar likewise) and `layer_index` the absolute row. The engine is correct and does not change.
- **Repair, do not rebuild:** only the two `placement_data` datasets change, so membrane, packing, ions,
  coordinates and every other dataset stay bit-identical. The repair recomputes the full tables from the
  build-time `ff_2.1/sidechain.h5` by the preparation's own rule and refuses unless the seed's gathered rows
  equal them exactly.
- **The base seeds are repaired too** (`popepopg_REMD_mdw2/seeds/glpG-RKRK-<V>.up`, backups
  `.bak_pre_placefix_20261017`), so `validate_ff.sh` patches correct seeds. The deterministic seed (79HIS,
  ff_2.1_nobp) keeps one row per side-chain residue at its kept state, the side-chain/lipid and backbone/lipid
  couplings on and unchanged in form.

Done (`checks/placefix_20261017/`: `fix_placement.py`, `single_state.py`, `verify_seed.py`, `build.sh`,
`verify_all.sh`, `verify.log`): the fix in `py/martini_prepare_system_lib.py` (`load_sidechain_rotamer_payload`) and
its `$P` and `/beagle3` copies; placement at `rcf[li]` to 3.6e-6 A (old: up to 7.9 A), 1-body exact (old: up to 22
E_up off). All 10 chains were rerun (ff3.0 and ff3.1 in the 4 variants; 79HIS under ff_2.1_nobp and ff_2.1_ctrl38,
stopped 10-18 in Phase 21); the old chains are kept as `<V>.<ff>.placedefect_20261017`, their trajectories deleted
10-18 (user; HDX results kept). The 8 ff3.0/ff3.1 chains ran all five blocks: block 1's TM4 holds, with no glycine
at phi > 0 at T 0.70 (findings 1.35); ff3.0's HDX on blocks 2 and 3 is Phase 16's closing readout (findings 5.6:
the blocks disagree beyond their error bars, so a longer run is the user's decision).

7. [x] TM4 over blocks 1-5, read 11-04 on ff3.0's four chains (the old ff3.1's were deleted 11-02; findings 1.35):
   frays in the 79ALA backgrounds, holds in the 79HIS ones. ff3.0's trajectories deleted after (remote_jobs.md).

### Phase 19 - a second native-state panel from mdCATH (DONE 2026-10-17, user)
The Peng benchmark's 16 natives and the 44-domain panel (60 proteins) do not resolve ff_2.1_nobp from its
control; ~75-100 native-start proteins are needed. User 10-17: "find something new into the validation set";
time step 0.009, as trained. Decisions:
- **The 90 domains** of `ff3_selection/mdcath_candidates/` (selection rules in its README: mdCATH CATH 4.2.0
  S20 domains, 30 per length bin 50-100 / 101-150 / 151-250, fold classes balanced, unrelated to the training
  and panel proteins, folded at 320 K in all 5 all-atom replicas). 89 are used: 1gqoB00 is excluded
  (`excluded/README.txt`: mdCATH's stored starting structure has C-N 3.1 and 4.8 A at its C-terminus).
- **The all-atom reference is mdCATH's 320 K** (CHARMM22*, TIP3P), not Charron's amber99sb-ildn at 300 K:
  paired comparisons between Upside force fields hold; absolute folded fractions are not compared with the
  44-domain panel's.
- **A separate panel** in `ff3_selection/{domains,aa,runs}_mdcath/`. `panel.py` gains an optional time step on
  `run` (default 0.015, so every existing and automatic panel runs as before) and an `aa_mdcath` builder;
  `panel_mdcath.sbatch` beside `panel.sbatch`.

**Result (findings 1.21):** the deterministic side chain loses folding on held-out proteins. Over the 89
domains no-BP folds 0.264 against 0.365 (-0.101 [-0.155, -0.051], Wilcoxon p 7e-5; lower in 59 domains, higher
in 19), mean Q -0.035 (p 2e-7), CA-RMSD +0.21 A (p 0.004), in the same direction in every length bin and fold
class. ff_2.1 keeps the probabilistic side chain. Open: whether the 44-domain panel's -0.016 differs from this
because of its proteins or its time step 0.015; not needed for the decision.

### Phase 20 - audit the no-BP training protocol, then close the branch (STARTED 2026-10-18, user)
User 10-18: no-BP performs below ff2.1; check that the training protocol was correct and that its training has
ended. Read only (findings 1.21 "Audit"): the single-state library, configs and releases are correct; the
engine and trainer at n_rot 1 are correct, derivatives to float precision; the run matches ff21_ctrl_dt009 but
for the side chain; the mdCATH verdict recomputes exactly. Found on the way: the shared angular-gradient defect
(findings 3.12; Phase 21). The gate failed no-BP's `rot` group at step 38, so the verdict held at matched
length, not at no-BP's fixed point; answered by Phase 21, which trained both to their fixed points (Phase 25).

### Phase 21 - fix the angular-gradient defect and retrain what it touches (STARTED 2026-10-18, user)
User 10-18: "fix the issue and continue training if needed. also check if other on-going training also have the
defect, resolve them as well. re-run the validations if necessary." Decisions:
- **The fix is in the engine** (`src/interaction_graph.h`; findings 3.12): the derivative added to [t2,t1] is
  the edge's parameter derivative evaluated at p[t2,t1] with the elements exchanged, in place of the [t1,t2]
  derivative copied unchanged. Fully symmetric parameter sets get bit-identical derivatives; only the pair term's
  angular entries change. Energies and forces do not use this path.
- **The trainer's uniform 2x on pair coefficients stays.** It sets the regulariser's relative weight and has
  since ff2.1's own training (master's `rotamer_parameter_estimation.py` builds the same layout).
- **No-BP and its control continue from step 38 on the fixed engine, each to its own fixed point** (the gate at
  step 76, up to 6 epochs), then the mdCATH panel at dt 0.009. No new release names in `parameters/`.
- **ff3.2, the only training running, was stopped in step 69 and rerun from step 0; ff3.1 (`ff31_depth_data`)
  was rerun too**, each differing from its source only by the fix. ff3.0 and ff2.1 were trained with the defect
  and are not retrained unless the user asks.

Done: the fix built on midway2 (`checks/angfix_20261018/obj`, md5 libupside.so `3d9c6366...`, upside
`7136d99a...`), bitwise equal to the old build in energy, forces and every other derivative ConDiv reads
(`parity.log`, `parity_glpg.log`), each angular entry against tied central differences ratio 1.000 (`fd.log`),
and installed in `$P` 08:35 10-18 (backups `.bak_pre_angfix_20261018`). Reruns `ff31_depth_data_angfix` and
`ff32_depth_data_angfix` (`checks/angfix_20261018/build_rerun.sh`). Item 7, the validations: no-BP and the
control converged at step 76 (10-19, 10-20); `mdc_nobp_03` folds 0.241, `mdc_ctrl_03` 0.353, paired -0.111,
p 1e-5 (findings 1.21; Phase 25). The reruns' epoch-end 44-domain panels are in findings 1.37 (Phase 27 item 5).

### Phase 22 - why de novo folding fails on large proteins (STARTED 2026-10-19, user)
User 10-19: Upside folds large proteins de novo poorly; investigate, read the literature and other force fields'
designs, propose, run any test needed. The user's hypothesis: folding is co-translational (S. Fried, JHU: about
a third of E. coli proteins do not refold in vitro, more often the multi-domain ones), so a thermodynamic force
field cannot fold them from a denatured chain. The 456 training proteins are 50-150 residues, the 44-domain panel
50-75, the Peng de novo set at most 92. De novo failure is thermodynamic (the native basin is not Upside's
free-energy minimum, so no route reaches it) or kinetic (it is the minimum, but bulk search, or a missing
co-translational route, does not find it); each test separates the two.
- Items 1-7 (findings 11e): the mdCATH 151-250 bin's lower folded fraction (ff_2.1_ctrl38 0.24 against 0.42
  and 0.44) is the cutoff, not drift; on 2LZM, 2RN2, 1YOB and the 1ENH control at T 0.80 the compact non-native
  globules sit 150-180 E_up above native and vectorial growth equals bulk; no coil folds at T 0.88 or 0.95; the
  proposal went to the user 10-19 06:50.
- Item 8: `environment_coverage_hb`'s covering-residue types fixed (user 10-19: "Fix the bug"; findings 3.13):
  the writer stores one type per residue, as `environment_coverage_sc` does. A file written before the fix runs
  bitwise as master; a newly written file departs from master by intent. Repo and local `obj/` only: ff_2.1 and
  every training so far ran with the defect.
- Item 9: `upside3.md` holds the findings and the proposal.

**Review.** For these in-vitro refolders Upside's de novo failure is search into compact non-native globules
that it ranks well above the native; N-to-C growth does not help. Proposed, for the user's decision: compact
misfolds as negative examples in ConDiv, training past 150 residues, and replica exchange for large-protein
benchmarks. Not measured: the globules' free energy against the native's, and a size contrast under one protocol
(the 1ENH control does not fold at constant T in 60,000 tu); both need replica exchange.

### Phase 23 - plan Upside 3 (STARTED 2026-10-19, user)
User 10-19: Upside 3 starts after the side-chain verdict, with five goals: a debug of the whole repo, all bugs
found by us as Jumper did on master (this branch, master's code first); unit alignment; new parameters chosen
after the verdict; large proteins (Phase 22); GPU support with one force field for both backends. The plan, the
order and the decisions waiting on the user are in `upside3.md` (research reports in
`scratchpad/upside3_planning_20261019/`): defect inventory and method (2); units (3: E_up's kJ/mol value is FF2's
temperature calibration, 298 K / 0.85, so A+ is recommended: reduced units inside the engine, standard units at
every input and output); GPU (6). Decided 10-19: Upside 3 is a new release, so no list of fixes and their effects
on ff2.1 is published; each fix is proven correct, but none is measured against ff2.1 or master, and ff2.1 is not
re-validated on the audited engine (the user's 10-22 validation of the debug runs ff2.1 on it, Phase 24 2b).
Decided 10-29: the GPU "should produce the same results as the current ffs, without retraining or training another
version of ff". It runs the current force fields from the same files, to the audited CPU engine's results, and
computes energies and forces only (`upside3.md` 10.2); it no longer waits on the training changes or the side-chain
choice.
4. [ ] The user's decisions (`upside3.md` 11); the audit is Phase 24.
5. [ ] **Training objective terms for HDX, then large proteins, then IDRs** (user 10-28, in that priority; design and
   steps in `upside3.md` 8.2). Terms added to ConDiv's contrast from the per-frame dV/da the engine already returns; the
   energy's functional form stays spline tables.
   - [x] H1, the one measurement the midway2 data allow (10-28, findings 5.7): ubiquitin on the Peng-benchmark REMD.
     The pipeline reproduces Peng's FF2. A full benchmark REMD resolves 14-15 of the 24 measured amides at 273 K, and
     ff2.1 opens the globally exchanging amides within the folded state. ff3.0's ubiquitin melts about 0.06 T_up below
     ff2.1's.
   - [ ] H2-H5 (`upside3.md` 8.2; the large-protein and IDR baselines are 8.3.5 and 8.4.6). H2 reads ff3.2's ubiquitin
     arms of its Peng validation, whose replicas are kept until H2 is read (ff3.1's native arm's replicas were
     deleted 11-04 after scoring, so ff3.1 has none); H3 and H4 need new runs or data; H5 waits on H3, H4 and the training temperature
     mapping (`upside3.md` 6.3, 11 item 9).
6. [x] **`upside3.md` restructured into one ordered design** (user 10-29: "make it logical and ordered, and fill in
   the gap between steps"; the approved plan is `~/.claude/plans/mighty-prancing-candle.md`). Stages S1-S7 and track
   G with gates; cross-cutting standards, the temperature scale and the base force field each in one place; labels
   H1-H5 (HDX), L1-L6 (large proteins), B0-B2 and I1-I3 (IDRs); every gap filled from the records or written as a
   proposal for the user; cross-references in the other records updated; the channel-potential steps measured in
   dynamics.
   **Review (10-29).** Every number of the old text kept except the stale code line numbers, now cited by function.
   Gaps filled from the records: no Upside 3 training tree yet (every chain on the pre-audit engine), no base or
   side-chain choice, the trainer's loss (findings 1.37) against the Phase 29 rule, Peng's S14-S16 calibration and
   its overlap with the HDX test set, Ferrari's per-domain data, the debug validation's results. New proposals for the
   user (`upside3.md` 11): S1's gate, accumulation and acceptance rules, the training temperature mapping, S3's gate
   for co-training changes, the refusal design; the GPU's purpose, answered 10-29 (above). The lateral-pressure
   proposal Phase 24 item 5.1 pointed to was missing and is now in 8.5.

### Phase 24 - Upside 3 audit: find and fix every bug (STARTED 2026-10-19, user)
User 10-19: "the fix only goes into upside 3. You can modify on current branch (martini-dev) as this will be the
'upside 3'. Later in the stage we should make it refuse to run ff2.1 (not yet ...). You can start the debug progress
now, on this branch." Code concise, simple and logical, in master's style (never example 00's). Method in
`upside3.md` 4.2; the defect ledger is findings 3.14.

**Resume here ("continue upside3 progress"; state at 2026-10-22 19:10, Mac with the scratchpad; item 2b to 10-27).**
Working files (fixtures, baselines, build trees, reviewer outputs) are under the gitignored `scratchpad/upside3_audit/`.
Item 2b's runs are finished (11-02; remote_jobs.md §1 line 3); the Peng seed replicates are scored (11-02); owed: glpG's HDX.
1. [x] `obj/` holds every fix to A231 (earlier binaries kept as `obj/*.bak_a<N>`, one per install from `*.bak_a101` to
   `*.bak_a230`, and `*.bak_20261021`). Baselines `w56_obj.npz` on `fixtures_w21` (the writers' current set:
   fixtures_w20 plus A231's `sequence_id`; older sets are refused in part: pre-A130 anchors, pre-A172 channel configs,
   pre-A222 pulling configs) and `h53_obj.npz` on `fixtures_hybrid_w6` (fixtures_hybrid_w4 less A227's 13 items plus
   A231's 4 datasets; h53 is h52 moved at float32 rounding by A226's fast-math code generation). The w4 hybrids were
   regenerated 10-22 through the full prep with A189-A192: KE/1.5kT 6.6 1.008, burn-in 1.000, production 1.007;
   peptide C-N mean 1.319, max 1.82 A; CA Rg 12.3-13.2 A; PO4 hold end 102150.
2. [x] Pass 2: every unit has both reviews (`pass2/<unit>/report.md`, all 18 P1 and 7 P2 units). Fixed from pass 2:
   placement and writers A108-A121, coordinate nodes A127-A132, engine graph A133-A138, dry-MARTINI engine (P2-01, -03,
   -04) A139-A142, driver/REMD/thermostat (P1-10) A143-A149, local backbone (P1-08) A150-A155 (D3 decided for the user,
   item 5.5), Monte Carlo (P1-11) A156-A158, hybrid coupling (P2-02) A159-A163, membrane and surface (P1-09) A164-A173
   (its M2, M3 left for the membrane retraining: findings A173), shipped parameters (P1-18) A174 (its D1 and D7 for
   the user, item 5.6), I/O and C API (P1-12) A175-A182, hybrid preparation (P2-05) A183-A188 (its D1, D6, D8 and the
   membrane-thickness definition decided, item 5.6), ConDiv trainer (P2-07) A193-A196 (D1 decided by the user: the
   SI's SARW), parameter glue (P1-14) A197-A199 and A204 (D1 and D6 decided for the user 10-22: torch replaced by
   closed-form numpy gradients, so a process holds one OpenMP runtime; the 86 dead `rotscalar` coordinates removed,
   which stops older checkpoints resuming in a newer tree, remote_jobs.md 0b), hybrid analysis (P2-06) A200-A203,
   build (P1-17) A205-A213, analysis (P1-15) A214-A220, examples (P1-16) A221-A225.
2a. [x] The closing criteria (upside3.md 4.3) on the final engine, met 10-22 (`scratchpad/upside3_audit/closing/`):
   * invariance: every test passes (equipartition on chig and on the hybrid production state, pivot MC, REMD,
     thermostat v / mv fast / mv slow; `closing/inv.summary`).
   * node_fd: all 30 configs; every parameter derivative exact or "not implemented" (A29-A31); every flagged
     direction, all in the rotamer node, line-integrates to noise (`closing/{fd,li,li2}.summary`, `gfix/li_75.log`),
     the pair-table ones once `tests/line_integral.py` follows node_fd's tied direction (A230).
   * sanitizers: an ASan + UBSan build, `tests/regress.py dump` on all 30 configs through the library and the binary:
     every config exit 0, no report, 4260 arrays (`closing/san.summary`; the preload goes to Python.app, whose
     `python3.11` launcher drops DYLD_*).
   * registry (`registry_20261022.md`, on fixtures_w20 and fixtures_hybrid_w5): 44 of 50 node types matched; the 6
     written-but-never-read rows hold only items read outside the engine's construction, each named in
     `pass2/registry/report.md`; its fixes A226-A229.
   ff2.1 stays usable (user 10-22: "keep ff2.1 useable for now"); refusing it waits.
2b. [ ] Validation of the debug on midway2 (user 10-22: "fix D9 with (a). submit Peng 16 validation protein with ff2.1
   and glpG hybrid simulation with ff2.1, on midway2, as a validation for our entire debug"):
   1. [x] D9 by design (a), A231: a required per-element `sequence_id`, the exclusion key of every node that
      excludes by sequence distance, written by every writer; baselines w56 and h53 (item 1); registry 44 of 50
      matched as before.
   2. [x] The Upside 3 tree `/beagle3/trsosnic/yinhan/upside3` with `env_upside3.sh` (CLAUDE.md "Shared Upside
      Deployment"). It is separate from the shared deployment because running campaigns read that tree (the
      released-ff2.1 Peng arms are this validation's control) and CLAUDE.md forbids deploying under them. Code
      rsynced from the Mac working tree, built on the midway2 login node, its own `.venv` with mdtraj.
   3. [ ] Peng: the 16 proteins x {native, denovo}, the benchmark's own protocol (`ff3_benchmark/bench_run.py`:
      14-replica REMD on Table S2's ladders, dt 0.009, frame 100), ff_2.1, in
      `/beagle3/trsosnic/yinhan/upside3_validation/peng/`; compared with the released-ff2.1 arms on the pre-audit
      binary (`ff3_benchmark/runs/<prot>_<kind>_ff_2.1/`) and Peng's FF2 (Table S2, Fig S4). All 32 scored (11-02,
      findings 3.15): native level with Upside 2 (+0.012 [-0.001, +0.028]), de novo lower, -0.030 [-0.049, -0.014],
      p 0.004, in 14 of 16, with one run per arm per engine. Seed replicates (top7 and alpha3d de novo, seeds 1, 101
      and 202 on both engines; `peng_seeds/score/seed_spread.py`, 11-02): top7 -0.087 +- 0.031 (SE over seeds), beyond
      its seed spread; alpha3d -0.086 +- 0.064, within it (findings 3.15). The gap's cause is unproven.
   4. [ ] glpG-RKRK-79HIS hybrid with ff2.1 through `example/16.MARTINI/run.py`, the repo's job script
      rewritten for the Upside 3 core (A232; user 10-22: "the job scripts should also be updated to support it"):
      the preparation as a job, then 4 REMD blocks of 48 replicas on T 0.70-0.90, each stopped at `--time-limit` and
      queueing the next. `run_sim_1afo_full.sh` sources the Upside 3 tree too (A233). The campaign's `run_remd.py`
      stays as it is under the running campaigns (Upside 2; it also carries a NaN-rollback guard). At its block ends,
      besides KE, C-N and TM helicity: TM4's protein protection at 298 K (`pp_fail`, dG under PS_protein) with HDX
      through the fixed analysis code (A61 fixed), the follow-up of Phase 16's closed question. Block 1 read 10-26
      (findings 3.15): KE, C-N and five of six TM helices as Upside 2's hybrid, but TM4 is lost (DSSP alpha 0.44 at
      T 0.70 against 0.93-0.96), already in preparation stage 7.0. The loss is ff2.1's own (Known Errors). Done 11-02:
      ff2.1 4 blocks (TM4 0.44 to 0.05), ff3.0 3 blocks (TM4 0.85, 0.82, 0.85; findings 3.15). The HDX readout waits
      on the user's choice of force field.
   Next after it: stage S2 (`upside3.md` section 3), then the open items below; refusing ff2.1 is S7, at release
   (`upside3.md` 9.3).
2c. [x] The protein harness rerun on HEAD (Mac Studio, 10-29; the hybrid fixtures are MacBook-only, not rerun):
   regress 0 of 4064 arrays against the 10-27 records; invariance remd, thermostat, mc and chig equipartition PASS;
   index oracle 0 mismatches on all 28 fixtures after A237 (the 10-27 flags were the oracle's own); node_fd's 6
   flagged directions line-integrate to noise, 1rkl_channel's once the surface score's steps are removed (findings
   3.14, after the ledger; `upside3.md` 11 item 15).
   Open from the build review (`pass2/build/report.md`): the cluster binaries set flush-to-zero and
   denormals-are-zero in every process that loads the library (U1, `set_fast_math` found by `nm` in both trees),
   measured at the first midway2 build (remote_jobs.md 0b); `sse2neon.h` is an unpinned Homebrew header whose
   defaults set the Mac's `_mm_rcp_ps` accuracy (U2). Its B9 decided for the user 10-22: `.devcontainer/` deleted
   (A213); a container for Upside 3 is written when there is a runtime to test it on.
   Open, performance only: the g-JF round evaluates the forces once more than it needs (MARTINI review U4, about
   20% of a hybrid's cost); skipping it needs to know that nothing moved the coordinates since the last evaluation
   (barostat, rigid fit, MC, exchange), so it waits until correctness work is done. U6, a hot rigid protein in 6.6,
   is a transient.
3. [x] The glpG protocol validation (findings 8b): the rigid-stage gate failed one healthy prep in three, and every
   prep's flexible production closes the belt ends, so the gate measures production's steps 15,000-20,000 (A126,
   user 10-21: option (a)); `run.py` starts REMD from the gated production's last frame. Rerun end to end through the
   workflow by the 2b.4 preparation (10-23, gate passed: 0.0% of 39 belt sites bare; remote_jobs.md §1 line 3) and the
   ff3.1 and ff3.0 preparations of 10-27; first tested on recorded productions (`glpg_gate_20261021/gate_a/test.log`).
4. [x] The open fixes of 10-21, all in the ledger and `obj/`: D5 as A103, the four decisions of item 5.1-5.4 as
   A104-A107, placement D1-D3 as A108-A110, writers items 1-5, 7-12 and 15 as A111-A121 (6 and 13 are A106-A107), the
   `HBondEnergy` input checks as A122, BP D4 as A123, the dead-code batch as A124, the reader preconditions as A125;
   D9 as A231 (item 2b.1).
5. Decided 10-21 (user: "make decisions for me, do whatever test you need to"; the evidence is in each ledger row):
   1. `membranelateral_potential` deleted (A105): an xy force on surface CBs with no energy. Its forces do not sum
      to zero, as any energy of the xy-uniform membrane must (1qhj net force up to 0.096 E_up/A,
      `scratchpad/upside3_audit/lateral/net_force.log`), so logged energy, pivot MC and replica exchange could not
      see it. A lateral-pressure term, if wanted, is a new energy, the integral of P(z) A(z) dz over the protein's
      cross-section (upside3.md 8.5).
   2. The rotamer-library generators deleted (A104): nothing builds or calls them, no Upside 3 plan rebuilds
      libraries from Dunbrack, and master keeps them as the libraries' provenance (noted in up.md).
   3. Chain breaks (A106, writers patch 6 as written): every shipped workflow (tests/fixtures.py, examples 03-16)
      converts with `--record-chain-breaks` just before configuring, so only a reused single-chain input directory
      is affected, and it now fails loudly; re-run the converter.
   4. Insertion codes are refused by `PDB_to_initial_structure.py` with a request to renumber (A107): every consumer
      of the PDB numbering is integer-only, and none of the project's 46 PDBs has one.
   5. `--secstr-bias` (local backbone pass 2 D3, A155; user 10-22: "make decision for me"): its windows were
      non-periodic in phi, stepping by the full bias across +-180. Decided: one phi window for both basins, phi < 0
      continued past +-180 to +120 (the empty gap between beta and alpha_L), the psi windows on the same form, each
      the original pair of 10 degree edge sigmoids summed over its periodic images. A cosine-form window was
      rejected: on a 120 degree gap with 10 degree edges it leaves 3.5% of the bias on alpha_L.
   6. Decided by the user 10-22 09:05 (all four as recommended), with the backbone bead types by DSSP through
      martinize's ssClassification (user 10-22 09:20: "Use DSSP"; A191; it changes helical proteins too, glpG 84 of
      210 residues):
      * the side-chain/environment table rebuilt from each rotamer state's ideal-geometry heavy atoms at its library
        (chi1, chi2) rows, chi3/chi4 sampled, mapped by martinize's martini22 centres (A192; confirmed against 1146
        crystal side chains: the old table put the beads on Upside's trained rotamer point and vector), averaged
        azimuthally at the simulation temperature (0.8647 T_up), not 25 T_up; `martini.h5` md5 7496dd90, old one
        `martini.h5.bak_pre_martinize_beads_20261022`;
      * dead content deleted (A189): `parameters/ff_2.0/`, `parameters/packing/`, `dryMARTINI/DDM.pdb`, and the
        unread martini.h5 datasets;
      * the ion count from the P-P thickness, the prep's fallback measuring it from the PO4 beads (A190).
      The hybrid fixtures were re-prepared end to end on them (`fixtures_hybrid_w4/`, baseline h52, item 1). The
      cluster's live hybrid files are re-prepared before Upside 3 runs them (remote_jobs.md 0b).
   Still with the user: `upside3.md` 11.
6. Git is the user's. The commit should include `tests/` and `example/15.SpatialTransformation/calc_rmsd.py`.

**Revised decisions** (CLAUDE.md Development Rules reworded to match, 10-19):
* martini-dev is Upside 3. Fixes go only here; master is not changed.
* ff2.1 keeps running on this branch for development. Refusing it comes later.
* The harness lives in `tests/` (new). Its generated fixtures and outputs go to the gitignored
  `scratchpad/upside3_audit/`.

**Harness and pass 1 (10-19 to 10-21).**
* `tests/` (method `upside3.md` 4.2): `fixtures.py` (ff_2.1 configs for chig, 1dfn, 1ubq and membrane 1qhj, plus one
  config per writer option group, 44 of 44 node writers), `node_fd.py` (each potential leaf's forces and parameter
  derivatives against fourth-order differences on the realized float32 steps, with tie maps), `regress.py` (node
  outputs, forces and parameter derivatives on 3 frames plus a seeded REMD-and-pivot run, compared bitwise; a
  hybrid's REMD runs without pivot moves, which the engine refuses with the PO4 hold's fixed atoms),
  `line_integral.py` (settles a flagged direction whose stencil crosses a kink), `invariance.py` (pivot MC detailed
  balance, REMD on a harmonic ladder, equipartition with the SE from the pooled statistical inefficiency g, since
  lipid kinetic energy stays correlated for about 55 frames under the diffusion-calibrated friction, findings
  10.33), `index_oracle.py` (a numpy reconstruction of every writer's index arrays; 69 of 69 injected errors
  caught), `registry.py` (each node's C++ reads against its Python writers). Sanitizer build
  `scratchpad/upside3_audit/build_asan`. `get_param_size` was added to the C API and `upside_engine.py`.
* Pass 1, one reviewer per P1 unit, each claim with a reproducer: every unit reported; ledger A1-A101 fixed and
  verified (A2, a heap overflow, had made the first baseline irreproducible), plus the Python option batch (13
  options repaired). The user's 10-19 approvals are applied: exact derivatives or "not implemented" for every
  parameter, dead nodes and options deleted, and the angular cosine held to [-1,1]. Not changed on purpose: the
  H-bond 3.5 A cutoff (findings 3.14).
* Hybrid preparation (A70-A73, A102, A126): every prep MD stage at dry-MARTINI's own Langevin friction (mass / 4 ps;
  the overdamped overlap_settling friction deleted); per-lipid diffusion targets (user 10-20) in
  `LIPID_LATERAL_DIFFUSION_UM2_S`: DOPC 11.5, POPE 8.6, POPG 11.5 um^2/s, from ratios to DOPC (findings 2.5; no
  same-method set exists); ions keep the DOPC clock for now.
* The starting membrane (findings 8, 8b). GROMACS running CHARMM-GUI's own protocol on the same step5 bilayers
  expands the box as Upside's prep does, then recovers over about 12 ns as the overlapped leaflets separate; the
  prep covers about 5 ps and only sees the jump, so there is no engine defect. Decision: the prep starts from a
  GROMACS-equilibrated membrane of the same potential (no geometric correction; the leaflet-translation patch is
  dropped). Started at the GROMACS equilibrium (`scratchpad/bilayer_ref/upside_from_gmx_eq/`), Upside holds DOPC;
  POPE/POPG ends 1.3% smaller and 0.4 A thicker, still drifting at 0.73 ns. Open:
  [ ] a longer POPE/POPG run to settle the 1.3%; [ ] equilibrated membranes as the prep input.

### Phase 25 - are the finished force fields done training; the side-chain verdict (DONE 2026-10-20, user)
User 10-20: "check if the finished ffs needs no more trainings (converge, etc)"; "check if the deterministic /
probabilistic side chain have a conclusion". Read only; working files in
`/project/trsosnic/yinhan/checks/converge_20261020/`. The gate on `ff31_depth_data` and `ff31_depth_all` over steps
57-75: both converged (lowest dhb 0.033, 0.032); their depths show no pull (`depth_pull.py`). The defect left no
detectable pull: the control's first fixed-engine epoch and the ff3.2 rerun's epoch 0 show no angular pull, and
`mdc_ctrl_03` equals `mdc_ctrl38` (-0.012, p 0.67).

**Review (findings 1.21, 1.36).** Released and finished force fields need no further training by the gate's rule:
ff_3.0_gdepth, ff_3.1_depth_data, ff31_depth_all and the control; the defect's direct test for ff3.1 is its rerun
(step 76 on 10-21). Two exceptions, both reported to the user: ff_3.0_gdepth's glycine alpha_L depth drifts one way
(+0.015 nats a round), and no-BP's ~110 angular coefficients are not at a fixed point. The side-chain verdict is in:
at both fixed points the deterministic side chain folds 0.241 against 0.353 on 89 held-out domains. Choosing the
side-chain model for Upside 3 (upside3.md gate) is the user's.

### Phase 26 - the side-chain comparison on one metric, TM-score (DONE 2026-10-21, user)
User 10-21: "I prefer to use a single metric (TM score?) for all tests". TM-score as the Peng benchmark is scored
(`ff3_benchmark/scoring/tmscore.py`: fixed correspondence, superposition optimised, step 2, normalised by the full
chain): per domain, 4 seeds pooled, frames after T_EQUIL, mean TM and the fraction of frames at TM > 0.5. mdCATH at
the fixed points (`mdc_nobp_03`, `mdc_ctrl_03`) by `checks/converge_20261020/tm_panel.py`; the 44-domain panel rerun
at both fixed points at the training time step 0.009 (tags `p44_nobp_03`, `p44_ctrl_03` in `ff3_selection/runs/`,
params `params/mdc_<nobp|ctrl>_03`, `checks/converge_20261020/panel44_dt009.sbatch`); Peng's benchmark for the
38-step releases only (user: "44-domain panel only").

**Review (findings 1.21).** Mean TM to the native: mdCATH -0.034 (p 7e-8), the 44 domains -0.026 (p 0.007), Peng
natives -0.029 (p 0.18), de novo +0.010 (p 0.49); TM > 0.5 shares equal within error.

### Phase 27 - released ff2.1 on the same three tests (STARTED 2026-10-21, user)
User 10-21: "run validation with released ff2.1 so we know if we should keep ff2.1 or not". Both side-chain arms are
ConDiv retrainings of ff2.1 (`ff_2.1_ctrl38` shares none of ff2.1's trained files, only its Ramachandran library), and
both sit below Peng's published FF2 on his benchmark (findings 1.21), so neither answers whether ff2.1 itself should
stay. Decisions:
- **The released files** are `ff3_selection/params/ff21_released` (md5 equal to `/beagle3` `parameters/ff_2.1` and
  `common/rama.dat`); every run uses each test's own protocol, tool and binary, unchanged, so ff2.1 pairs with the
  retrained arms on the same domains, seeds and time step.
- **Time step 0.009 everywhere**, as the retrained arms' panels and Peng's protocol ran (the 10-01 44-domain
  `ff21_released` panel ran at 0.015 and kept no trajectories, so it was rerun).
- **Peng benchmark:** the 30 arms not yet run, with `bench.sbatch` as `validate_peng.sh` submits them; the two lambda
  arms of 10-01 to 10-04 (11d) are the same protocol and binary (`/beagle3` `obj/` unchanged since 09-30).
- **Analysis runs by itself** (no agent polls): the panels' TM jobs wait on their panels by dependency; a 1-CPU
  collector job wakes every 6 h, scores each finished arm with `score_arms_ff.py`, and when all 32 are scored writes
  the three-way table and stops. Files in `/project/trsosnic/yinhan/checks/ff21_released_20261021/`.
1. [x] mdCATH panel `mdc_ff21_released` (89 domains x 4 seeds) and the 44-domain panel `p44_ff21_released`.
2. [x] TM against the fixed points (`tm_panel.py`): on the 44 domains released ff2.1 0.681, the control 0.650, no-BP
   0.623 (findings 1.37); on mdCATH 0.727, 0.702, 0.667 (remote_jobs.md §1 line 1).
3. [x] Peng, 32 of 32 scored (`checks/ff21_released_20261021/peng_ff21.txt`, DONE 10-29): mean TM at the bottom
   rung, released ff2.1 / `ff_2.1_ctrl38` / `ff_2.1_nobp`, native 0.552 / 0.486 / 0.457, de novo 0.427 / 0.299 / 0.309,
   against Peng's published FF2 0.55 and 0.42 (remote_jobs.md §1 line 1).
4. [x] User 10-21: does the loss reach the other trained force fields? 44-domain panel at 0.015, every epoch end
   against `ff21_released` (`panel44_trajectory.py`): every run of this workflow folds 0.13-0.23 less, most of it in
   epoch 0 (findings 1.37).
5. [x] The same table with the owed epoch-end panels (`panel44_trajectory_final.txt`) and Peng's arms of
   ff_3.0_gdepth and ff_3.1_depth_data scored (`peng_trained.txt`): findings 1.37.
6. [ ] Review: keep ff2.1, or a retrained force field, by the three tests.

### Phase 28 - is retraining's folding loss a workflow defect (STARTED 2026-10-21, user)
User 10-21: "is this a defect in our training workflow? can you fix it?" Every run of this workflow loses 0.13-0.23
folded in epoch 0 (findings 1.37). Decisions: attribute before fixing, by the round-3 method on the round-4 control's
epoch 0 (`c9_00`, ff2.1's library, so every difference from ff2.1 is training), one file at a time put back to
ff2.1's; no workflow change without the user, since every candidate fix (rates, a prior toward ff2.1, freezing
groups, early stopping on a validation panel) departs from the FF2 workflow the project fixes (findings 10.17, memory
`condiv-must-be-ff21-workflow`), while a port defect against the SI is fixed directly. Found (findings 1.37;
`checks/ff21_released_20261021/resets_c9_00.txt`):
- No single file restores ff2.1's folding: the side-chain table (+0.089), the backbone burial (+0.081) and the H-bond
  (+0.068) each give back part and together about all of the 0.225 lost; environment (+0.028) and sheet (+0.035)
  are not resolved. hb and env are pulled one way from step 0, rot spreads as noise, and the training proteins'
  RMSD is flat over four epochs.
- No port defect: the ensemble definitions are Kleinmann's (Peng's code). The loss holds at the training time step
  0.009 (released ff2.1 0.603 against the control's fixed point 0.430). The SI-rate twin `ff30_gdepth_si` lost as
  much (`ds_02` 0.406), so the rates set speed, not the loss.
- Peng and Jumper stopped on a fixed budget short of convergence on purpose, Jumper having seen accuracy fall when
  training continued (findings 1.23). Our gate is our own addition, and every run started from ff2.1, so each is a
  second budget on top of FF2's.
- Why ff3.1 and ff3.2 end at their starting maps (user 10-21): each depth sits where its 0.2-nat prior, centred on
  the start, balances the data; the glycine pull is consistent only pooled over the 37 maps. From ff2.1 the data
  pull glycine alpha_L shallower (t +5.6), from ff3.0's map not at all (findings 1.34). A retraining that should move
  the maps needs a pooled prior, which 1.29 found to transfer best (Phase 29).

The fix options (item 5) were answered by the user's Phase 29 revised decision: every Adam group held at ff2.1.

### Phase 29 - ff3.1.1 and ff3.2.1: the depth training with a pooled prior (STARTED 2026-10-21, user)
User 10-21: "apply the fix and train ff3.1.1 and ff3.2.1", after Phase 28 found each depth held at its start by its
own 0.2-nat prior while the data's pull is clear only pooled. Decisions:
- **The model** (`training/ff31/rama_basin.py`, mode `pooled`): a map's offset on a basin is its central residue's
  shared offset plus the map's own deviation, c_mb = q_X(m),b + d_mb. The deviations are `data` mode's, at its width
  0.2 and on its 1,442 depths. The shared offsets pool the maps of one central residue only (rule 1.8: central GLY
  says nothing about central ALA; the coupling is estimation, as NDRD's hierarchical prior), each under its own
  Gaussian prior, trainable where the residue's pooled native sites reach `data`'s threshold of 20. Pre-proline maps
  (X|right|PRO) keep only their own deviations, as ff3.0's glycine pair left them out (findings 1.14). Same damped
  Newton step per epoch, solved jointly over shared offsets and deviations.
- **The shared offsets' width is cross-validated**, as the per-map widths were (findings 1.29): 10 folds over the
  proteins of each source run's epoch 0, the trainer's own step and held-out map-level gap, widths 0 (= `data`) to 2.
  Chosen: 0.5 (findings 1.34).
- **Verification before launch, no test jobs** (findings 10.16): with the shared offsets off, mode `pooled` gives
  `data`'s step exactly on recorded epoch-0 data (1e-17), and P and its transpose are adjoint (4e-16).

**Revised decision (10-21 13:40, user: "besides rama map not moving bug, try to resolve the accuracy lost bug as well
in this run").** The first chains (`ff311_depth_pooled`, `ff321_depth_pooled`, every group trained) were cancelled 3
minutes into step 0 and kept as `<run>.cancelled_20261021`. Reasons, from Phase 28: the loss is spread over the
co-trained side-chain table, backbone burial and H-bond (findings 1.37); holding some groups while the rest train
lost more folding before (the 10-07 frozen arms, findings 1.21); and Peng and Jumper stopped those terms on a fixed
budget that ff2.1 has already had (findings 1.23). So:
- **Every Adam group is held at ff2.1** (rate 0, `checks/ff311_20261021/freeze_groups.py` on the initial checkpoint;
  the trainer is unchanged). Only the depths train, under the pooled prior: ff3.1.1 = ff2.1 plus depths from NDRD's
  map, ff3.2.1 = ff2.1 plus depths from ff3.0's map. ff3.0's other files carry the loss (folded 0.464), so ff3.2.1
  takes ff2.1's; the two runs differ only in the starting map, and share ff3.1's rerun's minibatch order and
  held-out set (same `ConDiv.py` md5 `df3e2497...`, inputs and fixed engine; target 76, no gate).
- **Runs** `ff311_depths_only` and `ff321_depths_only` (`build_depths_only.sh`).

At step 76 (10-23; findings 1.34): ff3.1.1's glycine alpha_L +0.41 from ff2.1, ff3.2.1 at ff3.0's map; every map but
glycine's alpha_L agrees between the runs to their noise, and that gap went 0.517 to 0.179, still closing ~0.07 an
epoch. The per-run panels were superseded by Phase 30 (user 10-23): the two runs train on until they agree, and the
merged force field is what gets validated.

### Phase 30 - merge ff3.1.1 and ff3.2.1 into ff3.1 and validate it (STARTED 2026-10-23, user)
User 10-23: "train 3.1.1 and 3.2.1 further until they agree, then we can merge them into one (overwrite 3.1) and run
validation on it"; chosen: glpG hybrid included in the validation, merge by averaging. Decisions:
- **Agreement rule, fixed before the data:** at one round, (a) glycine's alpha_L shared-offset gap is no larger than
  the rms of the other trainable shared-offset gaps (the runs' noise, 0.092 at round 4), and (b) the glycine maps'
  gap rms over the data-reached depths is no larger than the non-glycine maps'. Train in epoch pairs: 114, then 133;
  at 152 stop and report.
- **Merge:** the mean of the two runs' offsets per (map, basin) in the common frame (NDRD plus offsets, ff3.2.1's
  including ff3.0's pair), written by `rama_basin.write_library`; the other five files are ff2.1's.
- **Validation:** released ff2.1's three soluble tests on the same binaries and protocols (44-domain and mdCATH
  panels at dt 0.009 with TM comparisons against `ff21_released`, Peng's 32 arms) and glpG on Upside 3 (TM4 at each
  block end, HDX on block 2).
1. [x] p311/p321 dropped from `submit_new.sh` (backup `.bak_pre_phase30_20261023`); both runs continued to step 114.
2. [x] At 114 (10-26): KE/1.5kT at most 1.019, 24 of 24 proteins at every step. Round 6: (a) met (0.072 against
   0.084), (b) not (0.092 against 0.084), short only by the constant +0.063 shift of ff3.0's fitted pair, which the
   data cannot move (findings 1.34). The user merged on that (10-26: "merge into ff3.1 now").
3. [x] Merged and released 10-26 as `ff_3.1` (`scratchpad/ff31_merge/`; `checks/ff31_merged_20261026/release.sh`):
   rama.dat `5b66c78a`, the other five ff_2.1's; glycine figure to ~/Downloads; the old ff3.1 and ff3.2 sets and
   their results moved aside as `.bak_pre_merge_20261026` (user: "from now on ff3.1 refers to the merged version").
   Not through `validate_ff.sh`: it extracts a checkpoint and patches Upside 2 glpG seeds, and the glpG validation
   runs on Upside 3 instead (user's choice).
4. [ ] Validation (`checks/ff31_merged_20261026/submit.sh`: panels mdc_ff31 and p44_ff31 with their TM jobs, Peng's 32
   arms and the collector; glpG on Upside 3, Phase 24 2b.4); read each as it finishes (remote_jobs.md §1 lines 2-3).
   Panels read 10-27: ff3.1 is level with released ff2.1 on both (mean TM +0.006 [-0.001, +0.012] on the 44 domains,
   +0.005 [-0.001, +0.012] on mdCATH's 89) and above the control on both (+0.037, +0.031). glpG on Upside 3: ff3.1
   loses TM4 in preparation as ff2.1 does, ff3.0 holds it (findings 3.15; Known Errors). Peng's arms are still running.
   Seven of them (proteinB, proteinL and top7 both kinds, proteinG de novo) stopped 10:31 10-28 when their chunks'
   self-resubmission met the Slurm controller outage; resubmitted 10-28 on the user's word with `bench.sbatch`'s own
   resubmission line, each resuming from its checkpoint (remote_jobs.md §1 line 2).

### Phase 31 - glpG in a DDM micelle with ff3.1 on Upside 3 (STARTED 2026-10-26, user)
User 10-26: "setup a DMM simulation for glpG, which we did experiment on ... DMM should be single layer instead of
bilayer ... run it with ff3.1"; "I will build a DDM micelle with charmm-Gui (without protein in it), but you will
provide me the radius and number of DDM molecules"; "you should implement the missing dihedral that is needed".
Decisions:
- **The single layer is a micelle.** A planar DDM layer cannot cover glpG's 28.2 A belt: one C12 tail under a
  maltose head gives a lamellar core of 11-14 A (findings 7.1, readme section 5), and the old DDM slab unfolded TM4.
- **DDM is the official Martini 2 topology**, cgmartini `martini_v2.0_DDM_01.itp` (Bjorling and Westenhoff; md5
  `0d587b39`): its three proper dihedrals (GROMACS type 1) are implemented in Upside 3, and its five head
  constraints are carried as the file's own `-DFLEXIBLE` harmonic bonds, Upside having no constraint solver.
- **Sizes from measurement.** Empty DDM micelle (Oliver et al. 2013, SAXS): aggregation number 135-155, oblate core
  semi-axes 15.7-16.1 and 27.9-28.3 A, head shell 5.4-5.8 A, monomer 698 A^3. glpG's belt (oriented CG, |z| <= 14.1
  A) has effective radius 15-18.5 A and reaches 26 A, so the empty micelle's core cannot hold it; a 16 A tail annulus
  around the belt holds 150 (rounded rim) to 200 (square rim) DDM. Told to the user: build N 140, head radius ~26 A.
1. [x] **The dihedral term** `dihedral_spring` (findings 3.14 A236, 10-26), beside `dist_spring` and `angle_spring`:
   V = k (1 + cos(n phi - phi_s)), phi GROMACS's, from one canonical spline of 1 + cos(u); the preparation writes it
   from the ITP's `[ dihedrals ]`, the ITPs read under `FLEXIBLE`; the DDM ITP is the official file. Equal to
   GROMACS's energies and forces on 600 DDM dihedrals, `node_fd` clean, `regress` bitwise unchanged, `index_oracle`
   clean. Built locally only (`obj_dihedral/`); the cluster's Upside 3 tree takes it at step 4, built on midway2.
   Still owed with step 3: DDM in the hybrid's own integration (KE/1.5kT, bond lengths, dihedral distributions
   against GROMACS on the same complex).
2. [ ] **The glpG-DDM complex, built locally by self-assembly** (user 10-26: "charmm-gui fails to build micelle this
   size. Let's build it locally"). The empty micelle is skipped: its core cannot hold glpG. GROMACS 2026.4 on the
   Mac, the potential Upside reproduces (findings 8: reaction field eps_r 15, potential-shifted LJ to 1.2 nm, `sd`
   at 303.15 K), NVT: the prep's oriented CG glpG held fixed, 200 official-topology DDM started in a shell around its
   belt, run until the number bound and the belt coverage stop changing. Free detergent is then removed and the
   complex is the environment the preparation takes. `scratchpad/ddm_micelle/`.
   The 200 ns run (`results.txt`, `contacts_profile.py`; findings 7.5), steady over 100-200 ns: all 200 DDM bound,
   no free micelle, tails within 0.94 nm of 95% of the belt's exposed beads, TM4 tail-covered (W146 tail 1.00). But
   maltose heads lie against the belt: a polar maltose bead within 0.6 nm of 56% of the exposed beads at |z| < 0.5 nm
   (tails 62%), and A37, V41, V122, A190, V194, A197, M198 and V201 are touched by heads only, where POPE/POPG around
   the same glpG puts no head at the belt core. Not a clean detergent ring, so not yet used. Dry Martini gives DDM
   alone the SAXS micelle (findings 7.5: 140 DDM form a micelle of 124, tail core semi-axes 14.5 / 25.3 / 29.3 A
   against 15.7-16.1 / 27.9-28.3, heads 99.5% outside), so the coat around glpG is the protein-detergent contact of
   GROMACS's Martini glpG or the excess detergent; the side-chain/lipid table covers DDM's bead types, so the
   arrangement to judge is the one Upside relaxes to (step 3).
3. [ ] **The preparation's micelle path.** It is bilayer-only today: `require_bilayer_lipids` refuses a single-tail
   detergent, and the xy barostat, tiling and ion slab assume a bilayer. A micelle runs NVT; DDM needs its own
   diffusion target for the friction calibration, from a measurement; the belt solvation gate applies as it is.
4. [ ] **glpG-DDM with ff3.1 on Upside 3**: preparation and REMD, read as the POPE/POPG run is (KE, C-N, DSSP per TM
   helix, TM4).

### Phase 32 - debug the ff3.1 training: does it recover ff3.0's glycine pair (STARTED 2026-10-27, user)
User 10-27: "I suspect there is a defect in our training ... assuming we did everything correct it should converge to
a correct rama map (ff3.0) for GLY", then "setup your debug for ff3.1 training". Findings 1.34 (10-27): the trainer
held ff3.0's glycine pair for four rounds in ff3.2.1; ff3.1 leaves ff3.0 through glycine's beta' basin, which ff3.0
never trained and which pulls in every epoch, and through rounds 5-6, where the two runs moved together because they
share the minibatch order. Decisions:
- **The test with a known answer.** ff3.1.1 as built (`build_depths_only.sh`: ff2.1, every Adam group held, depths
  in mode `pooled` from NDRD) with one change, glycine parameterised as ff3.0 is: only its shared alpha_R and alpha_L
  train; its four other shared offsets and every GLY map's deviations stay 0 (a mask on the initial checkpoint,
  `restrict_gly.py`; the trainer is unchanged). Every other map trains as in ff3.1.1. Expected if the training is
  correct: glycine's shared pair reaches ff3.0's (alpha_R -0.107, alpha_L +0.517 in the common frame), the pair
  ff3.2.1's data held at no pull for four rounds.
- **Two runs, two minibatch orders**, so their spread is the training's own noise: `ff311_glypair` (ff3.1.1's order,
  so it differs from ff3.1.1 only in the glycine mask) and `ff311_glypair_mb2` (the order `initialize` drew; the same
  456 proteins and held-out set, which a fixed seed draws from the sorted list).
- **Reading, fixed before the data:** per round, both runs' glycine pair, its per-epoch data pull (t over 19 steps,
  `pooled_pull.py`) and -ln(P_alpha_L / P_alpha_R) over the 37 GLY|X maps (`gly_LR.py`, ff3.0 -0.598). Passed when the
  pull on both is under |t| 2 for two epochs and the pair, averaged over both runs' last two rounds, is within 0.1 of
  ff3.0's on each basin (0.1: the other residues' shared-offset gap between ff3.1.1 and ff3.2.1, rms 0.084-0.116).
  Passed means the trainer is sound and ff3.1's glycine is the beta' basin and the co-training; failed means a defect
  in the glycine pair's path, then located.
- Target 76 (four rounds), stop for the user. Scripts and logs `/project/trsosnic/yinhan/checks/ff31_debug_20261027/`.
1. [x] Built 22:50 10-27 (`build.sh`, `build.log`): 1,517 trainable depths -> 1,403 (glycine's shared offsets 6 -> 2,
   its 40 maps' 110 deviations -> 0); both initial checkpoints equal ff3.1.1's in every other field, native site
   counts to 4e-12 (summation order), the held-out 46 the same, `_mb2`'s order differing in 452 of 456 places
   (`compare_init.txt`).
2. [x] Submitted 23:03 10-27 to 76: 49634971 (R from 23:05), 49634972 (R from ~23:30); remote_jobs.md
   §1 line 2.
3. [x] Read at each round end and at 76. Round 1 (read 22:10 10-28, `ff311_glypair` / `_mb2`): glycine's pair aR
   +0.021 / +0.009, aL +0.216 / +0.163 (ff3.0 -0.107 / +0.517); epoch-0 pull aL t +4.1 / +4.2, aR -1.7 / -1.5;
   -ln(P_aL / P_aR) -1.025 / -1.065 (ff2.1 -1.219, ff3.0 -0.598). alpha_L moves toward ff3.0's and is still pulled;
   the test reads rounds 3-4. Round 2 (read 09:30 10-29), `_mb2` only: aR -0.006, aL +0.301; epoch-1 pull aL t +3.0
   (summed +30.8), aR -1.5, other shared offsets |t| at most 2.1; -ln(P_aL / P_aR) -0.913. alpha_L keeps moving
   toward ff3.0's and is still pulled. `ff311_glypair` hung in step 34 from 22:41 10-28 (a worker's Pool child died
   of a glibc double free, cause not identified); cancelled 09:20 10-29 with 3g0m's files kept, its insurance link
   reruns step 34 (remote_jobs.md §1 line 2), so its round 2 comes later. Round 3 (read 12:40 10-29), `_mb2` only
   (`rama_round_03.dat` md5 `f65a593e`): aR +0.012, aL +0.370; epoch-2 pull aL t +1.6, aR -0.1, the first epoch under
   |t| 2, other shared offsets |t| median 0.6, max 2.9; -ln(P_aL / P_aR) -0.863. The pair is still 0.12 and 0.15
   from ff3.0's, so the rule waits on round 4 and on `ff311_glypair`. Margin constant at +0.192, 24 of 24 proteins
   every step, KE/1.5kT at most 1.013.
   **Verdict at 76, read 16:50 11-04 (Mac Studio; `pooled_pull.py <run> 2 3` and round 4 as recorded): failed.**
   Rounds 3 and 4, `ff311_glypair` / `_mb2`: aR +0.051, +0.069 / +0.012, +0.012; aL +0.375, +0.456 / +0.370, +0.388.
   Averaged over both runs, aR +0.036 and aL +0.397, 0.143 and 0.120 from ff3.0's (rule: within 0.1 on each). Pull:
   `_mb2` under |t| 2 in epochs 2 and 3 (aL +1.6, +0.6), `ff311_glypair` not (aL +1.5, then +2.7). On the old
   native target the trainer does not reach ff3.0's pair in four rounds: alpha_L still rises and is pulled, alpha_R
   sits at +0.01 to +0.07 with no pull (|t| at most 0.3), so the data does not separate it from ff3.0's -0.107. The
   cause is not located. Phase 33's native-target defect is a candidate, unproven: this test never ran on the fixed
   target. Not rerun (decided 11-04 at the user's delegation, "decide for me what needs to be run"): the target is
   retired, and on the fixed target ff3.2's shared glycine pair after round 3 is aR -0.095, aL +0.580, within 0.1 of
   ff3.0's (Phase 38 item 11), though with every term trained, which this test excludes. The same test on the fixed
   target is proposed only if ff3.2's glycine moves away from ff3.0's pair.

### Phase 33 - fix the training's native target; ff3.1 retrained on it, and ff3.2 with every term trained (STARTED 2026-10-28, user)
User 10-28: "try a version with everything trainable, start with current ff3.1, call it ff3.2. Fix ff3.1 according to
your plan, still call it ff3.1 ... start from either ff3.1.1 and ff3.1.2 or current ff3.1"; then: ff3.2 on the fixed
target, the Phase 32 runs kept.
- **The defect** (findings 1.34, 10-28): ConDiv's native side is a replica under the force field itself with a weak
  distance restraint (1/3^2, holding ~1 A RMSD, the original trainer's), which holds the fold but not the backbone
  dihedrals. At ff2.1 it keeps each residue in its native basin 0.98 (alpha_R) down to 0.49 (glycine beta'), 0.40
  (non-glycine pPII') and 0.004 (non-glycine beta'); where it leaves the native, the native side follows the map as
  the free side does, so a depth's gap need not close and its offset drifts (glycine beta', every epoch of both ff3.1
  runs, the same gap in the held-out proteins).
- **The fix:** the native replica alone also holds each residue's phi and psi near the native's: a periodic harmonic
  spring per dihedral (the engine's `Dihedral` and `Spring` nodes, as Upside's omega spring is written), width 20 deg
  at T0 (k = T0 / sigma^2), a folded residue's typical phi/psi spread, so it holds the basin and leaves the basin's own
  breadth. The distance restraint stays. The gradient is unchanged: every <dV/da> is still evaluated under the free
  Hamiltonian, so the springs change only which conformations the native side samples. Implemented in the runs' own
  `ConDiv.py` (`add_native_rama_restraint`); no other change to the workflow.
- **Gate at step 0, fixed before the data:** in the step's native replicas, the own-basin population of glycines
  native in beta' rises from 0.49 to at least 0.75 and alpha_R natives stay at 0.95 or more; the free ensemble's is
  unchanged by construction. Failed means the springs do not hold the native, and both chains stop for the user.
- **Start: the released ff3.1** (rama.dat `5b66c78a`; its merged shared offsets and deviations from
  `scratchpad/ff31_merge/merge_ff31.npz`), every other file ff2.1's; base library NDRD with priors centred on it, as
  ff3.1.1's; ff3.1.1's minibatch order and held-out set. The round-0 library must equal `parameters/ff_3.1/rama.dat`.
  - `ff31_nativefix` (ff3.1): ff3.1.1's design, every Adam group held at ff2.1, every depth trainable (all six basins
    of every central residue that reaches the data threshold), nothing else held.
  - `ff32_nativefix` (ff3.2): the same, every Adam group at the trainer's rates (everything the engine gives a
    gradient for), as the ff3.1/ff3.2 reruns of 10-18 trained.
- Target 76 (four rounds), stop for the user. Read per round: glycine's six shared offsets and their pull,
  -ln(P_aL / P_aR) on the GLY|X maps (ff3.0 -0.598, ff3.1 -0.825), native-basin fidelity by class, and for ff3.2 the
  H-bond margin and the epoch-end panels as the earlier all-term runs were read.
  Scripts and logs `/project/trsosnic/yinhan/checks/ff31_fix_20261028/`.
1. [x] `ConDiv.py` (md5 `54383004`) with `add_native_rama_restraint`; static check on 1bm8 and 3v0r
   (`check_restraint.py`): the engine's dihedral equals the spring centres to 2e-6 rad, the springs cost 1e-10 E_up at
   the native and 0.5 k d^2 to 3e-7 off it, the force finite.
2. [x] Built 02:20 10-28 (`build.sh`, `build.log`): both round-0 libraries md5 `5b66c78a`, the released ff_3.1's; the
   merge's few untrainable deviations (at most 1e-7, the basin fit's rounding of ff3.0's pair) kept as fixed parts of
   the map; rates zero (`ff31_nativefix`) and the trainer's (`ff32_nativefix`); every other field ff3.1.1's
   (`compare_start.py`). The gate script on ff3.1.1's own step 0 reads glycine beta' 0.356: FAIL, as the old target.
3. [x] Submitted 02:26 10-28 to 76: 49635325, 49635326 (remote_jobs.md §1 line 2).
4. [x] **The step-0 gate, read 10:50 10-28: FAIL as written, and the threshold is out of reach** (findings 1.34).
   Glycine beta' natives (n 21) 0.656 in ff3.2, 0.660 in ff3.1 (old target on the same proteins 0.356); alpha_R
   0.998. An ideal 20 deg Gaussian about each native gives these glycines 0.726 at most, since half sit within a
   spring width of a basin edge, so no 20 deg spring can reach 0.75. Over epoch 0 so far (ff3.2 steps 0-10, n 211)
   0.754 against that ceiling's 0.769. Both chains died 10:41 10-28 in a Slurm controller outage (ff3.2 in step 11,
   ff3.1 in step 16; no code error). User 10-28 "proceed with your best decision": both continue, since the springs
   hold each basin at a 20 deg spring's ceiling and the 0.75 was set above it; the threshold is not changed, the
   decision rests on the measured ceiling. Links 49635669 (ff3.2) and 49635327 (ff3.1, nice 10) released 10:58 10-28,
   ff3.2 first; the debug chains (Phase 32) at nice 10 behind ff3.2.
5. **ff3.2 has priority over ff3.1** (user 10-28, after Jumper's and Peng's statements that ConDiv trains all
   interaction parameters jointly: Jumper thesis p. 42-43, 65-66; Peng 2022 p. 551, SI p. 3). On every scheduling or
   reading conflict ff3.2 goes first.
6. [ ] Read at each round end. **Round 1, ff3.2** (read 22:10 10-28; ff3.1 is at step 16, its link pending): glycine's
   shared offsets aR +0.026 -> -0.131, aL +0.422 -> +0.517, beta' -0.253 -> -0.316 (beta, pPII, pPII' within 0.04),
   so its pair is ff3.0's (-0.107 / +0.517) after one round; epoch-0 pull aR t -3.2, aL +3.3, beta' -2.6, while the
   held-out proteins pull aL the other way (-3.9 summed, training +40.2); -ln(P_aL / P_aR) -0.567 (ff3.0 -0.598,
   ff3.1 -0.825). Native fidelity over epoch 0 (`native_fidelity.py`): glycine beta' natives 0.759 (n 366; ff3.1's
   steps 0-15 0.756), alpha_R 0.997, non-glycine pPII' 0.904, non-glycine beta' 0.096 (n 26). **H-bond margin +0.192
   -> +0.106 (step 18) -> +0.059 (step 31), under the +0.10 line**, E_beta now below E_alpha; at the same steps the
   all-term ff3.1 rerun `a31` read +0.160 / +0.119 and the control `c9` +0.135 / +0.130, so this run loses the margin
   about twice as fast. 24 of 24 proteins every step, KE/1.5kT at most 1.017. User 10-28 "proceed with your
   suggestion": the run keeps training under the +0.10 line, as the earlier all-term runs did.
   Glycine at 22:40 10-28: the pooled glycine map's alpha_L - alpha_R (`gly_rama_ff31_maps.py`'s cells) is -0.812
   in ff3.2's round 1, against ff3.0 -0.836, the merged ff3.1 -1.064 and ff2.1 -1.460; over epoch 1's first 14
   steps the pull is gone (alpha_R t -0.7, alpha_L +0.3, beta' -1.1), so the data holds it at ff3.0's balance.
   ff3.1 (steps 0-15, no round written yet) is pulled the same way: alpha_L t +3.3, alpha_R -1.4, beta' -3.0.
   **Round 2, ff3.2** (read 09:30 10-29): glycine's shared offsets aR -0.131 -> -0.196, aL +0.517 -> +0.536, beta'
   -0.316 -> -0.350 (beta +0.057, pPII +0.056, pPII' -0.052); the epoch-1 pull is under |t| 2 on every glycine basin
   (aR -1.3, aL +1.1, beta' -1.5; held-out aL -3.6 summed), the other shared offsets' |t| median 0.8, max 3.1.
   -ln(P_aL / P_aR) -0.567 -> -0.480, now 0.12 above ff3.0's -0.598 (less alpha_L than ff3.0). Native fidelity over
   epoch 1: glycine beta' natives 0.773 (n 366), alpha_R 0.997, non-glycine pPII' 0.906, non-glycine beta' 0.098
   (n 26). H-bond margin +0.080 at epoch 1's end, +0.036 at step 50, +0.051 at step 54 (dhb -0.489 -> -0.541); 24 of
   24 proteins every step, KE/1.5kT at most 1.016.
   **Round 3, ff3.2** (read 12:40 10-29; `rama_round_03.dat` md5 `67dd261c`): aR -0.196, aL +0.536 -> +0.567, beta'
   -0.350 -> -0.385 (beta +0.047, pPII +0.049, pPII' -0.056); the epoch-2 pull aR t -0.2, aL +1.3, beta' -1.3, the
   other shared offsets' |t| median 0.6, max 2.0. -ln(P_aL / P_aR) -0.451, a further 0.03 from ff3.0's -0.598 (less
   alpha_L still). Native fidelity over epoch 2: glycine beta' 0.777, alpha_R 0.989; non-glycine alpha_R 0.997, pPII'
   0.907, beta' 0.098 (n 26). The margin came back to +0.058 at epoch 2's end and is +0.061 to +0.067 over steps
   57-61; 24 of 24 proteins every step, KE/1.5kT at most 1.015.
   **Round 4, ff3.2, at the target** (read 17:10 10-30; step 76 done 11:58 10-30; `rama_round_04.dat` md5
   `96e265d2`): aR -0.196 -> -0.231, aL +0.567 -> +0.554, beta' -0.385 (beta +0.066, pPII +0.062, pPII' -0.053); the
   epoch-3 pull aR t -0.6, aL -0.0, beta' -0.4, the other shared offsets' |t| median 0.5, max 2.2, so the training data
   no longer moves glycine; the held-out proteins still pull aL down (-4.8 summed). -ln(P_aL / P_aR) -0.425, 0.17
   above ff3.0's -0.598 (rounds 1-4: -0.567, -0.480, -0.451, -0.425; less alpha_L each round, by less each round).
   Map step rms by round 0.104, 0.074, 0.051, 0.044; the held-out gap left after each round's step about 1.00, as in
   every round. Native fidelity over epoch 3: glycine beta' 0.782, alpha_R 0.989; non-glycine alpha_R 0.997, pPII'
   0.906, beta' 0.099 (n 26; free 0.002). Margin +0.042 (step 69) to +0.065 (step 75), dhb -0.575 -> -0.605, E_beta -
   E_alpha -0.036 -> -0.071 over steps 65-75; 24 of 24 proteins every step, KE/1.5kT at most 1.013. **Convergence
   gate at step 76** (`convergence_gate.py`, steps 58-76, run by hand 17:30 10-30;
   `checks/ff31_fix_20261028/gate_step76_ff32_nativefix.txt`): NOT CONVERGED, `dhb` alone pulled (p 0.0045 against the
   cut 0.0050; every other group p 0.82-1.00), the one-scalar H-bond term that fell -0.575 -> -0.605 over steps 65-75.
   **Round 5, ff3.2, at step 95** (read 14:05 10-31; step 95 done 03:10 10-31; `rama_round_05.dat` md5 `ad998fe5`):
   aR -0.231 -> -0.223, aL +0.554 -> +0.547; the epoch-4 pull aR t +0.2, aL -0.0, beta' -0.6, pPII' +0.8, the other
   shared offsets' |t| median 0.4, max 1.7; held-out aL still down (-6.2 summed). -ln(P_aL / P_aR) -0.439, the first
   round to move back toward ff3.0's -0.598 (by 0.014; rounds 1-5: -0.567, -0.480, -0.451, -0.425, -0.439), so the
   glycine balance has stopped moving at 0.16 less alpha_L than ff3.0 (P_aL / P_aR 1.55 against ff3.0's 1.82 and the
   merged ff3.1's 2.28). Map step rms 0.041. Native fidelity over epoch 4: glycine beta' 0.785, alpha_R 0.989;
   non-glycine alpha_R 0.998, pPII' 0.907, beta' 0.100 (n 26). Margin +0.064 (step 76) rising to +0.095 (step 94);
   dhb fell every step, -0.608 -> -0.647; E_beta - E_alpha -0.080 -> -0.076; 24 of 24 proteins every step, KE/1.5kT
   at most 1.013. **Convergence gate at step 95** (steps 77-95, by hand 14:00 10-31;
   `checks/ff31_fix_20261028/gate_step95_ff32_nativefix.txt`): CONVERGED, dhb p 0.027 against the cut 0.005, every
   other group 0.71-1.00. dhb still moved one way every step; the gate passes it under its family-wise cut (0.05 / 10
   groups), and a single-group 0.05 test would not.
   **ff3.1 (`ff31_nativefix`), rounds 1-4** (target 76 reached 11:20 10-31; read 10-31, user: "Check the basin depth
   difference for alpha l and r in GLY for ff3.1"; round 4 md5 `7693f10a`): glycine's shared aR +0.026 -> -0.052,
   -0.123, -0.155, -0.171, aL +0.422 -> +0.498, +0.496, +0.493, +0.495. Pooled glycine map (GLY|right|ALL plus the mean
   change of the 37 GLY|X maps, nonhelix zero) alpha_L - alpha_R by round -1.064 (released) -> -0.904, -0.831, -0.798,
   -0.781 (ff3.0 -0.836, ff2.1 -1.460, ff3.2 at 95 -0.675); -ln(P_aL / P_aR) -0.825 -> -0.666, -0.594, -0.561, -0.545
   (ff3.0 -0.598, ff3.2 -0.439). The epoch-3 pull is gone (aR t -0.3, aL +0.3, beta' -1.3; other shared offsets |t|
   median 0.5, max 1.9); the held-out proteins still pull aL down (-4.8 summed). Native fidelity over epoch 3: glycine
   beta' 0.771, alpha_R 0.989; non-glycine alpha_R 0.997, pPII' 0.906. No error line, KE/1.5kT at most 1.014. With
   every Adam group held, the depths settle 0.11 (L - R) from ff3.2's, which trains the other terms with them
   (`checks/ff32_fold_20261031/gly_depths.py` and `gly_LR_runs.py`, run on the Mac with the repo .venv).
7. [ ] ff3.2's epoch-end panels, the folding test of the fix (epoch 0 read 23:30 10-28: folds 0.449, -0.167 [-0.206,
   -0.129] against released ff2.1, level with `a32_00` and `a31_00`, so the fix does not cure epoch 0's loss; findings 1.37): tag `n32_EE` added to `submit_new.sh` (user 10-28), so
   each epoch end gets the 176-run panel the all-term runs had and reads against `a31_EE`, `a32_EE` and `c9_EE`
   (findings 1.37's table). `extract_ff.py` on the epoch-0 checkpoint writes a `rama.dat` md5-equal to the run's
   `rama_round_01.dat` (`0c9b7978`; `checks/ff31_fix_20261028/extract_test_n32_00/`). **Epoch 1** (`n32_01`, read
   17:10 10-30 by `paired_npz.py`): folds 0.414, -0.201 [-0.246, -0.160] p 1.8e-08 against released ff2.1 (40 of 44
   domains lower); -0.035 [-0.076, +0.004] p 0.22 against its own epoch 0 (mean Q -0.022, p 0.005); -0.066 [-0.110,
   -0.025] p 0.003 against the earlier all-term rerun's epoch 1 `a32_01` (0.481); -0.035 p 0.09 against `a31_01`
   (0.449); level with the control `c9_01` (0.405; +0.009, p 0.98). **Epochs 2 and 3** (read 14:05 10-31): `n32_02`
   folds 0.436, -0.180 [-0.227, -0.136] p 5.9e-08 against released ff2.1 (40 of 44 lower), level with `a32_02` (0.435)
   and `a31_02` (0.462; -0.027, p 0.13), above `c9_02` (0.375; +0.061, p 0.003); `n32_03` 0.431, -0.184 [-0.231,
   -0.140] p 1e-07 (39 of 44 lower), level with `a32_03` (0.432), `a31_03` (0.420) and `c9_03` (0.430), +0.017 p 0.25
   against its own epoch 1. **Epoch 4** (`n32_04` 49686492, 14:00-14:46 10-31, read 15:00): folds 0.447, -0.169
   [-0.215, -0.126] p 9.4e-08 against released ff2.1 (40 of 44 lower), mean Q 0.783 against 0.829; level with its
   own epoch 3 (+0.016, p 0.45) and with the epoch-3 references `a32_03` (0.432), `a31_03` (0.420) and `c9_03`
   (0.430), none of which has an epoch-4 panel.
8. [x] **ff3.2 extended one epoch, to step 95, and converged there** (user 10-30: "Go ahead and continue training ff3.2", after the step-76
   gate failed on `dhb` alone): the same chain (`train_chain.sbatch ff32_nativefix 95`, the run's own `ConDiv.py`
   `54383004`, resuming from step 76's checkpoint), so round 5 is written at step 95. The run has no
   `after_training.sbatch`: at 95 run `convergence_gate.py` by hand; not converged, one more epoch up to 114 as the
   gated runs had, then stop for the user. Read round 5 and `n32_04` as rounds 1-4. The rule fixed 10-30 before the
   panels: the full validation (as ff3.1's, plan.md Phase 30) only if the last epoch's panel folds level with
   released ff2.1 (paired 95% interval of the difference including 0); otherwise ff3.2 stops and findings 1.37
   records that the native-target fix does not cure the all-term loss. Step 95 reached 03:10 10-31; the gate there
   reads CONVERGED (item 6), so there is no extension to 114; round 5 is read (item 6). **Decided 15:00 10-31:
   `n32_04`'s interval excludes 0 (item 7), so ff3.2 stops without the full validation**; findings 1.37 records it,
   with what the loss is (item 9).
9. [x] **What is wrong in ff3.2's folding** (user 10-31: "Check what is wrong in ff3.2 that fails to fold protein";
   read only, findings 1.37 "What the loss is"; `checks/ff32_fold_20261031/`). The domains swell with helices and
   strands intact; ff3.2 makes every state away from the native cheaper relative to it, unfolded frames by 12.8 E_up
   on all 16 Peng proteins (released ff3.1 +1.2); about half through the two scalars the DSE target moves (backbone
   burial scale, H-bond energies), the rest through the side-chain tables both targets move. No code defect found;
   A193's SARW fix is missing from this run's trainer. Read as a temperature, ff3.2 at T acts as ff2.1 6% hotter for
   global stability (about 298 K at the panel's 280 K), but not term by term (packing 0.92, H-bond 0.97, backbone
   desolvation 1.34), so no temperature compensates it; ff3.2 is not deployed (item 8's rule).
   [ ] The causal test, for the user to decide (it departs from the SI's lambda only as a diagnostic): one epoch from
   ff2.1 at lambda 0 against the control's epoch 0 (`c9_00`, 0.390), judged by the 44-domain panel and `peng_full.py`'s
   unfolded shift (minutes per parameter set). If lambda 0 keeps ff2.1's folding, the DSE's weight is the cause.

### Phase 34 - disordered regions in Upside 3: how accurate, and what could improve them (STARTED 2026-10-28, user)
User 10-28: "for upside3, investigate the possibility of enhancing intrinsic disordered region simulation accuracy";
then "record everything in upside3.md. We will implement this later." The record is `upside3.md` 8.4 (what the model
gives a disordered chain, the literature, B0 and its reading rules, candidates I1-I3 and steps, with its "Resume here"
in section 12, for a cold session); this phase tracks only status. User 10-28 after B0: "record this ... I will work
on it later in another session".
Decided by the user 10-28: no explicit electrostatic term (the trained terms already carry electrostatics, so it
would count them twice); salt dependence is outside the model.
1. [x] Literature and the SAXS panel (`scratchpad/idp_20261028/lit/`).
2. [x] B0 on the Mac, 10-28 11:56-19:37, recorded in `upside3.md` 8.4. ff2.1 and ff3.1 make the same error. Both
   are 11-15% compact, both collapse ACTR and A1-LCD into globules, and both leave Cv78 too expanded. 10-11 of 16
   entries are unresolved. The routing is I1 with variants; I2 is not indicated and I3 is undecided.
3. [ ] B1 (ACTR at 298 K, about 30 min on the Mac) and B2 (longer sampling or REMD; the user's choice), as in 4.2's
   Steps.
4. [ ] I1-I3: after B0, in the user's order (`upside3.md` 8.1), on the user's word.

### Phase 35 - Upside 3 on the GPU (track G; STARTED 2026-10-29, COMPLETE 2026-11-06, user)
User 10-29: "start implementing GPU for upside3. The target is to be able to use GPU to run simulations with CPU
trained ffs, without any additional training or modifications. You can add GPU support for hybrid as well. The target
GPU to use is the GPU partition on midway2 and midway3, and on similar clusters"; then "connect to midway2 and midway3
to check their gpu available, and test on them when you implement the code"; tests on midway2 `gpu2` and midway3
`gpu` only, not beagle3. The standard is `upside3.md` 10.2; the approved design (route, architecture, milestones) is
`upside3.md` 10.3 and `~/.claude/plans/swift-roaming-floyd.md`.
Key decisions (reasons in `upside3.md` 10.3): the CPU engine stays the reference and host, a device engine is built
from its constructed nodes; one batch is every system of a process, flattened with pre-offset indices; the potentials'
math is shared through `UPSIDE_HD` and lane-type templates, the loops are per backend; the device files also compile
as C++ (host backend) so the device path is tested on the Mac; 64-bit fixed-point accumulation (deterministic, a
non-finite value reads back as NaN); BP one block per system on the CPU's schedule; one CUDA 11.5 binary from midway2
for K80 to A100; development tree `/beagle3/trsosnic/yinhan/upside3_gpu` (the Upside 3 tree is under its validation).
**Complete 2026-11-06** (user: "hybrid preparation can be on CPU. Also modify the scripts in examples so they can run
on GPU on midway2 or midway3. After that you can mark upside3 GPU as complete"). The hybrid's preparation stages and
NPT runs stay on the CPU, which closes item 7's last box and item 11's rest; the examples that the device runs have
an `engine` switch (`upside3.md` 10.5), checked by stub runs (below). **Resume here (state at 2026-11-06, Mac
Studio).** **Validated and closed 11-03 (user: "close what is
validated"): the GPU runs soluble proteins on ff2.1 and ff3.1 with the CPU's results**, by `upside3.md` 10.2's ladder
(findings 11g): V0 by construction; V1 of every node on the 14 standard configs, the 16 Peng proteins' 320 frames
(native, misfolded globules, both BP tolerances) and mixed batches, on the K80, V100, RTX6000 and A100 (items 10-12);
V2 of 1ubq by seeds and its energy drift (items 10-11); V3's melting at a tenth of the Peng duration and its Q and Rg
distributions (items 10-11). **Closed 11-04: mixed batches, by the mdCATH panel** (item 12 step 5: 89 domains x 4
runs per force field in batches of 88-92 systems; mean TM, folded fraction and Q equal to the CPU's). Its scope:
dynamics of one protein or a batch of different proteins per process; a config with an unported node (`Const3D`, `WallSpring_*`, membrane and
restraint terms) is refused by name; V3 cannot resolve a native-basin potential difference below 1-2 E_up. The
energy gain without the thermostat and KE/1.5kT 1.005 are the CPU engine's, which the GPU reproduces (Known Errors).
Open: the hybrid (1rkl 7.0's V1 and V2 and glpG's V1 and V2 pass, and glpG's TM4 block agrees with the CPU's;
stage 7.1, area per lipid, rigid groups and the barostat). Speed: one V100 with 4 ladders samples as fast as one 14-core broadwl
job on proteins, the K80 slower than 4 broadwl cores; glpG's 48 replicas run 850 tu an hour on a V100, 1,100 on the
A100, against 60 on a 28-core broadwl node; an mdCATH batch of 88 systems of 169-242 residues runs 1.8 times as
fast on an A100 as on a 28-core broadwl node after g9b (2.0 times), and batches of 57-166 residues 1.4-1.5 times
as fast on a V100. Build g9b (g9a with the `--gpu` host work parallel over systems, bitwise g9a's on a V100) is the
GPU tree's `obj` since 00:36 11-04.
- Running: nothing (remote_jobs.md line 5 has no job). The panel's trajectories were deleted 11-04 after step 5's
  read (its npz, logs and TM series kept; remote_jobs.md "Disk").
- The computer: the code is HEAD `be8f652` (g9b's `src/main.cpp`; committed and pushed 10:39 11-04 at the user's
  word, "git push all local changes"; g9a's mixed batches and `run.py`'s `remd_engine` in `3aa607d`); the working tree's `src`, `py` and `tests` equal `scratchpad/gpu_work/dev16_home`'s
  (`dev15_home` is g9a). The gitignored tools are in
  `scratchpad/gpu_work` (`g0/`, and `mdc/` for step 5); the bundle `/project/trsosnic/yinhan/checks/handoff_gpu_20261102/`
  holds their 11-02 state. Device tests on a Mac use a home built by `build_home.sh` (the repo's `obj/` lacks the
  device API); the CPU regress baseline is `dev14_record.npz`. The GPU tree has `obj` = `obj_g9b` (md5 `959ee66d`),
  `obj_g9a` (`e928f0fa`), `obj_g8a` and the earlier builds beside it. Before `sync.sh`, compare `scratchpad/gpu_work/configs` with
  the cluster's `checks/configs` by md5 (the cluster's hold the released ff3.1's and `glpg.stage_7.0.up`, which the
  Mac lacks); single files are sent by `scp`.
- The examples (11-06): `engine = "cpu"` or `"gpu"` in 01, 02, 03, 04, 05, 10, 11, 12, 13 and 15 (06-09 use nodes
  the device refuses); with `"gpu"` the self-submitting ones take one task, 4 cores and one GPU of `gpu_partition`
  (also the QOS: `gpu` on midway3, `gpu2` on midway2), and the in-place ones and the `0.run.sh` scripts add `--gpu`
  inside a GPU allocation. `example/16.MARTINI/run.py` gained `cluster` (midway2 or midway3), so its preparation and
  its REMD blocks run on one cluster: before, `remd_engine = "gpu"` submitted midway2's preparation and a midway3 GPU
  block joined by `afterok`, a dependency no scheduler can hold across clusters. Checked on the Mac by stub runs
  (`upside` and `sbatch` logging their arguments, the device-API home `dev16_home`'s `py`): with `"cpu"` every
  command line equals the one before the edit (13's two scripts but for their random seed), and with `"gpu"` each
  differs only by `--gpu` and the GPU job options; the hybrid's six cluster and engine variants submit as designed.
  No example has run on a GPU node since the edit.
- Left, a deployment rather than validation: the GPU code into the Upside 3 tree once its campaigns end (never while
  they run; ff3.2's glpG REMD runs on it now), then a rebuild on midway2 and `regress.py compare` against the tree's
  build.
- The estimate told the user 11-02 15:30: the mdCATH panel 11-05 to 11-07 and glpG TM4 on the GPU 11-06 to 11-09,
  both done 11-04; rigid groups and the barostat 11-07 to 11-10; the whole about 11-10.
- The hybrid's CPU validation (glpG on Upside 3; Phase 24 item 2b 4, Phase 37; remote_jobs.md line 3): ff2.1 (4 of 4
  blocks) and ff3.0 (3 of 3, TM4 held) read; the released ff3.1's block 1 read, TM4 DSSP 0.74 at T 0.70 (Upside 2's
  ff3.0 0.96). The TM4 HDX readout waits on the user's choice of force field. User choices so far: 11-01 (a), V1 of
  the released ff3.1, and "run both"; 11-02 "continue the validation", "Soluble remainder", "fix the bug you find".

Code in `src/device*.{h,cu}` and the ported nodes'
`make_device`; working files in the gitignored `scratchpad/gpu_work/` (`build_home.sh`/`regress_home.sh` build and
regress a copy of the tree; `dev12_record.npz` is the CPU baseline since A239, 4260 arrays, and `regress_hybrid.sh`
rebuilds a copy and regresses the hybrid fixtures alone; `hyb_dyn/pair.sh` runs one hybrid trajectory on both engines;
`sync.sh` sends the tree to `/beagle3/trsosnic/yinhan/upside3_gpu`, whose `build_gpu.sh TAG` builds it on the midway2
login node; `make_subset.py` writes the development configs in `configs/`; `g0/` holds the job scripts `v1.sbatch`,
`v2run.sbatch`, `v2cmp.sbatch`, `diag.sbatch`, and V3's `v3_run.py`, `v3.sbatch`, `v3_analyse.py`; `ff31_configs.py`
writes the ff3.1 configs; `deadzone_repro.py` is A239's reproducer). Jobs: remote_jobs.md line 5. Every CPU change
is checked with `regress_home.sh` against `dev12_record.npz` (A238 and A239 the only intended moves); every device
node with `tests/device_v1.py` on the host backend (the Mac) and on a GPU.
1. [x] G0 probe (findings 11g): K80 driver 460 (CUDA 11.2) and V100 driver 535 both run one CUDA 11.5 binary built on
   midway2 for sm_37 to sm_86; Threefry bits equal, fixed-point sums bitwise and repeatable. The A100 and RTX6000 jobs
   are still queued.
2. [x] G1 infrastructure: `device.h` (backend, `parallel_for`, block-per-system `per_system`/`block_for`/`block_scan`,
   fixed-point `DeviceAccum`), `device_engine` (graph flattening, the CPU's evaluation order, per-node potentials,
   Verlet and multi-step integration, OU thermostat on the same streams, an error flag for failed preconditions),
   `upside --gpu` (host work at frames, pivot moves and replica exchange on the CPU engines), the C API and
   `DeviceUpside`, `tests/device_v1.py`, CMake `UPSIDE_CUDA`. The host backend fills new memory with NaN.
3. [x] G2 bonded and backbone nodes (Distance3D, Angle, Dihedral, Spring, rama_coord, cat_pos, affine_alignment,
   backbone_pairs, infer_H_O, protein_hbond, hbond_energy, rama_map_pot), with the device pair list and interaction
   graph (`device_interaction_graph.h`) and the pair potentials shared in lane-templated headers.
4. [x] G3 placement, environment and coverage nodes (placement_*, weighted_pos, environment_coverage,
   hb_environment_coverage, hbbb_coverage, hbond_coverage, sigmoid_coupling, bb_sigmoid_coupling). V1 passes on the host
   backend for every node of 1ubq, chig and 1dfn without rotamer; on the K80 it passes but for `hbond_energy`'s
   exact-zero test (item 8).
5. [x] G4 rotamer BP (`device_rotamer.cu`): residue pairs by a dense lookup per pair class, numbered in (residue 1,
   residue 2) order; 1xN bead pairs folded into the other residue's energies and 11 pairs into the energy, as
   `fill_holders`; one thread block per system runs `solve_for_marginals`'s schedule (its first-update quirk included),
   each residue's messages multiplied in holder order 33, 36, 66; Bethe energy and envelope derivatives. V1 of the full
   ff2.1 graph passes on the host backend (chig, 1ubq, 1dfn) and on the K80 (chig; 1ubq, 1ubq_rotamer and 1dfn but for
   item 8, before its fix). Configs with nodes not yet ported (`Const3D`, `WallSpring_*`, membrane and restraint terms) are refused
   with their names; V1 reports them as skipped.
6. [x] V2 (`tests/device_dyn.py`, 14-replica REMD of 1ubq, CPU against `--gpu` from one start and seed) passes on
   the K80 and the V100, with and without rotamer (10-29): every replica's KE/1.5kT, potential and N-CA, CA-C, C-N
   means within 2.9 block standard errors (70 per run, one seed each), KE/1.5kT 1.00 +- 0.01 throughout. Speed is not there yet: per
   system and step the K80 takes 323 us (no rotamer) and 837 us (full) against 87 and 253 on 4 broadwl cores, the V100
   101 and 208 against 75 and 181 on 4 Cascade Lake cores. G5's speed work (launch count, host syncs) and V3 follow
   the hybrid.
7. [x] G6 the hybrid (`device_martini.cu`). Revised decision (10-29): `martini_potential` keeps the CPU's candidate
   table, the CSR adjacency over its non-zero pairs with the hybrid's static pair filters applied once on the host,
   in place of the class-by-class index of `upside3.md` 10.3 item 10: the same pairs by construction, and glpG's table
   is only 8.3 M pairs (33 MB per system). The skin cache is a slab per atom of its CSR row, and
   `martini_sc_table_1body`'s a slab per rotamer row of the environment atoms, so neither has a capacity to exceed.
   `martini_interaction.h` holds the pair term the CPU node and the device share; the side-chain table and the two
   springs keep their CPU code and the device has a copy, since sharing them moved the CPU's forces at rounding
   (findings 11g). Dynamics: masses, fixed and z-fixed atoms in both integrators, the g-JF step, the thermostat on the
   g-JF bath's complement, the PO4 hold's set changes uploaded after the host refresh; rigid groups and the barostat
   stay refused.
   - [x] shared pair term; the whole tree's CPU regress 0 of 4260 arrays against `dev6_record.npz` (`dev8_record.npz`)
   - [x] device nodes `martini_hybrid_position`, `martini_potential`, `martini_sc_table_1body`, `dist_spring`,
     `angle_spring`: V1 passes on the host backend for 1rkl 7.0 and 7.1 (the 1.0 A frames past the fixed-point range,
     findings 11g)
   - [x] `DeviceDynamics` and `upside --gpu` for the hybrid: one start and seed, 3.05e-5 A apart after one round
     (rounding), KE/1.5kT equal to 1e-6 over 100 rounds (host backend)
   - [x] build g5a on the GPUs: V1 passes every node of the 11 fixtures, the hybrid's included, on the K80 and V100
   - [x] V2 of the hybrid's GPU lipid excess found and fixed (A239, findings 11g): the g-JF position update's force
     term, below half an ulp of a large coordinate, rounded away where the compiler kept the source order (nvcc;
     clang for z); the update is now x + b dt/m (p + dt/2 f + beta/2) on the CPU and the device. The K80 with the
     fix matches the CPU without exchange (lipid KE +0.1 SE); regress moves only the hybrid dynamics (12 of 4260)
   - [x] V2 of the hybrid on build g7b passes (REMD of 1rkl 7.0, 16 CPU, 16 K80, 8 V100 seeds): Bonferroni 1 on both
     GPUs, the lipid KE of every replica within 1.8 SE (findings 11g)
   - [x] V2 of stage 7.1; rigid groups and the barostat on the device: not ported (user 11-06, "hybrid preparation
     can be on CPU"); the device refuses them by name and they run on the CPU
8. [x] `hbond_energy`'s exact-zero skip removed (user 10-29: "fix the issue"), ledger A238: its sensitivity is the
   energy per H-bond at every count, so backends no longer flip it.
9. [x] G5 speed, step 1: parallelism within an element. nvprof on the K80 (10-30, findings 11g): the time is in
   kernels, not launches or transfers, and in each slow kernel one thread loops serially over hundreds of partners:
   the pair lists' rebuild (1ubq without rotamer: 450 of 2000 us per evaluation) and cut (210 us), BP's incidence
   lists (900 us of full 1ubq's 10.9 ms; BP itself 3.2 ms), the hybrid's `martini_sc_table_1body` (5.2 of 11.4 ms)
   and `martini_potential` (2.1 ms). Decision: `device.h` gets `lanes_for`, one warp per element (one lane on the host
   backend), with an ordered compaction (ballot and prefix count, so the order is the serial one), an in-order float
   sum (the serial order, by shuffles) and `AccumLocal`, a thread's fixed-point partial sum flushed once (integer sums,
   so the same bits as one atomic per term). Every kernel changed keeps its results bitwise; the check is a `--gpu`
   trajectory of each build, compared bit for bit.
   - [x] `lanes_for`, `AccumLocal`, `slots_for` (a launch over a pair list's used slots) and a warp-shuffle
     `block_scan` in `device.h`; the pair-list rebuild, `martini_potential`, `martini_sc_table_1body`, BP's incidence
     lists and the 12 capacity-sized kernels use them (builds g6a, g6b)
   - [x] bitwise against g5b on the K80 (1ubq without and with rotamer, 1rkl 7.0) and on the host backend; per system
     step 360 to 245 us, 867 to 581 us, 14.5 to 6.5 ms (findings 11g)
   - [x] BP's solve (46% of full 1ubq): its passes fused, 3 synchronisations per update instead of 12 (g6c, bitwise
     against g5b on the K80; full 1ubq 581 to 526 us per system step, BP 3.55 to 2.78 s of the profile)
   - [x] g7b (g6c plus A239) installed as the tree's `obj/` (10-30 12:15)
10. [x] The validation ladder completed on g7b (user 10-30, "run them": V1 on ff3.1 and on every GPU type, the protein
    V2 by seeds, then V3).
    - [x] V1 on ff3.1 (chig, 1ubq, 1dfn written as `tests/fixtures.py` does, with ff_3.1 and its `rama.dat`; the same
      31 nodes as ff2.1) and the 11 fixtures: every quantity passes on the host backend, K80, V100, RTX6000 and A100,
      with the same worst errors on the four GPUs (findings 11g); the released ff3.1 (11-01, the three configs
      rewritten, only the Ramachandran tables differ) passes every quantity on the host backend and the V100
      (61986517), the same worst error per config as before
    - [x] V2 of the protein by seeds (`tests/device_dyn.py`, now with the backbone angles): 1ubq 14-replica REMD,
      2000 tu, ff2.1 without and with rotamer and ff3.1, 16 CPU, 16 K80, 8 V100 seeds; Bonferroni 0.087 to 1 over the
      112 comparisons of each config and GPU, and the per-seed means over replicas within 2.0 SE (findings 11g)
    - [x] V3 (REMD melting, CPU against GPU, ff2.1 and ff3.1). Scale decided by the user 10-30: a tenth of each Peng
      native duration, since one full arm takes about a week on a V100. The BP validation's 4 proteins (proteinG,
      homeodomain, WWdomain, NTL9), native start, the Table S2 ladders, dt 0.009, frames every 100 tu, exchanges every
      10; 4 ladders per engine and force field: a CPU job runs 1 (14 broadwl cores), a V100 job 4 (independent by their
      streams, exchanges only within a ladder). `g0/v3_run.py` (from `bp_validation/bp_run.py`, build `obj_g7b`,
      chunked and resubmitting), `v3.sbatch`, `v3_analyse.py` (Q, CA-RMSD, Rg, potential per temperature and T_mid,
      Welch's t over ladders, Bonferroni); a smoke test at 400 tu ran the resume path and the analysis (10-30). All 40
      arms complete in one chunk each (10-31 22:35): Bonferroni 0.12 to 1 per protein and force field, 0.93 over the
      456 comparisons; T_mid within 0.009 (3 K) and 2.2 SE in every pair (findings 11g)
11. [x] The rest of `upside3.md` 10.2's ladder. User 11-02 ("continue the validation", then "Soluble remainder"):
    the soluble part first, needing no device code; each reading fixed here before its data. The soluble part is
    closed 11-03 (Resume here); the hybrid's and the mdCATH panel's rungs run as item 12.
    - [x] V3's Q and Rg distributions, from item 10's 40 arms (no new runs). `g0/v3_dist.py`: per ladder,
      temperature and observable, the deciles 0.1-0.9 over the frames after the first 20% (v3_analyse.py's frames);
      each decile's CPU and GPU ladders (4 and 4) compared by Welch's t, as V3's means were. The distributions agree
      if the smallest p times the number of comparisons is above 0.05 per protein and force field and over all of
      them. Beside, not deciding: each temperature's two-sample KS distance between the engines' pooled frames.
      **Passes** (49746180, 11-02): Bonferroni 1 for each of the 8 protein and force field pairs and over all 1754
      comparisons (smallest p 0.013); the refactored `v3_analyse.py` reproduces `v3/analysis.txt` (empty diff).
    - [x] V1 at scale: the 16 Peng proteins with ff2.1 (Upside 3's Peng runs, `upside3_validation/peng/runs/`;
      the config is the native arm's replica 0 `/input`), 10 frames each, the last frame of replicas spread over
      the ladder: 4 from the native arm (0, n/3, 2n/3, n-1) and 6 from the de novo arm (0-3, n/2, n-1), the low
      ones misfolded globules where the protein does not fold; each frame's CA-RMSD to native and Rg are reported.
      Each config twice: BP at the production tolerance (1e-3) and at 1e-6 (max_iter 1000 both). `device_v1.py`
      gains `--frames` (frames per config from an npz) for it; `g0/v1x_prep.py` writes the configs and frames.
      Passes if every quantity of every frame passes V1's test at 1e-6. At 1e-3 a failing quantity is accepted
      only if the same frame passes at 1e-6 (the stop test fired at another iteration, a known BP property) and
      the frame's potential differs by at most 7.5e-4 E_up and its derivative by at most 8e-5 of its RMS, the BP
      stop-test fix's precedent (`upside3.md` 10.2); otherwise V1 fails.
      On g7b it **failed by this rule** (62076233, V100, 11-02): 30 of 32 configs pass every quantity at both
      tolerances (no BP failure at 1e-3; worst rotamer output error 6.9e-6). BBA and NTL9 fail one quantity each, at both
      tolerances: `hbond_energy`'s output at native replica n-1 (the same frame counted as frame 2's system 1 and
      frame 3's system 0), relative errors 1.67e-2 and 1.50e-3, rounding scale 0. Cause, measured on the CPU (Mac):
      those frames' H-bonds are weak, and both engines form an occupancy as `1.f-expf(-s)` (`hbond.cpp:185`,
      `device_hbond.cu:155`), which for s ~ 1e-6 keeps only whole steps of 2^-24 (BBA's two bonds at exactly 56
      and 1 steps, NTL9's at 571, 70 and 7). One ulp of `expf` between CUDA and libm is one step, 1/56 of BBA's
      energy; the absolute error is 2.2e-7 E_up in both, on frame potentials of 70 and 119 E_up. The CPU's value
      is flat under 4-ulp moves, so the test has no rounding allowance for it. Fixed as A240 (user 11-02: "fix the
      bug you find"): the steps come from two subtractions, `1-hb` per pair (`hbond_interaction.h`) and
      `1-expf(-s)`; both engines now use `log1pf` and `expm1f` (`expm1f` alone left every step in place). On the
      Mac the reproducer, node_fd and regress pass (findings 3.14 A240), and V1 on the host backend passes BBA and
      NTL9 at both tolerances and the 14 standard configs. **Passes on g8a** (V100, read 17:20 11-02): 62096441,
      the 32 configs with `--frames`, passes every quantity at both tolerances (1280 per config; BBA's worst error
      now 8.0e-6, NTL9's 1.4e-5, the largest of all 2.9e-5, WWdomain's `hbond_coverage`), and 62096444, the 14
      standard configs, passes every quantity with the same worst error per config as g7b's 61891693, except that
      the three 1dfn configs lose their worst, `hbond_energy` at 1.5e-4 (now 6.9e-6, 2.6e-7 and 6.9e-6). g8a is
      installed as the tree's `obj` (17:22 11-02; g7b kept as `obj_g7b`).
    - [x] V2's energy drift: `device_dyn.py nve`, N copies at T 0.85 without exchange, the thermostat thermalizing
      the start only (its interval beyond the run). Per copy over the whole run: the drift of the total energy
      (potential plus kinetic; least-squares slope, E_up per 1000 tu), its RMS about that line, the mean potential
      and KE/1.5kT. 1ubq ff2.1 with rotamer and 1ubq ff3.1 (`configs/1ubq.up`, `1ubq_ff31.up`, item 10's V2
      configs), 5000 tu, 4 copies per seed, 16 CPU seeds (broadwl) against 8 V100 seeds. They agree if `compare`'s
      Bonferroni is above 0.05 for each config. **Passes** (g7b; CPU 49746182-83, V100 62076234-35, read 16:55
      11-02): Bonferroni 0.65 (full, largest difference 2.2 SE) and 1 (ff3.1, 1.5 SE). Not decided by the rule:
      both engines gain about 90 E_up per 1000 tu per copy and KE/1.5kT averages 1.12-1.14, so the drift is the
      model's or the integrator's, not the device's (findings 11g); its cause is not measured. The V2 and V3
      results on g7b stand for g8a: A240 moves each occupancy by at most 7.6e-8 on both engines.
    The harness changes passed on the host backend first (MacBook Pro, `scratchpad/gpu_work/dev13_home`: BBA's two
    configs pass every quantity; the 1e-6 tolerance moves BBA's potentials by up to 8e-4 E_up; `nve` on chig keeps
    the total energy within 1 E_up RMS of its line, against 7 with the thermostat on). Submitted 13:40 11-02.
    Still open after these: V2's area per lipid and stage 7.1 (item 7). Closed by item 12: V1's hybrid frames beyond
    1rkl (glpG's), glpG TM4 and the mdCATH panel. Corrected
    11-02: glpG's TM4 REMD does not need item 7. Production sets no rigid group (`martini_hybrid.cpp`
    `rigid_protein_stage`), and glpG's `stage_7.0.up` (`upside3_validation/glpg_ff31`) has no `/input/barostat`;
    replica exchange refuses the barostat anyway. It needs (c) and glpG's own V1 and V2. Item 7's rigid groups and
    barostat serve the preparation stages and area per lipid, an NPT observable.
12. [x] (c) the production workflows on the GPU (user 11-02: "plan that, while still monitoring"). Approved 11-02 with
    the user's choices: glpG's TM4 on ff3.1, mdCATH on ff2.1 and ff3.1, the largest system's capacity, steps 1-2 now
    (steps 3-5 wait for the user's word). Goal: run the two workflows item 11 still owes, the glpG hybrid REMD and the mdCATH panel, on a
    GPU from the workflow scripts, each tested against the same workflow on the GPU tree's CPU engine.
    Measured for the plan (11-02):
    - glpG's `stage_7.0.up` (`upside3_validation/glpg_ff31`): 4712 particles, 25 nodes, all with a device port; no
      `/input/barostat`, no rigid group; `martini_potential`'s candidate table 7,491,136 pairs, which the device shares
      between replicas. Its CPU REMD (48 replicas on 28 broadwl cores, Upside 3 tree) runs 2,070-2,180 tu per replica
      in a 35.25 h block, 11 ms per system step; `run.py`'s comment of about 1,000 tu per block is stale.
    - The mdCATH panel (`ff3_selection/panel.py`): 89 domains x 4 seeds, 356 constant-temperature runs (T 0.8 after an
      anneal from t 96 to 400, 10,000 tu, frames every 10, pivot moves every 5, dt 0.009), one single-thread `upside`
      per run, 28 per node, on the ConDiv tree's Upside 2 binary; TM-score by `checks/converge_20261020/tm_panel.py`.
      A panel is 3.56 M system tu (6.3 h on one 28-core node). No Upside 3 run of it exists.
    - Different proteins cannot share one `--gpu` process (host backend, chig, 1ubq and 1dfn on ff3.1): the device's
      interaction graph requires equal `max_n_edge`, whose default is each system's full pair count, and
      `rama_map_pot` shares its maps, one 72x72 layer per residue. With both checks relaxed in a throwaway copy the
      batch runs, so no other node refuses; the interaction parameters are equal across the three. `backbone_pairs`
      already sizes every system's slab by the largest system's capacity.
    - Runners: the hybrid's `run.py` calls `upside` itself (one process of 48 replicas, sbatch `--wrap` from one
      `slurm_args_file`). The soluble runners are cluster files (`ff3_benchmark/bench_run.py`, its copies in
      `upside3_validation/peng/` and `bp_validation/`, and `g0/v3_run.py`, the only one with `--gpu`).
      `ff3_benchmark/bench_run.py` and `ff3_selection/panel.py` serve running campaigns (ff3.1's Peng arms, ff3.2's
      panels) and are not edited.
    Design (reasons):
    - The device engine's one change: batches of different proteins. Every system's pair slab takes the largest
      system's `max_n_edge`, as `backbone_pairs` does, and each system's own capacity is still tested, so the device
      refuses what the CPU refuses. `rama_map_pot` takes each system's maps, uploading identical maps once, so a batch
      of one protein keeps today's arrays. A batch of one protein stays bitwise (item 9's trajectory check).
    - The hybrid: `run.py` gains `remd_engine = "cpu"` or `"gpu"` in its stage 2 settings, with the GPU job's Slurm
      options and environment beside the CPU ones. Preparation stays on the CPU (the device refuses rigid groups and the
      barostat). A GPU block runs the same command with `--gpu`, on one GPU with 4 cores for the host work (frames,
      exchanges), under `env_upside3_gpu.sh` until (d); ladder, seeds and block restarts are the CPU's.
    - mdCATH: a runner in the GPU tree, `checks/mdc/mdc_run.py`, with `panel.py`'s configs, schedule, frames and seed
      count and an engine argument. A GPU job runs domains of similar size, 4 copies each, in one `upside --gpu`
      process; each run keeps its own output file, so `tm_panel.py` and `paired_npz.py` read it unchanged. The
      reference is the same runner on the GPU tree's build without `--gpu`: the same code, so the comparison isolates
      the device (the Upside 2 panels differ from it by the audit).
    - Not in (c): GPU options in the Peng runners (V3 covered Peng's REMD and no remaining test needs them), (b), (d).
    Steps, each test fixed before its data; every job is listed here for approval:
    1. [x] Mixed batches on the device, on the Mac's host backend first: the change above; CPU regress 0 of 4260
       arrays moved against `dev14_record.npz`; `tests/device_v1.py` gains a batch mode testing every system of one
       mixed process against its CPU engine, run on chig, 1ubq and 1dfn (ff2.1 and ff3.1). On a V100: a 1ubq
       trajectory bitwise equal to g8a's, and the mixed V1 (2 jobs, under 10 min each).
       Mac part done 18:12 11-02 (`scratchpad/gpu_work/dev15_home` against `dev14_home`, HEAD): V1 of the 14 standard
       configs prints the same lines as HEAD's; the mixed batches pass every quantity (ff2.1 worst 5.2e-6, ff3.1 the
       same); host-backend `--gpu` trajectories of 1ubq with exchange and of 1rkl 7.0 are bitwise HEAD's; CPU regress
       0 of 4260 arrays. Build g9a on the GPU tree (remote_jobs.md line 5); on the V100 19:25-19:30 11-02: 1ubq (14
       systems, 101 frames) and 1rkl 7.0 (4 systems, 41 frames) bitwise equal to g8a, at g8a's speed; the mixed V1 passes
       every quantity (ff2.1 and ff3.1, 192 per protein). g9a installed 21:54 11-02, after the `/beagle3` inode quota
       that blocked file creation 19:46-21:51 was reclaimed.
    2. [x] The hybrid's GPU option and glpG on the device. `run.py` as above, its stale comment corrected. glpG's V1
       frames: 10 production frames from `glpg_ff31` block 1 (replicas across the ladder, beginning and end), at BP
       tolerances 1e-3 and 1e-6, by item 11's V1 rule (1 V100 job, under 1 h). A probe of 48 glpG replicas with
       `--gpu` for 20 tu on a V100 and an A100: device memory and time per system step, which set the GPU type and a
       block's length (2 jobs, under 30 min).
       `run.py`'s option written; glpG's frames `checks/configs/v1g/` (`g0/v1g_prep.py`); V1 62105839 and the probes
       62105864 (V100) and 62105868 (A100, both by `g0/glpg_probe.sh`, through `run.py`'s own submission), 18:20.
       glpG's V1 passes all 1040 quantities at both tolerances (worst rotamer output 2.0e-6 and 2.4e-6, 4 times their
       rounding scale). The V100 probe ran 210 tu of 48 replicas in 903 s through `run.py`'s GPU path: 794.7
       us/system/step, 850 tu an hour against the CPU block's 60 (14 times one 28-core broadwl node), 4,382 of 16,384 MiB,
       KE/1.5kT 0.993-1.017; then `run.py` could not write `block_count` (the quota). A CPU-length block of 2,100 tu is
       about 2.5 h on a V100. The A100 probe (62105868 failed at its start on the same quota; rerun 62120973, 23:43):
       628.9 us/system/step, 1,100 tu an hour, 4,495 of 40,960 MiB, KE/1.5kT 0.994-1.014, so a 2,100 tu block is about
       1.9 h on an A100. glpG fits either GPU; the A100 is 1.27 times the V100. Steps 3-5 started 11-03 at the user's
       word, on the V100.
    3. [x] glpG V2 by seeds (`device_dyn.py`, as 1rkl's): REMD of stage 7.0 with 4 replicas over 200 tu, 16 CPU seeds
       on broadwl (about 1 h each on 14 cores) against 8 V100 seeds (`v2seq.sbatch`, about 1 h); KE/1.5kT, protein
       and lipid KE, potential, C-N and lipid diffusion per replica; passes if `compare`'s Bonferroni is above 0.05.
       Submitted 18:25 11-03 on g9a: the config `checks/configs/glpg.stage_7.0.up` is `glpg_ff31`'s stage 7.0
       checkpoint promoted as `run.py` does (its input `pos` and `mom` bitwise the CPU REMD's `remd_start.up`); CPU
       seeds 5001-5016 with 4 cores each (one OpenMP thread per system, so more cores add nothing; about 1.6 h by
       the CPU block's speed), V100 seeds 5201-5208 in one job; work `g0/v2s_glpg/`. **Passes** (read 22:10 11-03,
       `g0/v2cmp_glpg_20261103.txt`): Bonferroni 0.94 over the 48 comparisons, the largest difference 2.6 SE
       (replica 3's CA-C-N angle), lipid KE/1.5kT within 1.2 SE, lipid D within 0.8 SE and the potential within 1.5
       SE in every replica. Per system step the V100 took 4.2 ms at 4 replicas, the CPU 50 ms on 4 broadwl cores.
    4. [x] glpG TM4 REMD on the GPU: `run.py` with `remd_engine = "gpu"` from the CPU run's `stage_7.0` checkpoint
       in a new run directory, 48 replicas, blocks of the CPU's length (about 2,100 tu). Phase 24's readout (TM4 DSSP,
       KE and C-N at T 0.70) against the CPU's block. One trajectory per engine cannot test agreement sharply (V2
       does); a difference beyond the CPU block's half-to-half spread (ff3.1: 0.78 / 0.70) is investigated. Jobs: one
       GPU job per block, its length from step 2's probe.
       Submitted 18:30 11-03 by `g0/glpg_tm4.sh v100 04:00:00` (one block, `run.py`'s own submission; its settings
       those of `glpg_ff31`'s `run.py` but the engine): 3.5 h of REMD, about 2,975 tu at the probe's speed, so the
       block covers the CPU block's 2,150 tu (216 frames); both are read over t 0-2150 by
       `upside3_validation/glpg/glpg_u3_block1.py`, the GPU block's remainder beside.
       **Agrees** (read 23:40 11-03; `g0/glpg_tm4_v100_t0-2150.txt`, `_t2160-2790.txt`, `glpg_tm4_rungs_t0-2150.txt`):
       62200634 ran 2,790 tu (845 us per system step, 800 tu an hour), KE/1.5kT 0.998-1.003 over the 48 replicas.
       At T 0.70 KE/1.5kT 1.000 / 1.005 (protein / lipid; CPU 1.004 / 1.005), C-N mean 1.314 sd 0.120, max 1.80 A
       (CPU 1.312, 0.120, 1.79). TM4 DSSP 0.653 (halves 0.735 / 0.572) against the CPU's 0.741 (0.784 / 0.697): a
       difference of 0.087, the CPU halves' spread, so investigated by `g0/glpg_tm4_rungs.py`, every rung of both
       blocks. The GPU-CPU difference changes sign along the ladder (rungs 0-15 -0.046, 16-31 +0.042, 32-47 +0.055;
       19 of 48 below), and the ladder mean, which the exchanges cannot change, is 0.706 against 0.689 and falls
       alike by quarter (GPU 0.787, 0.729, 0.675, 0.632; CPU 0.766, 0.694, 0.659, 0.638). So T 0.70's difference is
       in which configurations occupy the cold rungs, not a bias of the engine. T 0.795 reads 0.717 against 0.705.
    5. [x] mdCATH on the GPU: `mdc_run.py`; the CPU reference (356 runs on broadwl, about 7 h on 28 cores per force
       field) and the GPU panel (356 systems in size-binned batches on V100s, its cost from a one-batch probe, which
       also times the host work: frames and pivot moves run serially over systems in `main.cpp`'s `--gpu` loop, and
       if they take more than 10% of the run that loop is parallelized as the CPU branch is, bitwise). The engines
       agree if, over the 89 domains, the paired bootstrap 95% interval of the mean TM-score difference (seeds pooled
       per domain, `tm_panel.py`) contains 0 and the paired Wilcoxon p is above 0.05; the folded fraction is reported
       beside, not deciding.
       `checks/mdc/mdc_run.py` (from `scratchpad/gpu_work/mdc/`): `panel.py`'s upside_config options and
       `run_upside` schedule, the tree's ff2.1 and ff3.1 files (md5 equal to the panels' `mdc_ff21_released` and
       `mdc_ff31nf`), the 89 domains sorted by length in 4 batches (57-95, 95-128, 129-166, 169-242 residues; 88-92
       systems), each batch one process of the same build on either engine, seed = batch number; each run's
       `<code>.s<k>.up` and `panel._analyze`'s npz (its phi/psi check against the engine included), tags
       `u3_ff21_<engine>` and `u3_ff31_<engine>`. `panel.py` imports `rama_basin`, which the GPU tree lacks; it is
       read from the ConDiv tree's `training/` (numpy only). Tested on the midway2 login node (2 domains, 20 tu, both
       force fields). Submitted 18:45 11-03: the CPU reference's 8 batches (28 broadwl cores each) and the probe on
       batch 4 of ff3.1 (500 tu, V100), whose result sets the GPU panel's 8 jobs. The CPU reference is complete
       (49777036-43, 1.6 to 3.4 h a batch; 57 to 124 us per system step on 28 cores, batch 1 to 4, equal for the two
       force fields): 356 runs per force field, each to t 9990, no non-finite potential or coordinate, KE/1.5kT after
       t 2000 1.006 on average (1.000 to 1.011 per run, the CPU dynamics' known 1.005), the last frames' longest C-N
       1.89 A (ff2.1) and 1.94 A (ff3.1).
       The V100 probe 62201376 failed 22:50 11-03 when upside started, its log lost with the probe's temporary
       directory (`mdc_run.py` now prints the end of upside's log on a failure; md5 `41f5e515`). On the Mac
       (`dev15_home`, same code) batch 4's 88 systems run on the host backend, and 22 of them for 12 tu (pivot moves
       included) give the CPU engine's KE/1.5kT (2.1-4.0 at T 0.04 before the anneal, on both engines) and no
       refusal. The host backend's peak footprint is 32.1 GB against the CPU engine's 12.0 GB: about 20 GB of device
       arrays, over the V100's 16. Each interaction graph's slab is the largest system's capacity, the full pair
       count n1 x n2 by default, for every system: 227 M slots at batch 4 (environment and H-bond coverage 177 M,
       rotamer 44 M), about 16.5 GB, plus about 3.5 GB of Ramachandran maps (22 domains' own, 2 nodes). The slab
       grows as the longest domain's length squared, so batches 1-3 take about 3, 6 and 10 GB and fit a V100; batch 4
       goes on an A100 (40 GB). The probe was resubmitted 23:49 11-03 on an A100 (62225254).
       The A100 probe (00:01-00:17 11-04): 19,755 MiB of device memory (the Mac's estimate 0.6 GB low); 500 tu in 335
       s, 68.5 us per system step, 1.8 times the CPU reference's 123.2 us on 28 broadwl cores; without pivot moves
       and frames 55.4 us, so the host work was 19.1%, over the 10% rule. The host loop now runs the systems in
       parallel through the CPU branch's own loop (`main.cpp` `for_each_system`, which both branches call; the
       systems' frames, re-centering and moves use only their own state and streams, and the logger's writes are
       already serialised). On the Mac (`dev16_home`): CPU regress 0 of 4260 arrays against `dev14_record.npz`; 4
       threads against `dev15_home` (`mc_bitwise.sh`, frames and moves every tu at T 0.8, pivots accepted) bitwise
       equal on the CPU engine (chig, 1ubq, 1dfn and two mdCATH domains, 2 copies) and the host backend (chig, 1ubq,
       1dfn, 3 copies; three mdCATH domains, 2 copies). Built g9b on midway2 (upside md5 `959ee66d`), installed as
       `obj` 00:36 11-04. Batch 3's device memory measured on the Mac: 10.4 GB (19.7 GB footprint against 9.2), so
       batches 1-3 go on V100s. Submitted 00:38 11-04: g9b's bitwise check against g9a on a V100 (62227671:
       `g0/bitwise.sbatch`, which now fails its job on a difference; 1ubq ff3.1 x 8, frames, swaps and pivot moves
       every tu, 4 threads), and behind it (`afterok`) the panel's 8 jobs 62227672-79 (ff2.1 then ff3.1, batches
       1-4; 1-3 V100 with 4 h, 4 A100 with 3 h, 4 cores each), tags `u3_ff21_gpu`, `u3_ff31_gpu`. Expected about 1.5
       h a batch. The check passed (03:46: 21 frames of 8 systems bitwise equal). The panel ran 04:57-08:29 (1.2-1.9 h
       a batch): 39.5, 51.5 and 65.4 us per system step for batches 1-3 on V100s (CPU 56.5, 76.9, 91.5; 1.43, 1.49,
       1.40 times) and 60.6 for batch 4 on the A100 (CPU 123.5; 2.04 times; 68.5 in the probe before g9b). Checks
       as for the CPU reference: 356 runs per force field to t 9990, no non-finite potential or coordinate,
       KE/1.5kT after t 2000 1.006 (1.001-1.011 per run), the last frames' longest C-N 1.85 A (ff2.1) and 1.84 A
       (ff3.1). Folded fraction, GPU - CPU over the 89 domains (`paired_npz.py`): ff2.1 -0.002 [-0.023, +0.019]
       p 0.91, ff3.1 -0.003 [-0.030, +0.023] p 0.92; mean Q +0.000 for both; every length bin's and fold stratum's
       interval contains 0. **The engines agree by the rule** (`tm_panel.sbatch`, 49803361-62, 08:33-10:36; logs
       `checks/mdc/logs/tm_mdc_u3_<ff>_gpu_cpu_<id>.out`): mean TM, GPU - CPU over the 89 domains, ff2.1 -0.000
       [-0.005, +0.005] p 0.86 (0.727 both; 43 domains lower, 46 higher), ff3.1 +0.000 [-0.005, +0.006] p 0.91 (0.731
       against 0.730; 44 and 45). TM > 0.5: -0.006 [-0.021, +0.010] p 0.33 and -0.006 [-0.022, +0.010] p 0.53. Of the
       28 length-bin and stratum rows (2 measures, 2 force fields) one is below 0.05: ff2.1's mixed stratum, TM > 0.5
       0.999 against 0.992, +0.007 [+0.000, +0.016] p 0.046, the GPU higher, within the 1.4 expected by chance.
    6. [x] Report to the user what runs on a GPU and how fast, and update `upside3.md` 10 and the readiness statement
       (10:50 11-04).
    Estimate (11-02): steps 1-2 11-03 to 11-04, step 3 11-04, steps 4 and 5 11-05 to 11-07.

### Phase 36 - side-chain pair tables coarse-grained from an all-atom force field (STARTED 2026-10-29, user)
User 10-29: derive the SC-SC spline table bottom-up from an all-atom force field (e.g. Amber), "like what we did in
hybrid model", train only "the correction for this CG spline table", and use the CG step to find which side chains
need more than the one-bead table; then "you need to make corresponding change in hybrid spline table as well". The
record is `upside3.md` 7.4 (the model today, routes, the F0-F5 diagnostic, the geometric screen, the hybrid's
corresponding change, open questions, BU1-BU6); this phase tracks only status.
1. [x] Investigated and recorded (10-29), with the geometric screen (`scratchpad/sc_bottomup_20261029/`). Found on
   the way: `rotamer_center_fixed` is a trained output of Jumper's fit, not the C++ tools' (up.md 2.1 corrected).
   Decided by the user 10-29: each side chain stays one CG bead, with more spline tables for orientation and the
   like, never a second bead (findings 10.43); the correction is a table of the CG table's dimension, zero if the CG
   is exact; the force field is for me to find (item 3).
2. [ ] BU1: the user's remaining choices (`upside3.md` 11, item 16): the route, the reference condition, the
   threshold, the stage.
3. [x] The all-atom force field (10-29): DES-Amber with TIP4P-D, ff19SB/OPC as the pilot's second. The pilot checks
   both against the salt-bridge association constants and, for buried pairs, against water-to-cyclohexane transfer
   and the N-methylacetamide dimer in CCl4 (`upside3.md` 7.4).
4. [x] The user's two points (10-29), measured and recorded in `upside3.md` 7.4 ("Tables against sites", "Buried
   and exposed pairs"). The 136 GB was the dense grid only. Most contacts are buried, so two limits mixed by burial
   are proposed (findings 10.44).
5. [x] The user's 10-30 points, measured and recorded in `upside3.md` 7.4 (`scratchpad/sc_bottomup_20261029/sites/`).
   * Sites only "if more than 1 bead can make it more accurate and faster". Sites run in today's engine (exact
     against ff2.1 when co-located) and cost +21% (ubiquitin) and +39% (CA II), against my 10-29 estimate of +1% and
     +21% (findings 10.45). On a steric proxy one bead with a frame (F4) is more accurate than sites for all five
     residues, at a cost of at least +17% and +21% on the pairs that involve them. One bead stays.
   * F4 still needs a fit that places no false well (MET-LEU) and a second direction in the placement node (BU3).
   * Implicit water: no model can be the reference, so W_water stays explicit. PB or an accurate GB is a candidate
     only for U_dry's electrostatics, after a check on buried charges.

### Phase 37 - deploy the fixed-target ff3.1 and validate it (STARTED 2026-10-31, user)
User 10-31: "Deploy ff3.1, run validations (Peng, glpG, and other tests we ran)", then, asked which ff3.1: the retrain on
the fixed native target replaces the released merge. From now on ff3.1 is `ff31_nativefix` at step 76 (Phase 33 item
6: glycine settled, -ln(P_aL/P_aR) -0.545); the 10-26 merge is retired with a backup, as the merge retired its
predecessors (Phase 30). Scripts and logs `/project/trsosnic/yinhan/checks/ff31_nativefix_release_20261031/`.
- **Files:** `extract_ff.py` on step 76's checkpoint; rama.dat must be md5-equal to the run's `rama_round_04.dat`
  (`7693f10a`) and the other five files ff_2.1's values (every Adam group was held), so they are released as ff_2.1's
  files byte for byte, as the merge was.
- **Release** (release.sh of 10-26, adapted): the four trees' `parameters/ff_3.1` (ConDiv `$P`, the shared Upside 2
  deployment, the Upside 3 tree, `ff3_selection/params`), md5-verified; the merge kept as `.bak_pre_nativefix_20261031`
  beside each. Running Peng arms never re-read their parameters (bench_run.py builds the config once), but the new arms
  reuse the run directory names, so the merge's 5 running Peng chunks and its collector are cancelled first and its
  runs, scores and Upside 3 glpG directory move aside with the same suffix. The GPU tree (`upside3_gpu`, line 5's own
  session) is not touched; the Mac repo's `parameters/ff_3.1` is updated with a backup.
- **Validation, the merge's tests** (Phase 30's submit.sh): the 44-domain and mdCATH panels at dt 0.009 with TM-score
  against released ff2.1 and the control; Peng's 32 arms on the pre-audit Upside 2 engine and their collector; glpG on
  Upside 3 (the merge's `glpg_ff31/run.py`, one REMD block, TM4 read at T 0.70 against ff3.0's 0.85). Tags `p44_ff31nf`,
  `mdc_ff31nf`; Peng and glpG under `ff_3.1`.
1. [x] Extracted 16:45 10-31 (`extract.log`): rama.dat md5 `7693f10a` (= `rama_round_04.dat`); bb_env, hbond,
   environment and sheet md5-equal to ff_2.1's, sidechain.h5 equal to 2e-16 (`compare_sidechain.py`), so released as
   ff_2.1's files.
2. [x] 16:47-16:49 10-31: the merge's 5 Peng chunks and collector cancelled (`release.log`); `release.sh apply`
   (`release_apply.log`): four trees md5-verified; the merge's ff_3.1 in `<tree>/backup/` and
   `params_superseded/bak_pre_nativefix_20261031/`, its 32 Peng runs and 223 logs in `runs_superseded/`,
   `logs_superseded/`, scores `score/ff_3.1.bak_pre_nativefix_20261031`, glpG `glpg_ff31.bak_pre_nativefix_20261031`;
   Mac repo `parameters/ff_3.1/rama.dat` replaced (old `rama.dat.bak_pre_nativefix_20261031`).
3. [x] 16:50 10-31 (`submit.sh`, ids in `submitted.log`, remote_jobs.md §1 line 2).
4. [x] Read each as it ends. Panels read 23:40 10-31 (findings 1.34): 44 domains fold 0.631 against released
   ff2.1's 0.603 (+0.028 [-0.004, +0.059]), mdCATH 0.515 against 0.488 (+0.027 [+0.000, +0.053]), level with the
   merge; mean TM level with ff2.1 on both (+0.001 and +0.004, mdCATH read 01:30 11-01). glpG keeps TM4 through
   preparation (stage 7.0 DSSP mean 0.95; merge 0.36); REMD block 1 (read 07:30 11-02, findings 3.15) holds TM4 at
   DSSP 0.74 at T 0.70, between ff3.0's 0.85 and the merge's 0.42, falling within the block (halves 0.78 / 0.70) at
   both ends of the helix. Peng's collector was cancelled 13:48 11-13 at 23 of 32 scored (user 11-13: "cancel current ff3.1, 3.2 and 3.3 validations, since we know their training is flawed"),
   so `peng_ff31.txt` is never written.

### Phase 38 - fix the all-term training's folding loss, then continue ff3.2 (STARTED 2026-10-31, user)
User 10-31: "Fix the folding issue and continue working on ff3.2". The loss is measured (findings 1.37 "What the loss
is"): the trained terms make every state away from the native cheaper, about half through the two scalars the DSE
target moves. Fix the cause in the training, never by a temperature or by freezing terms (Phase 33 item 9).
- **Resume here (the MacBook Pro's handoff 16:50 11-02; basin arm read 03:05 11-03 by the Mac Studio).** The next
  steps, in order; times, ids and paths in remote_jobs.md §1 line 2 and its "Resume here" step 4:
  1. [x] Epoch 1 (ended 16:47 11-02), read 17:40 by item 6: `z32_01` level with `z32_00`, still under released
     ff2.1, and the unfolded chain compacting further (item 6). Epoch 2's first link ran on midway2-[0316-0327],
     whose busy cores sit at 1.2 GHz; at the user's word (18:10) they are excluded and the link was moved after step
     39 (remote_jobs.md §1 line 2); at 31-43 min a step since, step 57 about 05:30 and step 76 about 17:00 11-03.
  2. [x] The basin arm (`ff32_basin`, step 19 at 00:48 11-03; `w32_00` and its readouts by 02:56), read 03:05 by item
     10's rule: (a) and (b) both met (item 10, findings 1.37 "The fix"). Reported to the user, who decides.
  3. [ ] Adopted by the user 11-03 ("Ok. Proceed", to the recommendation of 03:10): **ff3.2 is `ff32_basin` trained
     on** from step 19 to 76 under the restraint, one epoch a link (item 11; 57 steps, 30-41 h at the present 31-43
     min a step). `ff32_dse0` trains on to 76 (about 21:05 11-03) as the comparison at the same length and the
     fallback; item 7 applies to both.
  4. The chosen force field is judged by item 10 (c) on mdCATH, Peng and glpG's TM4 against released ff2.1 (about 3
     days of jobs).
- **Step 1, the causal test.** Two arms built exactly as `ff32_nativefix` (Phase 33 build.sh: its trainer copy, start,
  minibatch order, engine), each changing one thing, one epoch (19 steps), against its epoch 0 `n32_00` (0.449):
  `ff32_dse0` with the DSE target off (dse_weight 0), and `ff32_sarwsi` with the SARW replica as the SI defines it
  (backbone burial scaled with the other terms, A193's fix). Each judged by the 44-domain panel at its epoch end and by
  `peng_full.py`'s unfolded-state shift (n32_00 -11.9 E_up, released ff3.1 +1.2). Read: an arm that keeps ff2.1's
  folding (paired interval against released ff2.1 including 0) and has no unfolded shift names the cause.
- **Step 2, the fix**, from step 1's answer, decided with the user where it departs from the FF2 workflow; then ff3.2
  trains every term (depths included) under it.
1. [x] Built 16:52-16:56 10-31 (`/project/trsosnic/yinhan/checks/ff32_fix_20261031/`: `make_trainers.py`, `build.sh`,
   `build.log`, `build_sarwsi.log`): each trainer differs from md5 `54383004` by its one change; each initial
   checkpoint equals `ff32_nativefix`'s but for run paths and round-off at most 7e-15 (`compare_init.py`). Static
   check (`sarw_check/`): on a 3g0m SARW frame the backbone burial term is 0 in `ff32_sarwsi`'s SARW config and
   -77 E_up in the old one.
2. [x] Submitted 16:57 10-31 (`ff32_dse0` 49692528, `ff32_sarwsi` 49692529); at 19 each `after_training.sbatch`
   submits its panel (`z32_00`, `s32_00`) and then `peng_full.sbatch` on it.
3. [x] Read 14:10 11-01 (`paired_npz.py`, `peng_full_<tag>.txt`; findings 1.37): DSE off (`z32_00`) folds 0.575,
   +0.127 [+0.091, +0.163] over `n32_00`, -0.040 [-0.076, -0.007] under released ff2.1, unfolded shift +3.80 E_up;
   the SI's SARW (`s32_00`) 0.446, level with `n32_00`, shift -9.93. The DSE target carries about three quarters of
   the loss; the SARW's backbone burial none of it.
4. [x] Step 2 decided by the user 11-01 ("Proceed to continue work on ff3.2. Double check it is training all
   parameters, not holding anything fixed"): **ff3.2 is `ff32_dse0` continued**, every term trained, the DSE target
   off (a departure from FF2's dual target, the user's). The run directory keeps its name; tags `z32_EE`. The run
   that kept the DSE (`ff32_nativefix`, `n32_EE`) is stopped and stays the comparison.
5. [x] Parameter check (`checks/ff32_fix_20261031/param_moves.py`, `ckpt_rates.py`, outputs `params_check.txt`):
   every group the engine gives a gradient for trains and moved in epoch 0: the side-chain pair, coverage and
   hydrophobe tables (`rot`, 31,420 coefficients, rate 0.0125), environment centre, scale, sharpness and weights,
   the backbone burial scale, H-bond entries 0-3, all 14 sheet values, and 1,517 Ramachandran depth offsets (pooled
   mode; 2,955 of 5,040 basin offsets moved after round 1). Held because the engine returns no derivative, as in
   FF2: the backbone burial centre, sharpness and H-bond weight (commented out in `BackboneSigmoidCoupling`), the
   environment coverage geometry (`param_deriv` "not implemented"), H-bond entries 4-11, the hydrophobe and rotamer
   bead positions. Not parameters of the model's trained set: rotamer probabilities, the map shapes inside each basin,
   springs, backbone sterics. The basin offsets without 20 native sites (in the map or its residue) stay at NDRD.
6. [ ] Training on from step 19 since 14:43 11-01, one epoch a link, to step 76 (the end of training above; user
   11-02, which replaced the convergence gate and its extension to 114). At each epoch end the run's
   `after_training.sbatch` (md5 `11bd82e9` since 12:33 11-02; the gated version `.bak_pre_budget_20261102`, older
   `.bak_pre_epochs_20261101`) submits the panel `z32_EE` (dt 0.015) and `peng_full.sbatch` on it, writes
   `rg_check_ff32_dse0.txt` (`rg_check.py`: free-replica Rg against `ff31_nativefix`, which ran ff2.1's files on the
   same proteins in the same order; epoch 0 at T 1.1 -2.2%, with the DSE +3.9%), then trains one more epoch; at step
   76 it submits `z32_03` and stops. Its run under stubs gave both branches (step 38 trains on to 57, step 76 stops).
   It is the only submitter of this run's panels (`submit_new.sh` does not list it, so a pass cannot take the panel
   without its shift). Read each epoch: folding against released ff2.1, the unfolded shift, the Rg ratio (unfolded
   chains must not keep compacting), glycine's depths (`gly_depths.py` on the round file).
   **Epoch 1, read 17:40 11-02:** `z32_01` folds 0.578, level with `z32_00` (+0.002 [-0.033, +0.039]) and under
   released ff2.1 (-0.038 [-0.072, -0.005], p 0.038); unfolded shift +5.61 E_up (epoch 0 +3.80); glycine's
   alpha_L - alpha_R -0.791 (round 1 -0.877, released ff3.1 -0.781). The Rg check fails its condition: at T 1.1 the
   free replicas are 0.957 [0.907, 0.995] of epoch 0's Rg on the same proteins (smaller in 77%), 0.939 of
   `ff31_nativefix`'s (epoch 0 0.978); T 0.8 level (1.004). Reported to the user; the run trains on.
   **Epoch 2, read 17:50 11-03:** `z32_02` folds 0.599, level with released ff2.1 (-0.016 [-0.059, +0.026], p 0.33)
   and with `z32_00` (+0.024 [-0.016, +0.065]), under `w32_00` at p 0.088 (-0.031 [-0.069, +0.007]); unfolded shift
   +6.38 E_up; Rg at T 1.1 0.923 of `ff31_nativefix`'s (epoch 1 0.939); round 3's glycine alpha_L - alpha_R -0.758.
7. [ ] At step 76: `paired_npz.py` of `z32_00` to `z32_02` against `z32_03`, and of `w32_00` to `w32_02` against
   `w32_03` for ff3.2 since 11-03 (item 11); step 76 unless one is better at p < 0.05. Then the chosen epoch against
   released ff2.1: level, the full validation (mdCATH, Peng, glpG); below, ff3.2 is not deployed (Phase 33's rule).
   **Epoch 0, read 12:45 11-02** (user: "check ff3.2 basin depth difference between GLY alpha L and R, and whether
   it keeps protein folded"; `gly_depths.py` and `gly_LR_runs.py` on the Mac, which reproduce every earlier row). The
   pooled glycine map's alpha_L - alpha_R moved from the start's -1.064 (the merge) to -0.877 in round 1, next to
   ff3.0 (-0.836); released ff3.1 is -0.781 and the run with the DSE -0.804 after the same epoch and -0.675 at step
   95; -ln(P_aL / P_aR) -0.825 to -0.640 (ff3.0 -0.598). Shared glycine offsets aR +0.026 to -0.062, aL +0.422 to
   +0.515. The 44-domain panel (`panel.py select`, 37 domains with 100 folded frames in every tag): `z32_00` folds
   0.575 (released ff2.1 0.615, -0.040 [-0.076, -0.007]; with the DSE 0.449), and its native-basin retention
   against all-atom is level with released ff2.1 in every class: helical glycines -0.072 +- 0.051 (ff2.1 -0.091),
   left-handed glycines -0.016 +- 0.027 (+0.029), helix -0.019, beta -0.017. In training (`check_step.py`, free
   against restrained), helical glycines in alpha_R 0.836 over epoch 0 and 0.863 over epoch 1's first 15 steps, on
   round 1's map; left-handed glycines in alpha_L 0.903 and 0.900; free CA-RMSD of matched minibatches unchanged
   (2.75 and 2.75 A, 2.14 and 2.30 A).
- **Step 3, the remaining loss** (user 11-02: "find the source of the remaining loss and try to resolve it"): `z32_00`
  folds -0.040 [-0.076, -0.007] under released ff2.1 with the DSE off, while its unfolded shift is +3.80 E_up (unfolded
  states raised against native), so the remaining loss is not the DSE's global one. Diagnosed as the DSE's share was;
  the fix is decided with the user where it departs from the FF2 workflow, and never by freezing terms or a temperature.
  Scripts, logs and outputs `/project/trsosnic/yinhan/checks/ff32_rest_20261102/` (`submitted.log`).
8. [x] Where and through which terms, read 13:25 11-02 (findings 1.37 "The remaining loss"): tertiary, through a
   directed change of the side-chain coverage and burial tables that favours the crystal over the thermal native
   and, as a side effect, compact non-native states that no replica of the target presents. `diagnose.sbatch`
   (`fail_mode.py`, `decomp.py`, `decomp2.py`), `decomp3.py` (direction or noise for the hydrophobe coverage and
   the burial; new), `crystal_view.py`.
9. [x] Causal, read 14:20 11-02 (`submit_resets.sh`; `resets_z32_00.txt`; findings 1.37): the side-chain file
   (+0.054 over `z32_00`) and the burial (+0.041) each bring it level with released ff2.1, the backbone burial's reset
   costs -0.096, the H-bond, sheet and library resets change nothing resolved: the signs item 8 predicted.
10. [ ] **The fix: the native-basin restraint** (user 11-02, chosen over persistent free replicas and no change). The
   native-restrained replica is held in the native basin as the panel defines it, not at the crystal: a one-sided
   wall (the engine's pair `WallSpring`, `advanced_config` `pair_wall`) at 1.2 d0 on every native CA contact
   (|i-j| >= 4, d0 < 8 A; `panel.py` `native_contacts`, `fraction_native`), zero inside and the old restraint's
   1/3^2 outside (both are 0.5 k x^2), replacing the random backbone elastic network at 1/3^2. The 20 deg phi/psi
   springs stay (a folded residue's spread; they keep the glycine target and the chirality the distances cannot).
   Inside the basin the replica samples the free Hamiltonian, so the NSE becomes native basin against free
   ensemble, the gradient of log P(folded). Departs from FF2's restraint.
   - [x] Trainer `ConDiv_basin.py` (md5 `0213050c`) = `ConDiv_dse0.py` (`a86a9062`) with that one change
     (`make_basin.py`, asserted replacements; the wall written with `upside_nodes`' `DistanceCoord` and
     `WallSpringPotential`).
   - [x] Smoke test, 13:52 11-02 (`smoke_basin.py`, training protein 3g0m, 138 residues, 263 native contacts): the
     configs differ only by the restraint nodes; the wall is 0 at the native and equals the analytic energy on frames
     to 4e-5; at T0 over 3000 tu (second half) the old restraint holds RMSD 0.92 A (0.79-1.05), Q 0.983, the wall
     1.33 A (1.10-1.56), Q 0.961 (min 0.909): out of the pin, inside the basin (the free T0 replica sits near 2 A).
   - [x] Run `ff32_basin` (tag `w32_00`) built 13:53 11-02 by `build_basin.sh` (initial checkpoint equal to
     `ff32_dse0`'s but for paths, largest float difference 8.6e-15; minibatches equal; round-0 library `5b66c78a`);
     one epoch (19 steps), first link 49746562; at 19 its `after_training.sbatch` submits panel `w32_00`,
     `peng_full` and the Rg check.
   - [x] Read against `z32_00` 03:05 11-03, by the rule below (findings 1.37 "The fix"): (a) met, the restrained
     replica at 1.23-1.53 A (old 0.85-0.91, free 2.1-3.0), the crystal's advantage -1.76 E_up and the loose frames'
     -0.40 on the 32 domains `crystal_view.py` and `decomp2.py` keep (`z32_00` on them -3.69 and -1.13), 3g0m's 3-7
     A dip gone; (b) met, folded 0.630 against 0.575 (+0.055 [+0.022, +0.091], p 0.004; level with released ff2.1,
     +0.015), mean TM 0.684 against 0.679 (+0.006 [-0.002, +0.013]). Unfolded shift +6.99 E_up (`z32_00` +3.80); Rg
     at T 1.1 0.943 of `ff31_nativefix`'s (`z32_00` 0.978, `z32_01` 0.939). The user decides.
   - **Decision rule, fixed 14:25 11-02 before any result of the arm** (user 11-02: "double check we are not forcing
     ff3.2 to produce the result we want. all edits should make sense, not just to twist parameter to generate
     results we want"). (a) Mechanism: the arm's change must do what the reason for it says, independent of folding:
     the restrained replica leaves the crystal pin and stays in the basin, the crystal's advantage over native-like
     frames (`crystal_view.py`; `z32_00` -3.79 E_up) and the loose frames' (`decomp2.py`; -1.08) both shrink. (b)
     Folding on the 44 not lower than `z32_00` in folded fraction and in mean TM. Only (a) and (b) together carry the
     arm on, as the user decides. No variant of the wall (its 1.2, its 8 A, its stiffness) is tried on any outcome:
     those are the panel's own definitions and the old restraint's stiffness, set before the arm, and a failure is
     recorded, not tuned. (c) Whatever ff3.2 becomes is judged on mdCATH TM, Peng's TM and glpG's TM4 against released
     ff2.1: proteins and metrics never used to choose. The 44-domain panel has chosen the DSE's removal, found this
     loss, and will choose this arm and the epoch, so its numbers for ff3.2 are optimistic and are not evidence of
     quality by themselves.
11. [ ] **ff3.2 under the restraint** (user 11-03; Resume here step 3): `ff32_basin` from its step-19 checkpoint to
    76, one epoch a link, nothing else changed (driver `0213050c`, the same minibatch order and solver). Its
    `after_training.sbatch` becomes `ff32_dse0`'s per-epoch form with tags `w32_EE` (the one-epoch version kept as
    `.bak_pre_epochs_20261103`), and adds `mech.sbatch` (`decomp2.py`, `crystal_view.py` on the epoch's panel,
    afterok it). Checked by `--test-only` and a stub run of both branches; no test job. Read each epoch as item 6
    (folding against released ff2.1 and `w32_00`, the unfolded shift, Rg, glycine's depths) and the crystal and
    loose gaps, which show whether the hot chain's compaction (Rg 0.943 at epoch 0) goes into the compact
    non-native states the restraint removed. Training keeps no frames (each step's divergence file holds the
    replicas' mean Rg and RMSD only), so the hot replicas' native contacts cannot be read from it. If the gaps grow
    back or folding falls, that is recorded and reported; the wall is not changed.
    **Step 31, read 17:45 11-03:** 30 min a step, 24 of 24 proteins, KE/1.5kT at most 1.015. The H-bond margin has
    sat at +0.098 to +0.106 since step 19, under the +0.10 line at steps 24-26 and 31 (`ff32_dse0` +0.131 to +0.159
    over epoch 3); the user was notified and the run trains on.
    **Epochs 0-2 read 15:30 11-04** (MacBook Pro; user: "check ff3.2 for (1) basin depth difference between alpha L
    and R in GLY, (2) whether it holds protein folded, as this failed in last version"). Step 70 at 15:08, 30 min a
    step, 76 about 18:10. (1) Pooled glycine alpha_L - alpha_R (`gly_depths.py`, dse0 round 1 reproducing -0.877):
    rounds 0-3 -1.064 / -0.915 / -0.829 / -0.774 (per map -ln(P_aL/P_aR) -0.825 / -0.677 / -0.591 / -0.537), round k
    the library of epoch k, so `w32_02` runs round 3; released ff3.1 -0.781, ff3.0 -0.836, ff2.1 -1.460, the previous
    ff3.2 -0.675. Shared glycine offsets after round 3 alpha_R -0.095, alpha_L +0.580 (ff3.0's pair -0.107, +0.517).
    Still moving, about 0.06 a round. (2) Folding: the panel folds `w32_00` / `w32_01` / `w32_02` 0.630 / 0.633 / 0.674
    against released ff2.1's 0.615 (+0.015 [-0.015, +0.045], +0.018 [-0.016, +0.051], +0.059 [+0.015, +0.103] p
    0.023; mean Q +0.014 p 0.029 at epoch 2), where the previous ff3.2 folded 0.447 (-0.169); unfolded-state shift
    +6.99 / +6.35 / +7.94 E_up, 0 of 16 negative (previous -11.94, 16 of 16); states beyond 15 A +19.1 / +23.0 / +28.3
    E_up above native (`crystal_view`). Against that, two trends: the loose-minus-native-like gap against released
    ff2.1 (`decomp2`) -0.40 / -0.93 / -1.20 E_up over 31-32 domains, through hydrophobe H-bond coverage and rotamer
    (backbone environment coupling +0.35 the other way), and the hot chain's Rg at T 1.1 0.943 / 0.896 / 0.880 of
    `ff31_nativefix`'s (T 0.8 level, 0.996-0.997). Folding has not fallen; by item 11 the growing gap is reported, and
    `w32_03` (about 19:30) shows whether folding follows it.
    **Why, read 16:40 11-04** (findings 1.37 "Why the two diagnostics grow"): both are states the contrast never
    contains (free replicas restart at the native each step and the free phase is the three coldest): the loose gap
    is the 11-02 side-chain packing mechanism regrowing (directed, half uniform hydrophobe coverage), the compaction
    is backbone burial favouring collapsed unfolded chains (-1.95 of -2.23 E_up at `w32_02`), which the DSE target
    held the other way (`n32_04` +3.08). Fixes, each a departure from FF2's workflow for the user to choose and to be
    tested as a one-epoch arm from step 19 by a rule fixed before its data: a denatured-state term with a set point
    (the unfolded ensemble held at released ff2.1's size instead of pushed toward the SARW), or non-native states in
    the free phase (persistent chains across a protein's visits, or warmer replicas in the free ensemble); or no
    change, with `w32_03`'s read and the epoch choice deciding.
    **Chosen 11-04 (user: "proceed with your suggestion, but make sure the mistakes can be corrected later"): no
    change.** `w32_03` and the epoch choice are read by a detached job (`checks/ff32_epoch3_20261104/`, job 49816524 ->
    `read.sbatch` -> `summary.txt`) by item 7's rule written into `choose.py` before the data (dry-run on `w32_02`):
    step 76 unless an earlier epoch folds better at p < 0.05; the chosen epoch below released ff2.1 (95% interval
    under 0) is not deployed, otherwise its full validation follows. If `w32_03` folds below `w32_02`, the epoch choice
    takes `w32_02` and the fixes above are tested as arms. To keep every step reversible: ff3.2's and `ff32_dse0`'s
    epoch-end checkpoints, their round libraries and the trainer are archived read-only with md5s
    (`checks/ff32_checkpoints_20261104/`, README with the arm recipe); nothing is released into `parameters/` before
    the validation passes; `ff31_nativefix`, `ff311_glypair`, `p44_ff21_released` and every `w32_*` / `z32_*` panel stay.
    **What follows each verdict, decided 11-04** (user: "decide for me what needs to be run"):
    - Validation: item 10 (c) as `checks/ff31_nativefix_release_20261031/submit.sh` ran it for ff3.1: the mdCATH panel
      and its TM against `mdc_ff21_released`, Peng's 32 arms and their collector, glpG on Upside 3 on the CPU
      (preparation and one REMD block, TM4 DSSP), like-for-like with ff2.1's, ff3.0's and ff3.1's glpG runs. The
      candidate runs under its own name and replaces no released force field. Its ubiquitin arms' replicas are kept
      for H2 (`upside3.md` 8.2). Script `/project/trsosnic/yinhan/checks/ff32_validate_20261104/submit.sh` (README;
      it takes the epoch from `summary.txt`, refuses a BELOW verdict, stages `ff_3.2_<epoch>`; dry run passed 11-04).
    - Fix arms, if the chosen epoch is below released ff2.1 or `w32_03` folds below `w32_02`: first persistent free
      chains across a protein's visits. The contrast then contains the loose and compact non-native states both
      diagnostics come from, and the objective stays the free ensemble at T0. The set-point term would impose
      released ff2.1's unfolded size as a target, and warmer free replicas change the objective. Built as a one-epoch
      arm from step 19, its rule fixed before its data.
    **Verdict, 19:13 11-04 (`checks/ff32_epoch3_20261104/summary.txt`): `w32_03` chosen, level with released ff2.1;
    its validation runs.** Rule 1: no earlier epoch folds better at p < 0.05 (`w32_02` +0.029 [-0.002, +0.061] p
    0.073 over `w32_03`, so not below by the rule). Rule 2: `w32_03` 0.645 against released ff2.1's 0.615, +0.029
    [-0.008, +0.066] p 0.065, LEVEL. Beside, deciding nothing, epoch 3 continues the trend of epochs 0-2: free-replica
    Rg at T 1.1 0.854 of ff3.1's (0.943, 0.896, 0.880 before), loose-minus-native-like gap -1.717 (32 of 32
    negative), states beyond 15 A +32.8 above native, unfolded shift +8.71, glycine L - R -0.770 (round 3 -0.774
    reproduced). The validation (`checks/ff32_validate_20261104/submit.sh apply`, 19:26 11-04, by the watch) runs
    `ff_3.2_w32_03`, staged beside the released force fields, not released; jobs in `remote_jobs.md` line 2. No fix
    arm runs. Its mdCATH panel `mdc_w32_03` (dt 0.009, 356 runs, COMPLETED 01:37 11-05, read 01:55 with
    `paired_npz.py`): 89 domains fold 0.566 against released ff2.1's 0.488 (+0.078 [+0.049, +0.107] p 9.7e-07, higher
    on 64, lower on 20) and ff3.1's 0.515 (+0.051 [+0.023, +0.080] p 5.6e-05); mean Q +0.017 and +0.014. Its TM files
    (49823717, 02:22 11-05, `checks/ff32_validate_20261104/tm_mdcath_*`): mean TM 0.739 against released ff2.1's
    0.727 (+0.012 [+0.006, +0.018] p 1.1e-04, higher on 62 of 89) and ff3.1's 0.731 (+0.008 [-0.000, +0.016] p
    0.023, higher on 53); TM > 0.5 level with both (0.967 against 0.972 and 0.974).
    glpG on Upside 3, block 1 (49823754, read 16:45 11-06, `upside3_validation/glpg_ff32/glpg_ff32_block1.txt`): TM4's
    DSSP helix at T 0.70 is 0.977 with no residue below 0.8, against ff3.1's 0.741 and Upside 2's ff3.0 0.96; TM1's
    dihedral helix 0.985 (ff3.1 0.984). At T 0.79 TM4 0.918 (ff3.1 0.705) and TM1 0.948, its last quarter 0.870 (ff3.1
    0.991). TM4 holds.
    **Peng interim, 12:20 11-06** (`checks/ff32_interim_20261106/peng_interim.txt`, job 49882604; the scorer's own
    method on every frame each ff3.2 arm had written in finished chunks, against released ff2.1's first frames up to
    the same count; it reproduces both BBA native jsons to every digit; not the verdict, which is `peng_ff32.txt`):
    level over the 32 arms, mean dTM -0.004 [-0.017, +0.009] (p 0.31, 12 higher, 20 lower; native -0.005, de novo
    -0.003). The losses sit in BBA (-0.056 native, -0.032 de novo), the WW domain (-0.065, -0.046) and cspA de novo
    (-0.079); the gains in ubiquitin (+0.077, +0.075) and NuG2 de novo (+0.074). BBA's mechanism is findings 1.39:
    the backbone burial scale fell from -0.301 to -0.136 over `w32_00`-`03` with nothing in the contrast to hold it.
    **The validation was cleared 09:15 11-08 at the user's word ("you can clear the previous version of ff3.2's validation"; its successor `ff_3.2_p57_09` is under validation): the 8 unfinished de novo arms (0.45-0.90 of target) and the collector cancelled at 24 of 32 scored, so `peng_ff32.txt` is never written; deleted its Peng run directories (30 GB), its mdCATH runs `runs_mdcath/mdc_w32_03` (47 GB; all 356 TM series stay in `converge_20261020/tm_runs/mdc_w32_03`, which `ff_3.2_p57_09`'s TM job reads beside), glpG's `outputs/` (9.3 GB) and the two staged `ff_3.2_w32_03` copies; kept the 24 score jsons, the logs, the TM and glpG readouts, the 44-domain panel `runs/w32_03` and `ff3_selection/params/w32_03`.**
12. [ ] **ff3.2 with persistent free chains** (user 11-06: "fix the ff3.2, train it and re-do the validations"; rule
    fixed 12:45 11-06, before any run). Why: every free replica restarts at the native each visit and the contrast
    takes its second half (4000 of 8000 time units at T 0.80-0.85), so the free ensemble never holds the non-native
    states the trained terms make cheaper, and nothing in the objective pushes them back up (11-04 "Why the two
    diagnostics grow"). Three readings grew every epoch: the hot chain's compaction, the loose-minus-native-like
    gap, and the backbone burial scale's fall. In Peng's long runs BBA turns into one helix and the WW domain loses
    TM. The fix chosen 11-04 for this case, first of its list: persistent contrastive divergence (Tieleman 2008).
    The objective stays the free ensemble at T0; only its sampling changes.
    - The change (`checks/ff32_pcd_20261106/make_pcd.py`, asserted replacements on `ConDiv_basin.py` `0213050c` ->
      `ConDiv_pcd.py` `abb27c42`): each protein's 12 free replica slots start from their own final frames of the
      protein's previous visit, one epoch earlier at the same minibatch (the minibatches are fixed and walked in
      order), written to that step's directory as `<code>.free_final.npy`. Epoch 0 starts at the native, as before,
      and a missing or mis-shaped file raises. The restrained and SARW replicas start at the native, as before.
      Nothing else changes: the basin wall, DSE off, the minibatch order, the solver, 76 steps.
    - The run `ff32_pcd` (tags `p32_EE`), built by `build_pcd.sh` exactly as `ff32_basin` was, from the same
      initial checkpoint (compared by `compare_init.py`), trained 0-76 one epoch a link. Epoch 0 has no previous
      visit, so it repeats ff32_basin's protocol at new random seeds, and the persistence acts in epochs 1-3. Its
      `after_training.sbatch` is ff32_basin's with the names changed (panel, unfolded shift, gaps, Rg check, next
      link). About 38 h of training at 30 min a step.
    - Checks before any run, no test job: the driver differs from `0213050c` only by the edits; a static test on
      the login node (`static_test.py`: the previous-visit paths, frames written to a copy of a real config read
      back equal and the engine's energy finite on them); the initial checkpoint equal to ff32_basin's but for
      paths; the after-training script's stub run of both branches; `--test-only` of the first link.
    - Read each epoch as item 11 (folding on the 44 against released ff2.1 and against `w32_EE` at the same epoch,
      the unfolded shift, the gaps, glycine's depths) and the backbone burial scale. The Rg check and the free
      replica's RMSD now read persisted chains, so they are reported but no longer comparable with ff32_basin's.
      Decision rule, fixed now: (a) mechanism, the persisted chains reach non-native states: in epoch 1 the median
      over proteins of free replica 1's mean CA-RMSD (`divergence.pkl` `rmsd`) above epoch 0's; without it the
      change did nothing and is reported as such. (b) Folding on the 44 at step 76 not below `w32_03` (paired 95%
      interval not wholly under 0). The epoch is chosen by item 7's rule (step 76 unless an earlier epoch folds
      better at p < 0.05), and a chosen epoch below released ff2.1 is not deployed. (c) The chosen epoch runs item
      11's full validation (mdCATH panel and TM, Peng's 32 arms and collector, glpG on Upside 3), against released
      ff2.1, with `w32_03` beside it. No variant of the change is tried on any outcome. The backbone burial scale
      has no target value; it is read, never set.
    - **Revised 13:25 11-06, before any of its data was read: 57 proteins a step, 80 steps** (Jumper's suggestion, more
      proteins in each round; the user chose it from the measurement, findings 1.40: ff32_basin's gradient noise scale
      is 127-2,221 proteins by group in epoch 0 and beyond the 456 after, so a step of 24 is 1-16% signal). The run
      at 24 (`ff32_pcd`, 49883975) was stopped after 1 step and is not read. `ff32_pcd57` (tags `p57_EE`):
      `ConDiv_pcd.py` with `minibatch_size` 57 (`make_pcd57.py` -> `ConDiv_pcd57.py`), 8 steps an epoch, 80 steps =
      10 epochs, Adam and every other setting unchanged; the depth offsets move once an epoch, so 10 rounds. Its
      minibatches are ff32_basin's shuffle of the same 456 proteins re-sliced into 8 (`match_order.py`). Each link
      runs 16 steps (`train_chain57.sbatch`: 57 tasks of 14 cores, 798 CPUs), and its `after_training.sbatch` reads
      epochs 1, 3, 5, 7 and 9 (steps 16-80). The persistent chains get 9 revisits. About 2.5 times the 76-step run's
      CPU (4,560 protein visits against 1,824). The rule above stands with these numbers: (a) at epoch 1 against
      epoch 0; (b) folding at step 80 not below `w32_03`; the epoch chosen by item 7's rule among the five read.
    - **Epoch 1, read 23:05 11-06** (step 16; panel `p57_01`; `checks/ff32_pcd_20261106/mech_a.py` -> `mech_a_p57_01.txt`).
      (a) The mechanism passes: free replica 1's mean CA-RMSD, median over the 456 proteins, 2.414 A in epoch 0 and
      2.736 A in epoch 1 (higher on 348 of 456; the restrained replica 1.323 and 1.315 A). Folding on the 44
      (`paired_npz.py`, dt 0.015) 0.684: against released ff2.1's `ff21_released` 0.615, +0.069 [+0.034, +0.104] p
      3.5e-04 (32 higher, 11 lower); against `w32_01`, the same epoch, +0.051 [+0.021, +0.083] p 9.8e-05; against
      `w32_03` +0.040 [+0.009, +0.069] p 0.015. Unfolded shift +10.56 E_up, 0 of 16 negative (`w32_01` +6.35); 3g0m's
      states beyond 15 A +29.2 E_up above native (`w32_01` +23.0). Loose-minus-native-like gap against released
      ff2.1 -0.451 [-0.620, -0.285] over 27 domains (`w32_01` -0.925 over 31), through the same blocks (hydrophobe
      H-bond coverage -0.259, rotamer -0.108; backbone environment coupling +0.279 the other way). Glycine L - R
      (`gly_depths.py`) round 1 -0.896, round 2 -0.779 (ff32_basin -0.915, -0.829; released ff3.1 -0.781). Against
      these, the backbone burial scale (`epoch_drift.py`, `checks/ff32_epochs_20261106/drift_ff32_pcd57.txt`) fell to
      -0.174 at step 8 and -0.138 at step 16, the value ff32_basin reached only at step 76 (-0.136; BBA's mechanism,
      findings 1.39), and its displacement keeps its direction (cosine +1.00 between epochs). Beside, not comparable
      with ff32_basin's: free-replica Rg at T 1.1 0.985 of ff3.1's [0.970, 1.013]. Training continues; rule (b) is
      read at step 80.
    - **Epoch 3, read 08:00 11-07** (step 32; panel `p57_03`). Folding on the 44 0.687: against released ff2.1's 0.615
      +0.072 [+0.026, +0.117] p 0.0018 (31 higher, 12 lower); against `w32_03`, the same epoch, 0.645, +0.042 [+0.001,
      +0.086] p 0.061; against `p57_01` +0.003 [-0.037, +0.042] p 0.93. Unfolded shift +13.94 E_up, 0 of 16 negative
      (`w32_03` +8.71); 3g0m's states beyond 15 A +43.8 E_up above native (`w32_03` +32.8). Loose-minus-native-like gap
      against released ff2.1 -1.150 [-1.535, -0.794] over 28 domains (`w32_03` -1.717 over 32), through the same blocks
      (hydrophobe H-bond coverage -0.566, rotamer -0.344, H-bond coverage -0.230, H-bond energy -0.213, side-chain
      environment coupling -0.165; backbone environment coupling +0.417 the other way). Glycine L - R round 3 -0.765,
      round 4 -0.770 (ff32_basin -0.774, -0.770; released ff3.1 -0.781). The backbone burial scale keeps falling:
      -0.078 at step 24 and -0.053 at step 32, a sixth of ff2.1's -0.301 and well under ff32_basin's -0.136 at step 76,
      its displacement in one direction (cosine +1.00 between epochs), and in epoch 3 the successive steps' contrasts
      agree (cosine +0.75, against -0.43 to -0.50 in epochs 0-2). On the 44 the co-trained terms make up for it, as in
      ff32_basin; in BBA it is the term the native needs (findings 1.39), which only item (c)'s Peng arms read. Beside:
      free-replica Rg at T 1.1 0.935 of ff3.1's [0.909, 0.951]. Nothing is changed by the rule; training continues.
    - **Epoch 5, read 16:00 11-07** (step 48; panel `p57_05`). Folding on the 44 0.715: against released ff2.1's 0.615
      +0.099 [+0.044, +0.153] p 1.6e-04 (33 higher, 9 lower); against `w32_03` +0.070 [+0.028, +0.113] p 0.003; against
      `p57_03` +0.028 [-0.010, +0.069] p 0.33. Unfolded shift +14.58 E_up, 0 of 16 negative; 3g0m's states beyond 15 A
      +46.4 E_up above native. Gap against released ff2.1 -1.313 [-1.716, -0.858] over 29 domains, the same blocks
      (hydrophobe H-bond coverage -0.594, rotamer -0.368, H-bond coverage -0.245, H-bond energy -0.204, side-chain
      environment coupling -0.202; backbone environment coupling +0.459). Glycine L - R round 5 -0.804, round 6 -0.828,
      moving back past released ff3.1's -0.781. The backbone burial scale -0.050 at step 40 and -0.035 at step 48, one
      direction (cosine +1.00), the successive steps' contrasts alternating again (-0.25, -0.50). Beside: free-replica Rg
      at T 1.1 against its own epoch 0 0.941 [0.894, 0.997] (ff31_nativefix has no epoch past 3).
    - **Epoch 7, read 00:00 11-08** (step 64; panel `p57_07`). Folding on the 44 0.701: against released ff2.1's 0.615
      +0.086 [+0.039, +0.131] p 2e-04 (33 higher, 10 lower); against `w32_03` +0.056 [+0.018, +0.095] p 0.002; against
      `p57_05` -0.014 [-0.041, +0.012] p 0.5. Unfolded shift +13.48 E_up, 0 of 16 negative; 3g0m's states beyond 15 A
      +45.1 E_up above native. Gap against released ff2.1 -1.660 [-2.096, -1.179] over 27 domains, the same blocks
      (hydrophobe H-bond coverage -0.745, rotamer -0.521, H-bond coverage -0.363, H-bond energy -0.238, side-chain
      environment coupling -0.233; backbone environment coupling +0.534). Glycine L - R round 7 -0.816, round 8 -0.837.
      The backbone burial scale -0.050 at step 56 and -0.038 at step 64: its fall stopped in epoch 6, and successive
      epochs' displacements now reverse (cosine -1.00 in epochs 6 and 7). Beside: free-replica Rg at T 1.1 against its
      own epoch 0 0.933 (epoch 6) and 0.939 [0.885, 1.000] (epoch 7); H-bond margin +0.146 at step 65.
    - **The watch's per-step flags, first read 22:10 11-07** (user: "check if ff3.2 pass all the flags we set
      before"; remote_jobs.md "The watch" step 3, not run on this run before). `check_step.py` at each epoch end and
      step 62: 57 of 57 proteins and 57 `free_final.npy` in every step, nothing non-finite, KE/1.5kT 0.996-1.015. The
      H-bond margin E_other - E_alpha (start +0.192) +0.104 at step 8, +0.062 at 16, +0.060 at 24, +0.076 at 32,
      +0.095 at 40, +0.108 at 48, +0.128 at 56, +0.139 at 62: **under the +0.10 line from epoch 1 to epoch 4**
      (ff32_basin's lowest +0.098), above it since; the user was not notified until now. The backbone burial scale
      -0.035 at step 48, -0.050 at 56, -0.044 at 62: its fall stopped in epoch 6. Sheet mean 0.161 -> 0.006. The steric
      check (`checks/ff31_steric/steric_check.py`, `ff32_pcd57_epoch_07_minibatch_06.txt`): no coil map or training
      residue above 2x NDRD, side-chain clash mean 1.002 of the start; **STERIC FLAG**, free non-glycine beta' + pPII'
      0.0043 against steps 0-18's maximum 0.0042 (epoch means 0.0031 in epoch 0, 0.0035-0.0037 in epochs 3-7;
      restrained 0.0038-0.0039 throughout). The check's steps 0-18 are ff3.1's NDRD epoch; here only steps 0-7 ran on
      NDRD. By the rule the run trains on. Free glycine populations (helical in alpha_R 0.831 in epoch 0, 0.735 in epoch
      6; left in alpha_L 0.900, 0.801) read persisted chains and are not comparable with ff32_basin's.
    - **Step 80's build, written 05:50 11-08 before its data** (`checks/ff32_p57_validate_20261108/`, README there):
      `ff32_epoch3_20261104`'s choice and `ff32_validate_20261104`'s validation, changed only in names, the source
      check (`ff32_pcd57`), `mdc_w32_03` in place of `mdc_ff31nf` as the TM panel's beside reference, and glpG's
      directory (`glpg_ff32_<epoch>`). `read.sh` runs the paired comparisons and `choose.py` into `summary.txt`. Rule
      (b) named no consequence; written now: BELOW `w32_03` stops before any submission and the user decides. Dry run
      with `p57_07` standing in for `p57_09` (`dryrun_p57_07_as_09/`): `choose.py` reproduces epoch 7's +0.086 and
      +0.056 and chooses the full validation; `submit.sh plan` passes `--test-only` on the mdCATH panel, its TM job,
      the 32 Peng arms and the collector. Peng arms `b_ff_3.2_<epoch>_<prot>_<kind>`, collector `p57_collect`, score
      jobs `sc_ff32_p57_<arm>`, verdict `peng_p57.txt` against released ff2.1 alone; its beside against `w32_03`, written
      only with `w32_03`'s 32 scored, will not be (that validation was cleared at 24 of 32, user 11-08).
    - **Epoch 9, read 08:50 11-08** (step 80; panel `p57_09`). Folding on the 44 0.706: against released ff2.1's 0.615
      +0.091 [+0.041, +0.141] p 8.6e-4 (32 higher, 11 lower); against `w32_03` +0.062 [+0.027, +0.098] p 0.0018; against
      `p57_07` +0.005 [-0.026, +0.038] p 0.84. Unfolded shift +14.51 E_up, 0 of 16 negative; 3g0m's states beyond 15 A
      +49.4 E_up above native. Gap against released ff2.1 -2.085 [-2.538, -1.623] over 28 domains, the same blocks
      (hydrophobe H-bond coverage -0.775, rotamer -0.712, H-bond coverage -0.512, H-bond energy -0.267, side-chain
      environment coupling -0.208; backbone environment coupling +0.478), the fifth read epoch in a row to widen it.
      Glycine L - R round 9 -0.818, round 10 -0.837. The backbone burial scale -0.0108 at step 72 and -0.0176 at step
      80, a seventeenth of ff2.1's -0.301 (within steps -0.0006 to -0.0235); it fell again in epoch 8 (cosine +1.00)
      and reversed in epoch 9 (-1.00). Beside: free-replica Rg at T 1.1 against its own epoch 0 0.937 (epoch 8) and
      0.919 [0.867, 0.981] (epoch 9).
    - **The choice and the validation, 08:54-08:57 11-08** (`checks/ff32_p57_validate_20261108/summary.txt` by
      `read.sh`): rule (b) passes, `p57_09` above `w32_03`; rule 1 keeps step 80 (`p57_05` +0.009 p 0.74, the other
      epochs lower); rule 2, above released ff2.1, so item 11's full validation follows. `submit.sh plan` passed
      `--test-only` on 35 jobs, then `apply`: `ff_3.2_p57_09` staged in the shared deployment and the Upside 3 tree
      (md5-equal, not released); mdCATH panel `mdc_p57_09` 49955867 and its TM 49955868 (against `mdc_ff21_released`,
      `mdc_w32_03` beside); Peng's 32 arms 49955869-49956007 and collector 49956008 (`peng_p57.txt`); glpG on Upside 3
      prep 49956019 and REMD 49956024 (`upside3_validation/glpg_ff32_p57_09/`). Peng's BBA and WW arms read what the
      44 do not: the burial scale near zero and the widest gap of any epoch are the mechanism of findings 1.39.
    - **mdCATH TM, read 17:45 11-08** (item 10 (c); panel `mdc_p57_09` 49955867, dt 0.009, 356 runs, COMPLETED 16:17;
      TM 49955868 16:43, `checks/ff32_p57_validate_20261108/tm_mdcath_*`): mean TM 0.745 against released ff2.1's
      0.727 (+0.018 [+0.012, +0.025] p 2.9e-07, higher on 65 of 89), above it on each length and class subset (+0.016
      to +0.023, every interval above 0); TM > 0.5 level (0.978 against 0.972, +0.006 [-0.009, +0.024]). Beside,
      `w32_03`: +0.006 [+0.001, +0.012] p 0.037 (0.745 against 0.739, higher on 51), level on each subset; `w32_03`
      itself was +0.012 [+0.006, +0.018] over released ff2.1. On mdCATH, ff3.2 is above released ff2.1. Peng is
      still owed (6 of 32 scored 11-10, each below released ff2.1 by 0.007-0.043 mean TM; no reading before DONE).
    - **glpG's TM4, read 13:45 11-10** (REMD 49956024, one block, COMPLETED 00:26 11-10;
      `upside3_validation/glpg_ff32_p57_09/glpg_ff32_p57_09_block1.txt`): at T 0.70 TM4 135-151 DSSP alpha 0.773
      (halves 0.761 / 0.785), against `w32_03`'s 0.977, released ff3.1's 0.74 and ff3.0's 0.85. The loss is TM4's
      N-terminal turn, 135-136 at 0.00 and 137-138 at 0.27-0.50, unwound from the block's first frame and not
      spreading; 139-151 holds 0.952, TM1 0.993, KE/1.5kT 1.001 / 1.005, C-N 1.313 +- 0.120 A.
    - **Cancelled 13:48 11-13** (user: "cancel current ff3.1, 3.2 and 3.3 validations, since we know their training is flawed"): Peng at 29 of 32 COMPLETE and 26
      scored; the protein G, protein L and ubiquitin de novo arms and the collector cancelled, so `peng_p57.txt` is
      never written.
13. [ ] **Why the DSE target costs folding** (user 11-09, after item 12's burial reading: "Diagnose the DSE first";
    no training until it is answered; read-only, `/project/trsosnic/yinhan/checks/dse_diag_20261109/`). Without the
    DSE the native-against-free contrast alone takes the backbone solvation scale from -0.301 to -0.018 over
    `ff32_pcd57`'s 80 steps, under native restarts (epoch 0, -0.174) and persistent chains alike (findings 1.41);
    with it at the SI's lambda 0.3 every all-term run folds 0.15-0.24 under released ff2.1, about three quarters of
    it the DSE's (findings 1.37), and ff2.1's own step-0 gradient balances at lambda 0.10-0.15 (findings 1.17's
    split). The question: is this trainer's DSE the SI's, and is its unfolded ensemble the unfolded state?
    - Sources, setting by setting: the SI (eqs. S11-S13, Fig. S3, S7), Jumper's ConDiv for the FF1 details FF2
      kept, Kleinmann's `condiv2.py` (lambda 0 there, so its DSE path never ran) and this trainer: the SARW
      replica's temperature and terms, the NSE and DSE ensembles, the free replicas' starts, the window, any
      normalisation.
    - Data: the step-0 split under released ff2.1 (`checks/gradsplit_20261001/ndrd_txt/`, 24 proteins with an
      unfolded target, NSE and DSE apart), its loader first reproducing `analyze_split.py`'s and
      `threshold_report.py`'s sums. Per protein and group the balance weight lambda* = -NSE / DSE, and how unfolded
      the DSE frames are (Rg against the native's and the SARW's, H-bonds against the SARW's, the frame count).
    - Prediction, fixed before the data are read: if the unfolded set is partly folded chains, most of the DSE pull
      comes from the proteins whose unfolded frames are least open (smallest Rg_unf / Rg_SARW, most H-bonds), and
      lambda* rises toward 0.3 where they are fully open. If neither holds, that cause is rejected.
    - **Read 15:40 11-09** (findings 1.41). The DSE path is the SI's (signs, normalisation, the free Hamiltonian);
      the cutoff, the SARW's backbone term, the basin wall and the persistent chains are each ruled out. The
      prediction holds for H-bonds and fails for Rg: the DSE per residue follows the unfolded frames' residual
      H-bonds (bb_env scale +0.94, p 1.5e-11) and not their Rg (-0.11). Where they keep few (h 0.04-0.08), ff2.1
      balances at the SI's lambda or above (exploratory). Not located: whether those H-bonds are ff2.1's unfolded
      state, the native start's memory, or the colder of the two pooled replicas.
    - **`dse_visits`, the confirming run** (user 11-09: "run the test"). The step-0 split under released ff2.1
      (`parameters/ff_2.1`, NDRD map) on the same 24 proteins with `ff32_pcd57`'s protocol (its trainer imported:
      the basin wall and phi/psi springs, dt 0.009, the SARW at T 1.1), changed in two ways only: three
      consecutive 8000 tu visits per protein, the free replicas continuing from their own final frames with the
      force field fixed, and the DSE and h kept per bracketing replica as well as pooled. In
      `checks/dse_diag_20261109/`: `dse_visits_worker.py` (one protein), `dse_visits.sbatch` (24 tasks of 14 CPUs),
      `dse_visits_read.sbatch` afterany it, which writes the verdict to `dse_visits_read.txt`. Rule, fixed before it
      runs (`dse_visits_read.py`):
      (a) the native start's memory: h falls from visit 1 to visit 3 (the mean paired change over the proteins with
      a DSE at both has its 95% bootstrap interval under 0), and for each of the bb_env scale, E_alpha and E_beta
      the balance at visit 3 has its interval above visit 1's value and containing 0.3. The DSE then needs
      equilibrated unfolded chains: lambda 0.3 with item 12's persistent chains.
      (b) the pooled colder replica: at visit 1, for each of the three groups, the warmer replica's balance has its
      interval containing 0.3 while the pooled set's lies under 0.3. The DSE then takes the SI's one replica near Tm.
      (c) neither: the residual H-bonds are ff2.1's own unfolded state at these temperatures, the cause is not
      located, and the next step is the user's.
    - **Verdict (c), read 17:10 11-09** (`dse_visits_read.txt`; 50014859 and 50014860 COMPLETED, 72 of 72
      protein-visits; findings 1.41). h does not fall over the visits (-0.016 [-0.054, +0.021]); the colder bracketing
      replica holds most of the residual H-bonds (h 0.315 against 0.075), but the warmer alone still balances the bb_env
      scale under 0.3 (0.173 [0.042, 0.282]). Released ff2.1 balances the backbone term at lambda 0.12-0.24 under this
      trainer, so the DSE at 0.3 is the SI's objective acting on ff2.1's own unfolded ensemble, with no trainer defect
      found. The next step is the user's; no training is submitted on it.
14. [ ] **ff3.3: ff3.2 continued with the DSE raised gradually, 0.1 -> 0.2 -> 0.3** (Peng 11-09, relayed by the user;
    the user 11-09 chose the schedule, the start, the name ff3.3, and both submissions after the checks). Peng: ff2.1
    used 0.3, its training did not start from scratch, and it may have used a smaller lambda in the middle (findings
    1.41). At ff2.1 the DSE balances at 0.12-0.24 under this trainer (item 13), so a constant 0.3 from step 0 takes
    the whole pull in epoch 0 (the control fell from 0.615 to 0.390 folded). Files in
    `/project/trsosnic/yinhan/checks/ff33_ramp_20261109/` (README).
    - The run `ff33_ramp57` (tags `r33_EE`) resumes `ff32_pcd57`'s step-80 checkpoint (ff3.2, `ff_3.2_p57_09`): its
      parameters, Adam state, Ramachandran round 10 and minibatch order, with epoch 9's persisted free frames, so
      its epochs are 10-19 and its steps 80-160. The checkpoint is moved by rewriting its run paths only.
    - The change: `ConDiv_pcd57.py` (`c0277e8d`) -> `ConDiv_ramp57.py`, `dse_weight` set by the epoch the worker
      reads from its step directory (as `previous_visit` does): 0.1 in epochs 10-12, 0.2 in 13-15, 0.3 in 16-19, an
      error outside them; each divergence file records its weight. The 0.3 stage is 4 epochs, 1,824 protein visits,
      the SI's whole budget (76 steps of 24). Nothing else changes: basin wall, persistent chains, 57 a step, the
      solver. Reads at epochs 11, 13, 15, 17, 19 (lambda 0.1, 0.2, 0.2, 0.3, 0.3): the 44-domain panel, the unfolded
      shift, the gaps, and the hot replica's Rg against ff3.2's epoch 9 for the same protein (`rg_vs_start.py`).
    - No lambda-0 continuation runs beside it (the user chose the start), so a difference from `p57_09` is the DSE
      and 80 more steps together.
    - The DSE's own readout: the unfolded state's residual H-bonds h at Tm (`dse_visits_worker.py`'s protocol, one
      visit, item 13's 24 proteins) on a force field's files. First on `ff_3.2_p57_09`, read against released ff2.1's
      visit 1 by a rule fixed now: the paired mean difference over the 24 (95% bootstrap interval) above 0 means
      ff3.2's unfolded state keeps more residual H-bonds than ff2.1's; containing 0, no resolved difference; under
      0, fewer.
    - Rule for ff3.3 (fixed 11-09 before any data; its folding gate on the 44-domain panel and the epoch choice
      between 17 and 19 dropped by the user 11-10, after Peng's paper was found to use no folded fraction: "Then we do
      not care about it at all. This means ff3.3 is still on the way, run its validation after the training"). The
      validated checkpoint is the end of training, step 160 (`r33_19`, staged as `ff_3.3_r33_19`). (a) Mechanism: its
      h below `p57_09`'s (paired mean over the 24, 95% bootstrap interval under 0); the backbone burial scale is read
      each epoch, never set. (c) Item 12's full validation (mdCATH TM, Peng's 32 arms, glpG on Upside 3) and h,
      against released ff2.1 with `p57_09` beside; the user chooses between ff3.2 and ff3.3 on it. The 44-domain
      panels still run (`after_training.sbatch` submits them, and its panel job extracts the files) and decide
      nothing. No variant of the schedule is tried on any outcome.
    - [x] The validation, `/project/trsosnic/yinhan/checks/ff33_validate_20261110/` (README): ff3.2's `submit.sh`
      with the step-160 files, h added, and no gate; an hourly waiter submits it once the panel job has written
      `params/r33_19`. Built 23:20 11-10: `tm.sbatch` and `collect.sbatch` differ from ff3.2's only by paths, names and
      the ff3.2 reference; the h readout against ff3.2, run on ff3.2 against itself, reads +0.000 with its labels
      right; a dry run with `r33_15` standing in passed `--test-only` on all 38 jobs and created nothing. Waiter
      submitted 23:23 (remote_jobs.md). Read when each lands: mdCATH TM, h, glpG block 1, Peng at DONE.
      **h, read 15:30 11-11 (rule (a) met):** `unf_hb_ff_3.3_r33_19_vs_p57_09.txt`, ff3.3 keeps fewer residual
      H-bonds than ff3.2, paired mean -0.109 [-0.197, -0.028] (higher in 5 of 24; medians 0.101 against 0.163);
      against released ff2.1 (`../ff33_ramp_20261109/unf_hb_ff_3.3_r33_19.txt`) no resolved difference, +0.003
      [-0.032, +0.042] (higher in 8 of 24). The DSE brought ff3.2's unfolded state back to ff2.1's.
      **mdCATH TM, read 21:41 11-11** (`tm_mdcath_mdc_r33_19_vs_*.txt`, 89 domains): `r33_19` 0.721 against released
      ff2.1's 0.727, -0.006 [-0.013, +0.000] p 0.085 (49 lower / 40 higher), not wholly under 0, so the rule's mdCATH
      part holds; the 50-100 residue third -0.018 [-0.031, -0.006]. Against ff3.2 (`mdc_p57_09`, 0.745) -0.025 [-0.032,
      -0.018] p 1e-9, lower in every length and class subset. Owed: glpG block 1 (about 06:00 11-13), Peng at DONE.
      **Peng, first arm, 17:15 11-12**: BBA native 0.366 mean TM (released ff2.1 0.416, ff3.2 `p57_09` 0.388, `w32_03`
      0.360), median CA-RMSD 7.61 A (ff2.1 2.41): one arm of 32, the one every ff3.x loses, and the kind of protein
      the panel lacks (findings 1.43); no reading before DONE.
      Second arm, 20:47 11-12: BBL native 0.421 (ff2.1 0.457, ff3.1 0.432, `w32_03` 0.428, `p57_09` 0.450), TM > 0.5
      in 0.097 of frames (ff2.1 0.250), median RMSD 5.55 A (4.78).
      glpG block 1, 08:40 11-13: TM4 DSSP alpha 0.555 (ff3.2 0.773; findings 1.44). **Cancelled 13:48 11-13** (user:
      "cancel current ff3.1, 3.2 and 3.3 validations, since we know their training is flawed"): Peng at 6 of 32 scored; the 26 running arms and the collector
      cancelled, so `peng_r33.txt` is never written. The redo is item 25.
    - Checks before any run, no test job: the driver differs from `c0277e8d` only by the schedule; the moved
      checkpoint equal to `ff32_pcd57`'s step-80 one but for paths; the schedule's values on step directories; a
      stub run of `after_training.sbatch`'s two branches; `--test-only` of the first link and the h test. About 40 h
      at 798 CPUs a link, plus its panels.
    - [x] Built and checked 20:00 11-09 (`build_ramp.log`, `static_test.log`, `stub_after.log`): the driver (`dcc9896f`)
      differs from `c0277e8d` by the schedule alone; the moved checkpoint requests the source's globals, 1,836 path
      strings moved and nothing else changed, resuming at epoch 10, minibatch 0, round 10; the schedule refuses
      epochs 0, 9 and 20; the 456 persisted frames are byte-equal to ff3.2's; the stub takes every branch; both
      submissions passed `--test-only`.
    - [x] Submitted 20:03 11-09: the h test on `ff_3.2_p57_09` (50022814, readout 50022815) and ff3.3's first link
      (50022816, to step 96). Jobs: remote_jobs.md §1 line 2.
    - [x] `unf_hb_ff_3.2_p57_09.txt` (50022815, 20:34 11-09), by the rule above: ff3.2's unfolded state keeps more
      residual H-bonds than released ff2.1's, paired mean +0.112 [+0.038, +0.194], higher in 18 of 24 (per residue
      +0.090 [+0.027, +0.161]).
    - [ ] Read each epoch (11, 13, 15, 17, 19) as item 12's. Read 13:45 11-10 on the 44 domains (`paired_npz.py`):
      `r33_11` (lambda 0.1) folds 0.627, level with released ff2.1's 0.615 (+0.011 [-0.035, +0.057]); `r33_13`
      (0.2) 0.547, under released ff2.1 (-0.068 [-0.123, -0.018] p 0.009), `p57_09` (-0.159 [-0.217, -0.105]) and
      `r33_11` (-0.079 [-0.126, -0.035]). Unfolded shift `p57_09` +14.51, `r33_11` +4.73, `r33_13` -5.79 (16 of 16
      negative). Hot-replica Rg at T 1.1 against epoch 9: 1.07, 1.12, 1.12, 1.14 over epochs 10-13. Read 23:00
      11-10: `r33_15` (lambda 0.2, step 128) 0.608, level with released ff2.1 (-0.007 [-0.052, +0.035]), above
      `r33_13` (+0.061 [+0.022, +0.103] p 0.007), under `p57_09` (-0.098 [-0.140, -0.060]); shift -1.56 (14 of 16
      negative); Rg at T 1.1 1.155, 1.152 at epochs 14, 15. The backbone burial scale -0.255 at step 112, -0.235
      at 128 (so the recovery is not the scale's), -0.276 at 131 under lambda 0.3 (ff2.1 -0.301). The run goes on
      to 160; its 44-domain panels decide nothing since 11-10 (rule above).
15. [ ] **What else could cost ff3.3 its folding** (user 11-10: "Assume DSE is not the problem causing the folded
    ratio in ff3.2, try to find other cause"). ff3.3 differs from `p57_09` by the DSE schedule and the steps after
    80 together (item 14), so a cause other than the DSE has to lie in the continuation or in a block the DSE does
    not drive. Files in `/project/trsosnic/yinhan/checks/ff33_cause_20261110/` (README).
    - [x] The resume (`resume_eq.py`, read-only): ff33_ramp57's step-80 checkpoint equals ff32_pcd57's in every
      parameter, Adam moment and rate (64 of 64 fields, NaN-aware), Ramachandran state and minibatch order by
      protein; Adam's step count carries on (97 after step 96). No resume defect.
    - [x] The moves step by step (`step_walk.py`, every checkpoint of both runs): the backbone burial scale fell
      -0.276 to -0.018 over ff3.2's 80 steps and reversed at step 81, the first step with the DSE, to -0.255 at
      step 112 (cosine of the move, steps 48-80 against 80-112, -1.00; rms 0.017 against 0.238); `dhb` reversed as
      well (-1.00, 5x larger). The side-chain pair table kept ff3.2's direction at ff3.2's rate (+0.75; rms 0.108
      against 0.099), the H-bond energies nearly so (+0.68), the burial terms turned (enve +0.21, envc -0.41,
      1.6x larger).
    - [x] **Read 15:45 11-10 (`resets_r33_13.txt`): the backbone burial scale alone carries the loss.** `r33_13`
      (0.547) with `p57_09`'s `bb_env.dat` folds 0.682, +0.135 [+0.086, +0.189] p 1.7e-05, level with `p57_09`
      (-0.024 [-0.058, +0.007]); with its side-chain file +0.031 [-0.001, +0.067], sheet +0.022, rama +0.006,
      H-bond -0.007, burial -0.011, none resolved. `p57_09_bb33` (`p57_09` with `r33_13`'s scale -0.255) folds
      0.580, -0.126 [-0.167, -0.089], so the scale's move alone is enough. The unfolded shift's split
      (`shift_blocks_p57_09_r33_13.txt`) agrees: -20.29 E_up, of it the scale -14.36, burial -3.69, pair table
      -2.47. By the rule, the loss is the DSE's route and no other block carries a resolved part. The same scalar
      carries the control's: from ff2.1's -0.301 the DSE took it to -0.404 in epoch 0 (folds 0.390; its reset
      `c9_00_bb21` +0.081), the DSE-off runs weaken it (`z32` -0.161 to -0.134, `p57_09` -0.018), ff3.3 restrengthens
      it (-0.122, -0.255). Our trainer's DSE pushes the scale past ff2.1's own value, where Peng's 0.3 training left
      it: at ff2.1 the NSE pulls -47.68 and 0.3 DSE +104.65 on it (findings 1.17), so Peng's NSE pulled about twice
      ours there, or his DSE half. That balance on one scalar is the difference to find (item 16).
    - [x] **Re-read in TM-score and Ca-RMSD** (user 11-11: explain the defect "using only metrics we were using";
      the reading above is folded fraction alone). Job `reset_tm` (`checks/fold_vs_tm_20261110/reset_tm.sbatch`, after
      `tm_bc`), the same panels, rule fixed now before the data, in mean TM-score paired over the 44 (Ca-RMSD beside):
      a block carries the loss if putting it back (`r33_13_<block>57` against `r33_13`) raises mean TM with the 95%
      interval wholly above 0; the scale's move alone costs native stability if `p57_09_bb33` against `p57_09` is
      wholly under 0; the loss itself is `r33_13` against `p57_09`; ff2.0's edit is a cause if `ff20_released`
      against `ff21_released_tr` is wholly under 0. `r33_13_bb57` against `p57_09` reported beside.
      **Read 14:30 11-11 (`reset_tm.txt`): in TM the backbone burial scale is the one block that carries a resolved
      part of the loss.** The loss: `r33_13` against `p57_09` -0.024 [-0.037, -0.014] (36 of 44 lower; Ca-RMSD +0.25
      [+0.11, +0.43] A). Put back one at a time: the scale +0.014 [+0.005, +0.023] (Ca-RMSD -0.13 [-0.25, -0.04] A);
      H-bond -0.000 [-0.008, +0.007], burial -0.005 [-0.013, +0.003], pair table +0.008 [-0.000, +0.018], rama
      +0.002, sheet +0.004, none resolved. The scale's move alone costs native stability: `p57_09_bb33` against
      `p57_09` -0.017 [-0.026, -0.008] (Ca-RMSD +0.19 [+0.07, +0.33] A). ff2.0's edit is not a cause:
      `ff20_released` against `ff21_released_tr` -0.004 [-0.009, +0.001]. Beside: `r33_13_bb57` against `p57_09`
      -0.011 [-0.020, -0.003], so the scale is about 60% of ff3.3's TM loss and the rest is spread over blocks
      none of which resolves alone (the pair table nearest), as the folded-fraction read found but less wholly.
    - Which block carries the loss: `r33_13` with one file put back to `p57_09`'s, as `resets_c9_00.txt`
      (44-domain panel, dt 0.015, `paired_npz.py`), arms `r33_13_{bb,hb,env,rot,rama,sheet}57`, and beside them
      `p57_09_bb33` (`p57_09` with `r33_13`'s `bb_env.dat`). Rule fixed before the data: a block carries the loss
      if putting it back raises `r33_13`'s folded fraction with the paired 95% interval above 0. If only
      `bb_env.dat` (the scale only the DSE moves) and `hbond.h5` do, the loss is the DSE's route and no other cause
      is found in the blocks; if `sidechain.h5`, `environment.h5`, `rama.dat` or `sheet` does, that block's move is
      the other cause to explain (the pair table's continues ff3.2's drift, the Ramachandran depths continue their
      rounds). `p57_09_bb33` reads whether the scale's move alone is enough to cost folding.
16. [ ] **Released ff2.1 is not a ConDiv output, so it need not be this objective's fixed point** (user 11-10: "since
    ff2.1 further trained also has this sharp drop, and we are sure DSE=0.3 in ff2.1, there has to be something else
    that cause this"). The argument holds only if ff2.1 is where a lambda 0.3 training stopped. Two records say it
    is not quite: FF2's ConDiv ran a fixed budget, short of convergence on purpose (findings 1.36-1.37, Peng SI p. 4,
    Jumper), and ff_2.0 -> ff_2.1 changed `environment.h5` alone, undocumented (findings near line 1109), including
    `coverage_param`, the burial geometry no trainer of ours moves. Files in `checks/ff33_cause_20261110/`.
    - [x] Does ConDiv undo the edit (`undo_edit.py`, read-only; `undo_edit.txt`)? The control's burial moves at
      cosine +0.39 to +0.46 with the edit's reversal over its four epochs (random about 0.05 in these 460
      values), 4-9% of the edit undone; the burial scale goes back in both the control (+0.30 to +0.42) and the
      DSE-off run `z32` (+0.35 to +0.69), whose weights go the other way (-0.34 to -0.43). So the trainer's own
      gradient at ff2.1 points partly back to ff2.0, DSE or not.
    - [x] **Read 15:15 11-10 (`ff20_panel.txt`): ff_2.0 folds level with ff2.1**, 0.610 against 0.615 (-0.005
      [-0.041, +0.031] p 0.9, 20 lower / 23 higher), mean Q 0.825 against 0.829; above the control's `c9_00`
      (+0.221) and `c9_03` (+0.180). By the rule the edit is not the cause, as the fixed-point test below found.
    - `ff20_released`: ff_2.0 (ff2.1 without the edit) on the 44-domain panel as `ff21_released` ran. Rule
      fixed now: if it folds under released ff2.1 (paired interval wholly under 0), ff2.1's folding owes part to an
      edit no ConDiv run made, and a ConDiv run continued from ff2.1 is expected to lose it whatever its lambda;
      the next test is then one epoch of the control from ff_2.0 (the user's decision). If it folds level with
      ff2.1, the edit is not the cause and the control from ff_2.0 is the test of the trainer itself.
    - [x] **Read 14:59 11-10 (`fixedpoint_read.txt`): ff2.0 feels the same push as ff2.1.** Gradient at ff2.0 /
      ff2.1 / ff2.1's stored step 0, mean over the 24 [t]: backbone burial scale +4.73 [+3.80] / +6.50 [+5.32] /
      +4.96 [+4.12]; E_alpha -2.21 [-2.65] / -3.13 [-4.61] / -2.27 [-3.21]; E_beta -1.15 [-2.88] / -1.21 [-2.32] /
      -1.16 [-2.42]; dhb -0.68 [-1.75] / -1.20 [-3.65] / -0.74 [-2.13]. Paired ff2.0 - ff2.1: scale -1.77 (p
      0.19), E_alpha +0.93 (p 0.22), E_beta +0.05 (p 0.91), dhb +0.52 (p 0.16), none resolved; ff2.1 measured
      twice differs by as much (+6.50 against +4.96). By the rule the edit is not what pushes ff2.1 off: ff_2.0,
      the force field ConDiv presumably produced, is not this trainer's fixed point either, pushed the same way
      on the backbone burial scale and the H-bond energies (at ff2.1 the scale's push is the DSE's: NSE -47.68
      against 0.3 DSE +104.65, findings 1.17). Left: this trainer's estimate differs from Peng's, or FF2 stopped
      short of its fixed point. Burial, side chain, sheet reported only (excess t^2 ff2.0 +0.76, +0.35, +0.52).
    - [x] **The replica-resolved visit, read 16:55 11-10: no sampling choice tested is the difference**
      (`replicas_read.txt`; array 50045068 48 of 48 COMPLETED, readout 50045069; user 11-10: "submit next run").
      Released ff2.1 at the control's step (`replica_worker.py`: its `main_worker` line for line, every replica's
      derivative kept apart, Peng's SARW without the backbone term as system 14) on its minibatches 0-1, 48 proteins,
      all with an unfolded target. Rule fixed before the data: the choice that reproduces Peng's trainer puts the
      scale's lambda* = -sum NSE / sum DSE at 0.3; if ours lies under 0.3 and a variant's interval contains 0.3, that
      choice is the difference. Ours balances the scale at +0.018 [-0.034, +0.071]: its NSE is -0.37 a protein against
      a DSE of +20.5, so at 0.3 the DSE is about 17 times the NSE. Every variant stays at +0.009 to +0.024 (the SI's
      coldest replica alone, either bracketing replica alone, Peng's SARW, the SI text's cutoff); E_alpha, E_beta and
      dhb balance between -0.16 and +0.06, E_other +0.18 to +0.31, none resolved from 0. One fix before the readout
      ran (`rep_read.py`, backup `.bak_nanprot_20261110`): a protein with no unfolded frames under a variant keeps its
      NSE with a DSE of 0, as the trainer does, rather than being dropped.
      - Exploratory, deciding nothing (`rep_explore.txt`): the NSE grows steeply with the free replica's
        temperature, -0.24 a protein at T 0.80, -2.1 at 0.82, -4.3 at 0.85, -7.2 at 0.87 (whose lambda* alone is
        0.35 [0.26, 0.48]). At T 0.80 the free chain leaves the native (Ca-RMSD median 2.63 A against the
        restrained 0.97 A), and its NSE cancels by sign (24 of 48 negative), the positive half being chains more
        compact than their native (1twu Rg 0.92 of native, +12.5; 2jps 0.93, +5.4). Item 13's 0.119 under
        `ff32_pcd57`'s protocol shares only 4 proteins with this set, too few to say whether the protocol or the
        proteins separate the two.
      - Left by the rule: the start and anneal schedule, the visit length, or FF2 stopped short of its fixed point.
        Struck: the restraint form, since Peng's copies build the same random-pair network at 1/3^2
        (`restraint_groups=['0-N']`, Jumper's 2017 `make_restraint_group`), save the same-residue pairs Python 3 let
        in (audit A25). Added, untested: (1) our worker, as Kleinmann's port, swaps the restrained native with the
        T 0.80 free replica (`swap_table2d(13, 1)` pairs 0-1). Peng's 2022 membrane copies leave the native out
        (`gen_swap_set(1, n)`, a helper the port defines unused), but his 2019 soluble trainer swaps it as ours does
        (`swap_table2d(1, n)`, `zonganw/for_Xiangda/upside_20191017.tar.gz`), so the candidate is weak. Exact
        Hamiltonian exchange changes no equilibrium ensemble; over one 8000 tu visit from the native it could hold
        the cold free replica nearer the native, the direction that shrinks the NSE. (2) The scale's rate, 0.05 x 0.5 = 0.025 a
        step (8% of -0.301), is the port's; Peng's is lost with his file. Adam moves a consistently pushed scalar
        about its rate a step whatever the balance, so with a much smaller rate FF2's 76 steps could have left the
        scale near its start under the same push.
    - [x] **The native-out-of-swaps visit, read 17:50 11-10 (`noswap_read.txt`): the native in the swaps is not the
      difference.** With system 0 out of the swaps (no partner in any of the 48; free 1-2 acceptance median 0.54) the
      scale balances at +0.070 [+0.012, +0.138], under 0.3. The swap does shrink the NSE as predicted (paired -0.89
      [-1.72, -0.03] a protein, nearly all of it in the T 0.80 replica, -0.24 to -1.16), a tenth of what a balance at
      0.3 needs. (User 11-10: "run the next test"; array 50045830, readout 50045831; files in `checks/ff33_cause_20261110/`:
      `replica_worker_noswap.py`, `replicas_noswap.sbatch`, `noswap_read.py`, `noswap_read.sbatch`). The
      replica-resolved visit repeated with one change: the restrained native (system 0) takes no part in the swaps,
      which run among the free replicas 1-12 alone, as Peng's 2022 `gen_swap_set(1, 13)` (1-2, 3-4, ..., 11-12 and
      2-3, ..., 10-11); the same 48 proteins, force field and worker otherwise, into `replicas/ff_2.1_noswap/`. Rule
      fixed now, before any data: if the scale's lambda* (ours: the NSE's 3-replica mix, the DSE's pooled replicas)
      has its 95% interval containing 0.3, the native in the swaps is the difference; if the interval lies wholly
      under 0.3, it is not, leaving the visit length and start, the scale's rate, or FF2 stopping short; wholly
      above 0.3, the swap moves the balance past Peng's value, a result the rule does not settle. Reported
      beside, deciding nothing: the paired change in the scale's NSE per protein (no-swap minus swap, bootstrap over
      proteins), the per-replica NSE of both runs, and each system's swap counts (system 0 must show none).
    - [ ] **The start of the unfolding target, found by code review 11-10** (findings 1.42; user: "without testing,
      by reviewing the training code, can you find the issue?"). Peng's worker (`condiv2.py` 612-636) starts the
      SARW and the hottest free replica from a random coil (`random_initial_config`; `initial_structure` is set only
      after they are written), ours every system from the native, undocumented. User 11-10: "confirm this. check on
      continuation training of ff2.1 to see if it fix the folded ratio sharp drop bug." Two runs, files in
      `checks/coilstart_20261110/` (README), each changing only the start: the hottest free replica and the SARW
      (and in the visit Peng's SARW, system 14) from a fresh `upside_config` random coil each step, every other
      system from the native, as Peng's worker.
      - [x] (a) The coil-start visit, read 18:12 11-10: **the start is not the difference** (`coil_read.txt`; array
        50046185, readout 50046187, `replicas/ff_2.1_coil/`). The replica-resolved visit so changed, the same 48
        proteins and ff2.1 files. Rule, fixed before the data: the scale's lambda* (ours, ours) with its 95% interval
        containing 0.3 means the start is the difference; wholly under 0.3, it is not. Systems 12-14 started at 1.57 x
        the native's Rg (above 1.2 x in 45 of 48), 0-11 at it. The scale balances at +0.053 [-0.001, +0.120], E_alpha
        +0.037, E_beta +0.035, as from the native start (+0.018, -0.008, +0.050); paired NSE -0.61 [-1.43, +0.19], DSE
        -2.07 [-8.01, +2.87], neither resolved.
      - [x] (b) `ff21_coilstart`: ff2.1 continued exactly as the control `ff21_ctrl_dt009` (its driver `8977d7f7`,
        files, minibatch order and initial Adam state, the checkpoint moved by run paths only), the start changed,
        for epoch 0, the 19 steps where the control fell from 0.615 to 0.390. Built 17:20 11-10 (static test passed);
        link 50046188 R from 18:11. Its epoch-0 checkpoint on the 44-domain panel (`cs_00`, dt 0.015, as `c9_00` and
        `ff21_released`), read by `paired_npz.py`; since 11-11 in mean TM-score instead (item 19: `tm_panel.py`
        against `ff21_released_tr` and `c9_00_tr`, those panels rerun on this engine with trajectories kept; the
        rule's intervals are TM's, Ca-RMSD beside). Rule, fixed before the data: against released ff2.1 the paired
        interval not wholly under 0, and against `c9_00` wholly above 0, means the start fixes the drop; above
        `c9_00` but wholly under ff2.1, it removes part; not above `c9_00`, it does not. `c9_00` ran on the engine
        before the angular-gradient fix, which left the fixed-engine reruns' epoch 0 as low as their sources'
        (findings 1.37), so a level-with-ff2.1 result decides, and a partial one would need the control rerun on this
        engine (the user's call). Beside: the backbone burial scale and E_alpha at step 19 (control -0.404, -1.877;
        ff2.1 -0.301, -1.961). (a) predicts no fix: the scale's and the H-bond energies' pushes do not change.
        **Read 10:35 11-11 (`checks/fold_vs_tm_20261110/tm_bc.txt`, 50061363): the start does not fix the drop.**
        `cs_00` mean TM 0.638 against released ff2.1's 0.682, -0.044 [-0.058, -0.032] (41 of 44 lower), against
        `c9_00_tr`'s 0.644, -0.005 [-0.017, +0.005] (22 / 22); Ca-RMSD +0.52 [+0.29, +0.82] A and +0.07 [-0.10, +0.27] A.
        Scale -0.391, E_alpha -1.892 at step 19.
    - [ ] **(c) `ff21_jumperlr`: the control at Jumper's learning rate** (user 11-10: "try Jumper's learning rate. He
      might just use the same learning rate as Jumper"; files in `checks/jumperlr_20261110/`, README; built 18:20
      11-10, the rates checked field by field in `build_jumperlr.log`; first link 50046810). Jumper's FF1
      trainer multiplies its bases by 0.25 (`ConDiv_original.py` 539-546: env 0.1, rot 0.5, hb 0.02, sheet 0.03),
      which gives the SI's stated FF2 rates (env 0.025, hb 0.005, sheet 0.0075, "the initial learning rate of the
      fine-tuning stage"); the port and ours multiply the same per-group bases by 0.5. The arm is the control with
      that factor alone at 0.25: every rate halved, the backbone scale's 0.025 to 0.0125 a step, rot (our 10x smaller
      base, the user's 10-02 decision) to 0.00625. The control's initial checkpoint is moved by run paths and its
      Adam rates (`solver.alpha`, `initial_alpha`) halved, nothing else; same driver but the constant, files,
      minibatch order, start. Two epochs, panels `jl_00` (step 19) and `jl_01` (step 38) on the 44 domains at dt
      0.015, read since 11-11 in mean TM-score against `ff21_released_tr` and `c9_00_tr` as (b). Step 38 at half the
      rate is the control's epoch 0 in rate x steps. Rule, fixed before the data: (1) at
      `jl_00` the paired interval against released ff2.1 not wholly under 0 means Jumper's rate holds ff2.1 through
      FF2's first epoch; (2) at `jl_01`, against `c9_00` containing 0 means the rate sets only the speed and does not
      explain ff2.1 under lambda 0.3; wholly above 0 and not wholly under ff2.1 means it changes the outcome, not
      only the speed; wholly above 0 but wholly under ff2.1, partial. Same engine caveat as (b). Beside: the scale
      and E_alpha at 19 and 38. **Part (1) read 10:35 11-11 (`tm_bc.txt`): Jumper's rate does not hold ff2.1
      through the first epoch.** `jl_00` mean TM 0.653 against 0.682, -0.029 [-0.039, -0.019] (36 of 44 lower);
      beside, against `c9_00_tr` +0.010 [+0.000, +0.019] (p 0.039), Ca-RMSD -0.23 [-0.44, -0.05] A. Its scale is the
      control's (-0.403 against -0.404) with less TM lost, while E_alpha moved 0.053 against the control's 0.084: at
      the ff2.1 start the scale alone is not the loss, as `resets_c9_00.txt` found (findings 1.37). **Part (2) read
      15:30 11-11 (`tm_jl01.txt`, 50066508): the rate sets only the speed and does not explain ff2.1 under lambda
      0.3.** `jl_01` mean TM 0.646 against `c9_00_tr`'s 0.644, +0.002 [-0.009, +0.013] (24 / 20); against released
      ff2.1 -0.036 [-0.047, -0.027] (40 of 44 lower), Ca-RMSD +0.41 [+0.23, +0.63] A. Scale -0.393, E_alpha -1.882
      at step 38. A prior lead against it: the SI-rate twin `ff30_gdepth_si` (every group but rot at
      the SI's rate, from ff3.0's map) lost as much folding as its port-rate twin (findings 1.37, `ds_02` 0.406).
    - The fixed-point test, in place of that epoch (user 11-10: "is there any faster test?"): one ConDiv step
      without the parameter update, i.e. the control's own worker (`ff21_ctrl_dt009/run_output/ConDiv.py`
      `8977d7f7`, every replica from the native) on the 24 proteins of the control's minibatch 0, once with
      ff_2.0's five files and once with released ff2.1's, both on `$P`'s current engine (array `fixedpoint_ctrl`,
      48 tasks, `fp_ctrl_task.py`), paired by protein. The control's stored step 0 (exactly ff2.1, to float64
      round-off: `sidechain_step0_diff.txt`) ran on the engine before the angular-gradient fix, so it is a
      cross-check of the new ff2.1 arm, not the pair. The reference direction u is the push that moved the control
      off ff2.1: the mean contrast of its epoch-0 minibatches 1-18 (432 visits, none of minibatch 0's), each
      component in units of its spread there. Readout revised twice before any ff_2.0 data, on the stored ff2.1
      data alone: a reference direction fails (the control's own step 0 does not follow its epoch-average push:
      burial -2.1; components with near-zero spread make the side chain -364 [-1068, +4]). The readout is
      instead per parameter t = mean / se over the 24 proteins, no direction needed (`fp_read4.py`). On the
      stored step 0 it finds ff2.1's push on the backbone burial scale (t +4.12) and the H-bond energies (E_alpha
      -3.21, E_beta -2.42, dhb -2.13), and none resolved in burial, side chain or sheet (excess mean t^2 +0.13,
      +0.34, -0.26 against a null of 0); on minibatch 1's other 24 proteins none at all (scale +0.97), so the
      comparison is paired on the same proteins and has power only on those scalars. Rule: per scalar (scale,
      E_alpha, E_beta, E_other, dhb), the paired difference ff2.0 - ff2.1 over the 24 by a t test; if the
      scale's and E_alpha's pushes at ff2.0 are resolved smaller than at ff2.1 (p < 0.05, same sign) the edit
      drives the push the trainer sees first; if they are level and resolved away from 0 at ff2.0, the edit is
      not what pushes ff2.1 off, and the push is the DSE's terms at a point the trainer does not treat as its
      fixed point. Burial, side chain and sheet: reported (excess t^2 with a sign-flip null), not read, since
      one visit of 24 cannot resolve them.
17. [x] **Second review of the training code** (user 11-10: "maybe do another round of bug check for training
    code"). **Read 11-10: no new defect** (findings 1.42 "Second review"); the known gaps A29 and A30 are master's,
    so FF2's too. It leaves one untested protocol difference, the time step (0.009 here, 0.015 in Kleinmann's port,
    1.17's split at 0.015 balancing near lambda 0.14): the dt 0.015 visit, item 18. Read-only, no job, on the code
    that ran the control (`$P` driver `8977d7f7`, `$P/py`, `$P/src`), ff3.2's `c0277e8d` as a diff.
18. [x] **The time step's visit** (user 11-10: "yes. proceed to test it", to item 17's proposal). Files in
    `/project/trsosnic/yinhan/checks/dt015_20261110/` (README). `replica_worker.py` of item 16 with one change,
    `time_step` 0.009 to 0.015 (Kleinmann's port's), and one record added, each system's longest peptide C-N bond
    over the frames read; released ff2.1 (`$P/parameters/ff_2.1`) at the control's step, the same 48 proteins of its
    minibatches 0-1, every replica apart (array of 48, `replicas/ff_2.1_dt015/`). A diagnosis only: 0.015 destroys
    about one free replica in 700 protein-steps (findings 1.21), so nothing trains at it. Rule, fixed before the data:
    the backbone burial scale's lambda* (ours, ours: the 3-replica NSE mix, the pooled bracketing replicas against
    our SARW) at dt 0.015 with its 95% bootstrap interval over proteins containing 0.3 means the time step is the
    difference; wholly under 0.3 with the paired change from the dt 0.009 visit (`ff33_cause_20261110/replicas/ff_2.1`,
    +0.018) wholly above 0, it moves the balance toward 0.3 but is not the whole difference; wholly under 0.3 with that
    change containing 0, it is not the difference; wholly above 0.3, not settled by the rule. Beside, deciding nothing:
    E_alpha's and E_beta's lambda*, the per-replica NSE, the free replica's RMSD, each system's KE/1.5kT from the run
    logs, and the systems with a C-N bond past 2 A (reported and kept, as the trainer keeps them).
    - [x] Built 21:30 11-10: the worker's diff from `replica_worker.py` is the docstring, the time step and the bond
      record; the bond indexing reads 1.30-1.36 A on natives; the readout, dry-run on the dt 0.009 pickles as both
      visits, gives +0.018 and a change of exactly 0; both submissions passed `--test-only`.
    - [x] Ran 21:39-22:38 11-10, 48 of 48. **Read 22:45: it moves the balance toward 0.3 but is not the whole
      difference**: +0.088 [+0.036, +0.151] at dt 0.015, a paired change of +0.069 [+0.031, +0.110] from +0.018,
      about a quarter of the gap; through the NSE, the DSE nearly unchanged; no replica destroyed (findings 1.42).
19. [x] **Does the folded-fraction drop show in Peng's and Jumper's metrics?** (user 11-10: "the only metric we care
    about are Peng's and Jumper's metrices. If you think that drop folded fraction will not affect other metrices they
    are using, drop it.") Peng's "remain in the native well" test has the 44-domain panel's design (native start),
    scored by TM-score and Ca-RMSD. On the five panels whose trajectories exist (`p44_ff21_released`, `p57_09`,
    `r33_11`, `r33_13`, `r33_15`; the control's 0.390 epoch has none): mean TM (`tm_panel.py`, Peng's scorer, every
    10th frame after 2000) and mean Ca-RMSD (`panel_rmsd.py`, 10 end residues trimmed), paired over the 44, beside the
    folded fraction. Files `/project/trsosnic/yinhan/checks/fold_vs_tm_20261110/` (README). Rule, fixed before the
    data: `r33_13` against `p57_09` (folded -0.159 [-0.217, -0.105], the largest drop with trajectories): mean TM's
    95% interval wholly under 0, or Ca-RMSD's wholly above 0, means the drop shows in their metrics, and the drop
    work goes on, read in TM and RMSD from now on (`cs_00`, `jl_00`, `jl_01`); both containing 0 means it does not,
    and the drop work is dropped (`ff21_coilstart` and `ff21_jumperlr` cancelled, items 16-18 closed). Either way the
    folded fraction is retired as a read; TM and RMSD on the same runs replace it. The other pairs (each against
    `p44_ff21_released`) calibrate TM per folded change and decide nothing.
    - [x] **Answered 00:10 11-11 from records; the job (50052608) cancelled 4 min after it started.** The run in
      question was already scored in Peng's metrics: ff2.1 continued by our trainer at lambda 0.3 (`ff21_ctrl_dt009`)
      at step 37 (`ff_2.1_ctrl38`) on Peng's benchmark, 16 proteins, his scorer: native 0.486 against released
      ff2.1's 0.552 (-0.066 [-0.135, -0.015] p 0.004, lower in 13 of 16), de novo 0.299 against 0.427 (-0.128
      [-0.200, -0.065] p 6e-5, lower in 15 of 16), below Peng's FF1 (0.45 / 0.37); released ff2.1 reproduces his FF2
      (0.55 / 0.42). At its fixed point mean TM -0.025 [-0.033, -0.018] on mdCATH, -0.031 [-0.044, -0.020] on the
      44 domains (findings 1.42). The drop shows in Peng's metrics, so the drop work goes on, read in TM-score.
    - [ ] TM references for (b) and (c): `ff21_released` and `c9_00` rerun as `ff21_released_tr` and `c9_00_tr`
      (`panel.sbatch`, dt 0.015, this engine, trajectories kept), so `cs_00`, `jl_00` and `jl_01` pair against
      panels run on the same engine. Each rerun's folded fraction against its original is reported (the engine
      changed since), deciding nothing. Both COMPLETED 00:51 11-11 (176 of 176, files md5-equal to the originals');
      `tm_refs` (50053390) scores `c9_00_tr` against `ff21_released_tr` in TM and RMSD, the control's epoch-0
      drop in Peng's metrics, and keeps both series for the reads of (b) and (c).
    - [x] **`tm_refs.txt`, read 01:10 11-11: the control's epoch-0 drop is real in TM and RMSD.** `c9_00_tr` (step 19)
      against `ff21_released_tr` on the 44 domains: mean TM 0.644 against 0.682, -0.038 [-0.047, -0.030] p 6e-11, lower
      on 42 of 44; TM > 0.5 0.840 against 0.891; mean Ca-RMSD 2.70 against 2.25 A, +0.45 [+0.30, +0.63], higher on 40
      of 44 (folded -0.225). Each rerun reproduces its original's folded fraction and Q exactly. TM series kept in
      `checks/fold_vs_tm_20261110/tm_runs/` for (b) and (c).
20. [ ] **Constrained DSE: the unfolded-state target as a constraint** (user 11-11: "so let's say this is a design
    issue on training framework, what can we do to improve it?", then "record this in md file, expect to run this on
    another computer tomorrow afternoon"). Design, rule and run book in `constrained_dse.md` (repo root; a copy as
    `/project/trsosnic/yinhan/checks/dsecon_20261111/DESIGN.md`). The DSE weight becomes the Lagrange multiplier of
    h <= h_target (ff2.1's 0.145 on the training proteins, `checks/fold_vs_tm_20261110/h_target.txt`), updated by
    dual ascent from 0 (eta 0.3, 5-step window); first test one epoch of ff2.1 (`ff21_dsecon`, panel `dc_00`) against
    `ff21_released_tr` and `c9_00_tr` in TM, rule fixed there.
    - [x] Designed and recorded 02:00 11-11; ff2.1's h measured (mean 0.145 [0.116, 0.179], 48 proteins).
    - [x] **Rule amended 11-11 before any data** (user: "double check that it is not picking results", then "Yes"):
      the first test can pass with the constraint never binding (it starts at ff2.1, on its own h), so a binding
      criterion (lambda > 0 on at least 5 of steps 5-18) decides whether the constraint was tested; the h bound is
      the controller's check, not evidence; the branches are exhaustive and ordered; `dc_00` is a screen; the
      follow-up's rule (ff3.2 from step 80 to 160 under the rule, judged on mdCATH TM, Peng's TM and h against
      released ff2.1, h_target on ff2.1's files) is written in `constrained_dse.md`; eta kept at 0.3.
    - [x] Built and checked 11-11 (user: "go ahead and implement and test repaired training";
      `checks/dsecon_20261111/`, README): the driver (`3150a435`) differs from `8977d7f7` by the rule and the h
      record alone; the checkpoint moved 1,833 run paths and added lambda 0 and an empty h history, nothing else;
      `static_test.log`: the driver's h on the 48 proteins 0.1448 (the target's), the update, the record, the 16
      combinations of the rule and `dc_read.py` end to end on real files; pyflakes clean. The h sum is taken in
      float64, as `h_target.py` takes it (a float32 sum differed by 5e-7, caught by the check).
    - [x] First link submitted 10:20 11-11; **read 22:11 11-11 (`dc_read.txt`): VERDICT partial**, now a measurement only
      (item 22). Constraint held (window h 0.144, bound 0.179) and bound (lambda > 0 on 14 of steps 5-18; summed weight
      0.647 against the control's 5.7). `dc_00` mean TM 0.670: against released ff2.1 -0.012 [-0.020, -0.004] (31 of 44
      lower; RMSD +0.07 [-0.02, +0.17] A), against the control `c9_00_tr` +0.026 [+0.015, +0.038] (RMSD -0.38 [-0.61,
      -0.18] A). Scale -0.1915 (control -0.404, ff2.1 -0.301). So about two thirds of the control's one-epoch TM loss
      is the weight's size and a third remains at a ninth of its DSE push, the scale moving the other way: no weight
      between about 0.05 and 0.3 holds ff2.1 in place (findings 1.43).
      **Interim at step 10, read 16:28 11-11, deciding nothing** (user: "check the fix we proposed for DSE, is it
      working?"; `checks/dsecon_20261111/interim/interim_step10.txt`, against the control at the same steps, same start
      and minibatches). The controller acts as designed: the weight rises from 0 by 0.002-0.009 a step to 0.038 at step
      10 while the 5-step h sits 0.006-0.031 above 0.145 (mean step h 0.156; test 1 held so far, test 2's binding
      already met on steps 5-10). Under it the NSE leads: the backbone burial scale weakens -0.301 -> -0.191 by step 5
      and holds -0.19 to -0.20 since (control -0.40; the moves opposite, cosine -1.00), so its balance sits near lambda
      0.03, as items 16-18 measured; dhb -0.406 -> -0.358 (control unmoved); the other blocks move as the control's at
      1.0-1.1x, cosine +0.1 to +0.7. The free replica's Ca-RMSD on the same proteins at the same step is lower than the
      control's: steps 1-10 -0.21 [-0.30, -0.11] A (higher in 87 of 240), step 0 (same parameters) -0.05 [-0.22,
      +0.14]; restrained level. Beside: the scale's weakening is the direction of ff3.2's DSE-off runs, whose end
      (-0.018) cost BBA in Peng's arms (findings 1.39); the 44-domain screen does not read that, the follow-up's Peng arms do.
    - [ ] **The follow-up `ff32_dsecon57`, built now, started by a gate** (user 11-11: Peng will try to find his
      code, no guarantee; "Do our planned debug assuming he cannot find it"). ff3.2's `ff32_pcd57` step-80
      checkpoint, driver `c0277e8d` with the screen's lambda rule (h_target read from `run_output/h_target.txt`),
      steps 80-160 as `ff33_ramp57`, panels `dc32_EE` every second epoch as ff3.3's; rule in `constrained_dse.md`
      "After the test". Files `checks/dsecon_k32_20261111/`. Steps:
      - [x] target visit: released ff2.1 by the new driver's worker on the 114 proteins of minibatches 0-1, native
        start, lambda 0; readout writes `h_target.txt` (mean, bootstrap interval; item 13's 24 beside). **Read 13:34
        11-11: h_target 0.1394 [0.1189, 0.1630]**, 114 of 114 with an unfolded ensemble (median 0.100, range 0.033
        to 0.747; minibatches 0.141 and 0.138); item 13's visit 0.137 on its 24 beside;
      - [x] built 11:55 11-11 (`build_dsecon57.log`): driver `4fa75139` differs from `c0277e8d` by the rule and the h
        record alone (78 diff lines, the screen's edits), checkpoint moved (1,836 paths, lambda 0, empty history,
        epoch 10 minibatch 0), 456 persisted frames byte-equal; `static_test_k32.log` passed (h on the 48 proteins
        0.1448, the update at two targets, the record, the protocol); pyflakes clean; `--test-only` of every job;
      - [x] gate 50063731 (pass 1, hourly to 48): `dc_read.txt`'s VERDICT passes / partial / untested with TM CLASS
        level -> first link to step 96 and the validation waiter; any other -> nothing, recorded. `dc_read.py` now
        prints the TM CLASS line (the screen's checks rerun, passed). The first gate (50063673) FAILED on its first
        pass: `set -eo pipefail` with `grep` on the not yet written `dc_read.txt` (findings 10.57); fixed and tested
        end to end under its own shell options, 13 cases as the rule;
      - [x] validation at 160 built as `ff33_validate_20261110` (`validate/`, `make_validate.py`; tag `dc32_19`, staged as
        `ff_dsecon_dc32_19`; TM against released ff2.1 with `mdc_p57_09` and `mdc_r33_19` beside); dry run with
        `r33_17` standing in passed `--test-only` on 38 jobs and created nothing.

21. [x] **The Upside that trained FF2 against ours** (user 11-11: "did you test the NSE+lambda*DSE using upside3? Since
    Peng were using upside2, you are suppose to use the upside version at that time to test it"; then "run the test that
    cost least amount of time"). Every Phase 38 measurement ran on `$P`'s Upside 2 (findings 9v); Peng's FF2-era engine
    is `share/pengxd/upside-v1.96` (2020-09) with `software/upside-ff2.0` (2021-08) beside it, Python 2 from
    `software/Anaconda2-2019.10`. Test A, static parity (`checks/engine_parity_20261111/`): 1hyp, 3ffy, 1kng (the
    control's inputs, released ff2.1, the ConDiv worker's configuration options); each toolchain writes the
    configuration, each engine evaluates it at the native and at the native expanded 1.15x about its centroid: total
    energy, forces, every node's output, and the parameter derivatives ConDiv reads (backbone burial, H-bond, burial,
    side-chain pair, coverage). Rule, fixed before the data: all equal within float32 round-off (relative 1e-5) means
    the static inputs to NSE and DSE are Peng's, and a different balance could only come from the dynamics (test B,
    the lambda* visit on his engine); a term beyond round-off is named and put on the writer (configurations differ)
    or the engine (same configuration, different value), and is test B's first suspect.
    **Read 12:55 11-11 (`eval_diff.txt`, `cfg_diff.txt`): the static inputs to the balance are Peng's.** Our toolchain
    against Peng's 2021 one (`upside-ff2.0`, which shipped ff2.1): the backbone burial scale's derivative (rel 1e-7), the
    H-bond energies' (3e-7), burial (7e-7), coverage (1.5e-4) and total energy (3e-6) equal on all three proteins at
    both points. Beyond round-off, both ours and deliberate, by our own builds before each patch: the side-chain pair
    derivatives (54-100%), all of it the angular-gradient fix of 10-18 (findings 3.12; before it, 9e-6), and forces and
    side-chain derivatives at 3-4e-4 in 3ffy only, the BP stopping fix of 09-30 (before it, 1.2e-5). Peng's 2020 and
    2021 engines agree with each other (2e-5). Peng's 2020 writer (`upside-v1.96`) places the side-chain CB
    differently (placement data up to 0.498), which moves side-chain burial by 5-18% and the total energy by 0.5-1.3%,
    but neither the backbone burial nor the H-bond derivatives; the 2021 writer matches ours, as ff2.1's burial refit
    of Dec 2020-Jan 2021 (findings 9v) would need. Cross runs fail at engine construction (node names changed), so
    each engine is read on its own toolchain's configuration. By the rule, no static term that sets lambda* differs;
    what is left for test B is the dynamics (integrator and thermostat code differ, `main.cpp` 779 lines,
    `thermostat.cpp` 34), and the 2020 CB placement for anything trained on ff_2.0's writer.
    - [x] Test B in Python 3 (user 11-11: "can we run test B with python3?"): feasible, checked 13:10 11-11 in
      `checks/engine_parity_20261111/` (`py3peng/`, `dyn/`). Our Python 3 `upside_engine.py` on Peng's 2021
      `libupside.so` (with only his HDF5 1.10 library added to the path) reproduces his Python 2 evaluation bitwise,
      PyTables in the same process; his binary runs a two-replica exchange (exit 0, KE/1.5kT 1.04, 1.00, finite);
      files edited by our PyTables (HDF5 1.12) are read by his binary and library. Plan: `replica_worker.py` with
      Peng's 2021 toolchain in three places only, the configuration by his Python 2 writer as a subprocess (the
      restrained native by its own `--restraint-group` at 1/3^2), the simulation by his binary with his
      `run_upside` flags, the derivatives by his library; ensembles, selection and the replicas pickle unchanged,
      so `rep_read.py` reads lambda* as for ours.
    - [x] **Test B built 11-11 after the trading session** (user: "do it now, record in md file so I can resume it from
      another computer"). Files `checks/engine_parity_20261111/testB/` (README): `replica_worker_peng.py` written from
      `replica_worker.py` by `make_worker_peng.py` (asserted replacements); the configuration by Peng's own Python 2
      `run_upside.upside_config` (`peng_config.py`, his kwargs; the restrained native by a second call with his
      `restraint_groups` at 1/3^2); the replicas on his binary through our `run_upside` with `obj_dir` his (the two
      functions differ by a print, diffed); energies and derivatives by his library (`py3peng/`). Released ff2.1
      (`$P/parameters/ff_2.1`), the control's minibatches 0-1, 48 proteins, 8000 tu, as item 16's visit.
      **Rule, fixed before the data:** Peng's lambda* on the backbone burial scale (the trainer's NSE mix and pooled
      DSE), 95% bootstrap over the 48: wholly under 0.3, the engine is not the difference (left: the visit's start and
      anneal, its length, the scale's rate, or FF2 stopping short of its fixed point); wholly above 0.3, the engine
      moves the balance past 0.3; containing 0.3 and not ours' +0.018, the engine is the difference; containing both,
      unresolved. H-bond energies' lambda*, the paired NSE and DSE (Peng - ours), KE/1.5kT, Ca-RMSD and Rg are beside
      and decide nothing (`peng_vs_ours.py` -> `testB_read.txt`).
      Steps: smoke (protein 0, 300 tu, both engines, `smoke_check.txt`) -> array 0-47 (afterok) -> readout (afterany);
      job ids in `remote_jobs.md`. Resume: read `smoke_check.txt` (Peng's binary named, fields finite, KE/1.5kT and
      restrained Ca-RMSD beside ours), then `testB_read.txt`'s VERDICT; record it here and in findings 9v.
      **Smoke PASS (50066492, 14:56 11-11):** Peng's binary named, every field finite, restrained Ca-RMSD 0.76 A
      against ours' 0.74, the backbone burial scale's contrast +23.24 against +22.17. Its KE/1.5kT 0.56-0.59 on both
      engines is the warm-up inside a 300 tu run's average; the array's 8000 tu visits on Peng's binary read
      0.998-1.016 over all 15 systems (18 proteins checked 15:27).
      **Read 16:20 11-11 (`testB_read.txt`; array 50066493 48 of 48, readout 50066494 COMPLETED): the engine is not
      the difference.** On Peng's 2021 Upside the scale balances at +0.047 [+0.002, +0.100], wholly under 0.3 (ours
      +0.018 [-0.033, +0.070]; paired +0.029 [-0.003, +0.062]); E_alpha +0.009, E_beta +0.075, dhb -0.047 (ours
      -0.008, +0.050, -0.085). Health on both: KE/1.5kT 0.997-1.021, restrained Ca-RMSD 0.97 A, free 2.61 against 2.63
      A (per protein the restrained values differ, median 0.013 A; the equal summaries are chance). Left by the rule:
      the anneal, the visit length, or FF2 stopping short of its fixed point (the start and Jumper's rate are tested
      in item 16, the time step in item 18). The next step is the user's.
22. [ ] **ff3.4: ff3.2 trained on under the constrained DSE** (proposed about 16:35 11-11, user: "propose a ff3.4, with the
    fixed training, start from ff3.2"; awaiting the user's go). ff3.4 is item 20's follow-up `ff32_dsecon57`, already
    built (`checks/dsecon_k32_20261111/`, README); nothing new was built for it.
    - Start: ff3.2 itself, `ff32_pcd57`'s step-80 checkpoint (`ff_3.2_p57_09`): parameters, Adam state, Ramachandran
      round 10, minibatch order and epoch 9's persisted free frames, moved by run paths only, as ff3.3 started.
    - Training: ff3.2's protocol (driver `c0277e8d`: every term trained, basin wall, persistent free chains, 57 proteins
      a step) with one change, the DSE weight as the Lagrange multiplier of h <= 0.1394 (released ff2.1's h on this
      run's first 114 proteins, `run_output/h_target.txt`), dual ascent from 0, eta 0.3, window 5 (driver `4fa75139`).
      Steps 80-160 as ff3.3, so ff3.3 and ff3.4 differ only in how the weight is set (schedule 0.1/0.2/0.3 against the
      constraint). About 40 h at 798 CPUs a link.
    - Rule, fixed 11-11 before any data (`constrained_dse.md` "After the test"): at step 160, against released ff2.1,
      mdCATH mean TM (89), Peng's native and de novo mean TM (16, paired), h (item 13's 24, paired); passes if each TM
      interval is not wholly under 0 and h's not wholly above 0. glpG's TM4, ff3.2 and ff3.3 beside; the user chooses
      among ff3.2, ff3.3 and ff3.4. The 44-domain panels (`dc32_EE`) decide nothing.
    - Predictions, written before its data: ff3.2's h is above the target (+0.112 on the 24), so the constraint binds
      from its first steps and the weight rises about 0.03 a step while that excess lasts, about 0.24 after one epoch
      where ff3.3's schedule held 0.1 for three; h lags the parameters, so the weight can overshoot before h reaches
      the target and then fall (the trace is read with the verdict; no variant of eta or the window is tried). The
      backbone burial scale starts at -0.018 and should restrengthen (ff3.3 reached -0.276), read, never set.
    - **Decided by the user 16:47 11-11**: "submit ff3.4 training now to save sometime. if the training repair validation
      passes, we will use ff3.4 as the official version." (1) Named ff3.4, staged as `ff_3.4_dc32_19` (names only in
      `validate/` and `make_validate.py`, the dry run repeated). (2) Started now, not by the gate: its first link and
      validation waiter submitted by hand exactly as `gate.sbatch` would, the gate's pending pass cancelled. The screen
      (`dc_read.txt`) still runs and is read by its rule; it no longer decides whether ff3.4 trains. Release: ff3.4
      becomes the official force field if the repaired training passes its validation (the screen, then ff3.4's own
      rule above at step 160); until then nothing goes into `parameters/`.
    - [x] Submitted 16:47 11-11: first link 50067557 (`train_chain57.sbatch` to step 96; driver `4fa75139`, h_target
      0.1394, both `--test-only` first), validation waiter 50067558 (`k32_wait`); gate pass 50067254 cancelled
      (`submitted.log`). R from 16:47:57 on 29 nodes, resuming at step 80 (epoch 10, minibatch 0); insurance link
      50067560 behind it; waiter pass 2 50067559 at 17:48. Step 160 about 10:00 11-13 at ff3.3's 41.6 h.
    - **Step 80, read 17:40 11-11: the predicted rate was wrong.** Weight 0 used, step h 0.164 against 0.139, next
      weight 0.0073 (prediction: about 0.03 a step from item 13's +0.112). On the same 57 proteins released ff2.1's h
      (the target visit) is 0.141: paired +0.023 [-0.019, +0.058], median +0.047, higher in 42 of 57, so most proteins'
      h is above ff2.1's but the mean excess, which the controller reads, is about a fifth of item 13's. The weight
      should climb about as slowly as in the screen; overshoot is the smaller risk. Script
      `checks/dsecon_k32_20261111/interim/h_pair_step80.py` (read-only).
    - [x] Renamed 16:53-16:55 11-11: the validation stages `ff_3.4_dc32_19` (`make_validate.py`, which now writes each header
      after the run-name replacements, so `submit.sh`'s comment names ff3.3's `mdc_r33_19` again; `validate/`
      regenerated, its diff from the old scripts the name, the ff3.4 label and those two comments; backups
      `*.bak_pre_ff34name_20261111`). Dry run `validate/dryrun_r33_17_as_19_ff34name/`: 38 of 38 `--test-only`, identical
      to the morning's but for the name.
    - **Rejected by the user 17:50 11-11 as a parameter twist** ("so you are essentially just twisting lambda to get a
      result we want. What you really need to do is to fix the issue that caused the lambda misalign"; findings 10.58).
      The constraint (items 20, 22) sets the DSE weight to meet a chosen h and leaves the cause in place; item 23
      replaces it. Proposed to the user: cancel ff3.4 (50067557, insurance 50067560, waiter 50067559; checkpoints
      kept), keep the screen `ff21_dsecon` only as a measurement (below), no release.
    - **Deleted 00:12 11-12** (user: "delete ff3.4"): `ff32_dsecon57`'s run directory (39 GB without its hard-linked
      inputs) and the target visit's files (`checks/dsecon_k32_20261111/target/`, 132 MB); kept the scripts, logs and
      readouts there (`h_target_readout.txt`: 0.1394).
23. [ ] **Early stopping on a validation set, chosen in TM-score and Ca-RMSD** (user 18:00 11-11: "i think the answer is
    most likely Peng stopped early by picking a model with best result. As in Jumper's thesis or in Peng's paper also
    said the training do not go to steady state. But we need to find a way to reliably do it, do make the model has
    best validation score (TM score and RMSD), without testing so many stopping points"; proposed 18:05, awaiting the
    user's go). This explains the weight without changing it: ff2.1 is a stopped point of FF2's path, not a balance
    point of 0.3 (findings 1.23: a fixed 76-step budget, Jumper's early stopping as a regulariser), so a balance near
    0.02-0.12 at ff2.1 is what continuing from it measures. The SI's settings stay as written.
    - Three sets, fixed before any run: training (the 456); validation, which chooses the checkpoint (the 44-domain
      native-start panel, `panel.py` at dt 0.015, scored by `tm_panel.py` and `panel_rmsd.py`, about one node-hour a
      checkpoint against 120-290 node-hours an epoch of training); test, which judges it once (mdCATH 89 TM, Peng's 32
      arms, glpG's TM4). Validation numbers of the chosen checkpoint are optimistic and are never reported as quality
      (`~/Documents/mdfiles/chemistry/XiaoShanDian_AIDD.md` 6.5; findings 10.56).
    - Rule: each epoch end, mean TM paired over the 44 against the run's start; the chosen checkpoint is the earliest
      whose mean TM is within one paired standard error of the best seen (the one-standard-error rule, which prefers
      less training), with Ca-RMSD not worse than the best's by more than one standard error. Stop when two
      consecutive epochs lie more than two standard errors under the best, or at 76 steps.
    - Before it is relied on, check the proxy (read-only): does the 44's TM order force fields as the test suites do?
      Warning already in hand: ff3.2 (`p57_09`) is above released ff2.1 on the 44 and on mdCATH, while the first 6
      of its 32 Peng arms scored below. If Peng's arms disagree with the native-start panel, the validation set needs
      an unfolded-start part (small fast folders outside Peng's 16, folded from extended chains, in TM and RMSD).
    - Consequence for runs from ff2.1 at the SI's 0.3: the validation falls from the first epoch (the control's step
      19 -0.038 TM, Jumper's half rate -0.029 at 19 and -0.036 at 38), so the rule returns ff2.1 itself. If Peng's
      peak was reached from an earlier start, a model above ff2.1 under the SI's settings has to start before the
      peak: FF2's own start (Peng's to tell) or one we justify.
    - Parked, not run: item 23's earlier lead (the balance at ff2.1 measured 0.12 on 24 proteins and 0.02 on 48, never
      separated into proteins or protocol); the questions for Peng stand, with FF2's start first.
    - **Decided by the user 18:06 11-11**: "since we settled the mismatch, stop ff3.4, and start a new ff3.4 with the
      updated training workflow, or apply it in in-training ff3.3, make sure we have a trained ff with lambda=0.3, with
      best ff performance possible." Both done; files `checks/early_stop_20261111/` (the rule, `select_epoch.py`) and
      `checks/ff34_lam03_20261111/` (README each).
      - [x] The constrained ff3.4 (`ff32_dsecon57`) cancelled 18:07:54 (link 50067557, insurance 50067560, waiter
        50067693; checkpoints kept). The screen `ff21_dsecon` runs on as a measurement only.
      - [x] **ff3.3 by the rule, read 19:51 11-11 (`es_r33.txt`): `r33_19` chosen, the end of training.** Candidates its
        epochs at lambda 0.3 (panels `r33_16` 50067707, `r33_18` 50067708, `es_r33` 50067709; check passed: released
        ff2.1 reads 0.6821 and 2.250 A). Mean TM 0.663 / 0.672 / 0.670 / 0.680 over epochs 16-19, each earlier one
        more than one standard error under epoch 19 (-0.017 +- 0.006, -0.008 +- 0.005, -0.010 +- 0.006); RMSD 2.42 /
        2.30 / 2.34 / 2.19 A. `r33_19` against released ff2.1: TM -0.003 [-0.011, +0.006], RMSD -0.06 [-0.17, +0.04] A,
        level on the validation panel; against ff3.2 (`p57_09`) -0.018 [-0.027, -0.011], RMSD +0.12 [+0.06, +0.20] A.
        Still rising at the budget's end: the stopping rule (two epochs more than two standard errors under the best)
        never fired, so training on at 0.3 with an epoch panel is what the rule asks next (the user's call). Its test
        suite is the one already running (`ff_3.3_r33_19`).
        Its lambda 0.1 and 0.2 epochs read 23:49 (`tm_one` 50083986-87): `r33_11` 0.687 (+0.005 [-0.004, +0.013]
        against released ff2.1), `r33_15` 0.681 (-0.001 [-0.009, +0.006]); with `r33_13` 0.674 each raise of the weight
        costs TM and the stage recovers it (figure `checks/early_stop_20261111/ff33_curve.png`, script beside it).
      - [ ] **ff3.3 extended at 0.3** (user about 22:25 11-11: "maybe extend ff3.3 a bit, as the score is still rising"):
        `ff33_ext57` resumes ff3.3 after its epoch 19 (step 160; checkpoint moved by run paths, round-20 library, epoch
        19's persisted frames) for 4 epochs, 32 steps, to 192; the driver is ff3.3's with the 0.3 stage of its schedule
        run through epoch 23 (`make_ext.py`; ff3.3's refuses epoch 20 by design, and a run is not continued with
        changed code in place). Panels `r33_20`-`r33_23` every epoch; at 192 `es_r33x` applies the rule to ff3.3's
        epochs 16-23. Files `checks/ff33_ext_20261111/` (README). Built 22:37 (`build_ext.log`: driver `e5ec498c`, the
        schedule 0.3 on epochs 16-23 and refusing 9 and 24; 1,836 paths moved; 456 persisted frames), stub of every
        branch and `--test-only` passed; first link 50082451 submitted 22:37 (to step 176).
        **Epochs 20-21 read 08:20 11-12** (`tm_r33_20.txt`, `tm_r33_21.txt`, deciding nothing; the rule reads at 192):
        `r33_20` 0.671 (against released ff2.1 -0.011 [-0.019, -0.002]; RMSD 2.33 A), `r33_21` 0.676 (-0.006
        [-0.013, +0.000]; 2.27 A); epoch 19 (0.680, 2.19 A) still the best of the 0.3 stage. Link 2 50096132 from 07:23.
        Epoch 22 (panel by hand at its end 11:20, 50105729; `tm_one` 50105732) read 12:21: `r33_22` 0.668, against
        released ff2.1 -0.014 [-0.022, -0.006]; three epochs after 19 all lower (0.671, 0.676, 0.668).
        Training ended at step 192, 15:07 11-12; `r33_23`'s panel 50113397, its TM `tm_one` 50113404, `es_r33x` 50113402.
        The stopping rule against epoch 19, paired (read 15:14): epochs 20, 21, 22 at -2.4, -1.2, -2.7 standard errors,
        so not yet two consecutive past -2; epoch 23 decides it.
      - [x] **A second extension, if the rule allows** (user about 15:10 11-12: "maybe continue training a few more epoch to
        check if we can get anything better than 19"): `ff33_ext2_57` (`checks/ff33_ext2_20261112/`, README),
        epochs 24-27 at 0.3 from step 192, driver `fab8e02f` (the first extension's with the 0.3 stage to epoch 27),
        panels `r33_24`-`r33_27`, `es_r33y` over epochs 16-27. Built and checked 15:15 (`build_ext2.log`,
        `stub_after.log`, `--test-only`), not submitted. Rule for submitting, fixed before epoch 23's read: if
        `r33_23` is not more than two standard errors under epoch 19 (the rule has not fired), submit; if it is, the
        rule has fired (epochs 22-23), nothing is submitted and the user decides.
        **Read 16:05 11-12: the rule has fired.** `r33_23` 0.669 (against released ff2.1 -0.013 [-0.020, -0.006]),
        -0.0105 +- 0.0044 under epoch 19 (-2.4 standard errors), after epoch 22's -2.7: two consecutive epochs past
        -2. `ff33_ext2_57` was not submitted, and its run directory was deleted 08:43 11-13 (user: "delete the
        extension"; scripts kept). ff3.3's lambda-0.3 stage peaked at
        epoch 19 (0.680) and declined in four epochs after it (0.671, 0.676, 0.668, 0.669).
        `es_r33x` (16:15, `es_r33x.txt`): CHOSEN `r33_19`, the checkpoint whose test suite already runs.
      - [x] **Does the panel predict the test suites** (user about 22:25 11-11: "also do your check on 44-domain"):
        `proxy_check.py` (rule fixed before the comparison): each force field's paired TM difference from released
        ff2.1 on the panel (its own protocol), on mdCATH and on Peng's native and de novo arms (those scored for the
        same parameters); the panel predicts a suite unless some force field has resolved differences of opposite
        sign on the two. Eight force fields on mdCATH (the three side-chain arms at step 76, both ff3.1s, `w32_03`,
        `p57_09`, `r33_19`), four on Peng (both ff3.1s, `w32_03`, `p57_09`, partial arms). Job `es_proxy` 50082449 ->
        `checks/early_stop_20261111/proxy_check.txt`. **Read 22:50 (findings 1.43): it predicts mdCATH (Spearman +0.98,
        the differences nearly equal) and not Peng's native arms**, where every ff3.x sits 0.009-0.016 under ff2.1
        while the panel reads it level or above; the rule does not fire (one force field resolved on both sides), the
        offset is in all four; not size, not one temperature; carried by the small beta-containing proteins (NuG2,
        protein G, WW, gpW, BBA), which neither panel contains. Open for the user: whether to add such proteins to the
        validation set.
      - [x] **ff3.4 = `ff34_lam03_57`** (tags `l34_EE`; cancelled, below): ff3.2's run `ff32_pcd57` from its own start with the DSE weight at
        the SI's 0.3, nothing else changed: driver `548d8e37` (`c0277e8d` with the one line), initial checkpoint
        ff32_pcd57's with 1,835 run paths moved (`compare_init`: no differing key, largest float difference 0;
        minibatches and round-0 library equal), every term trained, basin wall, persistent chains, 57 a step, 80 steps.
        Its after_training.sbatch panels both epochs of every 16-step link (with the unfolded shift, the gaps and the Rg
        check as ff3.2's) and at step 80 submits `es_l34` (candidates `l34_00`-`l34_09`), which chooses the checkpoint;
        the test suite then runs on that one. Stub of every branch passed (`stub_after.log`), `--test-only` passed;
        first link 50067712 submitted 18:16 (to step 16). About 40 h of training.
        Epoch 0's panel `l34_00` submitted by hand at its end (22:57, 50083534; the after_training skips a tag with a
        `.submitted` marker), read early by `tm_one` 50083584 -> `checks/early_stop_20261111/tm_l34_00.txt`.
        **Cancelled 23:56 11-11 and its files deleted** (user: "I don't care about ff3.4 now as it is not a proper
        fix", then "cancel ff3.4, and free the disk space it occupies"): link 50067712 and successor 50067713 at step
        9; deleted the run directory, the panel `l34_00` (runs, params, TM cache, peng_full configs); kept the build
        scripts and logs in `checks/ff34_lam03_20261111/` and the text readouts. ff3.3 is the line carried on.

24. [ ] **Which part of the force field fails BBA** (user 17:20 11-12: "we have been addressing this BBA problem for
    several rounds and you failed all of them. I think it is because you only look at training. Look at the ff and
    check what part of ff fail it"; findings 10.59). ff3.3 restored the backbone burial scale and still loses BBA
    (Peng native 0.366, median RMSD 7.6 A, against ff2.1's 0.416 and 2.4), so findings 1.39's burial term is not the
    whole cause; its decomposition of ff3.2 also gave the side-chain pair table -1.44 and the glycines' Rama maps
    -0.92 E_up toward the all-helix state, with GLY8 (the hairpin's turn) moved from phi > 0 into alpha_R.
    - [x] Step 1, read-only (`checks/ff33_bba_20261112/`, README; job `bba33` 50118977, after 50118975 and 50118976 failed on missing ff3.0 and ff3.1 trajectories): findings 1.39's scripts on ff3.3's
      BBA arm beside ff2.1 and ff3.2 (ff3.0 and ff3.1 have no trajectories left): what state the chain goes to, per-residue states at T 0.65, and the
      node decomposition of E(all-helix) - E(native-like) against ff2.1, the Rama node split into glycine rows and the
      rest. Prediction written before the data: the burial node contributes little now; the glycine rows and the pair
      table carry most of the rest.
      **Read 17:47 11-12 (findings 1.44): spread over four parts, none dominant.** Toward all-helix, -4.12 E_up
      against ff2.1: Rama -1.56 (glycine rows -0.90, others -0.66), side-chain pair -1.56, side-chain burial -1.02,
      hydrophobe coverage -0.69; H-bond +0.78 back; backbone burial -0.08. By file `sidechain.h5` -1.87, `rama.dat`
      -1.56, `environment.h5` -1.02. The hairpin's non-glycine residues flip to alpha_R too, not only GLY8.
    - [x] Step 2, causal (user about 18:05 11-12: "Run the test"): five force fields staged by
      `checks/ff33_bba_20261112/stage_swaps.sh` (md5s in `stage_swaps.log`), each Peng's BBA native arm by
      `bench.sbatch`: `ff_bba_33gly21` (ff3.3, glycine's Rama maps from ff2.1), `ff_bba_33sc21` (ff2.1's
      `sidechain.h5`), `ff_bba_33env21` (ff2.1's `environment.h5`), `ff_bba_33rama21` (ff2.1's map), `ff_bba_21rama33`
      (ff2.1 with ff3.3's map); jobs 50121759-50121763, submitted 18:11. Rule fixed before they ran (README there):
      the cold replica's folded fraction (RMSD < 3 A, T 0.65) over a common window, an arm restoring BBA if above
      the midpoint of ff2.1's and ff3.3's; read after the first chunk (about 10.5 h), Peng's TM at the end.
      **Read 08:40 11-13 (findings 1.44): the map.** Folded fraction ff2.1 0.848, ff3.3 0.088 (midpoint 0.468);
      ff3.3 + ff2.1's map 0.520 restores, ff2.1 + ff3.3's map 0.424 loses half; ff2.1's glycine maps 0.190,
      `sidechain.h5` 0.159, `environment.h5` 0.084 do not. BBA's loss is in the map's non-glycine rows more than its
      glycine rows. The arms run on to Peng's TM at the end.
    - [ ] Step 2b (user 08:41 11-13: "Submit the run"): `ff_bba_33nongly21`, ff3.3 with ff2.1's map except its
      central-glycine entries (ff3.3's), on BBA's native arm, 50153802 from 08:42. Rule in the README (step 2b),
      fixed before it ran: restores if its folded fraction is above the midpoint of ff2.1's and ff3.3's over its
      own completed window; read after the first chunk (about 19:15 11-13).
    - [x] **BBL, the same diagnosis** (user about 21:30 11-12: "check ff for what term is wrong for BBL"; ff3.3's BBL
      native 0.421 against ff2.1's 0.457, TM > 0.5 in 0.097 of frames against 0.250). findings 1.39's method
      generalised to any arm (`arm_common.py`, `arm_state.py`, `arm_decomp.py` in `checks/ff33_bba_20261112/`), frame
      sets fixed before the energies by Peng's TM: native-like TM > 0.5 (both arms), non-native ff3.3's TM < 0.3
      (or its 400 lowest if fewer than 100). Job `bbl33` 50144448 -> `bbl_state_ff33.txt`, `bbl_decomp_ff33.txt`.
      **Read 23:52 11-12 (findings 1.44): the same three files as BBA.** Helices intact; the loop 19-33 leaves its
      native states. Toward non-native, -5.36 E_up against ff2.1: `sidechain.h5` -2.62 (hydrophobe coverage -2.17),
      `rama.dat` -1.75 (glycine rows -0.71), `environment.h5` -1.04; H-bond +0.02.
    - [ ] Step 3, BBL causal (user 00:46 11-13: "submit three BBL arms"): `ff_bba_33sc21`, `ff_bba_33rama21`,
      `ff_bba_33env21` as Peng's BBL native arm, submitted 00:49 11-13. Rule fixed before they ran (README there,
      step 3): the cold replica's TM > 0.5 fraction over a common window, restoring if above the midpoint of ff2.1's
      and ff3.3's; not decisive if the references differ by under two block standard errors. Read after the first
      chunk, Peng's TM at the end.
    - [x] Owed reads (found 08:10 11-16, user: "Did your debug target the cause of BBA and BBL unfolding?"): the
      step 2b and step 3 arms had finished their first chunks on 11-13 unread, and step 2's 11-13 read masked frames
      by bench's per-chunk time. Re-read 11-16 on cumulative time (`read_swaps_1116.py`, findings 1.44): BBA's 11-13
      verdicts stand (ff3.3's map loses BBA, ff2.1's map restores it, 0.580 against midpoint 0.470), and ff2.1's
      non-glycine rows alone restore it (0.518). BBL's read is not decisive: ff2.1 0.128 and ff3.3 0.118 by TM > 0.5,
      block SE 0.048.
    - [x] Step 4 (user 11-16: "Ok. Submit them"; README step 4, rule fixed before the arms ran): the burial
      scale by swap, `ff_bba_32bbenv21` (`p57_09` with ff2.1's `bb_env.dat`, scale -0.0176 -> -0.3014), and the
      DSE redo as it is, `ff_3.3_g33_14`, on BBA's and BBL's Peng native arms. Read at the arms' end 10:46 11-17
      (`read_step4_full_1117.txt`, findings 1.44; the first-chunk read of 19:21 11-16 agreed): `32bbenv21` restores
      BBA (0.656 against midpoint 0.600, margin +2.2) and passes the BBL side check (0.223 against ff2.1's 0.152);
      `g33_14` does not hold BBA (0.279 against 0.494, margin -4.5) and fails the BBL side check (0.031, +0.121, 3.3
      SE). Peng's mean TM beside, BBA / BBL: `32bbenv21` 0.415 / 0.458, `g33_14` 0.397 / 0.393, ff2.1 0.416 / 0.457.
      The training change waits on steps 2-5.
    - [ ] Step 5 (user 11-16: "schedule the debug for BBL and BBA, and make sure the ff do not break TM4 in
      glpG"; "Submit all now"; 5a-5c submitted 14:21, rules in README step 5). Every candidate force field also runs glpG on Upside 3 (`upside3_validation/
      glpg_<ff>/run.py`, `glpg_ff33_r33_19`'s with the force field changed: prep, then REMD block 1, one 28-core
      broadwl node, about 40 h; the prep's stage-7.0 TM4 is an early read in about 4 h). **TM4 rule, fixed before any
      run:** block 1, T 0.70, DSSP alpha over 135-151; TM4 holds if the mean and the last quarter are both above the
      midpoint of ff2.1's 0.44 and ff3.0's 0.85, 0.645 (on record: `p57_09` 0.773, ff3.1 0.74 hold; ff3.3 0.555
      breaks).
      - [x] 5a: glpG on `ff_bba_33nongly21` (ff3.3 with ff2.1's non-glycine rows, BBA restored 0.518) and
        `ff_bba_33rama21` (ff3.3 with ff2.1's whole map, BBA 0.580). If `33nongly21` holds TM4, one force field
        holds both, and non-glycine depths kept near ff2.1 fix BBA without costing TM4; `33rama21` against it
        isolates the glycine rows' share of TM4. Block 1 read 06:31 11-18 (findings 1.44): `33nongly21` 0.747 / 0.773
        (mean / last quarter) holds, `33rama21` 0.662 / 0.488 breaks. So the first case: ff3.3's non-glycine rows
        cost TM4 and BBA, its glycine rows carry TM4, and `33nongly21` holds both, its BBA near the line (+0.6 block
        SE, below), one block and one seed. What follows from it for `ff3x_bbenv21` is the user's. `g33_14`'s block 1
        was lost to a node failure at 12:11 11-17 and cancelled at the user's word 17:09 (it already fails BBA and
        BBL, so its TM4 decides nothing).
      - [x] 5b: BBL over the arms' full length (frames 2000-20834), read 15:35 11-16 (`read_bbl_full_1116.txt`):
        ff2.1 0.152, ff3.3 0.092, `p57_09` 0.285; ff2.1 minus ff3.3 +0.060, block SE 0.040, not decisive (findings
        1.44). The swap arms stay at their first chunk.
      - [x] 5b' (user 11-16: "Option 1"): the de novo BBL arms as a second sample, pooled with the native arms over
        eight paired blocks (rule in README step 5, fixed 16:11), read 17:16 (`read_bbl_denovo_1116.txt`): ff2.1
        0.173, ff3.3 0.133, +0.040 against SE 0.034, not decisive (findings 1.44).
      - [x] Decided 17:40 11-16 (user: "if you think ff3.3 is already good enough on BBL, keep it as a side check,
        and use BBA as the main debug toggle"; my read: ff3.3 is within noise of ff2.1 on BBL, a loss up to about
        0.1 not excluded, not shown). BBA decides; its reference gap is 0.753, block SE 0.038. BBL is a side check
        on every candidate's BBL arm against ff2.1's (fails at two block SE; catches about 0.08 or more), in place
        of step 4's BBL midpoint verdict. Every BBA verdict carries its arm's margin in its own block SE, and one
        within two is near the line, not built on until the arm runs further or a seed repeats it
        (`33nongly21` +0.6 is). The three BBL swap arms stay at their first chunk, unread. Rules in README's last
        section, fixed before step 4's and 5c's data.
      - [x] 5c: a BBA native arm on `ff_3.0` (glycine depth only; TM4 0.85 on Upside 3; its old BBA trajectories are
        gone), read by step 2's rule. If it holds BBA, depths trained on glycine alone keep both. Read at its target
        17:43 11-17 (`read_step5c_full_1117.txt`, findings 1.44): holds, 0.531 against 0.494, margin +0.4, near the
        line, so nothing is built on it.
      - [x] 5d: glpG on `ff_bba_32bbenv21`, the one step-4 force field that restores BBA. Its prep (19:23-23:37 11-16)
        was bitwise `p57_09`'s: the hybrid has no implicit environment node, so `bb_env.dat` never enters it
        (findings 10.68); block 1 cancelled after 2 min. TM4 is `p57_09`'s 0.773 by construction, so `p57_09` with
        ff2.1's burial scale holds BBA, the BBL side check and TM4 together, and burial changes are free of TM4.
    - [ ] Fast loop (user 11-16: Peng's validation takes weeks): BBA's native arm, read at its first chunk with the
      margin rule, is the toggle; glpG TM4 next; Peng's 16 once, on the final candidate. A static gap (E(all-helix)
      - E(native-like) on fixed frames, minutes) was calibrated on the 11 BBA arms read (user "ok."; rule fixed 19:43)
      and does not screen (Spearman 0.74 against 0.8; findings 1.44), so the BBA arm is the first test, and BBA and
      BBL arms from each panel checkpoint would watch a training run. Next training design
      (not started, asked after the ff3.0 BBA read, about 00:50 11-17): the ff3.x definition from ff2.1, lambda 0.3
      throughout, with the redos' fixes, which avoids both known BBA causes; 1.37's trainer loss is still open.
    - [x] Full validation of `ff_bba_32bbenv21` submitted 00:29 11-17 (user: "If you find the good ff, run all
      validations on it") and cancelled 01:02, all 36 jobs, at the user's word: it is ff3.2 with one file swapped, and
      "the ideal result would be ff33 which have all parameters trained together" ("Cancel all of it").
      `checks/bbenv21_validate_20261117/` keeps the scripts; no result was read.
    - [ ] **The trainer, before any new ff3.3** (user 11-17: "Debug the trainer first"). ff2.1 retrained by it at
      lambda 0.3 (`ff_2.1_ctrl38`) loses to released ff2.1 on Peng (native 0.486 against 0.552, 13 of 16; de novo
      0.299 against 0.427, 15 of 16) and mdCATH (-0.025) with a strong burial scale (-0.367), so a trained ff3.3
      would inherit that loss. The first step's gradient at released ff2.1 was measured 11-10/11 (items 15-18,
      findings 1.42: the scale balances at +0.018 under the control's protocol; no code defect), so it is not rerun
      (findings 10.69). Now the lead 1.42 left open, the visit length: 11-09's three visits with the free chains
      carried over raised the scale's balance 0.119, 0.187, 0.235 [0.058, 0.446]; `checks/visitlen_20261117/` runs
      twelve (rule in its README, fixed 01:05 11-17). [x] Read 10:36 11-17 (`visitlen_read.txt`): **(c) unresolved**.
      The balance is flat after visit 3 (0.126-0.192 over visits 3-12; visit 1 0.132), pooled visits 10-12 0.180
      [0.014, 0.359]: under 0.3 at the point, the interval reaching it, its lower end under visit 1. 11-09's rise to
      0.235 by visit 3 is not repeated (0.168 here). The rule fixes no next step for (c); the user chooses.
    - [x] **Probe the training start `ff_bba_32bbenv21` before any ff3.x training** (user 11-17: "Probe the start
      first", on the reading that the map is solved and training breaks the burial scale). The start is `p57_09`'s
      map and files with ff2.1's burial scale: BBA 0.656 (restores), BBL side check passes, Peng BBA/BBL mean TM level
      with ff2.1, TM4 `p57_09`'s 0.773. Measure one unupdated step of the training worker there, the native-contrast
      and DSE parts kept apart per protein, for the burial scale, the H-bond groups and the map depths, and their
      balance weights; the rule fixed in the probe's README before any data. ff3.x training (every parameter jointly,
      lambda 0.3, the map inside the DSE) from this start only if the probe finds the push small, and only after
      asking. `checks/startprobe_20261117/` (rule in its README, fixed 12:00 11-17): `ff33_sisarw57`'s worker, one
      unupdated step from the native on minibatch 0 (57 proteins); the scale's push at 0.3 decides: (a) not resolved:
      train, asked first; (b) it lowers the scale, as the control's did, or (c) raises it: reported, no training.
      Static check passed 12:00; submitted 12:01. Read 18:14 11-17 (`probe_read.txt`, findings 1.42): **(a)**, push
      -0.72 [-2.03, +0.64], lambda* 0.363 [0.254, 0.522]; `dhb` pushed. Training from here is proposed to the user,
      not started; the user reads Peng's trainer first (next item).
    - [ ] **ff3.x training from `ff_bba_32bbenv21`: `ff3x_bbenv21`** (user 11-17: "Build and start tonight",
      after the probe's (a)). `ff33_sisarw57`'s trainer (`4aa5c842`; its worker unchanged, the one the probe ran:
      the SI's SARW on ff2.1's map, the map's depths in the DSE with the exact derivative, the native-basin wall
      (11-02), persistent free chains (11-06), the SARW at the previous visit's Tm, the side-chain rate restored)
      with the run settings of the ff3.x definition: 24 proteins a step in 19 batches, 76 steps (4 epochs), lambda
      0.3 throughout. Start: `32bbenv21`'s files (every group trained), the map depths `ff32_pcd57`'s round-10
      offsets (`p57_09`'s map, `rama_round_00.dat` md5-equal to `99496a83`), Adam fresh. About 8,000 CPU-h. Checks
      before submission, no allocation: the code differs from `4aa5c842` only in those settings; the expanded
      start files equal `32bbenv21`'s; the depth state equals `pcd57`'s. BBA, BBL and TM4 on its checkpoints
      (rules fixed before they are read); Peng's trainer read tomorrow may stop or change it.
      - [x] Built and checked 20:20-20:23 11-17, no allocation (`checks/ff3x_bbenv21_20261117/`, `build_ff3x.log`):
        driver `331eab3d` = `4aa5c842` but the four settings and two docstring bullets; 19 minibatches of 24;
        `seed_start.py` (`78c494e7`): `rama_round_00.dat` md5 `99496a83`, depth state equal to `pcd57`'s (masks and
        held-out set exact, native sites to summation rounding), start files equal `32bbenv21`'s (float tables to
        float64 rounding through the trainer's packing, 4.7e-16 at most), every group but `bbenve` equal to `pcd57`
        step 80, `bbenve` -0.3014; `--test-only` passed.
      - [ ] Training: first link 50253704 R from 00:54 11-18, successor 50264359 PD (remote_jobs.md job table).
        Steps 0-25 healthy by 14:18 11-18. The backbone burial scale weakens steadily from ff2.1's -0.3014: -0.2743
        after step 10, -0.2648 after 18, -0.2101 after 25, toward the redos' -0.017 to -0.131 that lost BBA and BBL
        (findings 1.44). It goes on (item 30's verdict (b)). **Success criterion** (user 01:16 11-19, who calls this
        run ff3.3: "As long as the ff3.3 is outperforming ff2.1 in accuracy, while keep BBA, BBL, and TM4 stable, I
        don't care too much about the cliff drop"; the user assumes Peng tried lambdas and kept the best). Checkpoint
        panels approved by the user 10:55 11-19 ("proceed"), on epochs 0-2 (steps 19, 38, 57); the rule is in
        `checks/ff3x_bbenv21_20261117/README.md`, "Checkpoint rule", fixed before any panel ran. Per checkpoint
        `x3_EE` (epoch EE's last step): the 44-domain panel and its read against `ff21_released_tr`; force field
        `ff_3.3_x3_EE` staged in both trees; BBA and BBL Peng native arms against the start's (`ff_bba_32bbenv21`);
        glpG TM4 block 1.
        - [x] Rule written into the README 11:05 11-19, then `submit_ckpt.sh 00` and `01` 11:07 (`--test-only` passed;
          jobs in remote_jobs.md). Both extracts carry the link log's burial scale (-0.2648, -0.1919), and every file
          differs from the start's.
        - [x] `submit_ckpt.sh 02` 12:51 11-19 (scale -0.1866).
        - [x] Test 1 (44-domain panel against released ff2.1) read 12:08-18:49 11-19: **fails for `x3_00`, `x3_01`,
          `x3_02` and `x3_s62`**, mean TM 0.628, 0.630, 0.641, 0.655 against 0.682 (-0.054, -0.052, -0.041, -0.027, each
          interval wholly below 0), Ca-RMSD 0.2-0.5 A worse. The loss is the size of item 30's cliff and narrows with
          the steps.
        - [x] Step 62's checkpoint added (user 17:40 11-19, "Add a checkpoint"), after the burial scale reached -0.1253,
          inside the range of the redos that lost BBA and BBL: `x3_s62`, the same four tests, `submit_ckpt.sh s62`
          17:46 (the script now takes `sNN` for step NN; mapping checked against the three epoch-end extracts).
        - [ ] Tests 2-4 by the rule: arms at their target (about 20-30 h), TM4 at block 1's end (about 35 h).
        - [x] Training complete 03:06 11-20 (step 75, 24 of 24, burial scale -0.1918, Rama round 4). Step 76's
          checkpoint `x3_03` submitted 03:07 by `submit_ckpt.sh 03` (user 02:47 11-20: "yes. submit the validation
          once training is complete"). **Test 1 fails** (`x3_read_03.txt` 04:09): mean TM 0.648 against 0.682, -0.034
          [-0.045, -0.023], 36 of 44 lower, Ca-RMSD +0.25 [+0.12, +0.38] A. Over the run 0.628, 0.630, 0.641, 0.655,
          0.648 (steps 18, 37, 56, 62, 75): no checkpoint beats released ff2.1; the last two agree within their
          intervals. Tests 2-4 as above.
    - [x] **Read Peng's FF2 trainer in his midway directory** (user 11-17: access approved 11-18, "We can work on
      these tomorrow"; findings 1.42 "Peng on the DSE"). Read 11-18 (findings 9x;
      `checks/peng_home_20261118/`): one DSE trainer survives, `upside-t2.00/test/ConDiv.py` (2020-12-11), three
      months after ff2.0, the port's parent. The DSE's two sets are ours, and so are the NSE and the 76-step budget.
      It differs in the DSE weights (0.4, and 0.8 on bbenve, rot and hb, against our 0.3), the SARW (half the
      side-chain burial; hottest rung, unreweighted; random start), the rates (bbenve 0.01 against 0.025, dhb
      frozen), swaps (the restrained replica out) and 4000 tu. Reported to the user 11-18; `ff3x_bbenv21` runs on
      unchanged until the user decides.
25. [ ] **ff3.3 redone with the Rama map under the DSE: `ff33_dsemap57`** (user 11-13: "We should allow rama map in
    the DSE" (findings 10.63); "start from ff3.2, where we trained all terms with lambda=0"; "there is a point in ff3.3
    that we trained everyterms on lambda=0, then slowly increase lambda. start from there. I think the bug is the
    lambda on rama map"; "restore the published rate. remove backbone angle restraint, and fix the temperature
    mismatch"). Glycine-only depths are out, ff3.0 having tried them (10.64). `checks/ff33_dsemap_20261113/`, README.
    - The run: ff3.3's start (ff32_pcd57 step 80) and schedule (lambda 0.1/0.2/0.3 over epochs 10-19, 57 a step,
      persistent chains, contact wall), with four changes: the depths take lambda (p_unfolded - p_SARW) beside the
      NSE's gap, gradient only; the SARW at the previous visit's Tm estimate (median 1.023 over the 456, range
      0.911-1.084, against ff3.3's 1.1) and reweighted exactly to the unfolded rungs for every DSE field; no phi/psi
      springs in the native replica; the side-chain rate the port's (0.0125 -> 0.125).
    - [x] Built 10:44 11-13 (`build_dsemap.log`; driver `09326abe`, rama_basin `d27674c6`); static tests pass
      (`static_test.log`: NSE path bitwise ff3.2's, weight-0 DSE rows change nothing, weight-lambda rows scale the
      gradient, reweighting exact on Gaussian energies); stub of after_training passes (`stub_after.log`); first link
      `--test-only` 798 CPUs.
    - [x] Schedule (user 11-13: "run a few steps more from lambda=0, as we changed training setting, then we transit
      to lambda=0.1, to 0.2, then to 0.3, like we did"): lambda 0 in epochs 10-11, then 0.1/0.2/0.3 over 12-14/15-17/
      18-21, to step 176. Driver and after_training replaced in the unrun build (`update_schedule.log`, driver
      `31f7f8f1`; the rebuild's delete was refused by the safety check), all checks passed again.
    - [ ] First link 50156016 R 11:00 11-13 (steps 80-96). Panels `m33_10`-`m33_21`, two a link; `m33_10`/`m33_11`
      show the new settings at lambda 0 against `p57_09`; at step 176 early stopping on the panels (item 23's rule),
      ff3.3's `r33_EE` the comparison at equal lambda stages; then validation.
    - [x] **Audit 11-14 (user: "check if the DSE is properly fixed, and if there are other bugs"; findings 10.65).**
      The code does what this item asked. The design is wrong: the SARW reads the trained map, so the DSE's reference
      moves with the depths, and their DSE rows push without a gradient behind them. Measured: beta and pPII depths
      -0.20 and -0.22 by round 17, against ff3.3's +0.09 and +0.11. Fixed in item 26. The run stops at step 144
      (`after_training.sbatch` END_STEP 144, backup `.bak_pre_stop144_20261114`), after its panels `m33_16`, `m33_17`.
26. [ ] **ff3.3's DSE part redone with the SARW on ff2.1's map: `ff33_sarwfix57`** (user 11-14: "fix them and re-do
    the ff3.3 DSE training part"; findings 10.65). `checks/ff33_sarwfix_20261114/`, README.
    - The run: item 25's run resumed at its step 96, the end of its lambda-0 epochs 10-11 (the SARW acts only through
      the DSE, so nothing changes at lambda 0), with lambda 0.1/0.2/0.3 over epochs 12-14/15-17/18-21 to step 176 and
      every other setting item 25's. Two changes: the SARW replica's config is written from ff2.1's own `rama.dat`
      (`996a607b`, FF2's reference); and the depths' DSE rows, now a true contrast, take their curvature
      lambda (T0/T_u) Cov_unfolded. The sheet's missing DSE and the SARW's backbone burial stay as the ConDiv tree's port had
      them (10.62; the backbone term is the port's, not FF2's: findings 10.65).
    - [x] Built and checked 20:25 11-14: `build_sarwfix.log` (driver `72504bab`, rama_basin `b1a6c85a`, checkpoint
      moved with 1,836 strings, solver and parameters equal); `static_test.log` ALL PASSED (the worker's SARW config is
      ff2.1's map with the five scaled arrays, the NSE path bitwise item 25's, the curvature a Newton step of the
      stated objective); `stub_after.log`; `--test-only`.
    - [x] Training, stopped at step 128 (below): link 50191658 (steps 96-112) 20:22 11-14 to 04:57 11-15, no error
      line; link 50197041 (112-128) 04:58 to a node failure at 13:01 in step 128, redone from step 127's checkpoint by
      its insurance successor 50197042 (13:01-13:31, every file of the step its own, DSE target 57 of 57). Panels `s33_12`-`s33_21`, two a link, against
      released ff2.1, `p57_09`, `r33_(EE-2)` and item 25's `m33_EE` (the fix alone, epochs 12-17). At step 176,
      early stopping on the panels (item 23's rule); then validation.
    - **Watch rule** (user 11-14: "keep monitor the training, and let me know if it is still wrong"). Fixed 20:40
      11-14, before any `s33` data, calibrated on item 25's run paired by proteins
      (`checks/ff33_sarwfix_20261114/monitor_redo_calibration.txt`, `monitor_sarwfix.py`). Reported at once when a
      check fails, and at each panel:
      1. Health, every step: no error line or failed worker in the link's log; the chain goes on to 176; a DSE
         target from at least 50 of 57 proteins; the SARW's reweighting ESS median at least 100 of 400 frames.
      2. The fix: the SARW's alpha_R population, paired with epoch 12 on the same proteins, moves by at most 0.015 in
         any epoch (item 25's run: -0.027 at epoch 13 to -0.049 at epoch 17). More means the reference still moves.
      3. Each panel `s33_EE` is still wrong if its mean TM shows no resolved gain over the flawed run (the 95%
         interval of `s33_EE - m33_EE` reaches 0; from epoch 18, `r33_(EE-2)` in its place) and a resolved loss
         against ff3.2 (the interval of `s33_EE - p57_09` under 0). The unfolded shift and the gaps are reported
         beside and decide nothing.
    - Watch at step 112 (05:25 11-15; `checks/ff33_sarwfix_20261114/monitor_sarwfix_e13.txt`): health passes (no
      error line, DSE target 56-57 of 57, ESS median 152-361). Check 2, epoch 13: the SARW's alpha_R -0.0148 against
      epoch 12 on the same proteins (95% [-0.0162, -0.0132] over 455 protein pairs), inside 0.015 at the point, item
      25's -0.0268; by minibatch -0.020 to -0.016 (0-4), -0.008 to -0.007 (5-7). The mover is `bbenve`, the backbone
      burial scale the SARW keeps as FF2's code (findings 10.65), still falling (0.243 at step 96, about -0.01 at
      112). The check is cumulative from epoch 12, so epoch 14 decides more. Reported to the user; the run goes on
      unless the user stops it.
    - **Check 2 fails at epoch 14** (07:05 11-15, steps 113-115; `monitor_sarwfix_e14_mb0-2.txt`): the SARW's alpha_R
      against epoch 12, mb 0-2, -0.0254 [-0.0277, -0.0229] over 170 protein pairs (epoch 13 on the same minibatches
      -0.0202; item 25's run -0.039 from the step means). `bbenve` -0.031 at step 115 (0.225 at step 97, -0.013 at
      112), falling more slowly each epoch. Health passes (DSE target 57 of 57, ESS median 350-357). The reference
      still moves, about 35% less than item 25's; the cause is `bbenve` by correlation only (findings 10.65).
      Reported to the user; the run goes on unless the user decides otherwise. Epoch 14's full mean -0.0179; the
      local controlled test (findings 10.65) shows the SARW follows `bbenve` causally (98% of the drift).
    - Check 3, panels read 06:05 11-15 (`checks/early_stop_20261111/tm_s33_<EE>.txt`): `s33_12` mean TM 0.675, minus
      `m33_12` -0.002 [-0.010, +0.006], minus `p57_09` -0.023 [-0.036, -0.011]; `s33_13` 0.685, minus `m33_13` +0.005
      [-0.002, +0.013] (CA-RMSD -0.076 [-0.150, -0.004] A), minus `p57_09` -0.013 [-0.023, -0.003], minus `r33_11`
      -0.002 [-0.011, +0.008]. Both still wrong by the rule, after 8 and 16 steps of the fix. Beside: unfolded shift
      +4.71, +4.73 E_up (`m33` +2.97, +3.89), loose gap -10.33, -8.76 (`m33` -9.77, -9.35). Reported to the user.
    - Check 3, panels `s33_14`, `s33_15` read 14:40 11-15: `s33_14` mean TM 0.694, minus `m33_14` +0.005 [-0.003,
      +0.014], minus `p57_09` -0.004 [-0.014, +0.006], minus released ff2.1 +0.012 [+0.002, +0.023]: not wrong by the
      rule (no resolved loss against `p57_09`), the first `s33` panel so. `s33_15` 0.674, minus `m33_15` -0.004
      [-0.013, +0.005], minus `p57_09` -0.024 [-0.038, -0.010], minus `r33_13` +0.001 [-0.011, +0.012]: still wrong.
      `s33_EE - m33_EE` stays within +-0.005 at all four epochs, smaller than the epoch-to-epoch change both runs share
      (-0.020 from 14 to 15 here, -0.011 in `m33`). Beside: unfolded shift +9.34, -5.63 E_up (0 and 16 of 16
      negative; `m33` +8.40, -7.47, so the flip at epoch 15, lambda 0.2, is common to both runs), loose gap -9.12,
      -12.74 (`m33` -8.62, -10.52). Check 2 at epoch 15, all 8 minibatches: -0.0217 (`monitor_sarwfix_final128.txt`).
    - Stopped at step 128 for item 27 (user 11-15, "fix the bug and re-run ff3.3 lambda training"): the run-dir
      `after_training.sbatch`'s END_STEP set to 128; its after job (13:33) panelled `s33_14`, `s33_15` and stopped.
      Resumable from its step-128 checkpoint.
27. [x] **ff3.3's lambda part redone with the depths' exact derivative: `ff33_depthgrad57`** (user 11-15, "fix the
    bug and re-run ff3.3 lambda training"; findings 10.66). `checks/ff33_depthgrad_20261115/`, README.
    - The bug (audit 11-15): `rama_basin` takes a residue's dV/dc on a coil map's basin depth as a fixed share (1/2,
      or 1 at a terminus) times the basin weight w_b. The engine's map is a mixture, left with right coil map and coil
      with sheet, so the derivative is R_coil(x) r_slot(x) (w_b(x) - <w_b>_map), the coil and slot responsibilities
      varying over (phi, psi). Measured on ff2.1's library at T0: the coil share is 1.00 in alpha_R and alpha_L, 0.62
      in beta (10-90% 0.44-0.80), 0.89 in pPII, so every depth row (NSE and DSE) overstates beta about 1.6-fold and
      the <w_b> term does not cancel. It shifts the update's fixed point, not only its step; ETA cannot absorb it.
      Every ff3.x run with trainable depths has it.
    - The fix (`rama_basin_depthgrad.py`, `ConDiv_depthgrad57.py` on `b1a6c85a` and `72504bab`): the worker forms,
      per residue, the exact derivative grids of its Ramachandran potential on its two maps' six depths, from the
      round's library and the step's sheet energies, evaluates them at every frame with the engine's own periodic
      cubic spline, and records per ensemble the first moments (NSE free minus native, DSE unfolded minus SARW) and
      the covariances the curvature uses (NSE at the free/native mixture, DSE at the unfolded ensemble). The update
      keeps its form with these per-residue features in place of share times w_b; with share times an indicator it
      reduces to the old one. Kept: everything else of `ff33_sarwfix57` (SARW on ff2.1's map; the SARW's backbone
      burial term, kept on the wrong premise that FF2 keeps it (the SI, master and 3.14 A193 remove it; findings
      10.65); `envw`'s missing backbone derivative and the sheet's missing DSE, findings 10.62, 10.66).
    - [x] Checks 10:24-10:35 11-15 (`checks/ff33_depthgrad_20261115/`): `build_depthgrad.log` (driver `8cc32b48`,
      rama_basin `d24d3dca`, after_training `1e2d819e`, the step-96 checkpoint moved with 1,836 strings);
      `static_test.log` ALL PASSED on 1x91 and the round-12 library: reconstruction 1.4e-6 against the worker's config
      and 1.5e-6 against `read_weighted_maps` over minibatch 0 (10 with cis-proline), analytic derivative against a
      central difference 2.6e-8, spline against the engine's Rama energy 9.8e-7 relative, an engine central
      difference within float32 rounding (5e-4 relative); old-style features reproduce `b1a6c85a`'s gradient and
      record exactly and its Newton step to 8e-6 (float32 curvature); weight-0 DSE rows bitwise; a synthetic
      general-feature problem converges to the stated stationary point. One full worker step locally on 2xf6
      (`local_worker_2xf6.log`): exact against old gaps by basin, NSE beta +0.52 against +0.60, DSE beta -3.81 against
      -5.10, alpha_R within 1-9%; curvature blocks PSD. `stub_after.log`, `--test-only`.
    - Code review 11-15 (independent; `scratchpad/review_dg/`): no defect in the derivative or the update; an
      end-to-end check through `write_library`, `read_weighted_maps` and the centring on a sequence with cis-proline
      central and neighbour, PRO neighbours, both termini and shared maps agrees to float32. Read with care: the
      round log's map-level gap now counts one per read where the old counted the share (1/2 interior), so
      `rama_rounds.txt`'s train and held-out gap columns fall about 2x at round 13 without a physical change; compare
      rounds on `held_left` (a ratio) only. Checkpoints carry the round's 12 x 12 blocks, about 64 MB at an epoch's
      end, about 2.4 GB over the run. The curvature is Gauss-Newton (it drops <dD/dc>, which the exact features
      have), and the docstring's DSE objective holds to first order; both bear on the step, not the fixed point.
    - Optimizer and bookkeeping review 11-15 (independent; `scratchpad/opt_audit/`): Adam (moments, bias correction,
      rates, rate-0 freezing), the lookahead (zero), the contrast sum, `d_obj` against finite differences,
      `hb_split`/`hb_join`, restart (the state reloaded from bytes every step), step counting, `previous_visit`, the
      lambda schedule and the once-per-epoch depth round are correct. Departures it lists are FF2's or recorded:
      `envw`'s missing backbone derivative (findings 3.14, 10.66), the sheet's missing DSE, frozen side-chain
      placements, the regulariser at 24/57 of its relative weight. Documentation only: the driver's docstring
      describes depth modes 'all'/'data' where the run is 'pooled' (1442 deviations at 0.2, 75 shared at 0.5). Low
      risk: an in-place checkpoint write killed mid-write stops the chain loudly; a kill between the round update and
      the checkpoint repeats that round's `rama_rounds.txt` line.
    - [x] Training: links 50200771 (steps 96-112) and 50203249 (112-128, 19:13-03:45 11-16); stopped at 128 as planned
      (after job 50204231, `training budget reached; stopped`).
    - Watch at step 112 (panels landed 20:12 11-15, read 23:10; `tm_g33_<EE>.txt`, `peng_full_g33_<EE>.txt`,
      `decomp2_g33_<EE>.txt`): health passes (no error line, DSE target 56-57 of 57, ESS median 124-366). Check 2:
      `g33_12` mean TM 0.681, minus `s33_12` +0.006 [-0.000, +0.012], minus `p57_09` -0.017 [-0.028, -0.006]: still
      wrong by the rule (at the edge). `g33_13` 0.692, minus `s33_13` +0.007 [-0.001, +0.015], minus `p57_09` -0.006
      [-0.016, +0.004], so not still wrong; minus `m33_13` +0.012 [+0.004, +0.020], minus ff2.1 +0.010 [-0.001,
      +0.021] (TM > 0.5 0.935 against 0.891, resolved; CA-RMSD -0.17 [-0.34, -0.03] A). Beside: unfolded shift +3.87
      and +4.43 E_up, negative on 1 of 16 at both; loose gap (all blocks) -9.51 and -9.32 (`s33` -10.33, -8.76); the
      SARW against epoch 12 -0.0158 (epoch 13) and -0.0200 (epoch 14, 7 steps), with `bbenve` 0.243 -> 0.060 (end of
      12) -> -0.026 (13) -> -0.047 (step 119), slowing; the SARW's alpha_R 0.298 -> 0.266 as the term's scale nears 0.
    - Watch at step 128 (panels landed 04:34-04:45 11-16, read 08:00): health passes at every step (no error line, DSE
      target 57 of 57 after step 97). `g33_14` 0.694, minus `s33_14` -0.000 [-0.009, +0.008], minus `p57_09` -0.004
      [-0.013, +0.005]: not still wrong. `g33_15` (lambda 0.2) 0.671, minus `s33_15` -0.003 [-0.013, +0.007], minus
      `p57_09` -0.027 [-0.036, -0.018], minus released ff2.1 -0.011 [-0.020, -0.001]: still wrong, and below ff2.1.
      Unfolded shift +9.42 then -5.47 E_up (negative on 1, then 16 of 16; `s33_15` -5.63, 16 of 16); loose gap -9.23,
      -13.54 (`s33` -9.12, -12.74). `bbenve` -0.050 -> -0.131 over epoch 15; the SARW against epoch 12 -0.0189 at
      epoch 14; Rg against ff32_pcd57 epoch 9 at T 1.1: 1.009, 1.055, 1.106, 1.159 (epochs 12-15).
    - Result: the exact depth derivative changes no panel. `g33_EE - s33_EE` mean TM +0.006, +0.007, -0.000, -0.003
      over epochs 12-15, none resolved, and epoch 15 flips the unfolded shift as `s33_15` did. The bug was real
      (findings 10.66) but is not what drives the lambda-0.2 flip or the TM loss. `g33_12`-`g33_15` remain
      `ff33_sisarw57`'s control.
    - The run: `ff33_dsemap57`'s step-96 checkpoint (as item 26), lambda 0.1/0.2/0.3 over epochs 12-14/15-17/18-21 to
      step 176, 16-step links. Panels `g33_EE` against released ff2.1, `p57_09`, `r33_(EE-2)`, `m33_EE` and
      `s33_EE` (the comparison that isolates this fix, epochs 12-15). At 176, item 23's rule over the lambda-0.3
      epochs only, `g33_18`-`g33_21`, as `es_r33` did (user 11-11: "a trained ff with lambda=0.3").
    - Panel review 11-15 (independent read of `extract_ff.py`, `panel.py`, `tm_one.sbatch`, `select_epoch.py`): the
      panel simulates the checkpoint's own files (the run's `expand_param`, depths of round EE+1 with epoch EE's
      parameters, workers' `param` exactly since `update_for_d_obj` is zero) with the training's config options; no
      panel domain shares a PDB id with the 456 training proteins. Two limits: every panel runs dt 0.015, not training's
      0.009 (uniform across all compared panels; ff2.1 0.682 against 0.681), and the 95% intervals resample domains
      only, so one epoch against one epoch cannot resolve less than the run's epoch-to-epoch scatter (`m33_12`-`17`
      0.672-0.689).
    - Watch rule, fixed before any `g33` data: (1) health as item 26; (2) each panel `g33_EE` is still wrong if its
      mean TM shows no resolved gain over `s33_EE` (from epoch 16, `m33_EE`; from 18, `r33_(EE-2)`) and a resolved
      loss against `p57_09`; (3) reported beside, deciding nothing: the SARW drift of item 26's check 2 (it cannot
      pass while the SARW keeps FF2's trained backbone term), the depths' basin means, unfolded shift and gaps.
28. [ ] **Which parameter block turns the unfolded shift at lambda 0.2** (user 11-15, "Test it", on the lead that the
    published side-chain rate, rot 0.0125 -> 0.125 in item 25 and after, drives the damage). At the first lambda-0.2
    epoch every DSE run flips its unfolded shift negative on all 16 Peng proteins (`s33` +4.73 -> -5.63, `m33` +3.89 ->
    -7.47 from epoch 13 to 15; ff3.3 `r33` +4.73 -> -5.79 from 11 to 13, at the old rate 0.0125) and loses TM; the
    loose gap's side-chain pair part is about 4x ff3.3's in `m33`/`s33`. No allocation: the Mac's copy of the training
    tree (all 107 engine and py files md5-equal to `$P`), `scratchpad/sc_block_20261115/`.
    - Method: `peng_full.py`'s statistic exactly (released ff2.1's Peng REMD frames, 80 per replica; per protein the
      mean over frames of CA-RMSD >= 12 A minus the 50 lowest-RMSD frames), for each pair A -> B (`s33_13` -> `s33_15`,
      `s33_14` -> `s33_15`, `m33_13` -> `m33_15`, `r33_11` -> `r33_13`). Each potential node that differs between the
      two configs is swapped alone (A with B's node, and B with A's), plus the side-chain block jointly (`rotamer`,
      `hbond_coverage`, `hbond_coverage_hydrophobe`); a node's part is the mean of the two directions, with a 95%
      bootstrap over proteins and the remainder against the total shown. Check first: the endpoints reproduce
      `peng_full_<tag>.txt` per protein.
    - Rule, fixed before data: the side-chain lead holds if the side-chain block carries at least half of the change
      in the `s33` and `m33` pairs and at most a quarter in `r33`'s; it is rejected if one non-side-chain node carries
      most of the change in all three runs (that node is the next suspect). This reads energies on fixed frames, a
      proxy; whether a block costs TM needs panels with swapped files (allocation, the user's call).
    - [x] Run 15:45-16:05 11-15 (`summary.txt`, `summary_onset.txt`; copies in `checks/sc_block_20261115/`). Checks:
      every endpoint reproduces `peng_full` within 0.009 E_up per protein, every null swap exact, both directions
      agree and the single nodes sum to the total (remainder 0.00). **The lead is rejected for the lambda-0.2 flip**:
      the backbone burial node `bb_sigmoid_coupling_environment` carries -7.79 of -10.36 (`s33`), -5.85 of -11.36
      (`m33`), -8.05 of -10.52 (`r33`), 16 of 16 proteins each; the side-chain block 13%, 33%, 18%. Its scale
      `bbenve` falls through zero under the DSE: `m33` +0.243 at epoch 11 (lambda 0), +0.062, -0.024, -0.041, -0.121
      at 12-15; `s33` -0.013, -0.048, -0.143 at 13-15; `r33` -0.122, -0.255 at 11, 13 (released ff2.1 -0.301,
      `p57_09` -0.018). The side-chain block swings from epoch to epoch (`s33` +5.0 in epoch 14, -6.40 in 15).
    - Beside, descriptive: at the DSE's onset the side-chain block does carry the change at the published rate:
      `m33_11` -> `m33_12` -42.73, side-chain block -20.80 (49%; `rotamer` -12.29, hydrophobe -8.96), burial -11.12;
      ff3.3's onset at the old rate, `p57_09` -> `r33_11`, -9.78 with the side-chain block -1.27 (13%), burial -6.27.
      The onset is also where the panel's TM falls most (`m33` 0.700 -> 0.677; ff3.3 0.698 -> 0.687 over two
      epochs). Not tested: whether either block costs TM. That needs panels with one file swapped (for example
      `m33_12` with `m33_11`'s `sidechain.h5`, `s33_15` with `s33_13`'s `bb_env.dat`), which use allocation.
29. [x] **ff3.3's lambda part with the SI's SARW: `ff33_sisarw57`** (user 11-15, "Ok. Proceed.", on the
    recommendation that followed findings 10.65's correction). `checks/ff33_sisarw_20261115/`, README.
    - The change: the SARW replica's backbone burial term (`bb_sigmoid_coupling_environment`) is scaled to zero with
      its H-bond, side-chain burial and rotamer pair terms, as the SI ("without H-bonds, side chain and solvation
      terms"), master's `apply_param_scale` and the repo's trainer (findings 3.14 A193, user 10-22 "Follow the SI")
      have it. The port left it, so a positive trained `bbenve` gave the reference a helix and compaction reward and
      the reference moved with `bbenve` (findings 10.65). One statement in `zero_for_sarw`. Every `<dV/da>` is still
      read under the free Hamiltonian, so `bbenve`'s DSE row becomes a contrast against a reference without the term.
    - Everything else `ff33_depthgrad57`'s: the depths' exact derivative, the SARW on ff2.1's map, `ff33_dsemap57`'s
      step-96 checkpoint, lambda 0.1/0.2/0.3 over epochs 12-14/15-17/18-21 to step 176, 16-step links. Panels `b33_EE`.
    - Control: `ff33_depthgrad57` stops at step 128 (its run-dir `after_training.sbatch` END_STEP 176 -> 128 at 17:58
      11-15, backup `.bak_end176`), so `g33_12`-`g33_15` reach epoch 15, the first lambda-0.2 epoch, where every DSE
      run so far flipped its unfolded shift.
    - [x] Checks 18:50-19:00 11-15, no allocation (`checks/ff33_sisarw_20261115/`): `build_sisarw.log` (driver
      `4aa5c842`, rama_basin `d24d3dca`, after_training `5c6c1cb5`). `static_test.log` ALL PASSED: the code differs
      from `ff33_depthgrad57`'s `8cc32b48` by the one statement (AST, docstrings aside); the moved step-96 checkpoint
      equals `ff33_depthgrad57`'s with 1,836 strings renamed; both drivers' workers on 1x91, stopped at `run_upside`,
      write identical native and free configs (every `/input` leaf and attribute, the recorded paths mapped) and SARW
      configs that differ only in the backbone term's scale, 0.243275 against 0; on 13 frames that term is +11.7 to
      +35.6 E_up, the energy linear in the scale to 1.7e-6. `stub_after.log` (panels `b33_EE` against `g33_EE` where
      it exists, stop at 176); `--test-only`. One worker step on the Mac, 2xf6 (`local_worker_sisarw_2xf6.log`):
      every frame finite, DSE ensemble found, ESS 400, curvature PSD; SARW alpha_R 0.327 against 0.345 in
      `ff33_depthgrad57`'s local step (one protein, one sample).
    - [x] Training: first link 50203236 (steps 96-112, 19:01-03:37 11-16), second link 50204222 (112-128, 03:38-12:08),
      stopped at step 130 by the user 14:17 11-16 ("Stop now") after the lead was rejected.
    - Early read, step 97 (19:40 11-15; same 57 proteins and step-96 parameters in both runs, paired by protein): the
      SARW's alpha_R 0.267 against `ff33_depthgrad57`'s 0.298, -0.0305 [-0.0348, -0.0264], 52 of 54 lower (the local
      test's estimate of the term's part, -0.032). But `bbenve`'s summed gradient is unchanged (+481 against +453)
      and so is its step (0.2433 -> 0.2250 against 0.2255): its DSE push comes from the SARW being more exposed than
      the simulated unfolded state, which the term's removal does not change. If it holds, `bbenve` keeps falling
      and `b33_15` flips as well (item 28 puts the flip on `bbenve`). One step; the panels decide.
    - Epoch 12, steps 97-103 (23:10 11-15, paired by protein with `ff33_depthgrad57`'s same steps): this run's SARW
      alpha_R holds at 0.262-0.268 (minibatch means). Its gap to the depthgrad SARW closes from -0.031 to -0.011 as
      that run's `bbenve` falls. The trained parameters follow the depthgrad run: `bbenve` 0.0773 against 0.0744 after
      step 103, the unfolded alpha_R -0.016 at step 97 and -0.008 to +0.004 at steps 98-103, and the depths'
      summed DSE gradient over the epoch aR +406, pPII -260 (depthgrad +396, -257). So far, removing the term changes
      the reference and leaves the training's path almost unchanged. Check 2's first reading, step 105 (epoch 13 mb
      0 against epoch 12 mb 0, 23:55): the SARW -0.0003 (depthgrad's same step about -0.022), the unfolded -0.138
      (depthgrad about -0.151).
    - Watch at step 112 (panels landed 04:25-04:38 11-16, read 08:00): (1) health passes (no error line in either link,
      DSE target 55-57 of 57, ESS median 143-366). (2) The reference passes: the SARW's alpha_R against epoch 12 +0.0022
      (epoch 13) and +0.0036 (epoch 14), against depthgrad's -0.0158 and -0.0189. (3) `b33_12` 0.679, minus `g33_12`
      -0.002 [-0.010, +0.006], minus `p57_09` -0.019 [-0.029, -0.010]; `b33_13` 0.688, minus `g33_13` -0.004 [-0.012,
      +0.004], minus `p57_09` -0.010 [-0.020, +0.001]. (4) Unfolded shift +3.34, +6.07 E_up (negative on 2, 1 of 16);
      loose gap -9.29, -9.19; `bbenve` at the ends of epochs 12-14 0.064, -0.017, -0.035 (depthgrad 0.060, -0.026,
      -0.050); the depths' DSE gradient by basin within 10% of depthgrad's. The decision is `b33_15` against
      `g33_15`, which flipped (16 of 16).
    - Watch at step 128 (panels landed 13:12 11-16): (1) health passes. (2) The reference passes: +0.0042 over epoch
      15's eight minibatches. (3) `b33_15`'s unfolded shift -2.26 E_up, negative on 14 of 16 (`g33_15` -5.47, 16 of
      16): it flips, so **the lead is rejected** by the rule. Mean TM `b33_15` 0.683, minus `g33_15` +0.012 [+0.003,
      +0.022] (a resolved gain), minus `p57_09` -0.015 [-0.024, -0.005], minus released ff2.1 +0.001; `b33_14` 0.691,
      minus `g33_14` -0.003, minus `p57_09` -0.007 [-0.017, +0.002]. (4) `bbenve` -0.035, -0.109 (depthgrad -0.050,
      -0.131); loose gap `b33_15` -11.0 (`g33_15` -13.5). Findings 10.65. The run trains on to 176 by the plan.
    - Rule, fixed before any `b33` data: (1) health as item 26. (2) The reference: item 26's check 2 (the SARW's
      alpha_R against epoch 12 on the same proteins, at most 0.015 in any epoch), which `ff33_depthgrad57` fails
      (-0.019 over epoch 13's first five steps); here it should pass. (3) Each panel `b33_EE` against `g33_EE` (the
      comparison that isolates this change, epochs 12-15), then `p57_09` and released ff2.1. The lead (the SARW's
      backbone term drives the lambda-0.2 flip and the TM loss) is supported if `b33_15`'s unfolded shift is not
      negative on most of Peng's 16 proteins while `g33_15`'s is, and `b33_15 - g33_15` mean TM is not a resolved
      loss; it is rejected if `b33_15` flips as `g33_15` does. (4) Beside, deciding nothing: `bbenve`, the depths'
      basin means, the gaps. At 176, item 23's rule over `b33_18`-`b33_21`.
30. [x] **ff2.1 continued by Peng's own trainer: `ff21_peng`** (user 11-18: "check Peng's setting on ff2.1 continued
    training, to see if it still cliff down on a further training"; findings 9x). Peng's December 2020 file
    (`checks/peng_home_20261118/src/ConDiv_t2.00_20201211.py`, `b8be5fc4`) run on his Python 2 (Anaconda2-2019.10)
    and his `upside-v1.96` py and binary, frozen into `checks/peng_ff21_20261118/`. Four changes only:
    `minibatch_size` 12 to 24 (his run script's 24 and 76 steps), `rp_path` to the frozen copy, the rama paths to our
    md5-equal files, and srun's `--slurmd-debug=0` removed (a log level, root-only on Slurm 23.02). Start: released ff2.1 (the control's `init_param`) plus upside-ff2.0's all-zero `mid_nc.h5`,
    which his loader needs (rate 0). The rest is his: per-group lambda 0.4 / 0.8, SARW at half the side-chain burial
    on the hottest rung, 4000 tu at dt 0.015, his rates, swaps and reweighting, and the DSE-dropping rule (his code
    under measurement; its firings counted from `Energy.pkl`). 456 proteins, 24 a step, one epoch a link, 76 steps;
    panels `pg_00`-`pg_03` (44 domains, dt 0.015) and reads `pg_read_EE.txt` as `tm_jl01.sbatch`.
    - **Rule, fixed 11-18 before any data** (mean TM on the 44 domains, paired 95% interval; `pg_00` is step 19):
      (a) no cliff: `pg_00` against `ff21_released_tr` not wholly under 0, so Peng's setting holds ff2.1 through
      FF2's first epoch and the cliff lies in where ours departs from his; (b) cliff: wholly under 0, and against
      `c9_00_tr` not wholly above 0, so the settings do not explain it; (c) partial: wholly under released ff2.1
      and wholly above `c9_00_tr`. `pg_01`-`pg_03` read the same way as a trajectory, deciding nothing beyond
      (a)-(c). Beside: folded fraction, the scale and H-bond energies, workers 24 of 24, the rule's firings.
    - Feeds the user's decision on `ff3x_bbenv21` (item 24): under (a), bisect the departures (SARW burial,
      per-group lambda, the bbenve rate first) before proposing a restart from `ff_bba_32bbenv21`; under (b) or (c)
      it goes on and its own checkpoint reads decide. It runs unchanged meanwhile.
    - [x] Built 12:05 11-18 (`build_peng.log`; 19 minibatches of 24, none excluded); static check: every group equal
      to ff2.1, the side-chain tables within 8e-5 through his pack/unpack. Smoke 50276631 (2 proteins, 800 tu):
      15 finite fields each; the SARW config's side-chain burial scale 0.500 of the free one's, H-bond, backbone
      burial, coverage, hydrophobe and rotamer 0, rama 1. The link's epoch-end submissions tested with a fake sbatch.
    - [ ] First link 50276643 (12:17 11-18) cancelled at 13:18: its step 2 ran on 7 of 24 workers, Slurm refusing 17
      launches ("Job credential expired"), which Peng's code skips. Restarted from step 1 as 50276901 (R from 13:18)
      with `bin/srun` first on PATH, retrying a failed launch only (a worker that ran and failed stays failed), and
      each link running to the next epoch end. Steps 0-6 done by 14:18, 24 of 24 each, 640-731 s a step; the
      scale -0.3014 to -0.3449 after step 6 (our control's `c9_00` reached -0.404). Epoch 0 ended 16:35 (steps 0-18 at 24 of 24, the
      scale -0.3914); its panel `pg_00` ran 20:33 to before 21:18 and `pg_read_00.txt` was DONE 22:00
      11-18 (verdict below).
    - **Purpose** (user 11-18 16:20): "we care about finding the source of 'cliff down' of accuracy for first step
      after ff2.1. Once we find that, we can resolve the issue in current ff3.3 trainer, even if that means we start
      using Peng's trainer and debug it and re-run everything." Adopting Peng's trainer is open; its defects (below,
      and 9x's estimator details) would then be fixed as deliberate departures, each checked not to bring the cliff.
    - [ ] 16:10 11-18: steps 1-15 at 24 of 24, the scale -0.3834. Three random-chain starts stuck hot (KE/1.5kT about
      100), two of them the SARW with the DSE kept by Peng's guard (1wol step 6, 4exo step 14; findings 9x). Their
      weight in epoch 0 is small: 1wol inside its step's spread on every group, 4exo the step's largest bbenve contrast
      (27% of step 14's sum, toward a weaker scale; the scale moved 0.001 that step against 0.003-0.006 around it). So
      `pg_00` is read as Peng's setting, with this named if the verdict lies near a boundary. Localizing the stuck
      chain (4exo's worker at its seed, files kept) matters only if his trainer is adopted.
    - [x] **Verdict (b), cliff** (`pg_read_00.txt`, DONE 22:00 11-18; findings 9x): `pg_00` minus `ff21_released_tr`
      mean TM -0.040 [-0.054, -0.027], wholly under 0; minus `c9_00_tr` -0.002 [-0.014, +0.012], not wholly above 0.
      Not near a boundary. Peng's trainer at his settings cliffs as ours does, so the cliff lies in what both share, run
      from released ff2.1; which shared element is not measured. By this item's rule `ff3x_bbenv21` goes on and its
      own checkpoint reads decide (item 24). The chain continues unchanged: `pg_01`-`pg_03` are read as a trajectory.
      The next step toward the source is the user's.
    - User 01:16 11-19: "I would assume Peng was trying out lambda and picked a best result ... I don't care too much
      about the cliff drop". The search for the cliff's source stops; `ff3x_bbenv21` is judged by item 24's success
      criterion. The user then cancelled the chain ("cancel Peng's chain"): link 50277873 stopped 01:20 11-19 in step
      35, before epoch 1's end, so no `pg_01`; 32.3 G of its run files freed (manifest in `checks/peng_ff21_20261118/`).
      Item closed with verdict (b).
31. [ ] **A second ff3.3 line at Peng's training settings: `ff3p_bbenv21`** (user 11-19 evening: "do another line of
    training, use Peng's original settings (steps and others), and start from ff3.2 where it makes BBA, BBL and TM4
    correct"; then "Make rama map trainable, and script should based on our version, but training setting should be
    the same as Peng's"; submit once the checks pass; all four checkpoint tests at every epoch end). Runs beside
    `ff3x_bbenv21` (item 24), which goes on unchanged. `checks/ff3p_bbenv21_20261119/` (README), run
    `$P/training/ff3p_bbenv21/`, checkpoint tags `xp_EE`.
    - Trainer: `ff3x_bbenv21`'s `ConDiv.py` (`331eab3d`), the Rama depths trainable as there. Start the same:
      `ff_bba_32bbenv21`'s files, `seed_start.py` putting `p57_09`'s depths in the initial checkpoint, Adam fresh.
    - Peng's settings (his `ConDiv_t2.00_20201211.py`, findings 9x): DSE weight 0.4 a group and 0.8 on `bbenve`,
      `rot`, `hb`, `dhb`; his learning rates (`envs` 0.01, `bbenve` 0.02, `rot` 0.50, `dhb` 0, the rest equal, times
      0.5); his side-chain regulariser scale (`n_prot` x 0.01, 100 times ours; not in 9x's list, found 11-19); 4000 tu
      a step; his ladder 0.85(1 + (150/N)^0.05 0.014 k)^2 per protein; the native replica on an elastic network at 1/3^2;
      free replicas from the native every visit; minibatches re-dealt every epoch; swaps among the 12 free replicas;
      the SARW at the hottest rung with half the side-chain burial (H-bond, backbone burial, coverage, hydrophobe,
      rotamer pairs off); 24 a step, 76 steps.
    - Kept from ours, each a measured defect or a forbidden guard in his: dt 0.009 (at 0.015 our engine ran 1-2% hot
      and destroyed 0.14% of replicas, findings 1.21); exact reweighting, the SARW's included, to the unfolded rungs (his
      exponent wrong, his dE -200 clamp); no DSE-dropping guard; the SARW from the native (his random starts stuck
      hot in 4 of 1,440, 9x); the SARW on ff2.1's map. The depths' DSE rows take 0.4, his default group weight.
    - [x] Build and checks, login node (README there): `ConDiv.py` `7b6ca523`, its diff against `331eab3d` only these
      changes; `initialize` (456, 19 of 24, 46 held out); `seed_start.py` asserts; `check_configs.py` passed (ladder,
      elastic network at rest at the native, SARW scales and map, native starts, swap sets, weights, rates,
      regulariser); a two-step sandbox with Slurm off the PATH passed through an epoch end; `--test-only` passed. The
      first build's restraint call was wrong (`upside_config` has none; `advanced_config` as `ff21_ctrl_dt009`), fixed
      and rebuilt. Submitted 21:25 11-19, first link 50281597 (`remote_jobs.md`).
    - [ ] Checkpoint tests at each epoch end by `ff3x_bbenv21`'s README rule, all four, tags `xp_00`-`xp_03`,
      submitted by the watch. `xp_00` (step 18, burial scale -0.3708) submitted 02:41 11-20; **test 1 fails** like
      `x3_00` (`xp_read_00.txt` 04:04): mean TM 0.632 against 0.682, -0.050 [-0.063, -0.038], 40 of 44 lower, Ca-RMSD
      +0.41 [+0.27, +0.55] A (`x3_00` -0.054 [-0.066, -0.043]). Peng's settings give the same epoch-0 drop. `xp_01` (step 37,
      -0.3562) submitted 07:33 11-20; **test 1 fails** (`xp_read_01.txt` 08:56): 0.643, -0.039 [-0.051, -0.027], 39 of 44
      lower, Ca-RMSD +0.29 [+0.15, +0.43] A, against `x3_01`'s -0.052 at the same epoch. `xp_02` (step 56, -0.3590)
      submitted 11:46 11-20; **test 1 fails** (`xp_read_02.txt` 12:47): 0.634, -0.048 [-0.062, -0.035], 41 of 44 lower,
      Ca-RMSD +0.47 [+0.25, +0.73] A. Over epochs 0-2: -0.050, -0.039, -0.048, no trend within the CIs.
      Training ended 16:32 11-20 at step 76 (link 2 exit 0, step 75 24 of 24); `xp_03` (step 75, -0.3436) submitted 16:34 11-20;
      **test 1 fails, the line's worst** (`xp_read_03.txt` 00:51 11-21): 0.619, -0.064 [-0.078, -0.050], 42 of 44 lower,
      Ca-RMSD +0.62 [+0.40, +0.87] A. Over epochs 0-3: -0.050, -0.039, -0.048, -0.064.
32. [ ] **Full validation of both ff3.3 lines' last checkpoints** (user 16:40 11-20, after both runs ended: "run the
    full validation for both. put BBA, BBL and TM4 at top so we read their results first"): `ff_3.3_x3_03`
    (`ff3x_bbenv21`, step 75) and `ff_3.3_xp_03` (`ff3p_bbenv21`, step 75), already staged md5-equal in both trees.
    The suite is item 24's for `ff_bba_32bbenv21` (`checks/bbenv21_validate_20261117/`): Peng's 32 arms and their
    collector, the mdCATH panel (89 domains, dt 0.009) with its TM against released ff2.1 (`mdc_p57_09` beside), h (24
    proteins) against released ff2.1 and ff3.2; glpG TM4 is each checkpoint's block 1, already running. Read order
    BBA, BBL, TM4 first: the BBA and BBL arms go in first, the collector writes their four rows at the top of its file
    on every pass, and the checkpoint rule's tests 2-4 (`checks/ff3x_bbenv21_20261117/README.md`) are read for them
    before the rest. `checks/ff33_fullval_20261120/` (README, `submit.sh plan|apply`).
    - [x] Built 17:09 11-20 (`submit.sh` from `bbenv21_validate`'s with both tags, BBA and BBL first; `collect.sbatch` writes the
      BBA and BBL rows on top every pass; `tm.sbatch`, `unf_hb_vs_p57.sbatch` with only the paths changed); `submit.sh plan`
      passed `--test-only` on all 72 jobs; applied 17:10 (60 arms, 2 collectors, 2 mdCATH panels and TM, 2 h arrays and
      4 reads; `remote_jobs.md`).
    - [x] The tests 2-3 reader `read_bba_bbl.py TAG...` (`read_step4_full_1117.py`'s method against the start's arms;
      `read_bba_bbl.sbatch OUT TAG...`), written 17:12 11-20; run on the complete arms of `x3_00`-`x3_02` (50285416,
      `read_bba_bbl_x3_00-02.txt` DONE 01:07 11-21). Its health step reads `output/kinetic` as per atom, as the bench
      files store it; every replica of the six arms finite, Ca-Ca 3.15-4.66 A, KE/1.5kT 0.997-1.011. It reproduces the
      references (start 0.656 and 0.223, ff2.1 0.842 and 0.152). **`ff3x_bbenv21` loses BBL from epoch 0 and BBA from
      epoch 1:** BBA folded `x3_00` 0.699 (holds), `x3_01` 0.013 (fails, +0.643 at block SE 0.029), `x3_02` 0.116 (fails,
      +0.540, SE 0.060); BBL TM > 0.5 `x3_00` 0.066, `x3_01` 0.033, `x3_02` 0.013, each failing against the start's 0.223
      and below ff2.1's 0.152.
    - [x] TM4 of `x3_01` (block 1 ended 02:34 11-21 at its 126,900 s limit, 208 frames t 0-2070; `glpg_u3_block1.py`
      on `run.0.up` `output`, T 0.70, read on the login node to stdout): DSSP alpha 135-151 mean 0.476, last quarter
      0.464, **test 4 fails** (0.645; the start's 0.773 beside); KE/1.5kT 1.003, C-N as the Upside 3 ff2.1 run's.
      `x3_02`'s (ended 04:18 11-21, 212 frames t 0-2110, the same way): mean 0.788, last quarter 0.867, **holds**. One run
      each gives no noise estimate, so `x3_01` failing and `x3_02` holding is not a trend. `x3_s62`'s (ended 09:17
      11-21, 212 frames t 0-2110): mean 0.564, last quarter 0.536, **fails**, the C-terminal 146-151 unwound (0.00-0.18)
      as in ff3.3 `r33_19` (1.44); KE/1.5kT 1.003, C-N 1.312 +- 0.119 A.
    - [x] h (both arrays and reads COMPLETED 00:45-00:58 11-21): `x3_03` -0.050 [-0.081, -0.024] against released ff2.1
      (fewer residual H-bonds; -0.163 against `p57_09`), `xp_03` -0.006 [-0.037, +0.032] (-0.118 against `p57_09`);
      neither interval wholly above 0, so h holds for both.
    - [x] mdCATH TM of `xp_03` (panel COMPLETED 03:50, TM 04:21 11-21): -0.059 [-0.070, -0.049] against released ff2.1, 79 of
      89 lower (-0.078 against `p57_09`): wholly under 0, so **`xp_03` fails the full validation** as it failed test 1.
    - [x] mdCATH TM of `x3_03` (panel COMPLETED 04:35, TM 05:04 11-21): -0.033 [-0.043, -0.023] against released ff2.1, 66 of
      89 lower (-0.051 against `p57_09`): wholly under 0, so **`x3_03` fails the full validation** as it failed test 1.
    - [x] Tests 2-3 of `x3_s62` and `x3_03` (reader 50286621, `read_bba_bbl_x3_s62_x3_03.txt` DONE 06:14 11-21; every
      replica finite, Ca-Ca 3.29-4.69 A, KE/1.5kT 0.999-1.009): BBA folded `x3_s62` 0.189 (fails, +0.467 at block SE
      0.040), `x3_03` 0.034 (fails, +0.622, SE 0.027); BBL TM > 0.5 0.010 and 0.005, both fail (start 0.223, ff2.1
      0.152). Over `x3_00`, `x3_01`, `x3_02`, `x3_s62`, `x3_03`: BBA 0.699, 0.013, 0.116, 0.189, 0.034; BBL 0.066, 0.033,
      0.013, 0.010, 0.005. `x3_03` fails tests 1-3 and mdCATH.
    - [x] Interim tests 2-3 of `xp_00`-`xp_03` (user 08:40 11-21: "Does Peng setting training fail BBA and BBL?"):
      `read_bba_bbl_interim.py` (`read_bba_bbl.py` with a running arm cut to its completed chunks, the window to that
      length). BBA (login node, `interim_bba_xp_0831.txt`): `xp_00` 0.171, its arm COMPLETE, so this is its test 2:
      **fails** (+0.485 at block SE 0.097; blocks 0.18 0.04 0.03 0.43); `xp_01` 0.539 holds (+0.085, SE 0.043) and
      `xp_02` 0.835 holds (-0.208) over 1.28-1.30 M of 2.89 M tu; `xp_03` 0.000 fails over 0.64 M. BBL (50287168,
      `interim_bbl_xp.txt` DONE 09:20, over 0.89-1.13 M of 2.08 M tu): TM > 0.5 `xp_00` 0.026 fails (+0.181, SE 0.054),
      `xp_01` 0.395 and `xp_02` 0.627 hold (above the start's 0.22 and ff2.1's 0.14 over the same windows), `xp_03`
      0.053 fails. BBA and BBL go together: lost at `xp_00`, held at `xp_01`-`xp_02`, lost at `xp_03`.
    - [ ] Tests 2-3 of `xp_00`-`xp_03` as their arms complete; TM4 of each block 1 as it ends; Peng's arms (collector).
      `x3_03` TM4 (block 1 COMPLETED 18:32 11-21, 207 frames; `checks/ff33_bbabbl_20261121/tm4/tm4_x3_03.txt`): DSSP
      alpha 135-151 mean 0.267, last quarter 0.184, **test 4 fails**, the lowest read (ff2.1 0.44); so `x3_03` fails
      all four. TM4 on the ff3.x line: 0.476, 0.788, 0.564 (`s62`), 0.267 against the start's 0.773.
      `xp_01` TM4 (block 1 COMPLETED 23:03 11-21, 204 frames; `tm4/tm4_xp_01.txt`): mean 0.224, last quarter 0.271,
      **test 4 fails** (TM1 0.90 and the other helices 0.83-0.98 hold), though its BBA and BBL hold. `xp_00` full (50287884, `read_bba_bbl_xp_00.txt`, 12:53
      11-21; arms healthy, KE 0.996-1.007): **BBA fails** 0.171 against the start's 0.656 (+0.485, SE 0.097);
      **BBL fails** 0.030 against 0.223 (+0.193, SE 0.036), below ff2.1's 0.152 too (+0.122, SE 0.020).
      `xp_00` TM4 (block 1 COMPLETED 18:07 11-21, 215 frames t 0-2140; `tm4_xp_00.txt` in the ff3p checks): DSSP
      alpha 135-151 mean 0.592, last quarter 0.568, **test 4 fails** (0.645; start 0.773), 149-151 unwound
      (0.00-0.06) as in `x3_s62`; KE/1.5kT 1.003, C-N 1.315 +- 0.119 A. So `xp_00` fails all four tests.
      `xp_02` full (50288108, `read_bba_bbl_xp_02.txt`, 14:57; KE 1.002-1.007): **BBA holds** 0.819 against the
      start's 0.656 (-0.163, SE 0.053; ff2.1 0.842); **BBL holds** 0.543 against 0.223 (-0.321, SE 0.040), above
      ff2.1's 0.152 (mean TM 0.492). Test 1 failed (0.634). `x3_00` TM4 (block 1 COMPLETED 12:03 11-22 after its two
      node failures, 208 frames; `tm4/tm4_x3_00.txt`): mean 0.596, last quarter 0.509, **test 4 fails**; `xp_03` TM4 (12:11,
      221 frames): mean 0.836, last quarter 0.776, **test 4 holds**, the one Peng checkpoint that does (it fails tests
      1-3). TM4 (block 1 COMPLETED 03:14 11-22, 212 frames;
      `tm4/tm4_xp_02.txt`): mean 0.377, last quarter 0.320, **test 4 fails** (139-151 partly helical, 0.25-0.63; TM1
      0.86, the other helices 0.93-0.96), so TM4 is lost at every Peng checkpoint read, BBA and BBL held or not.
      `xp_01` full (50288111, `read_bba_bbl_xp_01.txt`, 15:02; KE 1.002-1.008): **BBA holds** 0.622 against 0.656
      (+0.035, SE 0.026); **BBL holds** 0.300 against 0.223 (-0.077, SE 0.097), its blocks falling 0.401 0.494 0.160
      0.145, the last two under the start's. Test 1 failed (0.643). So full reads: lost at `xp_00`, held at `xp_01`
      and `xp_02`, lost at `xp_03`; BBA and BBL together. `xp_03` full (50288535, `read_bba_bbl_xp_03.txt`, 20:53;
      KE 0.997-1.007): **BBA fails** 0.085 against 0.656 (+0.571, SE 0.048); **BBL fails** 0.029 against 0.223 (+0.194,
      SE 0.039), below ff2.1's 0.152.

33. [ ] **Why both ff3.3 lines lose BBA and BBL, and whether the design or the training can change it** (user 11-21:
    "Check why BBA and BBL fails and if we could improve ff design or training process"). Files
    `checks/ff33_bbabbl_20261121/` (README). Method: item 24's (findings 1.44, 10.67), whose tools are reused
    unchanged: the map offsets on the residues each protein reads, the cold chain's state per residue
    (`arm_state.py`), the exact split by node of E(non-native) - E(native-like) on fixed frames (`arm_decomp.py`), and
    only then one-file swap arms, the one test that decides (fixed-frame energies rank nodes, they do not decide
    populations; 1.44).
    - [x] Map offsets, both lines round by round (`map_offsets.txt`, login node). The ff3.x line's map does not move
      BBA's hairpin toward alpha_R (aR - beta +0.058 at the start, +0.044 / +0.039 / +0.045 / +0.062 at `x3_00`-`x3_03`;
      ff3.3 `r33_19`, which lost BBA by its map, -0.228) and moves BBL's loop slightly away from it (+0.060 -> +0.098).
      Peng's line moves the hairpin toward alpha_R every round (+0.011, -0.036, -0.074, -0.079), BBL's loop too (+0.036
      -> -0.030), and most residue types with it. Backbone burial scale: start -0.301; `x3_00` -0.265 (BBA holds),
      `x3_01` -0.192, then -0.187 / -0.125 (`x3_s62`) / -0.192; Peng's line -0.371 / -0.356 / -0.359 / -0.344.
    - Prediction, written before the state and split reads: on the ff3.x line BBA's loss at `x3_01` (BBA 0.699 at
      `x3_00` to 0.013) is carried mainly by the backbone burial node, as in `p57_09` (1.39, 1.44), since its map did
      not move the hairpin; on Peng's line `xp_00`'s by the Rama rows and the side-chain nodes, since its scale is
      stronger than the start's. BBL's loss from `x3_00` is not predicted (1.44: the side-chain file, the map and the
      burial file in about equal shares).
    - [x] Parameter moves (`param_moves.txt`) and the burial contrast per step (`bb_contrast_<run>.txt`, findings
      1.41's script; the stored contrast is NSE + lambda DSE combined, so the two are not separable from the files).
      Peng's line moves the side-chain tables 2-3 times as far (pair, hydrophobe, coverage 0.27-0.28 of their norm
      from the start at `xp_00`, 0.40-0.44 at `xp_03`; the ff3.x line 0.10-0.11 and 0.17-0.20), each epoch's step
      (0.11-0.17) well above the net growth from the start (0.03-0.09): much of it a walk, not a drift. The ff3.x
      line's scale weakens under mostly negative summed contrasts in epochs 1-3 (as 1.41's NSE pull); Peng's line
      (DSE 0.8 on `bbenve`, rate 0.01) strengthens it in epoch 0 and then drifts back slowly.
    - BBA splits in (10:12 11-21; E(non-native) - E(native-like), single nodes forward, reverse within 0.1): the
      **side-chain file carries most of it on both lines, and the prediction for the ff3.x line is wrong**. `x3_00` ->
      `x3_01` -7.94 E_up: hydrophobe coverage -3.49, pair table -1.60, H-bond coverage -1.12 (the side-chain file -6.21),
      backbone burial -1.06, H-bond energy -0.51, Rama -0.24. Start -> `x3_01` -12.46: side-chain file -7.58, side-chain
      burial -2.19, backbone burial -1.45, H-bond energy -0.87, Rama -0.47. Start -> `xp_00` -11.21: hydrophobe -6.05,
      pair -6.04, H-bond coverage -1.23 (-13.32), Rama -0.53; backbone burial +0.96 and H-bond energy +1.60 the other
      way. Fixed-frame energies rank nodes and do not decide (1.44, where they pointed at the side-chain file and the
      swap found the map), so the side-chain file is the first swap to run, not a verdict.
    - [x] State and split reads (`diag.sbatch` 50287386, COMPLETED 10:57 11-21; `bba_decomp.py`'s all-helix split on
      the login node, `helix_splits.sh`): findings 1.46. BBA's hairpin goes helix (1.39's state); BBL's loop 19-33
      rearranges. The side-chain file carries the most in all nine splits (BBL about all, the ff3.x line's BBA 55-78%,
      Peng's line's more than all), its hydrophobe coverage table the largest node in eight; backbone burial 13-17% on
      the ff3.x line and against on Peng's; the Rama node -0.2 to -0.9. Ranks, not a verdict.
    - [x] **Swap arms (1)-(3), user 11:25 11-21** ("(1)+(2) ff3.x swaps, (3) Peng-line swap"; (4) the averaged run
      and the TM4 split declined): `ff_sw_x303_scst`, `ff_sw_st_scx303`, `ff_sw_xp03_scst` by `stage_submit_swaps.sh`;
      the rule fixed in the README before submission. In glpG's hybrid config `sidechain.h5` enters only the pair
      table (no coverage node; 3 of 89 datasets differ start to `x3_03` / `xp_03`: H-bond energy, Rama, pair table),
      so the TM4 blocks test the pair table alone. Staged and submitted 11:27-11:28 11-21 (`stage_swaps.log`: every
      file md5-equal to its intended source in both trees); all six arms and both preps R at once; the arms' configs
      carry the donor's five side-chain nodes and the base's others (`arm_config_check.txt`; the check first listed
      three and flagged the two placement nodes, which come from `sidechain.h5`'s untrained placements, equal across
      the files to 2.2e-16; the check's list was fixed, not the staging). glpG preps COMPLETED 15:38 11-21, blocks R;
      prep configs as intended (`glpg_nodes_*_sw_*.txt`: each swap differs from the start only in H-bond energy and
      Rama, from its base only in the rotamer pair table). Verdicts: BBA and BBL arms about 14:00-15:00 11-22, TM4
      blocks about 03:20 11-23. Reader `read_swaps_bbabbl.py bba|bbl final|early` (`read_swaps_bbabbl.sbatch`), the
      README rule's metric and midpoints; logic checked on finished arms (`x3_02` as a stand-in reproduced 0.656,
      0.034, 0.116, 0.842). Early read at the user's "Proceed to early read" (11-21 evening): chunk 1 ended 21:58
      (BBA 1.24-1.27 M tu, BBL 0.88 M), all six resubmitted; read 50288593 COMPLETED 22:18 (`swap_read_early_*.txt`),
      deciding nothing. BBA (window to 1.24-1.27 M; start 0.62): (1) 0.404 against midpoint 0.328, +1.2 SE, restores,
      blocks falling 0.51 0.53 0.31 0.27; (2) 0.255 against 0.326, -0.9 SE, loses, near the line; (3) 0.541 against
      0.312, +8.2 SE, restores. BBL (window to 0.88 M; start 0.22): (1) 0.679 against 0.115, +5.6 SE, above the start
      and ff2.1 (0.145); (2) 0.000, loses; (3) 0.274 against 0.142, +1.6 SE, restores. So far the side-chain file is
      necessary and sufficient for the ff3.x line's BBL loss and necessary for Peng's line's BBA and BBL; on the ff3.x
      line's BBA it carries part (swap (1) at 0.40 against the start's 0.62), the rest with `x3_03`'s other files.
      Final read (50289959, 15:15 11-22, full arms; findings 1.46): BBA (1) 0.432 restores, (2) 0.227 loses, (3) 0.531
      restores; BBL (1) 0.767, (2) 0.001, (3) 0.377, the same verdicts as the early read. The Upside 3 retrain holds the
      side chains in its first epoch and trains them 10x slower after (Phase 41). TM4 (blocks ran to their limit,
      217 and 215 frames, then run.py's `block_count` write FAILED on a full /beagle3 02:54-02:55 11-23; read 05:33,
      `tm4/tm4_sw_*.txt`; findings 1.46): (1) mean 0.626, last quarter 0.428, fails (`x3_03` 0.267, start 0.773), so
      the pair table lifts TM4 but is not the whole loss; (3) 0.702 / 0.601, fails by the last quarter, near the
      line (`xp_03` 0.836 / 0.776), within the 0.3 swing of one run.
    - [x] **Does the side-chain fix repair TM4?** (user 11-21 evening: "check if current fix can repair TM4, if not,
      whether we should add new fix and re-run training"). Not until the swap blocks end (t 230 of 2110 at 18:30).
      Read-only so far (`checks/ff33_bbabbl_20261121/tm4/`): the loss is TM4's alone (in `x3_03` TM1 0.96 and the
      other helices 0.90-0.94 hold), so not every helix's H-bond; the unwinding moves along TM4 between runs
      (`x3_01` 135-138, `x3_s62` and `xp_00` 146-151, `x3_03` all of it). `tm4_offsets.txt`: TM4's glycines 135,
      142, 148 lose the start's alpha_R preference over alpha_L on both lines, c[aR] - c[aL] mean -0.524 (ff2.1 0) to
      -0.301 (`x3_03`) and -0.315 (`xp_03`), monotone, so the training undoes about 40% of the glycine fix at TM4;
      the non-glycine rows barely move (x3) or move toward alpha_R (xp). Not sufficient alone: `x3_02` (-0.312) holds
      at 0.788 and `x3_03` (-0.301) fails at 0.267. H-bond energies weaken along both lines (E_alpha -1.906 ->
      -1.752, -1.594). glpG differs from the start in three arrays only, so a swap of each decides; proposed to the
      user: `x3_03` with the start's `rama.dat` and with the start's `hbond.h5`, TM4 block 1 each, beside the pair
      table's swap. Retraining waits for those and the BBA/BBL swaps.
    - [x] **TM4 swaps, user 11-21 evening** ("Add 2 TM4 swaps now"): `ff_sw_x303_ramast`, `ff_sw_x303_hbst` by
      `stage_submit_tm4swaps.sh` (`stage_tm4swaps.log`: every file md5-equal to its intended source in both trees);
      rule in the README "TM4 swaps", fixed before submission: test 4 on block 1, a pass means that array of
      `x3_03` is necessary for its TM4 loss. Submitted 19:46 11-21; `ramast` prep COMPLETED 23:50, block R; `hbst` prep
      FAILED 23:53 on a full /beagle3 (1003G free again by 00:31), resubmitted 00:34 11-22 (50288785-50288786). Blocks
      end about 11-23 12:00 (`ramast`) and 11-23 16:30 (`hbst`). **`ramast` passes test 4** (block COMPLETED 11:07
      11-23, read 11:32, `tm4/tm4_sw_x303_ramast.txt`; findings 1.46): mean 0.795, last quarter 0.743 (start 0.773,
      `x3_03` 0.267), so `x3_03`'s trained library is necessary for its TM4 loss. The retrain `ff3x_u3` moves TM4's
      glycine rows the same way (`tm4/tm4_offsets_u3.txt`: aR-aL -0.524 -> -0.336 at `u3_03`). A second run with
      the map's fix held is proposed to the user once `hbst` and `ramashst` are read (about 16:05). Read 16:32
      (findings 1.46): `hbst` 0.858 / 0.903 passes above the start, `ramashst` 0.668 / 0.624 fails by the last
      quarter near the line; every trained array of `x3_03` carries part of the loss, the H-bond file the most. The
      retrain weakens its H-bond energies one way too, at `x3_02`'s level by `u3_04`. Proposed to the user after the read.
      Check after the `ramast` prep (00:45 11-22): it differs from `x3_03` in `rama_pot` alone, but that table is built
      from `rama.dat` with the trained `sheet` mixing, which `ramast` keeps from `x3_03`; at TM4 its table is near the
      start's (RMS 0.03-0.07 against 0.11-0.22), so it tests the library, glycine rows included, not the whole Rama
      potential (README). `ff_sw_x303_ramashst` (`rama.dat` + `sheet` from the start) submitted 00:44 11-22 at the
      user's "submit now" (prep 50288792, block 50288793; TM4 about 11-23 17:00).
    - [ ] **Accuracy panels of (1) and (3), user 11-21, before 14:47** ("Yes", after asking whether training with the
      side-chain parameters held fixed would work: likely for BBA, BBL and TM4 by the splits, with the swap arms as
      the test, but the training lowered mdCATH accuracy from `p57_09`, whose `sidechain.h5` the start carries,
      -0.051 / -0.078, and whether the side-chain moves cost that is unmeasured). `stage_submit_acc.sh`: the swap
      files md5-equal into `ff3_selection/params/sw_x303_scst`, `sw_xp03_scst` (five files the base's, `sidechain.h5`
      the start's `db0deb89`), each the 44-domain panel and `acc_read.sbatch` against its base, released ff2.1 and
      `p57_09`. Rule (README "Accuracy panels", fixed before either ran): S - K's 95% interval wholly above 0, the
      side-chain moves cost accuracy; wholly below, they gained it; covering 0, no effect measured. Submitted
      14:47 11-21, both panels R at once; reads about 16:00.
      (3) read 16:06 (`acc_read_sw_xp03_scst.txt`, 176 runs at dt 0.015): `sw_xp03_scst` 0.666 against `xp_03`'s
      0.619, +0.047 [+0.031, +0.065], 39 of 44 higher, Ca-RMSD -0.49 [-0.72, -0.29] A: **wholly above 0, so on Peng's
      line the trained side-chain moves cost accuracy**. Beside: against released ff2.1 -0.016 [-0.027, -0.005] (test 1
      still fails), against `p57_09` (0.698) -0.032 [-0.048, -0.018]. The start itself has no 44-domain panel.
      (1) read 16:15 (`acc_read_sw_x303_scst.txt`): `sw_x303_scst` 0.690 against `x3_03`'s 0.648, +0.042 [+0.030,
      +0.058], 37 of 44 higher, Ca-RMSD -0.35 [-0.51, -0.21] A: **wholly above 0, the same on the ff3.x line**.
      Beside: against released ff2.1 +0.008 [-0.002, +0.019], 22 / 22 (level, test 1 not passed: not wholly above
      0), against `p57_09` -0.008 [-0.019, +0.003]. So the trained side-chain moves cost 0.04-0.05 mean TM on both
      lines, and with the start's file the ff3.x line's other trained files land level with ff2.1 and `p57_09`:
      they neither gained nor lost measurably. A frozen-side-chain run is so expected to avoid the loss but not to
      beat ff2.1 (a swap is not a run trained with the file fixed; BBA, BBL and TM4 by the swap arms).
    - [x] **Proposal to the user (11:20 11-21).** Swap force fields staged as item 24 step 2
      (`stage_swaps.sh`'s pattern, md5 table, 10.68's check), each run as Peng's BBA and BBL native arms
      (`bench.sbatch`) and, where marked, glpG TM4 block 1 (`run.py`): (1) `x3_03` with the start's `sidechain.h5`
      (+TM4; is the file necessary on the ff3.x line?); (2) the start with `x3_03`'s `sidechain.h5` (sufficient?);
      (3) `xp_03` with the start's `sidechain.h5` (+TM4; necessary on Peng's line?); (4) Peng's line's epoch 3 averaged
      over its 19 steps (round 4's map is fixed within the epoch, so only the per-step files average) with all four
      checkpoint tests (+TM4, +the 44-domain panel; does damping the walk hold BBA and BBL, and accuracy?). Rule, as
      item 24's: an arm restores if its folded fraction (BBA) or TM > 0.5 fraction (BBL) over the common window is
      above the midpoint of the start's and the checkpoint's; (2) is sufficient if below it; TM4 by test 4.
      Cost about 8 arms x 14 CPUs x 1 day and 3 blocks x 28 CPUs x 40 h.

### Phase 39 - the most-probable-state side chain: BP picks one state per residue (STARTED 2026-11-03, user)
User 11-03, the PI's request: after BP gives each residue's state probabilities (e.g. 50 / 30 / 20%), keep only the
most probable state and ignore the others, then retrain. The user delegated the design ("decide them for me, and go
ahead and implement and deploy it") and ruled that **the engine change must not be git-committable**: it lives only
in `scratchpad/bpmax_20261103/` (git-ignored) and in its own cluster tree, never in this repo's `src/` or `py/`.
- **What it is.** BP runs as now. Each residue takes s* = argmax of its node marginal (ties to the lowest index);
  the energy is E = sum_i E_i(s_i*) + sum_ij E_ij(s_i*, s_j*) from the raw 1-body and pair values (no entropy, no
  mutual information), and every sensitivity is 1 for the chosen states and 0 otherwise, so forces and ConDiv's
  parameter derivatives (`ConDiv.py` `get_param_deriv`) are those of E at fixed states. A NaN marginal gives NaN
  weights, so it reaches the energy and forces as in BP mode. Differs from `ff21_nobp_dt009` (one fixed state per
  residue type, no BP, 1-body 0): here the state follows the environment step by step.
- **Decisions (delegated, 11-03).** Per-residue argmax, as the PI described (not the joint MAP of max-product BP).
  The ff2.1 retraining protocol of `ff21_ctrl_dt009` / `ff21_nobp_dt009` (init ff2.1, its minibatch order, dt 0.009,
  same trainer and rates) to step 76 and the same convergence gate; compared at the fixed points with the BP control
  and the fixed-state arm on the 89 mdCATH domains and the 44-domain panel, by TM-score. Run name `ff21_bpmax_dt009`,
  "the most-probable-state side chain".
- **The earlier arms' engine history** (user 11-03: "the program should be the same state as the other tests"). Both
  ran steps 0-37 on `$P`'s binary of 10-02 (before the angular-gradient fix, findings 3.12) and 38-76 on the fixed one
  of 10-18; the fix changes only the side-chain pair angular parameter gradient, not the simulations. This arm does the
  same: steps 0-37 on `obj_preangfix`, 38 on `obj_angfix`, both with the mode; the tree's `obj` symlink is switched
  at step 38 by the run's `setup/switch_engine.sh`. A first link on the fixed engine from step 0 was cancelled in step
  0 for this.
- **Where.** The patch is against `$P/src/rotamer.cpp` (the Upside 2 engine both earlier arms trained on), not Upside
  3's. A dedicated tree `/project/trsosnic/yinhan/upside2-md-bpmax` holds the patched sources, its two builds, `$P`'s `py/`
  with `write_rotamer` setting `most_probable_state = 1`, and the training scripts, so every config written there
  (training and its panels) carries the mode and runs on the patched binary. `$P` is not touched.
- **Physics risk, measured before training.** E jumps whenever a residue's argmax changes, and forces never see the
  jump, so the dynamics conserves no energy and need not sample exp(-E/kT). Measure on the patched build, BP against
  max mode on the same engine: argmax switches per step, the size of the jumps, KE/1.5kT, NVE drift. Large effects
  are reported before any training.
1. [x] Patch (`scratchpad/bpmax_20261103/rotamer_bpmax.patch`, 83 lines, `rotamer.cpp` only), stock and patched
   builds of `$P`'s source on the Mac (`build_stock`, `build_max`).
2. [x] Checks on the Mac (findings 1.38; scripts and results in `scratchpad/bpmax_20261103/tests`, `res`): BP mode
   bitwise equal to the stock build on 3 training proteins; max mode's energy equals the chosen states' energy
   rebuilt independently, its forces and parameter derivatives agree with central differences; the dynamics
   measurement: about one switch every second 3-step round, KE/1.5kT 0.8-2.4% above BP's under the thermostat over
   T 0.80-1.10 (at most 1.025), NVE drift 8-40 times BP's. Judged a property of the model, not a defect: proceed and
   report.
3. [x] Cluster tree `/project/trsosnic/yinhan/upside2-md-bpmax` built on midway2 with `$P/obj`'s compiler and flags,
   twice: each build in BP mode is bitwise the binary the earlier arms ran at the same steps (`obj_preangfix` against
   `upside.bak_pre_angfix_20261018`, `obj_angfix` against `$P/obj`) in energy, forces, parameter derivatives and a
   30-tu trajectory (1aba, 1a62); in max mode the two differ only in the rotamer angular parameter derivatives.
4. [x] Run directory as `ff21_nobp_dt009` was made: init_param md5-equal to released `ff_2.1`, every input, the
   trainer, the Python and the venv the earlier arms'; gate, engine switch and mdCATH panel in the new tree. Setup
   49766481 done; link 49766810 to step 38 running from 12:42 11-03, on `obj_preangfix` (remote_jobs.md §1 line 1).
4b. [x] Step 38 reached 10:20 11-04: `obj` switched to `obj_angfix` (`setup/engine_history.log`, `gate_49806985.out`)
   and link 49806998 ran to 76 with its workers on `obj_angfix/upside`.
4c. [x] Step 76 reached 07:08 11-05 (24 of 24 proteins every step, no error line, step 76's KE/1.5kT at most 1.031).
   The gate (`gate_49846050.out`, steps 58-76, 10 groups, pass if every p > 0.005) CONVERGED: smallest p 0.033
   (`dhb`, size 1), then 0.742 (`bbenve`); its mdCATH panel `mdc_bpmax_03` on epoch_03_minibatch_18 queued itself.
5. [x] At the fixed point: the mdCATH panel (automatic) and the 44-domain panel at dt 0.009 (in the new tree),
   TM-score against the fixed points of the BP control and the fixed-state arm, with released ff2.1 beside. Script
   `/project/trsosnic/yinhan/checks/bpmax_fixedpoint_20261104/submit.sh`: `plan` passed `--test-only` on all three
   jobs and the watch ran `apply` at 07:49 11-05 (its `submitted.log`); the panels and TM jobs are in remote_jobs.md §1
   line 1.
   - **44-domain panel `p44_bpmax_03`, read 09:50 11-05** (176 runs, KE/1.5kT 1.009-1.035, no non-finite output; files
     `tm_p44_p44_bpmax_03_vs_*.txt` in the check directory; mean TM over frames after 2000, 4 seeds pooled, Wilcoxon):
     level with the BP control `p44_ctrl_03`, 0.652 against 0.650 (+0.003 [-0.006, +0.011] p 0.51; higher on 25 of
     44); above the fixed-state arm `p44_nobp_03`'s 0.623 (+0.029 [+0.012, +0.046] p 0.0023; higher on 32); below
     released ff2.1's 0.681 (-0.028 [-0.041, -0.018] p 3.6e-06; lower on 35; TM > 0.5 0.839 against 0.886, p 0.0065),
     where the BP control also reads 0.650.
   - **mdCATH panel `mdc_bpmax_03`, read 14:45 11-05** (356 runs, KE/1.5kT 1.009-1.032, no non-finite output; files
     `tm_mdcath_mdc_bpmax_03_vs_*.txt`): mean TM 0.696, level with the BP control `mdc_ctrl_03`'s 0.702 (-0.006
     [-0.013, +0.000] p 0.25; lower on 45 of 89, higher on 44); above the fixed-state arm `mdc_nobp_03`'s 0.667 (+0.028
     [+0.017, +0.039] p 1.5e-06; higher on 65); below released ff2.1's 0.727 (-0.032 [-0.040, -0.023] p 7.1e-10; lower
     on 69). TM > 0.5 0.937 against 0.946, 0.920 and 0.972.
   - **Result, both panels:** keeping only BP's most probable state folds as well as full BP and better than one
     fixed state per residue type, so the probability weighting itself buys nothing measurable here, while letting the
     state follow the environment does. All three retrained arms fold below released ff2.1 by the same margin, so that
     gap belongs to the retraining, not to the side-chain treatment.
6. [x] Peng's benchmark, the third test (user 11-06 21:15: "run the remaining validation for ff21_bpmax_dt009"). The
   other arms' Peng runs are their step-37 releases, `ff_2.1_ctrl38` and `ff_2.1_nobp`, each md5-equal to its run's
   `epoch_01_minibatch_18` extracted again (21:16 11-06), so this arm runs its own `epoch_01_minibatch_18`, released as
   `ff_2.1_bpmax38` into the bpmax tree's `parameters/` only: under the shared deployment it would run as BP, so it is
   kept where it cannot. The 32 arms run `bench_run.py` unchanged through `bench_bpmax.sbatch`, `bench.sbatch` with
   the tree's `training/env.sh` in place of `env_shared.sh` (so the tree's `py/` writes `most_probable_state = 1`
   and its `obj/upside` is the patched build), midway2 only; scored by `score.sbatch` as the others; files in
   `/project/trsosnic/yinhan/checks/bpmax_peng_20261106/`. Native replicas are kept until every de novo arm is scored
   (the scorer calibrates on them). The mode runs 1-2% hot by design (findings 1.38), so final frames read KE/1.5kT
   up to about 1.04.
   - **Rule, fixed before the data.** `compare_peng.py`'s reading, as for the other arms: mean TM-score at the
     bottom rung, native and de novo starts apart, paired over the 16 proteins against `ff_2.1_ctrl38`, against
     `ff_2.1_nobp` and against released ff2.1, with a 95% bootstrap interval over proteins and the Wilcoxon p. An
     interval holding 0 reads level. The panels' result (level with the BP control, above the fixed state) holds on
     Peng if this arm is level with `ff_2.1_ctrl38` and its interval against `ff_2.1_nobp` lies above 0 on either
     start; otherwise Peng disagrees and is reported as such.
   - Released and checked 21:19 11-06 (step 38 done; its `rama.dat` ff2.1's, as in the other two; a config built as
     `bench_run.py` does carries the flag, 100 tu on the patched binary finite); `submit.sh plan` passed `--test-only`,
     `apply` 21:20: 32 arms and the collector (remote_jobs.md §1 line 1).
   - **Read 11:00 11-14** (`peng_bpmax.txt` DONE 03:26 11-14, 32 of 32 scored; every arm's final frames finite):
     **Peng disagrees.** Against `ff_2.1_ctrl38` the arm is level (native -0.011 [-0.049, +0.022] p 0.53, de novo
     -0.012 [-0.038, +0.011] p 0.98), but against `ff_2.1_nobp` it is level too, not above (native +0.018 [-0.032,
     +0.065] p 0.25, de novo -0.022 [-0.060, +0.018] p 0.27). Against released ff2.1 it is lower on both starts
     (native 0.475 / 0.552, -0.078 [-0.157, -0.013] p 0.021; de novo 0.287 / 0.427, -0.140 [-0.216, -0.070]
     p 0.00058); the other two step-37 arms' means sit below ff2.1's as well (ctrl38 0.486 / 0.299, nobp 0.457 /
     0.309).

### Phase 40 - does the crystal environment carry the crystal advantage (DONE 2026-11-18: no; findings 1.45)

Question (user 11-18, after Becker et al., Nat Chem 2026, GB1 ring flips about 1000x slower in the crystal; "proceed
as you suggested"). The trained change from released ff2.1 makes the CATH crystal cheaper than native-like panel frames
(item 8 of Phase 38; `w32_00` -1.759 E_up on 32 domains, `z32_00` -3.791 on 36). Is that advantage carried by
residues whose crystal conformation is held by an environment the panel run lacks: other copies in the lattice,
other chains, other domains of the chain, ligands? Diagnostic only, read-only on the cluster: ff3.x, `ff3x_bbenv21`
and the basin wall do not change on any outcome. Local `scratchpad/xtal_contacts_20261118/`, cluster
`checks/xtal_contacts_20261118/` (README).

1. [x] **Flags** (Mac, `flags.py`, gemmi 0.7.5 in the repo `.venv`). Per residue of each panel domain, mapped by chain
   and author number from the domain's `.chi` with the residue name checked; waters and hydrogens removed, first
   altloc kept:
   * lattice contact: a heavy atom within 4.0 A of a heavy atom of another copy in the crystal, any symmetry image or
     lattice translation but the deposited model itself, which includes interfaces that crystal symmetry generates.
     First written with gemmi's `ContactSearch` and `Ignore.SameAsu`, which drops pure lattice translations (P1 3eth
     0 against 11); replaced by `NeighborSearch` with `find_nearest_pbc_image(...).same_asu()` before any
     per-residue data were read, and checked against an explicit enumeration (`check_lattice.py`, 29 of 29 agree);
   * entry contact: within 4.0 A of a non-water atom of the deposited model outside the domain (other chains, the
     rest of the chain, ligands);
   * exposed: relative SASA >= 0.20 in the isolated domain (Biopython Shrake-Rupley, Tien 2013 maximum ASA).
2. [x] **Per-residue split** (`xtal_split.py`, job 50278156, 5 min). crystal_view.py's domain loop, frames, stride and
   frame rule unchanged. Per residue, the rotamer node's `rotamer_free_energy` (the BP free energy, each edge split
   half to each residue; `probe_order.py`: one entry per residue in residue order), d_i = (TAG - REF at the crystal)
   - mean over the native-like frames. The per-domain whole-Hamiltonian values equal crystal_view's (largest
   difference 0.005, printed to 0.01). Side chains carry -1.047 of `w32_00`'s -1.759 E_up.
3. [x] **NMR against X-ray** from crystal_view's per-domain lines: the panel's 7 NMR domains (1neq, 1z1v, 2dkz, 2dl0,
   2e8o, 2hbp, 2htj), all in `w32_00`'s 32.
- **Read 19:40 11-18** (`analyze.py`, `read.txt`; findings 1.45): **the lattice is not a driver.** `w32_00`, 22
  domains: D +0.0046 E_up per residue [-0.0073, +0.0162], Wilcoxon p 0.54, excess +0.07 E_up per domain against the
  side-chain total -1.02; `z32_00` and `p57_09` and the entry contacts read the same. Buried residues carry the most,
  and the NMR domains more per residue than the X-ray ones (-0.039 against -0.024). The phase stops, as its rule says;
  nothing changes in ff3.x or in Upside 3's plan.
- **Rule, fixed 11-18 before the flags and the per-residue data.**
  * Primary, `w32_00`, X-ray domains with at least 3 residues in each group: D = mean d over exposed residues with a
    lattice contact and no entry contact, minus mean d over exposed residues with no contact of either kind; mean
    over domains, 95% bootstrap interval over domains (2000), Wilcoxon p. The lattice carries part of the advantage
    if the interval lies below 0; otherwise it is not a driver, recorded, and the phase stops. The size is reported
    as the excess per domain, sum over those residues of (d_i - the free-surface mean), against the side-chain total.
  * Secondary, reported, decide nothing: entry contacts the same way; `z32_00` and `p57_09` the same way; NMR
    against X-ray as the crystal advantage per residue (difference of means, bootstrap interval, Mann-Whitney p),
    where the lattice reading predicts the NMR domains less negative. `w32_00`'s per-domain totals were seen (a format
    check) before this rule was written, not split by method.
  * If the lattice is a driver: a findings entry, carried into Upside 3's side-chain design (Phase 36, the rotamer
    1-body item of upside3.md), not into ff3.x.

### Phase 41 - every training and validation on Upside 3 (STARTED 2026-11-22, user)

User 11-22: "Update so everything runs on upside 3, both training and validation." Why: ff3.3 was trained, and tested
for accuracy, BBA and BBL, on the pre-audit Upside 2 builds, and tested for TM4 on an Upside 3 tree 9 ledger entries
old (Known Errors; findings 10.74).

**Decisions.**
* **One Upside 3 source state, two trees built alike.** The Mac working tree at the current ledger (A240) is sent by
  rsync to the validation tree `/beagle3/trsosnic/yinhan/upside3` (both clusters, as now) and to a new ConDiv
  training tree `/project/trsosnic/yinhan/upside3-train` (midway2). There are two trees because a campaign reads its
  tree for days and no tree changes under a running job. Their builds must give bitwise-equal `tests/regress.py`
  records on the same fixtures.
* **The validation tree is synced only after the seven glpG blocks reading it end** (the last about 16:05 11-23).
* **The checkpoint rule's numbers are measured again on Upside 3.** Today's are Upside 2's (the start's BBA 0.656
  and BBL 0.223, ff2.1's TM 0.682) and, for TM4, Upside 3 at A231 (the start's 0.773, ff2.1's 0.44). The new ones,
  from ff2.1 and the start on the A240 build, are fixed before the retrain's first checkpoint is read.
* **The Upside 2 trees (`$P`, the shared deployment) stay as the record of the runs made on them**; no new job uses
  them.
* **The training code stays out of the Upside 3 git repo** (user 11-22: "Keep the training code out of upside 3
  git"). The repo gives the training tree its engine only (`src py parameters cmake tests`); the trainer, its helpers
  and the run scripts live in the training tree's `training/`, which is no git tree.
* **The Upside 3 retrain carries the earlier trainings' findings** (user 11-22: "Make sure you put in our findings from
  our previous training: which file to use as start, training step restriction, etc"; my first proposal, ff3.x
  unchanged, was set aside, findings 10.75). The start ff_bba_32bbenv21 with p57_09's map (the one force field that held
  BBA, BBL and glpG TM4 together); the side chains held in epoch 0, then trained jointly at 10x below the published
  rate ("Hold 1 epoch, then 10x smaller"; findings 1.46, 1.17, 1.40); 57 proteins a step, 8 an epoch, 10 epochs ("57 a
  step"); lambda 0.3; each epoch end judged by the checkpoint rule, the earliest passing epoch the result, epoch 0's end
  the fallback. Started at once, before the TM4 swaps ("current one surely do not work").

**Steps.**
1. [x] The user's decisions (11-22): U1 (`upside3.md` 4.5) is the compile-only fix, `-ffast-math` on compile lines
   only, so the library stops setting flush-to-zero in every process that loads it (the trainer's numpy included);
   the Upside 2 full validation stops (its 54 Peng arms and 2 collectors cancelled 10:33); the checkpoint rule's
   references run first, ff2.1's mdCATH panel and 32 Peng arms only for a candidate.
2. [x] The training tree `/project/trsosnic/yinhan/upside3-train` (11-22): the Mac's `src py parameters cmake tests` at
   A240 and the fixtures' PDBs, built on midway2 (GCC 10.1) with U1: upside `17d672a0`, libupside.so `7630ed8e`, no
   `set_fast_math` (ledger A241). Against the same source built with the old flags, `regress.py compare` over the 28
   audit fixtures: 0 of 4064 arrays differ. `node_fd.py` on chig, chig_rama and chig_envw400: 126 checks, one
   borderline (chig_rama, the rotamer node's hydrophobe-coverage derivative, 1.1% off with the difference 1.3 times
   the FD noise); the same config passes all 42 on the Mac build, so x86 arithmetic (reciprocal approximations, as
   U2) is the likely cause, in every cluster build; open, not a blocker. A Mac-midway2 bitwise compare is not
   possible (two architectures), so none was made. `.venv` from python/3.9.18 (numpy 1.23.5, scipy 1.13.1, tables
   3.8.0, h5py 3.14.0, no torch); `training/env.sh` midway2 only, no fallback to the shared deployment.
3. [x] The trainer and the run, outside git (11-22; `checks/ff3x_u3_20261122/`, README): ff3x_bbenv21's `ConDiv.py`
   (`331eab3d`) with the four changes the audited Python needs (A199, A204: the regulariser in numpy, the side-chain
   latent without its 86 rotscalar coordinates, no zero look-ahead) and the findings above: `rot_alpha_schedule`
   (0 in epoch 0, then 0.0125), 57 a step, 10 epochs; with A29's backbone read (step 7), `ff99f70b` ( checked on a copy of the start state: in epoch 0 an
   Adam step leaves the side-chain latent bitwise unchanged, from epoch 1 it moves at 0.0125). `rama_basin.py`,
   `pdb_list`, the seed step and the chain script (57 tasks, 8 steps an epoch, job `condiv-u3`) ff3x_bbenv21's. The run
   `training/ff3x_u3`, built and seeded (`build_ff3x_u3.log`): ff_bba_32bbenv21's five files dataset by dataset,
   p57_09's map (`99496a83`), 456 proteins, the side-chain latent packed to residual 2e-30, ff32_pcd57's 8 batches of 57
   in its order. The training inputs stay FF2's, converted by the pre-audit `PDB_to_initial_structure.py` (A106, A107,
   A117 not applied; same data).
4. [x] The validation tree (11-23): the Mac's tree sent by rsync at 16:36, after the last glpG block ended 16:06, without
   `--delete` (the staged force fields stay; replaced files in `bak_a231/`); `src py cmake tests` equal the training
   tree's; built into `obj_a241` (upside `4aaa2a5a`, libupside.so `51fabcb2`); its regress record on the 28 fixtures
   equals the training tree's (50295142, 0 of 4064 arrays differ, the same log); installed 18:20 (`obj/*.bak_a231`
   keep the A231 build). The first sync copied 39 excluded files (findings 10.70), removed by its log's list.
5. [ ] Validation tools on Upside 3, new scripts beside the Upside 2 ones, each shape `--test-only` first (11-23,
   `checks/u3ref_20261123/`, README). The protocol of each test is the Upside 2 rule's; only the engine changes.
   Done 22:24 11-23 for the runs: the panel's config check passes (given the trainer's working files, 1rlw's config
   is bitwise equal to the trainer's; the staged start differs from them only in four `sidechain.h5` arrays by at
   most 4.6e-16 relative, the trainer's latent round trip; `_analyze`'s engine angle check holds on Upside 3); the
   bench preflight passes on A241. The reads (`read_t1.sbatch`, `read_bba_bbl_u3.sbatch`, its code paths run on A231 arms) and `submit_ckpt_ur.sh EE` written 22:33; the watch submits each epoch's four tests at its end (user 22:36 11-23, "run the watch run"; about 1,700 CPU-hours a checkpoint); tests 2-4 are read by hand.
   - Test 1: `ff3_selection/panel_u3.sbatch`, `panel.py run` under `env_upside3.sh` (dt 0.015, 4 seeds); Upside 3
     tags in the same `runs/` root under their own names (`u3_ff21`, `u3_start`, `ur_EE`), so `tm_panel.py` and
     `panel_rmsd.py` read them unchanged. `panel.py` imports `rama_basin` at the top, used only by `select`; the
     Upside 2 tree's `training/` is appended to `PYTHONPATH` for it, after the Upside 3 `py/`. Its config writer is
     checked on the login node: 1bm8 written by the panel's options with the start's files must equal, array by
     array, `ff3x_u3r`'s `relax_minibatch_00/1bm8.base.up` from the trainer.
   - Tests 2-3: `upside3_validation/peng_a241/`, the `peng` bench with its base directory changed (A231's `peng/`
     runs stay as their record); a reader of its own for the BBA and BBL native arms.
   - Test 4: `upside3_validation/glpg_<tag>/run.py`, `glpg_ff33_r33_19`'s with only `force_field` changed;
     `glpg/glpg_u3_block1.py`.
   - The mdCATH panel and the 32 Peng arms only for a candidate (step 1).
6. [x] References on the A241 build (the U1 build of A240, installed 18:20 11-23), the start = the staged
   `ff_bba_32bbenv21`, md5-equal to `ff3x_u3r`'s `init_param` plus `rama_round_00.dat`: ff2.1 and the start on the
   44-domain panel, the BBA and BBL native arms and glpG TM4. Costs: a 44-domain panel about 45 min on 28 CPUs; a BBA
   or BBL native arm about 25 h on 14 CPUs (Upside 3 at A231: 32 and 23 time units/s); a glpG prep plus block about
   36 h on 28 CPUs. p57_09's arms (the BBA midpoint side check) are not rerun. Submitted 22:24 11-23
   (`submit_refs.sh`; ids in remote_jobs.md), all running by 22:25. Test 1's references read 23:29 (`read_t1_u3_start.txt`): mean TM ff2.1 0.676 (Upside 2 0.682), the start 0.676, start minus ff2.1 +0.000
   [-0.008, +0.009], Ca-RMSD -0.009 [-0.158, +0.116] A; the start passes test 1 on Upside 3.
7. [ ] The retrain `ff3x_u3` (11-22). The first link 50289605 (R 11:08:55) FAILED 11:41: all 57 workers stopped after
   the simulation at the backbone burial node's parameter derivative, read at the pre-audit 4 parameters where Upside
   3 has 24 (its 4 and the 20 burial weights, A29); my interface check compared the Python modules and not the
   engine's parameter layout (findings 10.76). Its retry 50289606 cancelled 11:45. Fixed as the audited trainer
   (the weight derivative added to `envw`'s), tested on the login node on one protein at 600 time units through the
   worker, the master's update and the epoch end; the run rebuilt and resubmitted 14:38 as 50289964 (PD). Each epoch
   end (8 steps) judged by the rule with the Upside 3 numbers once steps 4-6 are done (tags `u3_EE`); the TM4 swaps'
   reads (11-23) may add H-bond or glycine holds to a second run.
7b. [x] **The DSE reference bug (found 11-23; user: "a bug we need to address ... DSE is using an old version of ff to
   train new one"; findings 1.46, 10.78).** Since 11-14 the SARW reads ff2.1's `rama.dat` (`996a607b`) while the model
   reads the round's library, so every DSE row compares the trained model's unfolded state with a coil of ff2.1; on
   glycine the DSE rows undo the fix in all 48 steps of `ff3x_u3` (alpha_L -294, the NSE +104). In `ff3x_u3` and both
   ff3.3 lines. The repair, in the training tree's trainer (outside git):
   - the SARW config is the step's own force field (the round's library and sheet, every current file) with only
     the SI's terms removed (`zero_for_sarw`, as now);
   - for the parameters the SARW also carries (the map's depths and the sheet mixing), the DSE step is the derivative
     of KL(SARW || unfolded): (p_U - p_S)/T + Cov_S(V_other, w)/T^2 (10.65), V_other the removed terms' energy
     evaluated on the SARW's frames; the contrastive form stays for the parameters the SARW does not carry;
   - checks before any job: the SARW config equals the free one but for the zeroed terms (the map included); the
     depth DSE derivative against a finite difference of KL by reweighting one protein's SARW frames; one protein
     through a full step on the login node (10.76).
   - the depths' prior centred on the run's start offsets (p57_09's), not on offset 0 = ff2.1's map: the audit
     (findings 1.46) found it carries 0.65-1.18 of the per-map deviations' data pull each round toward ff2.1;
   - decided by the user 21:11 11-23: `ff3x_u3` cancelled now (50290706 and successor 50296274, 21:12; epochs
     0-5 kept, `u3_00`-`u3_05`), and the restart carries the repair with option 3's two changes (a relaxation visit
     before the first update; parameter averaging in the trainer).
   - [x] Built and submitted 21:58 11-23 at the user's "write the repaired trainer and submit it now" as `ff3x_u3r`
     (`checks/ff3x_u3r_20261123/`, README; trainer `25884f93`, `rama_basin.py` `a63f2d6d`): relaxation visit 50296674,
     first link 50296675 afterok. Login-node test (1brz, relaxation and two one-protein epochs; `test/check_test.txt`):
     the SARW config differs from the free one only in the zeroed arrays; the depth DSE derivative equals a finite
     difference of KL to 3.4e-8; the worker's record reproduced; epoch 0 starts at the relaxed frames; the average and
     the prior centre as designed. At 101 SARW frames the reference term is noisy (rms 0.13 against the contrast's
     0.07); read in the run by glycine's summed DSE rows per round, against ff3x_u3's one-signed -294 / +105.
   - [x] ff3x_u3r finished 09:35 11-26 (80 steps). Its checkpoint tests: test 1 passes at every epoch, `ur_02` alone
     passes all four (findings 1.47). The last tests (`ur_06`, `ur_09` arms; `ur_04`-`ur_09` glpG) cancelled 08:30
     11-27 at the user's word and the tests' trajectories deleted with the earlier lines' (remote_jobs.md, Disk).
8. [ ] Records: CLAUDE.md ("Shared Upside Deployment", the training tree), `upside3.md` 5.4, `remote_jobs.md`.
9. [ ] BBA's recurring loss and a force-field design change (user 11-25: "we might need a ff design change to
   accomendate for failures like BBA"; findings 1.47).
   - [x] Per-protein H-bond contrast by native class (`checks/ff3x_u3r_20261123/hb_contrast_by_ss.txt`): proteins
     without native sheet weaken E_beta, the sheet-rich minority pushes back; NSE and DSE not separated.
   - [x] The worker rerun at `ur_03` on 16 proteins with both parts recorded, in a sandbox copy (user 09:15 11-25,
     "Do all as suggested"); decides objective (DSE reference) against form or data (NSE). Submitted 09:25 11-25 as
     array 50304046 (`checks/ff3x_u3r_20261123/nse_dse_split/`, README): the run's worker plus the record of `nse`,
     `dse` and the four ensemble means, each protein as its epoch 4 visit with ur_03's files; 4 all-alpha, 6
     alpha/beta, 4 all-beta, 2 other, each its class's typical E_beta push. Read: per class, the hb[0:3] NSE and
     lambda DSE, and the ensembles' H-bond counts (dV/dE_k). Done 11:04 11-25 (findings 1.47): E_beta's weakening is
     the DSE's (an H-bond-free SARW against unfolded ensembles that keep a few H-bonds; NSE +2.7, lambda DSE -10.3),
     the burial scale's fall the NSE's (free ensembles over-bury; NSE -44.3, lambda DSE +39.9). The design options
     for the user: an H-bond-carrying DSE reference (findings 1.23) for the first; the native-side data or the burial
     form for the second.
   - [ ] The next trainer records NSE and DSE separately for every field.
   - [x] Read `ur_00`/`ur_01` tests 2-4 first: an early checkpoint passing all four can release while the design
     question goes to the converged model. Tests 2-3 read 09:40 11-25 (user): `ur_00` holds test 2 and fails test 3
     (BBL 0.282 against the start's 0.451), so it does not pass; with its H-bond energies hardly moved, the BBL loss
     at epoch 0 is not the helix/sheet split (findings 1.47). `ur_01`-`ur_03`'s reads when their arms end (about 14:00,
     19:00, 23:50 11-25); test 4 for `ur_00` at its glpG block's end (about 03:45 11-26).
10. [x] New test runs on `/project` from `ur_04` on (user 09:15 11-25, "Do all as suggested"; findings 10.39: the whole
   `/beagle3` inode table runs out and every file creation there fails). Arms and glpG runs go to
   `/project/trsosnic/yinhan/upside3_validation/` (`peng_a241/` with copies of `bench_run.py` and `bench.sbatch`
   whose root is the only change; `glpg_ff33_ur_EE/`, whose `run.py` writes beside itself). Running jobs finish
   where they are. The force field is still staged in the Upside 3 tree (7 files an epoch), which every job reads.
   `submit_ckpt_ur.sh` refuses a tag found in either root; `read_bba_bbl_u3.py` and the watch probe read both.
   Checked 09:25 11-25 by diffs, `bash -n`, and a dry staging of epoch 03 in a sandbox with `sbatch` stubbed
   (`--test-only` passed through): refused on `/beagle3`'s `ur_03` runs; with that check emptied, the whole path ran,
   nothing submitted (`checks/u3ref_20261123/README.md`). First used by `ur_04`.
   User 13:50 11-25, "Just stop using beagle3, moving failed jobs in it somewhere else": every Peng arm moved to
   `/project` by 14:16 (`move_arms.sh`: the six running chunks cancelled, Upside flushing on SIGTERM; copies
   md5-checked; `/beagle3` runs renamed `*.moved_to_project_20261125`; the six resumed from the `/project` bench), the
   force field staged on `/project` from `ur_05` (dry staging passed), finished glpG runs copied by `move_glpg.sh`. Left
   on `/beagle3`: the five glpG blocks mid-block (a block cannot resume; each moves at its end), and the Upside 3 tree,
   which every job reads for its code and `ur_00`-`ur_04`'s force fields (reads create no files).

### Phase 42 - the three side-chain arms retrained on Upside 3 (STARTED 2026-11-24, panels done 2026-11-27, user)

User 11-24: "yes. rerun them all", after the audit (findings 1.21, last bullet): the three arms carry no stale DSE
reference, but they ran on pre-audit Upside 2, and Upside 3 changes BP (A34, A95) and the side-chain parameter
derivatives (A98, A99). The question is upside3.md's S3: on Upside 3, does the deterministic side chain still fold
worse than BP, and is the most-probable-state side chain still level with BP?

**Decisions.**
* **The October protocol, three changes only.** Trainer `8977d7f7`'s: from released ff2.1 (the deterministic arm with
  its single-state `sidechain.h5`, `ea06bbf0`), ff2.1's fixed map (`996a607b`), 24 proteins a step, 19 steps an
  epoch, the control's minibatch order, lambda 0.3, the port's rates (rot 0.0125), native starts, the SARW at the
  hottest rung, 76 steps, then the convergence gate and one more epoch while it fails, up to step 114. The changes:
  - the engine, Upside 3 from step 0 (the training tree's A241 build; the angular-gradient fix is in it, so no engine
    switch at step 38);
  - the trainer's Upside 3 interface, as `ff3x_u3` made it (A29, A199, A204);
  - the SARW as the SI defines it, its backbone burial term zeroed with the others (A193; user 10-22, "Follow the
    SI"). The sheet keeps no DSE row, as in every earlier run.
* **Runs.** `ff21_ctrl_u3`, BP (the probabilistic side chain); `ff21_nobp_u3`, one fixed state per residue type (the
  deterministic side chain); `ff21_bpmax_u3`, BP's most probable state per residue (the most-probable-state side
  chain). The first two in the training tree `/project/trsosnic/yinhan/upside3-train/training/`, whose `src`, `py`
  and `obj` do not change (`ff3x_u3r` runs from them). The third in its own tree `/project/trsosnic/yinhan/upside3-bpmax`:
  the training tree's `src`, `py` and `parameters`, `rotamer.cpp` patched and `write_rotamer` setting
  `most_probable_state = 1`, its `.venv` the training tree's, built on midway2 as that tree was. The patch stays out of
  git (user 11-03), in `scratchpad/bpmax_u3_20261124/` and that tree.
* **Checks before any job.** The trainer differs from `8977d7f7` only by the three changes; the SARW config equals the
  free one but for the zeroed arrays; one full step of one small protein on the login node for each arm (10.76). The
  bpmax engine as on Upside 2 (findings 1.38): in BP mode bitwise the stock build's (energy, forces, parameter
  derivatives, a short trajectory); in max mode its energy equals the chosen states' energy rebuilt independently, and
  its forces and parameter derivatives agree with central differences.
* **Validation at each fixed point, Phase 26's.** The 44-domain and mdCATH panels at dt 0.009 on Upside 3 (the
  validation tree for two arms, the bpmax tree for the third), released ff2.1 on both beside them, mean TM-score
  paired by `tm_panel.py`. Peng's benchmark is decided after the panels (about 32 arms of 14 CPUs for days each).
* **Cost.** About 14,000 CPU-hours an arm at Upside 2's speed (336 CPUs, about 42 h), beside `ff3x_u3r`.

**Steps.** Files in `/project/trsosnic/yinhan/checks/sc_u3_20261124/` (README).
1. [x] Trainer `deb7240d` (the October file with the three changes and nothing else, by exact replacement); the October
   `train_chain.sbatch` and `convergence_gate.py`, unchanged, in the tree's `training/`; `after_gate.sh` and
   `panel_dt009_u3.sbatch` for the panels.
2. [x] `ff21_ctrl_u3` and `ff21_nobp_u3` built 23:22-23:26 11-24 (`build_<arm>.log`): init_param, upside_input and
   pdb_list md5-equal to the October runs'; the start written back equals them dataset by dataset; every group but the
   side-chain latent equals the October control's step-0 parameters exactly (latent 31,334 against 31,420, A204);
   rates and minibatch order the October control's.
3. [x] The bpmax engine (11-24/25; `scratchpad/bpmax_u3_20261124/`, git-ignored, and `checks/sc_u3_20261124/bpmax/`):
   `rotamer_bpmax_u3.patch` (`366e4639`) rewritten against Upside 3's `rotamer.cpp` (edges read through
   `edge_indices1/2`, as `fill_holders` does; the selected energy sums each raw edge once, A123's folding living only
   in the BP holders; `make_device` refuses the mode, so a GPU run cannot silently run BP) and
   `upside_config_bpmax_u3.patch` (`8f78fc89`, `most_probable_state = 1`). Mac, 1aba, 1a62, 1afh: BP mode bitwise the
   stock build's in energy, every node's output, forces and the six derivatives ConDiv reads; max mode equals a
   reduced single-bead config on the stock engine (energy 1e-4, forces and derivatives below 1e-7 relative); forces
   and parameter derivatives against central differences at held states as BP's; 1.0-1.8% hot under the thermostat
   (Upside 2: 0.8-2.4%). Tree `/project/trsosnic/yinhan/upside3-bpmax` (the training tree's 185 files, two patched;
   `.venv` the training tree's), built on midway2 login1 with the training tree's flags: upside `349bcaa3`,
   libupside.so `987b89db`; in BP mode bitwise the training tree's build on 1aba and 1a62 (40 arrays, a 30-tu
   trajectory). `ff21_bpmax_u3` built and seeded as the other two (`build_bpmax_arm.log`).
4. [x] Login-node test, ctrl and nobp (1brz, two one-protein epochs at 2000 tu; `test/check_<arm>.txt`, CHECKS PASS):
   the SARW config differs from the free one only in the zeroed H-bond, burial (side-chain and backbone), coverage,
   hydrophobe and pair arrays, each zero; the worker reads the step's files; nobp's beads are all n_rot 1, ctrl's 1, 3
   and 6; every trajectory finite; the update moves exactly the groups with a non-zero rate; two epochs end. Two
   checker faults fixed on the way (a NaN pad in `backbone_pairs/ref_pos`, glycine's absent CB, read as a difference;
   the empty `hbg` group expected to move). bpmax the same 00:13 11-25, `most_probable_state = 1` on all 14 systems.
5. [x] Training (remote_jobs.md §1 line 1): all three reached 76 and their gates CONVERGED (nobp ~09:55 11-26, ctrl
   20:41 11-26, bpmax ~03:40 11-27), as in October. The last links' wall limits were cut to 1.5 times their work
   (user "ok", 03:20 11-26) so they backfilled: nobp's, queued 18 h by then, started 06:28; ctrl's and bpmax's started
   within seconds of their predecessors' ends.
6. [x] Released ff2.1 on both panels at dt 0.009 on Upside 3, `p44u3_ff21` and `mdcu3_ff21`, complete 06:02 11-25.
7. [x] Read 11-25 to 11-27 (`checks/sc_u3_20261124/tm.sbatch`, outputs `tm_<panel>_<tag>_vs_<ref>.txt` there; mean
   TM-score to the native, frames after 2000 every 10th, 4 seeds pooled, paired by domain, Wilcoxon). Each arm on
   Upside 3 against its October run on Upside 2, and the bpmax panels checked on the bpmax engine:

   | arm | 44 domains, Upside 3 / October | mdCATH (89), Upside 3 / October |
   | --- | --- | --- |
   | released ff2.1 | 0.679 / 0.681, p 0.51 | 0.727 / 0.727, p 0.72 |
   | ctrl (BP) | 0.654 / 0.650, p 0.55 | 0.699 / 0.702, p 0.45 |
   | bpmax (most probable state) | 0.652 / 0.652, p 0.84 | 0.698 / 0.696, p 0.98 |
   | nobp (one fixed state) | 0.620 / 0.623, p 0.57 | 0.658 / 0.667, -0.009 [-0.015, -0.002], p 0.0065 |

   Paired on Upside 3 (October's difference in brackets after each):
   * nobp below ctrl: 44 domains -0.034 [-0.051, -0.018], p 0.00032 (-0.026); mdCATH -0.041 [-0.051, -0.031], p
     4.2e-10, lower on 70 of 89 (-0.034).
   * bpmax level with ctrl: 44 domains -0.002 [-0.013, +0.008], p 0.57 (+0.003); mdCATH -0.002 [-0.007, +0.003], p
     0.45, 50 lower / 39 higher (-0.006).
   * bpmax above nobp: 44 domains +0.032 [+0.014, +0.049], p 0.0015 (+0.029); mdCATH +0.039 [+0.030, +0.049], p
     5.8e-10, higher on 66 (+0.028).
   * Every retrained arm below released ff2.1: 44 domains ctrl -0.025, bpmax -0.028, nobp -0.060 (October -0.031,
     -0.028, -0.057); mdCATH ctrl -0.028, bpmax -0.030, nobp -0.069 (October -0.025, -0.032, -0.060); every p below
     1e-4.

   The only change from October beyond noise is nobp's mdCATH -0.009 (largest at 151-250 residues and in beta TM >
   0.5), which widens its gap to the BP arms. The sheet moved in both retrained arms that were read for it (mean nobp
   0.0505 to 0.0003, ctrl 0.205 to 0.157, from A193's SARW or the engine, not separated) and left ctrl's panels
   unchanged, which argues against the sheet as the cause; the cause is not measured.
   **Result:** Upside 2's verdict holds on Upside 3. The deterministic side chain folds worse than BP on both panels;
   keeping only BP's most probable state folds as well as full BP; the retraining's gap to released ff2.1 is the
   same in the BP arms as in October.
8. [x] Records 11-27: findings 1.21 (last bullet), upside3.md 7.1, remote_jobs.md (the block moved to finished runs,
   the watcher stopped), progress.md.
9. [ ] Peng's benchmark for the three arms (user 11-27, told it did not separate the arms in October: "Continue in
   them anyway"; then, shown the cost, "Arms + ff2.1 on A241"). Files in
   `/project/trsosnic/yinhan/upside3_validation/peng_sc/` (README); jobs in remote_jobs.md §1 line 1.
   * **Force fields:** each arm's step-76 fixed point, the files its panels ran (`ff3_selection/params/<arm>u3_03`,
     `rama.dat` ff2.1's `996a607b`), staged md5-equal as `ff_2.1_ctrlu3` and `ff_2.1_nobpu3` in the validation tree's
     `parameters/` and `ff_2.1_bpmaxu3` only in `upside3-bpmax/parameters/`. October's Peng arms were the step-37
     releases, so they are not a like-for-like comparison. The reference is released ff2.1 at A241: its BBA and BBL
     native arms are `peng_a241`'s references (same bench, seed and tree), linked, and its other 30 run here. The A231
     ff2.1 runs predate A238 and A240, which change H-bond occupancy, so they are not the reference.
   * **Bench:** `/beagle3` `peng_a241/bench_run.py` (force field from the engine tree's `parameters/`, so the bpmax
     files are reachable only in their mode) with only its base directory changed; `bench.sbatch` sources the
     validation tree's `env_upside3.sh` or, for bpmax, `upside3-bpmax/training/env.sh`, and every chunk carries
     `--nice=30000` (priority about 70,400 against `ff3x_u3p`'s 100,500).
   * [x] **Checks** (13:20 11-27): BBA native's config written as `bench_run.py` writes it, under each force field's
     environment: ctrl and ff2.1 BP (1, 3 and 6 states a residue), nobp one state, bpmax `most_probable_state = 1`;
     each on its tree's binary (validation `4aaa2a5a`, bpmax `349bcaa3`), 100 tu finite (`static/`). `submit.sh plan`
     passed `--test-only` on 126 arms and the collector. After submission every written run config carries the
     expected flag (bpmax 1, the others 0).
   * [x] **Submitted** 13:26 11-27: 126 arms and the collector `collect.sbatch` (scores with
     `upside3_validation/peng/score/score.sbatch`, writes `peng_sc.txt` ending DONE).
   * [ ] **Read** when `peng_sc.txt` is DONE: first every arm's final frames (finite, KE/1.5kT; bpmax runs 1-2% hot by
     design, findings 1.38), then the rule.
   * **Rule, fixed before the data** (October's): mean TM-score at the bottom rung, native and de novo apart, paired
     over the 16 proteins with a 95% bootstrap interval over proteins and the Wilcoxon p (`compare_sc.py`, from
     `compare_peng.py`); an interval holding 0 reads level. Pairs: nobp against ctrl, bpmax against ctrl, bpmax
     against nobp, and each arm against ff2.1. The panels' verdict holds on Peng if nobp's interval against ctrl lies
     below 0 on either start and bpmax is level with ctrl; otherwise Peng disagrees and is reported as such.
   * **Cost:** the A231 bench took 239 chunks, about 33,000 CPU-hours and 10 days for 32 arms, and 35 GB, so these
     126 arms about 130,000 of the 336,834 SU left on 11-27 (`ff3x_u3p` runs on 798 CPUs, about 19,000 SU a day), and
     about 140 GB on `/project`.

### Phase 43 - why glpG TM4's fate changes from run to run (STARTED 2026-11-25, user)

User 11-25, shown ff2.1's TM4 at 0.88 in `glpg_a241_ff21` against 0.44 -> 0.05 in the 10-23 ff2.1 run (findings
10.79): "let's investigate what is wrong here. We assumed that this is a rama map issue, and it looks like something
heavily depends on random seeds."

**What the runs share.** Every glpG run uses `prep_seed 2026` and `randomseed 1`, prepares one stage 7.0 trajectory at
T 0.8647 (the first stage in which the protein moves) and starts all 48 REMD replicas from its last frame. Only 8-16
of the 48 walkers visit rung 0 in a block. So each run may be one sample of TM4, whatever the replica count.

**Hypotheses, each with its measure** (`/project/trsosnic/yinhan/checks/tm4_seed_20261125/tm4_seed.py`, read-only):
* H1, the preparation's one trajectory decides TM4 and the REMD keeps it: TM4 at stage 7.0's last frame against block
  1's rung 0, over every run.
* H2, runs are not reproducible (same force field, engine and seeds, different trajectories): the twin pairs
  (`ur_02`, `ur_00`, `sw_x303_hbst` and their failed copies) stage by stage.
* H3, TM4 is marginal and the REMD samples both states: walkers that unwind and come back within a block.
* H4, a defect at release: the residue and event at onset (glycine phi, C-N, contacts), read only if H1-H3 point there.

**Steps.**
1. [x] `tm4_seed.py` over 27 glpG runs (login node, about 20 s a run; checked on `glpg_a241_ff21`: rung 0 0.88 as
   `glpg_u3_block1.py`) and five twin comparisons (`tm4_seed.txt`, `tm4_seed_2.txt`, `twins.txt`; findings 3.16).
   H2 is ruled out: the runs are bitwise reproducible. H1 holds: the release trajectory sets block 1, r 0.80 over
   22 runs. H3 holds in part: walkers unwind and come back within a block, too slowly to forget the start.
2. [x] Reported 11-25.
3. [x] H4 (user: "can you find out what exactly caused TM4 to be unstable?"), read-only on the 30 runs: the onset
   (`tm4_onset.py`), each potential term's force on every helix's i -> i+4 spans (`tm4_force.py`, run on the Mac's
   stock build of the A241 source, since midway2 offered no start before 11-27; the build agrees with the cluster's
   on a glpG frame), and helix geometry with Upside's H-bond scores (`tm4_geom.py`). Findings 3.16: no local term,
   no glycine flip, no geometric strain and no depth effect singles out TM4; its broken state is favoured.
4. [ ] Next, for the user: (a) read-only, TM4's collective motion when it frays (tilt, slide, packing against its
   neighbours); (b) the intervention: about 16 seeds per arm from one stage 7.0 start, on one build and one machine
   (same seed, settings and machine reproduce bitwise, findings 3.16): ff2.1 as is, and ff2.1 with only TM4's three
   glycines' own maps changed at phi > 0, a diagnostic and not a release (memory: fix the map itself, maps
   independent); measured by how often a glycine flips and locks TM4 (`tm4_trap.py`, findings 3.16); (c) TM4's
   equilibrium from independent
   starts; (d) against experiment, not another model (findings 10.80): TM4's N-end opens at the midplane with its
   groups unpartnered, where the hybrid undercharges a broken H-bond by about 4-7 E_up against the measured cost
   (findings 4.12). That meets 4.14's condition for reopening the backbone-environment cost, and the decision is the
   user's. TM4's C-end is judged against glpG's HDX. The slim copies in
   `checks/tm4_seed_20261125/slim/` (5.3 G) go when this phase ends.

### Phase 44 - what fails or degrades in ff3x_u3r's checkpoints, and the next training (STARTED 2026-11-26, user)

User 11-26: "can we look at these failed ones, and the onces that got worse, and find out what caused them, and propose
a next round of training that will fix them? Even a ff re-design is OK for me."

**What fails** (findings 1.47): `ur_00` BBL and TM4, `ur_01` TM4, `ur_03` BBA (0.010 from `ur_02`'s 0.661), `ur_04`
BBA (0.000) and BBL; BBL at or below ff2.1's level from `ur_00` and falling within arms; test 1 down to ff2.1's level
at `ur_07`-`ur_09`.

**Steps** (read-only until the proposal is approved; files in `checks/ff3x_u3r_20261123/diagnose_20261126/`):
1. [x] Per-term stability on the BBA and BBL arms (`stability_terms.py`, `hb_split_bba.py`), findings 1.48: BBA's
   collapse is the H-bond energies' drift; BBL's epoch-0 drop is not explained to first order.
2. [x] Parameter trajectory (`param_traj.py`) and every group's NSE / DSE split (`split_groups.py`): the H-bond
   drift is NSE (E_alpha) plus DSE (E_beta); sheet mixing drifts 139% on the NSE alone.
3. [x] Test 1 by native class (`panel_by_class.py`) and per term on panel domains (`panel_stability.py`): the gain
   is helical at sheet's cost; `ur_07`'s fall is in helical domains, through the side-chain terms.
4. [x] TM4's glycine maps (`gly_tm4_maps.py`): alpha_L favoured in every force field.
5. [x] Proposal, approved 11-26 ("Approve the design. Make it, and wait for TM4 to see whether we use ur_02 as our
   starting ff."). The causes are in the objective, so they are fixed there (lesson 10.77):
   - (a) Priors centred on the start for the high-leverage groups, as the depth prior already is: H-bond energies
     and bias, sheet mixing, backbone burial, the environment scalars. Widths come from the tolerances measured
     (BBA flipped at 0.06-0.08 E_up per H-bond type).
   - (b) The DSE acts only on parameters its reference carries (the map depths). Its rows for terms the SARW lacks
     (H-bond, burial, side chains) push those terms to vanish from unfolded states, with no zero above 0.
   - (c) Glycine's depths start at a balanced alpha_L = alpha_R, with the push probed first (memory
     `probe-balanced-start`).
   - (d) Test 4 over 4 release seeds per checkpoint, for every checkpoint (user 11-28: "run the TM4 validations as
     well", "All, and each new epoch"; until then gated on tests 1-3); tests 2-3 also read the arm's last half.
     One checkpoint is taken at the end as the model, hopefully the last (user 11-29); a checkpoint whose
     validation is worse than a later one's is pruned: its validation runs and training steps deleted, its
     numbers kept (`checks/ff3x_u3p_20261126/pruned/README.md`; `up_00`-`up_02` pruned 23:01 11-29).
   - (e) Probes before any run: one step's gradients by group at the start under (a)-(c), then a 2-epoch pilot with
     the tests, then the full 80 steps.
6. [ ] The run, `ff3x_u3p` (`/project/trsosnic/yinhan/checks/ff3x_u3p_20261126/`, its README; run dir
   `upside3-train/training/ff3x_u3p`): ff3x_u3r's trainer with (a)-(c), the checkpoint tests with (d).
   - [x] Built; the one-protein login-node test (relaxation visit plus two epochs, `check.txt`) passes all six
     checks: contrast = native - free exactly with the DSE rows recorded, each step = param + Adam(data + prior) to
     0, priors fixed, depths on their DSE, glycine balanced to 2e-7, averaged files written.
   - [x] START `ur02`: `ur_02` passed test 4 (TM4 mean 0.865, last quarter 0.810; findings 1.47), so all four.
   - [x] Built from `ur02` 15:00 11-26 (`build_ff3x_u3p.log`: sources md5-equal, map `ur_02`'s, 39 glycine maps
     balanced), the test build deleted, the relaxation visit (the probe of (e)) submitted 15:00 (remote_jobs.md).
   - [x] Relaxation visit COMPLETED 20:40 (8 of 8). `set_priors.py` set the widths (E_alpha 0.010, bias 0.017,
     burial scale 0.0042; findings 1.48 last bullet). `probe_gly_step.py`: one round moves glycine's ln(M_L/M_R)
     0 -> +0.033 toward alpha_L (NSE +0.129, DSE -0.096); the Newton step is applied at ETA 0.5, so under linear
     response the rounds settle near twice that, about +0.07 (the most-pushed map about +0.2).
   - [x] User 21:05: "Bound it with a prior". A Gaussian prior on central glycine's balance alone, alpha_L minus
     alpha_R of every pooled central-glycine map's deviation and of glycine's shared offset, centred on the start;
     the basins' common depth stays the data's. `rama_basin.py` gains it (`state['gly_balance']`, its width;
     None leaves it out; `_balance` in the Newton step and the step gradient); `seed_u3p.py` sets the width unset;
     `set_priors.py` sets it by bisection so that the settled step (the Newton step at ETA 1) keeps every map's
     |ln(M_L/M_R)| within 0.05. Checks before any link: with the width None the update is bitwise the old one on
     the relaxation data; the prior's gradient and curvature match its penalty; the solved step satisfies its
     system; the settled balance within 0.05. Then re-seed from `.ndrd_start`, `set_priors.py`, report, the pilot.
     Done 22:10: re-seeded (equal to the first seed but for the width), the Adam widths unchanged, balance width
     0.0950 (settled +0.031, max 0.050), all four checks pass (`check_balance.txt`); trainer ConDiv.py `e7e6adf2`
     (docstring only), rama_basin.py `dd2b448d`.
   - [x] User 22:25: "Own data only" for the depths (findings 1.48: in ff3x_u3r the thinnest cells moved most, all
     through the shared offsets). The first pilot (22:11) cancelled 22:31 in its first step; `seed_u3p.py` folds the
     shared offsets into the deviations (offsets bitwise unchanged) and sets mode 'data' (1442 trainable depths);
     re-seeded, `set_priors.py` (Adam widths identical, glycine balance width 0.1915), `check_balance.py` all pass,
     `rare_cells_u3p.py`: no cell under 20 sites moves. User 22:36: "stick to the original value": the second
     pilot (22:35) cancelled 22:38; the seed also sets the 3598 cells under 20 sites back to NDRD (offset 0; they
     sat rms 0.348 from it at `ur_02`); re-seeded, the three scripts rerun, all pass. ConDiv.py `3f6c2255`
     (docstring only), seed `45ec3bcc`. The relaxation visit ran under `ur_02`'s thin-cell values (not rerun).
   - [x] User 22:50: "We do not need to set GLY. The training should be able to put the relative basin depth to
     the correct value" (lesson 10.81). The third pilot (22:41) cancelled 22:55; the glycine balancing and the
     balance prior removed (`rama_basin.py` back to ff3x_u3r's a63f2d6d, `check_balance.py` retired); re-seeded,
     `set_priors.py` (Adam widths identical), `rare_cells_u3p.py`. ConDiv.py `e7a6d41e` (docstring only), seed
     `eb110265`, set_priors `cb0a714e`; glycine starts at ln(M_L/M_R) +0.432.
   - [x] User 23:05: start from ff2.1, not `ur_02` ("since ur_02 already have the distorted rama map"; ur_02's
     supported cells sit rms 0.51 from ff2.1's map, much of it through the shared offsets, and its other groups descend
     from p57_09, trained on the pre-audit engine; the priors centred on the start would hold that). The ur_02 pilot
     (22:58) cancelled 23:10. The ur_02 build archived as `training/ff3x_u3p.ur02_20261126`; a fresh `ff3x_u3p` from
     ff2.1's five files (the files ff2.1's Upside 3 references used) and the map at NDRD (offset 0, ff2.1's library
     itself), mode 'data', glycine not set; `build_ff3x_u3p.sh` and `seed_u3p.py` take the ff2.1 start only. Then a new
     relaxation visit, `set_priors.py`, `rare_cells_u3p.py`, the pilot; tests 2-3 against ff2.1's Upside 3 arms.
     Done 23:16: built (`build_ff3x_u3p.log`: ff2.1's files md5-equal, round 0's library ff2.1's own file, written by
     the trainer it matches to 1e-6), its relaxation visit submitted; `read_bba_bbl_up.py` reads ff2.1 as the start
     without the duplicate "beside" line (checked on synthetic arms).
   - [x] User 23:30: a penalizing function in place of frozen depths ("I do not like the idea that completely frozen
     rama map parameters. I prefer to have a penalizing function"; chose "Replace the hard cut"). `rama_basin.py` mode
     'graded': every (map, basin) depth trains, no shared offsets, each under a Gaussian prior centred on ff2.1 whose
     width shrinks with its native sites n: sigma_mb = sigma_full sqrt(min(n_mb + 1, N_full) / N_full), one pseudo-site
     so a cell with no native data is held hard but not frozen. `set_priors.py` chooses (sigma_full, N_full) on the
     relaxation visit by the held-out proteins' map-level gap left after the settled step (as findings 1.29 chose the
     width), the hard 20-site cut as the baseline row. Checks before the pilot: modes 'data' and 'pooled' bitwise
     ff3x_u3r's module; the graded curvatures match the formula, finite everywhere, the constant at full support; the
     solved step satisfies its system; no depth frozen. Done 23:40: `rama_basin.py` `c3515c54`, seed `1248cf58`,
     set_priors `d9ce8a1f`, `check_graded.py` all pass on the ur_02 build's relaxation data; the ff2.1 run re-seeded
     graded (5040 trainable depths) with its pending relaxation visit held during the swap. The ff2.1 relaxation
     visit COMPLETED 04:42 11-27 (8 of 8); `set_priors.py` set the Adam widths and took (0.20, 400), the tightest
     pair of its grid, because its held-out score cannot choose when the step carries the DSE rows (findings 1.48);
     `check_graded.py` and `rare_cells_u3p.py` pass at it (cells under 5 sites settle within rms 0.01).
     Kept 11-27 at the user's "decide the best depth penalty for me": neither held-out score can choose (the DSE pull
     has no curvature), so the width is a tolerance: the loosest whose step costs held-out proteins no more NSE gap
     than the NSE fit removes (0.85%); 0.2 / 400 costs 0.54% (findings 1.48, `penalty_heldout.txt`).
   - [x] The pilot: the chain to 16 steps (2 epochs), clean 04:55-14:03 11-27. `up_00` and `up_01` pass test 1
     above ff2.1 (mean TM +0.007 [+0.002, +0.012] and +0.014 [+0.004, +0.025]); their tests 2-3 run.
   - [x] The full 80 steps, from step 16 (user 11-27: "you should continue training instead of stopping"; findings
     10.83): COMPLETED 01:08 11-30, every step clean; each epoch's tests submitted at its end (findings 1.49).
   - [ ] Choose the model among the checkpoints, hopefully `up_09` (user 11-29), once its tests are in;
     prune the checkpoints it beats. **`up_09` is adopted directly as the force field** if BBA, BBL and TM4
     all pass (tests 2-4) and its TM-score and Ca-RMSD on test 1's panel are better than ff2.1's, Peng's
     (both 95% intervals wholly on the better side) (user 01:20 11-30). Its tests lead our queue (user:
     "put last checkpoint at the beginning of the queue"). **`up_03` passes all four tests** (15:43 11-30, test 4
     0.714 / 0.711 over four seeds; findings 1.49) and its test 1 beats ff2.1 on both measures, so it is the
     model if `up_09` fails; BBA has fallen at each checkpoint after it (`up_06` fails tests 2 and 3).

### Phase 45 - enlarge the training and test sets (STARTED 2026-11-29, user)

User 11-29, after Jumper's visit: the most important thing is to enlarge both the training and the test set
drastically. Points: (1) use AlphaFold2's training/validation ratio (the user recalled about 75%); (2) AlphaFold
structures may enter, filtered by pLDDT and PAE; (3) the PI: Upside works only for small proteins, so larger ones
cannot enter blindly. User 11-29: "do not download them yet. prepare a list of proteins we plan to use only."
This line adds training data on purpose; the ff3.0 rule of keeping ff2.1's data (memory `same-data-same-workflow`)
does not bind it. Work dir `scratchpad/trainset_20261129/` (`lists/` downloaded tables, `scripts/` our code).

1. [x] AF2's ratio, read in the SI (findings 1.50): AF2 states no train/validation ratio and splits by date; 75% is
   the share of training examples drawn from its self-distillation set (25% PDB).
2. [x] Candidate pools counted from metadata only (findings 1.50): PISCES on Jumper 2018's rules today, and the
   AFDB v6 cluster representatives.
3. [x] Decisions (user 11-29 "ok. build it", on the proposal; findings 1.50):
   - AlphaFold structures are distillation from AlphaFold into Upside: training natives only (NSE targets); val and
     test are experimental. Self-distillation does not carry over to ConDiv (its step is zero on its own samples).
   - Training mix 75% AF / 25% PDB per size class, AF2's own number.
   - Split: whole CATH topologies held out, about 80/10/10 of PDB chains (ESM-IF1's rule). The 456's own folds could
     not all stay in training (they leave no folds to hold out), so a chain within 30% of one of the 456 is never held
     out instead; every ff3.x run starts from ff2.1, so its test proteins are new by sequence, as Jumper 2018's were.
   - Sizes: small 50-150 residues trained whole; large 151-500 trained as crops in a frozen context (`upside3.md`
     8.3.5 L5, needs its pilot), tested whole.
   - A ranked list: a budget takes ranks 1 to N in each (split, size, source).
   - Filters for a soluble single-chain dynamics force field, both sources: monomeric, no ligand or cofactor, no
     membrane, no disulfide (Upside has none), standard residues; AF: pLDDT and PAE (user: "make sure you filter
     them").
4. [x] The list, 4,521 proteins (`training/sets/expanded/`, findings 1.50; work dir and downloads in
   `scratchpad/trainset_20261129/`). PDB: train 1,294 (492 small, 802 large), val 188, test 187, 213 of 336 topologies
   held out. AlphaFold: every one of the 21,157 clusters tried (12.7 h at AFDB's rate limit), 2,892 pass, 2,852 after
   item 7 (1,227 small, 1,625 large), so the training mix is 69% AlphaFold (71% small, 67% large), short of 75%
   because the pool runs out. The repo's scripts rebuild the list byte for byte from the downloads and the confidence
   cache (checked 11-29, before item 7's step).
5. [ ] Checks that need coordinates, after the user allows downloads: Jumper's log Rg / log N outliers, exposed
   hydrophobic surface (unannotated oligomers), Foldseek fold leakage for the 1,852 training proteins with
   `fold_checked` false, the crop and context choice for large proteins.
6. [ ] Open for the user: draw AlphaFold and PDB 3:1 in the minibatch deal (AF2's 75% is a sampling probability), or
   train on the pools as they are (69%).
7. [x] Soluble proteins only (user 11-30, "check that we only have soluble proteins"; findings 1.50). The annotation
   filter missed 40 AlphaFold membrane proteins (11 with beta strands, 9 of them barrels; 29 helical), as UniProt
   gives many low-annotation entries no transmembrane feature. `build/af_tmbed.py` labels every kept AlphaFold region
   with TMbed (the authors' Swiss-Prot predictions, a local run for the 99 newer entries) and `assemble.py` drops any
   entry with a transmembrane residue. PDB chains unchanged: TMbed on every SEQRES finds no membrane-embedded chain
   (`pdb_tmbed_check.py`). The audit of every row against UniProt, RCSB keywords, TMbed and hydropathy is
   `scratchpad/trainset_20261129/scripts/soluble_check.py`. Open for the user: BAX (val) and two pore-forming toxins
   (test), crystallized in their water-soluble forms, stay unless dropped.

### Phase 46 - the trainer in the repo, with two training sets (STARTED 2026-11-29, user)

User 11-29: "Let's put the training code on the repo. Go to midway2, find newest version of training, put it in a
training folder in the repo. For the training dataset do not download all pdb structures, just keep a pdb list in the
repo. We will publish 2 models with 2 training sets, one with original upside training set (settled by Jumper), and
another is our expanded one (with AF structures)." This reverses 11-22's "Keep the training code out of upside 3 git".
Chosen 11-29: a publishable cleanup (trainer logic unchanged, docstrings describing the method as it is, scripts
site-neutral with paths as arguments), the trainer only (the checkpoint tests stay with the campaign).

1. [x] The newest trainer: ff3x_u3p's (`ConDiv.py` 6d146241, `rama_basin.py` c3515c54, md5-equal in the run's
   `trainer/` and the build directory `checks/ff3x_u3p_20261126/`); staged read-only in
   `scratchpad/training_pull_20261129/`.
2. [x] `training/` rewritten: `ConDiv.py` and `rama_basin.py` with docstrings and three comments rewritten, the code
   unchanged (syntax trees without docstrings compared equal); `build_run.sh`, `seed.py` (start, map and deal as
   arguments), `set_priors.py` (docstring only), `relax.sbatch`, `train_chain.sbatch` (job name, account and comments),
   `README.md`; the old port's ConDiv.py, train_chain.sbatch and `training/ff31/` (the ff3.1 trainer, superseded by
   rama_basin.py's modes) removed. `initialize` deals its minibatches unseeded, so the deal is a file and the seed
   recounts the native sites in its order.
3. [x] The two sets: `training/sets/upside456/` (`pdb_list`, Jumper's 456, and `minibatches`, ff3x_u3p's deal of 8 x
   57); `training/sets/expanded/` (`protein_list.tsv`, `heldout_topologies.txt`, `test_ids/`, the builder scripts in
   `build/`, README with rules, counts and the rebuild). The rebuild check found `af_annotation_filter.py` reading a
   renamed threshold (`whole_min`, now `size_min`, the same 50); fixed, and `af_confidence.py` now keeps each record's
   cluster in `af_train.tsv`.
4. [x] Verified 11-29 on the midway2 login node (`checks/repo_trainer_20261129/`, scratch runs deleted after): two
   builds give the same checkpoint (0 differences); against ff3x_u3p's seeded state only the depths' native-site counts
   differ, by summation order (max relative 8e-15; ff3x_u3p's came from an unseeded deal); `set_priors.py` on its
   relaxation visit reproduces every Adam width bitwise and the depth pair (0.20, 400). The live run untouched.
5. [x] `.gitignore` re-includes `training/sets/` and drops `pdb_list` and `ff31/`; `upside3.md`'s held-out row points at
   `training/ConDiv.py`. Edits unstaged.
6. [ ] Training the expanded set: the large proteins as crops (Phase 47), inputs built from the listed structures,
   and a minibatch size and `MB_PER_EPOCH` for the set. Waits for the user.

### Phase 47 - training on large proteins, as crops in a frozen native context (STARTED 2026-11-29, user)

User 11-29: "Investigate how we can train on large proteins." The design is `upside3.md` 8.3.5 L5 (rewritten 11-29);
the measurements and sources are findings 1.51.

Decisions proposed (11-29), with reasons:
- Large proteins train as one fixed contiguous crop of 80-100 moving residues each, the rest frozen at the native
  by `/input/fix_rigid`, the whole protein kept. 1,330 of the 2,427 are single domains, so domain cuts do not get
  them under 150. A crop's neighbourhood within 15 A is 94-100% of a protein up to about 260 residues, so trimming
  saves nothing. Crop CD is maximum composite likelihood (Asuncion et al. 2010).
- Crop visits are NSE only, MD only, with re-centering off. The engine refuses Monte Carlo moves and re-centering
  with fixed atoms, and pivots are accepted under 0.6% in the replicas the NSE reads. The small proteins stay whole,
  with their DSE, in every epoch.
- Contrasts are summed as now, with no per-residue normalisation: the crop bounds an example's weight.

1. [x] Investigation (findings 1.51): the large proteins' domains, the visit cost against N from ff3x_u3p's epoch 9
   (wall = 2.65 N^1.31 s), the crop neighbourhood on 20 natives, the engine's fixed-atom support, the literature.
2. [x] L5a pilot (11-30, midway2 broadwl, array 50325058, 18 cases COMPLETED; findings 1.51). Frozen context exact;
   crop contrast SNR (median 4.2 / 3.7 at 80 / 100 residues) and per-residue norm at or above the small proteins'
   (3.0); no visit refolds within 8,000 tu, the 456 proteins' included, so the crossing test separates nothing; crop
   ladders make 2-45 round trips where whole ones make none. A crop visit costs 1.07 times the whole-protein fit,
   which holds to 394 residues. M = 100 (same signal and cost per visit as 80, over more of each protein).
3. [ ] Trainer code for crops (L5's list), verified as Phase 46's was, after the pilot passes.
4. [ ] The schedule against the budget, the user's call. Estimated 11-30 (findings 1.51): an epoch is 73 steps of 57
   on 798 cores, about 71 h and 56,500 SU with size-sorted minibatches (200 h and 160,000 SU with random ones), and
   the relaxation visit one more pass; the balance was 260,115 SU on 11-30. Same number of updates as ff3x_u3p (80
   steps) with the relaxation: about 6.2 days and 118,000 SU. Ten epochs: about 620,000 SU, which does not fit on the
   CPU; GPU visits (Phase 48) would cost about a third. A link
   ends on time (Phase 48 item 4), since steps run 20-200 min.

### Phase 48 - the ConDiv trainer on the GPU (STARTED 2026-11-30, user)

User 11-30: "start implement, debug and validate a GPU version trainer"; "the trained ff should work on both GPU and
CPU, without a separate version for CPU and GPU". GPUs: midway3 `gpu` and midway2 `gpu2` for development and
validation, beagle3 allowed for production once its billing is read (user 11-30). Approved plan:
`~/.claude/plans/cozy-sparking-sundae.md`.

**Revised decision** (upside3.md 10.2 said "training stays on the CPU"): a visit's sampling may run on the GPU; the
parameter derivatives stay on the CPU. One `ConDiv.py`, one config layout, the same parameter files, minibatch and
hyperparameters on either engine, so every checkpoint is one force field for both. Reason: an expanded-set epoch is
about 60,000 SU on CPU, and batched GPU sampling costs about a third of that (findings 1.51).

Why the device refuses today's visit (11-30): `WallSpring` has no device port; the restrained replica's two extra
nodes break the one-graph rule; the SARW's zeroed tables break the shared-table rule; replica exchange requires one
atom count across the whole process.

1. [x] Engine: `WallSpring` on the device (`device_spring.cu`, `device_nodes.h`, `spring.cpp`); replica exchange
   checks atom counts per swap pair (`main.cpp`). The CPU's results unchanged (D1).
2. [x] Configs: the native-basin nodes on all 13 exchanging systems (spring constant 0 on the free ones); the SARW in
   its own process on the GPU. One layout for both engines.
3. [x] `ConDiv.py`: `build_visit`, `run_visit_cpu` / `run_visits_gpu`, `analyse_visit`; one `worker <engine>` entry
   for a protein (CPU) or a group (GPU); `run_workers` packs groups (`gpu_groups`, by n_res^1.31 under a device-memory
   model; minibatch 0 on 16 GPUs within 10% of balance); `Resources` reads `CONDIV_ENGINE`, `CONDIV_DEADLINE`.
4. [x] Scripts: GPU tasks from `slurm.args`, `RUN_DIR/engine`, links that end on time (`CONDIV_DEADLINE`, the step
   reached read back from the newest checkpoint), `build_run.sh ... ENGINE`; README.
5. [x] Tree `/project/trsosnic/yinhan/upside3-train-gpu` (11-30): the Mac's `src py parameters cmake tests` (186 files
   md5-equal), CUDA 11.5 build `obj_g10` (upside `b9354cd2`, libupside.so `499f655c`, no `set_fast_math`), its own
   `pyrt`/`.venv` with the training venv's packages, a `training/env.sh` for midway2, midway3 and beagle3 nodes
   (midway3 inherits Lmod's `module`; sourcing midway2's init file there would replace it).
6. [x] D1 Mac, all pass (11-30): host-backend build `dev17_home`; regress 0 of 4,260 arrays differ from
   `dev16_record.npz`; a 100 tu CPU visit of 2XF6, old trainer against new, same seed: free frames and every
   divergence array bitwise equal, DSE included; `device_v1.py` on the visit configs (restrained, free, SARW, and a
   26-system batch of two proteins, frames up to every contact past its wall): 0 failed; the GPU worker end to end on
   the host backend (2XF6 and 3A02 ladders in one exchanging process, no pair across ladders, the SARWs apart).
7. [x] D2 cluster: the CUDA build's CPU path bitwise against 17d672a0's record, no `set_fast_math`, `device_v1.py` on
   V100, K80, A100, A40, device memory against the model. Done 11-30: regress 0 of 4,064 arrays differ from the
   training engine's `rec_u1.npz`; no `set_fast_math`; V1 on the visit configs (2XF6, 3A02, 1RLW: each config, each
   ladder, all 39 as one batch) 0 failed of 85 configs on the K80, V100, RTX6000, and beagle3's A40 and A100. Device
   memory against the model, from D5's 32 groups of 14-15 proteins (17.8-19.0 GB predicted on 4 A100s; pass if no
   group's peak exceeds its `gpu_groups.txt` prediction): **passed 12-01**, peaks 0.64-0.84 of the prediction, from
   `d5_gpu.sbatch`'s sampler (each device process every 30 s; `d5_steps.py`).
8. [x] D3 visits: 12 proteins of the 456 set, 2 seeds per engine, contrasts and observables within the seed spread
   (Bonferroni 0.05). 11-30, 3 CPU runs against 7 GPU runs (midway3 V100 runs 1-3, beagle3 A100 runs 4-6, and run 7
   from item 12's two-component job): all 31 quantities agree (p 0.036-1.0, `d3_compare_3cpu_7gpu.txt`), KE/1.5kT
   means 1.0058-1.0070 against 1.0060-1.0064. **But two GPU runs hold a clash no CPU run does**: 3F5R's ladder in group
   gpu01 reached a CPU-evaluated potential of 13,063 E_up (run 4, rung 4, t 350, in the anneal) and 11,525 (run 5,
   rung 6, t 5285), each hot replica then climbing the ladder by exchange and relaxing within about 30 tu; the CPU
   runs' ladders peak at 468-561 (719-748 with the SARW), and 82 logged CPU training steps (about 4,700 visits) never passed KE/1.5kT 1.036. Not a stale
   pair list (the device rebuilds on displacement from its cached positions) nor the pivot's half kick (it computes
   its own forces). Reproduced bit for bit (64256203: run 4's group rebuilt and rerun to 400 tu on an A100, all 2,132
   status lines equal). The replica is walker 13 (3F5R's restrained replica, exchanged into the free rungs); between t
   340 (system 3, -343.8 E_up) and 350 (system 4) its chain tore: bond springs 8,592 E_up (104 before), angle springs
   3,659, omega 748, bonds 0.83-6.83 A, residues 74-78 collapsed (1.11 A). **Localised (11-30): not a GPU defect.**
   Exact restarts (`--restart-using-momentum`, step-count runs, the original frame grid) bisect the tear to one round,
   12829 to 12830 (KE x140). From the round-12829 state the CPU engine tears as the GPU does (potential 3,675 / 14,549
   / 28,596 against 3,616 / 14,320 / 28,154), and V1 at that state passes (0 failed). The force there is 25,655 on
   residue 66's CA at an ordinary energy (-330.6). It is the energy's gradient (central differences at 1e-5 A agree;
   the earlier 1e-3 A steps crossed the 0.0006 A gap), of an energy singular where two beads meet (findings 3.17). Its
   source: ASP80's placed point 304 and ASP66's point 251, 0.0006 A apart (0.47 A a round before), the bead pair's
   direction-dependent term having a 1/r derivative; BP converged.
   CPU training shows it too: ff3x_u3p's relaxation visits 1 tear in 456 (2QSW, 7,384 E_up), epochs 3-9 1 in about 3,200
   (4JF8, 2,038). The two engines' rates: D3's first four GPU runs tore 2 of 48 visits, both 3F5R on A100s, against 0 of
   36 CPU, so 12 visits of 3F5R were run on each engine (50325821 CPU, 64256576 GPU). **The CPU tears in 2 of 12**
   (maxima 18,522 and 2,561 E_up; the other ten 556-884), so at up_09 3F5R tears on the CPU engine too, and the GPU half
   (10:35) tears in 1 of 12 (peak 1,256 E_up): the same rate, Fisher p 1.0. With D3's runs 1-7 (3F5R 1,555 E_up in run
   7, one status line at t 2358; the other GPU ladders peak at 461-531, `d3_tears.txt`), 3F5R tore in 4 of 19 GPU visits
   against 2 of 15 CPU, Fisher p 0.67. **D3 passes; the tear is a force-field defect of both engines**, handed to a
   separate session (user 11-30; Phase 49, whose fix holds the round-12829 state for 2,000 rounds). The state is kept in
   `checks/gpu_trainer_20261130/localise_r4_gpu01/inspect/` (236 M; the restart sources deleted 11-30 once that session
   had its own copies in `checks/sc_core_20261130/`).
9. [x] D4 one step: GPU-CPU update cosine within the CPU-CPU and GPU-GPU cosines. **Passed 15:20 11-30**: `gpu_c`,
   `gpu_d` (4 A100s each, 97 min, no ladder over 1,000 E_up, KE/1.5kT mean 1.0049) against `cpu_a`, `cpu_b`: update
   cosines GPU-CPU 0.33-0.62 against CPU-CPU 0.42 and GPU-GPU 0.14, gradient 0.90-0.95 against 0.90 and 0.93; the
   same-engine pairs rank among the cross pairs, not above them (`d4_compare.txt`). Open, from a signed test made after
   the rule (`d4_signed_bias.txt`: per protein, GPU mean minus CPU mean, summed, relabelling null): D4's NSE contrasts
   lean GPU-ward in `bbenve` (-37 against a null sd of 17, p 0.03) and `dhb` (p 0.02), neither below the cut of 0.0056
   for 9 fields, with `hb` and the untrained `bbenvc` (which flips sign by engine in all four arms) at p 0.08-0.09; D3,
   with 7 GPU and 3 CPU runs of 12 of these proteins at `up_09`, finds none (p 0.57-0.73), while D4 puts the same lean
   on those 12 (`bbenve` -0.67 +- 0.41 a protein against D3's +0.12 +- 0.25). DSE fields show none. To settle, rule
   fixed 17:05 11-30 before the new arms ran (`d4_signed.py`, which reproduces the numbers above): the new arms alone,
   D5's first step (the same step on 4 A100s) and `gpu_a`, `gpu_b` (now 4 A100s each; on V100s they could not start
   before 12-02) against `cpu_c`, `cpu_d` (new sandboxes, the same trainer copy and checkpoint), one-sided in the lean's
   direction for `bbenve` and `dhb`: the lean is confirmed if either p is below 0.025. One arm at a time on each cluster
   (a step holds 85 G). D5's 8 steps against ff3x_u3p's log show the trained `bbenve` scale beside it.
   **The lean is CONFIRMED 08:12 12-02** (`d4_signed.txt`; `cpu_d` 50328496 ran 07:35-08:06, 1,861 s, 57 of 57
   divergences; `gpu_a`, `gpu_b` no tear, KE/1.5kT mean 1.0050). On the new arms alone, `nse.dhb` +12.7 against a
   null sd of 6.2, p 0.020; `nse.bbenve` -26.9 against 16.7, p 0.051. Beside, over all nine arms (two-sided): `dhb`
   p 0.002, `hb` 0.006, `bbenve` 0.008; DSE fields none (p 0.38-0.41).
   - Size (`d4_size.py`, `d4_size.txt`, deciding nothing): the GPU's summed NSE contrast is 30.4 for `dhb` against
     the CPU's 16.0, 66.7 against 40.4 for `hb`, and -190.6 against -159.2 for `bbenve`. The DSE terms these steps
     also carry are -99 to -106 (`dhb`) and 667 to 706 (`bbenve`).
   - Where (same file): spread evenly over the four GPU groups (`dhb` +3.2 to +4.2 each), and not with chain length
     (Spearman 0.04-0.15), so no group-packing effect or size trend shows.
   - D3 at `up_09` found none on 12 of these proteins (p 0.57-0.73), so the lean may depend on the parameters. The
     mechanism is not measured. Node parity passes per configuration (D2, D5), so the difference lies in the sampled
     ensembles, not in a node's value at a frame.
   - Consequence: one force field runs on both engines (node parity, D5's REMD means), but a GPU-trained step is not
     yet shown to equal a CPU-trained one. Next direction is the user's.
10. [ ] D5 epoch 0 (8 steps) on the GPU from ff3x_u3p's relaxed start (its `initial_checkpoint.pkl` and relaxation
    visits, sandboxed by `d4_sandbox.py make`), against ff3x_u3p's epoch-0 log; its averaged force field run on both
    engines (node parity, REMD Q/Rg). Revised 11-30 (user approved): the relaxation is not rerun, since D3 ran visits
    through the same `run_workers` path and the shared start makes the 8 steps comparable with ff3x_u3p's own; one
    beagle3 job, 4 A100s, 44 h wall (`d5_gpu.sbatch`), about 13 h at D4's 97 min a step. The first submission failed at
    start on a script bug (fixed 14:55); resubmitted 17:00 11-30 once `/project` was back under its soft quota (user:
    "run the remaining tests you need"). The averaged force field on both engines, rules fixed 17:20 11-30 before it
    exists, from `epoch_00_minibatch_07/averaged/`:
    - node parity: `v1_gpu.sbatch d5_a100 <averaged>` (its parameter directory now an argument) on a beagle3 A100, D2's
      85 configs at D5's parameters; pass at 0 failed quantities, as D2;
    - REMD: `d5_remd.py` (V3's `v3_run.py` on the training trees: the CPU tree's build on midway2, 14 cores and 1
      ladder a job, the GPU tree's on an A100 with 4 ladders) for proteinG, homeodomain and WWdomain, 4 ladders an
      engine, a tenth of Table S2's native duration (V3 took 4-10 h a CPU ladder, about 22 h a V100 job); one config
      a protein built once by `d5_remd.py prepare` and copied to every arm. Pass if `d5_remd_analyse.py mean`
      (V3's `v3_analyse.py`: Q, CA-RMSD, Rg, potential per temperature and T_mid) and `dist` (`v3_dist.py`'s deciles)
      each give a Bonferroni p above 0.05 per protein and over all. Tested 11-30 on the midway2 login node at a
      stand-in force field (ff3x_u3p's epoch-0 average): configs, 200 tu ladders, the resume, both analyses.

    **D5 ran 18:09 11-30 to 07:48 12-01** (64271783, beagle3-0003, 13 h 38 min; steps 5,867-6,231 s). Every step: no
    ladder over 1,000 E_up (maxima 614-834), KE/1.5kT 0.992-1.017 over 798 systems (`d5_steps.py`).
    - Against ff3x_u3p's log (`d5_compare.py`, `d5_compare.txt`). **The rule as fixed cannot decide past step 0.**
      Adam's first step moves each logged parameter by plus or minus its learning rate. All seven one-step runs (D4's
      five arms, D5, ff3x_u3p) agree on the signs, so D4's spread is 1e-8 or less. At step 0, D5 equals the others to
      that precision.
    - Through step 7, D5's bb env scale stays within 0.0019 of ff3x_u3p's (-0.2832 against -0.2813; ff3x_u3p moved it
      0.025 in step 0 and 0.001-0.009 a step after).
    - hb0, hb1 and dhb differ by at most 0.0068, 0.0085 and 0.0044 (ff3x_u3p's steps move them 0.0002-0.0100);
      hb0 lies below ff3x_u3p's from step 1 on, hb1 above from step 3. hb2 drifts to +0.015, so D5 moves it 2/3 as far as ff3x_u3p's -0.047 over the epoch. Rama depths are 0 in both, epoch 0 being round 0.
    - The sampled diagnostics lie mostly within D4's step-0 spread about ff3x_u3p, the excursions of both signs, but
      for the sheet mean, which runs +0.013 to +0.014 from step 2 on (spread 0.008).
    - With one run per engine, nothing here separates a GPU bias from run-to-run drift. That separation is D4's
      signed test (item 9) and the REMD below. A replicate 8-step epoch would measure the drift, if wanted (user).
    - Node parity **passed 12-01** (64302583, A100, 85 configs, 0 failed quantities).
    - REMD **ran 08:00 12-01 to 03:59 12-02**: CPU ladders 4.0-6.2 h, the three A100 jobs 19.1-20.0 h (4.6-5.6 tu/s,
      V3's V100 speed).
    - `mean` **passes** (`d5_remd_mean.txt`): Bonferroni 1, 1 and 0.25 per protein (proteinG, homeodomain,
      WWdomain), 0.75 over all 171 comparisons. The largest difference is WWdomain's Rg at T 0.70, GPU 0.14 A lower
      (-4.7 SE, p 0.0044). T_mid differs by at most 0.010 (proteinG, GPU lower, -1.8 SE).
    - `dist` **fails as fixed**, on WWdomain alone (`d5_remd_dist.txt`; proteinG and homeodomain Bonferroni 1).
      WWdomain's Q at T 0.956, decile 0.8, is constant within each engine and one native contact apart: 4 of 47 on
      every CPU ladder, 3 on every GPU one, which `v3_dist.py` scores p 0 by design. Its 200 other comparisons have
      p 0.0016 or more (Bonferroni 0.33).
    - Measured, deciding nothing (`d5_remd_qcdf.py`, `d5_remd_qcdf.txt`): at that temperature the fraction of frames
      at 3 contacts or fewer is 0.790 +- 0.007 on the CPU and 0.806 +- 0.004 on the GPU (sd over 4 ladders; Welch
      p 0.009 as one comparison). The 0.8 quantile falls between the two, so each engine's decile lands on a different
      contact count. At 0-5 contacts the GPU's fraction is the higher at every count, with p 0.009-0.87.
    - Whether this decides is the user's call. The rule is not changed after the result.
11. [ ] D6 beagle3 billing and QOS read and reported before any beagle3 training. Read 11-30: QOS `beagle3` 32 GPUs,
    256 CPUs, 8 nodes a user, 2-day wall; charged to pi-trsosnic; Slurm bills a job there as on midway3 `gpu`
    (`billing=4` for 1 GPU, 4 CPUs, 32 G on both). The posted SU rate is pending. D3 and D4 GPU arms added on
    beagle3's A100s (the production card) since midway3's queue put them at 16:30 and 03:24 12-01. The beagle3 QOS
    caps a job at 4 GPUs (`MaxTRES gres/gpu=4`), so a training step there, one job, gets at most 4 A100s; midway3 `gpu`
    allows 16 a job. beagle3's posted charges still pending at 17:05 (`accounts usage -bypartition` lists no beagle3
    after D3, D4 and item 12 ran there, while `gpu` shows 13,201 SU; Slurm's `billing` there is the CPU count).
12. [x] A step on several beagle3 jobs' GPUs (user 11-30: "proceed"). Why: with one 4-GPU job a step, a 57-protein step
    takes 97 min on beagle3 (D4) against 36 min on the CPU (findings 1.51), while 8 such jobs (the QOS's 32 GPUs, 8
    nodes, 256 CPUs a user) would take about 36 min (measured below, findings 1.51). Design: a Slurm heterogeneous job,
    whose every component counts as a job for limits (Slurm's heterogeneous-jobs page), so `slurm.args` lists up to 8
    components of 1 node and 4 A100s joined by ` : `, one GPU type for all (the memory model reads the batch node's
    GPUs). Only the dispatch changes:
    - `ConDiv.py` `gpu_slots`: the GPU tasks of every component (`SLURM_HET_SIZE`, `SLURM_NTASKS_HET_GROUP_k`,
      `SLURM_CPUS_PER_TASK_HET_GROUP_k`), each group's srun given its component's `--het-group=k`; a plain job keeps
      today's flags exactly. Groups, workers, configs and analysis unchanged.
    - `train_chain.sbatch`: the deadline from the earliest component's end (`squeue` lists one line a component), and
      the successor's `--parsable --dependency` placed before `slurm.args` so they belong to the first component.
    - README: the beagle3 example.
    Rejected: a job array a step (each step would queue), and long-lived worker jobs pulling tasks from files (a task
    queue to build and keep correct). The cost: all components start together, so a link waits for 8 free nodes.
    Test, pass rule fixed first: the D3 visits (12 proteins at up_09) from a copy of the new trainer in one
    heterogeneous job of 2 components x 3 A100s; the QOS starts it (6 GPUs, above the 4-GPU cap); 6 groups; `sacct`'s
    steps show each worker on its component's node with 1 GPU and 8 CPUs; every visit returns 0; as a seventh GPU
    replicate `d3_compare` still passes and KE/1.5kT is in D3's range; the deadline and an `sbatch --test-only` of the
    successor's command parse. **Passed 11-30** (64261300, beagle3-0012 and -0020, 37 min): every point holds (item 8's
    3 CPU against 7 GPU compare; KE/1.5kT mean 1.0058, max 1.024; the deadline 600 s before the components' shared end;
    the successor verified for both components, QOS `beagle3-prio`). `train_chain.sbatch` (314e8f61) against stub
    `squeue`/`sbatch`/`scancel`/`python3` on a login node (`chain_stub_test.sh`): first link, a heterogeneous job's
    earlier end, target reached (successor cancelled, `after_training` submitted), target already met, three stuck
    links: all as intended. Synced 11-30 into the GPU training tree's `training/`, once D3's V100 runs had ended:
    `ConDiv.py` dcc50594, `train_chain.sbatch` 314e8f61, `README.md` 325470fb; its `env.sh` and engine b9354cd2 (=
    17d672a0's source, the reference D3-D5 validate) unchanged, and D4 and D5 run their sandboxes' own trainer copies.
    Phase 49's `bead_interaction.h` changes results, so a GPU tree for the fixed engine is a deliberate rebuild with its
    own regress record and V1 (another session's note, 11-30).
13. [x] Find D4's lean (user 12-02: "continue debug to address the CPU and GPU difference"). Measure, do not assert;
    every step on existing data or the Mac first, cluster jobs only where a GPU is needed.
    - [x] Ruled out by reading the code: the host work of a round (frames, pivots with fresh forces, exchanges with
      fresh energies, the anneal) is one code path for both engines; the device thermostat matches `apply` (same
      keys, scales, skipped atoms); the device pair lists rebuild on displacement at every evaluation, so swaps and
      pivots cannot leave them stale; BP restarts from the probabilities every evaluation; per-system seeds are a
      hash of (seed, system). The two trees' `src` differ only in the GPU-trainer files, `py` and `parameters`
      not at all, and both hold the pre-A242 `bead_interaction.h`; the analysis library's parameter derivatives
      are in D2's regress (0 of 4,064 differ). Every arm ran its own seeds.
    - [x] Where in the visit (`d4_status.py`, `d4_status.txt`, status lines over the second half): temperatures and
      KE/1.5kT equal on every system. The GPU's free T0 replica holds 0.18 fewer H-bonds a frame (p 0.014), its
      rungs 9-10 near the Tm more folded (rung 9: +1.3 H-bonds, Rg -0.81 A, potential -9.6, p 0.005-0.008); none
      survives Bonferroni over the 52 tests (smallest 0.26).
    - [x] Same start, same seed, one build, CPU engine against `--gpu` on the Mac's host backend (`lean_pair.py`;
      dev17 home = the GPU tree's source): 2XF6's visit (13 systems) at the visit's schedule and at full temperature,
      and group `gpu00` (14 proteins, 182 systems, D4's batch). Every system agrees to rounding at the first frames
      (3e-6 to 7e-5 A) and parts smoothly by chaos, with no step at a thermostat, pivot, exchange or the anneal and
      no protein or system apart. The device code is the CPU's method, at D4's scale too.
    - [x] No index effect (`d4_size.txt`): a protein's lean does not follow its ladder's place in its device process
      (Spearman p 0.25-0.73 for `bbenve`, `dhb`, `hb`). D3's status lines (`d3_status.txt`, 3 CPU and 7 GPU runs)
      show none of D4's pattern (free T0 H-bonds +0.03, p 0.79; rung 9 -0.15, p 0.67).
    - [x] The real GPU at D4's scale (64383300, beagle3 A100, 24.6 min, billing 8; `lean_gpu.sbatch`, work
      `lean/gpu00/compare_*.txt`). D3 (no lean) differs from D4 and D5 (the lean) in three things at once: 4 proteins
      a device process against 14-15, `up_09` against the start's parameters, native starts against relaxed frames;
      V1 never exceeded 39 systems. So `gpu00`'s 182 systems were built as D4's first step built them (its trainer
      copy, step files, Rama library and relaxed frames) and run by the GPU tree's build from one start and seed:
      - `--gpu` twice at one seed, the visit's schedule, 400 tu (80 pivot and exchange rounds): **bitwise equal** in
        all 297 frames and 182 systems. No race.
      - CPU engine against `--gpu`: every protein within 8e-6 to 8e-5 A at the first frames, parting smoothly by
        chaos as on the Mac (full temperature: 2.4e-2 A at 1 tu, the Mac's host backend 1.5e-2); the first exchange
        decided differently is at the first exchange round (5.1 tu, cold trajectories 0.6 A and 5 E_up apart).
      The device is the CPU's method on the A100 at D4's batch size; no per-step defect, index effect or race.
    - Where this leaves the lean: no mechanism found. Its evidence is the one pre-registered test (`dhb` p 0.020,
      `bbenve` 0.051 on the new arms); the nine-arm p of 0.002 includes the four arms the lean was found on. D3, D5's
      REMD means and the status lines after correction show none. Not ruled out: a rare event (an edge case met once
      in thousands of tu, which 30-400 tu would miss) or a false positive. A replication with more arms, its rule
      fixed first, would decide between them; it costs allocation, so it is the user's call.
    - **Decided 12-02 (user: "go with your recommendation")**: no replication now. The tear-fix retrain stays on
      the CPU trainer (ff3.4, `upside3-train-core`, A242's `bead_interaction.h` `376df060`), and the GPU trainer is
      not used for production. The replication (4 CPU and 4 GPU arms of D4's step 0, the same one-sided rule on the
      new arms alone, cut 0.025; about 1,650 SU on midway2 plus four 4-A100 jobs) runs when the GPU trainer is
      wanted for production, on a GPU tree rebuilt with A242 (item 12's note: its own regress record and V1).
      D5's REMD decile (item 10) and the replicate epoch go with it. Recorded in Known Errors / Blockers.
14. [x] Both signals again on the tear-fixed engine (user 12-02 12:2x: "yes. keep working on get it resolved"). Why
    there: production runs on A242's engine (ff3.4 trains on it) and the old engine is retired, so what decides is
    whether CPU and GPU agree on the fixed one. This does not decide whether the old engine's lean was real. Rules
    fixed 12:25 12-02, before any job of this item runs. Check dir `/project/trsosnic/yinhan/checks/gpu_core_20261202/`
    (copies of the old scripts, only tree, record and paths changed).
    - [x] a. Tree `/project/trsosnic/yinhan/upside3-train-gpu-core`: `upside3-train-core`'s `src py parameters cmake
      tests` (md5-equal to the Mac's; against `upside3-train-gpu` only `bead_interaction.h` differs, 376df060),
      `upside3-train-gpu`'s `training/`, its `pyrt` and `.venv` linked (absolute paths inside); CUDA build `obj_g11` by
      `build_gpu.sh`'s recipe, no `set_fast_math`. **Built 12:33 12-02**: upside `9a384f45`, libupside.so `3ab560c5`,
      compilers, CUDA archs and flags as `obj_g10`.
    - [x] b. Before any arm: regress of its CPU path on U1's 28 fixtures against `sc_core_20261130/rec_core.npz`
      (ff3.4's engine 20850f77), pass at 0 of 4,064 differ; `device_v1.py` on an A100 on D2's 85 visit configs plus
      3F5R's tear state (bead pairs inside the first knot, where A242 acts), pass at 0 failed. **Both passed 12:50**:
      regress 0 of 4,064 differ (`compare_core_gpu_core.txt`); V1 86 configs, 0 failed (`v1_a100/`; tear state 408
      quantities, worst 5.0e-6 against its rounding scale 6.9e-6).
    - [x] c. R1, D4's step: 8 new sandboxes by `d4_sandbox.py make` (D4's trainer copy 5360c086, ff3x_u3p's seeded
      checkpoint and relaxation frames), so only engine and seeds differ from D4; both engines on the new build (CPU
      57 x 14 on broadwl with `--nice`, GPU 1 node of 4 A100s as D4), each engine's 4 arms one `afterok` chain, every
      job starting only with 250 G free on `/project` (read by `df`, the distance to the hard limit, not the soft
      quota). **Rule**: `d4_signed.signed` on the 8 new arms alone, one-sided in D4's direction (`nse.dhb` GPU higher,
      `nse.bbenve` GPU lower); confirmed if either p < 0.025. Beside, deciding nothing: every field two-sided, update
      cosines, status lines.
      **Not confirmed (08:27 12-03, `r1_signed.txt`)**: `nse.dhb` -0.10 (null sd 4.64, p 0.51; D4 +12.7, p 0.020),
      `nse.bbenve` -1.9 (sd 11.7, p 0.43; D4 -26.9). Arms 03:35-08:26 12-03, each DONE with 57 divergences, KE/1.5kT
      0.993-1.015, peak status potential 714 E_up, no error line (`arm_health.sh`). Beside: no field two-sided below
      0.17; update cosines across engines within the same-engine range (all-group gradient CPU-CPU mean 0.938, GPU-GPU
      0.927, CPU-GPU 0.937; `r1_compare.txt`); status lines (`r1_status.py`, 52 tests) smallest p 0.014 (potential,
      system 4), none past Bonferroni (0.001); the GPU's potential is higher in all 13 systems, by 0.15-4.6 E_up
      (ladder systems exchange, so the 13 are not independent).
    - [x] d. R2, WWdomain's REMD: D5's config (`d5_remd/input`, D5's averaged force field), `d5_remd.py`'s protocol;
      4 CPU ladders (seeds 5-8, 14 cores) and one A100 job of 4 ladders (seed 102), all on the new build. **Rule**: per
      ladder the fraction of frames at 3 native contacts or fewer at T 0.956; one-sided Welch, GPU higher; confirmed
      if p < 0.05. Beside: `d5_remd_analyse.py` mean and dist.
      **Not confirmed (08:37 12-03, `r2_qcdf.txt`)**: CPU 0.7948 +- 0.0104, GPU 0.7889 +- 0.0103 (sd over 4 ladders,
      3,200 frames each), one-sided p 0.78 (D5: 0.790 against 0.806, p 0.0044); 0-5 contacts two-sided p 0.45-0.89.
      Runs: CPU 17:25-18:11 12-02, the A100 job 08:35 12-03 (19.7 h), every replica KE/1.5kT 1.000-1.010, no error
      line. Beside (`r2_analyse.py`, a copy of `d5_remd_analyse.py` on R2's runs): mean passes (smallest p 0.016 of 57,
      Bonferroni 0.9; D5 0.0044, 0.25) and dist passes (smallest p 0.0025 of 204, Bonferroni 0.5), where D5's WWdomain
      dist failed (p 0 to print precision of 201); `r2_mean.txt`, `r2_dist.txt`.
    - **Outcome (read 08:38 12-03): neither confirmed.** On the tear-fixed engine CPU and GPU agree in both tests, so the
      GPU trainer is cleared on these grounds; D6 (beagle3's SU rate) still comes before beagle3 production. Whether
      the old engine's D4 lean and D5 decile were real stays undecided (the old engine is retired; no cause was found
      on it, item 13). Cost: midway2 4 steps of 31 min at 57 x 14 and 4 ladders of 4 h; beagle3 4 steps of 97 min on 4
      A100s and one 19.7 h A100 job.

### Phase 49 - the side-chain core singularity: fix the engine, retrain on the CPU (STARTED 2026-11-30, user)

The chain tears (findings 3.17) come from `quadspline`'s angular term keeping its amplitude inside the first radial
knot, where it depends on the direction of a vanishing displacement (force ~ 1/r); ff2.1 has it too. User 11-30:
"yes. implement it and re-train it. Use CPU as the GPU training is still debuging."

Decisions:
* The fix is the smoothstep envelope (findings 3.17): inside the first knot the angular amplitude is multiplied by
  x^2 (3 - 2x), x the spline coordinate, which meets the clamp's value and zero slope at x = 1. One edit in
  `bead_interaction.h` serves the side-chain pair and the coverage terms, CPU and device. Every pair beyond the first
  knot is evaluated as before, so ff2.1 files keep working (an Upside 3 departure, verified as one).
* No core prior in this retrain: it would change FF2's training (memory `ff3x-map-only`); a separate decision.
* The retrain runs in a new tree, `/project/trsosnic/yinhan/upside3-train-core` (the Mac working tree with the fix,
  CPU build on midway2, the training tree's venv copied), because `upside3-train`'s engine 17d672a0 is the GPU
  validation's CPU reference (Phase 48) and must not change under it.
* The run is `ff3x_u3c`: ff3x_u3p's recipe exactly (ff2.1 start, `common/rama.dat`, FF2's inputs, `upside456` and its
  minibatches, `build_run.sh` + `seed.py` + `set_priors.py`, 80 steps), the engine the only change. Checkpoints `uc_EE`.

1. [x] Engine edit (`quadspline`, `quadspline_param_deriv`; `bead_interaction.h` md5 `376df060`). Ledger A242.
2. [x] Mac (11-30, `scratchpad/sc_core_20261130/`): regress against `dev17_record.npz` (the same source before the
   edit) 329 of 4260 arrays; all 19 moved static frames hold a core edge, none that does is unmoved; the moved runs
   diverge within a round of a core visit or at the first exchange with a partner that did. `node_fd.py` on the
   rotamer term at rounds 12829 and 12828: 0 bad force directions (18 before). `device_v1.py` host backend 0 failed.
3. [x] midway2 (11-30): tree `upside3-train-core` (Mac `src py parameters cmake tests`, the trainer `dcc50594` and
   `train_chain.sbatch` `314e8f61`, `upside3-train`'s `env.sh` and `.venv` copied, paths rewritten), CPU build upside
   `20850f77`, libupside.so `fd876609`, compile flags identical to U1's, no `set_fast_math`. Regress against
   `rec_u1.npz` 255 of 4064 arrays, 16 moved static frames all with a core edge (50326800, 50326802). Reproducer:
   from round 12829 the old tree tears in 4 rounds (39,847 E_up), the fixed one holds 2000 rounds (-361 to -187).
4. [ ] `ff3x_u3c` (`upside3-train-core/training/ff3x_u3c`): built and seeded 10:53, equal to ff3x_u3p's seeded
   checkpoint but for paths and the prior widths `set_priors.py` sets after the visit. Relaxation 50326805 PD
   (`--test-only` start 02:16 12-01, about 5 h); gate 50326808 afterok: tears over the 456 visits (`relax_tears.txt`),
   `set_priors.py` (`set_priors.log`), then `train_chain.sbatch ... 80`.
   **Gate HELD 15:56 11-30 by the user** (relayed by the Rama-map session, verified `JobHeldUser`): the user wants the
   retrain from ff2.1 with a weaker Rama depth prior (v2: the GLY alpha_L / alpha_R depths free to move, thin cells such as
   PRO beta and PRO alpha_L held), merged with this fix ("I want to merge this train with tear debug"); the design is
   `GroupMeetings/next/rama_prior_v2.md` (MacBook session `upside2-md-04`). Nothing is released or restarted until the
   user approves the v2 prior and its seed / `set_priors` change. The relaxation COMPLETED 15:59 (8 of 8 minibatches,
   456 visits, no tear; findings 3.17), so a v2 run could reuse it.
5. [ ] Each epoch's tests beside the training (memory `keep-training-while-testing`), on the fixed engine (user 11-30:
   "1. connect to midway2 and monitor job 2. do the test"). ff3x_u3p's (`checks/ff3x_u3p_20261126/submit_ckpt_up.sh`)
   run on the Upside 3 tree `/beagle3/.../upside3` (engine 4aaa2a5a / 51fabcb2), which `up_09`'s running arms and TM4
   blocks read, so it cannot change under them. Since bead pairs sit inside the core in 54-78% of 3F5R's frames, the fix
   moves dynamics broadly, so tests 1-3 compare against ff2.1 rerun on the fixed engine (test 4 is absolute, 0.645).
   Check dir `/project/trsosnic/yinhan/checks/ff3x_u3c_20261130/`.
   - [x] a. Test tree `/project/trsosnic/yinhan/upside3-core` (11-30): the Upside 3 tree's `src` (equal to the training
     tree's but for the GPU session's CPU-neutral files) with only `bead_interaction.h` replaced (`diff -r`: that file
     alone), its `py cmake tests example` copied, `parameters`, `pyrt`, `.venv` linked to it, `env_upside3_core.sh`;
     upside `057f8add`, libupside.so `0fc95edc`, flags equal to the training build's. Regress against `rec_core.npz`
     (the training engine): 0 of 4064 arrays differ, so the tests run the engine ff3x_u3c trains on.
   - [x] b. Copies of the test scripts, only paths, environment and job names changed (each diff read):
     `ff3_selection/panel_u3c.sbatch`, `read_t1_uc.sbatch` (reference `uc_ff21`), `upside3_validation/peng_core/` (arms;
     ff_2.1 from the tree's `parameters/`), `read_bba_bbl_uc.{sbatch,py}` (reference ff2.1's core arms),
     `submit_tm4_uc.sh` (five `run.py` lines, checked on the template), `submit_ckpt_uc.sh EE`.
   - [x] c. The ff2.1 references on it, submitted 11:11 11-30 (files md5-equal to the training start): panel `uc_ff21`
     50326829, arms 50326830 / 50326831.
   - [x] d. The watch (11-30): cron `c63c3aa6` (hourly at :41) with the probe `u3c_watch.sh`, and the poller
     `u3c_event_watch.sh`; at each epoch end `submit_ckpt_uc.sh EE` once, after a disk check (48 G an epoch; ask the user
     below 150 G). The ff3x_u3p watch (session `rama-map-jctc-paper`) was asked to leave `ff3sel_uc_*`, `uc_*` out.
   - [ ] e. Each `uc_EE`'s four tests read, against `uc_ff21` and ff2.1's core arms; the adoption rule as `up_09`'s.

### Phase 50 - does ff2.1's Rama error cancel across native contexts? (STARTED 2026-11-30, user)

User 11-30: "run the test you proposed", for the claim that NDRD carries fold selection a context-free map cannot
train out (findings 1.9, 1.15-1.16). ff3x_u3p's map step found nothing on held-out proteins (findings 1.49), which
the claim explains only if the map's error has opposite signs in different native contexts and cancels in each
map's gradient. Read-only; files in `/project/trsosnic/yinhan/checks/rama_context_20261130/`.

**Data.** ff3x_u3p's relaxation visit: ff2.1's five files and NDRD's map on Upside 3, all 456 proteins, each
residue's `depth_nse_gap` (its share of the map update's data gradient, both map slots) and its native-restrained
and free basin populations.

**Measure.** A residue's native context is its basin in the native structure (its own dihedrals, weight > 0.5), so the
label does not share the restrained replica's noise with the gap; 1.15's restrained-population label is a check. For each
residue type X and basin b: the gradient the trainer sees on X's maps (its residues' gaps summed over both slots),
and its parts by context. Free replicas fray every helix and move every extended residue, so a raw context split
has opposite signs for every type. The map-specific part is X's mean gap in context k minus the other types' mean
gap in k; its pooled sum S and its summed magnitude M (memory `stratify-basin-gaps-by-native-state`). Bootstrap over
proteins, training (410) and held-out (46) apart; glycine's alpha_R context also on helix-interior sites.

**Rule, fixed before data.** The claim's mechanism holds for (X, b) if two contexts' specific parts have opposite
signs with 95% intervals excluding 0 on the training proteins, the held-out proteins agree in sign, and |S| < M/2.
It fails for glycine alpha_L, the claim's case, if no such pair exists.

1. [x] Script `rama_context.py`: its per-type sums equal the trainer's own scatter (9e-16 over the 456 proteins).
2. [x] Run 11-30 (18 s on the login node, 100 MB). **The mechanism fails for glycine alpha_L** (findings 1.52): its
   specific part is positive in every context, training and held-out, |S|/M 1.00. The raw opposite signs of 1.15 are
   the free replicas' generic loss of native basins: glycine's raw pull +0.0105 is its own +0.0382 plus a generic
   -0.0276. 4 of 84 other pairs pass, all small. Next, the user's: the selection claim's absolute test needs a
   selection-free glycine reference (the TM4 swap with four ff2.1 seeds, Phase 43 step 4(b), or all-atom maps).

### Phase 51 - which trained group carries ff3.3's test 1 gain? (STARTED 2026-11-30, user)

User 11-30, on whether ff3.3's gain is the Upside 3 rewrite: "yes. let's run the cheap runs first". The engine alone is
accuracy-neutral (released ff2.1 0.679 on Upside 3 against 0.681 on Upside 2, p 0.51; Phase 42 item 7), so the
+0.028 TM of `up_03` over ff2.1 is in its trained files. Files in `/project/trsosnic/yinhan/checks/swap_u3p_20261130/`.

**Design.** Six force fields, each ff2.1's six files (`ff3_selection/params/u3_ff21`, the test 1 reference's own)
with one of `up_03`'s in place: `sw03_sc` (sidechain.h5), `sw03_env` (environment.h5), `sw03_hb` (hbond.h5),
`sw03_sheet`, `sw03_bbenv` (bb_env.dat), `sw03_rama` (rama.dat). Each runs test 1's 44-domain panel
(`panel_u3.sbatch`, dt 0.015, 4 seeds, Upside 3 libupside.so 51fabcb2 as `u3_ff21` and `up_03`) and is read against
`u3_ff21` (`read_t1.sbatch`, afterok). `up_03` because the gain is whole there (+0.028) with the least change from
ff2.1 (findings 1.49). About 49 min on 28 CPUs and 11 G a panel, 66 G in all (358 G free at 14:20).

**Reading.** A group carries the gain if its swap alone moves mean TM by a resolved amount toward `up_03`'s +0.028;
the six swaps' sum against +0.028 says whether the groups add or interact. Interactions would need the reverse
swaps (`up_03` with one ff2.1 file), not run yet.

1. [x] Staged and submitted 14:14 11-30 (`stage_submit.sh`, `stage.log`, `submitted.log`): panels 50327369-79 (odd),
   reads 50327370-80 (even, afterok); `--test-only` start 21:32. Jobs in remote_jobs.md.
2. [ ] Read the six test 1 files; report.

### Phase 52 - ff3.4: ff2.1 retrained on the tear-fixed engine with a weaker Rama prior (STARTED 2026-11-30, user)

User 11-30, shown that ff3.3 left the Rama library at ff2.1 (median 0.15% of a map's probability moved) and that its
44-domain gain is its side-chain file (Phase 51: sidechain.h5 alone +0.027 TM, rama.dat alone +0.008, unresolved): "the
spring pulling the rama map is too strong ... re-train from ff2.1, but do not pull this hard ... allow the points on rama
map we knew is defective (GLY alpha L and R) ... very few data points like PRO beta, PRO alpha L ... held tighter";
"do not train from here. check it and write it as a md file. I want to merge this train with tear debug"; "you can send
the trainer here, just make sure it has the tear repair"; "make this run ff3.4". The design, its check and the
implementation steps are in `ff34.md` (repo root).

1. [x] ff3x_u3c's gate 50326808 held 15:56 11-30 (its relaxation ran on and finished 15:59), so no chain starts on the
   old prior; the tear-fix session acknowledged.
2. [x] Check (read-only, on ff3x_u3c's relaxation visit; the script reproduces penalty_heldout.txt's ff3.3 row on
   ff3x_u3p's visit): `ff34.md` "The check". The first proposal gave glycine shared offsets of its own; withdrawn (user,
   after 16:38: "you treat GLY alpha R and L differently with others ... use it as a measurement"; findings 10.85). The
   uniform check (`ff34_uniform_check.py`): under one law glycine makes 51% of its free move at 0.50 / 100, held-out
   native gap left 1.118 (ff3.3 1.000).
3. [x] Decisions (user 11-30): 16:30 the thin cap under 5 sites at 0.01, ff3x_u3c's gate cancelled, "Build, check,
   launch" from this session (its 0.50 / 400 and glycine's shared offsets withdrawn); about 17:00 the law 0.50 / 100
   for every residue.
4. [x] The implementation (`ff34.md` "Implementation"), 16:10-17:04 11-30: trainer edit checked (bitwise for old
   states; ff3.4's step reproduced; one round's update and library), run `upside3-train-core/training/ff34` built and
   seeded (equal to ff3x_u3c's but for paths and the design), relaxation visit hard-linked, gate 50328005 (tears 0),
   test watcher 50328011; ff3x_u3c's gate cancelled. After the correction the chain 50328009 was held before its first
   step, the run re-seeded with 0.50 / 100 and set_priors.py rerun (Adam widths identical), the chain released 17:04.
5. [x] Each epoch's four tests read (`ff34.md` "Resume here"). `f34_03` passes all four, and its test 1 beats ff2.1 on
   both measures (TM +0.023 [+0.011, +0.037], Ca-RMSD -0.205 [-0.350, -0.076] A). `f34_05` to `f34_09` fail BBA.
   `f34_02` and `f34_04` each wait on one TM4 seed (`remote_jobs.md`).

### Phase 53 - the full validation of ff3.4 `f34_03` on the tear-fixed engine (STARTED 2026-12-04, user)

User 12-04: "we most likely will adapt f34_03. It gives best TM score and RMSD, and holds all test cases. Start running
full validation set for it". Then, on the scope: "Full suite + ff2.1 refs".

**Decisions.**
* **Every run is on the tear-fixed engine** (`upside3-core`, `env_upside3_core.sh`; h on `upside3-train-core`, whose
  engine regresses bitwise equal to it, Phase 49 item 5a). The fix moves dynamics broadly, so ff2.1 is rerun there as
  the reference. ff2.1 runs from Upside 2, A231 or A241 are not compared.
* **The suite is ff3.3's (Phase 38 item 32)**, minus what the checkpoint tests already measured on this engine (BBA and
  BBL native, glpG TM4):
  Peng's other 30 arms for each force field, with a collector; the mdCATH panel (89 domains, dt 0.009) with TM and
  Ca-RMSD; h, the unfolded state's residual H-bonds (24 proteins), which needs an Upside 3 port of `unf_hb`.
* **Cost, from the record:** Peng about 33,000 CPU-hours and 10 days per 32 arms (Phase 42 item 9), so about 62,000 SU
  for the 60 arms, out of 149,544 SU left on 12-04. mdCATH about 185 SU a panel, h about 100 SU a force field.
* **Rule, fixed before any result** (ff3.3's, item 32): against ff2.1 on this engine, mdCATH mean TM (paired over
  domains), Peng's native and de novo mean TM (16 proteins each, paired, his scorer) and h (24, paired). f34_03 passes
  if no TM interval lies wholly under 0 and h's interval does not lie wholly above 0. Ca-RMSD on mdCATH is reported
  beside it and decides nothing. The user decides the release on the result.
* Check dir `/project/trsosnic/yinhan/checks/ff34_fullval_20261204/` (README, `submit.sh plan|apply`); Peng's runs in
  `upside3_validation/peng_core/runs/`, the panels `ff3_selection/runs_mdcath/mdcuc_{ff21,f34_03}`.

**Steps.**
1. [x] Peng: 60 arms and the collector, `submit.sh plan` (64 of 64 jobs pass `--test-only`), then `apply` 14:35 12-04
   (ids in `remote_jobs.md`).
2. [x] mdCATH: both panels and the TM, Ca-RMSD and health read (`read_mdcath.sbatch`, afterok both), submitted 14:35.
3. [x] h: the Upside 3 port (`h/README.md`, through ff3.4's own trainer: native-basin wall only, SARW reweighted to
   the unfolded rungs), checked on one protein (3a02 at 1000 tu: no assert, every replica finite, KE/1.5kT 0.986-1.026,
   SARW weights bitwise the trainer's) and read against the trainer, then both force fields' arrays and the readout,
   submitted 22:42 12-04 (ids in `remote_jobs.md`).
4. [ ] Read by the rule: mdCATH (passes) and h (fails) are read; Peng waits for its collector's DONE (about 12-14).
   * **Peng's seeding changed mid-run, 01:18 12-09** (user: "do make sure you randomize the seeds", then "go with
     your recommendation"; findings 10.86; `$C/README.md` "Corrections"). Every chunk had run `--seed 1` from round 0,
     replaying the first chunk's noise; peng_core's `bench_run.py` now draws a fresh seed per chunk. The native arms
     and every chunk started before then ran seed 1; the 16 de novo arms still running take fresh seeds from their
     next chunk (9 at 01:23 12-09), both force fields alike. The readout says so beside the table.
   * **h, read 23:40 12-04: f34_03 fails by the rule.** 24 of 24 proteins in both, KE/1.5kT 0.998-1.018, all finite;
     ff2.1 median 0.125, f34_03 0.180, paired difference +0.118 [+0.021, +0.222], higher in 14 of 24
     (`h/unf_hb_ff_3.4_03.txt`). Measured from the same pickles, not part of the rule: in 1ean, 1slj, 2ia7, 2xom and
     4etn, f34_03's hottest replica (T 1.1) stays near the native over the 8000 tu visit (mean-Rg spread 0.07-0.16 of
     the native-to-SARW range; ff2.1 0.87-1.11, and no other protein under 0.27 for either force field), so the
     selection's "unfolded" frames there are near-native (h 0.50-0.80, ff2.1 0.07-0.26). They carry +2.78 of the +2.83 summed
     difference; the other 19 average +0.002 (a post hoc split). The long-visit diagnostic below measures why. The
     user decides.
   * **mdCATH, read 00:00 12-05: f34_03 passes.** Mean TM 0.760 against ff2.1's 0.730, paired +0.030 [+0.022,
     +0.038] over 89 domains (higher in 70; every size and fold class above 0); Ca-RMSD beside -0.335 [-0.450, -0.227]
     A. 356 of 356 runs finite in each, final CA-CA 2.40-4.74 and 2.40-4.78 A, KE/1.5kT median 1.007 and 1.006. The
     first read's health line divided by frame 0's temperature (0.05 T, the anneal start) and read about 20;
     `rmsd_mdcath.py` was fixed 23:50 at the user's word (md5 e4ce7f08) and the rerun changed only the health lines.
   * **h's long-visit diagnostic, read 02:35 12-05** (user: "do what you recommended"; `h/long/read_long.txt`, details
     in `h/README.md`). The five at 32000 tu under both force fields, read by criteria fixed before the result (f34_03
     spread above 0.5: 8000 tu was too short for f34_03 to unfold the protein; under 0.2: f34_03 holds it near the
     native). f34_03 unfolds 1slj, 2ia7, 2xom and 4etn (spread 0.94, 0.76, 0.69, 0.79), so for those 8000 tu was too
     short; 1ean (0.33) meets neither criterion, still opening at the end. ff2.1's T 1.1 replica opens within 4000 tu,
     f34_03's after 8000-24000 tu. The five's paired h difference falls from +0.555 to +0.063; the two still positive
     (1ean +0.242, 2xom +0.177) are the two least unfolded. ff2.1's own h and midpoint rungs also move with the visit
     length, so the 8000 tu measurement is not converged for either force field. Post hoc, not a rule result: with
     these five at 32000 tu the 24-protein difference is +0.015 [-0.031, +0.062]. So f34_03's h failure comes from
     slower unfolding within the 8000 tu visit; whether that is higher stability or a higher barrier is not measured.
     It decides nothing under the rule; the user decides.
5. [x] De novo mdCATH, beside the rule (user 12-05: "Can we add de novo mdcath jobs as well?", then "Full small third"
   and "Report beside"; `checks/ff34_fullval_20261204/denovo/README.md`). The panel starts at the native, so it
   measures keeping a structure; this asks whether each force field folds the domains from a random chain. The 30
   domains of 50-100 residues (57-100), both force fields, as Peng arms (14-replica REMD, his hyp ladder 0.800-1.000
   for all, 2 M tu, scored at the bottom rung by his de novo scoring against the panel's native) on the panel's
   Hamiltonian, every replica of both force fields from one seeded random chain per domain. About 48,000 SU and 4-6
   days; all 89 would cost about 300,000. Checked in a login-node sandbox (resume exact, finite, KE/1.5kT 0.96-1.06,
   bonded Ca-Ca as the native panel's) and `--test-only` for all 60. Read, fixed before any result: the paired mean TM
   interval (wholly above 0: f34_03 folds them better; below: worse; containing 0: no resolved difference); if both
   stay unfolded (mean TM under 0.3 in nearly every domain), it says nothing about folding. It decides nothing.
   **Read 23:50 12-08** (`denovo/denovo_f34_03.txt`, 60 of 60 COMPLETE, health normal: finite, KE/1.5kT 1.002-1.008):
   mean TM 0.274 against ff2.1's 0.271, paired +0.003 [-0.014, +0.020] p 0.37; second half +0.008 [-0.012, +0.028];
   fraction TM > 0.5 -0.007 [-0.033, +0.019]. No resolved difference, and both stay unfolded (22 of 30 domains under
   mean TM 0.3 in each; only 2hl7A00 is above TM 0.5 in most frames, in both), so it says little about folding.

### Phase 54 - ff3.4's temperature calibration by Peng's method (STARTED 2026-12-10, user)

User 12-10: "look into Peng's previous work on how he did the temperature scaling for trained ff and actual unit,
and do it for our ff3.4". This is `upside3.md` 6.4: step 1 (the base, ff2.1, on the engine) and step 2 (the
release candidate). Peng's method and what survives of it: findings 11b.

**The method, as the SI states it and Figs S8-S9 show it.**
* 13 Rocklin 2017 designs with measured stability at 298 K (Table S1, mean 2.71 kcal/mol). Each: 14-replica T-REMD
  from the design model, FF2 ladder 0.80-0.995, 4-12 M tu (Table S3), dt 0.009, a frame per 100 tu, exchange every
  10 tu; the first 500 frames dropped.
* Melting curves are the per-rung mean Rg and mean H-bond count, each fitted to
  S(T) = S_N / (1 + e^(-(dH/T - dS))) + S_U / (1 + e^(dH/T - dS)), constant plateaus, dG(T) = dH - T dS (E_up, k_B 1).
* c = (0.593 <dS> + <dG_exp>) / <dH> over the 13 (eq. S16), and 298 K is T_up 0.593 / c. FF2: c 0.700 (Rg) and
  0.702 (H-bonds), so T_up 0.847. Fig S9's 0.85 is the same match: the 13-protein mean dG(T) in kcal/mol crosses 2.71.
  The per-protein correlation (FF2 Pearson 0.59) is a separate panel and sets nothing.

**Decisions.**
* Force fields: `f34_03` (`upside3_validation/parameters/ff_3.4_03`) and ff2.1 as the control on the same engine
  (user 12-10). ff2.1 tests whether the pipeline reproduces Peng's 0.70, and it is 6.4 step 1. If the user releases another
  checkpoint, that checkpoint is calibrated instead.
* Engine: the tear-fixed `upside3-core` (`env_upside3_core.sh`), as Phase 53.
* Ladder: Peng's FF2 range for both force fields, 14 rungs spaced linearly in T^2 as his Table S2 ladders are.
  Fixed before any result: a protein whose fitted Tm lies in the top two rungs, or whose top rung has not reached the
  unfolded plateau, is rerun on a ladder extended upward and reported as such.
* Starts: the design chains (40 residues for EHEE, 43 for the rest, without the library's `GSS` / `LESSGGS`
  padding), as Peng's own `share/HEEH_rd4_0097.pdb` and `EHEE_rd2_0005.pdb` are. Ten are the Rosetta design models
  in Tsuboyama 2023's Zenodo 7992926 (`AlphaFold_model_PDBs.zip`, but each file carries Rosetta's pose energy table;
  HEEH_rd4_0097's CA coordinates equal Peng's file). EHEE_rd2_0303, HHH_rd1_0092 and HHH_rd3_0006 are absent there
  and are ESMFold models (local `esmfold_v1`; mean pLDDT 0.92, 0.89, 0.81; DSSP topology as designed) of the
  sequences in Rocklin's repo (`asford/protease_experimental_analysis`). The start only sets the first frame: neither
  observable uses a native, and every replica crosses the transition.
* Logging at `detailed`, Upside's default and what Peng's script ran: the H-bond count is `/output/hbond`, which the
  Phase 53 runner's `basic` does not write.
* Readout, fixed before any result (`tcal/README.md`): dH, dS per design and observable; c, T_up(298 K), the kelvin
  per T_up (298 c / 0.593) and E_up = k_B x that kelvin (the unit table's convention) for Rg and H-bonds; 95%
  intervals by bootstrap over designs and over 10 time blocks a melt; the fit from each half of the kept frames, as
  the convergence check; coverage at both ends of the ladder (native fraction at the bottom rung and unfolded
  fraction at the top rung each at least 0.9). Beside: each design's dG(298 K) against experiment (Pearson,
  Spearman), c without HEEH_rd4_0097 (6.3), ff2.1 against Peng's FF2 and f34_03 against ff2.1. Health: finite,
  KE/1.5kT near 1 on each rung.
* No parameter file changes in this phase. A released force field's T_ref_K and the MARTINI tables' rebuild, if c
  moved (6.3 item 2), are later steps for the user.

**Cost.** Planned at 25 tu/s (NTL9 26, BBL 23, f34v logs); the melts' first 1.5 h measured 17.6-25.2 tu/s on 14
CPUs, slowest EHEE_rd1_0284 and EHEE_rd1_0407 (18). At Peng's FF2 durations (78.9 M tu over the 13) that is about
29,800 SU for both force fields (balance 74,491 SU on 12-10); the 4 M melts take 5-6 chunks of 10.5 h, EHEE_rd1_0284
(11.07 M) 17 and ends last, about 7.1 days of running after its start.

**Steps.**
1. [x] Peng's method read (SI, his midway trees, the group's notebook; findings 11b).
2. [x] The user (20:35 12-10): f34_03 and the ff2.1 control; Peng's FF2 lengths (Table S3), about 24,600 SU.
3. [x] Inputs: 13 chains and start models, convention checked against Peng's files (`tcal/pdb/`).
4. [x] `upside3_validation/tcal/` (README, `tcal_table.py`, `tcal_run.py` from peng_core's runner, `tcal.sbatch`,
   `submit.sh plan|apply`; peng_core untouched). Login-node sandboxes, two chunks each: HEEH_rd4_0097 under ff2.1 and
   HHH_rd3_0006 under f34_03 (ladder in every file, finite, KE/1.5kT 0.97-1.05, resume exact, start equal to the PDB,
   each config's H-bond energies those of the Phase 53 arms), then EHEE_rd2_0303 at `detailed` (`/output/hbond`
   written, read by `py/get_info_from_upside_traj.py`). 26 of 26 pass `--test-only`; submitted 20:42 12-10, held
   for the log-level change and released (ids in remote_jobs.md).
5. [x] `tcal_fit.py selftest`: synthetic melts at Table S1's FF2 dH and dS give back every Tm within 0.0033 and c
   0.697 [0.686, 0.709] against 0.700, the same on the Mac and midway2. c rests mostly on the designs' effective Tm:
   0.593 <dS> / <dH> is 0.662 of FF2's 0.700, so dH's noise (12% a design at that sampling) barely moves it.
6. [ ] When all 26 are COMPLETE: `tcal_fit.py` on a compute node, read by the README; record in `upside3.md` 6,
   findings 11b, remote_jobs.md.

## Known Errors / Blockers

* **The GPU trainer waits only on D6 for production** (Phase 48 items 11, 14). On the tear-fixed engine neither old
  signal returned (item 14, 12-03: D4's NSE lean p 0.51 and 0.43, D5's WWdomain unfolded fraction p 0.78), so CPU and
  GPU agree there; beagle3's posted SU rate (D6) is still unread. The old engine's lean and decile stay undecided.
  Moving ff3.4's training to the GPU is the user's decision.

* **Pending job, not started (user 11-25):** a JCTC article on the Rama map story, released with Upside 3 once
  the ff3.x training and its validation are done; start only when the user asks (memory `rama-map-jctc-paper`).

* **ff3.3 was trained and mostly validated on the pre-audit Upside 2 engine, not Upside 3** (checked 11-22 at the
  user's "double check your training and validation should be on upside3"). Measured from each job's env file and
  binary md5:
  * both training lines (`ff3x_bbenv21`, `ff3p_bbenv21`) and the 44-domain and mdCATH panels use `$P/obj`, the
    pre-audit build plus the 3.12 angle fix only (libupside.so `3d9c6366`, 10-18), with `$P`'s pre-audit trainer;
  * the Peng arms (tests 2-3, the full validation's 32 arms, the side-chain swap arms) use the shared deployment
    (`env_shared.sh`, pre-audit, `ed6648d8`, 09-26);
  * only glpG TM4 runs on Upside 3 (`/beagle3/trsosnic/yinhan/upside3`, `0a4b83d3`, built 10-22), and that tree is
    the Mac working tree at A231 (Python to A235): it lacks A236-A240, of which A238 and A240 (the H-bond occupancy)
    change results, and 73 `src` files differ from the Mac's.

  So ff3.3's force fields were trained by one engine and their TM4 read by another. The retrain that the swaps point
  to needs an Upside 3 training tree first (`upside3.md` 5.4: none exists; the audited trainer refuses older
  checkpoints, so the campaign starts fresh). It also needs the Upside 3 tree synced to the current ledger and its
  references rerun on Upside 3. ff2.1's Peng arms exist on Upside 3 at A231 (`upside3_validation/peng`); the 44-domain
  and mdCATH panels have no Upside 3 reference yet. Proposed to the user 11-22, nothing built.

* **Upside 3 protein runs do not conserve energy without the thermostat** (11-02, Phase 35 item 11's V2 drift;
  findings 11g): 1ubq at T 0.85 with ff2.1 and with ff3.1, 4 copies x 5000 tu, gains about 90 E_up of total energy
  per 1000 tu per copy (KE/1.5kT 1.12-1.14 averaged over the run) on the CPU and on the V100 alike. Production runs
  carry the thermostat, which removes the heat. Not diagnosed; candidates are BP's early stop at tol 1e-3 (forces
  not the gradient of the energy), cutoff jumps such as the H-bond's (findings 3.14 below A239), and dt 0.009. A
  first test would repeat `device_dyn.py nve` on the CPU at BP tol 1e-6 and at a smaller dt.

* **Upside 3's glpG hybrid with ff2.1 loses TM4 in preparation stage 7.0** (findings 3.15, 10-26), answered 10-27:
  the loss is ff2.1's own, not Upside 3's. The same preparation and seeds, read at the end of stage 7.0: ff3.0 (A235,
  `upside3_validation/glpg_ff30`), whose placement-fixed Upside 2 chains hold TM4, holds it on Upside 3 too (TM4 DSSP
  alpha 0.88 at the last frame, last tenth 0.82); ff3.1 (A234, `glpg_ff31`), ff2.1 with only its map trained, loses it
  (0.59, last tenth 0.36) as ff2.1 does (0.24, 0.41). ff3.0's REMD block 1 at T 0.70 confirms it against Upside 2's
  0.96. Which force field the Upside 3 hybrid HDX uses is the user's call; no Upside 3 hybrid HDX result is read before.

* **Every pre-audit hybrid dry-MARTINI result carries these defects** (audit 10-20; fixed in the repo, findings 3.14
  A70-A76 and A83; Phase 24). The cluster trees running the campaign are unchanged.
  * The side-chain/lipid table treated the choline bead NC3 (+1) as neutral (charge from the bead type): ASP-NC3
    misses up to -2.15 E_up at 5 A, and LYS-NC3 at 6 A has the wrong sign. It also read its angle mirrored in the
    engine and placed the CB 0.57 A off (A76).
  * The NPT barostat never scaled a lipid, and the NPT stages total 4.6 ps against CHARMM-GUI's 10 ns, so
    production starts at an unrelaxed box.
  * The rotamer 1-body is not ff2.1's: the prep wrote -log of the unweighted phi/psi-grid average instead of the
    phi/psi-dependent term (relative rotamer energies in a helix off by up to 9.1 E_up, LEU). The live glpG REMD
    seeds (`popepopg_REMD_mdw2/seeds/`) carry `placement_fixed_scalar`, while master's ff2.1 workflows use
    `--dynamic-rotamer-1body`.
  * CHARMM-GUI's bead overlaps were never removed and the PO4 restraint's reference sat 53 A off in z, so only the
    hard z freeze held the heads (local preps heated to KE/1.5kT 26-33 in stage 6.3; the cluster glpG preps did not
    overheat but carry the offset). `scratchpad/relax_popepopg.sh` calls the deleted `prepare --mode bilayer`.
  * The ion count neutralised residue charges the protein does not carry: net +3 e (1rkl), -6 e (glpG).
  * Every ALA and GLY side chain was missing from the protein's side-chain node, its placement and the H-bond
    coverage (A83): glpG 42 of 210 residues, 1rkl 3 of 31.
  `parameters/ff_2.1/martini.h5` was rebuilt 10-20 (md5 `cc90a933...`; the old `2e612261...` kept as
  `martini.h5.bak_20261020`; ff_3.0 configs use it too) and again 10-22 (Phase 24 item 5.6). Every prepared hybrid
  `.up` must be re-prepared; the patched engine refuses the old table, and since A103 also any stage file without
  `combined_energy_end_slopes`.
* **Hybrid HDX lipid accessibility from the pre-audit `martini_hdx_membrane_accessibility.py` is shifted by one
  residue** (findings 3.14 A61, fixed in the repo 10-20): glpG, numbered from 1, gave each amide its N-terminal
  neighbour's accessibility. The shared deployment's copy (`/beagle3/trsosnic/yinhan/upside2-md/py`, md5 `ca115325`)
  is that version, so every hybrid HDX run through it carries the shift whatever its date: the 10-14 and 10-17 TM4
  readouts and the 10-22 ff3.0 block figures too (findings 5.6). The 10-22 ff3.0 sets (blocks 2, 3 and 2-3, four
  variants) were regenerated with the repo's code 11-01, then again with the core test
  (`checks/hdx_acc_flicker_20261101/a61/` and `core/`, findings 5.8); their work dirs still hold the shifted arrays.
  To regenerate the rest (on the cluster, by the campaign's drivers):
  * `/project/trsosnic/yinhan/popepopg_REMD/<V>/hdx*/results/<V>_popg_remd_<i>_ACC.npy`, and the same arrays in
    `popepopg_REMD_mdw2/<V>.<ff>*/hdx_sc600x12_*/results/` (for the 10-22 set, `acc_shift_corrected/` undoes the
    shift from the stored arrays for every amide whose next residue is a donor);
  * the combined `_PS.npy` (`_PS_protein.npy` stays valid);
  * every calc_hdx_ht output in those directories (`_dG_profiles.npz`, `.csv`, `_ranked.csv`, `_<T>.csv`, PNGs);
  * anything `scratchpad/local_popg_79HIS/acc.sh` produced; findings 5.3's `acc` values.
  Drivers that call the deleted `example/00` helpers need repointing: `hdx_cluster.sbatch` and three
  `scratchpad/np_slurm/*.sh` (`get_info` is now `py/get_info_from_upside_traj.py`; the `write_hybrid_energy` step is
  dropped, since the projection copies the coupled potential and the MBAR consumers subtract the mean). The
  `scratchpad/local_popg_79HIS/{hdx,acc}.sh` drivers are retired, not repointed: they call the deleted
  `write_hybrid_energy.py`, and their trajectories are gone.
* **Every ConDiv run before 2026-10-18 08:35 trained the side-chain pair term's off-diagonal angular coefficients on
  a mixed gradient** (findings 3.12; fixed in the engine then): ff2.1's retrainings to step 37, ff3.0, ff3.1, ff3.2.
  The corrected gradient shows no pull at ff3.0's or the control's fixed point (Phase 25); ff3.0 and ff2.1 are not
  retrained.
* **Every hybrid glpG result before 2026-10-17 ran with misplaced side-chain beads** (findings 4.17; Phase 18):
  TM1/TM4 helicity, glycine flips and HDX, under every force field, on the cluster and locally.
* **Older glpG TM4 sets.** Every count before 2026-10-07 11:22 is invalid (findings 3.11): those runs used the
  FF1-form ff_3.0's coverage tables (every local set of Phases 10-11 until then, the 09-30 ff_3.0 validation of
  Phases 3-5). Every hybrid run before 2026-10-10 08:39 used the under-sampled side-chain/lipid table (findings 4.10,
  4.15): their comparisons with each other stand, their absolute TM1 and TM4 values do not, and they are not compared
  with `_sc` sets. `patch_glpg.py` carries both fixes (md5 `97ca3294...`); another computer must update its local copy
  before use (remote_jobs.md "Setting up the next computer").
* **Total-potential jumps in local glpG runs** (findings 1.22): 13 of 105 pre-fix seeds, one blow-up. The likely
  cause is the old table's kicks (findings 4.10; none in the 24 fixed-table seeds of 4.13 and 4.14), unproven for the
  jumps themselves. Check the `_sc` sets for them; do not drop frames. One-frame backbone excursions below the 3000
  cut sit where the helices fail (findings 4.9).
* **The TM1 term is not adopted** (user, 10-10 11:20; findings 4.14). Its f was trained in Upside's implicit membrane
  and it is anchored at z = 0; any later test of it watches the protein's depth against the explicit bilayer
  (`analyze_hbmem.py` health block).
* **midway2-login2's `/project` hangs** (since 10-07 10:48). Route `/project` work through login1 (remote_jobs.md §8).
* **The cluster's `training/` keeps the pre-10-02 layout.** Do not sync the repo's `training/` over it.
* **`run_remd.py` rolls back NaN replicas and continues**, which the NO GUARDS rule forbids. It is kept unchanged so
  glpG stays comparable across campaigns. Whether to remove it is the user's call.
* **CPU work runs on midway2 broadwl** unless the user names midway3 caslake. No `amd`, `beagle3` or GPU partitions,
  and not `broadwl-lc` (its nodes cannot see `/project`). GPU work (Phase 35) runs on midway2 `gpu2` and midway3
  `gpu`, never `beagle3` (user 10-29).
* **HDX post-processing items await the user's decision** (user, 10-11; findings 5.5): three docstring/README
  statements that call TM helices non-exchanging, and the 7 A tail-contact criterion. Measured 11-01 (findings 5.8):
  around a backbone amide the tail shell peaks at 6.9 A, so the test flickers at the bilayer midplane, and every
  resolved TM4 amide exchanges only just past the radius. **Revised 11-01 (user: TM4 and TM5 still show finite
  points with censoring alone):** inside the hydrocarbon core (between the leaflets' ester planes) an amide is
  shielded when a tail sits inside its own tail shell, the first minimum of the core amide N-tail g(r), measured
  like the 7.00 A (8.12 A on glpG); outside the core the 7.00 A contact stays. Censored amides stay off scale. It is
  master's TM-slab AND lipid-facing conjunction, so a lipid-free pocket (S201) stays exposed. Done 11-01 for the four
  ff3.0 sets and slides 17-18: TM5 clears in all four, TM4 in 79HIS; three single-event TM4 points remain (5.8), and
  whether the resolution limit should count correlated frames (RT ln(ESS/g), ~2 kcal/mol lower) is the user's call.
  The Upside 3 tree still holds the pre-core `martini_hdx_membrane_accessibility.py` until the next sync. The
  PF = 1000 uptake cap was replaced in Upside 3 by the per-temperature ESS bound with censored amides (A64, 10-20,
  under the user's 10-19 direction to fix every bug in Upside 3; master unchanged), told to the user 10-20. Do not
  compare uptake with the HXMS data before the remaining items are settled.
* **lambda's helix 2 / helix 4 misorientation** is a known ff2.1 limitation with no single side-chain cause (findings
  11d). It is re-tested after ff3.0, not trained against.
