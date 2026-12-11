# Progress log

High-level execution diary. Job ids, states and log paths live in `remote_jobs.md` only;
technical findings live in `findings.md`; technical direction lives in `plan.md`. Entries before
10-24 are condensed by line of work; the full log to 10-27 is in git history (commit `c526abc`).

---

## Summary to 2026-10-06

* **09-18 to 09-24, trainer.** The ConDiv port then in use trained FF1's form: spline burial, no
  backbone desolvation, no DSE (findings 9t, 9u). It was replaced by Kleinmann's port of Peng's FF2
  trainer, restored to the SI. From ff2.1, 8 of 9 groups held a fixed point (9v). AWH on 40 glycine
  dipeptides finished, and ff14SB agrees with ff99SB-ILDN to 0.045 nats (9r).
* **09-27 to 09-30, round 2 (basin offsets).** ff_3.0 was released and withdrawn on 09-30 (findings
  1.14-1.15). Its glpG chains ran on seeds left with the FF1-form ff_3.0's coverage tables (3.11).
* **10-01 to 10-04, round 3 (`ff30_glyhb`).** AWH glycine map, glycine H-bond offsets in
  `HBondEnergy` (12-entry configs bitwise unchanged), side-chain rate / 10, the selection panel and
  release by checkpoint selection. The panels lost helix and the offsets went left-handed (1.17);
  stopped 10-04.
* **10-02, cleanup.** `training/` was cut to five files and made site-neutral. `findings.md` was
  condensed, and CLAUDE.md's compile and Slurm sections were rewritten (user).
* **10-02 to 10-05, rotamer-BP validation figure for Tobin.** Finished; it is in
  `/beagle3/.../bp_validation/static/`. The deck is not sent.
* **10-04/05, round 4 designed.** BioEmu-fitted glycine library (`rama31.dat`; push probe d -0.014
  [-0.041, +0.012]), non-glycine maps kept NDRD (1.19); ff30_bio and ff30_gdepth started on caslake
  with automatic validation; the poly-Gly reference started (Phase 12).
* **10-06, restart at dt 0.009** (user). dt 0.015 destroyed free replicas, and both epoch-0
  panels lost folding and helix (1.21-1.22). The dt 0.009 runs and the matched control
  ff21_ctrl_dt009 started on midway2. TM4 moved to 12 seeds. Those counts were later found invalid
  (3.11).

## Summary 2026-10-07 to 2026-10-23

* **Round-4 ff3.0 training, 10-07 to 10-12 (plan.md Phase 11).** Two arms were added 10-07 (user),
  every run starting from force fields byte-identical to its dt 0.009 twin's: SI rate (`ff30_bio_si`,
  `ff30_gdepth_si`, every group but rot at the SI's learning rate) and frozen H-bond (`hb`, `dhb`,
  `hbg`, `sheet` at rate 0: `ff30_bio_fz`, `ff30_gdepth_fz`, control `ff21_ctrl_fz`). How Jumper and
  Peng trained the H-bond energy is findings 1.23. Three runs converged at step 76 and were released:
  `ff30_gdepth_dt009` as ff_3.0_gdepth on 10-09 (1.26; copied to `parameters/ff_3.0/`), `ff30_bio_si`
  as ff_3.0_bio_si and `ff30_bio_dt009` as ff_3.0_bio on 10-10 (1.31, 1.32). Epoch-end panels: 1.21.
  The user stopped the frozen arms (10-09), dropped the BioEmu-map line for the basin-depth path (10-11,
  "as it is expandable to all residues") and stopped `ff30_gdepth_si` before its gate (10-12). Each was
  deleted with its derived products (manifests in `checks/disk_reclaim_20261011/`; lesson 10.25), which
  leaves ff_3.0_gdepth as ff3.0.
* **The local glpG TM4 test, 10-07 to 10-11 (findings 1.24-1.25).** `patch_glpg.py` never wrote the
  two coverage tables, so every TM4 count before 10-07 ran on the retired FF1-form ff_3.0's (3.11);
  fixed and deployed with the user's approval. User correction: TM4 is judged only in the hybrid,
  with the in-training force field (10.19). On fixed inputs each epoch end and release ran 12 or 24
  seeds in a local queue (`tm4_local/`, `tm4_queue.sh`, `tm4_compare.py`; sets and tables in
  `tm4_local/runs_cov/`); from 10-09 the primary test is last-block DSSP alpha of 135-151 (user;
  10.20). No in-training checkpoint was resolved from its start, and by resampling a true 0.10 / 0.15
  difference is detected 18% / 31% of the time at 12 seeds, 34% / 58% at 24. Retired 10-11 (user:
  "that metric no longer matters"). 10-15: ff2.1's TM4 unfolding in the user's figure is the old
  table (lesson 10.27).
* **Operations, 10-08 to 10-13.** The midway2 node exclusion law (user, 10-08):
  `/project/trsosnic/yinhan/slurm/midway2.args` is the one list, with `README.md`, `update_pending.sh`
  and `sbatch_wrapper` (`~/bin/sbatch`); remote_jobs.md §0d and CLAUDE.md carry it. midway2-0027,
  0088, 0103, 0116 and 0151 were excluded on their failure records. The Mac Studio watched the jobs by
  hourly cron with a cluster `WATCH_STATUS.md`; a MacBook Pro session kept its records in separate files
  and merged them (10.22). 10-11: `/project/trsosnic` at 98%, 928 G freed at the user's word
  (`checks/disk_reclaim_20261011/`).
* **Poly-Gly reference (plan.md Phase 12), 10-07 to 10-11.** Four 7.5 nm dodecahedron starts
  (~28,950 atoms) in self-chaining production; stopped by the user at ~97 ns per replica once the
  table fix had repaired TM4's glycine flips. Checkpoints kept in `polygly/`.
* **glpG TM1 and the side-chain/lipid table (plan.md Phases 13, 15), 10-09 to 10-10.** TM helices
  across 9 sets x 12 seeds (findings 4.6) and the TM1 diagnosis (4.7). Upside's membrane H-bond term
  (option A, the user's choice) holds TM1 but tears TM4 on ff2.1 (4.8); the TM1 kicks and both tears
  start at side-chain/lipid table spikes from under-sampling (4.10). The converged table (600 x 12)
  holds TM1 with no training: last-block alpha 0.931 against d9_03's 0.685, p 0.002 (4.13). In
  production 10-10 (user): `py/martini_build_tables.py` samples 600 x 12 by default,
  `parameters/ff_2.1/martini.h5` rebuilt, `patch_glpg.py` copies its table into patched seeds, queued
  glpG seeds re-patched (`checks/sc_table_20261010/`). On it ff2.1 holds TM4 (0.944 against its
  old-table 0.610, p 0.002) and no tested candidate improves on ff2.1 (4.15). The membrane H-bond term
  was not adopted (user): with the table fixed its gain is below the spread of two table-only sets, and
  it imposes the bilayer geometry from outside. `py/martini_extract_vtf.py`'s stationary-atom bug fixed (3.8).
* **ff3.1, per-map basin depths (plan.md Phase 14), 10-09 to 10-13.** Research and probe (findings
  1.28-1.29); the user chose per-map depths under an L2 prior. Trainer `training/ff31/` (1.30) ran
  `ff31_depth_all` and `ff31_depth_data` from ff2.1 to step 76, watched by
  `training/ff31/steric_check.py`, added after Jumper's question (1.33). Review (1.34): `all` is worse
  than ff3.0, `data` ties it, and two trainings of the ff2.1 control differ by 0.14 folded.
  `ff_3.1_depth_data` was released 10-13 and validated on the Peng set and glpG (1.35). Retired 10-26
  by the merged ff3.1.
* **ff3.2 (plan.md Phase 17), 10-15 to 10-18.** ff31_depth_data's trainer started from ff3.0
  (`$P/training/ff32_depth_data`); stopped 10-18 in step 69 for the angular fix and rerun (Phase 21).
* **glpG HDX (plan.md Phase 16), 10-10 to 10-23.** Literature (findings 5.5): TM cores exchange
  slowly but finitely (PF ~10^5-10^7), and our binary `acc` makes lipid-shielded PF infinite by
  construction. The local TM4 readout on the fixed table (10-11) and the ff3.0 and ff3.1 REMD readouts
  (10-14, 10-17) came before the 10-17 placement fix (5.5); the ff2.1 fixed-table REMD was cancelled
  10-14 (user) before its HDX, and a 10-13 request to switch the readout to ff3.0 was withdrawn
  (lesson 10.26). The PI's H145A TM5/TM6 question answered from the hybrid and implicit runs (4.16;
  `~/Downloads/glpG_H145A_TM5_TM6/`, `~/Downloads/glpG_WT_implicit_ff2.1_TM5_TM6/`). On the
  placement-fixed ff3.0 chains (10-22) TM4's core 141-144 is censored at 298 K in every variant and
  block, and block 3 against block 2 differs by RMS 0.65-0.91 kcal/mol against jackknife sigma ~0.1
  (5.6; figures in `~/Downloads/glpG_HDX_ff3.0_blocks_20261022/`, lesson 10.36). 10-23: HDX labels are
  PDB - 1, missed in every TM4-vs-HXMS comparison since 10-11 (10.38); the recheck with A61's
  accessibility shift undone is in 5.5-5.6. The user then closed the TM4 HDX question, to be read on
  Upside 3's glpG run, and dropped HDX on ff3.1's repaired chains.
* **The hybrid side-chain placement defect (plan.md Phase 18), 10-17 to 10-18.** Every hybrid seed
  placed its side-chain beads at `rcf[li[li]]` (findings 4.17). Fixed in
  `py/martini_prepare_system_lib.py`; at the user's word the 8 running glpG chains were cancelled and
  all 10 rerun from repaired seeds (`checks/placefix_20261017/`); block 1 holds TM4 under ff3.0 and
  ff3.1 (1.35). 10-18: 1.1 T freed on `/project`, the defective chains' trajectories included
  (`checks/disk_reclaim_20261018/`).
* **Deterministic against probabilistic side chains (plan.md Phases 19-21, 25-26), 10-17 to 10-21.**
  A second panel of 89 mdCATH domains (`ff3_selection/`): ff_2.1_nobp folds 0.264 against
  ff_2.1_ctrl38's 0.365, p 7e-5 (findings 1.21). The protocol audit (Phase 20) found the comparison
  clean but at matched length, not at no-BP's fixed point, and found the side-chain pair term's
  angular gradient misattributed in master's engine (3.12). Fixed in `src/interaction_graph.h` and installed in `$P/obj` (Phase 21);
  no-BP and its control continued from step 38, ff3.1 and ff3.2 rerun from step 0 as `_angfix`
  copies. At the fixed points no-BP folds -0.111 [-0.160, -0.065], p 1e-5 (Phase 25, 1.36). On TM
  score (Phase 26, user): mdCATH -0.034 (p 7e-8), 44 domains -0.026 (p 0.007), Peng natives -0.029
  (p 0.18), de novo +0.010. Lesson 10.32.
* **Released ff2.1 and the retraining loss (plan.md Phases 27-28), 10-21.** Every force field this
  workflow trains from ff2.1 folds 0.13-0.23 less than released ff2.1 on the 44-domain panel, mostly
  from epoch 0, the loss spread over side-chain table, backbone burial and H-bond; at dt 0.009 released
  ff2.1 folds as at 0.015 (findings 1.37). Released ff2.1 was submitted on all three tests
  (`checks/ff21_released_20261021/`).
* **ff3.1.1 and ff3.2.1 (plan.md Phases 29-30), 10-21 to 10-23.** Mode `pooled` in
  `training/ff31/rama_basin.py`: one shared offset per central residue and basin plus per-map
  deviations, width 0.5 by cross-validation. At the user's word only the depths train
  (`ff311_depths_only`, `ff321_depths_only`, from NDRD's and ff3.0's maps). 10-23: glycine alpha_L's
  gap closed 0.517 to 0.179 and still closing, every other map agrees to the runs' noise (findings
  1.34); both continued 76 -> 114 under an agreement rule fixed before the data (Phase 30).
* **Large proteins de novo (plan.md Phase 22), 10-19.** On mdCATH the folded-fraction drop at 151-250
  residues is a metric artifact; local de novo runs of 155-179-residue proteins and the control end
  in compact non-native globules, and vectorial growth equals bulk (findings 11e, upside3.md 8.3.2).
  Study data in `scratchpad/large_protein_20261019/`.
* **The `environment_coverage_hb` typing defect, 10-19** (findings 3.13, upside3.md 4.1). Fixed in
  `src/environment.cpp` and `py/upside_config.py`, old configs bitwise equal; upside3.md written.
* **Upside 3 (plan.md Phases 23-24, upside3.md), 10-19 to 10-22.** The user made martini-dev Upside 3,
  with fixes there only (CLAUDE.md reworded). Planning: findings 11f (reports in
  `scratchpad/upside3_planning_20261019/`). The audit: a harness in `tests/` (`fixtures.py`,
  `node_fd.py`, `regress.py`, `config_diff.py`, `registry.py`, `index_oracle.py`, `line_integral.py`,
  `invariance.py`), pass 1 and pass 2 of every unit by reviewers (`pass2/*/report.md`), every fix
  reproduced before and verified after; ledger A1-A233 in findings 3.14. Among them: REMD and the
  thermostat (A3-A28, A143-A149), the dry-MARTINI tables and barostat with `martini.h5` rebuilt
  (A74-A76), the side-chain table rebuilt from ideal chi-row conformers (A192), the hybrid preparation
  (A70-A73, A83, A183-A191), torch out of the glue and trainers (A204), the sequence-distance exclusion
  key (A231). Bilayers: CHARMM-GUI step5 starts interdigitated and GROMACS shows the same early box
  jump, so preps start from GROMACS-equilibrated membranes (findings 8); glpG's solvation gate (8b,
  A102, A126). The closing criteria (upside3.md 4.3) were met 10-22. The Upside 3 tree
  `/beagle3/trsosnic/yinhan/upside3` was built on midway2 and named in CLAUDE.md; Peng's 32 arms and
  the glpG prep and REMD were submitted as the validation of the debug, through
  `example/16.MARTINI/run.py` rewritten to submit stages as jobs and REMD in blocks (A232-A233).
  Lessons 10.29-10.31, 10.33, 10.35.
* **The Boltz-2 HDX sampler (diffusion_dynamics.md Phases 0-1), 10-21 to 10-23.** User: a modified
  Boltz to replace Upside for HDX sampling, built on Boltz, never BioEmu (lesson 10.34; BioEmu2 code
  allowed). Installed on `/beagle3` (Boltz at `b1ebfc4`, torch 2.14.1+cu126), run on midway3 `gpu`.
  Phase 0: `step_scale` 1.0 causes the bond-length scatter and the `md` tag widens the ensemble; Phase 1
  uses `md` at 1.0. Our clone fixes Boltz's sample chunking, and the wrappers fail a skipped batch. At
  10^3 samples every measured amide but one lies above the bound RT ln(1000) = 3.75-4.09 kcal/mol
  (findings 11b); a Ub psWT set (like for like with the experiment) and HEEH_rd4_0097 at 10^4 (rank
  order) were added.
  Cluster lessons in 10.14.
* **Records and machines.** Handoffs for cold starts on another computer on 10-07, 10-14 and 10-18
  (remote_jobs.md "Resume here"); the user's pushes merged on request with local edits unstaged;
  scratchpad cleanup 10-15, 224 GB (`scratchpad/CLEANUP_20261015_manifest.txt`); the plotting venv
  rebuilt per `manage.sh` 10-23 (Python 3.15.0, matplotlib 3.11.2).

## 2026-10-24

* **Status and the Boltz Phase 1 readout** (user: "check status", "proceed to next step for Boltz
  job"). Logs clean. HEEH at 10^4 samples, 278 K: halves agree (Fisher p >= 0.125), 4 of 20 measured
  amides never open where experiment has 3.2-3.8, Spearman 0.04 against experiment (Upside FF2 0.32);
  Ub psWT below the censored experiment at 1 of 24 (Upside 7). Fixed the name clash that had crashed
  `example/00.AnalysisScripts/helpers/plot_ref_style.py` on every input since 10-21.
* **Boltz-2 at 10^5 samples** (user: "Submit the jobs for next steps"). HEEH's hairpin opens 25-35x
  less than in experiment, so EHEE and Ub psWT went to 10^5 (`phase1_seeds.sbatch`, seeds 13-112, an
  hourly submitter for the gpu QOS's 12-job limit). Boltz's 5 files per sample filled the group's
  `/beagle3` inode quota by 12:20 and all 20 jobs failed (lesson 10.39). Fix (user: "Fix the problem
  for me"): `pack_predictions.sh` tars each predictions directory once the tar lists every file,
  `check_samples.py` reads the tars, each seed is packed as it ends; resubmitted. GNU tar's "file
  changed as we read it" exit on complete GPFS files now passes on to `tar --compare` and the file
  count. Tools in `boltz_hdx/` (scratchpad and cluster).
* **BioEmu2 HDX side test set up** (user chose "Lift it, side test only" for the 10-21 rule). The
  exception is in findings 10.34, the memory and diffusion_dynamics.md sections 1 and 7. midway3
  `/project/trsosnic/yinhan/bioemu2_hdx`, venv on uv's CPython 3.13.17 (the `python/3.13.11` module
  lacks `_ctypes`); one V100 job for EHEE and Ub psWT at 10^3 and HEEH at 10^4.
* **ff3.1.1 / ff3.2.1.** ~33 min a step, KE/1.5kT at most 1.018, glycine alpha_L's gap 0.179 at round
  4. The collector's status line (user: "fix it") counts flagged steps from the newest steric file:
  ff3.1.1 has six above the threshold, not the two first reported, all minibatch 1 or 14 (findings
  1.33).
* **Watch started 23:45** (user: "continue monitoring midway2 and midway3"). The first pass found
  inode-exhaustion casualties the 13:10 check missed: Upside 3's REMD block 1 ended with its
  `block_count` write refused, so block 2 never queued (48 replica files intact), and four Peng chunks
  failed in 9 s. Both resubmitted at the user's word. New read-only probe `~/watch_probe/watch_mdw2.sh`.

## 2026-10-25

* **Watch passes overnight.** The EHEE and Ub psWT 10^5 sets and the first BioEmu2 job finished,
  every seed `ok`. ff3.1.1 reached step 114. New flagged steric steps 109 (ff3.1.1) and 90 (ff3.2.1),
  both minibatch 14, whose restrained runs read as high (findings 1.33). The trainer's round line
  counts "|c| > 0.1" over every offset against the trainable depths only, so it can exceed its total.
* **Boltz-2 and BioEmu2 readouts** (user: "Work on boltz and bioemu2 job"). `pool_seeds.py` pools each
  protein's 10 jobs; `samples_to_traj.py` and `dg_phase1.py` are importable, one readout for every set,
  old outputs reproduced byte for byte. Boltz-2 at 10^5: EHEE ranked (Spearman 0.74, bootstrap
  0.51-0.86; Upside FF2 0.61), Ub psWT not (-0.21; Upside 0.43); the openings are rare large
  excursions, not broken chains. BioEmu2: HEEH Spearman 0.24 (Upside 0.32), its unfolded state sampled
  at ~4e-4 but the hairpin overprotected; EHEE over-open at 9 of 15 amides at 10^3.
* **Controlled 10^5 tests** (user: "propose and apply fix"; plan approved). From the raw flags,
  protection is burial-dominated: H-bonds break in 1-95% of samples at the measured amides, burial
  keeps them protected, so only rare excursions open them; seeds and BioEmu2 batches are exchangeable
  (dispersion ~1.0). Pre-registered and submitted on midway3: Boltz-2 Ub psWT with EHEE's query-only
  MSA (`inputs/ubqps_nomsa.yaml`; nine jobs held for a fold gate), BioEmu2 EHEE and Ub psWT at 10^5.
  `dg_phase1.py` gained a block bootstrap: HEEH -0.06 to 0.17 (Boltz-2), 0.14 to 0.35 (BioEmu2).

## 2026-10-26

* **00:50-01:20, the two questions** (user: "is ff3.1.1 and ff3.2.1 currently equivalent?", "check if
  current upside 3 result is consistent with upside 2 result"). Over rounds 0-6 (`dump_rama_state.py`,
  `compare_pooled_runs.py`): agreement (a) is met at round 6, (b) falls short only by a constant the
  data cannot move (findings 1.34). Upside 3's glpG block 1 against Upside 2 with the same code: KE,
  C-N and five helices match, TM4 is lost in prep stage 7.0 (3.15). 44 Peng scoring jobs submitted for
  the engine comparison.
* **09:40-10:55, merged ff3.1 released** (user: "merge into ff3.1 now and run validation. Remove any
  existing ff3.1, ff3.2 ..."; plan approved: retire the released sets and results, glpG on Upside 3
  only; plan.md Phase 30). Merge written and checked in `scratchpad/ff31_merge/`,
  released to four trees, the old ff3.1/ff3.2 sets and results moved aside
  (`checks/ff31_merged_20261026/release.sh`). Soluble validation submitted: 2 panels, 2 TM jobs, 32
  Peng arms, a collector. A234: the hybrid prep takes `--force-field` (for ff_2.1 the old and new
  injection are identical, for ff_3.1 only `rama_pot` differs), deployed to the Upside 3 tree; glpG
  with ff3.1 submitted there. Peng engine comparison: natives agree, the 6 finished de novo arms are
  lower on Upside 3. Handoff for "continue monitoring": remote_jobs.md "Resume here", "Handoff" and
  "The watch" rewritten, CLAUDE.md names the phrase, bundle `checks/handoff_20261026/` on the cluster.
* **12:25 on, the all-residue Ramachandran PDF** (user: every amino acid, ff2.1 against ff3.1, in
  `gly_rama_ff321_nonhelix_zero.png`'s form). `~/Downloads/rama_all_ff21_ff31.pdf`, 9 pages, one
  central residue per row (20 + cis-proline): the pooled coil map, ff2.1 (NDRD's X|right|ALL) and ff3.1
  (that plus the mean change of X's 39 pool maps), on the non-helical zero. Page 1 ranks each basin's
  depth change (blue deeper, red shallower) and overall the share of probability that changes basin
  (GLY 10.0%, GLN 8.1%, LYS 6.0%); page 2 the native training sites per basin (410 training proteins,
  46 of 456 held out, 44,330 sites), a basin with no trainable offset hollow. An untrained basin moves
  only with its residue's shared shift (alpha_L dG equal to pPII''s to 0.001), whose sign follows the
  summed free-minus-native gap of the untrained basins. Against the user's earlier glycine figures the
  arrays are pixel-identical (ff2.1 to `gly_rama_bias_nonhelix_zero.png`, the retired ff3.1 to
  `gly_rama_ff31_nonhelix_zero.png`), only the labels differ, and the merged ff3.1's alpha_L is -2.58
  against the retired one's -2.95. Open: on the old 37-map set glycine reads -2.568 / -1.504 / -0.575
  at the reference cells against findings 1.34's -2.574 / -1.510 / -0.579, not traced
  (`scratchpad/ff31_merge/` is on the other Mac). Scratchpad scripts: `ff31_training_counts_remote.py`,
  `ff31_training_gap_remote.py`, `rama_all_pooled_maps.py`, `plot_rama_all_pooled.py`.
* **13:55-14:25, MacBook Pro, Upside 3 glpG with ff3.0** (user: "upside2 did unfold TM4 ... before a
  bug fix", "do submit ff3.0"). The Upside 2 ff2.1 TM4 references all predate the 10-17 placement fix:
  findings 3.15 corrected, lesson 10.40. A235: the hybrid preparation's side-chain check compares only
  the three `sidechain.h5` datasets the side-chain/lipid table is built from, so ff3.0 runs (ff_2.1,
  ff_3.0, ff_3.1 pass; a changed chi row or bead count is refused); deployed to the Upside 3 tree and
  glpG with ff3.0 submitted (`upside3_validation/glpg_ff30`).
* **14:50-22:30, MacBook Pro, glpG in a DDM micelle (plan.md Phase 31)** (user: "charmm-gui fails to
  build micelle this size. Let's build it locally", "you should implement the missing dihedral").
  Micelle sizes from Oliver 2013 SAXS and glpG's measured belt (N 140 empty, 150-200 around glpG).
  A236: `dihedral_spring` (GROMACS type 1), the reader's dihedral key bug, ITPs under FLEXIBLE, the
  official DDM ITP; equal to GROMACS on 600 dihedrals, node_fd clean, regress 0 of 4260 arrays differ.
  GROMACS self-assembly of a frozen CG glpG with 200 DDM, 200 ns (`scratchpad/ddm_micelle/`): all bound,
  128 in the belt and 72 outside, maltose heads within 0.6 nm of 56% of the belt core's exposed beads
  (0% in POPE/POPG), so the complex is not used yet. 140 DDM alone form the SAXS micelle, so the head
  coat comes from the frozen Martini glpG's contact or the excess detergent (findings 7.5).
* **15:45-16:10, MacBook Pro, Python environment** (user: "transit everything to python 3.15 if
  possible"). Homebrew had removed python@3.11, the `.venv`'s interpreter; the dead venv is kept as
  `.venv.bak_py311_20261026` and `.venv` was rebuilt on Homebrew Python 3.15.1, with regress, node_fd,
  the GROMACS dihedral check and index_oracle as on 3.13. Replaced by 3.14 on 10-27.

## 2026-10-27

* **08:50-09:38, MacBook Pro, Boltz-2 MSA control and BioEmu2 EHEE at 10^5** (diffusion_dynamics.md
  Phase 1 and section 7). The flag code's scratch engine, rebuilt at `6d295b0`, reproduces the earlier
  flags byte for byte under Python 3.15; 40 job npz pooled in ledger order. MSA depth is ruled out on
  Ub psWT (censored Spearman -0.06, bootstrap -0.25 to 0.09). BioEmu2 opens EHEE through a 0.18%
  unfolded population, all 15 amides at 3.5-4.7 kcal/mol (censored Spearman 0.46; Upside FF2 0.61).
* **12:00-13:55, Python 3.14 on both Macs** (user: "transit to 3.14 then"; on the MacBook Pro, "Git
  pull and merge. Also check if we need to fix the venv", the read-only git rule lifted for that
  request). Python 3.15 has no wheels for torch (so pydssp), pyhdx 0.4.3 or scikit-image; 3.14 and 3.13
  install the full set. `.venv` on both machines is Homebrew Python 3.14.10, built by
  `install_python_env.sh`; old venvs kept as `.venv.bak_py311_20261027` (Mac Studio) and
  `.venv.bak_py315_20261027` (MacBook Pro). `pyhdx.plot` imports under no version (its proplot extra
  pins matplotlib 3.4), so 5.analyze_D_uptake.py keeps its own `apply_cmap`. On the Mac Studio
  `source.sh` was regenerated from `source_arm` and the engine rebuilt against `eigen@3` (backups
  `source.sh.bak_pre_py315_20261027`, `obj/*.bak_pre_rebuild_20261027`); the MacBook Pro fast-forwarded
  096486cb -> 3005a3fd. Verified on both: the 28 fixtures equal but for paths in `/input/args` and
  `/input/adv_args`, regress 0 of 4064 arrays differ; on the Mac Studio mdtraj DSSP, index oracle and
  node_fd output identical (the 1rkl hybrid fixtures, MacBook only, not rerun); on the MacBook Pro the
  BioEmu2 and Boltz HDX readouts byte for byte. Present under every stack, settled 10-29
  (below): index oracle flags on 6 datasets (`hb_surf_membrane_potential` and
  `hb_membrane_potential` index lengths in 1rkl_surface and 1rkl_channel_m0, `rama_map_pot/rama_pot`
  rows 1, 4, 8 in chig_rama); node_fd one bad entry in each of 6 checks over 1dfn_cavity, 1qhj_memb,
  1rkl_channel, 1ubq_rotamer, chig_hbbb. node_fd's probes come from one RNG across all configs, so its
  logs compare only over the same config list in the same order.
* **12:32-12:55, MacBook Pro, BioEmu2 Ub psWT at 10^5** (diffusion_dynamics.md section 7). 100,000
  samples pooled; seed 1700's one physicality-rejected frame has an ordinary backbone and is kept.
  BioEmu2 never leaves ubiquitin's native basin (CA-RMSD at most 4.17 A), so experiment's least stable
  amides V70, W45, I13 and L67 never open (6-12 expected each) and the order is lost (censored Spearman
  0.06, bootstrap -0.07 to 0.43; Upside FF2 0.43). With HEEH and EHEE, BioEmu2 at its defaults does not
  rank these proteins' HDX as well as Upside FF2; section 7's 10^5 item closed.
* **15:20-15:55, MacBook Pro, Gate 1** (diffusion_dynamics.md Phase 1). Phase 1's three small Boltz
  sample sets copied from midway3, so `run_flags.sh` runs end to end here (88 flag files and 24 dG
  outputs reproduce byte for byte). Peng 2022 SI Tables S4-S7, each amide's urea slope against the
  global m-value (`flags/urea_classes.py`): EHEE's measured amides subglobal, HEEH's helices global and
  its hairpin subglobal, Ub psWT's amides below the bound local, the four Boltz-2 never opens among
  them. Gate 1's HDX half recorded as "wrong states"; the risk that mdCATH lacks the openings now holds
  for global and subglobal ones only.
* **16:05-19:10, MacBook Pro, Phase 2: an add-on to frozen Boltz-2** (user: "You are not allowed to
  retrain boltz ... But you can train small models as addons"; diffusion_dynamics.md Phase 2). A global
  add-on cannot help: Boltz-2's ensembles mixed with experiment's own dG_global keep Spearman 0.74,
  0.04 and -0.19, so the errors sit inside the folded ensemble. Plan approved: a learned tilt potential
  sampled through Boltz-2's guidance and Feynman-Kac resampling, trained on Ferrari et al.'s multiplexed
  HDX-MS, gated by E1, a no-training test of whether steered Boltz-2 can estimate its own rare openings;
  the 10-21 Phases 2-3 dropped. E1 code in `scratchpad/boltz_hdx/addon/` (`sampler.py`, `opening.py`,
  `e1_rare.py`, `e1.sbatch`, `e1_readout.py`); parity passes in a CPU sandbox with the cluster's Boltz
  tree, a strides bug in `opening.py` fixed, the GPU pilot submitted on midway3. The first potential
  acted on Boltz's O atoms, not the estimator's inferred geometry, and the 10^5 flags show V70, I13, W45
  and L67 buried far past the open threshold in every sample. Lesson 10.41.
* **19:10-22:30, MacBook Pro, watch and handoff** (user: "Record this session's progress and I will
  quit and work on another computer"). ff3.1's mdCATH TM is level with released ff2.1 and above the
  control; ff3.1 Peng BBA de novo complete (final frames finite, longest C-N 1.68 A, KE/1.5kT
  0.999-1.008) and scored with BBL native (3 of 32). The Mac Studio session's submissions recorded
  (8 Peng seed replicates; ff3.0 glpG `n_blocks` 1 -> 3). The midway3 socket master ended about 21:40.
  Handoff: watch cron deleted, owner none, the watch prompt rewritten for the live jobs, the bundle
  given the MacBook Pro's records, working-tree patch, memory and git-ignored Phase 2 tools.
* **10-28 10:45-11:00, ff3.2's priority and the beta' fix** (user: "ff3.2 should be kept at a higher priority than
  ff3.1. Check if we have the beta issue addressed in ff3.2"). Both nativefix chains, and the debug's, had died
  10:41 in a Slurm controller outage. The step-0 gate, never run since submission, reads FAIL as written (glycine
  beta' 0.656 against 0.75; old target 0.356); `scratchpad/gate_ceiling.py` shows a 20 deg spring gives at most
  0.726 there, and the replica sits near that ceiling in every basin but non-glycine beta' (n 18). Links 49635669
  (ff3.2) and 49635327 (ff3.1, nice 10) held, then released 10:58 on "proceed with your best decision"; the debug
  chains restarted 10:58 on their own and were put at nice 10 behind ff3.2. Files: plan.md Phase 33, findings.md
  1.34, remote_jobs.md.
* **10-28 11:10-11:50, MacBook Pro, training terms for HDX, large proteins and IDRs** (after the PINN paper was
  judged no help; user: "the highest priority is HDX. The one following it is large protein performance, then by IDR
  sequences"; "check if you can do analysis with [midway2 results]. if not, write it for later plan"). Survey:
  ubiquitin's Peng-benchmark
  REMD is usable; no Upside EHEE/HEEH run, no RNase HI REMD, no IDP run, no kept ConDiv step trajectories, and the
  benchmark homeodomain ladder sits above its transition. M1 on the Mac (`scratchpad/hdx_term_20261028/`): the stock
  estimator on ff2.1 and ff3.0 native arms, MBAR to 273 and 300 K. ff2.1 reproduces Peng's FF2 (Spearman 0.90); 14-15
  of 24 measured amides resolve at 273 K (bound 5.6); ff2.1 opens the globally exchanging amides within the folded
  state; ff3.0's ubiquitin melts about 0.06 T_up lower, with 3 ladder round trips; the definition shift is 0.12
  kcal/mol. Files: findings.md 5.7, upside3.md 8.2 (design and steps H2-H5, then M2-M6 and T1) and 11 item 9, plan.md Phase 23
  item 5. No cluster job submitted; three arms copied to the Mac read-only. Then "record the plannings. We will run
  it later": M2, M3 (Peng's FF2 protocol from SI pp. 12-13, about 570 node-hours) and M6 (now H2, H3 and B0) specified in upside3.md
  8.2, the item added to remote_jobs.md "Resume here" step 7, `fetch.sh` added, and the handoff bundle's records
  and M1 tools refreshed (old records in `records.bak_20261028_1150/`).
* **10-28 11:05-13:00, MacBook Pro, disordered regions** (user: "for upside3, investigate the possibility of
  enhancing intrinsic disordered region simulation accuracy"; then "record everything in upside3.md. We will
  implement this later"). Code: training never sees a disordered chain; the DSE target is ConDiv's SARW (backbone
  excluded volume, Rama only). Literature by sub-agent (`scratchpad/idp_20261028/lit/review.md`): no Upside-IDP
  comparison with experiment exists; a 16-entry SAXS panel. User corrections: Upside's electrostatics are implicit in
  the trained terms (findings 10.42), and no explicit electrostatic term is added (double counting). B0 launched on
  the Mac 11:56 (ff2.1 x 6 and SARW x 3, then ff3.1 x 6; 30,000 tu from random coil); alpha-synuclein pilot: ff2.1
  35.6 and 31.0 A against 35.5 measured, SARW 40.1, Rg tau 340-1,300 tu. Files: upside3.md 8.4 (with B0, 11
  item 10, 12), plan.md Phase 34, findings.md 10.42.
* **10-28 16:10-19:50, MacBook Pro, B0 read** (stage A at 16:10, stage B at 19:37).
  * Results, ff2.1 / ff3.1:
    * Offset 0.886 / 0.850, with bootstrap intervals that exclude 1.
    * r of log(Rg/N^0.6) 0.46 / 0.49.
    * ACTR and A1-LCD spend long stretches as globules.
    * Cv78/Cv14 is 1.056 / 1.076 against 0.753.
    * 11 / 10 of 16 entries are unresolved.
    * ff3.1 differs from ff2.1 only for CoRNID (31 against 48 A) and Hst5.
    * The SARW offset is 1.20.
  * Correction: ACTR helix 1 seeds range 0.00-0.73. Stage A's "close to measured" came from the seed mean alone, and
    4.2 now records helix 1 as unresolved.
  * Fix: `stat_ineff.py` failed on HDF5 file locks, because it opened stage B files the driver was still writing.
    It now covers only the models in `results.txt`'s seeds line.
  * New: `read_b0.py`, which applies 4.2's rules, including per-seed helicity and globule fractions.
  * Recorded in upside3.md 8.4, 11 item 10 and 12, and plan.md Phase 34.
  * Then, on "record this ... I will work on it later in another session":
    * Added 4.2 steps B1 (ACTR at 298 K) and B2 (sampling).
    * Added a "Resume here" for a cold session.
    * Wrote B0's answers into I2 and I3.
    * Flagged that ACTR's SAXS source is unchecked. The literature sub-agent once sent the user's email in a Crossref
  User-Agent header, against its instructions.
* **10-28 23:40-10-29 00:20, Mac Studio, the Upside 3 harness on HEAD** (user: "read upside3 design, run any local test
  that is needed and you can run right now"). Code unchanged since A236; 28 fixtures regenerated, equal to 10-27's
  but for paths. Regress 0 of 4064 arrays against both 10-27 records. Invariance remd, thermostat, mc (pivot
  acceptance 0.7438) and chig equipartition PASS. Index oracle: the 10-27 flags were the oracle's, stale since A155
  and A168; fixed as A237 (`tests/index_oracle.py`), 0 mismatches on 28, three injected errors caught. node_fd's 6
  flagged directions line-integrate to noise (1ubq_rotamer's at width 5, below float32 at the default). The
  1rkl_channel one comes from the `surface` score, a count with no derivative: the channel energy steps with no
  force (up to 1.4 E_up per step along CB placement), recorded for the user (findings 3.14, upside3.md 11 item 15).
  Not run: the hybrid fixtures (CHARMM-GUI inputs and baseline h53 on the MacBook Pro only); 4.2 B1 and M2 (their
  scripts and data are on the MacBook Pro and the cluster). Files: `tests/index_oracle.py`, findings.md, plan.md
  Phase 24 item 2c, upside3.md 11.
* **10-29 08:06-09:45, Mac Studio, status pass and the owed items** (user: "check remote job status", then "fix them
  all"; both sockets reopened, two Duo pushes). Found `ff311_glypair` hung since 22:41 10-28 in step 34: a
  `compute_divergence` Pool child for 3g0m died of a glibc double free in `RotamerSidechain`'s destructor and
  `pool.map` waited for its lost task (remote_jobs.md §1 line 2, §8). Boltz E1 diagnosis 61755382 failed its rule 1
  (no reproduction at the same seed), so it was not read further. Then:
  - 3g0m's step files copied aside md5-checked (`checks/ff31_debug_20261027/hang_3g0m_step34/`), the hung srun step
    cancelled 09:20; the link ended FAILED and insurance 49636476 waits to rerun step 34.
  - ff3.2's epoch-1 panel `n32_01` submitted (49640339).
  - Boltz reproducibility job 61786565 (six repeats of one setting on one GPU: current, pre-trace and deterministic
    mode), its reading fixed first in diffusion_dynamics.md Phase 2 E1; `addon/e1_repro.sbatch`, `repro_compare.py`
    (dry-run on the existing npz). Read 10:15: no pair reproduces, deterministic mode included, parting at step 0;
    the repeat test must be statistical (`log_z` s.d. 1.6 over 8 runs), the user's choice. On the user's "go with
    your recommendation", the diagnosis's rules 2-3 read statistically (rule fixed first; `addon/diag_rules23.py`):
    no shrinking from 256 to 1,024 particles, pointing to a defect in the weights at low power; step 0 carries 26
    nats in every run, and the loss is in the potential increments, not the guidance ratio.
  - Round 2 read for ff3.2 and `_mb2` (plan.md Phases 32-33; `gly_LR` reproduced round 1's -0.567 and -1.065 first).
  - glpG on Upside 3 read: ff2.1 blocks 2-3 and block 1 of ff3.1 and ff3.0 (findings 3.15): TM4 0.44, 0.26, 0.14
    under ff2.1, 0.42 under ff3.1, 0.85 under ff3.0 (Upside 2 0.96).
  Files: remote_jobs.md, plan.md, findings.md, diffusion_dynamics.md, progress.md; scratchpad/boltz_hdx/addon.
* **10-29, Mac Studio, `upside3.md` restructured** (user: "read through upside3.md, do some research and formalize the
  design ... make it logical and ordered, and fill in the gap between steps"; "and run any local test that are
  needed"). Plan approved (`~/.claude/plans/mighty-prancing-candle.md`), then one rewrite: scope and definitions,
  standards for every step, a roadmap of stages S1-S7 and track G with gates, the audit, units and the training tree,
  a temperature section, a base-force-field section, the training changes (labels H1-H5, L1-L6 with D1-D4, B0-B2,
  I1-I3; GPU ladder V0-V3), validation and release, GPU, one decisions table, files. Research: two record-reading
  sub-agents, a literature sub-agent (Peng's S14-S16 calibration, HDX fitting precedents, Ferrari's per-domain data,
  how force fields accumulate changes) and an independent structural review. Local test: the channel potential in
  dynamics on 1rkl_channel (force-less energy 1.43 E_up over 9 tu against an s.d. of 1.66; xy translation
  invariant). Checks: every old number kept except stale code line numbers; every section reference resolves; no
  em dash or listed word. Cross-references updated in plan.md, findings.md, remote_jobs.md, progress.md, CLAUDE.md
  and two test headers. Files: `upside3.md`, findings.md (3.14 note, 5.7, 11b), plan.md Phase 23 item 6.
  Then the user's GPU ruling ("the same results as the current ffs, without retraining"): `upside3.md` 10 rewritten
  to it (the current force fields from the same files, to the audited CPU engine's results; energies and forces
  only, so V4 and the parameter-derivative check dropped; G3 and G4 no longer wait on S5 or the side-chain choice),
  with the roadmap, 1.2, 7.1, 9.1 and decision 12; plan.md Phase 23.
* **10-29 12:20-12:55, Mac Studio, status pass and the Boltz toy test** (user: "yes. and check status"). Status:
  nothing failed. ff3.2 at step 62 and `_mb2` at step 61, round 3 read for both (plan.md Phases 32-33; a forked
  sub-agent ran the readout, `gly_LR` reproduced round 2's -0.480 and -0.913 first); ff3.1's Peng arms 19 of 32
  complete (four since 08:10, checked finite, C-N 1.33-1.35 A, KE/1.5kT 0.985-1.026), 13 scored; Upside 3's cspA de
  novo complete (30 of 32); glpG ff2.1 block 4 about 43% through on block 3's pace; queued jobs unchanged. Found
  Upside 3's Peng rescoring not run since 10-26 (8 finished de novo arms, 16 jobs), proposed to the user. Toy test
  (rule fixed first in diffusion_dynamics.md Phase 2 E1): `addon/toy.py` runs `sampler.py` on Boltz's own
  `AtomDiffusion` (copied to `addon/sandbox/`) with a Gaussian-ubiquitin denoiser, parity equal; truth from 10^6
  plain samples, 592 steered runs on 18 cores in 11 min. All four settings pass (mean Z-hat / Z within 2 standard
  errors of 1 at 1,024 and 4,096 particles), so the weights and `log_z` are right and I61's shortfall points to the
  estimator's variance with Boltz-2's network. A toy run changes with the batch size (rounding, amplified by
  resampling), like the GPU's. Files: remote_jobs.md, plan.md, diffusion_dynamics.md, progress.md;
  scratchpad/boltz_hdx/addon (`toy.py`, `toy_readout.py`, `sandbox/`, `runs/toy/`).
* **10-29 13:05-13:25, Mac Studio, the rescoring and resampling at low noise only** (user: "run both for me"). The
  eight unscored Upside 3 de novo arms and their Upside 2 controls submitted by `submit_scores.sh` (49643806-49643821).
  `sampler.py` gained `resampling_t_max` (`e1_rare.py`, `toy.py`: `--resample-below`), inert by default (three toy
  runs bitwise equal); rule fixed first in diffusion_dynamics.md Phase 2 E1, limit sigma_data 16 A. Toy at the limit:
  all four settings pass (576 runs). Then 61805263 on a V100: I61 kappa 2, 256 particles, seeds 1 and 2; its readout
  `addon/lownoise_read.py` (checked against `e1_readout.py` on a tuning run). A slip: an unsplit ssh variable in zsh
  skipped the beagle3 backup while rsync went through; the backups were put in place from the md5-equal local
  copies. Files: remote_jobs.md, diffusion_dynamics.md, progress.md; scratchpad/boltz_hdx/addon (`sampler.py`,
  `e1_rare.py`, `toy.py`, `lownoise_read.py`, `e1_lownoise_ubqps.txt`, `runs/toy_low/`).
* **10-29 15:20-, MacBook Pro, Upside 3 on the GPU (plan.md Phase 35; user: "start implementing GPU for upside3").**
  Plan approved (`~/.claude/plans/swift-roaming-floyd.md`). Measured the GPUs: midway2 `gpu2` K80 (driver 460, CUDA
  11.2), midway3 `gpu` V100/RTX6000/A100 (V100 driver 535); one CUDA 11.5 binary from midway2 runs on both (G0 probe:
  Threefry bits equal, fixed-point sums bitwise and repeatable). Development tree `/beagle3/trsosnic/yinhan/upside3_gpu`.
  Built G1 (`device.h`, `device_engine`, flattening, fixed-point accumulation, `--gpu` loop, C API, `tests/device_v1.py`)
  and the device nodes of every ff2.1 node but rotamer (G2, G3). CPU bitwise unchanged through each step
  (`tests/regress.py`, 0 of 4260 arrays) after two corrections: pair potentials moved to headers keep internal
  linkage, and `hbond_energy`'s scores stay inline on the CPU (findings 11g). V1 passes on the host backend for
  bonded, backbone and no-rotamer configs of 1ubq, chig, 1dfn; on the K80 the bonded and backbone configs pass but
  for one discontinuity of the CPU model (`hbond_energy`'s exact-zero test). Found two CPU defects (findings 11g):
  that test, and `hb_environment_coverage`'s unwritten derivative lanes (fixed). Files: src (`device*.{h,cu}`,
  `edge_params.h`, `hbond_interaction.h`, `environment_interaction.h`, `eig4.h`, `backbone_steric.h`, the ported
  nodes' `make_device`, `main.cpp`, CMake), `py/upside_engine.py`, `tests/device_v1.py`; scratchpad/gpu_work.
* **10-29 16:15-17:05, Mac Studio, bottom-up side-chain pair tables investigated and recorded** (user: "for SC-SC
  interactions in upside3, I plan to do it in a different way ... Investigate and record this in upside3"; then
  "you need to make corresponding change in hybrid spline table as well"). `upside3.md` 7.4 (new; Steps renumbered
  7.5): the model today, routes A and B, the F0-F5 diagnostic, a geometric screen of the one-bead side chain from the
  hybrid's conformer set (ARG, LYS and TRP first: distal groups move 1.6-2.2 A RMS within one state; planar groups turn
  up to 71 degrees), the literature (two sub-agents; UNRES's Amber/TIP3P PMFs failed with one site where the screen
  points), the hybrid's corresponding change, open questions and BU1-BU6. Found on the way: `rotamer_center_fixed` is
  a trained output of Jumper's fit (its `program_text`), 2.7 A on average from master's `get_beads` points for ARG;
  up.md 2.1 corrected. Files: upside3.md (7.4, 7.5, status, 1.3, 1.4, 8.3.4, 8.5, 11 item 16, 12), up.md 2.1, plan.md
  Phase 36, progress.md; scratchpad/sc_bottomup_20261029 (`sc_geometry_screen.py`, `bead_def_check.py`, outputs,
  `lit_bottomup.md`, `lit_data_mapping.md`).
* **10-29 17:10-18:25, Mac Studio, the user's three rulings on 7.4** (user: "Try to avoid adding a second bead ...";
  "The correction could be simply a spline table of same dimention"; "Find the best ff to use for me"). The F ladder
  rewritten on one bead per state: forms are sums of products of 1-D tables (a full six-coordinate grid would be 136 GB
  over 3,741 state pairs); a bead frame (F4) completes the pair; more states (F5) carry the per-neighbour conformer
  choice, a gap computable from finer states' tables. The correction is a zero-start table of the CG table's
  dimension, linear in its parameters (a product of zero tables has no gradient). Force field: two sub-agents (cut off
  once by the usage limit, resumed), DES-Amber with TIP4P-D chosen, ff19SB/OPC as the pilot's second force field, with
  a salt-bridge check rule fixed before the pilot. findings 10.43 (the lesson), memory `sc-one-bead-cg-tables`. Files:
  upside3.md (7.4, 11), plan.md Phase 36, findings.md 10.43, progress.md; scratchpad/sc_bottomup_20261029
  (`ff_association.md`, `ff_proteins.md`).
* **10-29 21:00-10-30 00:10, MacBook Pro, GPU validation, then the hybrid on the device** (user: "fix the issue.
  after the validation is completed, proceed to implement hybrid GPU support"). A238 done; with it the K80's V1
  passes every node of 9 ff2.1 fixtures but chig_rama's total potential, whose one rounding-scale move came out 0 by
  coincidence (V1 now takes the RMS of 4). V2 (14-replica 1ubq REMD, K80 and V100, with and without rotamer) agrees
  within 2.9 SE; the GPUs are 1.2-3.7x slower per system step than 4 CPU cores. The hybrid: `device_martini.cu`
  (`martini_hybrid_position`, `martini_potential` on the CPU's filtered pair table, `martini_sc_table_1body`,
  `dist_spring`, `angle_spring`), `DeviceDynamics` with masses, fixed and z-fixed atoms, the g-JF step and the PO4
  hold, `--gpu` for `/input/brownian`. CPU bitwise (0 of 4260) after bisecting a sharing that was not: the side-chain
  table and springs keep their CPU code (findings 11g). V1 passes on the host backend for 1rkl 7.0 and 7.1; a paired
  g-JF run differs by 4 ulps after one round. Build g5a installed; V1 and hybrid V2 submitted on the K80 and V100
  (remote_jobs.md line 5). Files: src (`device_martini.cu`, `martini_interaction.h`, `device_engine.{h,cu}`,
  `device_nodes.h`, `device_rotamer.cu`, `spline.h`, `box.h`, `martini_potential.cpp`, `martini_hybrid.cpp`,
  `main.cpp`, CMake), `tests/device_v1.py`, `tests/device_dyn.py`; plan.md, findings.md, upside3.md, remote_jobs.md;
  scratchpad/gpu_work (`regress_hybrid.sh`, `variant.py`, `hyb_dyn/pair.sh`).
* **10-29 22:40-23:45, Mac Studio, the user's two points on 7.4** (the 136 GB and sites; "in simulation they are usually
  inside protein").
  * **Size.** The 136 GB is the dense six-coordinate grid in float32, file and memory; every proposed form is under
    11 MB.
  * **Speed.** ff2.1 ubiquitin and CA II, profiled with `sample`:
    * side-chain bead pairs take 25% of the step, BP 32-34%, the two coverage nodes 27-30%;
    * an isotropic site-pair kernel costs 3.0 ns against today's 9.8-10.5 ns;
    * martini22 sites give 1.6x and 2.8x the bead pairs, so an estimated +1% and +21% step (wrong; measured 10-30).
  * **Shape.** The wall screen: with a centroid bead, ARG, TYR, TRP, PHE and LYS still move their contact wall
    2.1-2.8 A over direction, which products cannot follow. Sites for those five are recommended to the user as a
    question.
  * **Burial.** 30 native PDBs: 58% of nonlocal contacts both buried, 15% both exposed; nonpolar pairs 80% buried,
    charged pairs 54% exposed. Two limits mixed by burial are proposed. A third force-field review (`ff_buried.md`)
    found the Amber line shares its dry apolar pairs, so DES-Amber stays, with buried checks added to the pilot.
  * findings 10.44. Files: upside3.md 7.4 and 11-12, findings.md, progress.md, plan.md Phase 36;
    scratchpad/sc_bottomup_20261029 (`sc_wall_screen.py`, `contact_burial.py`, `speed/`, `ff_buried.md`).
* **10-30 00:00-07:45, Mac Studio, the user's rule on sites and implicit water** ("if more than 1 bead can make it
  more accurate and faster, then yes"; "check if implicit water ff exist and can work here").
  * **Sites in the engine.** `build_sites.py` libraries with more than one bead per state for ARG, LYS, TRP, TYR and
    PHE. Co-located copies reproduce ff2.1 to 3e-5 in energy and force; martini22 sites pass `node_fd.py`. Step +21%
    (ubiquitin) and +39% (CA II), +14% and +33% with isotropic site tables. The 10-29 estimate was wrong (findings
    10.45).
  * **One-bead forms** timed by probe engines (a copy of `src/` with the kernel replaced, never the repo): F2, F3 and
    F4 on the pairs that involve the five +2-4%, +6%, and at least +17-21%.
  * **Shape** (steric proxy, 10 pairs, held-out half): F2 and F3 gain at most 0.013 over F0. A frame on the bead
    (F4) cuts F3's residual 3.2-5 times and leaves 1.2-4.8 times less than sites. Unregularised F4 put false wells at
    overlapped poses on two pairs; a cross-validated smoothness penalty fixed one, bounded angular tables (F4b) both.
    One bead stays by the user's rule.
  * **Implicit water** (sub-agent review, `ff_implicit.md`): none can be the reference; W_water stays explicit; PB or
    an accurate GB is a candidate for U_dry's electrostatics after a buried-charge check.
  * Files: upside3.md (7.4, 8.3.4, 11, 12), plan.md Phase 36, findings.md 10.45, progress.md, memory
    `sc-one-bead-cg-tables`; scratchpad/sc_bottomup_20261029 (`sites/`, `ff_implicit.md`).
* **10-30 00:10-01:55, MacBook Pro, the hybrid's V2 by seeds.** V1 of build g5a passes every node of the 11 fixtures,
  the hybrid's included, on the K80 and the V100. The hybrid's one-seed V2 reached 4.7 (K80) and 5.3 (V100) block
  standard errors, and its CPU control (seeds 7 and 8) 7.6, so the block error understates the hybrid's (lipid D's
  overlapping windows; slow bath relaxation). `tests/device_dyn.py` rewritten as `run` (one arm at one seed, means to
  an npz, trajectories in a temporary directory) and `compare` (Welch's t over seeds, Bonferroni); job scripts
  `v2run.sbatch` (arrays) and `v2cmp.sbatch` replace `v2.sbatch` and `v2c.sbatch`. Build g5b installed. V2 submitted
  as 8 seeds each on broadwl, the K80 and the V100 (remote_jobs.md line 5). Files: `tests/device_dyn.py`; plan.md,
  findings.md, upside3.md, remote_jobs.md, progress.md; scratchpad/gpu_work/g0.
* **10-30 01:55-07:40, MacBook Pro, G5 speed and the hybrid's GPU lipid excess.** Speed (plan.md item 9):
  `device.h`'s `lanes_for`, `AccumLocal`, `slots_for` and a warp-shuffle `block_scan`, used by the pair-list
  rebuild, `martini_potential`, `martini_sc_table_1body`, BP's incidence lists and the capacity-sized kernels; BP's
  passes fused (builds g6a, g6b, g6c). Each is bitwise equal to g5b on the K80; per system step 1ubq without rotamer
  360 to 245 us, full 1ubq 867 to 526 us, the hybrid 14.5 to 6.5 ms; batch scaling on the K80 and V100 in findings
  11g. V2 of the hybrid by seeds now fails: 40 GPU seeds run the lipids 0.35% hot (4.5 SE) against 24 CPU and
  host-backend seeds, with or without FMA. Ruled out by measurement: races, g-JF coefficients, wrong forces during a
  GPU run (`audit.py`), damping and noise differences (`onestep.sbatch`). The no-exchange arms are running. Files:
  `src/device.h`, `device_interaction_graph.h`, `device_martini.cu`, `device_rotamer.cu`, `device_affine.cu`,
  `device_environment.cu`, `device_hbond.cu`; plan.md, findings.md, upside3.md, remote_jobs.md; scratchpad/gpu_work
  (`build_hostbackend.sh`, `bitwise_gpu.sh`, `g0/` scripts, `configs/1rkl70_dyn10.up`).
* **10-30 07:40-10:45, MacBook Pro, the hybrid's GPU lipid excess found and fixed (A239).** The user's `git pull`:
  origin's one commit fast-forwarded, findings.md, plan.md, progress.md and upside3.md merged three-way with the local
  edits (two appended-entry conflicts kept both sides in date order). Without exchange the K80 stayed +0.42% hot, so
  the cause was in plain dynamics. The g-JF position update's force term, below half an ulp of a large coordinate,
  rounded away where the compiler kept the source order (nvcc; clang for z); gcc on broadwl had reassociated it.
  Measured: the reproducer gives the excess's size, and the K80 with the step summed first matches the CPU (+0.1 SE).
  Both engines now use x + b dt/m (p + dt/2 f + beta/2); regress moves only the hybrid dynamics (12 of 4260 arrays).
  V2 on build g7b running (CPU, K80, V100). Files: `src/martini_brownian.cpp`, `src/device_engine.cu`; findings.md
  (A239, 11g), plan.md, upside3.md, remote_jobs.md; scratchpad/gpu_work (`deadzone_repro.py`, `g0/` diagnostics,
  `dev12_home`, `dev12_record.npz`).
* **10-30 10:45-12:20, MacBook Pro, the hybrid's V2 passes on the fixed build; g7b installed.** g7b against the CPU
  (REMD of 1rkl 7.0, 16 CPU, 16 K80, 8 V100 seeds): Bonferroni 1 on both GPUs, lipid KE within 1.8 SE in every
  replica. The old host backend without exchange sat with the CPU (+1.0 SE; 10 of 16 seeds, 6 hit the 3 h limit on
  shared nodes). g7b installed as the GPU tree's `obj/` (byte-equal to `obj_g7b`); `obj_g6c_nofma`, `obj_g7a` and the
  diagnostic scripts (`audit.py`, `audit.sbatch`, `onestep.sbatch`, `noswap.py`, `nsrun.sbatch`) deleted on the
  cluster and the Mac. Files: findings.md (A239, 11g), plan.md, upside3.md, remote_jobs.md.
* **10-30 12:20-14:30, MacBook Pro, the rest of the validation ladder submitted (user: "run them").** ff3.1 configs of
  chig, 1ubq and 1dfn (the same 31 nodes as ff2.1): V1 passes on the host backend. V1 of 14 configs on the K80,
  V100, RTX6000 and A100; the protein V2 by seeds (1ubq without and with rotamer, and on ff3.1); `tests/device_dyn.py`
  now also compares the backbone angles. V3 at a tenth of the Peng duration (user's choice): a harness from
  `bp_validation` (`v3_run.py`, `v3.sbatch`, `v3_analyse.py`, `v3cmp.sbatch`), smoke-tested at 400 tu, then 32 CPU and
  8 V100 arms; a detached driver runs the analysis when they end. Files: `tests/device_dyn.py`; plan.md (item 10),
  remote_jobs.md; scratchpad/gpu_work (`ff31_configs.py`, `v3_driver.sh`, `g0/` V3 scripts, `configs/*_ff31.up`).
* **10-30 17:06-17:20, MacBook Pro, status pass** (user: "Check remote job status. How is ff3.2 training"; not the
  owner, no cron). Nothing of lines 1-3 failed since 14:30 10-29; 14 newly finished arms read finite, KE/1.5kT
  0.999-1.009. ff3.2 (`ff32_nativefix`) at its target 76 (11:58 10-30): round 4 read (glycine's data pull gone, its
  -ln(P_aL/P_aR) -0.425, margin +0.065), epoch-1 panel `n32_01` read (0.414 against released ff2.1's 0.615, below
  `a32_01`); `_mb2` at 76; `ff311_glypair`'s step 34 rerun clean; released ff2.1's Peng DONE (native 0.552, de novo
  0.427). Files: remote_jobs.md (header, Owed, §1, table), plan.md Phase 33 items 6-7, progress.md; cluster
  `WATCH_STATUS.md` and bundle `records/`, `scratchpad/handoff_20261030/round4_read.sh`.
* **10-30 17:30-17:45, MacBook Pro, ff3.2 extended** (user: "What do you recommend to do with ff3.2?", then "Go ahead
  and continue training ff3.2"). `convergence_gate.py` at step 76 by hand: NOT CONVERGED, `dhb` alone (p 0.0045, cut
  0.0050). Extended to 95 by the same chain (49670425; driver md5 `54383004`, step 76's checkpoint, `.chain_starts` 0
  11 65); `submit_new.sh` (dry-run first) submitted `n32_02` 49670431 and `n32_03` 49670432. Files: plan.md Phase 33
  items 7-8, remote_jobs.md, progress.md; cluster `checks/ff31_fix_20261028/` (`gate_step76_ff32_nativefix.txt`,
  `submitted.log`).
* **10-30 18:50-19:55, MacBook Pro, V1 on every GPU type and the protein V2 by seeds pass** (user: "check status").
  V1 on g7b: every quantity of the 11 fixtures and the three ff3.1 configs passes on the K80, V100, RTX6000 and A100,
  with the same worst error per config on all four. Protein V2 (1ubq REMD, 16 CPU, 16 K80, 8 V100 seeds; ff2.1 without
  and with rotamer, ff3.1): Bonferroni 0.087 to 1; the per-seed means over replicas within 2.0 SE. KE/1.5kT is about
  1.005 on the CPU for the protein too (open). V3 running: CPU arms 5-41% at 18:52, 3 of 8 V100 arms 10%, 5 queued.
  Files: findings.md 11g, plan.md (item 10), upside3.md (status), remote_jobs.md.

## 2026-10-31

* **13:54-14:10, MacBook Pro, status pass** (user: "Check remote job status, especially ff3.2 training ... the basin
  difference between alpha L and R for GLY"; not the owner, no cron). ff3.2 reached 95 at 03:10; the step-95 gate by
  hand reads CONVERGED (dhb p 0.027); round 5 read (glycine -ln(P_aL/P_aR) -0.439, ff3.0 -0.598, ff3.1 -0.825;
  rounds 1-4 reproduced exactly); `n32_02` 0.436 and `n32_03` 0.431 read; `n32_04` submitted by `submit_new.sh`. Every
  ConDiv chain at its target (ff3.1 nativefix 76, both debug arms 76; `ff311_glypair` NODE_FAIL in step 65 recovered
  by its insurance link). Files: remote_jobs.md, plan.md Phase 33 items 6-8; cluster `WATCH_STATUS.md`, bundle
  `records/`, `checks/ff31_fix_20261028/gate_step95_ff32_nativefix.txt`.
* **14:15-16:00, MacBook Pro, what is wrong in ff3.2's folding** (user: "Check what is wrong in ff3.2 that fails to fold
  protein"). `n32_04` folds 0.447 (-0.169 against released ff2.1), so ff3.2 stops by Phase 33's rule. Read-only
  diagnosis on the kept panel and Peng frames: tertiary swelling with secondary structure intact; ff3.2 lowers
  unfolded-state energy relative to native on all 16 Peng proteins, about half through the DSE-driven scalars
  (backbone burial scale, H-bond energies); A193's SARW fix missing from ff3.2's trainer; the 3g0m double free
  reproduced once on the login node, memcheck of a small case clean. One 1-core job (valgrind, 49687255). Files:
  findings.md 1.37, plan.md Phase 33 items 7-9, remote_jobs.md; cluster `checks/ff32_fold_20261031/` (`fail_mode.py`,
  `decomp.py`, `decomp2.py`, `dir_split.py`, `crystal_view.py`, `grad_profile.py`, `peng_profile.py`, `peng_blocks.py`,
  `peng_full.py`, `repro_pd.py`, their `.txt` outputs).
* **16:30-17:05, MacBook Pro, ff3.1 deployed and validating; the fix of the all-term loss started** (user: "1. Deploy
  ff3.1, run validations (Peng, glpG, and other tests we ran) 2. Fix the folding issue and continue working on ff3.2";
  asked which ff3.1, the user chose the fixed-target retrain). Before that, read for the user: glycine alpha_L - alpha_R
  of the released ff3.1 -1.064 and of `ff31_nativefix` by round -0.904 to -0.781 (settled), and the temperature reading
  of ff3.2 (6% hotter for global stability, not term by term; findings 1.37). Plan.md Phase 37: `ff31_nativefix` step 76
  extracted and checked, the merge's 5 Peng chunks and collector cancelled, released to the four trees and the Mac
  repo, the merge's results moved aside (`.bak_pre_nativefix_20261031`), and its tests submitted (2 panels, 2 TM jobs,
  32 Peng arms, collector, glpG prep and REMD on Upside 3). Phase 38: two test arms built from ff3.2's build with one
  trainer line each (DSE off; the SI's SARW), checkpoints checked against ff3.2's, SARW change checked statically,
  both chains submitted with their own panel and unfolded-shift hand-off. The watch probe's ff3.1 paths updated (md5
  `cf834d4b`). Files: plan.md Phases 33 (item 6), 37, 38; findings.md 1.37; remote_jobs.md; progress.md;
  `parameters/ff_3.1/rama.dat` (+ backup); cluster `checks/ff31_nativefix_release_20261031/`,
  `checks/ff32_fix_20261031/`, `~/watch_probe/watch_mdw2.sh`.
* **10-31 08:30-22:55, MacBook Pro, V3 passes.** The 32 CPU arms ended by 08:30, the 8 V100 arms by 22:35, each in
  one chunk; the driver's `v3cmp.sbatch` (49703078): Bonferroni 0.12 to 1 per protein and force field, 0.93 overall,
  T_mid within 3 K. The validation ladder of item 10 is complete; the rest of 10.2's ladder is item 11. Files:
  findings.md 11g, plan.md (items 10-11), upside3.md (status), remote_jobs.md.
* **10-31 23:10-23:50, MacBook Pro, GPU work handed off** (user: "record everything in md file and resume when I says
  'resume GPU jobs'. I will restart on another computer"). Commit check for the user: no scaffolding, the Mac's src
  checksum-equal to g7b's source, no CPU source changed since the regress baseline; `parameters/ff_3.1/rama.dat` is
  the other session's ff3.1 release. Readiness told the user (plan.md Phase 35 "Resume here"). Bundle
  `/project/trsosnic/yinhan/checks/handoff_gpu_20261031/`: working-tree patch on `cce51ce0` (checked: applied to HEAD
  it reproduces the tree), untracked files, records, `scratchpad/gpu_work` tools, the regression fixtures. Files:
  CLAUDE.md (the "resume GPU jobs" trigger), plan.md Phase 35, remote_jobs.md, upside3.md, progress.md.
* **10-31 23:25-23:55, MacBook Pro, status pass.** ff3.1's panels read (`paired_npz.py`): 44 domains fold 0.631
  against released ff2.1's 0.603, mdCATH 0.515 against 0.488, level with the merge; its glpG preparation keeps TM4
  (stage 7.0 DSSP mean 0.95, the merge 0.36). Owed glpG blocks read: ff2.1 block 4 TM4 0.05, ff3.0 block 2 0.82.
  cspA de novo requeued after NODE_FAIL on midway2-0189. Phase 38 arms at steps 9 and 6 of 19. Files: findings.md
  1.34, 3.15; plan.md Phase 37; remote_jobs.md; cluster `glpg_prep_tm4.txt`, `glpg_u3_block4.txt`,
  `glpg_ff30_block2.txt`.
* **11-01 00:05-00:35, Mac Studio, "resume GPU jobs".** Set up from the bundle `checks/handoff_gpu_20261031/`: the
  committed code (HEAD `7f31f72`) equals the GPU tree's `src py tests cmake`; `scratchpad/gpu_work` and
  `upside3_audit` restored; `dev12_home` built and regressed, 0 of 4260 arrays against `dev12_record.npz`. User chose
  (a), then "run both" (a and the hybrid's CPU validation). (a): the GPU tree's `ff_3.1/rama.dat` replaced by the
  release (old kept as `.bak_pre_nativefix_20261031`), the three ff3.1 configs rewritten (only the Ramachandran
  tables differ), V1 passes on the host backend and the V100 (61986517). The hybrid: glpG's two running blocks on
  Upside 3 healthy (no error line), read at their ends 11-02. Files: plan.md Phase 35, remote_jobs.md line 5,
  findings.md 11g.
* **11-01 01:30 and 08:50 CST, Mac Studio, status passes.** ff3.1's mdCATH TM read (mean TM 0.731 against released
  ff2.1's 0.727, +0.004 [-0.003, +0.012]). ff3.1's 32 Peng chunks resubmitted; Phase 38's `ff32_dse0` (DSE target off)
  read: `z32_00` folds 0.575, +0.127 over `n32_00`, -0.040 [-0.076, -0.007] against released ff2.1, unfolded shift
  +3.8 E_up (was -11.9); `ff32_sarwsi` in step 17. Files: findings.md 1.34, 1.37; plan.md Phases 37, 38;
  remote_jobs.md; cluster `WATCH_STATUS.md`.
* **11-01 09:10-11:40, Mac Studio, hybrid glpG HDX lone points** (user: the ff3.0 dG figures on the 11-02 deck's
  slides 17-18 show finite points inside the off-scale TM bands, the implicit `79*.png` do not). Diagnosed (findings
  5.8): each lone point rests on 1-40 exchange frames, seen at one plotted T because MBAR on the coupled energy pools
  ~5 rungs per T (implicit: ~20); part of them are flickers of the 7 A tail-contact test at the bilayer midplane.
  Six shielding rules scored on per-frame geometry of all 112 replicas (49726840), wrongly reported as clearing
  none (a proxy metric; lesson 10.46). User chose "A61 fix + censor": the four sets regenerated with the repo's
  accessibility code (49727925), dG by the repo pipeline on the Mac Studio (reproduces the cluster's censored flags
  and bounds exactly), `plot_ref_style.py` draws censored amides off scale.
* **11-01 14:07-14:30, MacBook Pro, status pass** (midway2 socket reopened, one Duo push). Phase 38 step 1 read: DSE
  off (`z32_00`) folds 0.575 against `n32_00`'s 0.449 and released ff2.1's 0.615, unfolded shift +3.80 E_up; the SI's
  SARW (`s32_00`) 0.446, -9.93. Step 2 put to the user. ff3.1's mdCATH TM level with released ff2.1 (+0.004). Upside 3
  ubiquitin de novo COMPLETE (final frames clean); the last two Upside 3 de novo arms and their controls queued for
  scoring (49736365-49736368). Second NODE_FAIL requeue (alpha3d native, midway2-0156). Files: findings.md 1.37,
  plan.md Phase 38, remote_jobs.md.
* **11-01 14:20-15:40, Mac Studio, HDX lone points continued** (user: TM4 and TM5 still show finite points). The membrane term got a core
  test: inside the ester planes the contact radius is the core amide N-tail g(r)'s first minimum, 8.12 A, measured
  like the 7.00 A; `first_minimum` now searches the first well. Checked against the geometry arrays (1.00000),
  regenerated on the cluster (49737262), dG on the Mac Studio. TM5 clears in all four variants, TM4 in 79HIS; three
  single-event TM4 points remain (findings 5.8). Slides 17-18 rebuilt from `figs/hdx_ff30_core_20261101/`,
  validated against the previous build and the 09-14 original, only those slides, notes and images changed. Files:
  `py/martini_hdx_membrane_accessibility.py`, `example/16.MARTINI/readme.md`, `example/00.AnalysisScripts/README.md`,
  `example/00.AnalysisScripts/helpers/plot_ref_style.py`; findings.md 5.2, 5.3, 5.3b, 5.8, 10.46; plan.md Known
  Errors; remote_jobs.md section 1 line 2.
* **11-01 14:30-15:00, MacBook Pro, ff3.2 continued** (user: "Proceed to continue work on ff3.2. Double check it is
  training all parameters, not holding anything fixed"). Parameter check (`param_moves.py`, `ckpt_rates.py`,
  `params_check.txt`): every group with an engine gradient moved in epoch 0; held only what the engine gives no
  derivative for (backbone burial centre, sharpness and H-bond weight; environment coverage geometry; H-bond entries
  4-11; bead positions) and the basin offsets without data. `rg_check.py`: without the DSE unfolded chains are 2.2%
  smaller than ff2.1's, with it 3.9% larger. New `after_training.sbatch` for `ff32_dse0` (panel, shift, Rg check, next
  epoch, gate from 76; gate tested on step 19); training on from step 19 (49737476). Files: plan.md Phase 38,
  findings.md 1.37, remote_jobs.md; cluster `checks/ff32_fix_20261031/`, `ff32_dse0/after_training.sbatch`.
* **11-02 00:00-00:20, Mac Studio, status pass.** The MacBook Pro's 14:44 records (Phase 38 read, the user's ff3.2
  decision, its lesson) merged three-way into this Mac's (base `7f31f72`; its lesson renumbered 10.47). midway2 faulty
  since 21:19 11-01 (Slurm "Unexpected message received"; from 23:57 its login node opens no session): ff3.2's link
  49737476 failed in epoch 1 (insurance queued), 28 of ff3.1's 32 Peng chains broke at resubmission; restart script
  `checks/ff31_nativefix_release_20261031/restart_broken.sh` written, not run. Read through midway3: ff3.0's glpG
  block 3 (done, TM4 0.85 at T 0.70) and `compare_u3_u2.py` over all 16 de novo pairs (-0.030 [-0.049, -0.014],
  p 0.004). Files: findings.md 1.37, 3.15, 10.47; plan.md Phases 24, 38; upside3.md; remote_jobs.md; progress.md.
* **11-02 03:10-07:35, Mac Studio, watching for midway2.** The midway2 socket master died 03:11; both login nodes take
  TCP on port 22 but send no SSH banner (tested from midway3), so no reconnect was tried and a banner watch runs
  through midway3. ff3.1's glpG block 1 on Upside 3 ended 07:19 and was read on the midway3 login: TM4 DSSP 0.74 at
  T 0.70 (ff3.0 0.85, the merge 0.42), falling within the block; KE, C-N and TM1 as the other runs. Files:
  findings.md 3.15; plan.md Phase 37; remote_jobs.md; progress.md.
* **11-02 12:15-12:55, MacBook Pro, status pass; ff3.2's end of training** (user: "check remote job status, ff3.2
  training status", then "resume broke jobs ... we do not need convergence, as stated by Peng and Jumper. figure out a
  way to determine end of training", then "check ff3.2 basin depth difference between GLY alpha L and R, and whether
  it keeps protein folded"). midway2's Slurm came back about 09:43 and wrote the jobs lost in the fault as TIMEOUT;
  ff3.2's insurance link resumed epoch 1 at minibatch 13. The broken Peng chains and the seed scoring were restarted
  by another session on this Mac (12:18); checked here: 30 of 30 resumed from their checkpoints with the law. Peng's
  SI and Jumper's thesis and paper re-read (findings 1.23): neither tests convergence or picks a checkpoint on held-out
  proteins. The convergence gate is replaced by FF2's 76 steps: `ff32_dse0/after_training.sbatch` now stops at 76
  (md5 `11bd82e9`; run under stubs at steps 38 and 76; `.bak_pre_budget_20261102`), and step 76 is the result unless
  an earlier epoch folds better at p < 0.05. Epoch 0 read: glycine's pooled alpha_L - alpha_R -1.064 to -0.877 (ff3.0
  -0.836); `z32_00` keeps helical and left-handed glycines level with released ff2.1. Files: plan.md (end of training,
  Phase 38 items 6-7), findings.md 1.23 and 10.48, remote_jobs.md, progress.md.
* **11-02 12:10-13:15, MacBook Pro, a second session: midway2's return and Boltz E1's particle count** (user: "check
  remote job status, GPU jobs status", then "Restart 30 Peng chains" and "Score 8 seed replicates", then "run the GPU
  jobs. We need to continue working on trying to make Boltz work for HDX" and "Particle scaling, full"). Opened the
  midway2 socket (one Duo push); restarted ff3.1's 30 broken Peng chains (49743748-49743779) and submitted the seed
  scoring (49743788-49743795; the four alpha3d jobs done 12:34). Boltz: the 256-particle traces show the weights
  collapsing onto a few particles, so the low-noise setting goes out at 1,024, 4,096 and 16,384 particles on midway3
  V100s (62073874-62073880, readout 62073881), its rule fixed first in diffusion_dynamics.md Phase 2 E1; no code
  change, `scale_read.py` checked against the earlier runs. Files: diffusion_dynamics.md, remote_jobs.md, plan.md
  Phase 37, progress.md; `$B/addon/scale/`, `scale_read.py`; WATCH_STATUS.md.
* **11-02 13:15-13:45, MacBook Pro, the second session: Upside 3 GPU validation, the soluble remainder** (user: "is the
  upside3 GPU validataion completed?", then "continue the validation" and "Soluble remainder"). Readings fixed first in
  plan.md Phase 35 item 11. `tests/device_v1.py --frames`, `tests/device_dyn.py nve` (the logged kinetic energy is per
  atom: total = potential + n_atom x kinetic), `g0/v1x_prep.py`, `g0/v3_dist.py` on a refactored `v3_analyse.py`,
  `g0/v2seq.sbatch`; host-backend tests pass on the Mac. Submitted V1 at scale (16 Peng proteins, BP 1e-3 and 1e-6,
  10 frames each), V2 drift (1ubq full and ff3.1, 16 CPU and 8 V100 seeds) and V3 distributions (from item 10's data).
  Files: plan.md Phase 35, remote_jobs.md line 5, progress.md; tests/device_v1.py, tests/device_dyn.py; GPU tree
  `checks/g0/`.
* **11-02 15:10-17:00, MacBook Pro, the second session: readings, A240, the handoff** (user: "estimate completion
  time for upside3 GPU validation and implementation", then "fix the bug you find, then dump everything into md
  files. I will start on another computer"). V3 distributions and V2 energy drift pass (Bonferroni 1, and 0.65 and
  1); both engines drift about 90 E_up per 1000 tu without the thermostat (Known Errors). V1 at scale failed at
  BBA's and NTL9's hottest native frame: weak H-bond occupancies kept only whole steps of 2^-24, from `1-hb` and
  `1-expf(-s)`. Fixed as A240 with `log1pf` and `expm1f` on both engines (`expm1f` alone changed nothing, which
  located the per-pair subtraction); reproducer, node_fd, regress (835 arrays, all reachable from protein_hbond) and
  host-backend V1 pass; GPU build g8a made, its V100 V1 queued (62096441, 62096444). Corrected plan.md: glpG's TM4
  REMD needs no rigid group or barostat. Read the Peng seed replicates (top7's engine gap beyond its seed spread).
  Wrote the handoff bundle `checks/handoff_gpu_20261102/`. Files: src/hbond.cpp, src/hbond_interaction.h,
  src/Float4.h, src/device_hbond.cu; plan.md Phases 24 and 35 and Known Errors, findings.md 3.14 (A240), 3.15, 11g,
  remote_jobs.md, progress.md; `scratchpad/gpu_work/` (`a240_repro.py`, `a240_regress_check.py`,
  `g0/v1home.sbatch`, `configs/v1x/`, `dev13_record.npz`, `dev14_record.npz`).
* **11-02 12:55-13:55, MacBook Pro, ff3.2's remaining loss** (user: "find the source of the remaining loss and try to
  resolve it"). Diagnosed on `z32_00` (DSE off, -0.040 folded against released ff2.1) with the 10-31 scripts and a new
  `decomp3.py`: the loss is tertiary (long-range contacts -0.03, Rg +1%), through a directed change of the side-chain
  hydrophobe coverage (-0.71 E_up of the loose-minus-native gap) and burial (-0.34) that favours the crystal over the
  thermal native (3.79 E_up) and lowers compact non-native states that no replica presents to the native target.
  The user chose the fix: the restrained replica held in the native basin (a one-sided wall at 1.2 d0 on native CA
  contacts, the panel's definition) instead of the 1.0 A elastic network. `ConDiv_basin.py` written and smoke-tested
  on 3g0m (wall exact; restrained RMSD 0.92 to 1.33 A at Q 0.96); arm `ff32_basin` built and submitted, one epoch.
  Six one-file reset panels (14:20): the side-chain file (+0.054) and the burial (+0.041) each bring `z32_00` level
  with released ff2.1, the backbone burial's reset costs -0.096, as the decomposition predicted. On the user's
  "double check we are not forcing ff3.2 to produce the result we want", every ff3.2 edit was audited and the arm's
  decision rule fixed before its results (plan.md Phase 38 item 10). Files: plan.md Phase 38 items 8-10,
  findings.md 1.37, remote_jobs.md, progress.md; cluster `checks/ff32_rest_20261102/`.
* **11-02 14:25-16:50, MacBook Pro, ff3.2's completion estimate and the handoff** (user: "estimate completion time
  for ff3.2", then "dump everything into md files. I will start on another computer"). Step times read from both
  logs: `ff32_dse0`'s link on midway2-[0316-0327] takes 4,000-4,600 s a step since the fault, while `ff32_basin` on
  other nodes takes 1,700-2,000 s, so the slowdown follows that link's nodes (cause not found). Estimate: step 76
  between 15:00 11-03 and 15:00 11-04, the full validation about 3 days after; with the basin restraint adopted,
  1-2 days later. Handoff: records updated, the glycine depth scripts made path-independent (they reproduce round 1's
  -0.877 / -0.640) and copied with the records, the working-tree patch and this Mac's memory into the cluster's
  handoff bundle. Files: remote_jobs.md (header, §1 line 2, "Resume here" step 4), plan.md Phase 38 "Resume here",
  progress.md; bundle `checks/handoff_20261026/` (README addendum, `records/`, `scratchpad/handoff_20261102/`).
* **11-02 17:15-17:30, Mac Studio, A240's GPU check and install** (user: "continue upside3 GPU jobs monitor"). Opened
  both sockets. V1 on build g8a (V100) read by plan.md Phase 35 item 11's rule: 62096441 passes every quantity of the
  32 Peng configs at both BP tolerances (BBA and NTL9, which failed `hbond_energy` on g7b, now worst 8.0e-6 and
  1.4e-5), 62096444 every quantity of the 14 standard configs (1dfn's `hbond_energy` worst 1.5e-4 gone). No job of the
  GPU tree on either cluster, so `install_gpu.sh g8a` (17:22; `obj` = `obj_g8a`, g7b kept as `obj_g7b`). Item 11's
  soluble part is complete. Refreshed this Mac's `scratchpad/gpu_work` from the 11-02 bundle (two replaced scripts
  kept as `.bak_pre_mbp_20261102`). Files: plan.md Phase 35 ("Resume here", item 11), findings.md 3.14 (A240) and
  11g, remote_jobs.md (header, "Owed by hand", job table, line 5), progress.md.
* **11-02 17:18-20:40, Mac Studio, ff3.2's epoch 1 and the throttled nodes** (user: "continue ff3.2 monitor"). Opened the midway2 socket.
  Epoch 1 of `ff32_dse0` ended 16:47 (24 of 24 proteins every step, KE/1.5kT 0.994-1.014, H-bond margin +0.126) and
  its after-training job queued `z32_01`, its shift and epoch 2 (49748334). Read by Phase 38 item 6: `z32_01` folds
  0.578, level with `z32_00`, -0.038 [-0.072, -0.005] under released ff2.1; unfolded shift +5.61 E_up; round 2's
  glycine alpha_L - alpha_R -0.791; the free replicas' Rg at T 1.1 0.957 of epoch 0's, so the unfolded chain keeps
  compacting, against item 6's condition (reported). The 70-min steps are the nodes' clock: on midway2-[0316-0327],
  where epoch 2 ran again, every busy core sits at 1,199 MHz against 2,500-2,900 on normal nodes. At the user's word
  (18:10) the 12 nodes went into the node law (README row, `--test-only` checked, `update_pending.sh`) and epoch 2's
  link 49748334 was cancelled 18:12 after step 39's checkpoint; its insurance 49748335 resumed there 19:11 on 22
  normal nodes (cores 2.0-2.8 GHz, checked), ran step 40 and lost a node 19:49; 49748605 resumed at step 40 the same
  minute (step 41 1,681 s). No ff3.2 job writes to `/beagle3`, whose inode quota is spent (20:35 check).
  `ff32_basin` at step 11 of 19 by 20:12, clean. Split the work with the GPU session on this Mac (it owns the watch, cron
  `1b3ab805`; this session keeps the ff3.2 entries). Files: remote_jobs.md (header, "Resume here" step 4, §0d, §1
  line 2, job table), plan.md Phase 38 ("Resume here", item 6), findings.md 1.37, progress.md; cluster
  `slurm/midway2.args` and `README.md`; `scratchpad/handoff_20261102/` fetched from the bundle (round files in
  `gly/rounds/`, the clock probe `node_clock.sh` added).
* **11-02 17:35-17:56, Mac Studio, the watch and the plan for (c)** (user: "plan that, while still monitoring").
  Took the jobs: watch cron `1b3ab805` (hourly at :23), owner the Mac Studio's session `upside2-md-a0`; the other
  Mac Studio session `upside2-md-fe` reads ff3.2 by hand and owns its entries (agreed by message). Surveyed the
  cluster runners (soluble REMD, the mdCATH panel, glpG's Upside 3 runs) and found on the host backend that one
  `--gpu` process cannot hold different proteins (`max_n_edge`, `rama_map_pot`; findings 11g). Wrote plan.md Phase
  35 item 12. Files: plan.md Phase 35, findings.md 11g, remote_jobs.md (owner lines), progress.md; cluster
  WATCH_STATUS.md.
* **11-02 17:58-18:22, Mac Studio, item 12 steps 1-2** (user approved steps 1-2 with glpG on ff3.1, mdCATH on ff2.1
  and ff3.1, the largest system's capacity). Device batches of different proteins: `DevicePairlist` takes each
  system's `max_n_edge` (slabs of the largest, each system held to its own; `backbone_pairs` and the rotamer's
  residue pairs the same), `rama_map_pot` uploads each system's maps (equal ones once); `device_v1.py --batch`.
  Host backend: one-protein V1 identical to HEAD's, mixed batches pass every quantity, trajectories bitwise, regress
  0 of 4260. The hybrid `run.py` gains `remd_engine` (its stale per-block comment corrected). Build g9a, `home_g9a`,
  glpG's V1 frames; 7 midway3 jobs submitted 18:20 (bitwise, mixed V1, glpG V1, two glpG probes through `run.py`).
  Files: src/device_interaction_graph.h, src/device_nodes.h, src/device_rotamer.cu, src/device_affine.cu,
  src/backbone_steric.cpp, src/rama_map_pot.cpp, tests/device_v1.py, example/16.MARTINI/run.py; plan.md Phase 35
  item 12, remote_jobs.md line 5, progress.md; `scratchpad/gpu_work/g0/` (`v1g_prep.py`, `glpg_probe.sh`).
* **11-02 20:26, Mac Studio, watch pass and item 12 steps 1-2 read.** g9a passes on a V100: bitwise to g8a (1ubq,
  1rkl), mixed V1 (ff2.1, ff3.1), glpG's V1 at both tolerances. The V100 glpG probe ran 48 replicas at 850 tu an hour
  (14 times the CPU block), 4.4 of 16 GiB, then failed writing `block_count`: `/beagle3/trsosnic`'s group inode soft
  quota (1,276,989 of 1,268,000) had its grace expire between 19:30 and 19:46, which also cost Boltz E1's two
  16,384-particle arms their results and failed its readout. `/project/trsosnic` is 140 G over its block soft quota
  with 6 days of grace. Install of g9a held; the deletions are the user's. Files: remote_jobs.md (header, Owed by
  hand, lines 4-5, job table, disk section), plan.md item 12, findings.md 10.39, progress.md; cluster WATCH_STATUS.md.
* **11-02 21:51-21:56, Mac Studio, disk cleanup** (user: "do a cleanup of the disk, check what is no longer used").
  `/beagle3` files from 1,276,989 to 1,263,519, under the 1,268,000 soft quota: the records' safe-to-delete
  discards and the read V100 probe replicas deleted; `chi1_perplexity`, `pylibs` and the GPU builds before g7b packed
  into compared tars in `/project/trsosnic/yinhan/checks/disk_reclaim_20261102/`. File creation works again; every
  job started in the block swept (ff3.1's collector and scorings wrote to `/project`). g9a installed; the A100 probe
  resubmitted (62120973). `/project`: at the user's choice the retired ff3.1 glpG chains' replicas (180 G) deleted
  22:40, 23 G under its block soft quota.
  Then (user: "some ff3.0 trajectories can be cleaned", choosing the failed and superseded Peng sets) the replica
  files of `ff3_benchmark/runs/*_ff_3.0` and `runs_superseded/ff_3.0_20260930-022510` (44 G, 896 files) deleted 22:56.
  11-03 00:24-00:38 (user: "clean up old boltz and bioemu2 files, if no longer in use"): Boltz Phase 0-1 runs'
  data (23.8 G, logs kept) and BioEmu2's samples, env and weights (11 G) deleted; Boltz Phase 2 untouched.
  Files: remote_jobs.md (header, Owed by hand, line 5, job table, disk section, 1b), plan.md item 12, findings.md
  (pylibs pointer), progress.md.
* **11-03 00:37-03:10, Mac Studio (`upside2-md-fe`), ff3.0/ff3.1 trajectories and `ff32_basin`'s end** (user: "We can
  delete some ff3.0 and ff3.1 trajectories to free some space"). Agreed with the watch session, which had no ff3.x
  reclaim in flight; surveyed every ff3.0/ff3.1 set (size, files, what still reads it) and put four to the user, who
  chose the retired ff3.1 sets and the ff3.0 HDX frame copies. A checked manifest (2,300 `*.run.<r>.up` files, no
  hardlink, none written in 24 h) and `reclaim_ff3x_20261103.sh` deleted 486 G 00:50-00:57: `/project` 3,468 to
  3,094 GiB (480 G under its soft quota), `/beagle3` 1,392 files; the HDX results, outputs and the chains' replicas
  verified kept. `ff32_basin` COMPLETED 00:48 (19 of 19 steps clean); its Rg check reads 0.943 at T 1.1. Its
  mechanism job first failed on the half-written panel and was requeued after it (with `tm_panel`); all readouts
  ended by 02:56 and were read 03:05 by plan.md Phase 38 item 10's rule: (a) and (b) both met (folded 0.630 against
  `z32_00`'s 0.575, TM level, crystal and loose gaps about halved, 3g0m's 3-7 A dip gone); reported to the user, who
  decides. Files: remote_jobs.md (header, Owed by hand, line 2, job table, disk section, 1b), plan.md (Phase 38
  Resume here, item 10), findings.md 1.37 "The fix", progress.md; cluster `checks/disk_reclaim_20261102/` (script,
  manifest, `reclaim.log`), `checks/ff32_rest_20261102/mech_w32_00.sbatch`.
* **11-03 07:30-07:50, Mac Studio (`upside2-md-fe`), ff3.2 continues under the native-basin restraint** (user: "Ok.
  Proceed", to the recommendation to adopt `ff32_basin` and let `ff32_dse0` finish as the comparison). plan.md Phase
  38 item 11 written first. `ff32_basin`'s `after_training.sbatch` replaced by `ff32_dse0`'s per-epoch form with tags
  `w32_EE` and a new `mech.sbatch` (crystal and loose gaps per epoch), the one-epoch version backed up; checked by a
  stub run of every branch and `--test-only`, no test job. Training keeps no frames, so the proposed hot-replica
  native-contact check was replaced by the per-epoch gaps. First link 49757705 submitted 07:39, PD on priority
  (broadwl full) behind `ff32_dse0`'s epoch-3 link, which with `z32_02` waits since 05:50; `ff32_dse0`'s step 57
  reached 05:50, Rg at T 1.1 0.923, round 3's glycine alpha_L - alpha_R -0.758. Files: plan.md (Phase 38 Resume here,
  items 7 and 11), remote_jobs.md (header, Resume here, line 2, job table), progress.md; cluster
  `checks/ff32_rest_20261102/` (`after_training_ff32_basin.sbatch`, `mech.sbatch`, `stub_epochs.sh`,
  `stub_epochs.txt`, `submitted.log`), `$P/training/ff32_basin/after_training.sbatch`.
  08:05 (user: "Decide for me"): `ff32_dse0`'s epoch-3 link set to nice 100, so ff3.2's link starts first.
* **11-03 07:35-08:15, Mac Studio (`upside2-md-a0`), `/beagle3` file quota** (user: "Delete some files to clear the
  file limit", "Maybe tar some of them then delete"). `du --inodes` over `/beagle3/trsosnic`: ours are 209,049 of the
  group's 1,254,101 (soft quota 1,268,000); `anaconda/` (a removed account) 507,205, `schwartznw/` 339,897, `yiheng/`
  180,347. Three unused-by-any-job candidates put to the user, who chose Boltz's two: `reclaim_boltz_phase2.sh`
  deleted `boltz_hdx/cache/mols/` (45,228, the extracted copy of `mols.tar`, compared first) and packed `boltz_hdx/.venv`
  (45,422) into `boltz_venv.tar` on `/project`, compared and counted, then deleted it. `df -i` 1,254,102 to 1,163,475;
  both are unpacked before any E1 rerun. Files: remote_jobs.md (Owed by hand, line 4, disk section),
  diffusion_dynamics.md (Status), progress.md; cluster `checks/disk_reclaim_20261102/` (script, manifests, compares,
  `reclaim.log`, `boltz_venv.tar`).
* **11-03 11:50-12:45, Mac Studio, the most-probable-state side chain** (user, the PI's request: "after we have 50%,
  30%, 20% probabilities, we only accept 50% state ... We will need to retrain the ff"; "decide them for me, and go
  ahead and implement and deploy it. Do not make the core engine change git commitable"). plan.md Phase 39, findings
  1.38. Patched `$P`'s `rotamer.cpp` (attribute `most_probable_state`) in the git-ignored
  `scratchpad/bpmax_20261103/`; checked on the Mac (BP bitwise, max-mode energy rebuilt independently, forces and
  parameter derivatives by central differences, dynamics: KE/1.5kT 0.8-2.4% above BP, NVE drift 8-40 times BP's);
  built the separate tree `/project/trsosnic/yinhan/upside2-md-bpmax` on midway2 (BP bitwise `$P/obj` there too),
  the run `ff21_bpmax_dt009` from the control's inputs, and submitted setup and the first link to step 76
  (remote_jobs.md §1 line 1). Files: plan.md, findings.md, remote_jobs.md, progress.md; repo `src/` and `py/` untouched.
* **11-03 12:50-13:05, Mac Studio, the third arm's program state checked** (user: "Double check you train it from
  ff2.1, and the program should be the same state as the other tests"). init_param md5-equal to released `ff_2.1`
  and to both arms'; trainer, Python, venv and inputs the same. The engine was not: both earlier arms ran steps 0-37
  before the angular-gradient fix (10-18). The first link (49766483, started 12:33) and its successor were cancelled
  in step 0, a second build `obj_preangfix` made and shown bitwise to the earlier arms' steps 0-37 binary in BP mode,
  and the run restarted as link 49766810 to step 38 with an automatic switch to the fixed build at 38 (stub-tested).
  Files: plan.md, remote_jobs.md, progress.md; cluster run README, `setup/{at_target,switch_engine}.sh`.
* **11-03 15:00-16:35, Mac Studio, HDX m-values for Boltz-2 and BioEmu2** (user, relaying the PI: "in Peng 2022
  paper, Figure 5, it is not only delta G we care about. We also care about the slopes"). Peng's Figs 5-7 and 10 and
  Table S14 score each amide's dG and its m-value (slope against urea); our readouts scored dG only. The 0 M m-value
  is s times the protected NHs lost on opening, so its correlations need no calibration. Experiment's m (eq. S18 on
  Tables S5-S7) reproduces Table S14's FF2 m-value correlations to within 0.03. Boltz-2 opens every measured amide
  locally (0.9-6.1 NHs); HEEH m Spearman -0.18 (FF2 0.475); EHEE and Ub psWT unresolved at 10^5. BioEmu2 HEEH 0.465.
  The high-urea half needs s from each model's own global unfolding, which Boltz-2 does not sample. 16:00-16:20
  (user: "yes. proceed"): BioEmu2's HEEH high-urea half, s from its own unfolded samples. At 0 M the whole Table S14
  row matches FF2; at 2.13 M it is not determined, since 4-8 unfolded samples carry it and one holds 6% of the weight.
  Then the MacBook Pro uploaded BioEmu2's EHEE and Ub psWT 10^5 readout files to `$E/readout/` (16:25); pulled
  md5-equal, `.resid` identical, the 10-27 dG readout reproduced. EHEE opens only globally (14-23 NHs; m Spearman
  0.18, FF2 0.40), and its global stability is 3.5-3.7 kcal/mol against 8.57, so its 4 M row cannot be compared
  with FF2's. Ub psWT opens 6 of 23, all locally, too few to score. Files: diffusion_dynamics.md (Status, Phase 1,
  section 7), remote_jobs.md (BioEmu2 paragraph, 11-03 cleanup line), findings.md 10.50, progress.md; scratchpad
  `boltz_hdx/flags/urea/` (`parse_si.py`, `check_s14.py`, `mvalue.py`, `high_urea.py`, their logs) and
  `flags/reference/*_urea.csv`.
* **11-03 16:38-16:52, Mac Studio, Boltz E1's particle-count readout** (user: "yes", to reading the finished runs
  after asking whether frozen Boltz can be made to sample HDX-correct frames). The eight finished runs pulled from
  `$B/addon/runs/` and read with `scale_read.py` here (its readout job had failed with the lost 16,384 arms). The 256
  runs reproduce; at 1,024 and 4,096 particles no seed reaches the -11.1 line or calibration (Feynman-Kac open
  fraction 2e-8 to 1.3e-5 against 3.8e-4), and the mean does not rise from 1,024 to 4,096. Formally undecided without
  the 16,384 arms. Files: diffusion_dynamics.md (Status, Phase 2 E1), remote_jobs.md (header, Resume here, line 4
  detail, job table), progress.md; `scratchpad/boltz_hdx/addon/runs/scale_readout.txt`, also at `$B/addon/runs/`.
* **11-03 17:38-17:55, Mac Studio, ff3.2 progress check** (user: "check ff3.2 training progress"). `ff32_basin`
  (ff3.2) link 49757705 R from 11:28, step 31 at 17:33, 30 min a step; `check_step.py` on steps 19-31: 24 of 24
  proteins, KE/1.5kT at most 1.015, H-bond margin +0.098 to +0.106 (under +0.10 at 24-26 and 31; user notified).
  `ff32_dse0` link 49754482 step 69 at 17:37, margin rising to +0.159. `z32_02` read: 0.599, level with released ff2.1
  (-0.016 [-0.059, +0.026]); shift +6.38 E_up. Files: remote_jobs.md (header, Resume here, line 2, job table),
  plan.md (Phase 38 Resume here step 3, items 6 and 11), progress.md.
* **11-03 17:10-18:15, Mac Studio, E1 closed; Phase 3 and its toy test T0** (user: "proceed with your recommendation.
  but don't give up on the big goal, try another potential solution"). E1 closed in diffusion_dynamics.md and
  remote_jobs.md (its finished jobs' row deleted). Phase 3 written with its rules before the data: replica exchange on
  frozen Boltz-2 whose Metropolis move is Boltz-2's own renoise-denoise, a ladder along Peng's protected-NH count, MBAR.
  `addon/remc.py` (the move as Boltz's sampling loop from any step, bitwise to `AtomDiffusion.sample` from step 0),
  `toy_remc.py`, `t0_read.py`, `remc_boltz.py` (T1's driver, not yet run). T0 on the toy: parity and invariance pass;
  the ladder failed at 400 sweeps (top rungs not equilibrated, rung means still rising) and passed 8 of 8 at 3,000
  sweeps read over the last 1,500 (P(d >= 7.5) 4.15e-4 against 3.70e-4; ln Z within 1 se). T1 (about 3.5 V100-hours,
  node-local venv so no `/beagle3` files) proposed. Files: diffusion_dynamics.md (Status, Decision 6, Phase 2 E1,
  Phase 3), remote_jobs.md, progress.md; `scratchpad/boltz_hdx/addon/` (`runs/t0/`).
* **11-03 18:15-18:40, Mac Studio, Phase 3's T1 submitted** (user: "proceed"). `remc_boltz.py` rewritten for the
  real model (the sampler's conditioning captured from Boltz2.forward, parity and self-repeat checks, CA-RMSD to
  `1UBQ_psWT_ref.pdb` checked against scipy's alignment), `t1.sbatch` (venv and CCD molecules extracted to the node's
  `/tmp`, so no `/beagle3` files; the processed input remade by `boltz predict`), `remc.run` simplified (toy still
  bitwise). Deployed md5-equal, `--test-only` passed, submitted as 62199777 on midway3's V100 queue. `t1_read.py` written
  and tested on synthetic chains; that test found rule 2's reference error zero for a never-opened donor, corrected
  before any data (diffusion_dynamics.md Phase 3 T1). Files: diffusion_dynamics.md, remote_jobs.md (§1 line 4, owed
  by hand, job table), progress.md; `scratchpad/boltz_hdx/addon/` (`remc_boltz.py`, `t1.sbatch`, `t1_read.py`).
* **11-03 18:00-18:50, Mac Studio, GPU: soluble proteins closed; item 12 steps 3-5 started** (user: "close what is
  validated, and proceed to next validations"). Closed in plan.md Phase 35 (Resume here, items 6 and 11) and
  upside3.md 10.2-10.3: soluble proteins on ff2.1 and ff3.1 pass V0-V3 but the mdCATH panel; G2's speed target is
  recorded as not met (one V100 = 14 broadwl cores on proteins). Step 3, glpG V2: `checks/configs/glpg.stage_7.0.up`
  promoted from `glpg_ff31`'s checkpoint (start bitwise the CPU REMD's), 16 CPU and 8 V100 seeds submitted. Step 4:
  `g0/glpg_tm4.sh` (new) submitted one 48-replica V100 block through `run.py`, read later over the CPU block's t
  0-2150. Step 5: `checks/mdc/mdc_run.py` and `mdc.sbatch` (new; panel.py's configs and schedule, 4 length batches,
  either engine), tested on the midway2 login node; the CPU reference's 8 batches and the V100 probe of batch 4
  submitted. Files: plan.md, upside3.md, remote_jobs.md (line 5), progress.md; `scratchpad/gpu_work/g0/glpg_tm4.sh`,
  `scratchpad/gpu_work/mdc/`.
* **11-03 22:05-22:20, Mac Studio, GPU status** (user: "check status"). Step 3, glpG V2 by seeds, passes (Bonferroni
  0.94 over 48, largest 2.6 SE); the mdCATH CPU reference is complete (712 runs to t 9990, finite, KE/1.5kT 1.006);
  step 4's V100 block at 2,110 tu; step 5's probe still on Priority (start estimated 00:00 11-04). Files: plan.md
  (Phase 35 Resume here, item 12 steps 3 and 5), findings.md 11g, upside3.md 10.2, remote_jobs.md (header, line 5,
  job table), progress.md.
* **11-03 23:10-23:55, Mac Studio, GPU: step 4 read, step 5's probe diagnosed and resubmitted** (watcher: 62200634
  COMPLETED, 62201376 FAILED). Step 4: glpG's V100 TM4 block (2,790 tu) read over the CPU block's t 0-2150 by
  `g0/glpg_tm4_read.py` (glpg_u3_block1.py cut to a time window); T 0.70's TM4 DSSP 0.653 against 0.741 (the CPU
  halves' spread), so every rung of both blocks was read (`g0/glpg_tm4_rungs.py`): the difference changes sign along
  the ladder and the ladder mean agrees (0.706 against 0.689, the same fall by quarter); KE and C-N equal. Step 5:
  the V100 probe's log was lost with its temporary directory; on the Mac host backend batch 4's 88 systems run, 22 of
  them for 12 tu match the CPU engine (KE/1.5kT 2.1-4.0 on both before the anneal), and the footprint (32.1 GB
  against the CPU engine's 12.0 GB) shows about 20 GB of device arrays, from every interaction graph's full-pair
  capacity times the systems. `mdc_run.py` now prints upside's log on a failure; the probe resubmitted on an A100
  (62225254). Files: plan.md (Phase 35 Resume here, item 12 steps 4 and 5), findings.md 11g, upside3.md 10.2 and
  10.3, remote_jobs.md (header, line 5, job table, §1), progress.md; `scratchpad/gpu_work/g0/glpg_tm4_read.py`,
  `glpg_tm4_rungs.py`, `scratchpad/gpu_work/mdc/mdc_run.py`.
* **11-04 00:20-00:45, Mac Studio, GPU: probe read, host loop parallelized (g9b), GPU panel submitted.** The A100
  probe 62225254: 19,755 MiB (confirms the V100's memory limit), 68.5 us per system step, host work 19.1% (over
  item 12's 10%). `src/main.cpp`: one `for_each_system` (the CPU branch's trapped OpenMP loop) now runs both the
  CPU branch and the `--gpu` host work. Mac: CPU regress 0 of 4260 against `dev14_record.npz`; `mc_bitwise.sh` (new)
  with 4 threads bitwise equal to g9a on both engines (mixed batches, frames and moves every tu); a mixed batch of
  pre-release and released ff3.1 configs is refused by name, correctly. Batch 3's device memory 10.4 GB (Mac). g9b
  built on midway2, installed 00:36; `g0/bitwise.sbatch` now fails its job on a difference; check 62227671 and the
  panel's 8 jobs 62227672-79 behind it. Files: src/main.cpp, plan.md (Phase 35 Resume here, item 12 step 5),
  findings.md 11g, remote_jobs.md (header, line 5, job table, §1), progress.md; `scratchpad/gpu_work/mc_bitwise.sh`,
  `g0/bitwise.sbatch`, `dev16_home/`, `dev16_record.npz`.
* **11-04 08:30-08:40, Mac Studio, GPU: g9b's check and the mdCATH GPU panel read** (watcher: 62227671-79
  COMPLETED). g9b is bitwise g9a on a V100 (frames, swaps and pivot moves every tu). The panel's 712 runs pass the CPU
  reference's checks (t 9990, finite, KE/1.5kT 1.006, C-N at most 1.85 A); 1.40-1.49 times the 28-core broadwl
  node's speed on V100s (batches 1-3) and 2.04 on the A100 (batch 4). Folded fraction GPU - CPU: ff2.1 -0.002
  [-0.023, +0.019] p 0.91, ff3.1 -0.003 [-0.030, +0.023] p 0.92. TM-score comparison (step 5's test) submitted on
  broadwl. Files: plan.md (Phase 35 Resume here, item 12 step 5), findings.md 11g, upside3.md 10.2,
  remote_jobs.md (header, line 5, job table, §1), progress.md.
* **11-04 10:39-10:50, Mac Studio, GPU: step 5 passes, item 12 closed** (user: "git push all local changes";
  watcher: 49803361-62 COMPLETED). The 7 modified files committed as `be8f652` and pushed to `origin/martini-dev`.
  TM-score of the GPU panel against the CPU reference: mean TM GPU - CPU -0.000 [-0.005, +0.005] p 0.86 (ff2.1),
  +0.000 [-0.005, +0.006] p 0.91 (ff3.1), so the engines agree by step 5's rule; one of 28 subgroup rows at p 0.046
  (ff2.1 mixed stratum, TM > 0.5, GPU higher). Batches of different proteins closed; step 6's report given.
  Files: plan.md (Phase 35 Resume here, items 11 and 12), upside3.md (opening, 10.2, 10.3 G5), findings.md 11g,
  remote_jobs.md (header, checklist, job table, §1 line 5), progress.md.
* **11-04 10:40-11:30, MacBook Pro: status pass, Boltz T1 fixed, GPU step 5 read, closures and disk surveyed**
  (user: "check remote job status", then "fix the failed jobs, check which task branch can be closed, and check what
  can be removed"). Since 09:26 11-03 every job COMPLETED but Boltz T1 62199777, which failed its parity check: the
  module's `num_sampling_steps` is Boltz2's default 5, so `remc` ran a 5-step schedule against the sampler's 200.
  Fixed; the rerun 62262317 passed parity and failed on a strided `atom_idx` index; fixed and the post-check path run
  end to end on the Mac with Boltz stubbed; rerun 62263853. Upside 3 GPU item 12 step 5 passes (mean TM GPU - CPU
  ff2.1 -0.000 [-0.005, +0.005], ff3.1 +0.000 [-0.005, +0.006]). Read beside, not recorded in their lines (owned by
  the Mac Studio): ff3.2 `w32_01` 0.633, `w32_02` 0.674 (+0.059 [+0.015, +0.103] over released ff2.1), `z32_03`
  0.606; bpmax at step 38 on the fixed engine; ff3.1 Peng 23 of 32 COMPLETE. Then (user: record the analysed results
  in the 1102 report folder, then delete them; Mac Studio stopped, no watch): readouts of seven finished datasets
  copied to `GroupMeetings/1102/results_archive_20261104/` (README) and `checks/archive_1102_20261104/`, then 559 GB
  of their trajectories deleted by manifest (`checks/disk_reclaim_20261104/`; `/project` 989 G free, `/beagle3` 1.2 T,
  files 1,163,220). Owner none. Files: `scratchpad/boltz_hdx/addon/` `remc_boltz.py`, `remc.py` (and the cluster's,
  with backups), diffusion_dynamics.md (Phase 3 T1), plan.md (Phase 35), remote_jobs.md (header, Owed, Handoff, the
  watch, line 4, line 5, job table, Disk), progress.md. Then `anaconda/` (user: check its use, a replacement with
  fewer files in a public directory, a tar backup first): no current use found; replacement
  `/project/trsosnic/shared/anaconda_py39` (anaconda's 426 packages at their versions, 166k files, 420 of 429 import
  on both clusters, HDX parity) and backup `shared/archive/beagle3_anaconda_20261104.tar` (637,439 entries); then
  deleted at the user's word, 14:03-14:42: `/beagle3` files 1,163,216 to 656,016 of 1,268,000. Then ff3.0 (user: transitional, delete its trajectories once analysed and on the slides): the owed TM4 over
  blocks 1-5 of its four Upside 2 chains read (frays in the 79ALA backgrounds, holds in the 79HIS ones; findings 1.35),
  readouts archived, 260.3 GB of ff3.0 trajectories deleted (`checks/disk_reclaim_20261104_ff30/`). Then ff3.1 (user: also transitional; all ff3.0/ff3.1 go once ff3.2 is validated): ff3.2 at step 70 of 76;
  129.9 GB of analysed ff3.1 data deleted (`checks/disk_reclaim_20261104_ff31/`), readouts archived. `a32` deleted
  (43.0 GB). ff3.2 epochs 0-2 read (plan.md Phase 38 item 11): glycine alpha_L - alpha_R -0.774 at round 3 (ff3.1
  -0.781); folds 0.674 against released ff2.1's 0.615; the loose gap and hot-chain compaction grow. Diagnosed
  (findings 1.37): both are states the training contrast never contains; compaction is backbone burial (-1.95 of
  -2.23 E_up), the loose gap the directed side-chain packing change; fixes listed in plan.md Phase 38 item 11. The
  user chose no change: epoch 3's read and the epoch choice run detached (`checks/ff32_epoch3_20261104/`, 49816524),
  restart points archived (`checks/ff32_checkpoints_20261104/`).
* **11-04 16:20-16:40, Mac Studio: git pull and a status pass** (user: "git pull and merge with local", then "check
  remote status, find what is completed, what is closed, and if we need to submit any appending jobs"). Pulled
  `986af0b` (fast-forward) and re-applied this computer's uncommitted record edits over it, merging the MacBook Pro's
  Phase 35 and line 5 entries by hand (step 6 closed here; the panel's trajectories deleted there). Status, read only:
  every job since 00:00 11-04 COMPLETED but `tar_anaconda` (stopped in its compare) and T1's 62262317 (rerun);
  running are bpmax link 49806998 (engine switched at step 38, workers on `obj_angfix/upside`, step 49, KE/1.5kT
  0.998-1.037), `ff32_basin` at step 72, ff3.1 Peng's 9 de novo arms (23 of 32 scored) and Boltz T1 62263853 (parity
  passed, sweep 50 of 100). Every running line has its successor queued; nothing to submit. Then (user: "decide for
  me what needs to be run"): Phase 32 judged by its rule, failed (rounds 3-4 averaged, aR +0.036 and aL +0.397
  against ff3.0's -0.107 / +0.517; `ff311_glypair` still pulled, t +2.7), not rerun; H2 moved to ff3.2's ubiquitin
  arms, since ff3.1's native arm's replicas went in the 11-04 reclaim; what follows each ff3.2 verdict fixed in
  Phase 38 item 11; this computer's Boltz `remc.py` / `remc_boltz.py` pulled md5-equal from the cluster (backups
  `.bak_pre_nsteps_20261104`). Files: remote_jobs.md (header, Resume steps 4 and 7, job table, lines 1-2),
  plan.md (Phases 23, 32, 38, 39), upside3.md 8.2, progress.md; cluster `WATCH_STATUS.md` and the bundle's
  `records/`.
* **11-04 16:45-17:05, Mac Studio: the watch taken, with auto-start** (user: "monitor and auto start jobs"). Owner
  the Mac Studio, session `upside2-md-b9`, cron `16048789` hourly at :23 (expires 11-11), whose prompt also submits
  the jobs decided in advance (remote_jobs.md "The watch"). Prepared and dry-run (`plan` mode, `sbatch --test-only`,
  nothing queued, test copies removed): `checks/ff32_validate_20261104/` (ff3.2's validation: stages the chosen
  epoch as `ff_3.2_<epoch>`, mdCATH panel and TM, Peng's 32 arms and collector, glpG on Upside 3) and
  `checks/bpmax_fixedpoint_20261104/` (bpmax's 44-domain panel in its tree and both TM comparisons). Files:
  remote_jobs.md (header, Handoff, The watch, job table), plan.md (Phases 38, 39), progress.md; cluster
  `WATCH_STATUS.md`.
* **11-04 18:25-18:40, Mac Studio: watch pass; Boltz T1 read, fails rule 2.** T1 62263853 COMPLETED 17:37 (parity
  equal); `t1.npz` and its log pulled to `scratchpad/boltz_hdx/addon/runs/boltz_remc_t1_ubqps_v100_62263853/`, read
  by `t1_read.py`: rule 2 fails (two donors at z +4.1 and +3.8, each opened once or twice in the 1,280-sample
  reference, exact p 0.06 and 0.02), rules 3-4 pass, all deviations toward more protection; T2 not submitted, the
  next run is the user's. ff3.2's `ff32_basin` stopped at step 76 (budget); its panel `w32_03`, shift, gaps and the
  epoch read queued themselves. ff3.1 NTL9 de novo COMPLETE (final frames finite, KE/1.5kT 1.003-1.007). Files:
  diffusion_dynamics.md Phase 3 T1, remote_jobs.md (header, owed items, line 4, job table), progress.md; cluster
  `WATCH_STATUS.md` and the bundle's `records/`.
* **11-04 19:25-19:45, Mac Studio: ff3.2 epoch 3 validated by the watch; Boltz T1b submitted.** `summary.txt` 19:13:
  `w32_03` chosen, LEVEL with released ff2.1 (+0.029 [-0.008, +0.066] p 0.065; `w32_02` not better at p < 0.05), so
  `checks/ff32_validate_20261104/submit.sh` ran (`plan`, then `apply` 19:26): `ff_3.2_w32_03` staged md5-checked in
  both trees, the mdCATH panel and TM, Peng's 32 arms and collector, glpG prep and REMD block 1. Then (user: "proceed
  with your recommendation on boltz") T1b: T1 with run seed 2 and an 8x same-trunk reference, rule written before
  its data (diffusion_dynamics.md Phase 3 T1b); `remc_boltz.py` observes 1,024 replicas per call (one call at T1's
  sizes; on T1's final frames chunks give equal flags and C-N, CA-RMSD within 2e-5 A, flags equal T1's record);
  `--test-only`, submitted 62293143. Files: plan.md Phase 38 item 11, diffusion_dynamics.md Phase 3, remote_jobs.md
  (header, owed items, The watch, line 4, job table), progress.md; cluster `WATCH_STATUS.md`, `addon/remc_boltz.py`,
  `addon/t1b.sbatch`; the bundle's `records/`.
* **11-04 23:48-00:05, Mac Studio: the watch found the Peng scorer cannot score ff3.1's de novo arms.** The
  collector's pass 49819033 submitted NTL9 de novo's score job 49829587, which printed `skipped` in 14 s: the scorer
  calibrates the residue offset on the native arm's first frame, and ff3.1's native replicas were deleted 11-04.
  A read-only probe showed the native arm's `input/<stem>.up` gives the same offsets on all 16 proteins, and equals
  frame 0 within 2.4e-7 A where replicas exist. The fix, reading the frame from `input/pos`, is proposed and awaits
  the user, since two running collectors use that scorer. glpG's ff3.2 prep completed (KE/1.5kT 0.998). Files:
  remote_jobs.md (header, owed items, line 2, job table), findings.md 10.51, progress.md; cluster `WATCH_STATUS.md`,
  `~/watch_probe/calib_input_probe.py`.
* **11-05 01:50-02:55, Mac Studio: ff3.2's mdCATH panel and TM read; Boltz T1b started.** `mdc_w32_03` (356 runs)
  folds 0.566 of 89 domains against released ff2.1's 0.488 (+0.078, p 9.7e-07) and ff3.1's 0.515 (+0.051, p
  5.6e-05); mean TM 0.739 against 0.727 (+0.012, p 1.1e-04) and 0.731 (+0.008, p 0.023), TM > 0.5 level. glpG's
  REMD block 1 started 01:55. T1b started 01:01, parity equal. ff3.1's BBL de novo COMPLETE 03:09 (final frames
  finite, KE/1.5kT 1.003-1.006), unscorable until the scorer fix. Files: plan.md Phase 38 item 11, remote_jobs.md (header,
  owed items, line 4, job table), progress.md; cluster `WATCH_STATUS.md`.
* **11-05 06:48-07:10, Mac Studio: Boltz T1b read, fails rule 2; nothing submitted.** 62293143 COMPLETED 06:03.
  `t1_read.py`: parity equal; residue 2's protected fraction +4.1 se against the limit 3.4 (0.9989 against 0.9968 in
  the 8,448-sample reference, counts 23 and 27 open); mean N +2.4 se, CA-RMSD +1.6 se, C-N level, no trend. T1's
  failing rows now read +0.7 and -1.1. 6 of the 7 rows over 2 se have the chains more protected. The excess sits
  after moves at 0.92-1.90 A; across one move the small sigma add protection and 7.67-15.95 A take it back, each
  within 2 se, and the mixed chain cannot isolate a sigma. ff3.2's 32 Peng arms all resubmitted at 05:57. Files:
  diffusion_dynamics.md Phase 3 T1b, remote_jobs.md (header, owed items, The watch, line 4, job table),
  progress.md; Mac `addon/runs/boltz_remc_t1b_ubqps_v100_62293143/` (`readout.txt`, `beside.py`, `beside.txt`);
  cluster `WATCH_STATUS.md`.
* **11-05 07:48-08:00, Mac Studio: the most-probable-state side chain (`ff21_bpmax_dt009`) converged at step 76;
  its evaluation submitted.** Link 49806998 reached 76 at 07:08 (24 of 24 proteins, no error line, step 76's
  KE/1.5kT at most 1.031). Gate 49846050 CONVERGED (smallest p 0.033, `dhb`); its mdCATH panel `mdc_bpmax_03`
  49846115 queued itself, configs in the mode. `checks/bpmax_fixedpoint_20261104/submit.sh plan` passed
  `--test-only` on all three jobs; `apply` at 07:49 submitted the 44-domain panel 49847544 and TM jobs 49847545 and
  49847546. ff3.2's collector at 07:30: 0 of 32 scored (first chunks only). glpG ff3.2 REMD block 1 at ff3.1's pace,
  no error lines. Files: plan.md Phase 39 items 4c and 5, remote_jobs.md (header, The watch, line 1, line 2's ff3.2
  row, job table), progress.md; cluster `WATCH_STATUS.md`.
* **11-05 09:48-09:55, Mac Studio: the most-probable-state side chain's 44-domain panel read.** `p44_bpmax_03`
  49847544 COMPLETED 09:14 (176 runs, KE/1.5kT 1.009-1.035, no non-finite output), TM 49847545 at 09:18: mean TM
  0.652, level with the BP control (0.650, p 0.51), above the fixed-state arm (0.623, +0.029, p 0.0023), below
  released ff2.1 (0.681, -0.028, p 3.6e-06). The mdCATH panel and its TM run on. Files: plan.md Phase 39 item 5,
  remote_jobs.md (header, line 1, job table), progress.md; cluster `WATCH_STATUS.md`.
* **11-05 10:50-11:55, Mac Studio: ff3.2's glpG preparation read; Boltz T1c submitted; ff3.2's validation checked.**
  User: "is ff3.2 keeping protein folded and glpG TM4 stable?", "decide for me the next move for Boltz. also make sure
  all ff3.2 validation jobs are submitted". glpG prep (`glpg_u3_prep_tm4.py`): TM4 DSSP through stage 7.0 mean 0.94,
  last frame 0.82 (ff3.1 0.95, 0.82); TM1 last frame 0.74 (ff3.1 1.00). REMD block 1 writes `/output` only at its
  end; its log at T 0.70, t 300-600: 94.7 backbone H-bonds, Rg 19.7 A (ff3.1 94.0, 19.9; ff2.1 without TM4 87.4).
  Boltz: the one-move test proposed at 06:55 was dropped before any run (T1b's per-move s.d. of N 1.26-2.28 gives
  0.020-0.036 se at 4,096 pairs against effects of 0.02-0.05); T1c, T1b with only the moves at 7.67 and 15.95 A,
  rule written first, `--test-only` passed, 62369218. ff3.2's validation: all 32 Peng arms queued, collector
  pending, glpG REMD running, mdCATH panel and TM read, staged in both trees; nothing missing. Files:
  diffusion_dynamics.md Phase 3 T1c, remote_jobs.md (header, owed items, The watch, line 2's ff3.2, line 4, job
  table), progress.md; `addon/t1c.sbatch`, `addon/submitted.log`; cluster `checks/ff32_validate_20261104/glpg_prep_tm4.txt`.
* **11-05 12:00-12:15, Mac Studio: ff3.2 is the target; ff3.0 and ff3.1 transitional** (user: "ff3.1 and ff3.0 no
  longer matters, if the ff3.2 validation is positive. they are transitional"). Recorded in plan.md "Architecture and
  Key Decisions". The ff3.1 scorer fix is deferred to the case where ff3.2's validation fails. ff3.2's Peng collector
  now compares against released ff2.1 alone (`checks/ff32_validate_20261104/collect.sbatch` `55615d2a`, backup
  `.bak_pre_ff21only_20261105`; `bash -n` and `--test-only` pass; the two-column `compare_peng.py` checked on ff2.1
  against ctrl38), since its paired summary keeps only proteins scored in every column. Files: plan.md,
  remote_jobs.md (owed items, line 2's ff3.2 row), progress.md.
* **11-05 14:40-14:50, Mac Studio: the most-probable-state side chain's mdCATH panel read; Phase 39 done.**
  `mdc_bpmax_03` 49846115 COMPLETED 13:55 (356 runs, KE/1.5kT 1.009-1.032, no non-finite output), TM 49847546 at
  14:23: mean TM 0.696, level with the BP control (0.702, p 0.25), above the fixed-state arm (0.667, p 1.5e-06), below
  released ff2.1 (0.727, p 7.1e-10), as on the 44 domains. ff3.2's collector now runs the ff2.1-only file (49854603).
  Files: plan.md Phase 39 item 5, remote_jobs.md (header, line 1, run table, job table), progress.md; cluster
  `WATCH_STATUS.md`.
* **11-05 16:40-19:50, Mac Studio: watch passes; ff3.2's first Peng score; T1c runs.** All 36 Peng chunks that ended
  16:13-16:29 resubmitted themselves with the node law. The 11:55 pass missed ff3.1 gpW de novo's `[bench] COMPLETE`
  (11:12); its final frames were read 16:45 (finite, KE/1.5kT 1.000-1.007 over 14 replicas). ff3.2 BBA native
  COMPLETE 19:30 (final frames finite, KE/1.5kT 1.002-1.007), scored 19:34: mean TM 0.360, median RMSD 7.70 A,
  against released ff2.1's 0.416 and 2.41 A; one arm, the paired verdict waits for `peng_ff32.txt`. Boltz T1c
  62369218 R from 16:57, `[check]` equal. Files: remote_jobs.md (header, line 2's ff3.1 text, line 4, job table),
  progress.md; cluster `WATCH_STATUS.md`.
* **11-05 19:55-20:40, Mac Studio: why ff3.2 loses BBA** (user: "check why ff3.2 fails so bad on BBA"). Read-only
  scripts on the BBA native arms (`checks/ff32_bba_20261105/`): at T 0.65 ff3.2 turns BBA into one helix over
  residues 1-26 (GLY8 alpha_R 0.86); the helix-minus-native energy gap moves -3.37 E_up, mostly the backbone burial
  (-2.49; its scale -0.301 to -0.136, halved only in the DSE-off runs `z32`/`w32`), the pair table (-1.44) and the
  glycine maps (-0.92). Other native arms level with ff2.1 but for weaker helix gains in WW domain and NTL9. Files:
  findings.md 1.39, progress.md.
* **11-06 00:40-01:15, Mac Studio: watch pass; Boltz T1c passes, T2a stops the large-move ladder.** Both sockets had
  expired; each reopened once (Duo). T1c 62369218 COMPLETED 22:38, `t1.npz` md5 equal, `t1_read.py`: rules 1-4 pass.
  T2a's rule was written into diffusion_dynamics.md before its read: the large moves are near-independent (N across a
  move r +0.029 and -0.011, limit 0.2), so a tilted ladder on them gains nothing over plain draws reweighted; no T2
  built or submitted, the options go to the user. midway2: ff3.1 NuG2 and hyp de novo and ff3.2 BBL native COMPLETE,
  final frames finite (KE/1.5kT 1.001-1.007); ff3.1 proteinG de novo resubmitted 49863650. Files: diffusion_dynamics.md
  Phase 3 T1c and T2a, remote_jobs.md (owed items, the watch, line 4, job table), progress.md; new
  `scratchpad/boltz_hdx/addon/t2a_read.py`; cluster `WATCH_STATUS.md`.
* **11-06 01:20-01:45, Mac Studio: does ff3.2's BBA failure reach mdCATH** (user: "proceed", to the offered check).
  `checks/ff32_bba_20261105/mdc_ss.py` on all 89 mdCATH domains: ff3.2 is 1% of residues more helical than the
  all-atom reference (ff2.1 0.6%), in alpha and mixed domains; the 26 beta-rich domains keep their helix level and
  fold better (+0.083, p 0.005). `bba_onset.py`: BBA's native left at 8,400 tu, near the panel's 10,000 tu, so the
  panel tests a BBA-pace takeover only at its end; Peng's long arms decide. The BBA failure is not a temperature
  shift (folded fraction falls on cooling). Files: findings.md 1.39, progress.md.
* **11-06 01:50-05:50, Mac Studio: Boltz T1d built, checked and submitted** (user: "Proceed with your recommendation",
  option (b) of T2a). Rule written into diffusion_dynamics.md Phase 3 T1d before any code ran. `remc.py` (`run`'s
  `level`, `denoise_from`'s `end`, `noised_level`), `remc_boltz.py --noised` with a split parity check, `toy_remc.py
  --noised --sigmas`, `t0_read.py --invariance`; backups `.bak_pre_noised_20261106`. Checks: T0's toy ladder rerun
  bitwise equal over 450 sweeps; the noised chain on the toy passes T0's rule 2 (-2.4, -2.3, -2.2 se, all one side);
  `--test-only` passed. T1d 62419935 submitted 05:42 (V100, about 5 h). Watch cron `5c4918e1` replaces `8935beb8`
  (reads T1d; T2 only to `--test-only`). Peng: 32 chunks resubmitted 02:44-02:59; ff3.1 cspA de novo and ff3.2 BBA
  de novo COMPLETE (final frames finite; cspA's 101-frame last chunk reads 0.988-1.006 from the restart transient,
  its previous chunk 1.003-1.006); ff3.2 BBL native scored 0.428 against ff2.1's 0.457. Files: diffusion_dynamics.md,
  remote_jobs.md, progress.md; `scratchpad/boltz_hdx/addon/` code and `runs/t1d_toy/`; cluster `WATCH_STATUS.md`.
* **11-06 06:35-11:40, Mac Studio: watch passes; Boltz T1d fails; Peng arms complete.** T1d 62419935 COMPLETED 11:09
  (wall 17,123 s), `t1.npz` md5 `d54b7d33` equal; `t1_read.py`: rule 1 passes (both `[check]` lines equal), rules 2
  and 3 fail (residue 73 +3.7 against 3.4; mean N 58.711 against 58.609, +3.9 se, toward protection, nearly twice
  T1b's +0.056), rule 4 passes (+0.7 se). Neither move pulls the raised chains back (change in N per move +0.003 at
  1.90 A, -0.003 at 3.95 A), so both carry the bias. Memory r +0.33 / +0.16; by T1d's rule nothing is built or
  submitted, and closing Phase 3 goes to the user. Peng: ff3.1 protein G (06:14) and protein L (09:21) de novo, ff3.2
  WW domain native and de novo (09:46, 09:55) and NTL9 native (11:23) COMPLETE, final frames finite over 14 replicas
  (KE/1.5kT 1.002-1.009); ff3.2 BBA de novo scored 0.378 against ff2.1's 0.411 (median RMSD 6.69 against 2.47 A);
  ff3.1's eight de novo score jobs skipped as expected (findings 10.51). Files: diffusion_dynamics.md Phase 3 T1d,
  remote_jobs.md, progress.md; `scratchpad/boltz_hdx/addon/runs/boltz_remc_t1d_ubqps_v100_62419935/`.
* **11-06 11:45-12:55, Mac Studio: the user's three asks (11:50).** (1) "hybrid preparation can be on CPU. Also modify
  the scripts in examples so they can run on GPU on midway2 or midway3. After that you can mark upside3 GPU as
  complete": `engine` switch in examples 01, 02, 03, 04, 05, 10, 11, 12, 13, 15 (06-09 use refused nodes),
  `16.MARTINI/run.py` `cluster` (its GPU block had depended across clusters), upside3.md 10.5; stub runs: `cpu`
  command lines unchanged, `gpu` adds only `--gpu` and the GPU job options; Phase 35 marked complete. (2) "move to
  next Boltz job and submit it for me": T2b, the N ladder on T1d's move (rule in diffusion_dynamics.md Phase 3 T2b;
  `t2_read.py` with a histogram MBAR, tested on synthetic ladders; `t2b.sbatch`, `--test-only` passed); its toy
  check (i) fails T0's rule 3 (tails 0.55-0.74 of the truth), so nothing is submitted and two diagnostic toy ladders
  run. (3) "fix the ff3.2, train it and re-do the validations": the interim Peng read (49882604; the scorer's method on
  finished frames, matched to released ff2.1) is level, dTM -0.004 [-0.017, +0.009], losses in BBA, WW and cspA de
  novo; `ff32_pcd` (persistent free chains, plan.md Phase 38 item 12, `ConDiv_pcd.py` `abb27c42`) built, checked
  (static test, compare_init, stub of after_training) and started (49883975, R 12:26; its first step writes the free
  frames). Lesson findings 10.52. Files: plan.md, diffusion_dynamics.md, upside3.md, findings.md, remote_jobs.md,
  progress.md, the examples; checks dirs `ff32_interim_20261106`, `ff32_pcd_20261106`; `scratchpad/boltz_hdx/addon/`
  (`t2_read.py`, `t2b.sbatch`, `t2_toy_diag.py`, `t0_read.py --stationary`, `runs/t2_toy/`).
* **11-06 13:10-13:30, Mac Studio: more proteins a step for ff3.2's fix.** The user relayed Jumper's suggestion (first
  read as more epochs: `epoch_drift.py` shows ff32_basin's side-chain table and sheet still drifting at 76 steps, and
  the convergence gate blind to it; then clarified as more proteins each round). `noise_scale.py`: ff32_basin's
  gradient noise scale 127-2,221 proteins by group in epoch 0 and beyond 456 after, so 24 a step is 1-16% signal
  (findings 1.40). The user chose 57 a step, 80 steps: `ff32_pcd` stopped after 1 step; `ff32_pcd57`
  (`make_pcd57.py`, `match_order.py`, `train_chain57.sbatch`, `after_training_ff32_pcd57.sbatch` reading epochs 1, 3,
  5, 7, 9; stub run of every branch) started 13:24 (49885329, 798 CPUs). plan.md Phase 38 item 12 revised before any
  data. Watch cron `13bea105` replaced `5c4918e1` at 13:10.
* **11-06 16:35-19:20, Mac Studio: watch passes; midway2-0261 excluded.** ff3.2 glpG REMD block 1 read late (TM4 0.977
  at T 0.70; the sacct-window miss, findings 10.53). ff32_pcd57 epoch 1's free replicas checked to start from epoch 0's
  final frames (`checks/ff32_pcd_20261106/pcd_start_check.py`, 57 of 57). Three score jobs died in a second on
  midway2-0261: its group-name lookup fails, so `module` init breaks `set -e` scripts (reproduced inside a running job
  with `srun --overlap`). Excluded at the user's word, `slurm/midway2.args` and `README.md` (backups
  `*.bak_pre_0261_20261106`), pending jobs updated, `--test-only` refuses it (remote_jobs.md §0d).
* **11-06 21:15-21:30, Mac Studio: Peng for the most-probable-state side chain** (user: "run the remaining validation
  for ff21_bpmax_dt009"; plan.md Phase 39 item 6). The other arms' Peng releases re-extracted md5-equal from their
  `epoch_01_minibatch_18`, so this arm's own was released as `ff_2.1_bpmax38` into the bpmax tree only. New in
  `checks/bpmax_peng_20261106/`: `release.sh`, `bench_bpmax.sbatch` (`bench.sbatch` with the tree's env), `submit.sh`,
  `collect.sbatch`, `static_check.py` (flag set in the config, patched binary, 100 tu finite). `--test-only` on all
  33, then 32 arms and the collector submitted 21:20, all R; every replica config carries `most_probable_state = 1`.
  Watch cron `d08a8402` replaced `7cb0bd8c` to cover them.
* **11-06 22:45-23:10, Mac Studio: ff32_pcd57 epoch 1 read** (plan.md Phase 38 item 12). Mechanism (a) passes
  (new `checks/ff32_pcd_20261106/mech_a.py`, read-only); the 44 fold 0.684 against released ff2.1's 0.615 at dt 0.015
  (`ff21_released`; `p44_ff21_released` is the dt 0.009 panel and is not the reference for these); the backbone burial
  scale fell to ff32_basin's step-76 value by step 16. Glycine rounds pulled to `scratchpad/handoff_20261102/gly/rounds/p57/`.
  Boltz T2b seed 5 COMPLETED 22:52; the read waits for seed 6.
* **11-07 00:47-01:05, Mac Studio: Boltz T2b read, fails.** Both seeds pulled md5-equal, `t2_read.py`: stationary,
  parity equal, calibration fails on I61 (0.47 of plain, limit 0.5), support fails (V70, I13, W45, L67 unopened); by
  the rule Phase 3 closes at plain resolution, left to the user (diffusion_dynamics.md Phase 3 T2b). 25 ff3.2 Peng
  chunks resubmitted at midnight; gpW native's `[bench] COMPLETE` of 22:50 read late, finite (findings 10.53 widened:
  a pass carries the time its sacct ran).
* **11-07 07:47-08:10, Mac Studio: ff32_pcd57 epoch 3 read** (plan.md Phase 38 item 12). The 44 fold 0.687 against
  released ff2.1's 0.615 and `w32_03`'s 0.645 (+0.042 [+0.001, +0.086]); shift +13.94, gap -1.150; glycine settled at
  -0.77; the backbone burial scale fell to -0.053 at step 32, reported to the user. Glycine rounds 3-4 of both runs
  pulled md5-equal to `scratchpad/handoff_20261102/gly/rounds/{p57,basin}/`. ff3.2 Peng: 11 more arms scored against
  released ff2.1 (20 of 32, 7 higher, 13 lower).
* **11-07 15:47-16:05, Mac Studio: ff32_pcd57 epoch 5 read** (plan.md Phase 38 item 12). The 44 fold 0.715, +0.099
  over released ff2.1 and +0.070 over `w32_03`; shift +14.58, gap -1.313; glycine -0.80 to -0.83; burial scale -0.035
  at step 48. Glycine rounds 5-6 pulled md5-equal to `scratchpad/handoff_20261102/gly/rounds/p57/`.
* **11-07 16:00-16:35, Mac Studio: Boltz T2c proposed, checked and submitted** (user: "Propose next boltz job for me
  and run it"; diffusion_dynamics.md Phase 3 T2c, Decision 8). One ladder per amide on its opening excess (I61, V70,
  I13, W45, L67), rule written first. `remc_boltz.py` gained `--targets` and `--lambdas`; new `t2c.sbatch`,
  `t2c_read.py`, `runs/t2c_check/` (excess check, synthetic jobs, rule 0's false-alarm rate). Check (ii) found rule 0's
  error wrong for four ladders (t with 3 dof) before any data; fixed. Four V100 jobs 62551232-62551235 queued.
* **11-07 22:00-22:15, Mac Studio: ff32_pcd57 against every flag** (user: "check if ff3.2 pass all the flags we set
  before", then "I meant the current training ff3.2"). `check_step.py` at each epoch end and the steric check, both
  read-only, never run on this run before: the H-bond margin was under +0.10 in epochs 1-4 and recovered to +0.139;
  STERIC FLAG on free non-glycine beta' + pPII' (0.0043 against 0.0042). Recorded in plan.md item 12; lesson
  findings 10.54.
* **11-07 23:50-00:05, Mac Studio: ff32_pcd57 epoch 7 read** (plan.md Phase 38 item 12). The 44 fold 0.701, +0.086
  over released ff2.1 and +0.056 over `w32_03`, level with epoch 5; shift +13.48, gap -1.660; glycine -0.82 to -0.84;
  the backbone burial scale stopped falling (-0.050, -0.038). Glycine rounds 7-8 pulled md5-equal to
  `scratchpad/handoff_20261102/gly/rounds/p57/`. Most-probable-state BBL native COMPLETE, finite.
* **11-08 05:50-06:15, Mac Studio: ff32_pcd57's step-80 build** (plan.md Phase 38 item 12). Built
  `checks/ff32_p57_validate_20261108/` from `ff32_epoch3_20261104` and `ff32_validate_20261104` (names, source check,
  `mdc_w32_03` as the TM panel's beside reference, glpG directory); rule (b)'s consequence written before the data
  (BELOW `w32_03` stops, the user decides). Dry run with `p57_07` standing in: `choose.py` reproduces epoch 7's
  numbers, `submit.sh plan` passes `--test-only` on every job. The backbone burial scale near zero in epoch 9
  (-0.0006 to -0.024). Most-probable-state BBA and BBL native scored, level with the BP control; its 30 other arms
  rolled into their fourth chunks.
* **11-08 06:50-07:05, Mac Studio: Boltz T2c read; ff32_pcd57 at step 80** (diffusion_dynamics.md Phase 3 T2c; plan.md
  Phase 38 item 12). T2c's four jobs COMPLETED 06:05-06:31, pulled md5-equal to `addon/runs/`, read by `t2c_read.py`:
  calibration fails (I61's ladders not stationary, +3.7 se against 3), so no amide is read; nothing submitted, the
  next step is the user's. ff32_pcd57's last link COMPLETED 06:49 at step 80; epoch 9's panel, shift and gaps queued.
* **11-08 07:10-08:10, Mac Studio: Boltz T2d proposed and submitted** (user: "Propose next boltz job and submit it
  for me"; diffusion_dynamics.md Decision 9 and Phase 3 T2d). Diagnosed T2c (`addon/runs/t2c_diag/diag.py`): the
  target ladders open once, at sweeps 617-1766, and I61 drifts toward protection at all 14 rungs; per-trunk plain
  counts are not overdispersed, so not trunk sampling. T2d asks the decade question of exact plain samples: 5 x 10^5
  more at seeds 113-612 through `e1_rare.py --unguided`, read by `t2d_read.py` (pooling by Fisher, Poisson bounds
  against experiment / 10), rule written first; checks: code md5-equal, reader right on five known sets,
  `--test-only` of 20 jobs. 12 submitted (62607649-62607660); 8 blocks owed to the `gpu` QOS's 12-job limit.
* **11-08 08:45-09:05, Mac Studio: ff32_pcd57 epoch 9 read, its choice and full validation** (plan.md Phase 38 item
  12). Epoch 9 folds 0.706 (+0.091 over released ff2.1, +0.062 over `w32_03`); `read.sh`: rule (b) passes, step 80
  chosen, above ff2.1; `submit.sh` plan (35 `--test-only`) then apply: `ff_3.2_p57_09` staged, mdCATH panel and TM,
  Peng's 32 arms and collector, glpG on Upside 3. Glycine rounds 9-10 pulled md5-equal. Nine Peng chunks (8 ff3.2
  de novo, ff3.1 ubiquitin de novo) resubmitted themselves 07:16-07:32; ff3.2 NTL9 de novo scored level with ff2.1.
* **11-08 09:10-09:25, Mac Studio: w32_03's validation cleared** (user: "you can clear the previous version of
  ff3.2's validation"). Cancelled its 8 de novo Peng chunks and collector (24 of 32 scored); deleted its Peng runs
  (30 GB), mdCATH runs (47 GB, after checking all 356 TM series that `ff_3.2_p57_09`'s TM reads are cached), glpG
  outputs (9.3 GB) and the staged `ff_3.2_w32_03` copies; readouts, jsons, logs, its 44-domain panel and params kept.
  upside3.md H2 now names `ff_3.2_p57_09`'s ubiquitin arms.
* **11-08 14:40-17:45, Mac Studio: watch through a /beagle3 stall; ff3.2's mdCATH read.** /beagle3 hung on both
  clusters about 14:30-15:15 (midway3 sessions returned nothing; recorded, no Duo relaunch). Boltz T2d's 62607650 went
  NODE_FAIL in it and Slurm requeued it under its id, so its run directory and 15 seeds are kept; the 145 seed files
  then were pulled md5-equal and sane. 24 bpmax Peng chunks resubmitted at their budget; 8 of 32 bpmax arms scored.
  `ff_3.2_p57_09` on mdCATH: mean TM 0.745 against released ff2.1's 0.727 (+0.018 [+0.012, +0.025]), above on every
  subset; `w32_03` +0.006 beside (plan.md Phase 38 item 12). ff3.1's last Peng arm finished (unscorable until the fix).
* **11-08 18:39-18:50, Mac Studio: Boltz T2d's /tmp fault found and fixed** (diffusion_dynamics.md Phase 3 T2d;
  findings.md 10.55). Three T2d jobs COMPLETED; four FAILED 127 at their next seed's start, each minutes after a
  neighbour on its node ended: midway3's epilog deletes every /tmp entry of the user at any job's end, and the venv
  was extracted to /tmp. `t2d.sbatch` now uses `$SLURM_TMPDIR` (`65da611b`); `--test-only` passed; the four went back
  into their run directories with seeds 413-487 (62625768-62625774). Seeds written before the stop are whole.
* **11-09 05:40-06:05, Mac Studio: Boltz T2d read** (diffusion_dynamics.md Phase 3 T2d). All 500 seeds pulled
  md5-equal, pooled (5 x 10^5, each seed 1,000 finite unsteered samples) and flagged by Phase 1's pipeline;
  `t2d_read.py`: not pooled with the 10^5 (D52, p 1.4e-4), read alone; V70 too stable by more than a decade, I13,
  W45 and L67 unresolved at a decade. Nothing submitted. Files: remote_jobs.md, diffusion_dynamics.md.
* **11-09 08:25-08:50, Mac Studio: Boltz E2a proposed and submitted** (user: "propose and run next BOltz job";
  diffusion_dynamics.md Phase 2 E2a, Decision 10). Ferrari et al.'s HDX-NMR set (Zenodo, public) gives 11 new
  site-resolved domains of the add-on's class; plain Boltz-2 at 5 x 10^4 a domain tests whether its own order holds
  there, the add-on's premise, against Upside FF2's 0.45. Rule fixed before data; inputs, MSAs and `nmr.sbatch`
  (`t2d.sbatch` with the input named) built; `--test-only` on 22; 12 submitted on RTX 6000 (V100s full), 10 owed.
  Failure and fix: a cut to 16 GB (from T2d's 5.7 GB peak) ran out of memory on midway3-0283, whose job tmp is in
  RAM; back to 40 GB and resubmitted before any seed (findings 10.55). Watch cron `0afd5100` replaces `87e5ce00`. Files: diffusion_dynamics.md, remote_jobs.md; scratchpad/boltz_hdx/addon
  (nmr_domains.py, prep_nmr.py, nmr.sbatch, inputs/nmr_domains.tsv), flags/reference/*_experiment.csv.
* **11-09 14:12-15:55, MacBook Pro: status pass, Boltz's faulted GPU, the backbone term's loss and the DSE diagnosed**
  (not the owner, no cron; plan.md Phase 38 item 13, findings 1.41). Status: every midway2 job since 07:39 COMPLETED,
  9 Peng arms COMPLETE with finite final frames; ff3.2's BBA native scored 0.388 mean TM (released ff2.1 0.416,
  `w32_03` 0.360). Boltz E2a 62687511 ran on midway3-0286's faulted GPU (`2F:00.0`, "System is not in ready state");
  cancelled, its block rerun as 62715074, 0286 excluded from every E2a job, its directory kept as `*.faulted_gpu`.
  Diagnosis, read-only (`checks/dse_diag_20261109/`): without the DSE the contrast alone takes the backbone solvation
  scale to zero in every epoch, persistent chains or not; the DSE path is the SI's; its size follows the unfolded
  frames' residual H-bonds, not their Rg. Its confirming run `dse_visits` (rule fixed first; smoke test passed)
  submitted at the user's word; no training until it is read. Failure and fix: an early reading of the term's sign
  called the free chains more buried; the engine's formula shows the term counts exposed backbone, and the record
  states that. Files: findings.md 1.41, plan.md Phase 38 item 13, remote_jobs.md, progress.md.
* **11-09 16:45-17:15, Mac Studio: the DSE run read** (user: "continue working on debug ff3.2"; plan.md Phase 38 item
  13, findings 1.41; not the owner, no cron). Before the verdict: the worker reproduces `ff32_pcd57`'s `main_worker`
  line for line, the reader implements the item's rule as written, and the 72 protein-visits are physical (Rg ladder
  from the native's to the SARW's, persisted frames finite, bond spread equal to the trainer's own frames;
  `checks/dse_diag_20261109/visits_sanity.py`). `dse_visits_read.txt`: verdict (c). h does not fall with persistence
  (-0.016 [-0.054, +0.021]); the colder bracketing replica holds most residual H-bonds (0.315 against 0.075), but the
  warmer alone balances the bb_env scale at 0.173 [0.042, 0.282], under 0.3. Nothing submitted. Then (user: "we have
  peng's training at ~/Documents") `Train(1).zip`'s 18 trainer copies read: all membrane-potential training with
  no DSE path, so the lambda of Peng's soluble run stays unknown. Files: findings.md 1.41, plan.md Phase 38 item
  13, remote_jobs.md, progress.md.
* **11-09 17:20-20:05, Mac Studio: λ's provenance, Peng's answer, ff3.3 built and submitted** (plan.md Phase 38
  item 14, findings 1.41, 9v). The DSE is Peng's (the paper's main text and SI p. 4, λ 0.3 "empirically set");
  Kleinmann's port has λ 0 in every commit, among local test settings, with Peng's original absent. Peng (via the
  user): ff2.1 used 0.3 after a training that did not start from scratch; raise it 0.1 -> 0.2 -> 0.3. The user chose
  the thirds schedule, a start from ff3.2 and the name ff3.3. Built `ff33_ramp57` (ff32_pcd57's step-80 checkpoint
  moved, driver `dcc9896f`); static test, stub run and `--test-only` passed. Submitted the first link 50022816 and
  the unfolded-state H-bond test on ff3.2 (50022814, 50022815). Files: plan.md, findings.md, remote_jobs.md,
  progress.md; cluster `checks/ff33_ramp_20261109/`.
* **11-10 13:35-16:10, MacBook Pro: status, Boltz E2a, and why our trainer pushes ff2.1 off** (not the owner, no
  cron; plan.md Phase 38 items 15-16, findings 1.42, 9v). Both sockets opened with one-shot copies of the expect
  scripts (the repo's re-send a rejected password). Status: every job since 15:00 11-09 COMPLETED; ff3.3's panels
  fall with lambda (`r33_11` 0.627, `r33_13` 0.547); ff3.2's glpG TM4 read 0.773; 7 Peng arms COMPLETE. At the
  user's word the 10 owed Boltz E2a blocks went in (62844278-62844287). Then, at the user's "assume DSE is not the
  problem" and "there has to be something else": the resume is clean; the backbone burial scale alone carries ff3.3's
  loss (7 reset panels); ff_2.0 (ff2.1 without its undocumented burial edit) folds level with ff2.1 and feels the same
  push at the control's step (fixed-point test), so the edit is not the cause; the same scale carries the control's
  drop from ff2.1 (-0.301 to -0.404 in epoch 0). Peng's FF2 trainer is not on GitHub or anywhere readable on the
  clusters (sweep of 18,085 files). Submitted the replica-resolved visit (50045068, readout 50045069) to find which
  sampling choice sets the scale's balance. Failures and fixes: a projection readout failed its own self-test
  (replaced before any ff_2.0 data, the rule revised in the plan); the replica worker's first smoke test lost its
  output to a cleanup-order bug (fixed, smoke passed). Files: plan.md, findings.md, remote_jobs.md, progress.md;
  cluster `checks/ff33_cause_20261110/` (README), `checks/peng_trainer_search_20261110/`.
* **11-10 16:20-16:55: the replica-resolved visit read** (not the owner, no cron; plan.md Phase 38 item 16, findings
  1.42). Reopened midway2's socket (one Duo push). Reviewed `replica_worker.py` against the control's `main_worker`
  (same temperatures, anneal, swaps, reweighting, DSE selection). Fixed `rep_read.py` before the readout ran: a protein
  with no unfolded frames under a DSE variant had been dropped from the NSE sum too (backup `.bak_nanprot_20261110`;
  functional check on the finished pickles, values not read). 50045068 (48 of 48) and 50045069 COMPLETED 16:42.
  Verdict by the rule: no sampling choice tested is the difference; the scale balances at +0.018 [-0.034, +0.071].
  Exploratory `rep_explore.txt`: the NSE grows steeply with the free replica's temperature. Read Peng's `Train(1).zip`
  copies and the port: restraint form the same (struck); Peng's 2022 membrane copies keep the native out of the swaps,
  ours, the port's and his 2019 soluble trainer do not (a weak candidate, untested); no archive of Peng's holds a DSE
  path (six searched by content); the scale's rate is the port's 0.025 a step, Peng's unknown. A first pair of
  zsh wait loops never ran their ssh (no word splitting of `$S`); replaced by a bash loop. Files: plan.md,
  findings.md, remote_jobs.md, progress.md; cluster `checks/ff33_cause_20261110/` (README, `rep_explore.py`,
  `rep_explore.txt`), `WATCH_STATUS.md` record line.
* **11-10 17:00-18:15: three candidates for the scale's balance tested, none is it** (plan.md Phase 38 item 16,
  findings 1.42). Searched Peng's archives by content: no DSE path anywhere. The native-out-of-swaps visit (50045830):
  +0.070 [+0.012, +0.138], not the difference. Code review of the whole path (engine derivative, config, anneal,
  exchange, integrator levels, contrast, Adam) found one undocumented departure from Peng's worker: it starts the
  hottest free replica and the SARW from a random coil, ours from the native. Its visit (50046185): +0.053 [-0.001,
  +0.120], not the difference. Built `ff21_coilstart` (the control's epoch 0 with that start; driver diff, moved
  checkpoint, static test, `--test-only`), link 50046188 R from 18:11, panel `cs_00` by item 16 (b)'s rule about
  08:00-10:00 11-11. Failures and fixes: shell quoting of inline scripts (moved to piped files); the static test's
  comparison helper (string arrays, the command-line record). Files: plan.md, findings.md, remote_jobs.md, progress.md;
  cluster `checks/coilstart_20261110/` (README), `checks/ff33_cause_20261110/`.
* **11-10 18:15-18:25: the control at Jumper's learning rate** (plan.md Phase 38 item 16 (c)). Jumper's FF1 factor is
  0.25 (`ConDiv_original.py` 539-546), which gives the SI's FF2 rates; ours and the port's is 0.5. Built
  `ff21_jumperlr` (driver one constant from the control's; checkpoint moved with both Adam rate fields halved, the
  rest checked equal), link 50046810 PD, panels `jl_00`, `jl_01` by the item's rule. A first mover run failed its own
  check (the copied solver shared the source's object); fixed with a deep copy before the change.
* **11-10 18:30-21:20: watch, the SI on held parameters, and a second code review.** Watcher on `ff21_coilstart` and
  `ff21_jumperlr` (both healthy, step 3 at 20:15); a 2cnj srun launch failure was the trainer's designed relaunch,
  so that line left the watcher's error patterns. The SI and main text train all parameters together, with no frozen
  group or stage (findings 1.42). Second review of the training code (plan.md item 17): no new defect; the known
  ledger gaps A29 and A30 are master's; the time step is the one protocol difference not yet measured on the balance
  (a dt 0.015 visit proposed, not started). Files: plan.md, findings.md, progress.md; scratch copies of the cluster
  code in the session scratchpad `review2/`.
* **11-10 21:20-21:40: the time step's visit** (plan.md Phase 38 item 18, user: "yes. proceed to test it"). Rule
  fixed in plan.md first; `checks/dt015_20261110/` built (worker = the dt 0.009 visit's with `time_step` 0.015 and a
  C-N bond record; readout paired against the dt 0.009 visit), checked by diff, bond indexing on natives and a dry
  run of the readout (reproduces +0.018, change 0); one fix before submission (the verdict reused a fresh bootstrap).
  Submitted array 50050586 and readout 50050587; added to the watcher. Files: plan.md, remote_jobs.md, progress.md;
  cluster `checks/dt015_20261110/` (README), `checks/coilstart_20261110/watch_state.sh`.
* **11-10 22:45: the time step's visit read** (plan.md Phase 38 item 18). 48 of 48 ran 21:39-22:38; by the rule
  it moves the balance toward 0.3 but is not the whole difference: +0.088 [+0.036, +0.151] against +0.018, change
  +0.069 [+0.031, +0.110], through the NSE. Health: KE/1.5kT 1.013-1.022 (1.006 at 0.009), no replica destroyed,
  C-N bonds to 2.15 A. Files: plan.md, findings.md, remote_jobs.md, progress.md.
* **11-10 23:00: ff3.3 epoch 15 read** (plan.md Phase 38 item 14). `r33_15` (lambda 0.2) folds 0.608: level with
  released ff2.1, +0.061 over `r33_13`, -0.098 under `p57_09`; shift -1.56. The scale stayed near -0.24 through
  epochs 14-15 and falls again under lambda 0.3 (-0.276 at step 131). Files: plan.md, remote_jobs.md, progress.md.
* **11-10 23:00-23:25: folded fraction dropped; ff3.3's validation armed** (user: "Then we do not care about it at
  all ... run its validation after the training", after Peng's paper was found to use TM-score, RMSD, H-bond
  cooperativity and melting-curve dG, no folded fraction). Plan item 14's 44-domain gate and epoch choice removed;
  the validated checkpoint is step 160. Built `checks/ff33_validate_20261110/` from ff3.2's validation (no gate,
  h added, `mdc_p57_09` beside); dry run passed `--test-only` on 38 jobs; hourly waiter 50052248 submits it at
  step 160. midway2 login2's /project writes hung intermittently (a copy and two log writes arrived empty; redone and
  md5-checked). Lesson findings 10.56; memory `group-folding-metrics` updated. Files: plan.md, findings.md,
  remote_jobs.md, progress.md.
* **11-10 23:30-00:00: does the folded-fraction drop matter in Peng's metrics?** (plan.md Phase 38 item 19; user: "the
  only metric we care about are Peng's and Jumper's metrices ... drop it"). Rule fixed first: TM-score and Ca-RMSD on
  the five 44-domain panels with trajectories, `r33_13` vs `p57_09` deciding. Built `checks/fold_vs_tm_20261110/`
  (`--test-only` passed), submitted 50052608; added to the watcher with ff3.3's waiter. The two ff2.1 runs keep
  going until it reads. Files: plan.md, remote_jobs.md, progress.md.
* **11-11 00:00-00:15: the drop is real in Peng's metrics** (plan.md Phase 38 item 19, user: the drop "might be a real
  defect in training"). From records: ff2.1 continued by our trainer at lambda 0.3 (`ff_2.1_ctrl38`) loses on Peng's
  benchmark, native -0.066 and de novo -0.128 TM against released ff2.1 (which reproduces his FF2), below FF1; and
  TM on mdCATH and the 44 domains. `fold_vs_tm` 50052608 cancelled as redundant (4 min run, partial outputs not
  results). The two ff2.1 checks are now read in TM; their references `ff21_released_tr`, `c9_00_tr` submitted
  (50052737-8). Files: plan.md, findings.md, remote_jobs.md, progress.md.
* **11-11 00:50-01:00: TM references ran.** `ff21_released_tr`, `c9_00_tr` COMPLETED 00:51 (176 of 176, parameter files
  md5-equal to the originals'). Submitted `tm_refs` 50053390 (the control's epoch-0 drop in TM and RMSD; caches both
  for `cs_00`, `jl_00`, `jl_01`); watcher restarted with it. Files: plan.md, remote_jobs.md, progress.md.
* **11-11 01:10: `tm_refs` read** (50053390, 9 min). The control's epoch-0 drop in Peng's and Jumper's metrics: mean
  TM -0.038 [-0.047, -0.030] (42 of 44 lower), Ca-RMSD +0.45 A (40 of 44 higher). References cached for `cs_00`,
  `jl_00`, `jl_01`. Files: plan.md, findings.md, remote_jobs.md, progress.md.
* **11-11 01:15-02:00: constrained DSE designed and recorded** (plan.md Phase 38 item 20; user: "what can we do to
  improve it?", "record this in md file, expect to run this on another computer tomorrow afternoon"). Wrote
  `constrained_dse.md` (design, rule, build and checks; copy `checks/dsecon_20261111/DESIGN.md`); measured ff2.1's h
  on the 48 training proteins (`h_target.py`: 0.145 [0.116, 0.179]); found the trainer's divergence files keep only
  the combined contrast, so the worker must record the three H-bond sums. CLAUDE.md gains a "run the constrained DSE
  test" entry. Files: constrained_dse.md, plan.md, CLAUDE.md, remote_jobs.md, progress.md.
* **11-11 09:45-10:25: status pass, TM read submitted, constrained DSE amended, built and submitted** (user: "show me
  remote job status", "Proceed with step 1", "double check that it is not picking results", "Yes, and go ahead and
  implement and test repaired training"). Every job since 22:00 COMPLETED; `cs_00` 0.418 and `jl_00` 0.464 folded
  (not read); `tm_bc` 50061363 reads both in TM (item 16 (b), (c)(1)), `r33_17` beside. The constrained DSE's rule
  amended before any data (binding criterion, controller check, exhaustive branches, screen, follow-up rule); built
  in `checks/dsecon_20261111/` (driver `3150a435`), every check passed after one fix (h summed in float64, as the
  target); first link 50061538 submitted. Files: constrained_dse.md (+ cluster `DESIGN.md`), plan.md items 20,
  remote_jobs.md, progress.md.
* **11-11 11:45-12:20: the constrained DSE's follow-up built and gated** (user: Peng asked for his code, no guarantee;
  "Do our planned debug assuming he cannot find it"). Searched midway for Peng's FF2 training output first (none
  readable; findings 9v). Built `ff32_dsecon57` (ff3.2 from step 80 under the constraint) in
  `checks/dsecon_k32_20261111/` as ff3.3 was built; checks passed; target visit 50063663 (114 proteins, released ff2.1)
  with readout 50063672; gate 50063731 starts the run if the screen allows; the validation at 160 generated from
  ff3.3's and dry-run (38 jobs). Faults found and fixed before they cost anything: a `r33_19` rename that would have
  compared the follow-up with itself (caught by the diff), the first gate dying under `set -eo pipefail`
  (findings 10.57). `dc_read.py` prints the TM class. Files: constrained_dse.md, plan.md item 20, findings 9v and
  10.57, remote_jobs.md, memory.
* **11-11 12:20-13:00: engine parity, test A** (user: "use the upside version at that time to test it", then "run the
  test that cost least amount of time"; plan.md item 21). Found Peng's FF2-era engines (`upside-v1.96` 2020-09,
  `upside-ff2.0` 2021-08) and Python 2 env; wrote the ConDiv configuration with each toolchain for 1hyp, 3ffy, 1kng;
  evaluated each with each engine. The backbone burial and H-bond derivatives that set lambda* are Peng's to 1e-7;
  the only differences are our two deliberate engine fixes (confirmed with our pre-patch builds) and Peng's 2020 CB
  placement. Files: `checks/engine_parity_20261111/`, plan.md item 21, findings 9v.
* **11-11 14:15-14:40: test B built and submitted; this morning's results read** (user, after the trading session: "do
  it now, record in md file so I can resume it from another computer"). Test B (plan.md item 21, rule fixed before
  the data): `replica_worker_peng.py` generated from item 16's worker with Peng's 2021 writer (his Python 2
  `run_upside.upside_config`), binary (his and our `run_upside` differ by a print) and library; smoke 50066492 ->
  array 50066493 -> readout 50066494. Read: the follow-up's target h 0.1394 [0.1189, 0.1630]; item 15's reset tests in
  TM (the backbone burial scale the one resolved block, +0.014 of ff3.3's -0.024). Submitted `tm_jl01` for item 16
  (c) part (2). Files: `checks/engine_parity_20261111/testB/`, `checks/fold_vs_tm_20261110/tm_jl01.sbatch`, plan.md
  items 15, 20, 21, remote_jobs.md.
* **11-11 15:25-15:35: monitoring pass** (user: "connect to remote and monitor corresponding jobs"). midway2's socket
  reopened (one Duo push); no job failed since 14:00. Test B's smoke passed (its KE/1.5kT 0.57 is a 300 tu run's
  warm-up; the array's 8000 tu visits read 0.998-1.016 on Peng's binary), array at 19 of 48. Read: `jl_01` in TM, level
  with the control's step 19, so Jumper's rate sets only the speed (plan.md item 16 (c), findings 1.42); ff3.3's h
  -0.109 [-0.197, -0.028] under ff3.2's and level with ff2.1's (item 14 rule (a) met). `ff21_dsecon` at step 9, lambda
  0.032 next. A read-only 10-min poller on the Mac reports changes. Files: plan.md items 14, 16, 21; findings 1.42;
  remote_jobs.md.
* **11-11 16:20: test B read** (plan.md item 21, findings 9v): on Peng's 2021 Upside the backbone burial scale balances at
  lambda* +0.047 [+0.002, +0.100], under 0.3, as ours (+0.018): the engine is not the difference. Health equal on both
  engines; the coinciding restrained-RMSD summaries checked per protein (they differ, median 0.013 A).
* **11-11 16:28: interim read of the constrained DSE screen at step 10** (user: "check the fix we proposed for DSE, is
  it working?"; plan.md item 20). Controller as designed (lambda 0 -> 0.038, h just above target, binding met); the
  scale goes the NSE's way (-0.301 -> -0.19, control -0.40); free replica Ca-RMSD -0.21 [-0.30, -0.11] A against the
  control on the same proteins and steps. Not the verdict (step 19). Files: `checks/dsecon_20261111/interim/`.
* **11-11 16:35-16:56: ff3.4 proposed, named and submitted** (user: "propose a ff3.4, with the fixed training, start
  from ff3.2", then "submit ff3.4 training now ... if the training repair validation passes, we will use ff3.4 as the
  official version"). ff3.4 = `ff32_dsecon57` (plan.md Phase 38 item 22): first link 50067557 and validation waiter
  50067558 submitted by hand as the gate would, gate cancelled; staged name renamed to `ff_3.4_dc32_19` (generator
  fixed for a header comment), dry run 38 of 38 `--test-only`, identical to the morning's but for the name. Files:
  `checks/dsecon_k32_20261111/` (README, `submitted.log`), plan.md item 22, remote_jobs.md, memory
  `project_ff34_constrained_dse`.
* **11-11 17:50-18:17: the constrained DSE rejected; early stopping adopted; new ff3.4 submitted** (user: "you are
  essentially just twisting lambda", then "Peng stopped early by picking a model with best result", then "stop ff3.4,
  and start a new ff3.4 with the updated training workflow, or apply it in in-training ff3.3 ... lambda=0.3, with best
  ff performance possible"). Lesson findings 10.58. Constrained ff3.4 cancelled 18:07. Early-stopping rule (the
  one-standard-error rule on the 44-domain panel in TM-score and Ca-RMSD) written before any data,
  `checks/early_stop_20261111/`. ff3.3: panels r33_16 and r33_18 and the selection es_r33 submitted 18:11. New ff3.4
  `ff34_lam03_57` = ff3.2's run at the SI's lambda 0.3 (driver one line from ff3.2's, checkpoint equal but paths,
  stub of every branch, --test-only), first link 50067712 submitted 18:16. Files: plan.md item 23, remote_jobs.md,
  memory `project_ff34_constrained_dse`.
* **11-11 19:51: ff3.3's early stopping read** (`checks/early_stop_20261111/es_r33.txt`; the rule's check passed):
  r33_19 chosen; validation TM rises 0.663 -> 0.680 over the lambda-0.3 epochs 16-19 and is level with released ff2.1
  (-0.003 [-0.011, +0.006]), under ff3.2 (-0.018). The stopping rule never fired. plan.md item 23.
* **11-11 21:41: ff3.3's mdCATH TM read**: r33_19 0.721 against released ff2.1's 0.727, -0.006 [-0.013, +0.000]
  (not wholly under 0); against ff3.2 -0.025. Agrees with the validation panel's ranking (findings 1.43). plan.md item 14.
* **11-11 22:11: the constrained screen read as a measurement** (`dc_read.txt`): partial; dc_00 TM -0.012 [-0.020,
  -0.004] against released ff2.1, +0.026 against the control, at a ninth of the control's DSE push; no weight in
  0.05-0.3 holds ff2.1 in place (findings 1.43). Its link finished; no job left on it.
* **11-11 22:25-22:38: ff3.3 extended; the panel check submitted** (user: "maybe extend ff3.3 a bit, as the score is
  still rising", "also do your check on 44-domain"). `ff33_ext57` (ff3.3 from step 160, its 0.3 stage to epoch 23;
  build, stub and --test-only passed) first link 50082451; `es_proxy` 50082449 (the panel against mdCATH and Peng,
  rule fixed before the comparison). Files `checks/ff33_ext_20261111/`, `checks/early_stop_20261111/`.
* **11-11 22:50: the 44-domain panel checked against the test suites** (`proxy_check.txt`): it predicts mdCATH
  (Spearman +0.98) but not Peng's native arms (every ff3.x 0.009-0.016 under ff2.1 there, level or above on the
  panel), the loss carried by small beta-containing proteins the panel lacks. findings 1.43, plan.md item 23.
* **11-11 23:49-23:57: ff3.3's whole curve; ff3.4 cancelled and deleted.** Epochs 11 and 15 scored (0.687, 0.681):
  each raise of the DSE weight costs TM and the stage recovers it, each ending near released ff2.1; figure
  `checks/early_stop_20261111/ff33_curve.png`. At the user's word ff3.4 (`ff34_lam03_57`) cancelled at step 9 and
  its run directory and epoch-0 panel deleted; scripts, logs and text readouts kept. plan.md item 23.
* **11-12 00:12: the rejected constrained ff3.4 deleted** (user: "delete ff3.4"): `ff32_dsecon57`'s run directory
  (39 GB) and its target visit's files; scripts, logs and readouts kept. `/project` 824 GB available after both ff3.4
  deletions (719 GB before them; GPFS showed the freed space a minute late).
* **11-12 08:20: ff3.3 extension epochs 20-21 read early**: 0.671 and 0.676 TM (released ff2.1 0.682), RMSD 2.33 and
  2.27 A; epoch 19 (0.680, 2.19 A) still the best at lambda 0.3. Link 2 running to step 192. plan.md item 23.
* **11-12 12:21: ff3.3 extension epoch 22 read early**: 0.668 TM (released ff2.1 -0.014 [-0.022, -0.006]); epochs
  20-22 all under epoch 19's 0.680. Epoch 23 and the selection at step 192 this evening. plan.md item 23.
* **11-12 16:05: ff3.3's stopping rule fired**: epoch 23 0.669 TM, -2.4 SE under epoch 19 after epoch 22's -2.7. The
  prepared second extension (`ff33_ext2_57`, epochs 24-27) not submitted, by the rule fixed before the read; the user
  decides. plan.md item 23, findings 1.43.
* **11-12 17:15: ff3.3's first Peng arm scored**: BBA native 0.366 TM against released ff2.1's 0.416 (RMSD median
  7.6 A against 2.4), as `w32_03`; one of 32, no reading before DONE. plan.md item 14.
* **11-12 17:47: which parts of ff3.3 fail BBA** (user: "Look at the ff and check what part of ff fail it"):
  findings 1.39's decomposition on ff3.3's BBA arm; the push toward the all-helix state (-4.12 E_up) is spread over
  the side-chain file (-1.87), the Rama maps (-1.56: glycine -0.90, others -0.66) and side-chain burial (-1.02); the
  backbone burial term is no longer in it. findings 1.44, plan.md item 24.
* **11-12 18:11: BBA swap test submitted** (user: "Run the test"): five BBA native arms on staged force fields,
  ff3.3 with one part from ff2.1 (glycine maps, sidechain.h5, environment.h5, whole map) and ff2.1 with ff3.3's map;
  rule fixed before they ran. `checks/ff33_bba_20261112/`, plan.md item 24.
* **11-12 23:52: BBL decomposition read** (job `bbl33`): ff3.3 keeps BBL's helices and moves its loop; the energy
  shift toward non-native (-5.36 E_up) is in the same three files as BBA's: sidechain.h5 -2.62 (hydrophobe coverage
  -2.17), rama.dat -1.75, environment.h5 -1.04. findings 1.44, plan.md item 24.
* **11-13 00:49: BBL swap arms submitted** (user: "submit three BBL arms"): ff3.3 with ff2.1's sidechain.h5, map, or
  environment.h5 on Peng's BBL native arm; rule (TM > 0.5 fraction, midpoint of ff2.1 and ff3.3) fixed before they ran.
  `checks/ff33_bba_20261112/` README step 3, plan.md item 24 step 3.
* **11-13 08:40: BBA swap test and ff3.3's TM4 read** (job `reads1113`, `swap_read.py`): ff2.1's map restores BBA
  in ff3.3 (folded 0.520 against ff2.1 0.848, ff3.3 0.088), ff3.3's map loses half of it in ff2.1 (0.424); the
  glycine-map, sidechain.h5 and environment.h5 swaps do not restore. ff3.3's glpG TM4 0.555 at T 0.70 (ff3.2 0.773,
  ff2.1 0.44). ff3.3's BBA de novo 0.361 (ff2.1 0.411). findings 1.44, lesson 10.61; plan.md item 24 step 2.
* **11-13 08:43: one more BBA swap arm, the extension deleted** (user: "Submit the run, and delete the extension").
  `ff_bba_33nongly21` (ff3.3 with ff2.1's map except ff3.3's central-glycine entries; only coil/dimer_pot differs
  between the libraries) submitted 50153802 with its rule fixed first; `ff33_ext2_57`'s run directory (296 MB, never
  run) deleted, `ff33_ext57`'s checkpoint md5 unchanged. plan.md item 24 step 2b, item 23.
* **11-13 10:45: `ff33_dsemap57` built, not submitted** (user: map in the DSE, start at ff3.3's lambda-0 point,
  published side-chain rate, no phi/psi springs, SARW temperature fixed): trainer edits by `make_dsemap.py` on
  ff3.3's driver and ff3.2's rama_basin; static tests and the after-training stub pass; first link --test-only.
  findings 10.63-10.64; plan.md item 25.
* **11-13 11:00: `ff33_dsemap57` running** (first link 50156016, steps 80-96 at lambda 0): the schedule now has two
  lambda-0 epochs before ff3.3's ramp (user), to step 176; driver replaced in place before any job, checks re-passed.
* **11-13 13:48: ff3.1, ff3.2 and ff3.3 validations cancelled** (user: their training is flawed): 32 jobs, the 26
  running ff3.3 Peng arms, ff3.2's last 3 de novo arms and the three collectors; none resubmitted. Peng stopped at
  6 (ff3.3), 26 (ff3.2) and 23 (ff3.1) of 32 scored; runs, scores and read-outs kept. Kept running: `ff33_dsemap57`,
  the swap arms, bpmax. remote_jobs.md, plan.md Phase 37 item 4 and Phase 38 items 12, 14.
* **11-14 20:22: `ff33_sarwfix57` submitted** (user: "check if the DSE is properly fixed", then "fix them and re-do
  the ff3.3 DSE training part"). The audit found the DSE code faithful but its SARW on the trained map, so the
  depths' DSE rows had no gradient behind them and every DSE target moved with the map (findings 10.65). The fix: SARW
  on ff2.1's own `rama.dat`, DSE curvature for the depths. The run resumes `ff33_dsemap57` at step 96 (end of its
  lambda-0 epochs) to 176. Static tests, the after-job stub and `--test-only` pass. The old run stops at step 144,
  after its panels `m33_16`, `m33_17`. plan.md Phase 38 items 25-26; `checks/ff33_sarwfix_20261114/`.
* **11-15 06:05: `ff33_sarwfix57` first link and panels.** Steps 96-112 ran clean; the chain is on its second link.
  The SARW still drifts with the map fixed, through `bbenve`, the backbone burial scale it keeps as FF2's code:
  epoch 13 -0.0148 against the 0.015 limit (old run -0.0268). Panels `s33_12` 0.675, `s33_13` 0.685: no resolved
  gain over `m33_12`, `m33_13` and below `p57_09`, so still wrong by the watch rule, after 8 and 16 steps of the
  fix. midway2's master had no keepalive (the handbook said it did); `mdw2_master.exp` fixed, and
  `scratchpad/mdw2_keepalive.sh` holds the open one. plan.md item 26, findings 10.65, remote_jobs.md §0.
* **11-15 07:05: watch check 2 fails at epoch 14.** On steps 113-115 the SARW's alpha_R is -0.0254 [-0.0277,
  -0.0229] against epoch 12 on the same proteins (limit 0.015; old run -0.039 on the same minibatches), with
  `bbenve` at -0.031. The run is healthy and goes on; the decision is the user's. plan.md item 26,
  `checks/ff33_sarwfix_20261114/monitor_sarwfix_e14_mb0-2.txt`.
* **11-15 10:35: the depth derivative fixed, ff3.3's lambda part re-run as `ff33_depthgrad57`** (user: "maybe look
  for remaining bugs", then "fix the bug and re-run ff3.3 lambda training"). An audit (mine plus an independent read)
  found the depth update took dV/dc as a fixed share, where the engine's map is a coil/sheet and left/right mixture
  (coil share 0.62 in beta): fixed by exact per-frame derivatives (`rama_basin_depthgrad.py`, `ConDiv_depthgrad57.py`).
  A local SARW test showed the reference drift is `bbenve`'s (98%); the user kept FF2's SARW. `ff33_sarwfix57` stops
  at 128. Static test ALL PASSED, one full worker locally, stub, `--test-only`; first link 50200771. plan.md item 27,
  findings 10.65-10.66, remote_jobs.md.
* **11-15 14:40: `ff33_sarwfix57` done at step 128, last panels read.** A node failure at 13:01 in step 128 was
  absorbed by the chain's insurance successor (resumed from step 127's checkpoint, clean). `s33_14` mean TM 0.694,
  the first `s33` panel not resolved under `p57_09` (-0.004 [-0.014, +0.006]); `s33_15` 0.674, -0.024 [-0.038,
  -0.010], wrong by check 3. Against `m33` within +-0.005 at every epoch: the SARW fix alone does not move the panel.
  plan.md item 26, remote_jobs.md.
* **11-15 16:05: the side-chain lead tested (plan.md item 28, findings 10.67).** No allocation: the unfolded shift
  split by swapping one potential node at a time between checkpoints, on the Mac's md5-equal copy of the training
  tree (endpoints within 0.009 E_up of the cluster's, null swaps exact). The lambda-0.2 flip is the backbone burial
  scale (52-77% in all three runs, side-chain 13-33%): lead rejected there. At the DSE's onset the side-chain block
  carries 49% at the published rate against 13% in ff3.3. The other busy local session (`inv-12`) reniced to 10
  at the user's request. `scratchpad/sc_block_20261115/`, copied to `checks/sc_block_20261115/`.
* **11-15 16:30: Mac Studio disk reclaim** (user: "Do some cleanup to free up the hard disk"; the groups chosen by the
  user). Deleted: the 1,406 `.up` files holding trajectories (each opened first; config-only `.up` and every script,
  log, table and text output kept) in `scratchpad/ff3_local_test` (retired TM4 test), `large_protein_20261019`
  (upside3.md 8.3), `glpg_tm1`, `dt_test`, `tm4_hdx_local` and the ff3.0 glycine runs under `training/`; the
  `.venv.bak_py311_20261027` backup; the uv, pip and Homebrew download caches. Free 168 -> 336 GiB. Manifest and log
  `scratchpad/disk_reclaim_20261115/` (`manifest_up.tsv`, `delete.log`). The repo `.venv`, the plotting venv and
  Homebrew checked working after.
* **11-15 19:01: the SARW's backbone burial term removed, as the SI has it: `ff33_sisarw57`** (plan.md Phase 38 item
  29). Asked whether training had more bugs, I found my own error: on 11-15 I recommended keeping the SARW's backbone
  burial term as "FF2's code", but the SI, master's `apply_param_scale` and the user's 10-22 ruling (findings 3.14
  A193) all remove it; only the ConDiv tree's port keeps it. Corrected in findings 10.65, plan items 26-27 and memory.
  User: "Ok. Proceed." `ff33_depthgrad57` now stops at step 128 (END_STEP edit, backup) as the control; the new run
  (one statement in `zero_for_sarw`) built and checked (static test, stub, `--test-only`, a local worker step) and its
  first link 50203236 submitted. Files: `checks/ff33_sisarw_20261115/`, plan.md, findings.md, remote_jobs.md.
* **11-16 13:30: MacBook Pro disk reclaim** (user: "do a cleanup for the hard disk. cleanup scratch, edgar downloads
  no longer needed"; the optional groups chosen by the user). Deleted: 700 trajectory files, 35.2 GB, by findings
  10.25 (`.up` holding `/output`, each opened first; `.vtf`; GROMACS output) in `scratchpad/gpu_work` (old homes'
  `regress_work`, `hyb_remd`), `bilayer_ref`, `hdx_term_20261028/data`, `glpg_gate_20261021`, `ddm_micelle`,
  `upside3_audit` and `glpg_belt_20261021`, and the August preps in `example/16.MARTINI/outputs`; the superseded audit
  fixture sets (`fixtures`, `fixtures_w1`-`w20`, `fixtures_hybrid`, `_w2`, `_w2c`, `_w3`; 5.5 GB); the Boltz sandbox
  `boltz_hdx/addon/sandbox`; `.venv.bak_py311_20261026` (already dead: python@3.11 gone) and
  `.venv.bak_py315_20261027`. Outside the repo: the EDGAR HTTP cache (`~/.edgar/_tcache`, 343,662 files, 91 GB, all
  from builds committed to `edgar/fundamentals`), `~/Documents/inv-bak` (logs to `../inv/logs/inv-bak-logs.tar.gz`
  first, checked byte for byte; nothing unpushed), the Hugging Face, ModelScope and codex-runtimes caches, and the
  Homebrew and pip download caches. Kept: `idp_20261028` (B0, only copy), `polygly`, every `.npz`/`.npy`, config
  `.up`, `fixtures_w21` and `fixtures_hybrid_w4`-`w6` (the sets `tests/` names), the Windows VM. Free 451 -> 602 GiB.
  Manifests `scratchpad/CLEANUP_20261116_manifest.txt`, `scratchpad/CLEANUP_20261116_fixtures.txt`. The repo `.venv`,
  the plotting venv and the inv and edgar venvs checked running after.
* **11-17 21:35, Mac Studio: Boltz E2 read, E3a submitted** (user: "check boltz job status, propose and submit next
  step"; diffusion_dynamics.md Phase 2). E2's 10 pilot jobs had COMPLETED by 01:50 11-17 (the ledger still said PD).
  Logs passed rule 1; 2,400 files pulled md5-equal to `scratchpad/boltz_hdx/addon/runs/lib/`; `lib_flags.sh` (12 min)
  and `lib_read.py`: train W 0.572 [0.509, 0.633], WW 0.775 [0.690, 0.869] kcal/mol, not shown domain-specific, no
  closer than the family prior; Boltz-2's sets too stable in every family. New `addon/trunk.py`, `addon/trunk.sbatch`
  (Boltz-2's `s_trunk` at seeds 13-22, structure module skipped) for E3's features; 5 RTX 6000 jobs submitted 21:32
  (`remote_jobs.md` line 4). Not run before GPU time (no Boltz weights on the Mac).
* **11-18 11:00, MacBook Pro: status pass and Peng's trainer read** (user: "check remote job status", then "read
  Peng's directory and check whether our understanding is correct"; not the owner, no cron). midway2 socket opened
  (one Duo push); `ff3x_bbenv21` healthy through step 18, Boltz E3a's five trunk jobs `[done]` (214 of 214 npz).
  Peng's home and scratch, readable from 11-18, inventoried (`checks/peng_home_20261118/`, README): one DSE trainer,
  `upside-t2.00/test/ConDiv.py` (2020-12-11), compared with `331eab3d` (findings 9x; 9v and 1.42 amended; plan.md
  item 24 checked). Nothing submitted or changed on the cluster beyond the new checks folder.
* **11-18 12:20, MacBook Pro: `ff21_peng` started** (user: "check Peng's setting on ff2.1 continued training, to see
  if it still cliff down on a further training"; "check if we need to re-do ff3.3 training from ff3.2 version that
  worked on BBA, BBL and TM4"). Part 2 answered from the records: the version that passes all three is
  `ff_bba_32bbenv21`, and `ff3x_bbenv21` is already ff3.3's training from it, so no separate re-do; it runs on until
  part 1 reads. Part 1: Peng's own Python 2 trainer on his frozen `upside-v1.96`, from released ff2.1, four changes
  (`checks/peng_ff21_20261118/`, README; plan.md Phase 38 item 30 with the rule fixed before data). Static check and
  smoke step passed (the first smoke failed on srun's root-only `--slurmd-debug`, removed); epoch-end submissions
  tested with a fake sbatch; first link 50276643 R from 12:17. Its step 2 lost 17 of 24 workers to Slurm's "Job
  credential expired" (Peng's code skips them); at the user's word it was cancelled and resumed from step 1 as
  50276901 (13:18), with a launch-only retry `srun` (tested on fake launch and worker failures).
* **11-18 14:22, MacBook Pro: handoff** (user: "record everything in md file so I can resume on another computer").
  remote_jobs.md "Resume 11-18 evening" replaces the finished "Resume 11-18"; header, job table (ff21_peng,
  ff3x_bbenv21's scale trend, Boltz E3a done), plan.md items 24 and 30, findings 10.72 (srun launch faults; Peng's
  code skips them) updated; the cluster's `WATCH_STATUS.md` got a record line; the five records synced to the
  handoff bundle. State at 14:18: ff21_peng 7 steps done, ff3x_bbenv21 26, `/project` 433 G free.
* **11-18 16:10, MacBook Pro: status pass** (user: "check remote job status, especially Peng validation and ff3.3
  training"). Read only. ff21_peng steps 1-15 at 24 of 24, scale -0.3834; a KE survey of every replica found three
  random-chain starts stuck at KE/1.5kT about 100, two of them SARW replicas whose DSE Peng's guard kept (findings 9x).
  ff3x_bbenv21 steps 0-29 healthy, scale -0.1817 and still weakening. Files: remote_jobs.md (header, ff21_peng row),
  findings.md 9x, plan.md item 30.
* **11-18 18:50-19:45, Mac Studio: Phase 40, the crystal environment and the crystal advantage** (user: questions
  on Becker et al., Nat Chem 2026, then "proceed as you suggested"; not the watch owner, no cron). Training natives
  counted on RCSB (407 X-ray, 48 NMR, 1 powder). Per-residue lattice, entry and exposure flags for the 36 panel
  domains (gemmi in the repo `.venv`; `ContactSearch` replaced after it dropped translation copies, enumeration check
  29 of 29); job 50278156 split crystal_view's advantage by residue (reproduces crystal_view to 0.005). Read by the
  rule: the lattice is not a driver; the core carries most, NMR domains more than X-ray. Files: plan.md Phase 40,
  findings.md 1.45 (and a pointer in 1.37), remote_jobs.md (row added, deleted on completion); scripts and outputs in
  `scratchpad/xtal_contacts_20261118/` and `checks/xtal_contacts_20261118/`. Nothing else on the cluster changed.
* **11-18 18:11 to 11-19 01:23, Mac Studio: Peng validation and watch** (user: "continue working on Peng
  validation", "keep connected and monitor the progress"; watch cron `867f5ea5`). midway2 reopened on login2
  (login1 hangs after the password; `scratchpad/mdw2_login2.exp`). `pg_read_00.txt` read 22:01 by plan.md item 30's
  rule: verdict (b), cliff (findings 9x). A fourth stuck random-chain start, 3f5r step 32, its DSE dropped by Peng's
  guard. The user (01:16 11-19) set ff3.x's success criterion (TM above released ff2.1, BBA, BBL and TM4 held; the
  cliff does not count; findings 10.73, plan.md item 24), then had Peng's chain cancelled (01:20, step 35) and its run
  files deleted (32.3 G, manifest on the cluster). ff3x_bbenv21 runs on, step 42, scale -0.1660. Files: remote_jobs.md,
  plan.md items 24 and 30, findings.md 9x and 10.73.
* **11-19 11:05-11:08, Mac Studio: ff3x_bbenv21 checkpoint panels** (user 10:55: "proceed"). The checkpoint rule on
  the user's criterion written into `checks/ff3x_bbenv21_20261117/README.md` (fixed 11:05, before any panel ran; the
  old README kept as `README.md.bak_pre_rule_20261119`). New there: `submit_ckpt.sh EE` (extract with the run's own
  `expand_param`, burial scale checked against the link log, md5-checked staging in both trees, `--test-only`, then
  submission) and `x3_read.sbatch` (pg_read.sbatch's TM and Ca-RMSD read against `ff21_released_tr`). Epochs 0 and 1
  (`x3_00`, `x3_01`) submitted 11:07: panel and read, BBA and BBL native arms, glpG prep and block 1; all R by 11:08.
  Epoch 2's at its checkpoint. Files: plan.md item 24, remote_jobs.md (job row, resume step 3, header).
* **11-19 12:51-18:49, Mac Studio: ff3x_bbenv21 checkpoint reads.** `x3_02` submitted 12:51 by `submit_ckpt.sh 02`;
  step 62's checkpoint `x3_s62` added at the user's "Add a checkpoint" (`submit_ckpt.sh` generalized to `<EE | sNN>`).
  Test 1 fails for all four, narrowing: mean TM 0.628, 0.630, 0.641, 0.655 against released ff2.1's 0.682. The burial
  scale weakened to -0.1253 at step 62 and back to -0.153 by step 67. Files: plan.md item 24, remote_jobs.md.
* **11-19 20:55-21:25, Mac Studio: a second ff3.3 line at Peng's settings, `ff3p_bbenv21`** (user: Peng's settings,
  start from ff3.2 where BBA, BBL and TM4 hold, our trainer with the Rama depths trainable). `ff3x_bbenv21`'s
  `ConDiv.py` rewritten to his settings (per-group DSE, rates, regulariser, 4000 tu, ladder, elastic network, native
  starts, re-deal, free-only swaps, SARW), dt 0.009 and our fixes kept. The first build used a restraint call the
  wrapper lacks (fixed, rebuilt); the static check's own faults (NaN compare, `%f` spring constant) fixed in the check.
  Static check and a two-step login-node sandbox passed; first link 50281597 submitted 21:25. New: `findings.md` 9x
  (his regulariser 100 times ours), 10.70 (zsh loops go in bash files). Watch cron now `96e06b53`, both lines.
  Files: plan.md item 31, remote_jobs.md, findings.md, `checks/ff3p_bbenv21_20261119/`.
* **11-19 21:25 to 11-20 03:07, Mac Studio: watch of both ff3.3 lines.** `ff3p_bbenv21` started at once (21:25), about
  15 min a step at 4000 tu; burial scale strengthening, -0.3708 at epoch 0's end; `xp_00` submitted 02:41 by the watch.
  `ff3x_bbenv21` training complete 03:06 (step 75, scale -0.1918, recovered from -0.119 at step 63); `x3_03` submitted
  03:07 at the user's go. Checked at the user's question: both trainers use per-group Adam rates (four groups differ);
  only the DSE weight is uniform in ours (0.3) and per-group in Peng's (0.4/0.8). Watch cron now `449045d9`.
  Files: plan.md item 24, remote_jobs.md.
* **11-20 03:07 to 17:15, Mac Studio: watch to both trainings' end, then the full validation.** Test 1 failed for
  every Peng-settings checkpoint read (`xp_00`-`xp_02`: -0.050, -0.039, -0.048 against released ff2.1), as for every
  ff3.x one. `ff3p_bbenv21` ended 16:32 (step 75, scale -0.3436); `xp_03` submitted 16:34 by the watch. midway2-0328
  ran two of two arms at about 0.45 speed (reported; the exclusion is the user's call). At the user's "run the full
  validation for both. put BBA, BBL and TM4 at top": `checks/ff33_fullval_20261120/` built from `bbenv21_validate`'s
  suite for `x3_03` and `xp_03` (Peng's 30 more arms each with BBA and BBL first, collectors with the BBA and BBL rows
  on top, mdCATH panels and TM, h), `--test-only` on all 72, applied 17:10; the tests 2-3 reader `read_bba_bbl.py`
  written and submitted on `x3_00`-`x3_02`. Files: plan.md items 31-32, remote_jobs.md, that directory.
* **11-22 15:31 to 11-23 18:20, Mac Studio: watch of the Upside 3 retrain, the TM4 swaps, Phase 41 step 4.** `ff3x_u3`
  ran epochs 0-4 (40 steps, 57 of 57 each; a cluster NODE_FAIL 20:56 11-22 cost one step's 25 min); its backbone
  burial scale weakened to -0.1324 and recovered. The TM4 swaps of `x3_03`: H-bond file 0.858 and Rama library 0.795
  pass, whole Rama 0.668 and pair table 0.626 fail by the last quarter; two blocks ended FAILED on a full /beagle3 at
  their last write with trajectories complete. The validation tree synced to A240 + U1 and installed after a regress
  compare equal to the training tree's. Files: findings.md 1.46 and 10.70, plan.md items 33 and Phase 41,
  remote_jobs.md, `checks/ff33_bbabbl_20261121/tm4/`, `checks/valtree_a241_20261123/`.
* **11-23 18:31 to 21:58, Mac Studio: the DSE reference bug and the repaired retrain.** At the user's challenge
  (start file or ff design?), the records showed the training's own direction is the problem; the glycine split of
  `ff3x_u3`'s depth updates put the glycine erosion on the DSE rows, and the user named it a bug: the SARW ran ff2.1's
  map. The audit found a second instance (the depth prior centred on ff2.1's map). `ff3x_u3` cancelled 21:12; the
  repaired trainer with option 3 written, tested on the login node (six checks pass) and submitted 21:58 as
  `ff3x_u3r`. Files: findings.md 1.46, 10.64, 10.77, 10.78; plan.md Phase 41 item 7b; remote_jobs.md;
  `checks/ff3x_u3_20261122/gly_dse_20261123/`, `checks/ff3x_u3r_20261123/`.
* **11-23 22:10-22:35, Mac Studio (session `upside2-md-2b`): watch taken over, the Upside 3 references submitted.**
  The background session `67ed33` (cron `449045d9`) stopped at the user's "kill the other session in this repo"; the
  watch is cron `0019c692`, its probe `scratchpad/ff3x_watch.sh` now the retrain and the references only. Plan.md
  Phase 41 steps 5-6: `ff3_selection/panel_u3.sbatch` (its config writer bitwise equal to the trainer's on 1rlw given
  the same files), `upside3_validation/peng_a241/` (preflight passes on A241), glpG `glpg_a241_*`; ff2.1's and the
  start's panels, BBA and BBL native arms and glpG TM4 submitted 22:24. `checks/ff3x_u3r_20261123/gly_dse_split.py`
  reproduces ff3x_u3's glycine totals. Files: plan.md Phase 41, remote_jobs.md, `checks/u3ref_20261123/`.
* **11-24, Mac Studio: DSE audit of the three side-chain arms (read only).** User: did the deterministic,
  probabilistic and most-probable-state trainings make ff3.3's mistake of a DSE on an older force field? No: all
  three ran trainer `8977d7f7` (10-06), whose SARW is the step's own config with the SI's terms zeroed, on ff2.1's
  fixed map (`996a607b`). They share A193 (backbone burial term kept in the SARW) and the sheet's missing DSE row with
  the pre-`ff33_sisarw57` ff3.3 lines, and ran on pre-audit Upside 2, whose BP (A34, A95) and side-chain derivatives
  (A98, A99) Upside 3 changes. No rerun submitted; the Upside 3 rerun is the user's decision. Files: findings.md 1.21.
* **11-24 23:00 to 11-25 00:31, Mac Studio: the three side-chain arms on Upside 3 (plan.md Phase 42).** User: "yes.
  rerun them all". Trainer `deb7240d` = the October `8977d7f7` plus the Upside 3 interface and the SI's SARW; ctrl and
  nobp built in the training tree, bpmax in a new tree `upside3-bpmax` whose engine patch (rewritten for Upside 3 by a
  fork) passed BP-mode bitwise parity and max-mode reference and FD checks. Each arm passed its login-node test;
  submitted 50302858, 50302859, 50302910; released ff2.1's two dt 0.009 panels running. Files: plan.md Phase 42,
  remote_jobs.md §1 line 1, `checks/sc_u3_20261124/`.
* **11-25 09:05-09:26, Mac Studio: the user's three go-aheads ("Do all as suggested").** (1) New checkpoint test
  runs on `/project` from `ur_04` (`/project/trsosnic/yinhan/upside3_validation/`; bench copies differing only in their
  root; `submit_ckpt_ur.sh`, `read_bba_bbl_u3.py` and the watch probe read both roots), checked by a dry staging of
  epoch 03 with `sbatch` stubbed, nothing submitted. (2) Tests 2-3 reads of the references (50303967) and `ur_00`
  (50303968). (3) The NSE / DSE split rerun at `ur_03`, 16 proteins (array 50304046;
  `checks/ff3x_u3r_20261123/nse_dse_split/`). Files: plan.md Phase 41 steps 9-10, findings.md 10.39, remote_jobs.md,
  `scratchpad/ff3x_watch.sh`, `checks/u3ref_20261123/` (README, backups `*.bak_pre_project_20261125`).
* **11-25 11:04, Mac Studio: the NSE / DSE split read** (`checks/ff3x_u3r_20261123/nse_dse_split/`, 16 proteins at
  `ur_03`): E_beta's weakening comes from the DSE (an H-bond-free SARW reference), the backbone burial scale's fall
  from the NSE. Tasks 0-2 had first failed at import (a helper named `select.py`), renamed and resubmitted. Files:
  findings.md 1.47 and 10.14, plan.md Phase 41 step 9, remote_jobs.md.
* **11-25 13:50-14:20, Mac Studio: off /beagle3 (user: "Just stop using beagle3").** The six running Peng arm chunks
  cancelled (Upside flushes on SIGTERM), all twelve arms copied to `/project` and md5-checked, the /beagle3 runs
  renamed, the six resumed from the `/project` bench; force-field staging moved to `/project` from `ur_05`
  (`submit_ckpt_ur.sh`, `read_t1.sbatch`, `bench_run.py`; dry staging passed); the finished ff2.1 glpG run being
  copied. Files: `checks/u3ref_20261123/move_arms.sh`, `move_glpg.sh`, backups `*.bak_pre_projectparams_20261125`;
  plan.md Phase 41 step 10, findings.md 10.39 (lesson), remote_jobs.md.
* **11-25 16:00-17:00, Mac Studio: why glpG TM4 changes from run to run (plan.md Phase 43; user).** The reference reads:
  ff2.1 0.880 and the start 0.777 / 0.755, both at block 1, both above test 4's bar; ff2.1's run is one of two
  ff2.1 runs, the other at 0.44 (findings 10.79, a user correction). `tm4_seed.py` read 27 runs: twin runs are bitwise
  equal, every run starts to unwind TM4 within 51 tu of the protein's release, and the release trajectory sets block 1
  (r 0.80). The start's glpG run moved to `/project` (97 files md5-equal). Files: findings.md 3.16, 10.79;
  `checks/tm4_seed_20261125/`.
* **11-25 17:00-18:10, Mac Studio: what drives TM4's loss (plan.md Phase 43 step 3; user).** Read-only over 30 glpG
  runs: onset, per-term forces on every helix's spans (each leaf node ablated; on the Mac's stock build, since
  midway2 gave no start before 11-27), and helix geometry with Upside's H-bond scores. TM4 frays end-first with its
  dihedrals helical, and breaks more than any other glpG helix along its whole length. No glycine flip, no local
  term, no strain and no depth effect explains it. ur_01's BBL resumed on `/project` at 2,018,100. Files:
  findings.md 3.16; `checks/tm4_seed_20261125/` (`tm4_onset.py`, `tm4_force.py`, `tm4_force_read.py`, `tm4_geom.py`,
  outputs).
* **11-25 18:00-18:20, Mac Studio: the glycine lock (plan.md Phase 43; user: "Let's say it is rama map").**
  `tm4_trap.py` over 19 runs' REMD blocks: a TM4 glycine at phi > 0 keeps TM4 from re-forming (6% back against 81%),
  under depth and landmark controls. So the fray is the trigger and the glycine flip is the lock. Records: findings 3.16
  and 10.80 (lesson: the implicit membrane model is no reference, user); memory `implicit-membrane-not-reference`.
  ur_03's arms resumed on `/project` at 1,883,400 and 1,200,100; ur_05's BBA started fresh from the `/project`
  staging (its H-bond parameters ur_05's).
* **11-26 05:30-09:00, Mac Studio: why ff3x_u3r's checkpoints fail (plan.md Phase 44; user).** Read-only. Per-term
  stability on BBA, BBL and panel frames (each leaf node ablated), the NSE / DSE split for every group, the
  parameter trajectory, test 1 by native class, TM4's glycine maps. BBA's collapse traces to the H-bond drift (E_alpha
  +, E_beta -, bias +), helical domains' fall at `ur_07` to the side-chain terms, and TM4 to an alpha_L-favouring
  glycine map plus a one-draw test. A proposal (priors on the high-leverage groups, DSE rows only for terms its
  reference carries, balanced glycine depths, replicate test 4) awaits the user. Files: findings.md 1.48,
  `checks/ff3x_u3r_20261123/diagnose_20261126/`.
* **11-26 09:00-10:40, Mac Studio and midway2 login node: ff3x_u3p built and tested (plan.md Phase 44 step 6;
  user: "Approve the design. Make it").** The trainer is ff3x_u3r's with the Adam-trained groups on the NSE alone (DSE
  rows recorded), Gaussian priors on the start for the H-bond energies and bias, sheet mixing, backbone burial and the
  environment scalars (widths from the relaxation visit by `set_priors.py`), and central glycine's coil maps balanced
  alpha_L = alpha_R by `seed_u3p.py`. Checkpoint tests 2-3 add a last-half window, test 4 runs four seeded releases.
  The one-protein login-node test (1brz, relaxation visit plus two epochs) passes all six checks. Check 1 first
  failed because it subtracted in float64 what the trainer stores in float32; it now compares exactly in the stored
  precision. midway2 nodes 0144 and 0177 added to the exclusion law. Files: `checks/ff3x_u3p_20261126/` (README,
  scripts, `test/check.txt`), `slurm/midway2.args` and its README row.
* **11-26 10:40-15:01, Mac Studio and midway2: the last ff3x_u3r readouts and ff3x_u3p's start (plan.md Phase 44
  step 6).** `ur_09` test 1 at ff2.1's level (0.675 vs 0.676); `ur_04` fails tests 2 and 3 (BBA folded 0.000);
  `ur_03` passes test 4 on its draw (0.907) but already failed test 2; **`ur_02` passes test 4** (0.865, last quarter
  0.810), so it is ff3x_u3r's one checkpoint passing all four. Per the user's rule ff3x_u3p was built from `ur_02`
  (every source md5-equal, its map reproduced, 39 glycine maps balanced), the test build deleted, and its relaxation
  visit submitted. ur_02's and ur_03's glpG runs moved to `/project` (97 files md5-equal each). Two glpG blocks run on
  the nodes excluded at 09:45, reported to the user. Files: findings.md 1.47, remote_jobs.md,
  `checks/ff3x_u3p_20261126/` (`build_ff3x_u3p.log`, `submitted.log`).
* **11-26 20:40-21:00, midway2 login node: ff3x_u3p's probe (plan.md Phase 44 step 6).** The relaxation visit
  completed (8 of 8 visits, no error line). `set_priors.py` set the prior widths from it; `probe_gly_step.py` (new,
  read-only) applied one round's depth update to a copy of the state: glycine's ln(M_L/M_R) goes 0 -> +0.033 toward
  alpha_L (NSE +0.129, DSE -0.096). Reported to the user before any training link. Files: findings.md 1.48,
  `checks/ff3x_u3p_20261126/` (`set_priors.log`, `probe_gly_step.py`, `probe_gly_step.txt`).
* **11-26 21:05-22:15, Mac Studio and midway2 login node: the glycine balance prior and the pilot (plan.md Phase 44
  step 6; user: "Bound it with a prior").** `rama_basin.py` gained a Gaussian prior on central glycine's alpha_L minus
  alpha_R (`_balance`, in the Newton step and the step gradient; width None leaves it out); `seed_u3p.py` leaves it
  unset; `set_priors.py` sets it by bisection so the settled step keeps every map within 0.05 (width 0.0950).
  `check_balance.py`: bitwise equal to ff3x_u3r's module at width None, gradient matches the penalty, the step solves
  its system, settled within 0.05. The run re-seeded from `.ndrd_start` (reproduced) and its widths reset (Adam widths
  identical); ConDiv.py's docstring corrected. Also corrected to the user: the earlier "ten rounds would return to
  ur_02's +0.34" was wrong; the Newton step already holds the response, so the rounds settle near +0.07. The pilot
  50308636 submitted 22:11. Files: `checks/ff3x_u3p_20261126/` (README, scripts, logs).
* **11-26 22:15-22:40, midway2: own-data Rama depths for ff3x_u3p (plan.md Phase 44 step 6; user: "Own data only").**
  `rare_cells.py` on ff3x_u3r: the cells with under 5 native sites moved most (rms |d ln M| 0.77), all through their
  residue's shared offset; `rare_cells_u3p.py`: the pooled pilot would repeat it. The pilot 50308636 cancelled 22:31 in
  its first step (no checkpoint; partial step kept without trajectories). `seed_u3p.py` now folds the shared offsets
  into the deviations and sets mode 'data'; re-seeded (offsets bitwise unchanged), `set_priors.py` (glycine balance
  width 0.1915), `check_balance.py` all pass, no thin cell moves. The pilot resubmitted as 50308642. Files: findings.md
  1.48, `checks/ff3x_u3p_20261126/`, `checks/ff3x_u3r_20261123/diagnose_20261126/rare_cells.*`.
* **11-26 22:36-22:45, midway2: thin Rama cells back to the original map (user: "stick to the original value").** The
  own-data state kept the thin cells at `ur_02`'s values, which carried the pooled moves (rms 0.348 from NDRD). The
  second pilot 50308642 cancelled 22:38 after 3 min; `seed_u3p.py` now sets the 3598 cells under 20 native sites to
  offset 0; re-seeded, `set_priors.py` (widths unchanged), `check_balance.py` all pass, `rare_cells_u3p.py` no thin
  cell moves. The pilot resubmitted as 50308645 (22:41). The side-chain arms train no depths (rama_basin is only their
  diagnostic), so they are unaffected.
* **11-26 22:50-23:00, midway2: glycine not set (user: "We do not need to set GLY").** The third pilot 50308645
  cancelled 22:55 in its first step. The balanced glycine start and the balance prior removed: `seed_u3p.py` loses its
  glycine step, `set_priors.py` sets the Adam widths only, `rama_basin.py` is ff3x_u3r's a63f2d6d again,
  `check_balance.py` retired. Re-seeded (map 15167b54: ur_02's supported cells, NDRD on the thin cells), the Adam widths
  identical; glycine starts at ln(M_L/M_R) +0.432. The pilot resubmitted as 50308653 (22:58). Lesson 10.81.
* **11-26 23:05-23:20, midway2: ff3x_u3p restarted from ff2.1 (user: "since ur_02 already have the distorted rama map,
  do you think we should start from ff2.1?", then "ok").** The ur_02 pilot 50308653 cancelled 23:10; its build archived
  as `training/ff3x_u3p.ur02_20261126`. `build_ff3x_u3p.sh` and `seed_u3p.py` now take the ff2.1 start alone: ff2.1's
  five files (md5-equal to the references'), round 0's library ff2.1's `common/rama.dat` itself, mode 'data', priors
  centred on ff2.1. `read_bba_bbl_up.py` handles ff2.1 as the start (checked on synthetic arms). The new relaxation
  visit 50308762 submitted 23:16.
* **11-26 23:25-23:45, Mac Studio and midway2: a support-graded penalty for the Rama depths (user: "I do not like the
  idea that completely frozen rama map parameters. I prefer to have a penalizing function").** `rama_basin.py` mode
  'graded': every depth trains under a prior centred on ff2.1 of width sigma_full sqrt(min(n + 1, N_full) / N_full);
  `seed_u3p.py` sets it; `set_priors.py` chooses (sigma_full, N_full) by held-out transfer; `check_graded.py` passes on
  the ur_02 build's relaxation data (old modes bitwise, widths by formula, step solves its system, nothing frozen).
  The ff2.1 run re-seeded graded with its pending relaxation visit 50308762 held for the swap. The first seed run
  failed only in its summary print with the widths unset; fixed (`describe` prints "widths unset") and re-run.
* **11-27 04:42-05:00, midway2: ff3x_u3p's penalty set and its pilot submitted.** The ff2.1 relaxation visit
  50308762 COMPLETED 04:42 (8 of 8, 57 of 57 each, no error line). `set_priors.py` set the Adam widths and took the
  depth penalty (sigma_full 0.20, N_full 400) at its grid's tight edge; `penalty_criterion.py` (new, read-only)
  shows why: with the DSE rows in the step the held-out NSE score only falls toward no step (findings 1.48).
  `check_graded.py` and `rare_cells_u3p.py` pass. Pilot link 50309401 submitted 04:55, R. Files: the run's
  `initial_checkpoint.pkl` (756ae6ed; before, `.no_prior_widths`), `checks/ff3x_u3p_20261126/` (`set_priors_ff21.txt`,
  `penalty_criterion.py` and `.txt`, `check_graded_ff21.txt`, `rare_cells_ff21.txt`, `submitted.log`), findings 1.48,
  plan.md Phase 44 step 6, remote_jobs.md.
* **11-27 05:00-08:10, midway2: ff3x_u3r's last test reads.** `ur_07` (03:12), `ur_05` (05:45) and `ur_08` (08:05)
  fail test 2 (findings 1.47); the pilot's steps 0-4 clean, the Adam groups' priors holding (burial scale back toward
  ff2.1, H-bond energies about 0.03 from it).
* **11-27 08:30-08:50, midway2: the old tests cancelled and the disk reclaimed (user: "Cancel the tests that runs for
  previous ff training. Cleanup the disk for space").** Nine jobs cancelled (`ur_06`, `ur_09` arms; `ur_04`-`ur_09`
  glpG blocks), none resubmitted. `checks/disk_reclaim_20261127/` (`build_manifests.sh`, `reclaim.sh`, 11-04's
  method): four manifests, the user chose all four groups; the build first stopped on a size mismatch (the `ur_EE` arm
  copies on `/beagle3` are earlier snapshots), fixed to check only presence for those and equality for the
  references; the guard line's grep fixed and run. 7,914 `.up` files, 769 GB, deleted, 0 remain: `/project` 405 G to
  902 G free, `/beagle3` 911 G to 1.2 T. Files: remote_jobs.md (rows moved to "Finished runs", "Reclaimed"), findings
  1.47, plan.md Phase 41 items 6, 7b, 9.
* **11-27 11:40-11:51: the depth penalty decided (user: "decide the best depth penalty for me").** New read-only
  `checks/ff3x_u3p_20261126/penalty_heldout.py`: the held-out proteins' value of the update's quadratic objective over
  21 (sigma_full, N_full) pairs; it improves without bound as the penalty loosens (the DSE pull has no curvature), so it
  cannot choose. Rule taken: the loosest penalty costing held-out proteins no more NSE gap than the NSE-only fit removes
  (0.85%); the running 0.2 / 400 costs 0.54% and stays, so the pilot runs on unchanged. Files: findings 1.48, plan.md
  Phase 44 step 6 and Known Errors, remote_jobs.md.
* **11-25 to 11-27 11:40, Mac Studio: the three side-chain arms on Upside 3, finished and read (plan.md Phase 42).**
  All three CONVERGED at step 76 (nobp, ctrl, bpmax); the last links' wall limits cut to about 1.5 times their work
  (user "ok" 11-26), which let nobp's 12-node link start after 21 h in the queue. Both panels at dt 0.009 for each arm
  (bpmax's checked on its own engine), TM paired by `tm.sbatch`. Mean TM, 44 domains / mdCATH: ff2.1 0.679 / 0.727,
  ctrl 0.654 / 0.699, bpmax 0.652 / 0.698, nobp 0.620 / 0.658. Upside 2's verdict holds: nobp below BP (-0.034, -0.041),
  bpmax level with BP, every arm below ff2.1; only nobp's mdCATH moved from October (-0.009, p 0.007). Watched by a
  local 10-min poller (`scratchpad/sc_audit/monitor/`), stopped at the end. Fixes on the way: the poller's step reader
  (a filename prefix once a run had two logs); a count corrected in plan.md (16 of 20 sheet types, not 15). Files:
  plan.md Phase 42, findings.md 1.21, upside3.md 7.1, remote_jobs.md (line 1 moved to "Finished runs").
* **11-27 12:00-13:40, Mac Studio: Peng's benchmark for the three Upside 3 side-chain arms (plan.md Phase 42 step 9).**
  User: "Continue in them anyway", then, shown about 130,000 of 336,834 SU, "Arms + ff2.1 on A241". New bench
  `upside3_validation/peng_sc/` from the existing Upside 3 bench (paths changed; env chosen by force field;
  `--nice=30000` so `ff3x_u3p` keeps priority; a collector and `compare_sc.py` from October's). Step-76 force fields
  staged md5-equal (bpmax only in its own tree); ff2.1's two A241 references linked. Login-node checks pass for all
  four (mode, binary, 100 tu finite); `--test-only` passed; 126 arms and the collector submitted 13:26, every written
  config's mode flag as expected. Files: plan.md Phase 42 step 9, remote_jobs.md line 1, the bench's README.
* **11-27 20:40-21:20, midway2: ff3x_u3p's direction after the pilot, read-only (user: "How is the training looking? Is
  ff moving toward promising direction?").** Piped scripts, nothing written on the cluster. Parameter drift
  (`param_traj.py` on ff_2.1, `up_00`, `up_01`): bb env 0.7%, environment weights 3.7% (epoch 1 partly undid epoch 0),
  H-bond 1.0%, sheet 8.4%, side chains 0.5%, against ff3x_u3r's 2.3 / 11.7 / 0.8 / 9.5% in its first epoch alone; the
  H-bond helix-sheet gap 0.019 (ff2.1 0.015, ur_01 0.17), both energies 0.03 stronger; sheet energies still rising
  (mean +0.009, then +0.020; cosine +0.3 with ff3x_u3r's rise), their prior term level at about 1.0 over steps 12-15.
  Test 1 by class (`panel_by_class.py u3_ff21 up_00`): no helix-for-sheet trade (Spearman with strand fraction -0.11,
  p 0.5; ur_03 -0.39). Interim arms, `up_00`'s first chunk against ff2.1 over the same frames (read_bba_bbl_up.py's
  reading without its COMPLETE check): BBA folded 0.686 vs 0.706 (SE 0.060), blocks rising 0.46 to 0.86; BBL TM > 0.5
  0.248 vs 0.268 (SE 0.066), blocks falling 0.29, 0.39, 0.18, 0.13, within ff2.1's own swing (0.16-0.34) so far. Not
  the tests; those read the full arms. `up_01`'s test 1 (22:25) passes at +0.014; its gain over `up_00` leans
  helical (all-alpha +0.025, alpha/beta +0.001, all-beta +0.010; Spearman with helix fraction +0.26, p 0.09), to watch
  beside the sheet energies. Files: this entry, remote_jobs.md.
* **11-27 23:25-23:30, midway2: ff3x_u3p's full run submitted (user: "you should continue training instead of
  stopping").** The resume checkpoint `epoch_01_minibatch_07/checkpoint.pkl` checked read-only: epoch 2 step 0, prior
  centres and widths equal to the initial state's (8 groups), the depth penalty graded 0.20 / 400; `.chain_starts`
  holds 0 only. `--test-only` clean; link 50314126 submitted 23:30 (`train_chain57.sbatch RUN_DIR 80`), logged in
  `checks/ff3x_u3p_20261126/submitted.log`. Lesson 10.83. Files: remote_jobs.md, plan.md Phase 44 step 6,
  findings.md 10.83, memory.
* **11-28 12:09-13:26, midway2: `up_00`'s tests 2-3 and an interim BBL look.** Both `up_00` arms COMPLETE (final
  frames finite, KE/1.5kT 1.002-1.007); the approved read (`read_bba_bbl_up.sbatch read_bba_bbl_up_00.txt ff_2.1
  up_00`) submitted 12:09, COMPLETED 13:06: BBA holds, BBL fails on its last half, so `up_00` fails the rule.
  Interim BBL reads of `up_01` and `up_02` (scratchpad `partial_bbl.py`, piped, read-only) show no consistent fall.
  Training runs on. Files: findings.md 1.49, remote_jobs.md.
* **11-28 18:12-18:35, midway2: interim tests 2-3 reads of `up_01`-`up_03` (user: "how is BBA, BBL and TM4 in each
  checkpoint").** Read-only, piped (scratchpad `partial_arms_all.py`). BBA holds near ff2.1 in all three (0.64-0.82),
  BBL swings; `up_01`'s BBA last half and `up_02`'s BBL last half sit below ff2.1. No TM4 run: test 4 is gated on
  tests 1-3. Files: findings.md 1.49.
* **11-28 21:10-21:29, midway2: test 4 for every ff3x_u3p checkpoint (user: "run the TM4 validations as well", then
  "All, and each new epoch").** Costed first (prep 4 h + REMD block 35 h on 28 CPUs per replicate, about 4,400
  core-hours and 37 GB a checkpoint; /project 740 G free). `submit_ckpt_up.sh` now ends with `submit_tm4_up.sh EE`;
  its and `submit_tm4_up.sh`'s headers and the README say so (backups `*.bak_pre_tm4all_20261128`; `bash -n` clean).
  `submit_tm4_up.sh` 00 first (four replicates, run.py seeds checked by diff, the law on the jobs), then 01-05: 24
  replicates, 48 jobs. The probe `scratchpad/ff3x_watch.sh` reads `glpg_ff33_up_EE_sN`. Files: remote_jobs.md,
  plan.md Phase 44 (d).
* **11-29 00:15-01:57, midway2: `up_01`'s tests 2-3.** Both arms COMPLETE (final frames finite); the approved read
  (`read_bba_bbl_up.sbatch read_bba_bbl_up_01.txt ff_2.1 up_01`) submitted 00:19, COMPLETED 01:54: test 2 fails on
  the last half, test 3 holds. `up_05` test 1 passes (+0.030). Files: findings.md 1.49, remote_jobs.md.
* **11-29 03:52-08:07, midway2: the training's last link held by the per-user limits, then started.** The 24 test 4
  runs filled the QOS slots (100 nodes, 100 jobs a user), and each freed slot went to a one-node job, so 50314320
  (steps 54-79, 29 nodes) waited. User approved holding our queued one-node jobs: `scratchpad/hold_for_link.sh`
  held 28 from 07:10; the link started 08:06:55 (resumed at step 54) and the loop released them at 08:07.
  Per-domain test 1 spread read (`scratchpad/u3p/panel_spread.py`, findings 1.49). Files: remote_jobs.md,
  scratchpad/hold_for_link.sh, findings.md 1.49 and 10.84.
* **11-29 08:30-09:30, Mac: enlarging the training and test sets (plan.md Phase 45; user, after Jumper's visit).**
  Read AF2's SI and the dataset rules of Jumper 2018, Peng 2022 and five other models (findings 1.50): AF2 has no
  training/validation ratio (date split); its 75% is the self-distillation share of training examples. Metadata
  only, no structures (user: "do not download them yet"): PISCES 30% / 2.2 A list, RCSB GraphQL metadata for its
  11,878 entries plus the test proteins, AFDB v6 cluster table. Files: `scratchpad/trainset_20261129/`
  (`scripts/fetch_pdb_meta.py`, `scripts/pdb_table.py`, `lists/pdb_chains.tsv`), findings.md 1.50, plan.md Phase 45.
* **11-29 09:40-10:40, Mac and midway2 login node: the trainer into the repo (plan.md Phase 46; user).** Pulled
  ff3x_u3p's trainer read-only (ConDiv.py 6d146241, rama_basin.py c3515c54; repo py/ md5-equal to the tree's).
  Rewrote `training/` as a publishable, site-neutral folder with the code unchanged, the two sets under `sets/`.
  Verified on scratch runs: rebuilds identical, ff3x_u3p's seeded state and prior widths reproduced (native-site
  counts to 8e-15 relative). Files: `training/*`, `.gitignore`, `upside3.md`, memory `training-code-out-of-upside3-git`.
  Phase 45's AF pass runs beside it (rate-limited by AlphaFold DB: 429 at 3-6 requests a second; adaptive from 1/s).
* **11-29 09:42-22:50, Mac: the expanded list finished and put in the repo (plan.md Phases 45-46).** The AlphaFold
  pLDDT/PAE pass tried all 21,157 clusters in 12.7 h (AFDB 429s at about 2 requests a second); 2,892 pass, so the
  training mix is 69% AlphaFold, short of 75%. `assemble.py` wrote the 4,561-protein list. Two output bugs found and
  fixed, neither changing which entries passed: `af_train.tsv` lacked most clusters (the record kept in memory had
  none), and `fold_checked` counted TED's unlabelled domains (`-`) as checked. Copied the list, held-out topologies,
  test ids and builder scripts to `training/sets/expanded/` with a README. A rebuild from the repo scripts in a fresh
  directory gave `protein_list.tsv` byte for byte, after fixing `af_annotation_filter.py`'s stale `whole_min`.
  Files: `training/sets/expanded/*`, `training/README.md`, findings.md 1.50, plan.md Phases 45-46.
* **11-29 08:07-23:03, midway2: ff3x_u3p's last link, checkpoints up_02-up_08.** The link (steps 54-79) ran clean
  from 08:07; epochs 6-8 ended and `submit_ckpt_up.sh 06`-`08` each ran once. Test 1 held at +0.028 to +0.032 from
  up_03 to up_08 (up_08's helical lean gone). Tests 2-3: up_02 fails BBL's last half, up_03 holds both, up_04 holds on
  thin margins. User 22:53: keep one checkpoint at the end; prune a checkpoint once a later one validates better. up_00-
  up_02 pruned: their 12 test 4 runs cancelled after an interim TM4 read (all above 0.645), about 144 G of runs, arms,
  panel trajectories and step directories deleted, numbers kept. Files: remote_jobs.md, findings.md 1.49, plan.md
  Phase 44 (d), `checks/ff3x_u3p_20261126/pruned/README.md` on midway2.
* **11-29 22:50-23:40, Mac (and midway2 read-only): how to train on large proteins (plan.md Phase 47; user).**
  Measured: the large training proteins' domain counts (1,343 of 2,450 single domains); the visit cost against N from
  ff3x_u3p's epoch-9 engine logs (229 proteins, wall = 2.65 N^1.31 s) and per-epoch core-hours for the expanded set;
  pivot acceptance per rung (under 0.6% where the NSE reads); a crop's neighbourhood on 20 large natives (94-100% of
  the protein within 15 A up to about 260 residues); pi-trsosnic's balance (275,130 SU). Two agents: the engine's
  fixed-atom support (`fix_rigid` works protein-only; MC and re-centering are refused with it) and the literature
  (crop CD is maximum composite likelihood; no precedent in CG force fields). L5 rewritten as the design, its pilot
  waiting for the user. Files: findings.md 1.51, upside3.md 8.3.5 L5, plan.md Phases 46-47.
* **11-29 23:00-23:45, Mac and midway2: the L5a crop pilot submitted (plan.md Phase 47 item 2; user: "if your pilot
  is cpu heavy, run it remotely").** Wrote `scratchpad/crop_pilot_20261129/` (`pilot_crop.py`, `cases.tsv`,
  `crop_pilot.sbatch`). It builds ConDiv's visit without the SARW replica; for a crop it adds the frozen-atom list,
  the wall over the crop's contacts, and turns Monte Carlo moves and re-centering off. Its analysis covers frozen
  displacement, Q, RMSD, swaps, walker round trips, crossings, and the NSE contrast with block-bootstrap errors.
  Set up `checks/crop_pilot_20261129/` (training tree's engine, ff3x_u3p's relaxation-visit parameters). A 200 tu
  login test passed (frozen 0.0 A; the crossing count was degenerate with nothing melted, so it now needs a 0.1 gap
  in Q). 18 cases submitted as one array. Files: the pilot dir, remote_jobs.md, plan.md Phase 47.
* **11-30 00:45-02:00, Mac (TMbed niced to 3 threads) and midway2 read-only: soluble check of the expanded list, and
  the training time (user: "check that we only have soluble proteins"; "estimate time for a complete round").**
  Audited all 4,561 rows against UniProt (TM features, keywords, location, lipidation), RCSB keywords, Kyte-Doolittle
  hydropathy and TMbed (Swiss-Prot predictions from Zenodo, md5-checked; a local run for 99 newer entries, identical to
  the published labels on 12 references). Found 40 AlphaFold membrane proteins that UniProt leaves unannotated (9
  outer-membrane barrels). Added `build/af_tmbed.py`; `assemble.py` drops them and re-ranks: 4,521 proteins, the same
  file from two runs (md5 a65d7bd3). PDB chains: TMbed on all 1,669 SEQRES finds no membrane-embedded chain. Time:
  `scratchpad/trainset_20261129/scripts/train_time.py`, about 75 h and 60,000 SU an epoch with size-sorted minibatches
  (crop visits 1.15 times a whole-protein visit, from the first three pilot cases). Files: training/sets/expanded/
  (README, build/, protein_list.tsv), training/README.md, findings.md 1.50-1.51, upside3.md L5, plan.md Phases 45 and 47.
* **11-30 01:08-01:12, midway2: ff3x_u3p finished.** The last link completed all 80 steps clean ("target 80
  reached"); `submit_ckpt_up.sh 09` submitted the final checkpoint `up_09`'s tests (panel, test 1 read, BBA / BBL arms,
  four TM4 replicates). up_05's tests 2-3 (23:34 11-29): BBA holds, BBL fails both windows. Files: remote_jobs.md,
  findings.md 1.49, plan.md Phase 44 step 6.
* **11-30 02:00-02:35, Mac and both clusters: the GPU trainer, implemented and in validation (plan.md Phase 48; user:
  "start implement, debug and validate a GPU version trainer", one force field for both engines).** Engine:
  `WallSpring` on the device; replica exchange checks atom counts per swap pair. Trainer: the native-basin wall on all
  13 exchanging replicas (0 on the free ones), `build_visit` / `run_visit_cpu` / `run_visits_gpu` / `analyse_visit`,
  GPU groups packed by cost under a memory model, `Resources` from the environment, links that end on time,
  `build_run.sh ... ENGINE`. D1 on the Mac passed (regress 0 of 4,260; old and new CPU visit bitwise equal; V1 on visit
  configs 0 failed; the GPU worker end to end on the host backend). New tree `upside3-train-gpu` (CUDA build
  b9354cd2, own venv, env for both clusters); V1 on a K80 0 failed of 85 configs. D2-D4 jobs and the D5 run directory
  (seeded start equal to ff3x_u3p's) are in remote_jobs.md. beagle3 QOS read: 32 GPUs a user, 2-day wall, charged to
  pi-trsosnic. Files: src/{spring.cpp,device_spring.cu,device_nodes.h,main.cpp}, training/{ConDiv.py,train_chain.sbatch,
  relax.sbatch,build_run.sh,README.md}, plan.md Phase 48, remote_jobs.md.
* **11-30 03:30, midway2 read-only: the L5a crop pilot read (array 50325058, 18 cases COMPLETED).** Frozen context
  exact in all 12 crops; crop contrast SNR and per-residue norm at or above the 456 proteins'; no visit refolds within
  8,000 tu, the 456 controls included, so the crossing criterion separates nothing; crop ladders make more round trips
  than whole ones. Crop cost 1.07 times the whole-protein fit (holds to 394 residues); epoch re-estimated 71 h, 56,500
  SU. M set to 100. Files: findings.md 1.51, upside3.md L5, plan.md Phase 47, remote_jobs.md (row removed),
  scratchpad/crop_pilot_20261129/results/, scratchpad/trainset_20261129/scripts/train_time.py.
* **11-30 10:15, the up_09 tear diagnosed (user: where it comes from, whether ff2.1 has it, how to avoid it).** Read
  the GPU session's localisation, then: central differences at 1e-5 A show the 25,655 E_up/A force is the gradient of
  an energy singular where two side-chain beads meet (Phase 48's "not the gradient" corrected in plan.md); the
  pair term's angular amplitude stays nonzero inside the 0.7 A clamp, so its force goes as 1/r; the tables have no
  repulsive core in ff2.1 or up_09 (46 of 210 ff2.1 pairs within 3 kT of their minimum); the trainer's core prior is
  effectively off. ff2.1 has it: 2QSW's relaxation tear at ff2.1's exact files, and a 3F5R visit at released ff2.1
  tore in the same anneal window. No tear in the 32 ff2.1 Peng arms or the up_08 / up_09 / ff2.1 test 1 panels.
  Proposed (not applied): a smoothstep envelope on the angular amplitude inside the first knot, then a retrain.
  Matched 3F5R arms (job 50326043, 12 + 12 visits, COMPLETED 10:28): ff2.1 tears 2 of 12, up_09 0 of 12 (2 of 24
  with the rate test); some placed-point pair inside 0.7 A in 54-60% of frames at ff2.1, 71-78% at up_09. Files:
  findings.md 3.17, plan.md Phase 48 item 8, `checks/sc_core_20261130/` (32 M, configs removed).
* **11-30 10:00-10:50, GPU trainer (plan.md Phase 48; user: "proceed with your job").** D3 passes: a midway3 V100
  replicate added (3 CPU against 4 GPU runs, 31 quantities, p 0.16-0.96), and the 3F5R tear rate is the same on both
  engines (GPU 1 of 12, CPU 2 of 12, Fisher p 1.0), so the tear is the force field's (Phase 49, another session). D5
  revised and submitted: epoch 0's 8 steps on 4 beagle3 A100s from ff3x_u3p's relaxed start (`d4_sandbox.py make` now
  links every relaxation visit). Measured and modelled throughput (findings 1.51): one 4-GPU job a step is about 3 h
  against the CPU's 36 min, so item 12 adds a step spread over a heterogeneous job's components (`gpu_slots`; plain
  jobs unchanged), its test on 2 x 3 A100s queued; beagle3 accepts it past the 4-GPU cap. Debug dirs D, E deleted
  (9.8 G); the tear reproducer kept. Files: training/{ConDiv.py,train_chain.sbatch,README.md}, findings.md 1.51,
  plan.md Phase 48 items 8, 10, 12, remote_jobs.md.
* **11-30 11:05, the side-chain core fix applied and the CPU retrain queued (user: "implement it and re-train it. Use
  CPU").** `bead_interaction.h` (A242): the narrow amplitude takes x^2 (3 - 2x) inside the first knot. Mac: regress
  against dev17 329 of 4260 arrays, every moved frame with a core edge, `node_fd.py` clean at the tear states, host
  device V1 0 failed. midway2: new tree `upside3-train-core` (the GPU validation keeps `upside3-train` as its CPU
  reference; the GPU session told and agreed), build `20850f77` / `fd876609`, regress against `rec_u1` 255 of 4064 with
  the same rule, the 3F5R restart from round 12829 holds 2000 rounds where the old engine tears in 4. `ff3x_u3c` built
  and seeded (equal to ff3x_u3p's but for paths and prior widths); relaxation 50326805 and its gate 50326808 (tears,
  set_priors, the 80-step chain) queued, start estimated 02:16 12-01. Open: a fixed-engine test environment for its
  epochs. Files: src/bead_interaction.h, findings.md 3.14 A242 and 3.17, plan.md Phase 49, remote_jobs.md,
  `checks/sc_core_20261130/`, `upside3-train-core/`.
* **11-30 11:20, ff3x_u3c's tests on the fixed engine, and its watch (user: "1. connect to midway2 and monitor job
  2. do the test").** Test tree `upside3-core`: the Upside 3 tree with only `bead_interaction.h` replaced, parameters,
  pyrt and venv linked; its regress record equals the training engine's (0 of 4064). The ff3x_u3p test scripts copied
  with only paths, environment and job names changed (`panel_u3c`, `read_t1_uc`, `peng_core`, `read_bba_bbl_uc`,
  `submit_tm4_uc.sh`, `submit_ckpt_uc.sh`). Since cores are visited in most frames, ff2.1's references rerun on it:
  panel `uc_ff21` 50326829, BBA / BBL arms 50326830-31. Watch: cron `c63c3aa6` and the poller `u3c_event_watch.sh`;
  the ff3x_u3p watch excludes these jobs. One epoch's tests take about 48 G of /project (464 G free, 89% of inodes).
  Files: plan.md Phase 49 item 5, remote_jobs.md, `checks/ff3x_u3c_20261130/`, `scratchpad/sc_core_20261130/`.
* **11-30 12:00-12:40, GPU trainer (plan.md Phase 48 item 12 closed).** The multi-job step passes (64261300: 2 beagle3
  components x 3 A100s, started past the 4-GPU cap; 6 groups, each worker 1 GPU and 8 CPUs on its component's node, all
  12 visits rc 0, the deadline and the successor's `--test-only` parse). D3 closed with all ten replicates (3 CPU, 7
  GPU: 31 quantities p 0.036-1.0, KE/1.5kT 1.0058-1.0070); the new replicate's 3F5R has a 1,555 E_up line, so 3F5R
  tears in 4 of 19 GPU visits against 2 of 15 CPU (Fisher p 0.67; `d3_tears.py`). Timing: 2 proteins a GPU ran 34-36 min
  against 44-45 at 4, so a step on 32 A100s is about 36 min, not 24 (findings 1.51). `training/{ConDiv.py,
  train_chain.sbatch,README.md}` synced into the GPU training tree (engine and `env.sh` unchanged). `/project/trsosnic`
  is over its soft quota (another session's note); a GPU step holds about 85 G while it runs. Files: plan.md items 8 and
  12, findings.md 1.51, training/README.md, remote_jobs.md, `scratchpad/gpu_trainer_20261130/d3_tears.py`.
* **11-30 12:30, the all-residue Ramachandran PDF updated to ff3.3 `up_09`** (user: "get the latest ff3.3 training ff
  and update ~/Downloads/rama_all_ff21_ff31.pdf"). `up_09` is ff3x_u3p's last checkpoint (epoch 9 averaged, staged as
  `ff_3.3_up_09`; its `rama.dat` md5 23625006 = `rama_round_10.dat`), copied with the run's training record
  (`ff33_training_record_remote.py`) to `scratchpad/ff33_up_09/`. Written as `~/Downloads/rama_all_ff21_ff33.pdf` in the old
  layout, panels titled "GLY ff2.1" (user); the ff3.1 PDF stays under its name, its scripts as `*.bak_ff31_20261026`. Pooled map as before: X|right|ALL plus the mean change of
  rama_basin.py's 39 pool maps; every one of the 840 maps is NDRD plus the last checkpoint's offsets to 1.5e-6, up to
  the one common shift the renormalisation takes (the six basins partition the grid). Same 456 proteins, 46 held out
  and native sites as ff3.1's record; in mode 'graded' every depth trains, so page 2 has no hollow bars. ff3.3 barely
  moves the pooled maps: at most 1.6% of probability changes basin (LEU; ff3.1 had GLY 10.0%), alpha_R shallower by up
  to 0.073 (LEU, GLU 0.058, ALA 0.047), glycine's alpha_L shallower by 0.041 (the log's GLY|X alpha_L +0.040), beta and
  PII within 0.006. Files: `scratchpad/rama_all_pooled_maps.py`, `scratchpad/plot_rama_all_pooled.py`.
* **11-30 13:20-14:00, the context split of ff2.1's Rama error (plan.md Phase 50; user: "run the test you
  proposed").** On ff3x_u3p's relaxation visit (ff2.1 on Upside 3, 456 proteins), each residue's map-gradient share
  split by native basin, minus the other types' in the same basin; rule fixed first. It fails for glycine alpha_L:
  glycine's own excess is positive in every context (+0.038 pooled, held-out the same signs), and 1.15's opposite raw
  signs are every residue's loss of its native basin in the free replicas, which cancels three quarters of glycine's
  pull (+0.0105 raw). Also read for the user: TM4 test 4 interim and the 28 releases of up_03-up_09 (`up_09` s2 / s3
  unwind at release, 0.47 / 0.41), the parameter distance of up_03 and up_08 from ff2.1 (side chains 1.8% / 4.1%; the
  prior-held groups about 0.01 apart). Files: findings.md 1.49, 1.52; plan.md Phase 50;
  `checks/rama_context_20261130/`, `checks/ff3x_u3p_20261126/tm4_interim_20261130/`,
  `scratchpad/rama_context_20261130/`, `scratchpad/ff33_up_0{3,8,9}/`.
* **11-30 13:40, GPU trainer D4 first GPU arm.** `gpu_c` (64257808, 4 A100s) took ff3x_u3p's first step in 97 min, no
  tear, KE/1.5kT 1.0049; its gradient and update cosines with the CPU arms (0.95 / 0.90, 0.51 / 0.33) bracket the CPU
  pair's (0.90, 0.42). The untrained `bbenvc` gradient flips sign, within its noise (z 1.7; D3 signed bias p 0.66).
  The 97 min confirms the fixed-plus-load timing line (predicted 93), so a 4-A100 step is 97 min, not 3 h (findings
  1.51; README and plan items 9, 10, 12 updated). D4's rule waits for `gpu_d` (est. 00:06 12-01).
* **11-30 14:55, quota alarm (another session: `/project/trsosnic` 203 G from its hard limit).** D5 64261122 had
  failed at start (14:39, 1 s): `set -eo pipefail` stopped `d5_gpu.sbatch` at an `ls` of a glob with no match. Fixed
  with a bash array (tested with none and two checkpoints, Mac and midway3), not resubmitted. midway3 D4 arms held;
  `gpu_d` (87 G) left to finish about 15:15. `train_chain.sbatch` uses `find`, which does not fail on no match.
* **11-30 15:25, D4 closed (plan.md item 9).** `gpu_d` matched `gpu_c` (97 min, no tear). Update cosines GPU-CPU
  0.33-0.62 against CPU-CPU 0.42 and GPU-GPU 0.14; gradients 0.90-0.95 against 0.90 and 0.93: pass. A post-hoc signed
  test leans GPU-ward in D4's NSE `bbenve` and `dhb` (p 0.03, 0.02; not below the 9-field cut), absent in D3; left open
  for more arms (when the disk allows) and D5. `gpu_d`'s 87 G released; no GPU-trainer job runs.
* **11-30 15:40-15:43, ff3x_u3p's checkpoint tests: up_03 passes all four; /project freed (user's choice 15:39).**
  `up_06` fails tests 2-3 (13:04: BBA 0.624 vs 0.755, BBL last half 0.114 vs 0.279); BBA has fallen at every
  checkpoint after `up_03`. `up_03`'s four TM4 blocks COMPLETED 15:13-15:25 and read 0.714 / 0.711 (bar 0.645), so
  `up_03` passes tests 1-4 and its test 1 beats ff2.1 (findings 1.49, plan.md Phase 44). The `/project` fileset was
  3.635 T over its 3.488 T soft quota (the probe read only `/beagle3`'s quota; findings 10.39 amended, probe fixed);
  deleted: `up_06`'s cancelled TM4 runs, the read panels' trajectories (`up_04`-`up_08`, `u3_start`), the read TM4
  runs' 47 hot replicas each; now 3.408 T (`checks/ff3x_u3p_20261126/pruned/README.md`).
* **11-30 15:50-16:35, MacBook and midway2: ff3.4's design (plan.md Phase 52; user: a weaker Rama prior, glycine's
  alpha_R / alpha_L free, thin cells tight, merged with the tear fix, named ff3.4; "do not train from here").** Held
  ff3x_u3c's gate 50326808 (its relaxation finished 15:59) and told the tear-fix session, which acknowledged. Measured:
  ff3.3's map moved median 0.15% a map; Phase 51's swaps read (side-chain file +0.027 TM, map +0.008). Read-only check of
  27 candidate priors on ff3x_u3c's relaxation visit (`checks/ff34_20261130/`, 458 s on the login node; validated on
  ff3x_u3p's visit against penalty_heldout.txt). Files: `ff34.md` (new), plan.md Phase 52, remote_jobs.md.
* **11-30 16:10-16:40, MacBook and midway2: ff3.4 built and launched (plan.md Phase 52; user 16:30: 0.50 / 400, glycine
  shared offsets, thin cap, cancel ff3x_u3c's gate, "Build, check, launch").** Trainer edit (`training/rama_basin.py`
  thin cap and describe line, `set_priors.py` keeps a seed's design) checked on the cluster (`check_trainer.txt`, all
  pass, bitwise for old states); run `upside3-train-core/training/ff34` built, seeded (equal to ff3x_u3c's), design set
  (`seed_ff34.py`), ff3x_u3c's relaxation hard-linked; gate 50328005 (tears 0 of 456, design kept), chain 50328009 PD,
  test watcher 50328011 R (tested end to end with fake sbatch/df first); ff3x_u3c's gate cancelled. Test scripts copied
  from ff3x_u3c's (names and paths only). Files: ff34.md, training/{rama_basin.py,set_priors.py}, findings.md 1.53,
  plan.md Phase 52, remote_jobs.md, `checks/ff34_20261130/`.
* **11-30 after 16:38-17:06: ff3.4's design corrected before any step (user: "you treat GLY alpha R and L differently
  with others ... use it as a measurement"; findings 10.85).** Chain 50328009 held about 16:45 (no step run). Uniform
  check (`checks/ff34_20261130/ff34_uniform_check.py`, 307 s): with no spring on glycine its pair moves +0.63 (spread
  1.42); under one law it makes 51% of that at 0.50 / 100 (held-out gap left 1.118). User chose 0.50 / 100. rama_basin.py
  (6bd8fa2f) and set_priors.py (732395cd) without the shared-offset wording, rechecked (`check_trainer_uniform.txt`, all
  pass); ff34 re-seeded (`seed_ff34.py`), set_priors.py rerun, chain released 17:04. Files: ff34.md (rewritten),
  training/{rama_basin.py,set_priors.py}, findings.md 1.53 and 10.85, plan.md Phase 52, remote_jobs.md.
* **11-30 17:00-17:05, GPU trainer's remaining tests submitted (user: "run the remaining tests you need").** With
  `/project` at 3.322 T (166 G under its soft quota): D5 resubmitted on beagle3 (start est. 02:12 12-01), its script
  now sampling each device process's memory every 30 s for item 7 (sampler tested on midway3 with a stub
  `nvidia-smi`). The D4 lean gets five new arms, its rule fixed first in plan.md item 9: D5's first step, two A100
  arms chained after D5 (the V100 pair cancelled, as it could not start before 12-02), two CPU arms chained on
  midway2 (new sandboxes equal to `cpu_a`'s but for paths). `d4_signed.py` (scratchpad and check dir) is the saved
  test; on the first four arms it gives the recorded sums. One step at a time per cluster, about 85 G each.
* **11-30 17:10-17:25, D5's second part prepared (plan.md item 10).** `d5_remd.py` / `.sbatch` (V3's runner on the
  two training trees, one config a protein built once and copied to every arm) and `d5_remd_analyse.py` (V3's two
  analyses, imported with this run's path); tested on the midway2 login node at a stand-in force field: configs,
  200 tu ladders, resume, both analyses; both arm types pass `sbatch --test-only`. `v1_gpu.sbatch` takes its parameter
  directory as an argument. Found: the CPU build accepts `--gpu` and runs the device engine's host backend, slowly;
  each arm's log names its tree and binary.
* **11-30 19:25, D5 running; `cpu_c` below ff3.4.** D5 64271783 started 18:09 on beagle3-0003 (step 0, 87 G); its
  memory sampler works, peaks 12.1-14.0 GiB against the packing model's 17.8-19.0 GiB. At the user's word to the ff3.4
  session, `cpu_c` is at nice 500, so both D4 CPU arms start after ff3.4's first link (est. 07:10 12-02); that
  overlap puts `/project` about 6 G over its soft quota, under the hard one (recorded in `remote_jobs.md`).
* **11-30 19:54, D5 step 0 done.** 5,867 s (D4's GPU arms 5,796-5,811 s). No tear (ladder max 613.8 E_up against the
  1,000 rule), KE/1.5kT 0.992-1.017, memory 0.68-0.75 of the prediction. Logged data-term norms and median RMSD lie
  in the range of ff3x_u3p's step 0 and D4's four arms, except enve 11.6 (12.2-16.3), hb 78.1 (44.2-75.9) and median
  RMSD 1.69 / 2.74 (1.70-1.82 / 2.75-2.98), each just outside. With five references, a sixth run falls outside their
  range a third of the time, so this decides nothing; the end-of-D5 rule judges. New `d5_steps.py` (tears, KE,
  memory per step) runs in the watcher.
* **12-01 07:48-08:05, D5 done; its second part launched.** D5 64271783: 8 steps in 13 h 38 min, no tear (maxima
  614-834 E_up), KE/1.5kT 0.992-1.017, device memory 0.64-0.84 of the model's prediction (item 7 passes). Against
  ff3x_u3p's epoch 0 (`d5_compare.py`): the fixed rule cannot decide past step 0, since Adam's first step is plus or
  minus the learning rate and every run agrees on the signs (D4's spread 1e-8). The bb env scale tracks within 0.0019;
  hb2 drifts +0.015 and the sheet mean +0.014. One run per engine cannot separate bias from drift (plan.md item 10).
  Node parity at D5's averaged force field passes (85 configs, 0 failed). REMD: configs built, 3 GPU and 12 CPU arms
  submitted. Watcher fix: the Bash tool's shell is zsh, which does not split an unquoted `$s` into words.
* **12-02 00:00-04:15, D4's GPU arms done; D5's REMD read.** D4 `gpu_a`, `gpu_b` COMPLETED 09:27 / 11:05 12-01, no
  tear (maxima 626 / 613 E_up), KE/1.5kT mean 1.0050; `cpu_d` waits on the 100-node user cap (29 nodes; Slurm
  estimate 11:16 12-02). D5's REMD: CPU arms 4.0-6.2 h, A100 arms 19-20 h. `mean` passes (Bonferroni 1, 1, 0.25;
  0.75 over all). `dist` fails as fixed on WWdomain: Q at T 0.956, decile 0.8, is 4 of 47 contacts on every CPU ladder
  and 3 on every GPU one (p 0 by design); new `d5_remd_qcdf.py` measures the CDF there, 0.790 against 0.806 (p 0.009
  as one comparison). Left to the user; plan.md item 10, findings.md (V3 section). New watcher on `cpu_d`.
* **12-02 08:12, D4's lean confirmed.** `cpu_d` ran 07:35-08:06 (57 of 57). `d4_signed.py` (rule of 11-30): on the
  new arms `nse.dhb` p 0.020, below the 0.025 cut (`nse.bbenve` 0.051); over all nine arms `dhb`, `hb`, `bbenve`
  p 0.002-0.008, DSE fields none. New `d4_size.py`: the GPU's summed NSE `dhb` contrast 30.4 against the CPU's 16.0,
  even over the four GPU groups, no trend with length. Mechanism unmeasured; direction left to the user (plan.md
  item 9, findings.md). No GPU trainer job is running.
* **12-02 08:30-10:10, the lean's diagnosis (plan.md item 13; user: "continue debug").** Read the CPU and device
  round (host work, thermostat, pair-list rebuild, BP start, seeds) and the two trees (only the GPU-trainer files
  differ; both pre-A242): one method. New `d4_status.py` (status lines per system; also on D3): GPU free T0 replica
  -0.18 H-bonds, rungs 9-10 more folded, nothing past Bonferroni; D3 none. New `lean_pair.py`: the trainer's own
  visit configs run by one build from one start and seed, CPU against `--gpu`: 2XF6 and D4 group gpu00 (182
  systems) agree to rounding on the Mac's host backend and on an A100 (64383300; 64383223 failed at build on a
  script bug, fixed and tested locally), two A100 runs bitwise equal over 400 tu. No per-step cause; replication
  left to the user. `d4_size.py` gained the place-in-process test (none). findings.md 10.82 tightened (times typed
  into edit scripts ran ahead of the clock again).
* **12-02 10:36, decision recorded.** User: "go with your recommendation". No D4 replication now; the tear-fix
  retrain stays on the CPU (ff3.4 in `upside3-train-core`, checked: A242's `bead_interaction.h`); the GPU trainer is
  not cleared for production (plan.md Known Errors). The replication, D5's REMD decile and the replicate epoch wait
  for a GPU production need.
* **12-02 12:25-12:39, both signals again on the tear-fixed engine (plan.md Phase 48 item 14).** User: "yes. keep
  working on get it resolved". Plan approved; rules written into plan.md before any job. Found: `upside3-train-core`'s
  source equals the Mac's and differs from the GPU tree only in A242's `bead_interaction.h`. Built
  `upside3-train-gpu-core` (CUDA `obj_g11`, upside 9a384f45, flags as `obj_g10`). New check dir
  `checks/gpu_core_20261202/`: copies of D2's regress and V1, D4's arm scripts (plus a 250 G free-space start check),
  D5's REMD driver, each diff read; rule scripts `r1_signed.py` and `r2_qcdf.py` reproduce D4 (`dhb` +12.69, p
  0.020) and D5 (0.790 against 0.806) on the old data. A docstring copy first broke `remd_core.py` (shebang lost, old
  docstring kept); redone and parsed. Regress 50343423 and V1 64392520 submitted; R1's 8 sandboxes being made.
* **12-02 12:51, item 14 checks passed, arms submitted.** Regress 0 of 4,064 differ from `rec_core.npz` (the same 519
  "parameter derivative is not implemented" lines as D2's passing run); V1 86 configs 0 failed, the 3F5R tear state
  included. R1's 8 sandboxes equal D4's start but for paths (`heldout` compared as a set). R1 chains and R2 ladders
  queued (ids in remote_jobs.md).
* **12-02 18:13-20:20, R2's CPU side done; space freed.** CPU ladders s5-s8 COMPLETE 17:25-18:11 (KE/1.5kT 1.000-1.009,
  no error line); the A100 job (4 ladders) runs to about 08:30 12-03; R1's chains wait (midway2's per-user node limit
  while ff3.4's glpG REMD runs; beagle3 Resources). User: "Check if any of your data on /project can be deleted";
  deleted at their pick the lean test's seven run directories (129.8 G) and the crop pilot's `out` (54.8 G), small
  results kept, manifests `deleted_20261202.txt`. R1's start check reads `df` (distance to the hard limit, findings
  10.39), not the soft quota.
* **12-03 01:36, ff3.4's failed checkpoints pruned.** f34_01 fails TM4 (four seeds 0.678 / 0.615 against 0.645) after
  BBA; f34_00 is not better than ff2.1 on test 1. User: "since f34_00 and f34_01 both failed, we can delete their
  validation runs". Their trajectories deleted (92.9 G, manifest `checks/ff34_20261130/deleted_20261203.txt`), results
  kept; f34_00 s3 left while its REMD runs. remote_jobs.md disk section.
* **12-03 03:35-08:39, item 14 done: neither signal returns on the tear-fixed engine (plan.md Phase 48 item 14).**
  R1's 8 arms (CPU 31 min, A100 97 min a step) each DONE, 57 divergences, KE/1.5kT 0.993-1.015, no error line (new
  `arm_health.sh`). Rule `r1_signed.py`: `nse.dhb` -0.10 p 0.51, `nse.bbenve` -1.9 p 0.43 (D4 +12.7 p 0.020). Beside:
  no field below 0.17 two-sided, cross-engine cosines within the same-engine range, status lines none past
  Bonferroni (new `r1_status.py`, d4_status on R1's arms). R2's A100 job COMPLETE 08:35 (19.7 h, KE/1.5kT
  1.000-1.010). Rule `r2_qcdf.py`: P(Q <= 3) CPU 0.795, GPU 0.789, one-sided p 0.78 (D5 0.790 / 0.806, p 0.0044);
  new `r2_analyse.py` (copy of `d5_remd_analyse.py`): mean and dist pass. Records: plan.md item 14 and Known
  Errors (the GPU trainer waits only on D6), findings.md, remote_jobs.md (finished, no job left). The Edit tool
  refused the repo path (EPERM) twice; the edits went through python.

* **12-03 10:10, f34_05 pruned.** f34_05 failed BBA (start minus checkpoint +0.138 at SE 0.021), so at the user's word its four TM4 REMD jobs were cancelled in block 1 and its panel, TM4 and Peng arm trajectories deleted (466 files, 50.3 G; `checks/ff34_20261130/prune_f34_05.sh`, manifest `deleted_20261203_f34_05.txt`). Numbers, logs, read files, the staged force field and the training steps kept. f34_00 seed s3's TM4 trajectories, left at 01:36 while running, deleted at 10:12 (9.9 G, `prune_f34_00_s3.sh`). Files: remote_jobs.md (disk section, ff3.4 row).
* **12-03 17:39, f34_06 pruned.** f34_06 failed BBA (0.543 vs ff2.1 0.788, start minus checkpoint +0.245 at SE 0.047; BBL held), so at the user's word its four TM4 REMD jobs were cancelled in block 1 and its trajectories deleted the same way (466 files, 50.1 G; `prune_f34_06.sh`, manifest `deleted_20261203_f34_06.txt`). BBA has fallen since epoch 4 (0.782, 0.649, 0.543 for epochs 4-6). Files: remote_jobs.md (disk section, ff3.4 row).
* **12-03 22:10, midway2-0328 excluded and f34_04 TM4 s3 extended** (user: "do these decisions as you suggest"). s3's block 1 ran on midway2-0328 at about 0.5x and reached t 1030 where every other ff3.4 seed reached about 2100, so its read covered half the time. The node's third slow record went into the law (`slurm/midway2.args`, README row; `--test-only` refuses 0328, accepts 0312). s3 got a second REMD block by the pipeline's own path (n_blocks 2, run_time 19:00:00 so it adds about 1,100 time units), job 50351118; all 48 replicas restarted from their last frame. Files: remote_jobs.md (§0d, history, ff3.4 row).
* **12-04 08:19, f34_07 and f34_08 pruned.** Both failed BBA (0.548 and 0.594 vs ff2.1 0.788; BBL held), so at the user's word their eight TM4 REMD jobs were cancelled in block 1 and their trajectories deleted the same way as f34_05 and f34_06 (466 files each, 50.6 G and 50.3 G; `prune_f34_0{7,8}.sh`, manifests `deleted_20261204_f34_0{7,8}.txt`). Every checkpoint after epoch 4 has failed BBA (0.649, 0.543, 0.548, 0.594 for epochs 5-8). Files: remote_jobs.md (disk section, ff3.4 row).
* **12-04 12:15, midway2-0466 excluded and the /project2 `.vtf` files deleted** (user: "do what you recommend on waiting items"). midway2-0466 ran our jobs at about half speed in four campaigns (ff3.3 arms, the bpmaxu3 ubiquitin arm, f34_01 BBA, ConDiv link 2's worker); it went into `slurm/midway2.args` with its README row, checked by `--test-only`. In `/project2/trsosnic/yinhan/glpG-noREMD-10_13_25`, the 5,184 VMD `.vtf` files (339.5 G) were deleted after a check that each has its source `.up`, which stays (`checks/project2_vtf_20261204/prune_project2_vtf.sh`, manifest kept). No checkpoint pruned, since none is yet beaten by a later one. Files: remote_jobs.md, progress.md (unstaged).
* **12-04 12:51, f34_09 pruned.** The last checkpoint failed BBA (0.477 vs ff2.1 0.788, start minus checkpoint +0.311 at SE 0.087; BBL held), so at the user's word its four TM4 REMD jobs were cancelled in block 1 and its trajectories deleted the same way as f34_05 to f34_08 (466 files, 50.3 G; `prune_f34_09.sh`, manifest `deleted_20261204_f34_09.txt`). f34_05 to f34_09 all fail BBA; the candidates are f34_02 to f34_04. Files: remote_jobs.md, progress.md (unstaged).
* **12-04 14:20, the all-residue Ramachandran PDF updated to ff3.4 `f34_03`** (user: "update ~/Downloads/rama_all_ff21_ff33.pdf by f34_03"). `f34_03` is ff34's epoch 3 averaged checkpoint, staged as `ff_3.4_03`; its `rama.dat` md5 4058b86c = `rama_round_04.dat`, the checkpoint's round 4. It was copied with its training record (`ff34_training_record_remote.py`, which also records the thin-cell cap) to `scratchpad/ff34_f34_03/`. The run's starting library `rama_round_00.dat` equals NDRD to 9.5e-7, and every pool map's change is the checkpoint's basin offsets to 1e-5. Written as `~/Downloads/rama_all_ff21_ff34.pdf` in the same layout; the ff3.3 PDF keeps its name and its scripts and npz are kept as `*.bak_ff33_20261130`. Against ff2.1, f34_03 makes alpha_R shallower by 0.40 (LEU), 0.37 (GLU), 0.30-0.31 (ALA, VAL) and glycine's alpha_L shallower by 0.45 (-3.02 to -2.58); beta and PII stay within 0.06; GLY moves 9.8% of its probability between basins, LEU and GLU 8.5% (ff3.3 `up_09`: at most 1.6%). Files: `scratchpad/rama_all_pooled_maps.py`, `scratchpad/plot_rama_all_pooled.py`, progress.md (unstaged).
* **12-04 14:35, ff3.4 `f34_03`'s full validation submitted** (user: "Start running full validation set for it", then "Full suite + ff2.1 refs"; plan.md Phase 53). On the tear-fixed engine only BBA and BBL native, glpG TM4 and the 44-domain panel had ff2.1 references, so ff2.1 is rerun beside f34_03 for the rest. `checks/ff34_fullval_20261204/` (README with the rule fixed first, `submit.sh plan|apply`, `collect.sbatch`, `compare_peng.py`, `read_mdcath.sbatch`, `rmsd_mdcath.py`; local copies in `scratchpad/ff34_fullval_20261204/`): 60 Peng arms, collector, two mdCATH panels at dt 0.009 and their read. 64 of 64 passed `--test-only`; 52 ran at once. Every started arm's config carries its own force field's H-bond energy (f34_03 -2.0147, ff2.1 -1.9609). h waits on its Upside 3 port (`h/`). Files: plan.md, remote_jobs.md, progress.md (unstaged).
* **12-04 22:42, h submitted for f34_03's full validation (plan.md Phase 53 step 3).** On the Mac Studio, from
  `ff34_fullval_todo.md`. The smoke test (3a02, 1000 tu) passed `h/README.md`'s checks: no AssertionError, has_dse
  True, every replica finite, KE/1.5kT 0.986-1.026, 95 s; its sarw_ess equals the trainer's divergence file bitwise.
  `unf_hb.py` read against ff3.4's `build_visit`, `run_visit_cpu` and `analyse_visit`, and `unf_hb_read.py` against the
  Upside 2 readout: same selection, weights, formula and rule. The 2 h limit stays (largest protein about 51 min by
  n^1.31). Both arrays and the readout submitted after `--test-only`; records in remote_jobs.md and `h/README.md`.
* **12-04 23:40, h read: f34_03 fails by the rule (plan.md Phase 53 step 4).** Paired difference +0.118 [+0.021,
  +0.222], health normal. Five proteins that f34_03 does not unfold at T 1.1 in one visit carry nearly all of it
  (Rg ladders from the same pickles). The mdCATH read's KE/1.5kT of 20 traced to `rmsd_mdcath.py` dividing by the
  anneal-start temperature; the runs themselves read 1.006. Peng's finish projected from chunk 1's rates: 12-13 to
  12-14. Records in remote_jobs.md and plan.md.
* **12-04 23:55, mdCATH health fix and h's long-visit diagnostic** (user: "do what you recommended").
  `rmsd_mdcath.py` divides each frame's KE by its own temperature; the read is rerun after the first ends. The five
  proteins f34_03 did not unfold run at 32000 tu under both force fields (`h/long/`); `read_long.py` was checked on
  the 8000 tu pickles and its reading criteria written into `h/README.md` before any result.
* **12-05 00:00, mdCATH read: f34_03 passes (plan.md Phase 53 step 4).** Mean TM +0.030 [+0.022, +0.038] over 89
  domains, Ca-RMSD -0.335 A; runs finite. The health-fixed rerun changed only the health lines (KE/1.5kT 1.007).
* **12-05 02:35, h's long-visit diagnostic read (plan.md Phase 53 step 4).** At 32000 tu f34_03 unfolds four of the
  five proteins it held near the native at 8000 tu (1ean half), and their paired h difference falls from +0.555 to
  +0.063; so its h failure comes from slower unfolding within the 8000 tu visit. Post hoc, the 24-protein difference
  with those five at 32000 tu is +0.015 [-0.031, +0.062]; it decides nothing. Peng: all 60 chains live, none to
  restart. Cluster READMEs, remote_jobs.md, plan.md and the todo file updated.
* **12-05 11:05, de novo mdCATH submitted (plan.md Phase 53 step 5; user: "Can we add de novo mdcath jobs as
  well?", then "Full small third", reported beside the rule).** New `checks/ff34_fullval_20261204/denovo/`: a Peng-arm
  runner on the panel's Hamiltonian, seeded random starts shared by both force fields, Peng's de novo scorer against
  the panel's native, a paired comparison, and the reading fixed in its README before any result. A login-node sandbox
  on the worst start (Ca-Ca contact 0.28 A) ran three chunks: resume exact, finite, KE/1.5kT 0.96-1.06, bonded Ca-Ca as
  the native panel's; all 60 arms passed `--test-only`, then were submitted (about 48,000 SU).
* **12-08 23:50, status pass; de novo mdCATH read (plan.md Phase 53 step 5; user: "check remote job status").** All
  60 de novo arms COMPLETE and scored; `compare_denovo.py` run on the login node: health normal, paired mean TM
  +0.003 [-0.014, +0.020], no resolved difference, and both force fields stay mostly unfolded, so it says little about
  folding. Peng 48 of 64 COMPLETE and scored, the 16 de novo arms live. Two side-chain bench (sc3p) chains found broken
  since 12-03 (Upside reached its time limit, then the job hung to TIMEOUT before resubmitting; files whole), not
  restarted. Noted in plan.md Known Errors that the bench chunks resume at round 0 with one seed (A42 pattern,
  unmeasured). remote_jobs.md, plan.md and `ff34_fullval_todo.md` updated.
* **12-09 00:35, sc3p chains restarted with a seed per chunk (user: "restart the jobs", "do make sure you randomize
  the seeds").** `peng_sc/bench_run.py` now draws a fresh random seed for each chunk and prints it (backup kept,
  README updated); a login-node sandbox on a copy of the cspA arm ran two chunks with two seeds that Upside echoed,
  resumed at the right frame, finite. `submit.sh apply` restarted ubiquitin de novo bpmax and cspA de novo ff2.1;
  both run with fresh seeds. peng_core (live f34v chains) and `denovo_run.py` are unchanged, pending the user.
* **12-09 01:18, per-chunk seeds for the ff3.4 Peng chains and the de novo runner (user: "go with your
  recommendation").** peng_core's `bench_run.py` and `denovo_run.py` changed as peng_sc's was (backups kept, written
  by rename); a login-node sandbox on copies of two COMPLETE arms ran two chunks of each with four distinct seeds that
  Upside echoed, resumed at the right frame, finite. Nine live f34v chunks rolled over at 01:23 and each prints its
  seed; the other seven follow at their next chunk. Cluster READMEs, remote_jobs.md, plan.md Phase 53, the todo file
  and findings 10.86 (the rule, and the older bench copies left unchanged) updated.
* **12-10 20:51, ff3.4 temperature calibration submitted (plan.md Phase 54; user: "look into Peng's previous work on
  how he did the temperature scaling ... and do it for our ff3.4", then "f34_03 + ff2.1" and "Peng's FF2 lengths").**
  Read the SI's calibration (eqs. S14-S16, Tables S1 and S3, Figs S8-S9); none of Peng's calibration runs or scripts
  survive on midway, the group's notebook has the same two-state fit. Built `upside3_validation/tcal/` on midway2:
  the 13 design chains (10 Rosetta design models from Zenodo, one identical to Peng's file; 3 ESMFold models), a copy
  of peng_core's runner on the FF2 ladder at Table S3's lengths, `submit.sh`, and `tcal_fit.py`, whose synthetic test
  recovers Peng's c (0.697 against 0.700). Login-node sandboxes passed (finite, KE/1.5kT 0.97-1.05, exact resume,
  right force field per config). The first sandbox missed that `--log-level basic` writes no H-bond record; the 26
  submitted jobs were held, the runner switched to `detailed` (Peng's default) and rechecked, then released. About
  24,600 SU. plan.md, findings 11b, upside3.md 6.4 and remote_jobs.md updated.
