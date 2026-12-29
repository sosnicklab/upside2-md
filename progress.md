# Progress log

High-level execution diary. Job ids, states and log paths live in `remote_jobs.md`, results in `findings.md`,
direction in `plan.md`. Condensed 2026-12-13: weeks before 12-07 are summarised; the full log to that date is in
`backup/md_2026-12-13/progress.md`. Renamed and condensed again 2026-12-19 (next section).

## Retired trainings (renamed 2026-12-19)

ff3.0 (tag `f34_03`, cluster `parameters/ff_3.4_03`; called ff3.4 before 2026-12-19) is the released force field, from
the Phase 52 training (`ff30.md`); its run, tags and paths keep their spelling (`ff34`, `f34_*`, `checks/ff34_*`). The
trainings before it were renamed, and their entries below condensed:

| name | called before 2026-12-19 | what it was |
|---|---|---|
| pre30 | ff3.0 (ff30_gdepth_dt009; `parameters/ff_3.0` before 12-19) | ff2.1 with glycine's Ramachandran map repaired (Sept-Oct 2026) |
| pre31 | ff3.1, ff3.1.1, ff3.2.1 (`ff_3.1_depth_data`, the merge of 10-26, the fixed-target `ff31_nativefix` of 10-31) | trained basin depths of every map (Phases 14, 29, 30, 32, 33, 37) |
| pre32 | ff3.2 (`ff32_basin`, `ff32_pcd57`) | every term trained (Phases 17, 21, 33, 38) |
| pre32 continuations | the 11-11 ff3.4 (`ff32_dsecon57`, `ff34_lam03_57`) | the constrained DSE and a lambda-0.3 run, cancelled 11-11 |
| pre33 | ff3.3 (`ff33_ramp57`, checkpoint `r33_19`; later `ff3x_u3p`, checkpoints `up_*`) | the DSE-ramp continuation of pre32, later the tight-prior Upside 3 run |
| pre3x | ff3x as a family | Upside 3 trainings before ff3.0: `ff3x_u3`, `ff3x_u3r` and `ff3x_u3p` on the engine before the singularity fix, and `ff3x_u3c`, prepared on the fixed engine and cancelled at its gate (11-30), whose inputs and relaxation visit ff3.0 reused |

Full detail before this cleanup is in git history (last commit before 2026-12-19).

---

## Summary to 2026-10-23

* **Trainer (09-18 to 09-24).** The ConDiv port then in use trained FF1's form; replaced by Kleinmann's port of
  Peng's FF2 trainer, restored to the SI (findings 9t-9v). AWH on 40 glycine dipeptides: ff14SB agrees with
  ff99SB-ILDN to 0.045 nats (9r). 10-02: `training/` cut to five site-neutral files; the rotamer-BP figure for Tobin
  finished (`/beagle3/.../bp_validation/static/`).
* **pre30, glycine map rounds 2-4 (09-27 to 10-12; plan.md Phase 11).** A first pre30 released and withdrawn 09-30;
  round 3 (`ff30_glyhb`) stopped 10-04 (findings 1.14-1.17). Round 4 restarted at dt 0.009 on 10-06 (user; dt 0.015
  destroyed free replicas, 1.21-1.22). `ff30_gdepth_dt009` released 10-09 as pre30 (then `parameters/ff_3.0/`, 1.26);
  the other arms were stopped by the user 10-09 to 10-12 and deleted with their products (lesson 10.25).
* **glpG TM4 local test (10-07 to 10-11; findings 1.24-1.25, 3.11).** `patch_glpg.py` never wrote the two coverage
  tables, so earlier TM4 counts ran on the retired FF1-form tables; fixed and deployed. TM4 is judged only in the
  hybrid with the in-training force field (10.19), by last-block DSSP alpha of 135-151 (10.20). Retired 10-11 (user:
  "that metric no longer matters").
* **Side-chain/lipid table (Phases 13, 15).** The converged 600 x 12 table holds TM1 and TM4 with no training
  (findings 4.13, 4.15). In production 10-10: `py/martini_build_tables.py` samples 600 x 12 by default,
  `parameters/ff_2.1/martini.h5` rebuilt, `patch_glpg.py` copies the table into patched seeds
  (`checks/sc_table_20261010/`). The membrane H-bond term was not adopted (user).
* **Poly-Gly reference (Phase 12)** stopped by the user at ~97 ns per replica; checkpoints in `polygly/`.
* **pre31 and pre32, per-map depths (Phases 14, 17, 29-30).** `ff_3.1_depth_data` released 10-13 (findings 1.35);
  pooled mode in `training/ff31/rama_basin.py`, depths only (user), continued 76 -> 114 (findings 1.34); the merged
  pre31 replaced it 10-26. pre32 stopped 10-18 for the angular fix.
* **glpG HDX (Phase 16; findings 5.5-5.6).** Closed by the user 10-23, to be read on Upside 3's glpG run. HDX labels
  are PDB - 1 (lesson 10.38).
* **Hybrid side-chain placement defect (Phase 18; findings 4.17).** Fixed in `py/martini_prepare_system_lib.py`; the
  glpG chains rerun from repaired seeds (`checks/placefix_20261017/`).
* **Side chains and the angular gradient (Phases 19-21, 25-26).** The pair term's angular gradient was misattributed
  (findings 3.12); fixed in `src/interaction_graph.h`, installed in `$P/obj`, affected runs continued or rerun as
  `_angfix`. At the fixed points no-BP folds -0.111 [-0.160, -0.065] (1.36) and loses mdCATH TM (-0.034, p 7e-8).
* **Released ff2.1 against retraining (Phases 27-28; findings 1.37).** Every force field this workflow trains from
  ff2.1 folds 0.13-0.23 less than released ff2.1, mostly from epoch 0.
* **Large proteins de novo (Phase 22; findings 11e).** 155-179-residue proteins end in compact non-native globules.
  The `environment_coverage_hb` typing defect fixed in `src/environment.cpp` and `py/upside_config.py` (3.13).
* **Upside 3 (Phases 23-24, upside3.md).** The user made martini-dev Upside 3. Audit harness in `tests/`, ledger
  A1-A233 in findings 3.14, closing criteria met 10-22. Peng's 32 arms and glpG prep and REMD submitted through the
  rewritten `example/16.MARTINI/run.py`. Lessons 10.29-10.31, 10.33, 10.35.
* **Boltz-2 HDX sampler (diffusion_dynamics.md Phases 0-1).** User: built on Boltz, never BioEmu (10.34). Installed on
  `/beagle3` (Boltz `b1ebfc4`, torch 2.14.1+cu126), run on midway3 `gpu`.
* **Machines and disk.**
  * midway2 node exclusion law (user 10-08): `/project/trsosnic/yinhan/slurm/midway2.args` is the one list, with
    `README.md`, `update_pending.sh` and `sbatch_wrapper` (`~/bin/sbatch`); remote_jobs.md §0d. midway2-0027, 0088,
    0103, 0116 and 0151 excluded.
  * 10-11: `/project/trsosnic` at 98%, 928 G freed (`checks/disk_reclaim_20261011/`).
  * 10-15: scratchpad cleanup, 224 GB (`scratchpad/CLEANUP_20261015_manifest.txt`).
  * 10-18: 1.1 T freed on `/project`, the defective glpG chains included (`checks/disk_reclaim_20261018/`).
  * After the audit closed (10-22): the Upside 3 tree `/beagle3/trsosnic/yinhan/upside3` built on midway2, named in
    CLAUDE.md.
  * 10-23: plotting venv rebuilt per `manage.sh` (Python 3.15.0, matplotlib 3.11.2).

## Week 2026-10-24 to 2026-11-01

* **Boltz-2 and BioEmu2 HDX (diffusion_dynamics.md Phase 1, section 7).** Boltz-2 at 10^5 samples ranks EHEE
  (Spearman 0.74; Upside FF2 0.61), not Ub psWT (-0.21; 0.43); MSA depth ruled out. BioEmu2 side test at the user's
  word ("Lift it, side test only"; findings 10.34) in midway3 `/project/trsosnic/yinhan/bioemu2_hdx`: at its defaults
  it ranks HEEH, EHEE and Ub psWT worse than Upside FF2. Gate 1's HDX half recorded as "wrong states" (10-27).
* **Boltz Phase 2, an add-on to frozen Boltz-2** (user 10-27: "You are not allowed to retrain boltz ... But you can
  train small models as addons"). A learned tilt potential through guidance and Feynman-Kac resampling, gated by E1;
  code in `scratchpad/boltz_hdx/addon/`. Runs do not reproduce at one seed even in deterministic mode, so E1 reads
  statistically; the toy test passes, so the shortfall is the estimator's variance with Boltz-2's network (10-29).
  Lesson 10.41.
* **pre31 and pre32 (Phases 30, 33, 37, 38).** The merged pre31 released 10-26 to four trees (user: "merge into ff3.1
  now and run validation. Remove any existing ff3.1, ff3.2 ..."). User 10-28: pre32 ahead of pre31. pre32 stopped at 95
  by Phase 33's rule: `n32_04` folds 0.447 (-0.169 against released ff2.1), from tertiary swelling, the unfolded state
  lowered against native and A193's SARW fix missing (findings 1.37). The fixed-target pre31 (`ff31_nativefix`,
  Phase 37), the user's choice, released 10-31 to the four trees and the Mac repo and 11-01 to the GPU tree: 44 domains
  fold 0.631 against released ff2.1's 0.603, mdCATH TM +0.004. Phase 38 arms: DSE off (`ff32_dse0`, `z32_00` 0.575,
  +0.127 over `n32_00`) and the SI's SARW (`ff32_sarwsi`, 0.446).
* **glpG on Upside 3 (findings 3.15).** TM4 is lost in prep stage 7.0 under ff2.1; the paper attributes the unwinding
  to ff2.1's untrained backbone Ramachandran potential (NDRD's loop-only glycine statistics give the alpha_L bias
  applied to helical glycines; 12-28). Upside 2's ff2.1 TM4 references predate the placement fix (lesson 10.40).
  A234 (`--force-field` in the hybrid prep) and A235 (side-chain check on
  the three `sidechain.h5` datasets) deployed to the Upside 3 tree. Block 1 TM4: ff2.1 0.44, the merged pre31 0.42,
  pre30 0.85.
* **10-26, other.** `~/Downloads/rama_all_ff21_ff31.pdf` (every residue, ff2.1 against pre31). glpG in a DDM micelle
  (Phase 31): A236 adds `dihedral_spring`; GROMACS self-assembly coats the belt with heads, so the complex is not used
  yet (findings 7.5).
* **Python on both Macs (10-26 to 10-27).** Homebrew removed python@3.11, and 3.15 has no wheels for torch, pyhdx or
  scikit-image, so `.venv` on both Macs is Homebrew Python 3.14.10 from `install_python_env.sh` (old venvs kept as
  `.venv.bak_*`). Mac Studio's `source.sh` regenerated and engine rebuilt against `eigen@3`; regress 0 of 4064 differ.
* **10-28, planning without jobs.** Training terms for HDX, then large proteins, then IDRs (user's order): M1 on the
  Mac (findings 5.7, upside3.md 8.2), IDP B0 (upside3.md 8.4, plan.md Phase 34); no explicit electrostatic term
  (findings 10.42). A literature sub-agent once
  sent the user's email in a Crossref User-Agent header against its instructions (flagged).
* **Upside 3 harness (10-29).** A237 fixes the stale index oracle; the channel energy steps with no force (findings
  3.14, upside3.md 11 item 15). upside3.md restructured (stages S1-S7, track G), then rewritten to the user's GPU
  ruling ("the same results as the current ffs, without retraining").
* **Side-chain pair tables from all-atom (Phase 36, upside3.md 7.4; 10-29 to 10-30).** User: one bead per state, a
  zero-start correction table of the CG table's dimension, more beads only "if more than 1 bead can make it more
  accurate and faster". DES-Amber/TIP4P-D chosen; sites cost +21% (ubiquitin) and +39% (CA II) a step; no implicit
  water model can be the reference (findings 10.43-10.45).
* **Upside 3 on the GPU (Phase 35; 10-29 to 10-31).** Development tree `/beagle3/trsosnic/yinhan/upside3_gpu`; one
  CUDA 11.5 binary runs on midway2 K80s and midway3 V100/RTX6000/A100. G1-G3 and the hybrid on the device, CPU bitwise
  unchanged; A238; A239 (the g-JF position update rounded the force term away; both engines now use
  x + b dt/m (p + dt/2 f + beta/2)). V1 on every GPU type, V2 by seeds and V3 (10-31) pass.
* **Hybrid glpG HDX lone points (11-01; findings 5.8, lesson 10.46).** User chose "A61 fix + censor"; the membrane
  accessibility gained a core contact radius of 8.12 A (`py/martini_hdx_membrane_accessibility.py`); deck slides
  17-18 rebuilt.
* **Machines and disk.**
  * 10-24: Boltz's per-sample files filled `/beagle3`'s group inode quota and 20 jobs failed (lesson 10.39);
    `pack_predictions.sh` tars each predictions directory. Read-only probe `~/watch_probe/watch_mdw2.sh` added.
  * 10-29 to 10-30: GPU builds g5a, g5b, then g7b installed as the GPU tree's `obj/`.
  * 10-30: `obj_g6c_nofma`, `obj_g7a` and the GPU diagnostic scripts deleted on the cluster and the Mac.
  * 10-31: GPU handoff bundle `checks/handoff_gpu_20261031/`; CLAUDE.md gains the "resume GPU jobs" trigger.

## Week 2026-11-02 to 2026-11-08

* **midway2 fault (21:19 11-01 to about 09:43 11-02).** Lost jobs written as TIMEOUT; pre31's 30 broken Peng chains
  restarted from their checkpoints.
* **End of training (11-02).** User: "we do not need convergence, as stated by Peng and Jumper". The convergence
  gate is replaced by FF2's 76 steps; step 76 stands unless an earlier epoch folds better at p < 0.05 (findings 1.23,
  10.48).
* **pre32 (plan.md Phase 38, 11-02 to 11-08).** `z32_00`'s remaining loss is tertiary, through side-chain hydrophobe
  coverage and burial (findings 1.37); holding the restrained replica in the native basin (`ConDiv_basin.py`,
  `ff32_basin`) was adopted 11-03, and `w32_03` was level with released ff2.1. At T 0.65 BBA becomes one helix, mostly
  through the backbone burial scale (findings 1.39). `ff32_pcd57` (user: "fix the ff3.2, train it and re-do the
  validations"): persistent free chains and, after Jumper's suggestion, 57 proteins a step for 80 steps; step 80
  (`ff_3.2_p57_09`) folds 0.706 on the 44 domains, +0.091 over released ff2.1, mdCATH TM +0.018 [+0.012, +0.025]
  (findings 1.40, 10.52, 10.54).
* **Most-probable-state side chain (Phase 39, 11-03 to 11-06).** The PI's request; user: "Do not make the core
  engine change git commitable". Patch in git-ignored `scratchpad/bpmax_20261103/`; `ff21_bpmax_dt009` converged at
  76. Mean TM level with the BP control, above the fixed-state arm, below released ff2.1 on both panels (findings
  1.38). Peng arms run as `ff_2.1_bpmax38`.
* **pre30 and pre31 transitional (11-05).** User: "ff3.1 and ff3.0 no longer matters, if the ff3.2 validation is
  positive. they are transitional". The Peng scorer cannot score de novo arms once the native replicas are gone
  (findings 10.51); fix deferred. Phase 32 failed by its rule (11-04).
* **Boltz (diffusion_dynamics.md Phases 1-3).** m-values added at the PI's request ("We also care about the slopes";
  findings 10.50). E1 closed 11-03. Phase 3, replica exchange on frozen Boltz-2: the T0 toy passes; T1, T1b and T1d
  fail rule 2 (bias toward protection), T1c passes, T2a finds the large moves near-independent, T2b and T2c fail
  calibration. T2d (5 x 10^5 plain samples) submitted 11-08; midway3's epilog clears `/tmp` at any job's end, so
  `t2d.sbatch` uses `$SLURM_TMPDIR` (findings 10.55).
* **Upside 3 GPU finished (Phase 35).** A240 (`log1pf`, `expm1f` in the H-bond terms, both engines); batches of
  different proteins; the host loop parallelized. The mdCATH GPU panel agrees with the CPU (TM GPU - CPU -0.000
  [-0.005, +0.005] on ff2.1); G2's speed target not met (one V100 = 14 broadwl cores on proteins). Examples 01-05,
  10-13, 15 and `16.MARTINI/run.py` gained an `engine` switch (upside3.md 10.5); phase marked complete 11-06 (user).
* **Machines and disk.**
  * 11-02: g8a installed in the GPU tree (A240), g7b kept as `obj_g7b`.
  * 11-02: midway2-[0316-0327] excluded at the user's word (cores at 1,199 MHz).
  * 11-02: `/beagle3`'s inode grace expired, losing the glpG GPU probe and Boltz's 16,384-particle arms. Cleanup:
    discards and read V100 probe replicas deleted; `chi1_perplexity`, `pylibs` and GPU builds before g7b packed into
    tars in `checks/disk_reclaim_20261102/`; g9a installed after.
  * 11-02 to 11-08: retired pre30, pre31 and pre32 data deleted, about 1.2 T: glpG and Peng replicas, sets, HDX frame
    copies, analysed trajectories, `a32` and `w32_03`'s validation runs (`reclaim_ff3x_20261103.sh`; readouts archived).
  * 11-03: Boltz Phase 0-1 run data (23.8 G) and BioEmu2's samples, env and weights (11 G) deleted.
  * 11-03: Boltz `cache/mols/` deleted and `boltz_hdx/.venv` packed into `boltz_venv.tar` on `/project`, then
    deleted; unpack both before any E1 rerun.
  * 11-03: tree `/project/trsosnic/yinhan/upside2-md-bpmax` built on midway2, plus `obj_preangfix` for steps 0-37.
  * 11-04: g9b installed; `be8f652` committed and pushed to `origin/martini-dev` (user: "git push all local changes").
  * 11-04: seven finished datasets' readouts archived (`GroupMeetings/1102/results_archive_20261104/`,
    `checks/archive_1102_20261104/`), 559 GB of trajectories deleted (`checks/disk_reclaim_20261104/`).
  * 11-04: `/beagle3` `anaconda/` replaced by `/project/trsosnic/shared/anaconda_py39` (backup
    `shared/archive/beagle3_anaconda_20261104.tar`) and deleted; files 1,163,216 to 656,016.
  * 11-06: midway2-0261 excluded (its group-name lookup breaks `module` init).

## Week 2026-11-09 to 2026-11-15

* **Boltz (11-09).** T2d: V70 too stable by more than a decade; I13, W45 and L67 unresolved. E2a, plain Boltz-2 on
  Ferrari et al.'s 11 HDX-NMR domains, submitted (Decision 10); midway3-0286's faulted GPU excluded from its jobs.
* **The DSE (11-09; findings 1.41).** Without it the contrast alone takes the backbone solvation scale to zero. Peng
  (via the user): ff2.1 used lambda 0.3 after a training not from scratch, raised 0.1 -> 0.2 -> 0.3. pre33 =
  `ff33_ramp57`, from pre32's step 80 on that schedule.
* **Why our trainer pushes ff2.1 off (11-10; plan.md Phase 38, findings 1.42).** The backbone burial scale carries the
  loss; ff2.1's burial edit is not the cause. Native out of the swaps and coil starts are not the difference, Jumper's
  learning rate sets only the speed, dt 0.015 moves the balance +0.069 but not all the way. Peng's FF2 trainer not
  found.
* **Folded fraction dropped (11-10).** User: "the only metric we care about are Peng's and Jumper's metrices ... drop
  it" (lesson 10.56). In TM the control's epoch-0 drop is real: -0.038 [-0.047, -0.030].
* **Engine parity (11-11; findings 9v).** On Peng's 2021 Upside the burial scale balances at lambda* +0.047, as on ours
  (+0.018): the engine is not the difference.
* **Constrained DSE rejected, early stopping adopted (11-11).** User: "you are essentially just twisting lambda" (lesson
  10.58); the constrained-DSE pre32 continuation (`ff32_dsecon57`, then called ff3.4) cancelled. Early stopping is the
  one-standard-error rule on the 44-domain panel in TM and Ca-RMSD (`checks/early_stop_20261111/`). A lambda-0.3 run
  from pre32's start (`ff34_lam03_57`) started and was cancelled the same night.
* **pre33 (`ff33_ramp57`, 11-11 to 11-13; findings 1.43, 1.44).** `r33_19` chosen, level with released ff2.1 (TM
  -0.003), mdCATH -0.006; the extension `ff33_ext57` ended when the stopping rule fired at epoch 23. The 44-domain panel
  predicts mdCATH (Spearman +0.98) but not Peng's native arms. Its push toward non-native sits in the side-chain file,
  the Rama maps and side-chain burial; by swap, ff2.1's map restores BBA (lesson 10.61). glpG TM4 0.555 (pre32 0.773).
  11-13: the validations of pre31, pre32 and pre33 cancelled (user: their training is flawed); `ff33_dsemap57` (the
  map in the DSE, the user's design) started.
* **DSE fixes (11-14 to 11-15; findings 10.65-10.67).** `ff33_sarwfix57`: the SARW on ff2.1's own `rama.dat`.
  `ff33_depthgrad57`: exact per-frame depth derivatives. `ff33_sisarw57`: the SARW's backbone burial term removed, as
  the SI, master and the user's 10-22 ruling have it (my "FF2's code" advice was wrong). The side-chain lead rejected.
* **Machines and disk.**
  * 11-11 to 11-12: both cancelled pre32 continuations' run directories deleted (`ff34_lam03_57`; `ff32_dsecon57`,
    39 GB); `/project` 824 GB free.
  * 11-13: `ff33_ext2_57`'s unrun directory (296 MB) deleted.
  * 11-15: `mdw2_master.exp` fixed to keep the midway2 master alive (`scratchpad/mdw2_keepalive.sh`).
  * 11-15: Mac Studio reclaim, 168 -> 336 GiB free: 1,406 trajectory `.up` files in retired scratchpad tests,
    `.venv.bak_py311_20261027`, download caches (`scratchpad/disk_reclaim_20261115/`).

## Week 2026-11-16 to 2026-11-22

* **Boltz E2 read, E3a run (11-17).** E2's pilot is not shown domain-specific and is no closer than the family prior;
  Boltz-2 is too stable in every family. E3a's trunk features (`addon/trunk.py`) computed on RTX 6000s.
* **Peng's trainer (11-18; findings 9x).** His home, readable from 11-18, holds one DSE trainer,
  `upside-t2.00/test/ConDiv.py` (`checks/peng_home_20261118/`).
* **`ff21_peng` (11-18 to 11-19).** Peng's Python 2 trainer on his `upside-v1.96`, from released ff2.1: verdict (b),
  the cliff. The user then set ff3.x's success criterion (TM above released ff2.1, BBA, BBL and TM4 held; the cliff
  does not count; findings 10.73) and had the run cancelled and deleted.
* **Crystal environment (Phase 40, 11-18; findings 1.45).** The lattice does not carry the crystal advantage.
* **pre33's recipe from `ff_bba_32bbenv21` (11-17 to 11-20).** `ff3x_bbenv21` (checkpoint rule in
  `checks/ff3x_bbenv21_20261117/README.md`) and `ff3p_bbenv21` at Peng's settings (per-group DSE, his rates and
  regulariser, 100 times ours, findings 9x) both failed test 1 at every checkpoint read. Full validation of `x3_03`
  and `xp_03`, BBA and BBL first (`checks/ff33_fullval_20261120/`). Lesson 10.70: zsh loops go in bash files.
* **Machines and disk.**
  * 11-16: MacBook Pro reclaim, 451 -> 602 GiB free: 700 trajectory files (35.2 GB), superseded audit fixtures, the
    Boltz sandbox, dead venv backups, the EDGAR HTTP cache (91 GB), `~/Documents/inv-bak` and model caches
    (`scratchpad/CLEANUP_20261116_manifest.txt`).
  * 11-19: `ff21_peng`'s run files deleted (32.3 G); midway2 reached through login2 (`scratchpad/mdw2_login2.exp`).
  * 11-20: midway2-0328 ran arms at about 0.45 speed (reported; excluded 12-03).

## Week 2026-11-23 to 2026-11-29

* **pre3x on Upside 3 and the DSE reference bug (Phases 41, 44, 11-22 to 11-26; findings 1.46, 1.48, 10.77, 10.78).**
  The Upside 3 retrain `ff3x_u3` ran from 11-22. TM4 swaps of `x3_03`: the H-bond file and Rama library pass, the whole
  Rama and pair table fail. The SARW ran ff2.1's map and the depth prior was centred on it: `ff3x_u3` cancelled, the
  repaired `ff3x_u3r` submitted. In `ff3x_u3r` BBA's collapse traces to the H-bond drift, TM4 to an alpha_L-favouring
  glycine map; `ur_02` is the one checkpoint passing all four tests. Upside 3 references (ff2.1 and the start: panels,
  BBA and BBL, glpG TM4) submitted on A241.
* **Side-chain arms on Upside 3 (Phase 42, 11-24 to 11-27).** The October arms share A193 and ran on pre-audit Upside 2
  (findings 1.21); user: "yes. rerun them all". All converged at 76. TM, 44 domains / mdCATH: ff2.1 0.679 / 0.727,
  ctrl 0.654 / 0.699, bpmax 0.652 / 0.698, nobp 0.620 / 0.658; Upside 2's verdict holds. Peng's benchmark for them
  (126 arms) submitted 11-27.
* **11-25.** E_beta's weakening comes from the DSE, the burial scale's fall from the NSE (findings 1.47).
* **glpG TM4 run to run (Phase 43, 11-25; findings 3.16, 10.79, 10.80).** TM4 starts to unwind within 51 tu of the
  release, whose trajectory sets block 1; a TM4 glycine at phi > 0 locks the fray. The paper attributes the unwinding
  to the untrained backbone Ramachandran potential (NDRD loop-only glycine bias, 12-28). The implicit membrane model
  is no reference (user).
* **pre33 (`ff3x_u3p`, 11-26 to 11-29; findings 1.49).** Adam groups on the NSE alone with Gaussian priors on the
  start. Through the user's corrections the Rama design went from a glycine balance prior, own-data depths and thin
  cells at the original map to glycine not set ("We do not need to set GLY"; lesson 10.81), a start from ff2.1, and a
  support-graded penalty on every depth ("I prefer to have a penalizing function"), kept at 0.20 / 400. Full run on
  the user's "you should continue training instead of stopping" (lesson 10.83). Test 1 passes from `up_01` (+0.014 to
  +0.032); test 4 for every checkpoint (user: "All, and each new epoch"). User 11-29: keep one checkpoint at the end;
  prune one once a later one validates better.
* **Training sets and the trainer in the repo (Phases 45-46, 11-29; findings 1.50).** Metadata only (user: "do not
  download them yet"); expanded list of 4,561 proteins (69% AlphaFold). `training/` rewritten as a publishable,
  site-neutral folder, code unchanged, sets under `training/sets/`.
* **Large proteins as crops (Phase 47, 11-29; findings 1.51, upside3.md L5).** Design written; the L5a pilot submitted.
* **Machines and disk.**
  * 11-23: the validation tree synced to A240 + U1, installed after a regress equal to the training tree's
    (`checks/valtree_a241_20261123/`).
  * 11-24: new tree `upside3-bpmax`, its engine patch rewritten for Upside 3.
  * 11-25: off `/beagle3` (user: "Just stop using beagle3"): Peng arms and force-field staging moved to `/project`
    (`checks/u3ref_20261123/move_arms.sh`).
  * 11-26: midway2-0144 and 0177 excluded.
  * 11-27: earlier trainings' tests cancelled; 7,914 `.up` files, 769 GB, deleted (`checks/disk_reclaim_20261127/`):
    `/project` 405 G to 902 G free.
  * 11-29: `scratchpad/hold_for_link.sh` held our one-node jobs so a 29-node link could start (findings 10.84).
  * 11-29: `up_00`-`up_02` pruned, about 144 G (`checks/ff3x_u3p_20261126/pruned/README.md`).

## Week 2026-11-30 to 2026-12-06

* **Expanded list (11-30).** 40 AlphaFold membrane proteins dropped by TMbed (`build/af_tmbed.py`): 4,521 proteins.
  After the crop pilot (crops 1.07 times a whole-protein fit, M set to 100) an epoch is about 71 h and 56,500 SU.
* **pre33 (`ff3x_u3p`) finished (11-30).** `up_03` passes tests 1-4 and beats ff2.1 on test 1; BBA falls at every later
  checkpoint (findings 1.49).
* **The side-chain core tear (11-30; findings 3.17).** The force is the gradient of an energy singular where two
  side-chain beads meet; ff2.1 has it too. Fix A242 (smoothstep on the angular amplitude, `bead_interaction.h`); user:
  "implement it and re-train it. Use CPU" (Phase 49). Its CPU retrain `ff3x_u3c` was built and relaxed; its gate was
  cancelled when the ff3.0 training took its place.
* **Rama PDF and contexts (11-30).** `~/Downloads/rama_all_ff21_ff33.pdf` from `up_09` (at most 1.6% of probability
  changes basin). Glycine's alpha_L excess is one-signed in every context (Phase 50, findings 1.52).
* **The ff3.0 training (Phase 52, `ff30.md`).** ff2.1 retrained on the tear-fixed engine under a weaker Rama prior,
  launched 11-30; made uniform before any step at the user's correction ("you treat GLY alpha R and L differently with
  others ... use it as a measurement"; findings 10.85), prior 0.50 / 100. Phase 51's swaps into ff2.1 read: `up_03`'s
  side-chain file +0.027 TM, its map +0.008.
* **The ff3.0 training's checkpoints (12-03 to 12-04).** `f34_00` not better than ff2.1 on test 1, `f34_01` fails TM4,
  `f34_05` to `f34_09` fail BBA (falling since epoch 4); candidates `f34_02` to `f34_04`. Each failure pruned at the
  user's word.
* **`f34_03`'s full validation (Phase 53, 12-04 to 12-05; `checks/ff34_fullval_20261204/`),** ff2.1 rerun beside it on
  the tear-fixed engine. mdCATH passes (TM +0.030 [+0.022, +0.038]); h fails by the rule (+0.118 [+0.021, +0.222]),
  from slower unfolding within the 8000 tu visit: at 32000 tu `f34_03` unfolds four of its five held proteins (post hoc
  +0.015 [-0.031, +0.062], deciding nothing). Peng's arms projected to finish 12-13 to 12-14.
  `~/Downloads/rama_all_ff21_ff34.pdf` from `f34_03`. De novo mdCATH (60 arms) submitted 12-05.
* **GPU trainer (Phase 48, 11-30 to 12-03).** D1 and D3 pass, and D4's cosine test; a 4-A100 step takes 97 min
  against the CPU's 31-36. D4's GPU-ward lean in `dhb` and D5's REMD decile on WWdomain kept it out of production
  (user 12-02: "go with your recommendation"); on the tear-fixed engine neither signal returns (12-03), so it waits
  only on D6 (plan.md Known Errors).
* **Machines and disk.**
  * 11-30: new tree `upside3-train-gpu` (CUDA build `b9354cd2`, own venv).
  * 11-30: new trees `upside3-train-core` (A242 training engine; `upside3-train` stays the GPU validation's CPU
    reference) and `upside3-core` (test tree, only `bead_interaction.h` replaced); ff2.1's references rerun on it.
  * 11-30: GPU debug dirs D, E deleted (9.8 G).
  * 11-30: `/project` 3.635 T against its 3.488 T soft quota: `up_06`'s TM4 runs, read panels' trajectories and read
    TM4 runs' hot replicas deleted, now 3.408 T; the probe now reads `/project`'s quota (findings 10.39).
  * 12-02: new tree `upside3-train-gpu-core` (CUDA `obj_g11`).
  * 12-02: lean test run directories (129.8 G) and the crop pilot's `out` (54.8 G) deleted.
  * 12-03: `f34_00` and `f34_01` validation trajectories deleted (92.9 G, `checks/ff34_20261130/deleted_20261203.txt`),
    `f34_00` s3 later (9.9 G).
  * 12-03: `f34_05` (50.3 G) and `f34_06` (50.1 G) deleted, their TM4 jobs cancelled in block 1.
  * 12-03: midway2-0328 excluded (third slow record); `f34_04` TM4 s3 given a second block.
  * 12-04: `f34_07`, `f34_08` (50.6 G, 50.3 G) and `f34_09` (50.3 G) deleted the same way.
  * 12-04: midway2-0466 excluded; 5,184 `.vtf` files (339.5 G) deleted from
    `/project2/trsosnic/yinhan/glpG-noREMD-10_13_25`, their `.up` sources kept.

## 2026-12-08

* De novo mdCATH read (Phase 53 step 5): paired TM +0.003 [-0.014, +0.020], no resolved difference; both force fields
  stay mostly unfolded, so it says little about folding. Peng 48 of 64 COMPLETE and scored.
* Two side-chain bench (`sc3p`) chains found broken since 12-03 (job hung to TIMEOUT before resubmitting). plan.md
  Known Errors: bench chunks resume at round 0 with one seed (A42 pattern, unmeasured).

## 2026-12-09

* `peng_sc/bench_run.py` draws and prints a fresh seed per chunk (user: "do make sure you randomize the seeds"); the
  two `sc3p` chains restarted.
* The same change in peng_core's `bench_run.py` and `denovo_run.py`; live f34v chunks print their seeds (findings
  10.86).

## 2026-12-10

* ff3.0 temperature calibration (Phase 54; user: "f34_03 + ff2.1", "Peng's FF2 lengths"): none of Peng's calibration
  runs or scripts survive, so `upside3_validation/tcal/` was built on midway2 (13 design chains, the FF2 ladder,
  `tcal_fit.py` recovers Peng's c 0.697 against 0.700). Jobs held and switched to `--log-level detailed` before
  release; about 24,600 SU. findings 11b, upside3.md 6.4.

## 2026-12-12

* Validation read for force-field design (user: "the updated ff design has to be able to fold de-novo"). New
  `upside3.md` 8.6 (N1-N3); L4 marked as the route for de novo folding in training; section 11 items 18-19.
  `f34_03`'s native-arm change follows strand fraction (Spearman -0.55). A helix/sheet H-bond cooperativity term was
  proposed and withdrawn at the user's correction (findings 10.60).
* L2 started (Phase 55; "f34_03 + ff2.1", "2 M tu"): `upside3_validation/l2/`, RNase HI on 16 replicas from coil,
  four arms submitted 13:04 (about 8,800 SU, last arm about 12-19 to 12-20). Phase 53's homeodomain arms stand in for
  L2's homeodomain: native favoured under both at T 0.87, but `f34_03`'s coil arm keeps compact misfolds at the
  native's energy. MBAR (`l2_mbar.py`) runs on the Mac, since midway2 lacks pymbar, and starts from BAR.

## 2026-12-13
* Cleanup (user: "do some cleanup in inv and upside2-md"; scope and delete lists approved by the user). Docs: findings.md
  132.6k -> 46.3k words, plan.md 71.2k -> 19.8k, remote_jobs.md 63.7k -> 12.0k, progress.md 34.6k -> 4.3k; every cited
  heading kept (findings 240 of 240 numbered headings, plan 45 of 45 phases); old texts in backup/md_2026-12-13/.
  Citations fixed: upside3.md's GPU speed-up now cites plan.md Phase 35 (was findings 11g), remote_jobs.md's backup rule
  findings 10.47 (was 10.46).
* Dead code removed (survey, then removal): unused C++ helpers (vector_math.h, Float4.h, affine.h, spline.h, rotamer.cpp,
  thermostat.h, monte_carlo_sampler.h, deriv_engine), the never-taken nearest-match fallback and the single-value
  optimized_format in martini_potential.cpp, engine options --set-param / --potential-deriv-agreement /
  --relative-curvature-radius-change (now a fixed member, 0.05f), COLLECT_PROFILE with timing.h / timing.cpp (26 files),
  commented-out code; in py/ the never-varied prep flags (--prod-70-npt-enable, --explicit-ions, the prepare subcommand,
  UPSIDE_MARTINI_INNER_STEPS), unread .up / martini.h5 attrs, unused helpers in upside_config / advanced_config /
  upside_nodes / mdtraj_upside, gdb_upside.py, traj_analysis_pca.py, run_sim_1rkl_full.sh. Kept: box.cpp's z freeze,
  vendored martinize.py, ff2.1 paths, the conversion factors as build parameters (Unit Contract).
  Verified on local builds of HEAD and the edited tree (Mac, CMakeLists_M1): tests/regress.py compare 0 of 4260 arrays
  differ (fixtures_w21, hybrid stages 7.0 / 7.1); a 200-step curvature-changer run matches on 18 datasets; martini.h5
  and the 1rkl hybrid prep (stages 6.0-7.0) differ only by the removed attrs, no dataset changed. The committed
  parameters/ff_2.1/martini.h5 was not rebuilt (it still holds 23 unread attrs).
* Deletion: scratchpad/ and training/ bulk data 45.4 GB (22 dirs; scripts, reports, cited fixtures, boltz_hdx,
  bioemu2_hdx, the connection .exp files, handoff_20261102 and ff31_gly_pull_20261027 kept; list in the session
  scratchpad upside_disk_delete.txt); glpg_tm1's src_probe / obj_probe (plan.md Phase 13 item 6); the .orig doc copies,
  source.sh backups, texput.log, backup/'s two rama31.dat copies (git commits e2732eb, 1ccd45f), obj/'s three
  libupside.dylib.bak files; Hugging Face facebook/esmfold_v1 (7.9 GB) and its venv in an ended session's scratchpad
  (0.8 GB), from the 12-10 ESMFold models of the designed proteins.

## 2026-12-15
* De novo 44-domain panel (plan.md Phase 53 step 6; user: "We probably need de novo for it", then "All 44, 1 M tu",
  then "Submit all 88 now"). `checks/ff34_fullval_20261204/denovo44/` built from `denovo/` (paths, job prefix `d44_`,
  target 1 M tu); 44 starts made; login-node sandbox on 4hwiB01 passed (continuity over 3 chunks, finite, KE/1.5kT
  0.89-1.12, scoring); 88 of 88 `--test-only`; submitted 21:27 (50422591-50422678, remote_jobs.md). Cost about 24,200
  SU from a sacct fit of `denovo/`'s 60 arms (45,637 SU, 10.7 SU per residue per arm at 2 M tu).

## 2026-12-16
* Implicit membrane model for Upside 3 (plan.md Phase 56; user: "start its training now"; answers: f34_03 base,
  Peng's 45 channels, 2,000 tu, the model "with best result"). Found Peng's trainer and lineage (findings 11h): ff2.1's
  `membrane.h5` is his channel run `CD-channel2` e4 m1. The engine can train only the regular model; the channel
  model has no score derivative, inner tables outside the parameter interface, and two new inconsistencies.
* Files: `training/membrane/` (ConDivMembrane.py, build_inputs.py, build_run.sh, relax.sbatch, train_chain.sbatch,
  pdb_list, README.md), `training/README.md` (pointer), `.gitignore` (the folder), `py/PDB_to_initial_structure.py`
  (`LYR` read as LYS). The Mac's `obj/` rebuilt from HEAD (old binaries `.bak_20261216`).
* Tests: tied-end refit and FD of the folded derivative; local 2,000 tu visit of 4uuj healthy (finite, KE/1.5kT
  1.00-1.01, no tears); local pipeline of relax + 2 steps. Cluster: inputs and trainer in `upside3-train-core`;
  sandbox passed (relax + 2 steps of 4uuj at 200 tu).
* Found ff2.1's membrane tables nonzero in bulk water, where 16% of the set's residues lie (findings 11h). Held the
  queued relax and chain, pinned both tables to zero energy and slope at the water knot (`tie_matrix` in
  ConDivMembrane.py; start = ff2.1 less its water values), retested (adjoint, refit, local pipeline), rebuilt the run
  directory and resubmitted at 15:03 (remote_jobs.md `memb`).
* Model B (a smooth surface score, the switch deleted, Peng's tie as a parametrization) was built and checked, then
  dropped unrun at the user's correction: "we just need to make an equivalent of Peng's implicit membrane model on
  upside3, no new design, just make it work on ff3" (findings 10.88). The four queued membrane jobs were cancelled
  before they started; the engine and writer sources went back to HEAD.
* Peng's CD-channel3 trainer ported (plan.md Phase 56, user's answer: CD-channel3's settings from ff2.1's tables):
  the channel nodes report `coeff_inner` after `coeff` in their parameter interface; `ConDivMembrane.py` is his
  trainer in Python 3 (8 replicas, restraint group, 2,000 tu, Adam 0.02 on all four tables, his inner-table tie,
  random minibatches); `relax.sbatch` deleted; `build_run.sh`, `train_chain.sbatch` (8 cores a task), README.
* Files: `src/membrane_potential.cpp`, `src/rotamer.cpp` (`<unordered_map>`; gcc needs it since bafa4e6d),
  `training/membrane/`, `up.md`, `upside3.md` (4.5, 8.5, item 15), `findings.md` 11h and 10.89, `plan.md` Phase 56,
  `remote_jobs.md`. Mac `obj/` is this build (from `obj_peng/`; pre-change binaries `obj/*.bak_pre_memb`).
* Tests: node_fd bad 0 on both channel nodes; regress against HEAD moves only the 12 channel `param_deriv` arrays
  (their `coeff` part bitwise for hb, within 1 ulp for cb); the tie equals Peng's code on master's C helpers to 9e-7
  and ff2.1 is its fixed point; a 3-step pipeline at 200 tu across an epoch (visits on the previous step's tables,
  every file tied, steps 0.02, raw state as Peng's); one full 2,000 tu step on 4uuj healthy (KE/1.5kT 1.006-1.012,
  C-N at most 1.92 A, restrained RMSD 1.06 A, 691 s). Mac `obj/` reconfigured for `eigen@3` (its cache named Eigen
  5) and rebuilt; it reproduces the verified record on all 4,064 arrays. Cluster tree `upside3-train-memb` re-synced
  and rebuilt; its regress record and a full-settings sandbox step queued (remote_jobs.md).
* Slip: `git rm --cached` staged a deletion; the index entry was restored at once and nothing committed (findings
  10.89).
* Membrane validation set up (plan.md Phase 56 step 6; user: "Do set up the validation. The trained ff does not need
  to be better than Peng's"): `heldout.py` (identity filter), `val_list` (54 proteins), `validate.py` (`run`,
  `compare`: non-inferiority against Peng's ff2.1 model), `validate.sbatch`; the trainer's config writer and file
  reading factored into `write_config`, `core_files`, `read_target` so both use one source. README section.
* Tests: TM-score equal to the validated reference code; the refactored writer gives an identical config; one 200 tu
  training step after the refactor healthy (rmsd 1.00/2.76, KE/1.5kT 1.016); 2XOV at 600 tu under two models and the
  compare end to end. Cluster: `upside3-train-memb/validation` built, the reference arm submitted (remote_jobs.md).
* The channel score's defect sized from ff2.1's tables (findings 11h): the lipid-versus-protein energy MD never feels
  is up to 3 E_up per residue, as large as the depth term.
* The defect fixed (user: "Fix it"; plan.md Phase 56 step 5): `surface.cpp` computes a smooth lipid-facing score
  with derivatives; both channel nodes switch over +-2 A at the bilayer edge (`switch_sharpness`); the writer drops
  `cat_pos_bb_cb`, `--surface-method` and `--zbuffer`. Files: `src/surface.cpp`, `src/membrane_potential.cpp`,
  `py/upside_config.py`, `py/run_upside.py`, `tests/fixtures.py` (`1rkl_channel_included`), `tests/index_oracle.py`,
  `training/membrane/` docstring and README, `up.md`, `upside3.md`, `findings.md` 11h and 10.90. Mac `obj/` is this
  build (voxel binaries `obj/*.bak_voxel`).
* Tests: node_fd bad 0; regress against the voxel build moves only the channel fixtures and the score; the channel
  term's force-less energy 0.046/0.14/0.45 E_up at 1/100/1,000 frames (voxel 0.24/0.87/1.55); the score against
  the voxel score rms 0.185 over the 45 channels; one 200 tu visit of 4uuj healthy (KE/1.5kT 1.019, C-N 1.92 A).
* Slip: the first fit of the score's constants used C-alpha and CB occluders, the engine CBs only (engine rms 0.245
  against the fit's 0.195); refit for CB occluders (findings 11h, lesson 10.90).

## 2026-12-18

* beagle3 complaint (CPU-only jobs on its GPU nodes): the membrane training chain `memb-condiv` (steps 0-9 done on
  beagle3) cancelled during step 10 with its queued successor, and resubmitted on midway3 caslake from step 9's
  checkpoint (user: "if you think we have enough SU on midway2/3, run them there"). The GPU trainer cannot take it:
  the membrane nodes have no device implementation. The validation's reference arm had finished on beagle3 (54 of
  54); the new arm goes to caslake. beagle3 is GPU-only from now on: `CLAUDE.md`, `plan.md` (Phase 56 compute decision,
  standing rule), `findings.md` 10.91 (lesson), `remote_jobs.md`, `training/membrane/README.md`, and on the cluster
  `slurm/README.md` and both membrane run directories' `slurm.args`.
* 5h36's C-N of 3.72 A at step 9, debugged at the user's word (jobs `memb-tear`, `memb-tear-fine` on caslake): the
  visit reran exactly from its seed; a native non-proline cis peptide's flip straightens a backbone angle, where the
  omega and phi springs are singular, and the replica blows up for 20 tu or more (findings 3.18). Decision on a fix
  left to the user. Training chain running on caslake since 10:58 (step 10).
* Status pass 17:34 (user: "check if the remote jobs are completed"): not all done. Finished since 12-17 14:56: d44
  (88 of 88, read), tcal 25 of 26, l2's coil ff2.1 arm, membrane training steps 10-11 (healthy, CN_max at most 2.04
  A); the tg test was closed by the user 12-17. Running: tcal's last melt (about 12-19 morning), three l2 arms (12-19
  to 12-20), membrane steps 12-16 (about 12-19 morning). No failures. `remote_jobs.md` (snapshot, rows; d44 and tg
  rows removed), `plan.md` (Phase 53 step 6 closed with its result, Phase 43 step 4b's close).

## 2026-12-19

* h left f34_03's rule (user: "check if [h] is claimed by Jumper or Peng, if not we do not need it", then "ok"). It
  is our own 11-09 DSE diagnostic, which neither Jumper nor Peng uses, and from one native-start visit it mixes
  residual structure with unfolding speed. No h job was running (h finished 12-04). The replacement is Peng's own
  residual H-bond ratio at Tm (JCTC 2022 Fig 3B, S7), read from the tcal melts, its rule fixed in `tcal/README.md`
  before any of their H-bonds were read. `tcal_fit.py` computes it (backup `.bak_pre_hbratio_20261219`); `selftest`
  passes on synthetic H-bond melts (split within 0.72 H-bonds of the density minimum, r within 0.0034; unimodal case
  flagged). Records: `plan.md` Phases 53-54, `remote_jobs.md`, `ff30_fullval_todo.md` (brought up to date),
  `findings.md` 1.41 and 11b, on the cluster `tcal/README.md` and `checks/ff34_fullval_20261204/README.md`.

## 2026-12-20

* Status pass (user 23:35 12-19: "check remote job status, estimate complete time"), then "run what you need to run".
  Finished since 12-18 17:34: the membrane training (17 of 17 steps, 08:00 12-19, healthy), l2's native ff2.1 and
  coil f34_03 arms, the purge, hdx-heeh, the expanded set's download. Submitted: l2's three owed 2RN2 extractions
  (midway2), and the membrane validation's new arm `f34_03_memb` on caslake (54 tasks) from a new validation
  directory in the fixed-score tree, so the new tables run on the engine they were trained on. Records:
  `remote_jobs.md` (snapshot, rows; purge, download and hdx-heeh rows removed, memb-val added, download moved to
  §1b), `plan.md` Phase 56 (step 5 closed, step 6's new arm).
* L2 RNase HI (plan.md Phase 55 step 3). The extractions' 3 h and 8 cores (sized on the 46-residue homeodomain) were
  too little for 2RN2 (1.2 s of TM-score a frame, 64,000 frames): cancelled at 02:03 after about 24 core-hours and
  resubmitted with 16 cores and 5 h; they ran 1.2-1.8 h, every log finite, KE/1.5kT 1.000-1.012. The MBAR read on the
  Mac (04:00): unresolved under both force fields; native starts hold, coil arms never fold (TM at most 0.32) and sit in
  globules 18.0 (f34_03) and 11.5 (ff2.1) E_up above the native's mean energy. New `l2_swaps.py` (exchange health):
  weakest pair 0.10-0.29 just above each melt, 1-9 round trips an arm. Records: l2 README, `upside3.md` 8.3.5 L2,
  `findings.md` 11e, `plan.md` Phase 55, `remote_jobs.md` (l2 row removed, its files under "Finished runs").
* Membrane validation (plan.md Phase 56 step 6, now done): the new arm's 54 tasks COMPLETED by 08:20 (longest 7.2 h),
  no NaN or error line; `validate.py compare` against Peng's arm: PASS (TM +0.045, slab -0.029 inside its 0.05
  margin, depth equal, tilt -2.3 degrees; every run healthy, C-N at most 2.08 A). The slab loss sits in 4zdy, 4lxj
  and 5hk1, steady in all four copies, no copy leaving the bilayer; not diagnosed. Records: `plan.md` Phase 56,
  `findings.md` 11h, `remote_jobs.md` (memb-condiv and memb-val rows removed, files under "Finished runs").
* Watch (user 09:50: "keep connected and monitor remote jobs"): hourly session cron `dafffee4` at :23 with a read-only
  pass script; it reopens a dead socket once per outage, restarts a broken tcal `_hi` chain once, and submits the
  final tcal read when all 7 melts are COMPLETE. First pass 09:50: 7 melts R in chunk 2, healthy. Owner recorded in
  `remote_jobs.md` "Handoff" and the cluster's `WATCH_STATUS.md`; the bundle's `records/` refreshed (old copy
  `records.bak_mac_studio_20261220`).
* Readiness check for the expanded-set beagle3 test (user 23:40: "check if we can start debug the expanded dataset
  training using beagle3's GPU"; plan.md Phase 57). Step 1 (inputs) had run 12-19 unrecorded; read and closed (4,499
  written, 22 refused, 228 with native non-proline cis peptides). Steps 2-5 not started: no crop code, no expanded
  `pdb_list`/`minibatches`, `MB_PER_EPOCH=8` fixed, no pruning, the GPU tree's `training/` still 11-30's. Cluster
  side ready: beagle3 accepts `pi-trsosnic` (QOS `beagle3-prio`), `--test-only` puts 2 nodes x 4 GPUs at 02:41 12-21;
  `upside3-train-gpu-core`'s `device_engine.cu` and `martini_fix_rigid.cpp` md5-equal the repo's, and the device engine
  holds fixed atoms (no rigid groups), which crops need. Nothing submitted. Records: `plan.md` Phase 57 step 1.

## 2026-12-21

* Native non-proline cis peptides held cis (plan.md Phase 59; user 12-20: "fix the non-proline cis peptide first, maybe
  by expand the ff to include it"; chose ordinary maps, and the expanded set plus new preparations). Measured first:
  0.042% (PDB) and 0.024% (AlphaFold) of the expanded set's non-proline peptides are cis, the reported rate;
  upside456 has 28 such bonds in 25 proteins (left as is). Code: a FASTA `*` before any residue marks a cis bond, held
  at 0 by `Spring_omega` (`py/upside_config.py`, `py/PDB_to_initial_structure.py`, `build_inputs.py`, five trainer
  call sites). Verified on the Mac: fixtures unchanged (`regress.py compare` 0 of 4,055), `node_fd` 0 bad, reproducer
  8 of 8 flips unmarked against 8 of 8 held marked. The Mac engine was rebuilt from the unchanged source (the 10-27 build lacked
  current symbols; `obj/`'s CMake cache pointed at Homebrew's Eigen 5 and was reconfigured to `eigen@3`; the rebuild
  gives the same regress record bitwise). Cluster: the GPU tree's two `py/` files and four
  trainer files set to the repo's (configs bitwise but for paths), the expanded inputs rebuilt (job 50450854, 3:05):
  coordinates, `.chi` and `build.tsv` byte-equal to the 12-19 build, the marks exactly the 268 expected bonds in 228
  proteins. Records: `up.md`, findings 3.18, both training READMEs, Known Errors, `remote_jobs.md`.
* User 12-21: "1. make sure the added code does not affect the released ff. 2. let's make large dataset trained ff
  ff3.1 ... 3. do the beagle3 test", then "also give me an estimate of how much we could be charged if we train on
  beagle3".
  - ff3.0 unaffected, FASTA level: 879 FASTA files of ff3.0's inputs, selection and validation read identically by the
    new reader, cis flags only at CPR (`checks/cis_20261220/ff30_fasta_check.txt`); config level: 456 trainer configs
    from ff3.0's tree against the new code, first run's NaN-blind compare rerun (row cis-cfg456).
  - ff3.1 named: the expanded set's force field; records (plan.md "Retired trainings", memory, ff3paper plan).
  - Trainer for the expanded set (plan.md Phase 57 steps 2-4): crops (`ConDiv.py`, `rama_basin.py`, `seed.py`,
    `set_priors.py`, `sets/expanded/write_pdb_list.py` and its `pdb_list`), epoch length from the run's
    `minibatches`, ff3.0's depth design in `seed.py`, pruning. Mac: whole proteins bitwise as before (configs,
    native sites, rows, groups, a visit's analysis, the seeded checkpoint but for the intended keys); a crop visit's
    frozen atoms moved 0, KE/1.5kT 0.99-1.02. Found: a random expanded minibatch needs 9-12 A100-40GB (device memory);
    the test keeps 8 with a draw that fits.
  - Config level then passed (job 50451341): 456 of 456 equal outside `/input/args`. Phase 59 closed.
* User 12-21: "1. allocate the GPU for me 2. start from ff3 3. Jumper said the more proteins we use in each step the
  better 4. Do them before the full run 5. We picked the ff3 checkpoint by TM score and RMSD". Decisions recorded in
  plan.md Phase 57.
  - Test 65635188 held before it started, rebuilt from ff3.0 (seeded `a602b0c4`, round 0 ff3.0's map), released.
    The Mac's host-backend GPU path passed for a crop group and a whole group.
  - The deal read by `initialize` (`ConDiv.py`, `seed.py`, `build_run.sh`, README): no `minibatch_size` constant,
    no unseeded deal, no re-deal. Cluster check: upside456 and the test set seeded identically by old and new code;
    a short and an uneven deal refused. GPU tree synced (`.bak_pre_deal_20261221`).
  - GPUs: 32 A100-40GB and B 129 under the memory and visit-time models (39 h an epoch), to be recalibrated by the test.
  - Data checks: rules fixed in plan.md step 8 before running; `training/sets/expanded/coordinate_checks.py` (Rg by
    RANSAC, exposed hydrophobic fraction, Foldseek TM-align leakage), run on the Mac over the 4,499 written proteins
    (findings 1.54). Hydrophobic: 48 training proteins, plausible. Rg and fold rules fail their controls (19% of
    Jumper's 456; 93% of CATH-checked proteins); control-calibrated versions drop 673 and 204; with hydrophobic, 841
    of 4,128. Not applied, the user's decision. Deal sizes within one (no protein left out); GPU tree resynced.
  - Checkpoint tests: ff3.0's four, test 1 read against ff3.0's panel (plan.md step 10).

* User 12-21: "Go with your recommendation, start training, debug and monitor. Make sure it is on beagle3, and we have
  enough space on hard drive."
  - `coordinate_checks.py` rewritten with the calibrated rules (Rg against the 456's line, fold against the CATH-checked
    control's 99th percentile); rerun reproduces 841 dropped. `write_pdb_list.py` wrote `pdb_list` (3,287) and
    `minibatches` (25 of 131-132); table kept as `sets/expanded/coordinate_checks.tsv`. GPU tree synced.
  - Test 65635188 cancelled unstarted (it would have held 2 of the 8 beagle3 nodes for 20 h).
  - Run `upside3-train-gpu-core/training/expanded_ff31` built from ff3.0 and submitted as 65637053 (8 x 4 A100,
    `start_chain.sbatch`: relaxation, `set_priors.py`, chain to 250 steps); a first build named `ff31` was cancelled
    unstarted and rebuilt, since `ff31_*` names the retired pre31. Start estimate 07:55 12-21. Disk: 605 G and 563k
    inodes free, projected 25-30 G and 100-160k files. Hourly watch: session cron 8e3d3810.

* User 12-21: "double check the trainer used is the version we decided for ff3 (rama map for DSE, constrained rama,
  etc)". Checked against ff3.0's run (`training/ff34`): ConDiv.py and rama_basin.py differ only by crops, the deal
  file, cis-aware FASTA reading, GPU group splits and pruning; protocol constants equal; seeded checkpoints equal in
  every setting (graded depths 0.50 / 100, cap 0.01 under 5 sites, Adam rates, lambda 0.3, side chains held in epoch
  0, priors centred on the start, ff3.0's files byte-equal); engine source equal. Recorded in plan.md Phase 57 step 9.

* 12-21 13:34: the ff3paper session's BioEmu2 Ferrari campaign (55 one-A100 jobs) appeared on beagle3; exp-ff31 needs
  the account's whole beagle3 allowance, so either blocks the other. User: "put bioemu2 first". exp-ff31 given
  `afterany` on the 55 ids (13:50); records in remote_jobs.md row exp-ff31 and plan.md Phase 57 step 9.

* 12-22: the implicit membrane model installed as `parameters/ff_3.0/membrane.h5` (md5 equal to the validated file) and
  `example/08.MembraneSimulation/1.channel.run.py` moved to ff_3.0 with its `rama.dat`. Test: 1qhj, 8 copies, 100 tu,
  all finite, KE/1.5kT 0.995-1.025, C-N at most 1.95 A, slab fraction 0.92-0.98; config arrays bitwise equal to the
  validation writer's. Docs: up.md 2.5 and 4, ff30.md, the example's readme.

## 2026-12-21 to 12-26: HX-MS cooperativity analysis in upside2-md-master (plan.md Phase 60)

* 12-21: read the manuscript and deck. Removed COF (`hxfunctions_clean.cof`, unused `helpers/function.py` routines,
  step 5's COF code); added the beta_chem / dG_eff helpers, step 0 fits and CSVs, step 5 experiment against
  simulation, a new step 7 (figures, residue CSV, B-factor PDBs, Table-1 CSV). Rebuilt upside2-md-master's `.venv`
  (Python 3.11.18); SciencePlots in `install_python_env.sh`. Fixed step 4's scalar-T IndexError and analysis.sh's
  env quoting.
* 12-24: ported Baxa's notebooks (they reproduce the paper) and moved the procedure into `fit_peptide` and helpers;
  step 0 equals the port to 4e-15. The simulation runs through the same procedure (step 4 floor 1/N_eff, step 5
  `simulate_cooperativity`, step 7 state `Upside`); constant-T runs at their own T.
* 12-24 to 12-26: midway comparison of 45 cases with null tests, and four new T-REMD runs (findings 5.10); the floor
  rule was corrected after DDM and implicit REMD exposed it.
* 12-25: RMSD filter in step 4 (findings 5.11); floor tolerance 1e-3; README usage guide; steps 2 and 3 take their
  ids from the environment.
* 12-26: README covers Upside only; the filter checked on the new REMD (no change); step 4's dead legacy fallback
  removed (TypeError without step 0 outputs). Notes merged here from `upside2-md-master_notes/`. The user pushed the
  analysis to master (840e5887). Merge into martini / martini-dev stopped at the dry run (conflicts, plan.md Phase
  60). Group-meeting deck: four slides on the changes, validated and rendered.
* 12-26 (later): resolved and merged master into `martini` and `martini-dev` locally (user: resolve and merge);
  tested against master on GlpG (findings 5.12); pushed to origin at the user's request. Slide 25 now states that one curve per peptide is
  the manuscript's procedure, with 247-258's two stages labelled.
* 12-26 (later): master's step 4/5 state-file bug fixed (`select_state_file`). Full `analysis.sh` run on midway3
  caslake (job 66025096, 31 min, exit 0) after fixing driver bugs it exposed (Slurm env quoting, `$0` under sbatch)
  and the cluster environment (findings 5.13). Matches the per-step results; step 4's `HXMS_method` default aligned
  with the README. Files: master `4.calc_D_uptake.py`, `5.analyze_D_uptake.py`, `helpers/function.py`,
  `analysis.sh`, `README.md` (uncommitted).
* 12-26 (later): user committed the full-run fixes to master (fdfceff2); merged into `martini`, `martini-dev`,
  `upside4` locally (plan.md Phase 60), tested with a fake `sbatch` and steps 4/5 on GlpG. Pushed at the user's request.

## 2026-12-28: TM4 reason aligned with the paper

* The ff3.0 paper attributes ff2.1's unphysical TM4 unwinding to the backbone Ramachandran potential that stayed
  outside ConDiv training. NDRD's coil statistics count only loop residues, so glycine's left-handed preference
  reflects loop placement and is applied by Upside to helical glycines. plan.md, findings.md, upside3.md and
  remote_jobs.md now use this attribution; the local temperature, H-bond and seed diagnostics remain as observations,
  not as the cause.
