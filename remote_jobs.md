# Remote jobs on midway2/midway3: status and handbook

**Snapshot 2027-01-01 20:10 CST** (Claude 5 CLI session, Mac Studio, took over Upside 4 M3b from Antigravity 19:22; Upside 4's two held-out `panel44` Stage A evaluations `66657428` and `66657658` COMPLETED exit 0 on `beagle3` by 19:55 and were scored and diagnosed on midway2 `broadwl` (`50504289-50504292`, all COMPLETED `0:0` by 20:04): the zero-init correction reaches TM 0.697 against `ff3.0`'s 0.704 on held-out domains (row upside4-m3b, `upside4/findings.md` 4.35), leaving `66644362` the one Upside 4 GPU job still running; Upside 4's M2a GPU check `66529085` ran on `beagle3` 20:46 to 21:03, COMPLETED exit 0, everything it tested passed, row retired to the finished lines; **M2b is done and its row retired to the finished lines** (every beagle3 job COMPLETED exit 0 with `gres/gpu` verified, `66540606` 01:48, `66541143` 05:10, `m2b_control` `66556508` 03:17, `m2b_ctl_mdc` `66565939` 08:18, and on midway2 `50500955`, `50501093`, `50501094`, `50501411`, `50501412`, `50501592`, `50501967`, `50501968`, `50502167-50502169` and `50502333` COMPLETED by 09:50); Upside 4's M2c GPU check `66618160` ran on `beagle3` 09:42 to 09:43, COMPLETED exit 0, `tests/device_v1.py` 0 failed on all 12 configs it tested, row retired to the finished lines; Upside 4's M3a is done and its row retired (`66627993`, `66627994`, `66631357` COMPLETED by 14:06; scoring on midway2 `50503064-50503067`, `50503081`, `50503103` COMPLETED by 14:19, after `50502988-50502991` were cancelled there 13:41 and resubmitted and `50503082` FAILED 14:11 on an atom-count assertion in `m2b_diagnose.py`), its M3b `66630041` `m3b_pilot12` RUNNING on `beagle3` from 11:52 (row upside4-m3b), M3a's GPU parity test `66627386` FAILED 11:19 on an unknown option `--gpu` and passed there on the next tries (`66627437`, `66627452`, by 11:20); the Upside 4 tree `/project/trsosnic/yinhan/upside4` carries the M2c build (`obj/upside` md5 `207e1553542d2d50a4572106ff27196c`, `obj/libupside.so` `9071fd403def76781dad350fb670fc4f`), with the M2a pair kept as `obj/upside.bak_m2a` and `obj/libupside.so.bak_m2a`; both sockets live, midway3's reopened 10:16; `pi-trsosnic` balance 503,315 SU of a 1,700,000 allocation (read 18:42 12-31); earlier upside4 jobs on midway2 (its `cgdm_pair` repair array `50497426_[0-3]`, submitted 02:05 12-31, all four COMPLETED `0:0` by 05:09, longest row 1:39:03, peak 10.7 G of 56 G, 93 of 93 shards; merged, gated and installed, row deleted; its `cgdm_pilot` pair `50496557_0` and `50496558_90` COMPLETED by 23:24 12-30); `/project` 1,066 G free (73%); `/beagle3` 680,326 inodes free; submitted about 14:00 12-30 by another session and not watched here: `glpgcal_s{1..4}_remd2` on beagle3 (`66421021`, `66421035`, `66421048`, `66421061`, all COMPLETED by 16:01; s1 went on to `remd14`, `66421022-66421034`, all COMPLETED by 14:31 12-31; at 16:36 12-31 that session queued s1 `remd15` to `remd24` (`66513928-66513937`) and s2 `remd3` to `remd14` (`66513938-66513956`), each chain one job at a time, about 1 h 53 min a job, `remd15` and `remd3` COMPLETED 18:31, s1 `remd16` COMPLETED 20:24, `remd17` COMPLETED 22:15, `remd18` COMPLETED 00:07 01-01, `remd19` COMPLETED 02:00, `remd20` 03:51, `remd21` 05:42, `remd22` 07:34, `remd23` 09:25 and `remd24`, the last, 11:17, so s1 is done; s2 `remd4` to `remd14` CANCELLED 19:11 from this account, not by the watch; s2 to s4 have nothing queued; its preparations `glpgcal_{79ALA,79HIS_S115T,79ALA_S115T}_prep` `50499965`, `50499967`, `50499968` on midway2 `broadwl`, all three COMPLETED (22:32, 22:41, 22:33), and from them `glpg_ff30cal_{79ALA,79HIS_S115T,79ALA_S115T}_remd1` to `remd20` (`66553616-66553718`, one A100 a chain, data in `upside3_validation/glpg_ff30cal_<name>/`) queued by that session 01:14 01-01, `remd1` to `remd7` COMPLETED by 14:19 and `remd8` RUNNING on each, about 1 h 52 min a job; its ff2.1 pair `glpgcal21_{79HIS,79ALA}_prep` `50500230`, `50500232` FAILED by 19:14, resubmitted there as `50500286`, `50500287`, COMPLETED 02:05 and 02:07 01-01, after `ff21_martini_tables` `66523254` COMPLETED on caslake 19:55; from them `glpg_ff21cal_{79HIS,79ALA}_remd1` `66558843`, `66558857` COMPLETED on beagle3 04:05, `remd2` and `remd3` by 07:48, `remd4` by 09:40, `remd5` by 11:31, `remd6` by 13:22 and `remd7` RUNNING on both), and on caslake `66422185` (glpG S115T test, COMPLETED 15:03 12-31) and, from another project, the `RH*` arrays of `/project/trsosnic/yinhanw/inv_rt2` (`66459027-66459033`, and `RHH35` `66485611`, resubmitted after `66459026` failed on a missing input file; all eight COMPLETED by 13:21 12-31) and, from 18:10 12-31, the `HPG_*`, `HPN_*` arrays and `HPNST_A` of `/project/trsosnic/yinhanw/inv_hp` (`66520018-66520049`, 16 cores a task; all COMPLETED, the last, `HPNST_A`, 00:33 01-01; a second set queued there from about 21:20: 16 `HPG_*` arrays, `HPN_HPNBP1-3`, `HPDE_*`, `HPNST_B` `66532494`, COMPLETED 13:13 01-01; its test `HPSMOKE_DE` `66532495_3` FAILED 21:25 and was resubmitted there as `66532784`, COMPLETED 22:34) and, from about 23:55 12-31, the `RT3_*` arrays of `/project/trsosnic/yinhanw/inv_rt3` (`66545205-66545222`, 12 tasks each; its first test `66544658` FAILED 23:50, the next, `66544979`, COMPLETED 23:54; all 60 tasks COMPLETED by 01:39 01-01) and, from about 02:07 01-01, the `LPG_*` arrays of `/project/trsosnic/yinhanw/inv_lp` (`66557177-66557225`; its test `66556797` FAILED 01:59, the next, `66557168`, COMPLETED 02:06; every task COMPLETED by 07:39) and, from about 11:00 01-01, `HPN_HPNA` (`66625974`) and new `RT3_*` arrays (`66625944`, `66627103`, `66627104`, `66627109`) from the same projects, none failed; **hdx-hi 2 RUNNING (ubq and its base run, doubled to 4.86M tu from 13:05 12-30), 3 COMPLETE (eehee0871m 07:32, eehee0871 10:18, both 12-28; EHEE_rd2_0005 11:02 12-31), and hdx-urea 3 COMPLETE (ubq_l50e 22:39, lambda_ya 22:54, both 12-29; tth_rnaseh 08:36 01-01); all six extracted and past the rho halves test; ubq at 2.43M tu missed it (.895, limit .9), so the user had both its runs doubled 12-30** on `beagle3-long-prio`, every one on its A100, every replica finite, KE/1.5kT 1.002-1.007, C-N bonds thermal (whole-chunk tails match a Gaussian); tth_rnaseh passes narrowly (rho .904, row hdx-urea); `#1` Boltz-2 and BioEmu2 done and scored; the upside4 jobs belong to another session: its 66077499 `u4_v3_eval` hit its 8 h wall 13:04 12-27, past 80 of 89 in `panel89_none`, no `panel89` json written). Previous snapshot 2026-12-24 18:50 CST: midway2 Slurm controller was DOWN about 02:12 to 08:18, UP again; hhh0012, hhh0518, hhh0062 and hhh0557 dropped out of the queue and were restarted 13:18; glpg-ff30cal done and read; exp-ff31 failed at its start 01:18, fixed and resubmitted 01:39 as 65778353, R from 13:06; 4 melts R on broadwl, tcal all COMPLETE and read 15:16, hdx-ferrari all 11 COMPLETE by 12-25 19:13, `/project` 564 G free at the end of a training minibatch, 193 G while its temporary configs exist; hourly watch now cron `cf77fa4f`. The 06:48 pass: status pass at the user's word 23:35 12-19, "check remote job status,
estimate complete time", then "run what you need to run": l2's extractions and read, and the membrane validation's new
arm and compare; both sockets live; from 09:55 the hourly watch, cron `dafffee4`, at the user's "keep connected and
monitor remote jobs" ("Handoff")). Every job of ours that ended 17:34 12-18
to 05:57 12-22 COMPLETED (sacct `-D`), except the first tcal read 50441152 (FAILED 13:06 12-19, repaired; row tcal),
another session's hdx-peng3 pack 50453750 (cancelled pending 10:53 12-21, run on the login node) and BioEmu2 a40 pilot
65664759 (FAILED 12:20 12-21, no devices; row hdx-ferrari),
the hdx_heeh submission 50444072 (cancelled unstarted 20:53), and l2's first four extractions 50444839-50444841 and
50445048, cancelled 02:03 12-20 for a wall too short for 2RN2 (resubmitted with 16 cores and 5 h; l2 README
"Operate"). Finished, each under "Finished runs" or §1b: the membrane model (training 08:00 12-19; validation
65563065 54 of 54 by 08:20 12-20, compare PASS; plan.md Phase 56), l2 (read 04:00 12-20, RNase HI unresolved;
plan.md Phase 55), the purge ("Retired trainings"), hdx-heeh (its npz in ff3paper `data/hdx_heeh/` 21:25), the
expanded set's download. Live: on midway2 broadwl the high-T tcal melts: HHH_rd3_0006, HEEH_rd4_0094 and HHH_rd1_0142 COMPLETE 00:59, 02:04 and
06:24 12-21 (final frames healthy); the other 4 finished chunk 6 at 05:37 12-22 (EHEE_rd2_0303 05:57), chunk 7 50458393-50458395 R from 05:47, 50458420 (EHEE_rd2_0303) R from 06:07; from 12-21 also row exp-ff31 (beagle3 GPU, ff3.1's training, PD), another session's; its test exp-gputest 65635188 was cancelled unstarted 12-21 for it, and its cis-cfg456 COMPLETED 12-21 (PASS, plan.md Phase 59). `submit_hi.sh plan` lists 0 broken chains; no `_hi` run.log has an
error line. Estimated ends (row tcal): 12-22 16:30 to 12-23 22:30. Balance 20,347 SU (04:00 12-20). `/project` 609 G free
(`df -h /project/trsosnic`, 04:00 12-20). Previous snapshot 17:34 12-18. Jobs run from `/home/yinhanw` (`hw-*`,
`cas-*`, `smoke-*`) belong to another project.

Paths: `$P` = `/project/trsosnic/yinhan/upside2-md-mdw2` (the Upside 2 ConDiv tree); `checks/`, `ff3_selection/`,
`popepopg_REMD_mdw2/` and the Upside 3 trees (§1b) under `/project/trsosnic/yinhan/`; `ff3_benchmark/` under
`/beagle3/trsosnic/yinhan/`; `upside3_validation/` on both (the 10-22 validation's `peng`, `peng_seeds`, `glpg` on
`/beagle3`; `peng_sc`, `peng_core` on `/project`). CPU work runs on midway2 broadwl unless the user names midway3
caslake (the membrane line, 12-18); never beagle3, whose nodes are GPU nodes (findings 10.91); midway3's login node may move or read files on `/project` and `/beagle3`. Since 10-07 midway2-login2's
`/project` can hang: route `/project` work through login1 (§8). §1 is live job state; §0, §1b, §2 and §5-§8 are the
handbook.

**Do not forget:**
- h is out of `f34_03`'s rule (user 12-19: our own test, not Jumper's or Peng's). The rule's unfolded-state test is
  now Peng's residual H-bond ratio at Tm, which `f34_03` passes (final, 12-23; plan.md Phases 53-54). The user adopted `f34_03` on 12-04; it is
  ff3.0 since 12-19.
- Peng chains draw a fresh seed per chunk only since 00:35 12-09 (`peng_sc/bench_run.py`) and 01:18 12-09
  (`peng_core/bench_run.py`, `denovo/denovo_run.py`; backups `.bak_preseed_20261209`); native arms and every earlier
  chunk ran `--seed 1`, replaying the first chunk's noise (findings 10.86, plan.md Known Errors). Say so beside any
  Peng table (`$C/README.md` "Corrections" for f34v).
- STOP files: every base glpG variant directory `popepopg_REMD_mdw2/glpG-RKRK-*/`, and `polygly/prod/` ("Finished runs").
- `/beagle3/trsosnic/yinhan/upside2-md/source.sh` still puts the deleted anaconda on `PATH` ("Disk").
- Boltz's `cache/mols` and `.venv` were restored on 2026-12-26 for the `hdx-urea` campaign (originals remain tarred in `cache/mols.tar` and `checks/disk_reclaim_20261102/boltz_venv.tar`).
- `upside3-train-memb` and `upside3-train-memb-smooth` are the membrane trees (12-16). Both link `parameters` to `upside3-train-core` and, from 12-17, `pyrt` and `.venv` to `upside3-train-gpu`'s portable runtime, so their `env.sh` works on midway2 and midway3: never rebuild, relocate or delete those from any of these trees. The membrane line runs on midway3 caslake (user 12-18, after a complaint about its CPU-only jobs on beagle3's GPU nodes; no CPU-only job goes to beagle3, findings 10.91): submit from midway3 with each run directory's `slurm.args`; every file stays on `/project`. `upside3-train-memb` has the voxel-score engine Peng trained on (rebuilt 18:48 12-16); `validation/` there holds the membrane validation's reference arm (Peng's model, finished 12-18). `upside3-train-memb-smooth` has the fixed-score engine (plan.md Phase 56 step 5; built 21:47 12-16); the training ran there (12-17 to 12-19) and its `validation/` holds the new arm and the compare (PASS 12-20). Both trees stay frozen.
- The hourly watch runs from 10:40 12-27 ("Handoff"). The condiv-f34 row's former hourly pass `scratchpad/f34_pass.sh` is not on the Mac Studio.

---

## Retired trainings (renamed 2026-12-19)

ff3.0 (tag `f34_03`, cluster `parameters/ff_3.4_03`; called ff3.4 before 2026-12-19) is the released force field, a
checkpoint of the training in `upside3-train-core/training/ff34` (row condiv-f34, Line 2). Cluster paths, tags, run,
job and Slurm names keep their spelling (`ff_3.4_03`, `f34_*`, `ff34`, `tcal_f3403_*`, `glpg_ff34_*`). The trainings
before it were renamed:

| name | called before 2026-12-19 | what it was |
|---|---|---|
| pre30 | ff3.0 (ff30_gdepth_dt009, `ff_3.0_gdepth`, the FF1-form `ff_3.0_trained`; `parameters/ff_3.0` before 12-19) | ff2.1 with glycine's Ramachandran map repaired (Sept-Oct 2026) |
| pre31 | ff3.1, ff3.1.1, ff3.2.1 (`ff_3.1_depth_data`, the merge of 10-26, the fixed-target `ff31_nativefix` of 10-31) | trained basin depths of every map |
| pre32 | ff3.2 (`ff32_pcd57`, `ff_3.2_p57_09`) | every term trained |
| pre33 | ff3.3 (`ff33_ramp57`, checkpoint `r33_19`; later `ff3x_u3p`, checkpoints `up_*`) | the DSE-ramp continuation of pre32, later the tight-prior Upside 3 run |
| pre3x | ff3x as a family | Upside 3 trainings before ff3.0: `ff3x_u3`, `ff3x_u3r` and `ff3x_u3p` on the engine before the singularity fix, and `ff3x_u3c`, prepared on the fixed engine and cancelled at its gate (11-30), whose inputs and relaxation visit ff3.0 reused |

Every `parameters/ff_3.0`, in the repo and in the nine cluster trees that have one (the five `$P` upside3 trees,
`upside2-md-mdw2`, `/beagle3` `upside3`, `upside3_gpu`, `upside2-md`), holds ff3.0 since 12-19: md5-checked copies of
`upside3_validation/parameters/ff_3.4_03` with a `SOURCE` line (user: "The ff3.0 should point to current deployed
(ff3.4) from now on"; log `checks/purge_pre30_20261219/ff30_replace.log`).

**Purge of the retired trainings (user 12-19: "we do not even need any of the pre 3.0 debug versions at all"; chose
"Delete, keep paper-cited" and lifted the 10-22 HDX hold).** Job **50443843** `purge_pre30` (broadwl, COMPLETED
19:53-19:59 12-19, no failures, nothing left): `checks/purge_pre30_20261219/{manifest.txt (807 paths, md5 eace0790), keep.txt, check.py, purge.sbatch,
dryrun.txt}`, 82.1 GB and 107,805 inodes: every pre30-pre3x parameter set (`ff_3.1` everywhere, gdepth, `ff_3.2_*`,
`ff_3.3_*` but `up_03`, `ff_bba_*`, `ff_sw_*`), `ff3_selection` params and runs of the retired tags, the pre30-pre3x
check dirs, `ff3x_u3p` but its visit, the `ff_3.1_depth_data` glpG sets and the pre30 HDX set (`glpG-RKRK-*.ff_3.0_gdepth*`,
`hdx_acc_flicker`, `hdx_ff30_*`, the gdepth part of `tm5_tm6_contacts`). Kept, cited by the ff3.0 paper:
`upside3_validation/parameters/ff_3.3_up_03`, `ff3_selection/{params,runs}/{sw03_sc,sw03_rama}`, `runs/up_03`,
`checks/{u3ref_20261123,swap_u3p_20261130,ff3x_u3c_20261130}`, `checks/ff3x_u3p_20261126` (less `test/`), the run dir
`ff3x_u3c` (ff3.0's run hard-links its inputs). Kept for the GPU trainer's D4/R1 links: `ff3x_u3p`'s
`relax_minibatch_00-07`, `upside_input`, `init_param` and its log. Readers repointed first (backups
`*.bak_pre_purge_20261219`, log `repoint.log`): 13 sbatch files to `training/env.sh`; pre33's `arm_common.py` copied
beside its readers in `ff34_20261130`, `u3ref_20261123`, `ff3x_u3p_20261126`, `ff3x_u3c_20261130`; the glpG template
now `checks/ff34_20261130/glpg_run_template.py`. Left pointing at purged paths (results kept, not rerun):
`u3ref_20261123/{read_t1.sbatch,submit_refs.sh}`, `submit_tm4_up.sh`, `submit_tm4_uc.sh`, `submit_ckpt_ur.sh`. Full
detail before the cleanup is in git history (last commit before 2026-12-19).

---

## Resume here, from any computer (rev. 2026-12-13)

### "continue jobs" or "continue monitoring": what a new session does, in order

Claude's memory does not travel between computers; what is needed is in this file, plan.md and findings.md (from
git) and on the cluster. If this computer's repo lacks the last session's uncommitted edits, read the handoff bundle's
`records/` ("Where things are") and tell the user.
1. **Read** the snapshot and §1 (each pass leaves its readouts there), then for the live lines plan.md Phases 53
   (with `ff30_fullval_todo.md` "Resume here"), 54, 55, 42 step 9 and Known Errors; findings §10 (cluster rules).
2. **Connect** to midway2 (§0; AGENTS.md "Cluster SSH"); midway3 only to move files or for GPU jobs. Check each socket
   first. If `scratchpad/mdw2_master.exp`, `mdw3_master.exp` and `~/.bin/ssh_mdw3` exist on this computer, run the
   expect script once (one Duo push each); otherwise ask the user to open the masters. The expect scripts carry the
   password and are never copied to the cluster.
3. **Take stock, read only.** On midway2 `squeue -u yinhanw` and `sacct -X -D -u yinhanw -S <the snapshot's last pass>` (`-D` lists a requeued job's earlier instances; without it a
   NODE_FAIL that Slurm requeued reads COMPLETED, findings 10.14);
   for each campaign `bash submit.sh plan` (in `checks/ff34_fullval_20261204/`, `upside3_validation/tcal/`,
   `upside3_validation/peng_sc/`), which lists broken chains without submitting. Tell the
   user what started, finished or failed since.
4. **Owed by hand:** each §1 row's next action (broken chains, the DONE tables, `tcal_fit.py`); record results
   where the row says.
5. **Find the owner** ("Handoff"): `cat` the cluster's `checks/r4_epochs/tm4_local/WATCH_STATUS.md`. If it names an
   owner whose last pass is under 2 h old, ask the user to confirm that session is closed before starting a watch.
6. **Take the jobs:** start the watch ("The watch") if the user asks for monitoring (since 12-04 the lines run without
   one and are checked by hand when asked), then rewrite `WATCH_STATUS.md` with this computer as owner.
7. **Open questions for the user.** Nothing blocks the running jobs. Not to be done without the user's word:
   - The ff3.0 release verdict: tcal's residual H-bond ratio passed 12-23 (Line 2). (Its `T_ref_K` and MARTINI
     tables are decided and built: plan.md Phase 54 step 9.)
   - The GPU trainer: no replication now, it waits for a production need (user 12-02; plan.md Phase 48 item 13).
   - Deletions: the large directories ("Disk"), the side-chain benchmark's run files (Line 1), and the 1b list.
   - The force field for the Upside 3 hybrid HDX (findings 3.15), and the DDM micelle route (plan.md Phase 31).
   - The large-protein de novo proposal (plan.md Phase 22).
   - The deferred HDX post-processing fixes (plan.md Known Errors; findings 5.5).
   - The BP validation deck for Tobin (§0c), unsent.
   - Upside 3 training terms (`upside3.md` 8.2; plan.md Phase 23 item 5): H1 done (findings 5.7); H2-H5 and the
     baselines of 8.3-8.4 run later (user 10-28: "record the plannings. We will run it later"). H2 was to read pre32's
     ubiquitin Peng arms; every pre32 Peng arm has since been deleted (11-08, 11-30; "Disk").

### Handoff: two computers, one owner (2026-10-26)

**Owner now: the Mac Studio, a Claude session from 10:40 12-27** (user "Continue monitoring the remote jobs"): hourly session cron `8c8e2dd5` (from 13:10 12-30), pass script
`scratchpad/watch/watch_pass.sh` (git-ignored; its replica check `live_check.py` is in the cluster's `hdx_hi/`). It is read only, but restarts
a broken hdx-hi or hdx-urea chain once (`submit_gpu.sh apply`) when the last frames are healthy, and (user 12-28) submits the
protection-state extraction of every finished run, whether or not its halves agree (`hdx_ps/submit_ps.sh apply`); it ends with its session. The watches of
12-20 to 12-24 (crons `02af7382`, `e43c3f97`) and Antigravity's of 12-26 to 10:29 12-27 have ended. Before it, the last watches were the ff3.0 training's cluster job `watch-f34` (ended as planned 12:13
12-04), the Mac Studio's cron `adcce952` (from 12:35 12-03) and a 30-min watcher of a 12-06 Mac session
(`ff34_watch.sh`, session-only, user 12-06 "keep connected to midway2 and monitor it"); the passes of 12-08 to 12-13
were status passes at the user's word with no cron.

**One owner at a time.** Another computer may open a session at any time; it must know what the owner does and not do
it a second time (two submitter crons race). After "Resume here" steps 1-4, `cat` `WATCH_STATUS.md` over the midway2
socket, then:
- **"Owner: none": take the jobs** (step 6). `~/watch_probe/` and `checks/` on the cluster hold the watch's tools.
- **An owner on another computer whose last pass is under 2 h old: stand by.** Start no watch and submit nothing;
  read-only status and answering the user are fine. Take over only on the user's word ("take over"). If its last pass
  is older, ask the user whether that session has stopped; do not assume it. Taking over: if the old session is still
  open the user has it run its stop steps; then open the midway2 socket (§0), start the watch and rewrite
  `WATCH_STATUS.md`.

**Owner's session restart.** Crons end with their session; the computer stays the owner, and the socket master
survives unless the computer restarts. The new session reads §1 and `WATCH_STATUS.md`, checks the socket (the expect
script once if dead), runs one pass for the time since the last, starts the watch again and rewrites `WATCH_STATUS.md`.

**The owner's stop steps** ("hand off", "stop", or the session closing): finish the pass in hand, update §1 and
`WATCH_STATUS.md` (owner: none), then CronDelete the watch and any submitter.

**Live status on the cluster:** `/project/trsosnic/yinhan/checks/r4_epochs/tm4_local/WATCH_STATUS.md`, rewritten at
every pass: owner, last pass, the newest step of each run, what is owed. This file reaches another computer only
through the user's commits, so `WATCH_STATUS.md` is the current word.

### Where things are

**What travels with git.** Tracked: `plan.md`, this file, `findings.md`, `progress.md`, `training/`, `src/`, `py/`,
`up.md`. Not in git (`.gitignore` has `*scratchpad*`): the `scratchpad/` tools,
`mdw2_master.exp` and `mdw3_master.exp` among them. Copies on the cluster:
- `/project/trsosnic/yinhan/checks/handoff_20261026/` (`README.txt`), the handoff bundle: `records/` (this file, plan.md,
  findings.md, progress.md, diffusion_dynamics.md; last recorded sync 14:22 11-18, older copies as
  `records.bak_<computer>_<date>`), the 10-26 to 10-29 working-tree patches, the 10-27 `cron_watch.txt`, the
  git-ignored readout tools (`scratchpad/`, with `boltz_hdx/addon/` and `hdx_term_20261028/`) and Claude's memory
  directories. The GPU line's bundle is `checks/handoff_gpu_20261031/`.
- `/project/trsosnic/yinhan/ff3_selection/`: the panel tools (`panel.py`, `panel.sbatch`, `submit_new.sh`, `slurm.args`).
- Under `checks/`: `r4_epochs/tm4_local/WATCH_STATUS.md` (the rest of `r4_epochs`, pre30's checkpoints and local TM4
  test, purged 12-19), `hbg_deploy_20261002` (the worked binary deploy; since the 12-19 purge only `deploy_hbg.sh` and
  `finish_hbg.sh`), `sc_table_20261010` (the side-chain/lipid table's
  deployment, findings 4.15; never rebuild martini.h5 in `$P`), `cov_fix_20261007`, `fz_init_20261007`,
  `dt009_init_20261006`, `r4val_20261005`, `broken_replica_20261006`,
  `gly_bioemu_map`, `ff31_deploy_20261009`, `tm1_hbmem_20261009`.
- On midway2, `~/watch_probe/`: `watch_mdw2.sh`, `stock.sh`, `steps.sh`, `logs.sh`, `final_frames.py`.

Claude's memory is per computer; the rules that matter are here and in findings §10. The cluster `training/` layout
rule is in §1b. The rotamer-BP validation figure and deck are in §0c.

### The watch

**One watch at a time.** A watch is a session cron: it dies with its session and expires after 7 days. It is read
only: it submits, resubmits, cancels and changes nothing, never reopens a socket, and reports to the user, except for
submissions the user names in advance, each made once at its trigger (11-04 "monitor and auto start jobs"; 11-23 and
11-26 one `submit_ckpt_*.sh EE` per epoch end). Each pass records what changed in §1 (never unchanged state), so the
newest §1 tells a new watch where the last stopped; after a record change it refreshes the bundle's `records/`. A
background event watcher of the same session (as `scratchpad/u3r_event_watch.sh`, 11-23: polls every 5 min, exits on
a queue change, an epoch end or an error line) lets events be handled within minutes, the cron being the hourly
fallback. Session pollers (`peng_sc/monitor/watch.sh`, `ff34_watch.sh`) stop at a broken chain, a new error line, a
missing collector or the DONE file, and are lost when their session ends.

**Starting the watch:** CronCreate hourly at `23 * * * *` with the prompt below, its owner in step 4 set to this
computer. **The probe's 80 minutes cover one pass**: when `WATCH_STATUS.md`'s last pass is older (a cron recreated, the
session busy), the pass also reads `sacct -X -u yinhanw -S <last pass>` (10-25: three skipped passes hid a NODE_FAIL
for 4 h).

**Hourly watch prompt** (the 10-27 prompt, bundle `cron_watch.txt` md5 `9969518a`, without its finished jobs; its probe
`~/watch_probe/watch_mdw2.sh`, md5 `cf834d4b`, reads the October lines' files, so the current lines are read through
their `submit.sh plan` and logs, §1):
"Hourly watch of midway2 (remote_jobs.md "The watch"). Job ids, logs and next actions are in remote_jobs.md §1.
READ ONLY: never submit, cancel, resubmit or change a job, never edit a cluster file other than WATCH_STATUS.md and
the handoff bundle's records/, never run mdw2_master.exp / mdw3_master.exp (each launch sends a Duo push). Always pass
-o BatchMode=yes and check a socket before each call. Run cluster Python from our own directories with python3 -I,
never from /tmp (findings 10.41).
1. Sockets: `ssh -o BatchMode=yes -S ~/.ssh/cm-mdw2.sock -O check yinhanw@midway2.rcc.uchicago.edu` (and cm-mdw3.sock
   with midway3 when midway3 jobs run). If one is dead, tell the user, skip that cluster, do not reconnect.
2. midway2: `squeue -u yinhanw`, and `sacct -X -n -P -u yinhanw -S <WATCH_STATUS.md's last pass> -o
   JobID,JobName,State,End,ExitCode`. Look for: a job that left the queue not COMPLETED (read its log tail); a chunk
   that COMPLETED without a resubmission id or a COMPLETE line; on COMPLETE, the arm's final frames (`source
   /beagle3/trsosnic/yinhan/upside2-md/env_shared.sh; export HDF5_USE_FILE_LOCKING=FALSE; nice python3 -I
   ~/watch_probe/final_frames.py <run dir>`: every coordinate finite, KE/1.5kT near 1.00); error lines in the newest
   REMD block logs; a DONE table (report it); /project/trsosnic under 200G free (and its soft quota, §1 "Disk").
3. midway3, when jobs run there: `ssh ... 'df -i /beagle3/trsosnic | tail -1; squeue -h -u yinhanw -o "%i %j %T %S
   %r"' < /dev/null`; report each job leaving the queue and IFree under 30000.
4. Record: when a job finished, failed or changed state, update remote_jobs.md §1 briefly (its row; snapshot time) and
   set the "Last pass" line of /project/trsosnic/yinhan/checks/r4_epochs/tm4_local/WATCH_STATUS.md (owner <this
   computer>). After a record change refresh the bundle's records/, first backing up `records/` as
   `records.bak_<computer>_<date>` if another computer passed since this one's last sync (findings 10.47): `rsync -a -e
   "ssh -o BatchMode=yes -S $HOME/.ssh/cm-mdw2.sock" remote_jobs.md plan.md findings.md progress.md
   diffusion_dynamics.md yinhanw@midway2.rcc.uchicago.edu:/project/trsosnic/yinhan/checks/handoff_20261026/records/`.
5. Reply: if nothing needs the user, one line (time; queue counts; disk). Otherwise a short report of what changed and
   what is owed. Name runs by what they are, with the tag in parentheses."

**Round-4 watch** (by-hand checks of a ConDiv training run that has no collector; `<run>` is its run directory):
1. **Socket** (§0): run the expect script once if it is dead, unless §1 records that the previous pass tried; still
   down, record it, notify once and stop. Never loop on connection attempts.
2. **Queue and logs.** `squeue -u yinhanw`; the newest link log for `WORKER_FAIL`, `Traceback`, `STOPPED`, `never
   started`. `submit_new.sh` submits each new epoch end's panel for the runs it lists, without asking (user 10-08).
   Benchmark and glpG logs: `bash ~/watch_probe/logs.sh | grep -v -E "done=[0-9]+ / target" | grep -v -E "^== .*errs
   0$|^\[remd\] chunk [0-9]+ steps"`; no output is clean.
   2b. **Disk:** `df -h /project/trsosnic` (and `mmlsquota`, "Disk"); record it when it moves by more than 100 G and
   tell the user before it falls under 200 G (10-11: it reached 88 G unnoticed).
   2c. **A job that left the queue:** `sacct -n -X -j <id> -o JobID,JobName%45,State,End,Elapsed,ExitCode` and its log
   tail. A benchmark chunk ends at its wall with `[bench] resubmitted: <id>`: check the new job carries the law
   (`scontrol show job <id> | grep -o "ExcNodeList=[^ ]*"`); on `[bench] COMPLETE`, its final frames. An Upside 2 glpG
   chain ends a block with `[remd] block complete` after `Submitted batch job <next>`: read the last
   `avg_kinetic_energy/1.5kT` line and the next job's `block k/5`. Record new ids in §1 and `WATCH_STATUS.md`.
3. **Every step finished since the last pass:** `python3 check_step.py <run> <epoch_xx_minibatch_yy>` with the run's
   `env.sh` under `ulimit -v 4000000` (every protein present); the KE scan `grep -m1 ^avg_kinetic_energy/1.5kT
   run_output/<step>/*.run.*.up.output`, flagging a maximum above 1.2 (findings 1.21); record the H-bond margin
   E_other - E_alpha (start +0.192), dhb, sheet mean, rot rms, step time, glycine alpha_L, and for depth runs dL - dR
   and `run_output/rama_rounds.txt`. A trained-H-bond run whose margin falls below +0.10: notify once and hold; nothing
   is cancelled without the user. **Steric check of depth runs** (user 10-10; findings 1.33): `nice python3
   /project/trsosnic/yinhan/checks/ff31_steric/steric_check.py <run> [<step>] > .../ff31_steric/<run>_<step>.txt` with
   the run's env (3 min, 360 MB); a `STERIC FLAG` (a coil map's or training residue's clash probability more than
   doubled against NDRD, the training residues' mean up by more than 10%, or free non-glycine beta' + pPII' above the
   run's steps 0-18): notify once with the table; the run keeps training.
4. **A panel or a gate.** A panel with 176 npz in `ff3_selection/runs/<tag>/`: `panel.py select aa domains runs
   ff21_released ff21_awh gdepth_start <tags>` with the run's env (70 s, 300 MB); panels whose `.up` files are deleted
   compare on folded fraction and Q by `checks/converge_20261020/paired_npz.py DOMAIN_DIR AA_DIR RUNS_ROOT TAG_A TAG_B
   [CSV]` (from `ff3_selection/` with `training/ff30_gly/env.sh`), never by `panel_compare.py`. A gate: at the target
   `train_chain.sbatch` cancels its queued successor and submits `after_training.sbatch`, which writes
   `gate_step<N>.txt`; not converged, one more epoch up to step 114, then "stopped for review"; notify either way. Two
   mdCATH panels: `cd ff3_selection && sbatch $(cat slurm.args) panel_compare.sbatch domains_mdcath aa_mdcath
   runs_mdcath <tag_a> <tag_b> mdcath_candidates/candidates_mdcath.csv`.
5. **Update §1 briefly and rewrite `WATCH_STATUS.md`**: owner, time, newest step of each run with its margin, anything
   owed.

---

## 0. Connect first (needs a Duo push on the user's phone)

Password + Duo is the only method. Key-based ssh is refused on both clusters (tested 2026-09-17 with a correct
`authorized_keys`, 600/700, and with `PubkeyAcceptedAlgorithms=+ssh-rsa`: the server advertises `publickey` but does
not honour it for this account). Do not try again; the inert key entry in midway2's `~/.ssh/authorized_keys` is
harmless.

**midway2** (training, panels, benchmark arms, all job submission):
```bash
expect /Users/yinhan/Documents/upside2-md/scratchpad/mdw2_master.exp    # USER MUST APPROVE DUO
```
By hand from a new computer: `ssh -M -S ~/.ssh/cm-mdw2.sock -o ControlPersist=8h -o ServerAliveInterval=30
yinhanw@midway2.rcc.uchicago.edu` (password and Duo). To let Claude open it unattended, copy
`scratchpad/mdw2_master.exp` over and put the line `set password "..."` in `~/.bin/ssh_mdw3`. If midway2 blocks or
throttles this IP, tunnel through midway3: it needs a live `~/.ssh/cm-mdw3.sock`, proxies through it
(`ProxyCommand=ssh -S cm-mdw3.sock -W`) and holds `~/.ssh/cm-mdw2.sock` only while the process runs, so start it in the
background:
```bash
expect /Users/yinhan/Documents/upside2-md/scratchpad/mdw2_via_mdw3.exp &   # USER MUST APPROVE DUO
```
`midway2.rcc.uchicago.edu` resolves to login1 (128.135.112.68) and login2 (.69). If the password is accepted but no
Duo menu follows (login1, 11-18 18:02), that login node is stuck: aim at the other by name with `-o
HostKeyAlias=midway2.rcc.uchicago.edu` (both carry that entry's ED25519 key, `SHA256:vZpzh/qL...`; without the alias
ssh stops at a host-key prompt). `scratchpad/mdw2_login2.exp` does this for login2: password from `~/.bin/ssh_mdw3`,
`-o PubkeyAuthentication=no -o IdentitiesOnly=yes -o NumberOfPasswordPrompts=1`, a hard stop on a second password
prompt, a host-key prompt or a missing Duo menu, a timestamp at each stage.

**midway3** (file moves and reads on `/project` and `/beagle3`, GPU jobs):
```bash
ssh -o BatchMode=yes -S ~/.ssh/cm-mdw3.sock -O check yinhanw@midway3.rcc.uchicago.edu   # alive?
expect /Users/yinhan/Documents/upside2-md/scratchpad/mdw3_master.exp    # if not: USER MUST APPROVE DUO
```

**Every routine call: check the socket first, and always pass `-o BatchMode=yes`.**
```bash
if ssh -o BatchMode=yes -S ~/.ssh/cm-mdw2.sock -O check yinhanw@midway2.rcc.uchicago.edu >/dev/null 2>&1; then
    ssh -o BatchMode=yes -S ~/.ssh/cm-mdw2.sock yinhanw@midway2.rcc.uchicago.edu '<cmd>'
else
    echo "master down - do NOT retry blindly; see throttle note"
fi
```
Why both (09-17, 09-19): on a dead master a plain `ssh -S sock host 'cmd'` falls back to a fresh connection, offers
keys, tries password auth twice and hits `Too many authentication failures`. `BatchMode=yes` alone protects only when
the socket file is gone; a stale socket file still falls through to a real attempt (`Permission denied
(publickey,...)`). A few of those and the host answers `Connection closed by 128.135.112.69 port 22`: the IP throttle,
after which the next expect launch spends a Duo push before it finds the block.

Rules that follow:
* **When throttled, stop.** It clears by itself in tens of minutes; wait at least 30 min before one retry. Meanwhile
  the way around is the midway3 tunnel (its own Duo approval).
* **Run the expect script at most once per attempt**, never more than once per tick of a monitoring loop. Each launch
  is a Duo push (sent twice by mistake 09-18).
* **Any automated credential send is one-shot.** On 09-18 `mdw2_hold.exp` re-sent a rejected password on every
  re-prompt (`exp_continue`) and spent the account's failed-attempt budget. Send the password once; treat a second
  prompt as a hard stop (`PASSWORD_REJECTED`); match `Permission denied` and `Too many authentication failures` and
  exit; pass `-o PubkeyAuthentication=no -o IdentitiesOnly=yes -o NumberOfPasswordPrompts=1`. An expect script has no
  dry run: `expect -n -c 'source ...'` still connects.
* **Minimise connections rather than trying to remove Duo.** The training chain insures itself (§8), so a status check
  every few hours is enough. No cluster-side monitor runs; `/project/trsosnic/yinhan/STATUS.md` is stale (09-27).
* **Recurring work on the cluster:** `scrontab` is disabled, `crontab` denied, and `pi-trsosnic` has no `cron`
  partition. Use a 1-core `broadwl` job of at most 36 h (7 days hits `QOSMaxWallDurationPerJobLimit`) that queues its
  successor at its start (`--dependency=afterany:$SLURM_JOB_ID`); one that resubmitted at the end of its loop overran
  the wall and died silently.
* **Idle, not laptop sleep, drops the master** (with `caffeinate -is` it still died after ~40 min; on 11-14 three times
  within an hour of idle, a dead master that passed `-O check` and then gave `Broken pipe`). `mdw2_master.exp` passes
  `ServerAliveInterval=30 ServerAliveCountMax=20 TCPKeepAlive=yes` since 11-14 23:41 (~10 min tolerance);
  `mdw3_master.exp` and `mdw2_via_mdw3.exp` still pass only `ControlPersist=8h`. For a master opened without them,
  `scratchpad/mdw2_keepalive.sh` (background) sends one `true` through the socket every 3 min with
  `ProxyCommand=false`, logs to `~/.ssh/mdw2_keepalive.log` and exits at the first failure, never reopening. When the
  socket keeps dropping, look first for our own load on the login node (`ps -u yinhanw --sort=-rss`, findings 10.6).
  **Never run anything heavy on a login node.**
* zsh does not word-split unquoted variables: `M2="ssh -S sock host"; $M2 'cmd'` prints nothing, which is not a
  connection failure. Write the `ssh` call out in full.
* `timeout` does not exist on this Mac; do not wrap `expect` in it.

**Paths.** `~/project` on midway2 links to `/project/trsosnic` (glpG data at `~/project/yinhan/popepopg_REMD_mdw2/`);
on midway3 to `/project/trsosnic/yinhan/` (yinhan, not yinhanw; `source ~/project/NP-1AO6/env.sh` before h5py work
there). `/project` is the same filesystem on both (`midway3_cap`), so files under `$P` read from midway3 without a
midway2 login. Only `squeue`/`sacct` need midway2: the clusters have separate controllers and accounting, and `sacct
--clusters=all` on midway3 does not see midway2 jobs. Python on midway2: `source /software/modules/init/bash && module
load python/3.9.18 hdf5/1.14.3+oneapi-2023.1 && export HDF5_USE_FILE_LOCKING=FALSE`. While login2's `/project` hangs,
run `/project` work as `... 'ssh -o BatchMode=yes midway2-login1 bash -s' < script.sh` (§8).

---

## 0a. `broadwl-lc` is empty but unusable: its nodes cannot see `/project` (2026-09-18)

Do not send work there, however idle it looks. Its nodes (`AvailableFeatures=lc,e5-2680v4,64GB,noib`) have no
InfiniBand, over which `/project` and `/beagle3` are served (a probe on `midway2-0213`: `PROJECT_MISSING`,
`PROJECT_NOT_WRITABLE`, `BEAGLE3_MISSING`); the same trap as `/cds3`. The failure is silent: a job whose `--output` is
on `/project` dies at once with `ExitCode 0:53`, `Elapsed 00:00:00` and no log. Related traps: `sinfo -F`'s "0 idle"
counts a part-filled `mix` node as allocated (use `sinfo -p <part> -o "%.8t %.6D %.10C"`); compute-node `/tmp` is
node-local (probe with `--output` under `$HOME`); a job_submit plugin silently rewrites `#SBATCH
--partition=broadwl-lc` to `broadwl` while command-line `-p` is honoured, so check `scontrol show job <id> | grep
Partition`.

---

## 0b. Shared Upside deployment on beagle3 (2026-09-09)

`/beagle3/trsosnic/yinhan/upside2-md` is the one Upside 2 tree and binary both clusters use (AGENTS.md "Shared Upside
Deployment"), deployed by rsync from `$P` (`src py obj parameters cmake example`, install scripts), without
`training/`. Benchmark output goes to `/beagle3`. A release writes `parameters/<ff>` in both trees. The old
FF1-form pre30 directories `ff_3.0_trained` / `ff_3.0_trained_rf` are referenced by no live script (09-28).

**Before deploying an Upside 3 engine (ledger A139 on) to either Upside 2 tree** (10-22; the cluster trees run
pre-audit binaries and their live hybrid files are written for them):
* From A160 a production `.up` needs `/input/hybrid_control@po4_z_hold_end_round` (burn-in round + 150), and a
  positions-only start no longer holds PO4 z; from A162 `preprod_protein_mode` is gone and every barostat attribute,
  the stage label and `/input/mass` are required. Live glpG chains finish on their own binary or are re-prepared.
* A191-A192 change every hybrid's model (DSSP backbone types; `parameters/ff_2.1/martini.h5`'s side-chain table
  rebuilt from martinize's mapping, md5 7496dd90): re-prepare hybrids from stage 0. From A222 a pulling config needs
  `MovingConst3D@step_initial`.
* ConDiv needs A150 (rama `set_param`). From D6 (10-22) the side-chain latent drops 86 dead `rotscalar` coordinates
  (31420 to 31334), so an older ConDiv checkpoint does not resume under the new `py/rotamer_parameter_estimation.py`:
  deploy only to a tree no running campaign reads, and start campaigns fresh. The trainers no longer import torch
  (A204).
* Deploy `py/upside_engine.py` and `obj/libupside.so` together (A197 changed the C API).
* The cluster CMake file changed (A205, A206; verified with GCC 16 on the Mac, not with midway2's GCC 10.1): check the
  link lines of an Upside 3 build on midway2.
* **`set_fast_math`, open:** the Upside 2 cluster binaries (`obj/upside`, `obj/libupside.so` in both trees) carry it.
  GCC before 13 links `crtfastmath.o` whenever `-ffast-math` is on the link line, `-shared` included, so loading the
  library sets flush-to-zero and denormals-are-zero in the whole Python process. The fix to measure: `-ffast-math` on
  compile lines only, with a regress compare. (The U1 builds of the Upside 3 trees are free of it, §1b.)

### Other Upside copies (inventory 2026-09-09)

| path | size | branch | disposition |
|---|---|---|---|
| `/project/trsosnic/yinhan/upside2-md-mdw2` | 8.3 G | martini-dev | the ConDiv training tree (`$P`) |
| `/beagle3/trsosnic/yinhan/upside2-md` | 6.4 G | martini-dev | the shared deployment |
| `/scratch/midway2/yinhanw/upside2-md-water-diff` | 13 G | water-diff | not on scratch 12-03; see below |
| `/scratch/midway2/yinhanw/upside2-md` | 176 M | master | keep |
| `/home/yinhanw/upside2-md` | 256 M | master | keep |

The Upside 3 trees are in §1b. **Not ours, never touch:** `/beagle3/trsosnic/upside2-md` and
`/project2/trsosnic/upside2-md` (bayhi), `/project2/trsosnic/software/upside2-md` (nffaruk), `/project2/trsosnic/pengxd/*`,
and copies under baxa, avmolina, ruofan, tobin, schwartznw, yiheng, zonganw, simoneritchey, amz and bayhi.
`upside2-md-water-diff` was the only deletion candidate: its source is safe (HEAD `c44a404` on `origin/water-diff`),
but 11 of its 13 GB was `example/16.MARTINI/outputs/water_T*`, water-diffusion output of 2025-10-30 that exists
nowhere else; it was left for the user, and the 12-03 inventory no longer finds it on scratch.

---

## 0c. Rotamer belief-propagation stopping-test bug (2026-09-26)

**The bug** (John Jumper via Tobin): `NodeHolder::max_deviation` in `src/rotamer.cpp` took `max(cur_belief -
old_belief, dev)` without an absolute value. Beliefs are rescaled so the dominant rotamer stays at 1, so an update that
only sharpens gives dev = 0 and the solver stops as converged. It dates from the original rotamer commit; ff2.1 and
ff30_basin were trained with it. **The fix**, `fabsf(...)` on line 279: `master` `288d1fec` (09-26), `martini-dev` by
PR #48 (`11044069`); both cluster trees installed by the pre30 gate 09-30 02:24:59 (`BPFIX_INSTALLED`, old binaries
`obj/*.bak_pre_bpfix_20260930-022459`).

**Static frames** (local, 10-02): 8 ConDiv proteins, ff2.1, 91 frames each, buggy and fixed library at tol 1e-3
against the fixed at 1e-6. The bug cuts the solve short in 338 of 728 frames
(46%), mostly by 2 iterations; |E - E_ref| median 7.5e-4 E_up (fixed 4.3e-4), max 0.157 (0.2 kT at T 0.80); RMS force
error / RMS force median 8.3e-5. ConDiv's contrastive rotamer gradient: bug - fix 1.05e-3 of its norm, 68x below the
sampling noise. Scope: ff2.1's parameters, rotamer pair group only. Conclusion given to the user: ff2.1 and pre30 do
not need retraining.

**Simulation validation for Tobin** (16 arms, 09-29; not yet reported to Tobin, the user's call): ff_2.1, native start,
14-replica REMD with the Peng protocol, proteinG / homeodomain / WWdomain / NTL9 x {bug, fix} x seeds {1, 2}, read as
bug minus fix against the seed spread (`bp_validation/analysis_20260929.txt`). Only WWdomain differs consistently (at
T 0.764-0.879 bug arms less native, Q lower by 0.02-0.04), suggestive at two seeds, its implied ddG ~200x the static
|dE| and unexplained; the 224 cells match the no-effect null (|z| > 2 in 41 against 41.1 expected). The fix costs 0-5%
in speed. Files in `/beagle3/trsosnic/yinhan/bp_validation`: `obj_bug/`, `obj_fix/`, `bp_run.py`, `bp.sbatch`,
`submit_all.sh`, logs `logs/<prot>_<build>_s<seed>_<jobid>.out`, `analyse_bp.py [protein ...]` (after `source
/beagle3/trsosnic/yinhan/upside2-md/env_shared.sh`; the run trajectories were deleted 11-04, `obs_*.npz` kept).
**Figure and deck (10-02, unsent):** `bp_validation/static/bp_validation.{png,pdf}` from `plot_bp.py` (red = bug,
blue = fix); the 2-slide `bp_validation_slides.pptx` from `scratchpad/bp_validation/make_slides.py` on the computer
that made it; `static/` holds the figure inputs, the static-frame harness and results (325 files): replot anywhere by
copying `static/` and running `python plot_bp.py` in it.

---

## 0d. midway2 node exclusions: one law (2026-10-08)

**The only midway2 node list is `/project/trsosnic/yinhan/slurm/midway2.args`** (user, 10-08):
`--partition=broadwl --exclude=midway2-[0003,0010-0011,0027,0033-0035,0037,0060,0080,0085,0088,0103,0116,0144,0151,0177,0261,0316-0328,0342-0345,0466]`.
Each node's record is in `README.md` beside it. Additions, each at the user's word, each checked with `--test-only`
(the wrapper refuses `-w` on the node and accepts a neighbour) and followed by `update_pending.sh`: 0088 (10-09), 0103
and 0116 (10-09), 0151 (10-13, two NODE_FAILs), 0316-0327 (11-02, every busy core held at 1.2 GHz), 0261 (11-06,
below), 0144 and 0177 (11-26, two NODE_FAILs each), 0328 (12-03, three runs at a third to a half of normal speed with
normal physics), 0466 (12-04, about half speed in four campaigns); backups `*.bak_pre_<node>_<date>`.
**midway2-0261**: three 1-CPU score jobs died there in their first second ("TMPDIR [/tmp/jobs/<id>] is not
writeable"); measured inside a job there, `groups` cannot name gids 1828826851 and 10365, so RCC's `env/rcc` module
init errors and `set -eo pipefail; source env_shared.sh` exits 1 (`score.sbatch` stops, `bench.sbatch`, without
`set -e`, runs on). The name-service fault is RCC's to fix; not reported to them.

Where it is read, always at submission time:
* Every midway2 `slurm.args` is a symlink to it; `train_chain.sbatch` reads `slurm.args` at every link, so a running
  chain takes a change at its next link; its gate, `validate_ff.sh`, `submit_new.sh` and `prod.sbatch` read it too.
* `popepopg_REMD_mdw2/submit_remd.sh` takes `$(cat <law>)`; every REMD block resubmits through it.
* `ff3_benchmark/bench.sbatch` and its copies (`peng_a241`, `peng_core`, ...): on midway2 a chunk resubmits with the law
  as read when the chunk started (`BENCH_RESUBMIT` built at the top), so a node added during a chunk reaches the chunk
  after next (seen 11-26); on caslake it carries its own partition and `--exclude`.
* `~/bin/sbatch` on midway2 (a link to `slurm/sbatch_wrapper`) comes first on PATH in login shells, ssh commands and
  jobs, so every other submission from a midway2 host gets the law's `--exclude`, overriding a script's own `#SBATCH
  --exclude`. sbatch keeps the last `--exclude` given, so a caller's own `--exclude`, or the real
  `/software/slurm-current-el7-x86_64/bin/sbatch` by path, is the deliberate way around it.
* Left alone: ff30_glyprobe's `slurm.args`, the caslake runs' files, and finished one-off scripts with static lists,
  which the wrapper overrides on midway2.

**Adding a node.** A node is excluded for its own record (a second failure on it), not for being near another; a group
event (many nodes in the same second) is not one node's record. Edit the one line of `midway2.args`, add the node's
row to `README.md`, then run `bash /project/trsosnic/yinhan/slurm/update_pending.sh` on a midway2 login node: it sets
every pending job's ExcNodeList to the new list. Running jobs keep their nodes. A new run's `slurm.args` is `ln -s
/project/trsosnic/yinhan/slurm/midway2.args slurm.args` (`cp -a` keeps the link; plain `cp` copies the text, which
then drifts). Before 10-08 the list was copied by hand into 13 `slurm.args` and a dozen static lines, and a queued
chain never saw a node added later. Checked 10-08 with `--test-only` and stubs (no test jobs): the law parses, the
refusal is the wrapper's (the real sbatch by path accepts an excluded node), every `slurm.args` resolves to the law,
`submit_remd.sh` and `bench.sbatch`'s resubmit pass it, and `update_pending.sh` keeps dependencies (squeue briefly
shows reason "None").

---

## 1. Current jobs

Snapshot **2026-12-20 08:25 CST** (header; this pass's readouts are in the rows). The 14:56 12-17 pass: `memb-regress-s` 50429452 COMPLETED 11:36 12-17 (4:17).
Its tree compare reads as the beagle3 gate's, 38 of 3,903 arrays differing, every one in `1rkl_channel` or the
`1rkl_surface` surface output. Its cross-platform compare (this pass; `regress.py compare` of each tree's midway2
record against its `beagle3/` record, then `xplat_rel.py` there for relative sizes): 308 arrays differ in each tree,
the same set in both, so the platform difference is not the score change. The 86 single-evaluation arrays differ by
at most 4.4e-7 of their scale (a few float32 ulps, the rotamer node the largest); the 222 trajectory arrays start
equal at frame 0 and their gap grows about tenfold a frame (chig `run0/pos` 0, 5e-7, 2e-5, 5e-4, 3e-3 A ...) to the
thermal size of a few A by frame 7, the chaotic growth of last-bit force differences. By the row's rule, last bits
only: the chain keeps running. Before it, 12-16: the matched TM4 runs cancelled pending and
replaced by the TM4 glycine-map test, submitted 15:00 (Line 2); the four membrane jobs (memb-relax 50427077,
memb-condiv 50427078, memb-regress 50427631, memb-sandbox-B 50427659) cancelled unstarted at the user's word;
`upside3-train-memb` re-synced with the Peng port and rebuilt 18:48, its regress record submitted 18:52 and the
validation's reference arm (memb-val peng) 21:33; the voxel sandbox step (50428332) cancelled unstarted 21:44 when the
training moved to the fixed-score engine; the fixed-score tree `upside3-train-memb-smooth` built 21:47, its regress
record and sandbox step submitted 21:48. After it, 12-17: the membrane line moved to beagle3 (user; plan.md Phase 56);
its broadwl sandbox step and validation arm were cancelled pending and resubmitted there at 08:21, and its regress
gate ran there (`memb-regress-b3` 65356425, COMPLETED 08:27 in `checks/memb_smooth_20261216/beagle3/`): 38 of 3,903
arrays differ, all the expected ones (row memb-regress-s), and `cat_pos_bb_cb` exists only in the voxel tree, whose
score reads its occluders from that node while the fixed score reads the CBs directly. The broadwl `memb-regress`
50428190 COMPLETED (4:34; `checks/memb_peng_20261216/`): 12 of 4,064 arrays differ, the channel `param_deriv` arrays of
`1rkl_channel` and `1rkl_channel_m0`, each longer by the added `coeff_inner` part; their `coeff` part is bitwise for cb
and within 2 ulp for hb (the Mac: hb bitwise, cb 1 ulp; fast-math reassociation, compiler-dependent), the inner part
finite, every other array bitwise, so the voxel tree's engine is cleared for the reference arm. The sandbox step
`memb-sandbox-s` 65356645 COMPLETED 10:31 (1:56:13): visits 4uuj 0:28:52, 1orq 1:25:15, 4y7j 1:55:58 on 8 cores
each; KE/1.5kT 1.009-1.012, CN_max 1.98-2.02 A, restrained RMSD 1.04-1.39 A (free 4.5-6.7), slab fractions native
0.91-0.96 and free 0.96-0.98, every Adam step finite with max |step| 0.02; the minibatch 6,968 s. The chain was built
and submitted from it (the training, under "Finished runs"). Finished and cancelled rows are deleted; their lessons are in §8 and the
line notes below. Every row runs on midway2 broadwl with the law (§0d) on the tear-fixed test tree `upside3-core`
(§1b) unless it says otherwise.

| JobID / where | what | state | next action |
|---|---|---|---|
| **upside4-m3b** (`beagle3`, `gres/gpu=1` verified at submission; configs/scoring on midway2 `broadwl`): `66675085` `m3b_s15_p44` (**RUNNING** on `beagle3`, `scontrol` shows `gres/gpu=1`, held-out `panel44` 4 seeds x 10k tu at `T=0.80` on `pilot12_map/final_tables` = Step 15, submitted 21:53, ETA ~00:12 CST 01-02); logs `m3b_build/logs/m3b_*_<id>.out`, data `m3b_build/runs/`, configs `m3b_build/configs/panel44_map_s15`; isolated binary `m3b_build/obj` (`upside` md5 `f7ec4bb6`, `libupside.so` `12b38124`) | Upside 4 M3b Stage A zero-init spline correction (`short/long/bb_sc` radial + `burial/D2b` + `D1` + `D2` + `D3`) ConDiv + L4 + N2 pilot training on `CG-DM + BB-SC` and held-out `panel44` evaluation (`upside4/findings.md` 4.35 the held-out result, 4.36 the training trace) | **1 GPU ACTIVE (21:55 01-01, Claude 5 CLI).** Training `66644362` **COMPLETED `0:0`** in 6:37:34, all 15 steps, `STAGE_A_DONE`: `gap` `+1.15 -> -8.73` by Step 04, a six-step plateau to Step 10, then `-20.30` at Step 13 (`rmsd` 2.26 A, best of the run) and a sampling bounce to `-12.06` at Step 14; `KE/1.5kT` 0.999-1.017, `CNmax` <= 2.08 A, 0 NaN throughout. Held-out `panel44` already measured for the two earlier checkpoints (`66657428`, `66657658` COMPLETED `0:0`; scored and diagnosed on `broadwl` as `50504289-50504292`, all COMPLETED `0:0`): **Step 5 TM 0.697** and `pilot12` 0.693 against M3a's 0.663 and `ff3.0`'s 0.704, parity with the trained force field (`-0.007`, p = 0.3) bought with compaction (`Rg/Rg_nat` 0.924 against 0.967, p = 1e-13). Step 15 configs built on `broadwl` (`50504461` COMPLETED `0:0`, 44/44) | Score `66675085` on midway2 `broadwl` when it finishes (`m2b_score.sbatch` and `m3b_diagnose.sbatch`, 14c/16G/45m, tag `map15_t080`), then compare Step 15 vs Step 5 (`map5_t080`, 0.697) vs `pilot12` (`p12_t080`, 0.693) vs M3a (`bbsc_t080`, 0.663) vs `ff3.0` (0.704). Step 15 is **not** assumed better: it fits the training objective better and is a 52% larger correction (`||dV_pair||` 30.28 against 18.16), which pull opposite ways on held-out domains. **Open for the user** (~2.3 h A40): the step-matched control `pilot12_map/step_009/tables` against `pilot12/final_tables`, the only run that would isolate the `1/N` MAP prior fix; its tables already exist |
| **hdx-hi** (`#3a`, **migrated to `beagle3` GPU** 12:45 12-26, 0 CPU SU): `66397911` `hdxhi_EHEE_rd2_0005` (**COMPLETE** at 4M tu, 11:02 12-31, exit 0), `66021533` `hdxhi_eehee0871` (**COMPLETE** at 2M tu, 10:18 12-28, exit 0), `66021534` `hdxhi_eehee0871m` (**COMPLETE** at 2M tu, 07:32 12-28, exit 0), `66417594` `hdxhi_ubq` (`beagle3-0018`, extension 2.43M to 4.86M tu, from 13:05 12-30, 20.8 k tu/h, chunk ends Sun 01-03 09:05 and resubmits, ETA Mon 01-04 10:00), `66417595` `hdxhi_ubq_base` (`beagle3-0006`, the 14-rung base run 0.800-0.940 extended 2.43M to 4.86M tu, from 13:06, 19.0 k tu/h, chunk ends Sun 01-03 09:06, ETA Mon 01-04 21:00); all verified `gres/gpu=1` (the extensions 13:05 12-30) on `beagle3-long-prio` (`hi_gpu.sbatch`, `submit_gpu.sh`, tear-fixed `upside3-train-gpu-core/obj/upside --gpu`, 92 h chunks / 95 h wall; chunk 1 `50474652-50474655` ran on `broadwl`, chunk 2 `50476128-50476131` cancelled cleanly with 100% HDF5 verified intact) | ff3.0 paper HDX high-$T$ unfolding extension (`#3a`): adds high-$T$ T-REMD rungs (`0.995-1.073` for the 3 designs, `0.940-1.074` for `ubq`, joining to existing base runs at their top rung) so all 4 unmelted ff3.0 HDX proteins reach full unfolding across the ladder. Copies bitwise-identical `input/<stem>.up` from each base run. `device_v1.py` parity passed 0/384 failed. Cluster dir `/project/trsosnic/yinhan/upside3_validation/hdx_hi/`, runs `runs/<name>_ff_3.4_03_hi`, logs `logs/hdxhi_<name>_<id>.out` | **2 RUNNING, 3 COMPLETE**, healthy at 11:39 12-31, 0 broken chains. **ubq EXTENDING** (user 12-30: "go with your recommended", both runs to 4.86M tu). Its 2.43M read: ended 11:45 12-30 (`66398032`, 11 replicas finite, KE/1.5kT 1.002-1.009, C-N 0.67-1.97 A); `halves.py` 0.86 / 0.32 folded at T 0.982, halves disagree. Extracted 12:35 (`50494266`, pack `50494267`; npz md5 71a71995, copied); joined to its base run **rho .895 at 273 K, below 0.9** (base alone .896; 3 of 24 amides censored in both). Residue 13 alone holds it down (opens in the second half only; rho .959 without it). With either run kept whole and the other halved rho is .974-.981, so the base run (14 rungs, 2.4M tu, `peng_core`) and the high-T run limit it together. The base extension runs in `runs/ubq_base_ff_3.4_03`, a byte copy of the `peng_core` run, which stays as the benchmark read it (its 7 chunks all ran `--seed 1`; energies of different chunks at equal times correlate at .045, structures do not). Handover checked: the GPU's first frame gives the last CPU frame's potential at every rung. At the shared rung T 0.940 the two runs disagree beyond noise, 28.0 against 28.4 H-bonds; the high-T run's CPU and GPU chunks agree (28.51, 28.40), so it is sampling, to be read again at 4.86M. The base run's first 107 new frames have a normal Rg (17 of 226 earlier windows as low; the low start was chance). **eehee0871 COMPLETE** 10:18 12-28 (`66021533`, 7.1 tu/s, 7 replicas finite, KE/1.5kT 1.003-1.006, last-frame Rg 9.7-25.4 A); `halves.py` 0.86 / 0.12 folded at T 1.008, halves disagree. Extracted 10:34 (`50482078`, pack `50482079`; npz md5 5336156f, copied); joined to its base run **rho .917, passes, no extension** (base alone .959; 6 of 20 amides censored, base 10). **eehee0871m COMPLETE** 07:32 12-28: 7 replicas finite, KE/1.5kT 1.003-1.005, C-N 0.66-1.94 A; `halves.py` on the whole run (19,585 frames) 0.84 / 0.12 folded at T 1.008, halves disagree. Extracted 09:56 12-28 (`50481874`, pack `50481875`, 7 core-minutes; npz md5 6a121826, copied to ff3paper `data/hdx/upside/`). The study's test, joined to its base run (ff3paper `scripts/hdx_ps/halves_rho.py`): **rho .958 between halves, passes 0.9, no extension** (base alone .948). **EHEE_rd2_0005 COMPLETE** at 4M tu 11:02 12-31 (`66397911`, 7.3 tu/s, 7 replicas finite, KE/1.5kT 1.003-1.005, C-N 0.67-1.99 A); `halves.py` 0.40 / 0.12 folded at T 1.022, halves disagree. Extracted 11:43 (`50498598`, pack `50498599`; npz md5 90d5760f, copied); joined to its base run **rho .931, passes, no extension** (base alone .891; 3 of 15 amides censored; .914 or above with any one amide left out; every MBAR fit converged, residual below 1e-12) | Monitor on midway3: `cd /project/trsosnic/yinhan/upside3_validation/hdx_hi && bash submit_gpu.sh plan` (if broken chain, `apply`). When each finishes (`COMPLETE` file in run dir): verify final frames (finite coords, `KE/1.5kT` near 1.0), extract its protection states, test its halves by the study's rule (rho of dG between halves, extend at < 0.9: ff3paper `scripts/hdx_ps/halves_rho.py <name>`, on the Mac after the extraction), join with base rungs in MBAR, for ubq wait for both runs, extract `ubq_hi` and `ubq_base` (the 2.43M npz is `hdx_ps/ubq_ff_3.4_03_hi_2430k.npz`), and join the new `ubq_base` npz in place of the base run; replacing the paper's tracked `ubq_ff_3.4_03.npz` is the user's decision; update unfolding counts and `ff3paper/scripts/hdx_compare.py` + `hdx_diagnostics.py`. **Extraction ready 12-27** (`upside3_validation/hdx_ps/`, README there; copies of ff3paper `scripts/hdx_ps/`; HDX configs of all 7 runs `CONFIG OK`, tested on slices): `python3 halves.py <name>`, then on midway2 `bash submit_ps.sh apply <name>` for every finished run, whether or not its halves agree (user 12-28; about 7 core-minutes for a 7-rung run); no extension without the user's word. |
| **hdx-urea** (`#1`): **Upside ff3.0** (**migrated to `beagle3` GPU** 12:45 12-26, 0 CPU SU; `melt_gpu.sbatch`, `submit_gpu.sh`, `upside3-train-gpu-core/obj/upside --gpu`, all verified `gres/gpu=1`, 92 h chunks / 95 h wall): `66021536` `hdxu_ubq_l50e` (**COMPLETE** at 2M tu, 22:39 12-29, exit 0), `66021537` `hdxu_lambda_ya` (**COMPLETE** at 2M tu, 22:54 12-29, exit 0), `66401275` `hdxu_tth_rnaseh` (**COMPLETE** at 2M tu, 08:36 01-01, exit 0; `beagle3-0007`, 18 rep, resubmitted 09:29 12-30 by `66021538`; chunk 1 `50474734-36` ran on `broadwl`, chunk 2 `50476523-25` cancelled cleanly with 100% HDF5 intact). **Boltz-2** (`65982878-65982892`): 9/9 COMPLETED. **BioEmu2** (`65983562-65983599`): 15/15 COMPLETED. Extraction `50476903` `hdxu_ps_gen` COMPLETED (06m36s, `broadwl`); synced & scored locally (`ff3paper/data/hdx_urea_gen.{txt,json}`) | ff3.0 paper expanded experimental denaturant $m$-value (opening-cooperativity) test (`#1`): 3 new proteins with published site-resolved $(\Delta G, m)$ tables (`ff3paper/data/hdx/ref/{ubq_l50e,lambda_ya,tth_rnaseh}_experiment.csv`: Zheng & Sosnick 2010 `PMC2838964`, Yu et al. 2016 `PMC4855600`, Hollien & Marqusee 1999 `PMC24123`), raising the $m$-value panel from 3 to 6 proteins. `device_v1.py` CPU/GPU parity passed 0/384 failed on all 3 configs. Cluster dir `/project/trsosnic/yinhan/upside3_validation/hdx_urea/`, runs `runs/<name>_ff_3.4_03`, logs `logs/hdxu_<name>_<id>.out` | **Upside GPU**: **3 COMPLETE**, 0 broken chains. **ubq_l50e COMPLETE** 22:39 12-29 (`66021536`, 16 replicas finite, KE/1.5kT 1.004-1.006, C-N 0.67-2.04 A); `halves.py` largest folded difference 0.16, halves disagree. Extracted 23:06 (`50490012`, pack `50490013`; npz md5 4b9c26ae, copied); **rho .930 between halves at 277 K, passes 0.9, no extension** (0 of 25 amides censored). **lambda_ya COMPLETE** 22:54 12-29 (`66021537`, 18 replicas finite, KE/1.5kT 1.004-1.006, C-N 0.70-1.95 A); `halves.py` 0.13, halves agree. Extracted 23:06 (`50490014`, pack `50490015`; npz md5 0e492e43, copied); **rho .975 at 298 K, passes, no extension** (0 of 26 censored). **tth_rnaseh COMPLETE** 08:36 01-01 (`66401275`, 18 replicas finite, KE/1.5kT 1.004-1.007, C-N 0.70-1.94 A); `halves.py` 0.70, halves disagree: the hot rungs unfolded once from the folded start and no replica refolded. Extracted 08:46 01-01 (`50502439`, pack `50502440`; npz md5 74a45329, copied); **rho .904 between halves at 298 K, passes 0.9 narrowly, no extension** (14 of 43 amides censored; .904 over the 21 resolved in both halves; leave-one-out .896 to .920; quarters 2 to 4 agree at .915 to .954, quarter 1 with them at .822 to .871; MBAR residuals below 1e-12). The unfolded rungs do not enter the dG: rungs 0 to 12 alone give the same values within 0.02 kcal/mol. Its melting transition is not at equilibrium, so read no Tm or global stability from this run. Residue numbering of all three checked against the experiment tables. **Boltz-2 & BioEmu2**: **24/24 COMPLETED, EXTRACTED & SCORED** (`ff3paper/data/hdx_urea_gen.{txt,json}`) | All three extracted and tested; nothing left to run. Next: add the Upside row of tth_rnaseh to `ff3paper/scripts/hdx_urea_score.py`, and integrate the 6-protein $m$-value table into `ff3paper/main.tex` & `si.tex` |
| **tcal**: 50397757-50397782 `tcal_{f3403,ff21}_<design>` (submitted 20:42 12-10 by `upside3_validation/tcal/submit.sh apply`), all COMPLETE 07:03 12-19; **high-T rungs** 50441466-50441472 `tcal_f3403_<design>_hi` (14:01 12-19, `submit_hi.sh apply`); ids in `submitted.log`; runner `tcal_run.py` `8ec37ba9` (was `06a34f75`; adds the optional ladder argument) at `--log-level detailed` | Peng's temperature calibration of `f34_03` and ff2.1 (plan.md Phase 54; user 12-10 "do it for our ff3.4", "f34_03 + ff2.1", "Peng's FF2 lengths"; README, readout fixed before any result): 13 Rocklin designs x 2, 14-replica T-REMD on the FF2 ladder 0.800-0.995 for Table S3's FF2 time (4-12 M tu), 12 h chunks resubmitting under the same name, a fresh seed per chunk; runs `tcal/runs/<design>_<ff>[_hi]`, logs `tcal/logs/<design>_<ff>[_hi]_<id>.out`. Coverage reruns (README "Coverage reruns", user 12-19 "repair the temperature calibration", high-T rungs only): f34_03 melts 7 designs above the ladder (EEHEE_rd3_1049, EHEE_rd1_0407, EHEE_rd2_0303, HEEH_rd4_0094, HHH_rd1_0142, HHH_rd3_0006, HHH_rd3_0008), each rerun as a 7-replica T-REMD on 0.995-1.073 at its Table S3 time, 7 CPUs, joined to the first run's rungs | 16:23 12-22: EHEE_rd1_0407, HHH_rd3_0008 and EEHEE_rd3_1049 ended their chunks 16:17-16:18 (all replicas finite, KE/1.5kT 1.002-1.005) and resubmitted as 50460583, 50460584, 50460586 (R from 16:26); EHEE_rd2_0303 ended its chunk 16:37 (KE/1.5kT 1.003-1.006) and resubmitted as 50460677 (R from 19:28, 440 k tu left). EEHEE_rd3_1049 COMPLETE 19:24 (50460586 exit 0; 7 replicas finite, KE/1.5kT 1.002-1.007), and EHEE_rd1_0407 COMPLETE 21:35 (50460583 exit 0; KE/1.5kT 1.003-1.006), EHEE_rd2_0303 COMPLETE 00:23 12-23 (50460677 exit 0; 7 replicas finite, KE/1.5kT 1.002-1.007), so 6 of 7 are COMPLETE; HHH_rd3_0008 left: chunk ended 02:57 12-23 at 10.50 of 12 M tu (7 replicas finite, KE/1.5kT 0.997-1.005), 50463573 R from 02:57, one more restart, about 14:50 12-23 plus its queue wait. 06:48 12-22: COMPLETE, with final frames healthy (`~/watch_probe/final_frames.py`: every coordinate finite on all 7 replicas): HHH_rd3_0006 00:59:59 (50450470 exit 0; KE/1.5kT 1.002-1.006, last-frame Rg 13.3-23.0 A), HEEH_rd4_0094 02:04:25 (50450471 exit 0; KE/1.5kT 1.002-1.006, Rg 15.3-23.8 A) and HHH_rd1_0142 06:24:05 (50450474 exit 0; KE/1.5kT 1.002-1.004, Rg 13.5-28.0 A), each at 4,000,000 tu. Chunk 6 of the other 4 COMPLETED 05:37 12-22 (EHEE_rd2_0303 05:57), every exit 0, final KE/1.5kT 1.002-1.006; the chains resubmitted themselves: chunk 7 50458394, 50458395, 50458393 (EEHEE_rd3_1049, EHEE_rd1_0407, HHH_rd3_0008) R from 05:47, 50458420 (EHEE_rd2_0303) R from 06:07. `submit_hi.sh plan` 0 melts, no error line. Done of target at the running chunk's start (M tu), with the gains of the finished chunks: EEHEE_rd3_1049 6.69 of 8 (1.10, 1.14, 1.03, 1.03, 1.26, 1.13), EHEE_rd1_0407 6.20 of 7.85 (0.73, 1.03, 1.11, 1.12, 1.10, 1.11), EHEE_rd2_0303 6.60 of 8 (0.93, 0.96, 1.25, 1.42, 1.09, 0.96), HHH_rd3_0008 7.84 of 12 (1.26, 1.32, 1.31, 1.32, 1.31, 1.32). Chunks run 10.5 h; the first run's queue waits between chunks had a median of 12 min, mean about 2 h with one 15 h wait (12-16 night); chunks 3-7 waited 1-30 min (chunk 7 9-10 min). Estimated COMPLETE, at the fastest to the slowest measured gain, with a 0.5-2 h wait before each later chunk: EHEE_rd2_0303 12-22 16:30 to 12-23 00:00 (1.40 M to go, within its best chunk only); EEHEE_rd3_1049 12-22 17:10 to 21:10 (it needs 1.31 M, just over its best chunk); EHEE_rd1_0407 12-22 21:50 to 12-23 09:40; HHH_rd3_0008 12-23 16:20 to 22:30. The last is HHH_rd3_0008. Interim read 50441713 COMPLETED 14:21 (`tcal_result.txt`: 6 of 13 designs covered under both; f34_03 - ff2.1 in r +0.026 [-0.048, +0.100], interim pass) and selftest 50441714 COMPLETED 14:15. 14:10 12-19 (Mac Studio, ff3_paper session): the first read (`tcal_fit.sbatch` 50441152) crashed in the H-bond ratio on the uncovered melts; `tcal_fit.py` repaired (backups `*.bak_pre_hi_20261219`; Mac selftest passes, numbers as the README's). ff2.1 covers all 13: c 0.680 [0.670, 0.687] Rg, 0.682 [0.672, 0.690] H-bonds, 298 K at T 0.872 / 0.869 (`diag_20261219/calib_50441165.out`). The 7 `_hi` melts R from 14:01, configs identical to the first run's apart from path strings, Upside invoked on 0.995-1.073. | at each check, a broken `_hi` chain: `bash submit_hi.sh plan`, then `apply`. **DONE 15:16 12-23:** all 7 `_hi` COMPLETE (HHH_rd3_0008 15:06), final read 50466912 (submitted by the ff3paper session): ff3.0 298 K at T_up 0.926 (Rg), ff2.1 0.872, the ratio's VERDICT final, f34_03 passes; recorded in plan.md Phases 53-54, `upside3.md` 6.3, findings 11b. Left, ff3paper session's: the paper's Methods sentence and the rerun of its HEEH_rd4_0097 HDX MBAR step (ff3paper `scripts/hdx_heeh.py` on `data/hdx_heeh/`, packed by hdx-heeh 50444074/50444077 in `tcal/hdx/`, COMPLETED 21:24 12-19) |
| **hdx-peng3**: ubiquitin 50453749 `hdx3_ps_ubq` (array 0-27, one core each) and 50453750 `hdx3_pack_ubq` (afterok); EHEE melts 50453751 `hdx3_ff21_EHEE_rd2_0005` and 50453752 `hdx3_f3403_EHEE_rd2_0005` (12 h chunks resubmitting under the same name), all submitted 10:28 12-21 from `upside3_validation/hdx_peng3/` (README there; scripts are copies of ff3paper `scripts/hdx_peng3/`; ids in `submitted.log`) | ff3.0 paper HDX on Peng's three proteins (ff3paper plan.md HDX step 4; user 12-21): ubiquitin protection states from the paper's `peng_core/runs/ubiquitin_native_*` arms (read only); EHEE_rd2_0005 14-replica melts, tcal protocol, FF2 ladder, 4 M tu, about 830 SU each (balance 18,783 SU 10:25 12-21), runs `hdx_peng3/runs/EHEE_rd2_0005_<ff>`, kept out of `tcal/` | **Both melts COMPLETE at 4 M tu** (ff2.1 21:04, KE/1.5kT 1.002-1.006; ff3.0 22:20, 1.003-1.007; all finite), ff3.0 packed 22:22; the read belongs to the ff3paper session. 16:50 12-23: both chunks ended 16:28 (14 replicas finite each, KE/1.5kT 0.996-1.016 ff2.1, 1.002-1.010 ff3.0), resubmitted as 50467409 (ff2.1, 3.68 of 4 M tu, about 21:05) and 50467410 (ff3.0, 3.60, about 22:20). 06:23 12-23: both chunks ended 05:58 (14 replicas finite each, KE/1.5kT 1.001-1.015 ff2.1, 0.994-1.016 ff3.0), resubmitted as 50463902 (ff2.1, 2.93 of 4 M tu at its start, about 21:00) and 50463901 (ff3.0, 2.88 of 4 M tu, about 22:10). 18:23 12-22: ff2.1 chunk 50458588 ended 18:17 (14 replicas finite, KE/1.5kT 1.002-1.006), resubmitted as 50461722 (R from 19:28, 2.19 of 4 M tu at its start); ff3.0 chunk 50458600 ended 18:57 (14 replicas finite, KE/1.5kT 1.004-1.006), resubmitted as 50461842 (R from 19:28, 2.16 of 4 M tu at its start). 11:24 12-22: both EHEE melts R on chunk 3, 50458588 (ff2.1, 1.45 of 4 M tu at its 07:46 start) and 50458600 (ff3.0, 1.44 M at 08:26), about 0.73 M a chunk; every replica finite, KE/1.5kT 1.001-1.009; estimated COMPLETE late 12-23. 10:55 12-21: ubiquitin DONE (array COMPLETED, 28 rungs of 24,286 frames; pack 50453750 cancelled pending and run on the login node, `logs/pack_ubq_login.out`, `HDX PACK DONE`; `ubq_<ff>.npz` md5 91b39494 / 50bc1420, copied to ff3paper `data/hdx/upside/`). | EHEE: a broken chain, `bash submit_ehee.sh plan` then `apply`; when both are COMPLETE, README steps 1-3 with `EHEE_rd2_0005`, copy the npz to ff3paper `data/hdx/upside/`, rerun `scripts/hdx_compare.py` |
| **hdx-ferrari**: 50454963-50454973 `hdxf_<name>` (11 ff3.0 melts, 12 h chunks resubmitting), submitted 11:55 12-21 from `upside3_validation/hdx_ferrari/` (README there; scripts are copies of ff3paper `scripts/hdx_ferrari/`; ids in `submitted.log`) | ff3.0 paper, 14-protein HDX (ff3paper plan.md HDX step 5; user 12-21): ff3.0 14-replica melts of Ferrari et al.'s 11 HDX-NMR domains, EHEE protocol, FF2 ladder 0.800-0.995, 2 M tu (4 M if a domain's halves rank at rho < 0.9), start = Boltz-2 `model_0`, about 830 SU each | **Restarted 13:18 12-24 at the user's word ("run the HDX"), all four R:** hhh0012 50470278 (from 2.52 of 4 M tu, about 19:30 12-25), hhh0062 50470279 (3.04, about 09:00), hhh0518 50470280 (2.64, about 12:00), hhh0557 50470281 (2.93, about 13:30), plus any wait between chunks. They had dropped out when midway2's Slurm controller was down (02:12 to 08:18 12-24): healthy chunks (KE/1.5kT 1.003-1.008) that could not resubmit; `sacct`'s 08:18 end and TIMEOUT for them are the controller's return (logs end 02:14, 02:14, 02:55, 07:01), about 260 core-hours too many. 16:50 12-23: lysm1380 COMPLETE at 4 M tu 16:10 (14 replicas finite, KE/1.5kT 1.002-1.006), packed 16:13 (50467189). hhh0062 ended a chunk 16:23 at 2.52 of 4 M tu (0.998-1.015), resubmitted as 50467304. 15:55 12-23: with 298 K now at T_up 0.926, hhh0012's and hhh0518's halves rank at rho .877 and .897, so the ff3paper session extended both to 4 M tu (50467062, 50467063, R from 15:41, about 08:00 12-25). 12:04 12-23: lysm1380 ended a chunk 11:54 at 3.66 of 4 M tu (14 replicas finite, KE/1.5kT 0.990-1.019), resubmitted as 50466161, R, about 16:10. 10:23 12-23: hhh0557 reached 2 M tu 09:29 (last chunk 14 replicas finite, KE/1.5kT 1.001-1.009), its halves rank at rho .890, so the ff3paper session extended it to 4 M tu (50465256, then 50467933 from 20:29 12-23 at 2.47 M, about 07:00 12-25; hhh0062 about 23:00 12-24). 07:23 12-23: hhh0557 ended a chunk 06:59 at 1.89 of 2 M tu (14 replicas finite, KE/1.5kT 0.992-1.014), resubmitted as 50464304, R, about 09:30. 06:23 12-23: hhh0062 reached 2 M tu 05:23 (14 replicas finite, KE/1.5kT 0.995-1.013), its halves rank at rho .632, so the ff3paper session extended it to 4 M tu (50463899, R from 05:53, about 22:00 12-24). 05:23 12-23: hhh0012 melt COMPLETE 05:00 (14 replicas finite, KE/1.5kT 1.003-1.007), extracted and packed (50463805 COMPLETED 05:05). 02:23 12-23: lysm1380 ended a chunk 01:23 at 2.83 of 4 M tu (14 replicas finite, KE/1.5kT 0.999-1.012), resubmitted as 50463184, R from 01:24. 22:23 12-22: hhh0518 COMPLETE 21:49 (KE/1.5kT 1.002-1.010) and hhh0518m COMPLETE 22:19 (1.003-1.008), all replicas finite. 20:23 12-22: eehee0871 COMPLETE 19:24 and eehee0642 COMPLETE 19:44 (14 replicas each finite, KE/1.5kT 1.005-1.008), extracted and packed (50462080, 50462081; 50462111, 50462112; all COMPLETED); chunks ended healthy and resubmitted: hhh0012 50462114 R, hhh0518 50462188 R (92 k tu left), hhh0518m 50462189, hhh0062 50462190 and hhh0557 50462212 (previous chunk ended 20:27, KE/1.5kT 0.998-1.013) all R from 20:28. 18:23 12-22: eehee0871m melt COMPLETE 18:22 (14 replicas finite, KE/1.5kT 1.004-1.007), extraction 50461778 and pack 50461779 COMPLETED 18:48. 16:23 12-22: lysm0873 melt COMPLETE 16:06 (14 replicas finite, KE/1.5kT 1.002-1.006), extraction 50460515 and pack 50460516 (ff3paper session) COMPLETED 16:27. 15:23 12-22: lysm1380 reached 2 M tu 14:24 (14 replicas finite, KE/1.5kT 0.996-1.008), extracted 50460117 and packed 50460118, then extended to 4 M tu by the ff3paper session under the half-run rule (50460170 R from 14:53). 14:23 12-22: lysm3314 melt COMPLETE 13:52 (14 replicas finite, KE/1.5kT 1.002-1.006); its extraction 50459849 (14 of 14) and pack 50459863 COMPLETED 14:05, submitted 13:58 outside the watch, `lysm3314_ff_3.4_03.npz` written; other 10 melts R. 11:24 12-22: all 11 melts R on chunk 3 (50459092, 50459093, 50459113, 50459114, 50459125-50459127, 50459162, 50459163, 50459165, 50459166), 0.94-1.70 of 2 M tu at its start; every replica finite, KE/1.5kT 0.998-1.012; estimated COMPLETE from 14:00 12-22 (lysm3314) to about midday 12-23 (hhh0557). BioEmu2: venv rebuilt 12:16 (`reinstall_venv.sh`, INSTALL_DONE, torch 2.13.0+cu126), `prep.py` DONE 12:18 (14 inputs; MSAs for all 11); a40 pilot 65664759 FAILED (no devices), a100 pilot 65664800 COMPLETED 12:44 (eehee0642 10^3, 678 s, A100-40GB); 55 jobs 65665815-65665870 (5 x 10^4 per domain, seeds 1000-1400, out `runs_ferrari_bioemu2/`, ledger `submitted_bioemu2.txt`), all COMPLETED by 22:15 12-21 | per domain, after its melt COMPLETES: README steps 1-3 (`hdx_config.py`, `ps_array.sbatch --array=0-13`, `pack.sbatch`), copy the npz to ff3paper `data/hdx/upside/`, rerun `hdx_compare.py`; after prep: 10^3 pilot, then 5 x 10^4 samples a domain |
| **memb-tear** 65428200 (COMPLETED 11:55, 1:12:02) and **memb-tear-fine** 65431579 (COMPLETED 12:17, 1:15; `fine.sbatch`, `fine_analysis.py`: the first 20 tu at 0.09 tu a frame (0.1 rounds to 3 rounds of 3 inner steps), in `fine/`) on midway3 caslake, submitted 10:43 and 12:00 12-18 from midway3 in `/project/trsosnic/yinhan/checks/memb_tear_20261218/` (`tear.sbatch`) | The debug of 5h36's peptide C-N of 3.72 A at memb-condiv step 9 (user 12-18: "run the debug"): `rerun_visit.py` reruns that visit as the worker ran it (`trainer.py` md5-equal to the run's `ConDivMembrane.py`; state from `epoch_02_minibatch_02/checkpoint.pkl`, tables `epoch_03_minibatch_00/visit_membrane.h5`) with its seed 317926850 on the platform it ran on, and keeps the 8 trajectories (`5h36.run.<r>.up`); `analyse_tear.py` checks that the per-frame log lines equal the original's, then locates the longest C-N and prints node energies and forces over the frames around it. Log `memb-tear_<id>.out`, `rerun.log`, `analysis.txt`, `tear_summary.npz` there; writes nothing in the run directory | Done 12-18; findings 3.18. The visit reran exactly (1,608 of 1,608 log lines). Native non-proline cis peptides (5h36: Q83-S84, R146-E147 per chain) start 174 deg from `Spring_omega`'s trans minimum; the flip heats the backbone, C471-N472-CA472 straightens to 179.2 deg, and the omega and phi springs' 1/sin(angle) gradients reach 5,115 E_up/A (the angle spring, harmonic in cos, gives no force at 180). The bond then swings 0.4-8 A with KE/1.5kT 1.8-3.1, the one exploding configuration riding the exchanges up replicas 1-4 for at least 20 tu; the original visit caught it at replica 2, t = 9.99. Reach: 5 of 45 training proteins (18 bonds), 9 of 54 validation proteins (17 bonds) | Decided 12-21 (plan.md Phase 59): a FASTA `*` holds such bonds cis, in the expanded set and new preparations; the membrane inputs keep their old FASTA files. The 8 full trajectories (176 M) and `fine/` can go at the user's word |
| **condiv-f34** 50329068 (the ff3.0 training chain) and **watch-f34** 50350115: no job runs | the ff3.0 training: ff2.1 retrained on the tear-fixed engine (upside `20850f77`, libupside.so `fd876609`) with one weaker Rama depth law for every residue, 0.50 / 100 (`ff30.md`; plan.md Phase 52): run dir `/project/trsosnic/yinhan/upside3-train-core/training/ff34` (logs `condiv-f34_<id>.out`; each epoch's force field `run_output/epoch_EE_minibatch_07/averaged/`, staged `ff_3.4_EE`, tag `f34_EE`); the checkpoint tests' scripts and reads in `checks/ff34_20261130/` (the watch `watch_f34.sbatch`, `submit_ckpt_f34.sh EE`, `prune_f34_EE.sh`) | training done 08:57 12-03 ("target 80 reached", DSE 57 of 57 every step); every checkpoint test read by 20:55 12-04; the watch ended as planned 12:13 12-04. Its hourly pass from the Mac Studio, `scratchpad/f34_pass.sh` (session cron `adcce952`, from 12:35 12-03), is not on the Mac Studio (perhaps on the MacBook Pro); no cron runs | none on the cluster; results in Line 2 |
| **glpg-ff30cal**: `glpgcal_s{1..4}_prep` 50468023-50468026 on midway2 broadwl (2 cores each, about 8 SU), 21:52 12-23; then `glpgcal_s{1..4}_remd` on midway3 beagle3 (1 A100 each): s1 65848439, s3 65848449, s4 65848450; s2 65850593 | The paper's four ff3.0 GlpG hybrid runs on ff3.0's own calibration (user 12-23 "yes rerun them", "run it on beagle3 GPU"; plan.md Phase 54 step 9). Tree `/project/trsosnic/yinhan/upside3-core-cal` (`env.sh`; upside3-core's engine by links, its own `py/` and `parameters/ff_3.0`, `martini.h5` `68a51c14`); must not change while these run. Run dirs `upside3_validation/glpg_ff30cal_s{1..4}` (`run.py`; prep log `outputs/martini_glpG-RKRK-79HIS_hybrid/glpG-RKRK-79HIS.prep.log`, GPU log `remd_<id>.log`); seeds as the originals `glpg_ff34_f34_03_s{1..4}`, which are kept. About 9.3 G each | **All COMPLETED** (s2 06:36 12-24, 1:52 each; 2,100 tu, 48 replicas) and read 06:45: finite, KE/1.5kT 0.997-1.004 a replica, C-N max 2.06 A over all rungs. Result in findings 11b; readouts `upside3_validation/glpg_ff30cal_read/`. Midway2 shows the preps as running until its controller is back; check then that they left the queue. For another GPU block, on midway3: `cd /project/trsosnic/yinhan/upside3-core-cal; R=<run dir>; sbatch --partition=beagle3 --qos=beagle3-long --job-name=<name> --output=$R/remd_%j.log remd_gpu.sbatch $R` (the partition must be on the command line: midway3's profile sets `SBATCH_PARTITION=caslake`, which beats the script). `beagle3-long` runs as `beagle3-long-prio`, whose limit is separate from exp-ff31's; plain `beagle3` runs as `beagle3-prio`, whose 32 GPUs exp-ff31 fills. A hybrid `.up` stores N, CA, C, O, four atoms a residue |

*(Cancelled 2026-12-26 02:44 CST at the user's word: `exp-ff31` `65949723` then `65946822`, stopped at `epoch_00_minibatch_08` to defer large-dataset training to Upside 4; `expanded_ff31/run_output` (~404 GB) queued in `purge_20261226`, `trainset_expanded/` 1.2 GB and `upside3-train-gpu` `pyrt`/`.venv` kept.)*

*(Finished 2026-12-27: `upside4-v2` on `beagle3-prio`: `66042093` `u4_evo_idp` 740/740 Boltz-2 embeddings, `66043201` `u4_v2_train` 7,500 steps `val_force_rmse=10.9455`, `66054198` `u4_v2_gate` COMPLETED `0:0` in 3h54m, `66054199` `u4_v2_p44` completed `panel44_{none,dual}.json` before hitting PyTorch 2.14 Inductor `MixOrderReduction` bug on `panel89` `L~140`; data/logs under `/beagle3/trsosnic/yinhan/upside4-md/`, synced locally to `upside4-md/runs/u4_v2_601_fixed/`. Inductor lesson: load `gcc/12.2.0` + `CXX=$(which g++)`, use `dynamic=False` + `triton.mix_order_reduction=False`.)*

*(Finished 2027-01-01: **upside4-m2b**, Upside 4's zero-correction (`dE_theta = 0`) CG-DM evaluation on the two ff3.0 release panels, `upside4/findings.md` 4.27 and `plan.md` M2b. On `beagle3`, every one `gres/gpu` verified and COMPLETED exit 0: `66539664` `m2b_smoke` (the 2-domain end-to-end check and the throughput the jobs were sized from), `66540606` `m2b_panel44` (2:44:07, 4 seeds of 20,000 tu, 544 steps/s over 44 systems), `66541143` `m2b_mdcath89` (5:58:58, 124 steps/s over 89 systems, peak 22.3 G), `66556508` and `66565939` the `T 0.8` controls (1:24:26 and 4:43:53). On midway2 `broadwl`, all COMPLETED: `50500955` `m2b_configs`, `50501093`/`50502167` and `50501094`/`50502168` the ff3.0 baselines rescored with this code, `50501411`, `50501592`, `50501967`, `50502333` the scorings and `50501412`, `50501968`, `50502169` the diagnostics. Result: mean TM **0.365** on panel44 and **0.438** on mdCATH89 against ff3.0's 0.704 and 0.760, paired **-0.340** and **-0.322** (0.511 and 0.551 at T = 0.8); all 1,064 runs finite, 0 NaN. Two lessons worth keeping: an 89-system `upside --gpu` process needs about 22 G, so do not set `--mem` below the node's default share (`66540605` was killed at 40 s by `--mem=28G` for two of them), and `rotamer_bad_solves_cumulative` exists only at `--log-level detailed`, so a run below it reports no count rather than a count of zero. Work directory `/project/trsosnic/yinhan/upside4/m2b`, which holds the configs, the runs, the scores and the diagnostics; code `upside4/m2b_*.py` and `upside4/cluster/m2b_*.sbatch` in the Upside 4 tree.)*

*(Finished 2026-12-27: `upside4-v3` on `beagle3-prio`: `66077497` `u4_v3_train` COMPLETED `02:57:29` `0:0` [`val_force_rmse=10.9741`, `val_dsm=0.4064`, `val_dsm_evo=0.4447`]; `66077498` `u4_v3_gate` COMPLETED `04:15:34` `0:0` [`RNaseHI` T-REMD `acc 0.02->0.40`, `ACTR`/`A1-LCD` `glob=0.00`, folded HREX `acc 0.20-0.26`]; `66077499` `u4_v3_eval` completed `panel44_{none,dual}.json` [`TM 0.420/0.416`, `RMSD 3.89 A`] and reached `[80/89]` on `panel89_none` [`TM~0.61-0.75`, `mix_order_reduction=False` cleanly avoided Inductor crash] before hitting `TIMEOUT` at `08:00:00` `13:04:22`; completed JSONs synced to `upside4-md/runs/u4_v3_601/`.)*

*(Finished 2026-12-31: `upside4-cgdm-gpu` `66515066` `up4_gpu_check` on `beagle3` (1 A40, sm_86, 34 s, exit 0, `gres/gpu=1` verified at submission): Upside 4 M1.6 step 3, the CG-DM pair nodes on a real GPU. `tests/device_v1.py` **0 failed** on `chig_cg`, `ubq_cg`, five pole-and-core two-element configs (`--moves 60`) and ff2.1's `1ubq`, `1ubq_rotamer`, `chig`, `chig_springs`. A whole evaluation, one broadwl-class core against the GPU: ubiquitin 1.049 vs 1.137 ms at 1 system and 16.9 vs 1.54 ms at 16 (10.9x), 319 residues 3.14 vs 1.41 ms and 50.4 vs 2.37 ms (21.3x). `ubq_cg`'s 1.0 A-noise frame is NaN on both engines, the solver's float32 range against the CG core, not the port (`upside4-md/upside4/findings.md` 4.24). Tree `/project/trsosnic/yinhan/upside4` (its own `env_upside4.sh`, `build_gpu.sh`, CUDA 11.5 build installed as `obj`, python borrowed read-only from the Upside 3 tree's venv); it holds nothing else and may be rebuilt or deleted freely.)*

*(Finished 2026-12-31: `upside4-m2-smoke` `66520901` `up4_m2_smoke` on `beagle3` (1 A40, 3m38s, FAILED at its ubiquitin step): M2's two-protein end-to-end check. `tests/device_v1.py` **0 failed** on all four configs and chignolin healthy on both engines, then ubiquitin's CG-DM run went NaN within 0.27 tu, about 18 steps from the native structure, with 6,652 bad solves in the first 100 tu, while the same file and seed ran clean on the Mac. That is linear-float32 belief propagation meeting CG-DM's energy scale (`upside4-md/upside4/findings.md` 4.24, 4.25); the log-domain solver is M2a, job `66529085`.)*

*(Finished 2026-12-31: `upside4-m2a-log` `66529085` `up4_m2a_log` on `beagle3` (1 A40, `beagle3-0038`, 17m14s, exit 0, `gres/gpu=1` verified at submission): Upside 4 M2a, belief propagation in logarithms on a real GPU. `tests/device_v1.py` **0 failed** on all eleven configs: `chig_cg`, `ubq_cg` including the 1.0 A-noise frame the linear solver returned NaN on (potential 33,250.6, device - CPU +3.9e-03 E_up), the five pole-and-core configs with `--moves 60`, and ff2.1's `1ubq`, `1ubq_rotamer`, `chig` and `chig_springs`, which keep the linear solver. Then 20,000 tu of CG-DM ubiquitin on the device engine, the run that went NaN 18 steps in: **223 frames finite, 0 bad solves**, `KE/1.5kT` 0.873-1.177, `CNmax` 1.87 A, `Rg` 10.7 A against a native 11.5, `TM` 0.304 last and 0.394 over the run, `E` -23.8, 1,010 s, and **no rotamer-pair probability underflowed on any frame** while the solver carried a within-edge spread of 107,151 E_up at a 0.10 A bead approach. Binary `obj_m2a2`, `obj/upside` md5 `a960e40c`. `upside4-md/upside4/findings.md` 4.26; the panels wait on the supervisor's approval.)*

*(Finished 2027-01-01: `upside4-m2c-o` `66618160` `up4_m2c_o` on `beagle3` (1 A40, `beagle3-0042`, 13 s, exit 0, `gres/gpu=1` verified at submission): Upside 4 M2c Check 3, the integrated carbonyl O on a real GPU. `tests/device_v1.py` **0 failed** on all 12 configs: the three four-atom fixtures `chig_intgo` (408 quantities), `chig_intgo_hbbb` (420) and `1ubq_intgo` (408), and the nine three-atom fixtures `chig`, `chig_hbbb`, `1ubq`, `1ubq_rotamer`, `chig_springs`, `chig_rama`, `chig_hbond`, `chig_envw400` and `1dfn`, whose placed-O path is unchanged. Worst errors sit at the float32 rounding scale (`chig_intgo` 5.05e-06 against a 3.74e-06 scale, `1ubq_intgo` 3.10e-07 against 6.60e-07). Submit script `/project/trsosnic/yinhan/upside4/m2c_gpu.sbatch`, log `logs/up4_m2c_o_66618160.out`, fixtures `m2c/fixtures/`; binary `obj_m2c` (`obj/upside` md5 `207e1553`). `upside4-md/upside4/findings.md` 4.29.)*

**Line 1: deterministic vs probabilistic side chain** (plan.md Phases 19-27, 39, 42; findings 1.21, 1.37, 1.38). Both
Upside 2 trainings and the Upside 3 retrain are finished and converged (files: "Finished runs"); released ff2.1 on the
same tests decides whether ff2.1 itself stays, and the email to Tobin and John waits on these numbers. sc3p
was read 12-15 (plan.md Phase 42 step 9): nobp below ctrl on both starts, bpmax level on de novo and below ctrl on
native by the rule's letter, every Upside 3 arm below released ff2.1. Notes kept for any rereading:
- `ff_2.1_bpmaxu3` runs only in `/project/trsosnic/yinhan/upside3-bpmax` (source its `training/env.sh`); anywhere else
  it runs as BP without an error. bpmax's final frames read KE/1.5kT up to about 1.04 by design (findings 1.38).
- Six nobp arms (BBA, WW domain, homeodomain, both starts) ended a frame short and ran a 200-unit last chunk, so
  `output` holds 2 frames and reads KE/1.5kT 0.87-1.15; read such arms on their main chunk `output_previous_0`.
- Keep the native replicas until every de novo arm is scored. `runs/` was about 138 G at the end; deleting the scored
  arms' files is the user's decision.

**Line 2: Ramachandran map training, now ff3.0** (plan.md Phases 52-53; findings 10.85).
- **The ff3.0 training's checkpoints** (rule as pre33's: test 1 the 44-domain panel against `uc_ff21`, mean TM 0.681; tests 2-3
  BBA and BBL native arms against ff2.1's 0.788 and 0.154, failing when start minus checkpoint exceeds 2 block SE on the full window or its last half;
  test 4 glpG TM4, passing when the four-seed DSSP alpha mean and last quarter are above 0.645): `f34_02`, `f34_03`,
  `f34_04` pass all four; `f34_00`, `01` and `05`-`09` fail (`05`-`09` on BBA) and their trajectories are deleted at
  the user's word ("Disk"). None of the three dominates (f34_02 / 03 / 04): test 1 TM +0.015 / +0.023 / +0.019, RMSD
  -0.113 / -0.205 / -0.164 A; BBA 0.781 / 0.743 / 0.782; BBL 0.691 / 0.573 / 0.689; TM4 0.773/0.726, 0.761/0.776,
  0.744/0.694. Reads `checks/ff34_20261130/read_t1_f34_EE.txt`, `read_bba_bbl_f34_EE.txt`, `tm4_f34_EE_sN.txt`. Lessons:
  TM4's seed spread is wide (last quarter 0.32-0.97), so one seed can swing a checkpoint; a NODE_FAIL requeue restarts
  a TM4 REMD block from the prep checkpoint, overwriting the replica files (cluster events 22:18 12-02 and 09:26 12-03);
  a block cut short by a slow node is extended with a block 2 to the other seeds' length (f34_04 s3, user 12-03:
  `run.py` n_blocks 2, run_time 19:00:00, backup `run.py.bak_pre_block2_20261203`).
- **`f34_03`'s full validation** (user 12-04: "Start running full validation set for it", "Full suite + ff2.1 refs";
  results in `checks/ff34_fullval_20261204/README.md` and plan.md Phase 53). mdCATH passes: mean TM 0.760 against 0.730,
  paired +0.030 [+0.022, +0.038] over 89 domains, higher in 70; Ca-RMSD -0.335 [-0.450, -0.227] A; 356 of 356 runs
  finite each (`read_mdcath.txt`; its first health line divided KE by frame 0's anneal-start temperature, fixed 23:50
  12-04, md5 e4ce7f08). **h failed the original rule and is beside since 12-19**: 24 of 24 healthy, paired +0.118 [+0.021, +0.222]; five proteins (1ean
  1slj 2ia7 2xom 4etn) that f34_03 did not unfold at T 1.1 in the 8000 tu visit carry +2.78 of the +2.83 summed
  difference. Their 32000 tu visit (`h/long/read_long.txt`): f34_03 unfolds four of five (1ean still opening) and the
  five's difference falls from +0.555 to +0.063; post hoc, with them at 32000 tu, the 24-protein difference is +0.015
  [-0.031, +0.062]. De novo mdCATH (user 12-05: "Can we add de
  novo mdcath jobs as well?", "Full small third"; beside the rule): the 30 domains of 50-100 residues per force field
  from random chains, mean TM 0.274 against 0.271, paired +0.003 [-0.014, +0.020] p 0.37, both unfolded in most
  domains, so it says little about folding (`denovo/denovo_f34_03.txt`; runs stay in `denovo/runs/`). Peng passes
  (read 12-15, 64 of 64 healthy; `peng_f34_03.txt`): native -0.009 [-0.037, +0.020] p 0.71, de novo +0.036 [-0.005,
  +0.084] p 0.19; the native arms ran `--seed 1` in every chunk. User 12-19: h is our own test, which neither Jumper
  nor Peng uses, so it leaves the rule; Peng's residual H-bond ratio at Tm from the tcal melts (row tcal) replaces it,
  fixed before any of their H-bonds were read, and f34_03 passes it: -0.003 [-0.050, +0.041] against ff2.1, final 12-23 (plan.md Phase 53). The group-meeting deck: the 12-07 MacBook update (`checks/ff34_deck_20261207/`, `figs/ff34/`) never reached
  the Mac Studio; the deck was rebuilt there 12-15 (`GroupMeetings/next/plan.md`).
- **TM4 glycine-map test for the ff3.0 paper** (plan.md Phase 43 step 4b, the replicate-seed intervention; user 12-16:
  "TM4 unfolds in a few frames ... we do not need a complete run for all trajectories", "yes. modify the test that is
  running now"; submitted 15:00 12-16 by the ff3_paper session). It replaced the matched TM4 runs (ff2.1 `glpg_uc_ff21_s1-4`
  plus `glpg_ff34_f34_03_s1-4` blocks 2-4, submitted 12:55), all 12 jobs cancelled while pending, their empty dirs
  removed and the ff3.0 run.py files restored from `run.py.bak_pre_block4_20261216`. Three arms of 16 seeds (prep_seed
  2025 + s, randomseed s) on upside3-core, the glpG preparation only with the release (stage 7.0) lengthened to 100,000
  steps (900 tu): `ff21` (upside3-core `ff_2.1`), `g30` (`upside3_validation/parameters/ff_2.1_tm4gly30`: ff2.1 with
  the six coil maps of TM4's glycines, GLY left THR / right VAL / left MET / right TYR / left ARG / right GLU, taken from
  f34_03; rama.dat md5 6f447e0c, `SOURCE` beside it) and `ff30` (`ff_3.4_03`). Dirs
  `upside3_validation/glpg_tg_<arm>_s<s>`, prep jobs 50426976-50427023 (ff21 s1-16, g30 s1-16, ff30 s1-16, in order),
  12 h wall, broadwl. Design, readout (TM4 135-151 DSSP alpha over the release's last quarter, unwound below 0.645;
  Fisher and Mann-Whitney, ff21 against g30 and ff21 against ff30) and scripts in
  `checks/tm4_glytest_20261216/` (`README.md`, `build_ff.py`, `submit.sh`, `read_release.py`, `submitted.log`), fixed
  before any result. Closed 19:31 12-17 by the user with 31 of 48 complete (ff21 s1-16, g30 s1-9, s11-16; the rest cancelled); the paper drops the TM4 result claim and keeps its untrained-Ramachandran-potential motivation (12-28). Interim read of the 31 in `interim_20261217/` there; the partial dirs stay.
- **Retired, deleted 11-30** (user: "we know that ff3.3 did not work, so we can free some space from its files. Also we
  can completely remove old ff3.0/ff3.1 training", then ff3.2 too): pre30 to pre33 and the pre3x retrains (`ff3x_u3`,
  `ff3x_u3r`, `ff3x_u3p`; findings 1.47-1.49, 1.53); what is kept is under "Finished runs" and "Disk". `ff3x_u3c`'s gate
  was cancelled 11-30 when the ff3.0 training replaced it; its relaxation visit is hard-linked into
  `training/ff34/run_output/`.
- **`ff21_peng`** (Peng's own December 2020 trainer continuing released ff2.1, frozen copy in
  `checks/peng_ff21_20261118/`; plan.md Phase 38 item 30), stopped by the user at step 35 (01:20 11-19). `pg_read_00.txt`:
  verdict (b), cliff, TM -0.040 [-0.054, -0.027] against `ff21_released_tr`; the user (11-19) does not pursue it.
  Resumable from `$P/training/ff21_peng/run_output/epoch_01_minibatch_15/checkpoint.pkl` with `peng_link.sbatch`.
  Its SARW replica sometimes never leaves its random-chain start (KE/1.5kT about 100 all visit), and Peng's guard tests
  only system 12's last frame (findings 9x).

**Line 3: Upside 3 validation of the debug** (plan.md Phase 24 2b; findings 3.15), finished 11-02. On the tree
`/beagle3/trsosnic/yinhan/upside3` at A231, data in `/beagle3/trsosnic/yinhan/upside3_validation/{peng,peng_seeds,glpg}`
(kept 11-30). Peng 32 of 32 scored against Upside 2 (`peng/score/compare_u3_u2.txt`): native +0.012 [-0.001, +0.028],
de novo -0.030 [-0.049, -0.014] p 0.0042 (lower in 14 of 16); seed replicates (`peng_seeds/score/seed_spread.py`): top7
-0.087 +- 0.031, beyond its seed spread, alpha3d -0.086 +- 0.064, within it. glpG hybrid TM4 DSSP alpha at T 0.70:
ff2.1 0.44, 0.26, 0.14, 0.05 over blocks 1-4 (lost, ff2.1's untrained backbone Ramachandran potential); pre30 0.85, 0.82, 0.85 (held); the merged pre31 0.42;
the fixed-target pre31 0.74 in one block. Lesson: running the `remd` stage (`python3 run.py`) without `REMD/block_count`
starts over as block 1 and copies the seed over every replica file; raising `n_blocks` after block 1 started does not
queue block 2 (submit it with `--dependency=afterok` and `run.py`'s own sbatch line).

**Line 4: Boltz-2 HDX sampler (midway3)**, another session's since 11-17 (user: "leave boltz jobs to another
session"); its record is `diffusion_dynamics.md`. Every job is finished: Phases 0-1, the BioEmu2 side test, E1 (closed
11-03), Phase 3 T1-T2d, E2a, the E2 library pilot and E3a's trunk features (63378692-63378697, 214 of 214 npz by 04:36
11-18; the pull md5-equal to the Mac's `addon/runs/trunk/` was owed by that session). `$B` =
`/beagle3/trsosnic/yinhan/boltz_hdx`: `boltz/` at `b1ebfc4` with the uncommitted chunk fix (`git diff` there; findings
10.14), `cache/`, `addon/` (scripts, `submitted.log`), logs `$B/logs/<job>_<id>.out`, data `$B/addon/runs/<job>_<id>/`
(`boltz_plain_lib_*` is E3's library and stays; E2a's run dirs stay until the user says). Lessons: the `gpu` QOS takes 12 submitted jobs and 4 nodes per user, each array task counted; GPU
runs do not reproduce a seed across jobs (8 repeats, `log_z` s.d. 1.6); `--exclude=midway3-0286` on every Boltz
submission until RCC repairs its GPU (not reported to RCC: the user's); a later GPU job reuses `t1.sbatch`'s node-local
extraction. BioEmu2 side test: `$E` =
`/project/trsosnic/yinhan/bioemu2_hdx` (10^5 readout files in `$E/readout/`).

**Line 5: Upside 3 on the GPU** (plan.md Phase 35), complete 11-06 (user: "hybrid preparation can be on CPU ... After
that you can mark upside3 GPU as complete"); no job; left is the install into the Upside 3 tree once its campaigns end.
Tree `/beagle3/trsosnic/yinhan/upside3_gpu`, filled from the Mac by `scratchpad/gpu_work/sync.sh` (`--params` adds
`parameters example/16.MARTINI`), built on the midway2 login node with `gcc/10.1.0 cuda/11.5` for sm_37 to sm_86,
installed `obj/` = build g9b (`install_gpu.sh TAG` only when no job of the tree runs); env `env_upside3_gpu.sh`; job
scripts `checks/g0/` (`v1.sbatch`, `v2run.sbatch`, `v2seq.sbatch`, `v2cmp.sbatch`, ...), configs `checks/configs/`.
GPU jobs pass the partition on the command line: midway3 `--partition=beagle3 --qos=beagle3` first (user 12-25; AGENTS.md
"Which Partition a Job Goes To"), else midway2 `--partition=gpu2 --qos=gpu2` or midway3 `--partition=gpu --qos=gpu`;
account pi-trsosnic, 1 GPU. The GPU trainer (plan.md Phase 48) is separate:
its trees in §1b, D4, D5 and item 14 under "Finished runs"; it waits on D6 and a production need (user 12-02).

### TM4 HDX on a glpG REMD block: the recipe (findings 5.5)

As run on ff_3.0_gdepth's block 2 (10-14), ff_3.1_depth_data's (10-17) and pre30's blocks 2-3 (10-22, BLOCK a
parameter, `checks/hdx_ff30_placefix_20261022/hdx_block.sbatch`). Scripts in `C=/project/trsosnic/yinhan/checks/hdx_ff30_20261014/`
(`hdx_block2.sbatch` `019af27d`, `prechecks.py` `7ede2a7a`, `extract_block.py` `0f8781f6`, `readout.py` `5e78ea57`,
`martini_hdx_project.py` `8317fbe1`, `plot_tm4.py` `1c91ddbd`).
1. **When:** the chain's block log (`popepopg_REMD_mdw2/logs/remd.<V>.<ff>.<id>.out`) ends with `[remd] block complete`.
2. **The block's groups.** n_k = `grep -c "^avg_kinetic_energy/1.5kT"` in block k's log; `output_previous_0` is the
   seed's own group, so block 2 is FIRST = n1 + 1 to LAST = n1 + n2. Check group FIRST of `run.0.up` has 287 frames whose
   `time` ends at 18.0; read live files only with `HDF5_USE_FILE_LOCKING=FALSE`.
3. **Pre-checks on midway2 login1** (~2 min): `cd $C; source /beagle3/trsosnic/yinhan/upside2-md/env_shared.sh; export
   HDF5_USE_FILE_LOCKING=FALSE; ulimit -v 4000000; nice python3 prechecks.py <ff> glpG-RKRK-<V> FIRST LAST <block
   jobid> | tee prechecks_<ff>_<V>.txt` (asserts the log's run count equals the group count).
4. **Submit from midway3** (caslake has mdtraj, pymbar, matplotlib). Tell the user, open the midway3 socket once, and
   per variant: `sbatch --job-name=hdx_<V>_<tag> --output=$C/hdx_glpG-RKRK-<V>_%j.out --partition=caslake
   --account=pi-trsosnic --exclude=midway3-0014 --nodes=1 --ntasks-per-node=1 --cpus-per-task=16 --time=08:00:00
   --export=ALL,PDB_ID=glpG-RKRK-<V>,FF=<ff>,FIRST=<g>,LAST=<g> $C/hdx_block2.sbatch`. It refuses an existing work dir.
5. **Check:** `block 2 copies verified: 28/28`, `replicas done: 28/28`, `HDX DONE`, no `FAIL rep` or `Traceback`. Work
   dir `popepopg_REMD_mdw2/<V>.<ff>/hdx_sc600x12_<ff>/` (~30 G; `results/`, `protein_only/results/`,
   `results/<V>_tm4_readout.txt`). Quote only censored-aware dG (the readout's "> bound").
6. **Read and report:** TM4 130-151 at 298 K (T 0.85) against the reference run. Figures: `plot_tm4.py NPZ_DIR OUT_DIR`
   with SciencePlots (fix its `SP` path), `<V>_PS.npz` = `results/<V>_dG_profiles.npz`, `<V>_PS_protein.npz` =
   `protein_only/results/<V>_dG_profiles.npz`. Then findings 5.5, plan.md Phase 16 and this file.

### Finished runs whose files are still used

- **GPU trainer** (plan.md Phase 48; every job finished by 08:35 12-03), `/project/trsosnic/yinhan/checks/gpu_trainer_20261130/`:
  D4 sandboxes `d4/{cpu,gpu}_{a,b,c,d}/run_output` (ff3x_u3p's first step, linking its relaxation visit), readings
  `d4_compare.txt` (pass), `d4_signed.txt` (lean CONFIRMED, `dhb` p 0.020), `d4_size.txt`, the lean diagnosis in
  `lean/gpu00/compare_*.txt`; D5 `d5/gpu_a/run_output` and its REMD `d5_remd/runs/` (`d5_remd_mean.txt` passes,
  `d5_remd_dist.txt` WWdomain fails as fixed). Item 14 on the tear-fixed engine, `checks/gpu_core_20261202/` (R1 `r1/`,
  R2 `remd/runs/WWdomain_d5_*`; `r1_signed.txt`, `r2_qcdf.txt`): neither signal confirmed. Deferred with D4's
  replication (user 12-02): the WWdomain decile and the replicate epoch.
- **The side-chain line** (findings 1.21, 1.38): Upside 3 retrain `checks/sc_u3_20261124/` (README, `submitted.log`,
  `tm_<panel>_<tag>_vs_<ref>.txt`); runs `ff21_ctrl_u3`, `ff21_nobp_u3` in `upside3-train/training/`, `ff21_bpmax_u3` in
  `upside3-bpmax/training/`, each CONVERGED at 76; params `ff3_selection/params/{ctrlu3_03,nobpu3_03,bpmaxu3_03}`; panels
  `runs/p44u3_<arm>_03`, `runs_mdcath/mdcu3_<arm>_03`, references `p44u3_ff21`, `mdcu3_ff21`; TM series in
  `checks/converge_20261020/tm_runs/<tag>/`. October, Upside 2: `$P/training/ff21_nobp_dt009`, `ff21_ctrl_dt009`
  (releases `ff_2.1_nobp`, `ff_2.1_ctrl38`; findings 1.21-1.24), `/project/trsosnic/yinhan/upside2-md-bpmax/training/ff21_bpmax_dt009`;
  checks `bpmax_fixedpoint_20261104/`, `bpmax_peng_20261106/`, `ff21_released_20261021/` (`peng_ff21.txt`); Peng runs
  `ff3_benchmark/runs/<prot>_<kind>_ff_2.1{,_ctrl38,_nobp,_bpmax38}/`, scores in `ff21_nobp_dt009/setup/score/`. The
  bpmax engine patches are out of git (user 11-03): `scratchpad/bpmax_20261103/`, `scratchpad/bpmax_u3_20261124/`,
  `checks/bpmax_20261103/`.
- **The membrane model** (plan.md Phase 56, done 12-20; every job finished by 08:20 12-20). Training
  `/project/trsosnic/yinhan/upside3-train-memb-smooth/training/memb_channel_f34/` (17 steps 10:33 12-17 to 08:00
  12-19; logs `memb-condiv_<id>.out`; the model is `run_output/epoch_05_minibatch_01/membrane.h5`, md5 69a78e2d).
  Validation: the reference arm in `upside3-train-memb/validation/out/peng/` (65356382), the new arm
  `f34_03_memb` in `upside3-train-memb-smooth/validation/out/` (65563065; `models/f34_03_memb/` is f34_03's core plus
  that `membrane.h5`), the verdict `compare_f34_03_memb.txt` there (PASS, md5 b140e8ab). Installed
  12-22 in the repo's `parameters/ff_3.0/`, in no cluster tree; deleting anything here is the user's call.
- **L2** (plan.md Phase 55, upside3.md 8.3.5; every job finished by 03:50 12-20), `/project/trsosnic/yinhan/upside3_validation/l2/`:
  the four RNase HI arms `runs/2RN2_{native,coil}_{ff_2.1,ff_3.4_03}/` (COMPLETE, about 2 GB each), per-frame arrays
  `extract/<arm>.npz` (the homeodomain's from Phase 53's Peng arms too), reads `l2_homeodomain.txt`, `l2_2RN2.txt`,
  `l2_2RN2_swaps.txt`; README "Results" and "Operate" (the extraction's cores and wall for 155 residues). RNase HI is
  unresolved; extending its sampling is the user's call.
- **Upside 3 references** (on `/project`): panels `ff3_selection/runs/u3_ff21`, `u3_start` (npz), `uc_ff21` (ff3.0's live
  reference); arms `upside3_validation/peng_a241/runs/{BBA,BBL}_native_ff_2.1` and `peng_core`'s ff_2.1 arms; glpG
  `upside3_validation/glpg_a241_ff21`. `/beagle3`'s `glpg_ff33_r33_19` stays: its `run.py` is the template of the TM4
  scripts.
- **Retired trainings' reads kept** (pre30 to pre33, pre3x) after the 11-30 deletion: the `ff_3.x_*` parameter sets,
  every panel npz and TM series, `checks/u3ref_20261123/` (`read_t1_<tag>.txt`, `read_bba_bbl_<tag>.txt`), `checks/ff3x_u3p_20261126/` (`tm4_*`,
  `pruned/README.md`), `checks/early_stop_20261111/`, `checks/ff3x_bbenv21_20261117/`, `checks/ff3p_bbenv21_20261119/`,
  `checks/ff33_fullval_20261120/`, `checks/ff33_bbabbl_20261121/`, `checks/ff32_fix_20261031/peng_full_<tag>.txt`,
  `checks/ff32_rest_20261102/decomp2_<tag>.txt`, `checks/ff32_checkpoints_20261104/` (pre32's restart points), and the
  `ff3x_u3p` run dir (D4 and D5 link into its relaxation visit). The replica visits of 11-10
  (`checks/ff33_cause_20261110/replicas/ff_2.1/<code>.replicas.pkl`, `_noswap/`, `checks/coilstart_20261110/replicas/`)
  stay: any further split of the NSE reads them without a rerun.
- **Panels** (`ff3_selection/`): controls `runs/ff21_released/`, `runs/ff21_awh/`, `runs/gdepth_start/`, all-atom `aa/`
  (44 domains); finished panels keep npz, `.up.output` and `params/` (trajectories deleted, so CA-RMSD cannot be
  recomputed for those tags). The lambda ff_2.1 benchmark `ff3_benchmark/runs/lambda_*_ff_2.1/` (findings 11d).
- **HDX** (held by the user 10-22 "do not cleanup for now"; hold lifted 12-19, in purge job 50443843, "Retired
  trainings" above): the 12 pre30 work dirs `<V>.ff_3.0_gdepth/hdx_sc600x12_ff_3.0_gdepth_block<k>/`
  under `C2=/project/trsosnic/yinhan/checks/hdx_ff30_placefix_20261022/` (29 G; figures in `$C2/figures/`; the A61
  shift undone in `acc_shift_corrected/`); the A61-fixed and core-test accessibility sets in
  `C3=/project/trsosnic/yinhan/checks/hdx_acc_flicker_20261101/` (18 G; deleting its views waits on the user).
- **glpG (Upside 2)**: the 8 placement-fixed chains (pre30's ff_3.0_gdepth and the first pre31, x 4 variants) finished 10-24;
  replicas deleted, seeds, logs and `block_count` kept. **Each base glpG variant directory
  (`popepopg_REMD_mdw2/glpG-RKRK-*/`) has a `STOP` file**, so `run_remd.py` ends any chain there at once: remove it, and
  reset `block_count`, before validating a new force field there. To stop a chain at a block's end: `run_remd.py`
  starts a chunk only while remaining - 2100 > 1.25 x the last chunk's wall and reads STOP at that loop's top and
  before the resubmit. polygly (stopped 10-11) is kept whole with `polygly/prod/STOP`, resumable from `prod.cpt` after
  deleting STOP.
- **HX-MS cooperativity comparison** (plan.md Phase 60, findings 5.10 and 5.11; every job finished by 06:54 12-26,
  all CPU on caslake): `/project/trsosnic/yinhan/hx_coop_compare/` holds a copy of upside2-md-master's analysis
  scripts with its own `venv`, `cases.tsv`, `cases/<case>/` (steps 4, 5, 7 outputs and `null_test.csv`),
  `summary.csv`, `null_summary.csv`, `nofilter/` (the 5 auto-cut cases rerun with `rmsd_cutoff=none`) and
  `scripts_pre_p10/`. New T-REMD runs `/project/trsosnic/yinhan/glpG-REMD-std-20261224/{79HIS,79ALA}/{r1,r2}` (48
  replicas, 0.80 to 1.05, 300000 tu; step 2 and 3 arrays in `results/`). Last jobs: steps 2 and 3
  65962098-65962101, comparison 65976066, no-filter rerun 66002000.
- **HX-MS full `analysis.sh` test** (plan.md Phase 60, 12-26, CPU on caslake): `/project/trsosnic/yinhan/
  hx_fullrun_20261226/upside2-md` is master 840e5887 plus the uncommitted `select_state_file` fix, built with
  `install.sh` (`build.sbatch`: cmake 3.26, gcc 12.2.0, hdf5 1.14.4+gcc-12.2.0 with `HDF5_ROOT` set, eigen 3.4) and
  `.venv` from `install_python_env.sh` under `module load python/3.11.5+gcc-13.2.0` (the login node's
  `/usr/bin/python3.11` is missing on compute nodes; `python/3.11.9` bundles a libstdc++ without GLIBCXX_3.4.29).
  Run dir `example/glpG_fullrun`: GlpG noREMD run1 79HIS T 0.85 inputs and HX-MS tables copied, 48 trajectories
  symlinked. Logs in `logs/`. Build jobs 66021445 (failed: CMake found hdf5 2.1.1+oneapi), 66021632. Analysis job
  66022069 failed (venv Python); 66024587 cancelled in step 3 (the hdf5 module's zlib/1.2 broke `import tables` in
  `extract_vtf.py`; partial results in `example/glpG_fullrun_results_job66024587`, logs in `logs/old/`). 66025096
  submitted 13:40 from the run dir with `python/3.11.5+gcc-13.2.0` loaded and only
  `/software/hdf5-1.14.4-el8-x86_64+gcc-12.2.0/lib` prepended to `LD_LIBRARY_PATH` (`slurm-66025096.out`):
  COMPLETED 12-26 14:11 in 31 min, exit 0, all steps; results checked (plan.md Phase 60). Tree uses 11 GB (venv
  6.8 GB with pyhdx/torch, VTFs 3 GB); nothing else depends on it.

### Disk: from midway2, `df` on the subdirectory is the only number you get for `/project`

```
df -h /project/trsosnic     -> the FILESET (size, used, free against the HARD limit)
df -ih /project/trsosnic    -> fileset inodes
df -h /project              -> 6.3P total, the whole device, useless
rcchelp quota               -> home, scratch, project2 only
mmlsquota -j project-trsosnic --block-size auto midway3_cap   -> /project blocks and files: soft, limit, grace
mmlsquota -j beagle3-trsosnic --block-size auto beagle3_cap   -> /beagle3 the same
quota   (midway3 login)     -> /beagle3 and /project group blocks and files with soft quota and grace
```
`df` on the subdirectory reports the fileset (GPFS `--filesetdf`); on the mount point, the device. `df` counts against
the hard limit, but past the soft quota a 7-day grace runs, after which the soft quota is the limit and creation fails
while `df -i` still shows free files (findings 10.39); at the hard limit every write in the fileset fails at once.
`/project/trsosnic`: soft 3.488 T, hard 3.837 T, files soft 1,035,800 (11-30); 736 G free by `df` 12-12.
`/beagle3/trsosnic`: blocks 5.00 T, files soft 1,268,000, limit 1,394,800 (11-04); its group inode table was enlarged
11-30 (150.0 M). `/project2/trsosnic` 1.45 T of 1.49 T, nothing live writes there. midway3 home quota 30 G. A check
that gates on free space reads `mmlsquota`, not `df` (the GPU R1 jobs read `df`). What grows: a 44-domain panel ~11 G
(mdCATH ~47 G), a ConDiv step in flight ~80-90 G (freed at its end), a glpG TM4 run ~9.4 G, a block-2 HDX ~28 G.

**Restore before reuse:** Boltz `cache/mols` and `.venv` (11-03): `tar -xf /beagle3/trsosnic/yinhan/boltz_hdx/cache/mols.tar
-C /beagle3/trsosnic/yinhan/boltz_hdx/cache` and `tar -xf /project/trsosnic/yinhan/checks/disk_reclaim_20261102/boltz_venv.tar
-C /beagle3/trsosnic/yinhan` (90,650 files). Tars on `/beagle3/trsosnic/yinhan` (11-02): `chi1_perplexity.tar`,
`pylibs.tar` (the FF1 `.xtc` read's mdtraj), `gpu_builds_pre_g7b.tar`; restore with `tar -xf <tar> -C
/beagle3/trsosnic/yinhan`. The `/beagle3` anaconda (removed 11-04) is replaced by `source
/project/trsosnic/shared/anaconda_py39.sh` (README there); backup `/project/trsosnic/shared/archive/beagle3_anaconda_20261104.tar`,
restore by `tar -xpf <tar> -C /beagle3/trsosnic`. `/beagle3/trsosnic/yinhan/upside2-md/source.sh` still puts the
deleted path on `PATH` (used by `run_hdx_analysis.sh`); remove that line (its condition, the pre31 Peng campaign's end,
was met 11-13).

**Reclaimed at the user's word** (manifests, scripts and logs in each directory): 10-11 `checks/disk_reclaim_20261011/`
(panel trajectories, NP-1AO6 run data); 10-18 `disk_reclaim_20261018/` (1.1 T: defective glpG replicas, 14 panels);
11-02 and 11-03 `disk_reclaim_20261102/` (`/beagle3` inodes, retired pre31 sets, pre30 HDX frame copies, old Boltz and
BioEmu2); 11-04 `disk_reclaim_20261104{,_ff30,_ff31}/` (559 G, then pre30 and pre31 trajectories; readouts first in
`checks/archive_1102_20261104/`); 11-27 `disk_reclaim_20261127/` (769 G, ff3x_u3r's tests); 11-30
`disk_reclaim_20261130/` (pre30 to pre33 on `/project`, 0.60 T and 424k files; on `/beagle3`, their 287 Peng arms and
glpG runs; small reads first copied to `<subdir>.reads/`); 12-02 `lean/gpu00` and
`crop_pilot_20261129/out` (185 G, `deleted_20261202.txt`); 12-03/12-04 the ff3.0 training's failed checkpoints'
`.up`/`.vtf` (`checks/ff34_20261130/prune_f34_*.sh`, manifests `deleted_2026120*`; logs, npz, `.up.output`, reads and
parameter sets kept, and `stage_f34_EE.log` / `read_bba_bbl_f34_EE.submitted` keep a watch from resubmitting); 12-04 `/project2`'s
5,184 `.vtf` of `glpG-noREMD-10_13_25` (339.5 G; the `.up` sources kept,
`checks/project2_vtf_20261204/`); 12-26 `checks/disk_reclaim_20261226/` (job `50474793`, COMPLETED 02:47, `fail=0 left=0`, ~1.19 TB and 76k inodes freed on `/project`: cancelled `exp-ff31`'s `run_output` + 75 pre-ff3.0/side-chain/cancelled-test dirs + 4,068 retired panel `.up`/`.vtf` files, keeping all `.npz`/`.txt` readouts, released `ff3.0` runs, and `trainset_expanded/`).

**Large directories awaiting the user** (survey 12-02; ours 1.82 T of the fileset's 3.27 T): `popepopg_REMD`'s four
variant directories (362 G; `hdx/` 269 G is on the §1b keep list), `gly_peptides` (§1b), `glpG_DDM_micelle_REMD` (74 G),
`implicit_79HIS_*` (71 G), `popepopg_glpG` (10 G); panel `.up` trajectories (10.8 G per 44-domain panel, 47 G per mdCATH
panel: the side-chain line's `mdcu3_*_03`, `p44u3_*_03`, `p44_*_03` and the references `mdcu3_ff21`, `mdc_ff21_released`,
`u3_ff21`, `p44u3_ff21`, `p44_ff21_released`, `ff21_released_tr`, `ff20_released`; keep `uc_ff21`); `/project2`'s
`glpG-noREMD-10_13_25` (274 G left) and `glpG-run5-REMD-wchannel-2` (56 G), no file newer than 2025-12-04.

---

## 1b. Data and decisions that outlive their jobs

* **CG-DM pair-table builder on broadwl, measured 2026-12-30** (pilots 50496557 ARG-ARG and 50496558
  ARG-TRP, both COMPLETED, `BLOCK=1 WORKERS=1` on 1 core; `upside4/cluster/cg_pair_shard.sbatch` in the
  `upside4` worktree, tree `/beagle3/trsosnic/yinhan/upside4-md/build`): **13.1 to 13.7 min per F4b fit**
  and 4.2 to 4.3 min for a pair's long-range fit, against the Mac's 5.63 min of wall time at about 1.9
  threads (about 10.7 CPU-min), so one Broadwell core is roughly 1.3x slower per CPU-minute. **MaxRSS
  462,808K and 469,544K**, about 452 to 459 MB against the Mac's 480 MB, so 24 workers a node at 2.3 GB
  each has 5x headroom. Elapsed 01:26:32 and 01:22:46 for 6 fits plus the long fit, so a 6-fit group
  alone on a core is about 87 min and `--time=08:00:00` holds with 3-4x headroom; the packed rate will be
  worse and must be read off the first packed job, since each pilot had a node to itself. The fits match
  the Mac's own build of the same 12 bead pairs within sampling noise both ways (ARG-ARG RMS 0.073-0.111
  against 0.071-0.117 kT; ARG-TRP 0.460-0.573 against 0.468-0.581). A full CG-DM rebuild here would cost
  about 510 to 525 core-hours, which is why the 12-30 local build was kept instead. broadwl QOS
  (`MaxSubmitPU=500`, `MaxJobsPU=100`, `MaxTRESPU=cpu=2800`) refuses a per-line array, so the job is
  packed as 36 node-sized jobs of 24 workers over 843 lines of `tasks.txt`.
  The 12-31 repair (`50497426`, deleted from the table) ran that packing at `--array=0-3` over the 93
  lines of `repair_tasks.txt` and measured the packing's real cost: **four nodes, 24 workers each, one
  task per worker, 1:39:03 on the longest row**, against 81.6 core-hours predicted. The tree carries the
  code, both task lists and the merge base `base.h5` (`runs/cg_dm_v2/all_v2.h5`), synced 01:28 12-31,
  builder md5-identical to the Mac, 33 files, no bytecode. Its shards stay in `build/out_repair/`.
  Nothing else runs in that tree.
* **The Upside 3 trees** (all built on the midway2 login node; each run sources its own tree's env):

| tree | what | build |
|---|---|---|
| `/beagle3/trsosnic/yinhan/upside3` | the Upside 3 tree (AGENTS.md), Mac working tree at A240 + U1 since 11-23 (rsync without `--delete`; replaced files in `bak_a231/`); env `env_upside3.sh`, own `.venv` (mdtraj 1.9.9) | `obj` = `obj_a241`, upside `4aaa2a5a`, libupside.so `51fabcb2`, no `set_fast_math`; A231 build `obj/*.bak_a231` |
| `/project/trsosnic/yinhan/upside3-core` | the tear-fixed test tree of f34v, tcal, l2: the Upside 3 tree's `src` with only `bead_interaction.h` (A242) replaced, `py cmake tests example` copied, `parameters pyrt .venv` linked to the Upside 3 tree; env `env_upside3_core.sh` | upside `057f8add`, libupside.so `0fc95edc`; regress equals the training engine's (0 of 4064) |
| `/project/trsosnic/yinhan/upside3-train-core` | the ff3.0 training's tree (`training/ff34`; `ff3x_u3c`); `training/memb_regular_f34` holds the cancelled Model A run's inputs (12-16; its `init_param` core files are md5-equal to the Mac's `f34_03`); `example/` with the fixtures' five structures (12-17) | upside `20850f77`, libupside.so `fd876609` |
| `/project/trsosnic/yinhan/upside3-train-memb` | the membrane training tree (plan.md Phase 56; from 12-16): the Mac working tree's `src cmake py tests` and `training/{ConDiv.py,rama_basin.py,membrane}`, with `parameters` linked to `upside3-train-core`; from 12-17 `pyrt` and `.venv` linked to `upside3-train-gpu`'s, a portable `env.sh` (old as `env.sh.bak_pre_portable_20261217`, here and in `validation/`), and `example/` with the five structures `tests/fixtures.py` reads. Re-synced 18:45 12-16 from the Mac (Peng port: `ConDivMembrane.py` `a310d4fb`, `membrane_potential.cpp` `1eae5be9`); the smooth-score sandboxes and the core trainer copies removed. `training/membrane` re-synced 21:30 12-16 (`ConDivMembrane.py` `b4960100`, its config writer shared with `validate.py` `8cfcea78`); `validation/` built then (54 held-out inputs, `models/peng`) | `obj` (built 18:48 12-16 in `obj_peng`): upside `b637b078`, libupside.so `777f7ce8`; the dropped smooth-score build kept as `obj/*.bak_smooth` |
| `/project/trsosnic/yinhan/upside3-train-memb-smooth` | the membrane training tree on the fixed-score engine (plan.md Phase 56 step 5; from 12-16 21:45): the Mac working tree's `src cmake py tests training/membrane` (`surface.cpp` `d889d537`, `membrane_potential.cpp` `e762c590`, `upside_config.py` `0843ac24`, `ConDivMembrane.py` `dd86d1b8`), `parameters` linked to `upside3-train-core`; `pyrt`, `.venv`, `env.sh` and `example/` as `upside3-train-memb`'s from 12-17. The training ran here (12-17 to 12-19), and `validation/` holds the new model's validation arm (12-20); frozen | `obj` (built 21:47 12-16 in `obj_smooth`): upside `20db3e59`, libupside.so `c9cdac36` |
| `/project/trsosnic/yinhan/upside3-train` | the U1 training tree (side-chain retrains, `ff3x_u3p`) | upside `17d672a0`, libupside.so `7630ed8e` |
| `/project/trsosnic/yinhan/upside3-bpmax`, `upside2-md-bpmax` | the most-probable-state side chain's only trees | `349bcaa3` / `987b89db`; `obj` -> `obj_angfix` |
| `/project/trsosnic/yinhan/upside3-train-gpu`, `upside3-train-gpu-core` | GPU trainer trees (Phase 48), own `pyrt`/`.venv`, which the membrane trees also use from 12-17: never rebuild, move or delete them. 12-21 (plan.md Phase 59): `upside3-train-gpu-core`'s `py/{upside_config,PDB_to_initial_structure}.py` and `training/{ConDiv,rama_basin,seed,set_priors}.py` set to the repo's (FASTA cis marks; ff3.0's trainer files), old as `.bak_pre_cis_20261221`; trainer configs bitwise equal but for recorded paths (`checks/cis_20261220/cfg_*`). 12-21 (plan.md Phase 57 steps 2-5): `training/{ConDiv,rama_basin,seed,set_priors}.py`, `build_run.sh`, `train_chain.sbatch`, `README.md` and `sets/expanded/{write_pdb_list.py,pdb_list,README.md,build_inputs.py}` set to the repo's (crops, ff3.0's depth design, pruning), old as `.bak_pre_crop_20261221`; staging copy in `checks/beagle3_expanded_20261221/sync/`. 12-21 (plan.md Phase 57 step 7): `training/{ConDiv,seed}.py`, `build_run.sh`, `train_chain.sbatch`, `README.md` set to the repo's (the deal read by `initialize`, sizes within one; ConDiv.py `4e25edee`, seed.py `15ab57c6`), old as `.bak_pre_deal_20261221`; staging copy in `checks/beagle3_expanded_20261221/sync_deal/`; `sets/expanded/{write_pdb_list.py,coordinate_checks.py,README.md}` set to the repo's (old as `.bak_pre_checks_20261221`; `write_pdb_list.py` not to be run before plan.md Phase 57 step 8 is decided). The test run `expanded_gputest_20261221` keeps its own `09878407` | CUDA `obj_g10` (`b9354cd2`, `499f655c`); `obj_g11` (`9a384f45`, `3ab560c5`) |

  A tree for a new engine is a deliberate rebuild with its own regress record (and V1 for GPU trees), not a sync.
* **The repo's `parameters/ff_3.0/` is ff3.0 since 12-19**: the six files of the cluster's `ff_3.4_03` (`f34_03`),
  md5-checked (rama.dat 4058b86c), and from 12-22 the membrane model's `membrane.h5` (69a78e2d). Before 12-19 it held pre30, ff30_gdepth_dt009's release (user 10-09), copied from
  `$P/parameters/ff_3.0_gdepth` and the `/beagle3` deployment's `ff_3.0`; those cluster names stay and still hold pre30.
* **Data that exists only on the cluster, do not delete:** AWH glycine surfaces `/project/trsosnic/yinhan/gly_peptides/`
  (rep1, `awh_amber99sb-ildn_rep2/`, `evidence_diffusion_bug/`); `popepopg_REMD_mdw2/run_remd.py` and
  `NP-1AO6/run_np_prod.py` (no git history); `popepopg_REMD_mdw2/BASELINE_TM_pre_ff3.txt`; HDX `popepopg_REMD/<V>/hdx/`
  (pre-fix; `hdx_postfix/` and `popepopg_REMD_mdw2/<V>/hdx_10k/` exist on neither filesystem, searched 09-30).
* **Deletion decisions waiting on the user:** midway3 DDM data `glpG_DDM_micelle_REMD/`, `glpG_DDM_REMD/`; rockfish
  post-fix glpG data `/scratch4/rherna21/ywang268/upside2-md-rf/popepopg_REMD/<variant>/` (~72 GB, needed only for an
  independent-seed cross-check) before scratch is reaped; "Disk" "Large directories".
* **Open, unverified, recorded so they are not lost:** the HDX topology uses ff_2.1 tables on a pre30 (`ff_3.0`) trajectory;
  `NP-1AO6/np_footprint.py` has CB-offset and minimum-image bugs, no fix recorded; the one-shot upgrade line in
  `NP-1AO6/np_prod.sbatch` is still to delete; an NP orientation at T 0.70-0.75 was never run; a latent stride-3/4
  issue at `upside_config.py:815` `_input_phi`; the HDX resubmit block uses `HDX_WORK=.../hdx` without `HDX_N=28` and
  would overwrite the pre-fix baseline: fix it before any HDX rerun.
* **The expanded set's structures** (plan.md Phases 45 and 57): `/project/trsosnic/yinhan/trainset_expanded/`, fetched
  02:43-03:50 12-19 from midway2-login1 by `fetch_structures.sh` (1,669 mmCIF, 1,652 legacy PDB, 2,852 AlphaFold v6
  models; RCSB has no PDB-format file for 17, listed in `missing.txt`; `MD5SUMS`); `check.tsv` flags only 2XSKA (93
  observed residues against 95 listed). Trainer inputs in `upside_input/{train,val,test}`: rebuilt 12-21 with the cis marks (job 50450854, plan.md
  Phase 59; checked by `checks/cis_20261220/compare_build.py`), the 12-19 build (job 50441059) kept as
  `upside_input.bak_pre_cis_20261221` until the user says it can go.
* **NDRD library files must never be copied to the cluster** (licence).
* **Do not overwrite the cluster's `py/` or `training/` from the repo.** The repo's `training/` is five files
  (`ConDiv.py extract` / `gate`; `train_chain.sbatch` runs the gate itself; plan.md Phase 9). `$P/training` keeps the
  pre-10-02 layout (`ConDiv.py`, `train_chain.sbatch`, `check_step.py`, `extract_ff.py`, `convergence_gate.py`,
  `gate_or_continue.sh`, `validate_ff.sh`, `patch_glpg.py`; each run's own trainer in `<run>/trainer/` where it
  differs; `after_training.sbatch` calls `gate_or_continue.sh`, which runs `validate_ff.sh`), so new files go there only
  for a new run. The midway2 tree still runs files the repo moved to `scratchpad/redistribution_cleanup_20261001/`:
  releases use `$P/training/{validate_ff.sh,patch_glpg.py}`, the glpG HDX jobs call `$R/py/martini_remd_concat.py`,
  `NP-1AO6/build_np_ff3.py` imports `martini_inject_coverage`. The repo's `training/env.sh` and `train_chain.sbatch`
  are site-neutral; the cluster copies carry module loads and `--account`. Since 12-19 the panel and read scripts
  (`ff3_selection/panel*.sbatch`, `checks/converge_20261020/{panel44_dt009,tm_panel}.sbatch`, `checks/sc_u3_20261124/
  tm.sbatch` and seven more) source `$P/training/env.sh` (byte-identical to pre30's `training/ff30_gly/env.sh`, which
  the 12-19 purge removes; backups `*.bak_pre_purge_20261219`).
* **`$P`'s training scripts as deployed:** glycine offsets since 10-02 (`checks/hbg_deploy_20261002`; `.bak_pre_hbg_20261002`;
  bitwise the old build on ff2.1; the `/beagle3` deployment was not updated then, to be synced from `$P` before pre30's
  benchmark or glpG runs); dt 0.009 (user 10-06; `ConDiv.py` `time_step=0.009`, `STEPS_PER_LINK` 54); `extract_ff.py`
  and `check_step.py` for depth runs (round 4); `training/ConDiv.py` is the FF2 trainer (findings 9v), the FF1-form one
  in `$P/backup_training_ff1form/`. **`validate_ff.sh`** (user 10-05): a converged gate calls `validate_ff.sh <run>
  <ff_name> <checkpoint>`, which extracts the checkpoint, overwrites the force field in `$P/parameters` and the
  `/beagle3` deployment (backed up, md5-verified), moves superseded benchmark directories to `runs_superseded/`, and
  submits 32 Peng arms and 4 glpG chains (patching `seeds/<V>.up` into `seeds/<V>.<ff>.up` on a pristine ff_2.1 gate;
  stops before anything is released if `<V>.<ff>` exists); ~95k core-hours, ~165 G `/project`, ~50 G `/beagle3` per
  candidate. **Submitted from midway3 it fails** (the release happens, validation does not): release from midway2.
  Choosing a release stays the user's. `bench.sbatch`'s `BENCH_RESUBMIT` carries the job's own `ExcNodeList`;
  `bench_run.py` cannot benchmark the FF1-form pre30 (since 09-24). Panels from `submit_new.sh` go to broadwl;
  one sent to caslake needs `--mem`.

---

## 2. THE TWO CAMPAIGNS ARE DIFFERENT SIMULATIONS

Conflating them has caused several errors, including a threshold copied from NP that killed a healthy 6 h glpG block.
**Never transfer settings, thresholds, or analysis between them.**

| | **NP** (`np_1AO6_prod`) | **glpG** (`remd_glpG-*`) |
|---|---|---|
| method | regular MD, 6 independent trajectories, single T=0.8647, no exchange | **REMD**, 28 replicas, T ladder 0.70-0.90, configuration exchange |
| purpose | nanoparticle adsorption footprinting (K190 exposure) | **HDX** protection factors / dG |
| system | 1AO6 albumin 578 res + 5 nm MPA-AuNP, 8608 atoms, box 300 A | glpG 210 res in a POPE/POPG bilayer. **Read the atom count and box from the seed**: 4949 atoms / 279 lipids / box 99.77^2 x 180 A, or the older 4709 / 261 / 99.869^2 x 123.697 A |
| composition | PROTEIN 2890 + GOLD 887 + MPA 203 + ION 4628 (K+ 2423 / Cl- 2205, 0.15 M KCl) | PROTEIN 1050 + LIPID (13 beads each) + ions regenerated at 0.15 M; counts follow the seed generation |
| integrator | **pure velocity-Verlet**, no `/input/brownian` | **MIXED**: ions, lipids and the 630 protein N/CA/C sites on the single-stage g-JF **Brownian** path (4529 of 4949 atoms); the other 420 protein atoms not in `/input/brownian` |
| timestep | **0.001**, settable at runtime | **0.009, HARD-LOCKED** by `/input/brownian/numerical_time_step`; `martini_brownian.cpp:100` throws on mismatch. Friction is tuned against it for lipid D=11.5 um^2/s; **do not change it** |
| detection | non-finite positions OR >=5 stretched bonds | non-finite potential (whole chunk) OR >=5 stretched bonds |

---

## 5. How to check TM helix health (TM1 and TM4)

Run after the first block of any new seed generation or force field, and at every block after. TM1's C-cap (GLY49)
and TM4 (N-cap loop 131-133) are where the old glycine bias failed.

```bash
cd /project/trsosnic/yinhan/checks
source /software/modules/init/bash; module load python/3.9.18 hdf5/1.14.3+oneapi-2023.1
export HDF5_USE_FILE_LOCKING=FALSE
python3 glpg_tm_windows.py      # TM1 30-48 / TM4 134-151 per rotated group, T 0.70 and 0.80, seed first
python3 glpg_ff30_health.py     # also GLY49/GLY133 phi and stretched C-N by residue and replica
python3 gly_tm4_flip.py         # fraction of frames with TM4's helical glycines at phi > 0
```
Both TM scripts read only rotated `output_previous_*` groups (never the live `/output`) and skip `output_previous_0`,
the seed's own block. Pass: TM1 and TM4 mean helix fraction > 0.8 at T 0.70 (phi in [-130,-20], psi in [-90,15]), with
no downward trend across blocks. (The Upside 3 hybrid runs are read by `glpg_u3_block1.py`, TM4 135-151 DSSP alpha at
T 0.70.)

**Three rules earlier versions got wrong** (findings; memory `glpg-vtf-reading-traps`):
* **Dihedral sign.** Use the negated-atan2 form of `check_tm4_ss.py` (as in the two scripts), validated against
  BioPython. The old helper and `check_seeds_current.py` return -phi_std: a healthy helix reads as unfolded.
* **Windows.** The crystal seed has 131-133 and 152 non-helical, so 131-152 caps TM4 at 0.818 and TM1's 29-49 at 0.952.
  Use 134-151 and 30-48.
* **No glycine-phi criterion.** GLY49 and GLY133 are helix caps at phi_std +94 and +142 in the crystal seed; positive
  phi there is native. `check_seeds_current.py` (mirror symmetry of those two glycines) is invalid twice over:
  sign-flipped, and the GLY|X maps are not mirror-symmetric (pre30's `ff_3.0` by training, rama31.dat's by
  measurement), so it reports such a seed BROKEN. Do not gate a submission on it.

---

## 5b. How to check health CORRECTLY (general bond/energy check)

**`isfinite` is not a health check.** At a real glpG failure the environment coordinates were +-4.65e12 A, finite and
destroyed; in a forced NP tear the protein reached 431 broken bonds with the potential still finite at +3e5, so no
energy test fires. Use the broken-bond count (torn 279-431). "Healthy 0-2" holds for the cold rungs only. Measured on
glpG 09-30 (`checks/glpg_cn_control_20260930.log`, every 5th frame): at T 0.70 no frame has 3 or more C-N above 2.0 A,
at T 0.80 ~0.1% do, at T 0.88-0.90 1.5-2.7% under pre30 (`ff_3.0`; `inner_steps` 4, max 10 in one frame) against
1.8-5.1% in the pre-ff3 campaign (`inner_steps` 1, max 13). Local transient tearing at the hot rungs predates pre30: an open integrator
question for the hybrid, not a force-field regression; it does not accumulate (sampled frames return to 0, no
ROLLBACK). The Peng arms (pure Upside) never exceed 1 in any frame.

```python
import h5py, numpy as np
def n_broken(up, group="output", frame=-1):
    with h5py.File(up, "r") as h:
        pos = np.asarray(h[group]["pos"][frame, 0])
        if not np.isfinite(pos).all(): return -1          # -1 => non-finite
        nm  = np.array([x.decode() for x in h["/input/atom_names"][:]])
        pc  = np.array([x.decode() for x in h["/input/particle_class"][:]])
        rid = h["/input/residue_ids"][:]
    prot = np.where(pc == "PROTEIN")[0]
    C = {int(rid[a]): a for a in prot if nm[a] == "C"}
    N = {int(rid[a]): a for a in prot if nm[a] == "N"}
    res = [r for r in sorted(C) if (r+1) in N]
    cn = np.linalg.norm(pos[[C[r] for r in res]] - pos[[N[r+1] for r in res]], axis=1)
    return int((cn > 2.0).sum())
```
Cheap whole-chunk scan (glpG failures go fully NaN, so the scalar potential catches them):
```python
v = np.asarray(h[group]["potential"][:]).reshape(-1);  bad = int((~np.isfinite(v)).sum())
```
Also useful: protein Rg, and `avg_kinetic_energy/1.5kT` at the end of a log (healthy ~ 1.0).

---

## 6. The detection gate and rollback (what "DESTROYED" / "ROLLBACK" in a log means)

- NP `health()`: non-finite positions OR `n_stretched >= NP_CN_COUNT` (5) -> **ends the chain**
- glpG `destroyed()`: non-finite potential anywhere in the chunk OR `n_stretched >= REMD_CN_COUNT` (5) -> **rolls back
  that replica** (driver of 2026-08-12)

**NP**: a trip logs `[np] DESTROYED ...` then `no resubmit`; the job exits rc=0/COMPLETED short of its wall. A
COMPLETED job that did not resubmit means the gate fired: check the log.

**glpG**: a rollback logs `[remd] ROLLBACK #N filename: reason` then `rolled back M/N replicas; continuing chain`. The
chain does not terminate; the NaN output rotates to `output_previous_N` as normal history and the replica restarts the
next chunk from its pre-chunk positions. A replica that keeps blowing up is rolled back repeatedly, not dropped, so a
high rollback count on one file means a persistent physics problem. **Mechanism**: before each chunk `run_remd.py`
snapshots every replica's `/input/pos`; on NaN it overwrites the last `output/pos` frame and `output/potential[-1]`
with the pre-chunk values, so `reseed()` picks up the clean state.

**These drivers are not in git**: `~/project/yinhan/popepopg_REMD_mdw2/run_remd.py` (midway2) and
`~/project/NP-1AO6/run_np_prod.py`, no history. Edit on the cluster; a running job keeps the version it loaded, so
edits take effect at the next block.

---

## 7. If the chain terminates: manual rollback procedure

**glpG (if the chain stops rather than rolling back):** patch the last output frame of each NaN file with the last
finite frame from `output_previous_0` (end of block 1), then resubmit.

```python
import h5py, numpy as np
from pathlib import Path
run_dir = Path("~/project/yinhan/popepopg_REMD_mdw2/<variant>").expanduser()
for fn in sorted(run_dir.glob("*.run.*.up")):
    with h5py.File(str(fn), "r") as h5:
        n_bad = int((~np.isfinite(np.asarray(h5["/output/potential"][:]))).sum())
        has_prev = "output_previous_0" in h5
    if n_bad:
        with h5py.File(str(fn), "r+") as h5:
            prev_pos = np.asarray(h5["/output_previous_0/pos"][-1, 0, :, :])
            last = h5["/output/pos"].shape[0] - 1
            h5["/output/pos"][last, 0, :, :] = prev_pos
            h5["/output/potential"][last, 0] = 0.0
# then: bash ~/project/yinhan/popepopg_REMD_mdw2/submit_remd.sh <variant>
```
**NP**: `run_np_prod.py` `reseed()` is idempotent, so a config with no `/output` but a valid `/input/mom`
(`restart_valid=1`) restarts fine. To reset a chain: `echo 0 > prod/block_count`, `rm -f prod/STOP`.

---

## 8. Known lessons (environment)

Slurm and filesystem:
* **A Slurm controller fault breaks self-resubmitting chains silently** (11-01 21:19 to 11-02 09:43): srun and sbatch
  answered "Unexpected message received". A Peng chunk ends `exit=0` and prints `[bench] resubmitted:` followed by
  `sbatch: error: ...` instead of a job id (30 of pre31's 32 arms); a training link's workers all fail at once and only
  its queued insurance link carries on. At its return the controller stamped every job that ended meanwhile TIMEOUT.
  Read the id on every `[bench] resubmitted` line, not only that the line exists.
* **A chunk can hang after Upside's own `--time-limit`** (12-03): two sc3p chunks reached it at 11:17 on two nodes the
  same minute, then hung until TIMEOUT without `[bench] exit=`, so neither resubmitted (cause not established; a
  `/project` stall suggested). Found five days later. Run each campaign's `submit.sh plan` at every check.
* **Per-user limits on broadwl** (QOS): 100 nodes, 100 running jobs, 2800 CPUs. The node limit counts distinct nodes
  (two 14-CPU jobs share one), and a limit-held job gets no reservation, so one-node chains that resubmit within
  seconds keep their slots and a 29-node link can wait a day (11-29). The nice orders the queue but frees no slot.
  `scontrol top` is denied, midway2 has no `enable_user_top`, and a user cannot lower a nice again: put a job first by
  raising the others' nice (undo `scontrol update JobId=<id> Nice=0`). Slurm's job-size factor ranks wide jobs above
  ours.
* **A training chain insures itself** (ff30_basin): every link queues its `afterany` successor before it trains;
  `--no-requeue`; the successor resumes from the newest checkpoint after deleting the half-written step; a worker
  whose `srun` never started is relaunched (twice at most); three links from the same step stop the chain. The gate
  job has no successor.
* **A dead Pool child hangs a training step until the link's wall** (10-29, `ff311_glypair` step 34): when a
  `compute_divergence` Pool child dies (glibc double free), `pool.map` waits forever, the srun step stays RUNNING at
  0% CPU and the insurance never fires. Sign: one protein without `divergence.pkl` hours after the others; the child's
  message is in `<protein>.output_worker`. Copy the protein's step files aside, then `scancel <link>.<srun step>` for
  that worker; the link exits FAILED and the insurance reruns the step.
* **A 54-step link times out when steps run long** (10-07): `STEPS_PER_LINK=54` assumes ~36 min a step; the successor
  resumes, losing the half-written step.
* **Size wall time to the work; long requests do not backfill on broadwl** (10-01): 24 h panel jobs estimated 1.5-2
  days out started within the hour at 4 h; the benchmark runs 12 h jobs with ~10.5 h chunks; a 12-node link queued 21 h
  at 36 h started 3 h after a cut to 5 h (11-26). `scontrol update` can only lower a limit, so size it at submission.
  (12-12: with fairshare spent, 1-12 h jobs got the same start.)
* **A script that submits another job must unset `SLURM_MEM_PER_NODE`, `SLURM_MEM_PER_CPU` and `SLURM_MEM_PER_GPU`**
  (or match the child's memory-request type), or every `srun` of the child dies with `... are mutually exclusive`
  (findings 10.1; again 11-30, the ff3.0 training's gate-launched chain and its successors: resubmit from a login shell).
* **Slurm snapshots the batch script at submission.** A requeue reruns it with its original arguments; an edit does not
  reach queued jobs; a running job resubmits from Slurm's spooled copy. Chain scripts carry `--no-requeue` and resolve
  the newest checkpoint at run time; after an edit, cancel and resubmit queued successors (`scontrol write batch_script
  <id>` shows what a queued job will run). Findings 10.2.
* **`--export` with a comma-separated value splits it** (12-12: L2's excluded-residue list); pass such lists otherwise.
* **Cancel a chain's PENDING successor before its running link**, then check `squeue`.
* **SIGBUS on several nodes at once is a transient `/project` outage**: 0-byte `*.output_worker`, no traceback, a
  successor dying in its first second. Resume; exclude nothing. Findings 10.3.
* **One login node's `/project` can hang while the other's works** (10-07): on midway2-login2 every lookup under
  `/project/trsosnic/yinhan` sat in D state while login1 answered. `timeout` cannot kill a D-state process and `ps` on it
  hangs, so test with `timeout 15 ls <dir>` once, then route through login1: `ssh ... midway2.rcc.uchicago.edu 'ssh -o
  BatchMode=yes midway2-login1 bash -s' < script.sh`, rsync with `-e "ssh -o BatchMode=yes -S ~/.ssh/cm-mdw2.sock
  yinhanw@midway2.rcc.uchicago.edu ssh -o BatchMode=yes"` and host `midway2-login1`.
* **A failed worker fails the step** (`ConDiv.py` raises; a partial step is a different objective). `srun: Job
  credential expired` at launch is a race, not a node fault; the trainer relaunches twice, and when both land on one
  node the link ends and the successor resumes (twice on midway2-0088, its record).
* **Node exclusions are per record of failures** (§0d). The NODE_FAILs of 10-02 to 10-09 were one fault on the 9 nodes
  whose slurmd started 10-01 18:10:54; a group event is not one node's record. Slow nodes with normal physics (0328,
  0466) were excluded on repeated records.
* **`sbatch --test-only`'s start estimate is no guide to the real wait.** midway3 gives a new job no start estimate for
  its first 20 minutes (`bf_min_age_reserve=1200`); not a sign it is unschedulable.
* **`/beagle3` can be slow for small-file writes** (09-28: 200 one-line files in 51-503 s) and its inode quota can fill
  (10-24: glpG could not write `block_count`, Peng chunks died in 9 s with no log). Pre-create `runs/<tag>/input`
  before a mass submission there (a makedirs race).
* **Do not tell the clusters apart by `/software/modules/init/bash`** (it exists on midway3); `training/env.sh` tests
  for the tree venv's interpreter. Never pipe `source env.sh` (a subshell loses the environment).
* **Delete a half-written minibatch directory before resuming** (a stale `divergence.pkl` is reused). **Hand-check
  success-only end-of-chain branches**, which never run until the end. A partial aggregate mean is not a result.
* **Midway3 home quota is 30 G**; jobs fail oddly when it fills. **`sacct` on midway3 can hold zombie RUNNING rows**;
  `squeue` is the authority. **Exclude midway3-0014.**

Login nodes and shells:
* **Login-node `/tmp` is per node** and reconnects land on different ones: put what you read again on `/beagle3` or
  `/project`, prefer `sbatch` over `nohup`, and run no scripts from `/tmp`.
* **A stray module in the working directory shadows the stdlib** (an `inspect.py` broke `import numpy`).
* **`pgrep -f <name>` matches your own shell command**, so a dead job looks alive; match the interpreter, check the
  output file, or use a Slurm job id.
* **The shared venv is Python 3.9 / NumPy 1.23**: `str | Path` needs `from __future__ import annotations`.
* **midway2's site GROMACS is unusable**: use `/project/trsosnic/yinhan/gmx2024`. The HDX pipeline runs only on midway3
  (`.venv_el8_py311_bak`); a renamed venv's `bin/activate` still hardcodes its old `VIRTUAL_ENV`.
* **midway3-login1 has no `/beagle3` mount** (11-09): copy a script that lives on `/beagle3` md5-equal to midway3's
  home (`~/e2a_submit/`) and submit that copy (its paths are absolute); read `/beagle3` through midway2 meanwhile.

Simulations:
* **Draw a fresh seed per chunk** in any chunked runner: a constant `--seed` makes every chunk replay the first chunk's
  noise (Peng chains to 12-09) and a rollback re-run the identical failing chunk (the 08-13 detergent campaign).
* **NP dt hard limit 0.001** (dt 0.005 blew up the backbone during unfolding). **Do not transfer thresholds between NP
  and glpG** (a CN_MAX from NP false-positived on a healthy glpG chunk and cost a 6 h block).
* **glpG NaN spreads through REMD exchange** to every replica within ~60 steps (`NaN < 0.f` is false); the
  `!isfinite(lboltz_diff)` fix and the per-chunk rollback driver address it. **A green exit code means nothing** for a
  self-submitting REMD job: read DESTROYED/ROLLBACK counts and physical observables.
* **glpG requeues do not advance `block_count`** (fixed 09-30): `run_remd.py` keeps the block's job id in
  `<V>/block_jobid` and increments only for a new id. On Upside 3 hybrids a NODE_FAIL requeue restarts block 1 from the
  prep checkpoint, overwriting the replica files (§1 Line 2).
* **glpG: patch the LIVE seeds** (they carry `inner_steps = 4`); prove the method by an ff_2.1 round trip on a pristine
  seed. A release removes each ~150 GB variant directory before resubmitting it. Skip `output_previous_0` (the frozen
  seed block).
* **Identify a `.up`'s force field by least-squares match of its baked tables to `sidechain.h5`** (scale 1.000000), not
  by hash. Hybrid runs prepared before 12-23 carry ff_2.1's `martini.h5` whatever their force field; since then each
  force field has its own.
* **Live dynamics show as internal Kabsch CA-RMSD growth** (frozen = 0.000 A), never by `current_stage`; read only
  `output_previous_*` of a live `.up`, with `HDF5_USE_FILE_LOCKING=FALSE`.
* **Runs branched from a shared checkpoint do not test reproducibility**; branch at step 0. Independently trained force
  fields are different Hamiltonians and are never pooled.
* **An arm that ends a frame short** runs a 200-unit last chunk whose `output` holds 2 frames: read its health on the
  main chunk `output_previous_0`.
* **NP:** the box must exceed the molecule's extent plus the 12 A cutoff; the Rg in `np.<jobid>.out` is not
  minimum-imaged (measure adsorption by backbone contacts with the MPA shell, atoms 3750:3950); a restart frame must
  pass a stricter test than detection; `NP_TEMP` is Peng's FF2 calibration and must be redone for a new force field.
* **HDX figures:** keep continuous off-scale excursions and `Y_LIMITS=(-20,30)`, and never render censored amides as
  carets or bounds (user-directed). Cluster HDX scripts drift from the repo; re-upload before trusting results.
* **A faulted GPU keeps its job RUNNING** (midway3-0286, PCI `2F:00.0`, 11-09): the process holds one CPU at 100% and
  crawls (17 min a seed became 2 h 44 min). Signature: `srun --jobid=<id> --overlap -n1 nvidia-smi
  --query-gpu=pci.bus_id,pstate,clocks.sm,power.draw,utilization.gpu --format=csv` reads "System is not in ready state"
  for clocks and "Unknown Error" for power at 0%; an early sign is a first `--check` several times slower than the
  others'. Do not pool its samples; exclude the node until RCC repairs it. midway3's `/tmp` epilog can stop GPU jobs
  (findings 10.55); a node whose `$SLURM_TMPDIR` is in RAM counts an extracted venv against the job's memory.
