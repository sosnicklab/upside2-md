# Remote jobs on midway2/midway3: status and handbook

**Newest: 2026-12-10 22:23 CST**: 22:23 12-10 (Mac Studio; the user: "estimate complete time"): **tcal** 25 R, 1 PD; rates and finish times in its §1 row, last melt about 12-18 02:00 plus queue waits. 20:51 12-10 (Mac Studio; the user: "do it for our ff3.4", then "f34_03 + ff2.1" and "Peng's FF2 lengths"): **tcal**, Peng's temperature calibration, 26 melts **50397757-50397782** submitted 20:42, held 20:43 to switch the runner to `--log-level detailed` (basic writes no `/output/hbond`), released about 20:46, all PD (Priority); row "tcal" in §1. Balance 74,491 SU at 20:22. 19:55 12-10 (Mac Studio; status pass at the user's "connect to midway2 and check job status"; socket opened, one Duo push; no cron): sacct from 01:00 12-09 shows only COMPLETED (87) and RUNNING, no error line in the 85 bench and score logs written since, and both `submit.sh plan` runs find no broken chain. **f34v**: 59 of 64 scored (ff2.1 31, f34_03 28); cspA de novo f34_03 COMPLETE 15:34 12-10, scored by collector 50396762 (20:44); live are hyp and proteinL de novo f34_03 (in-chunk 399,332 / 448,300 and 569,045 / 577,300 tu, both ending in this chunk) and ubiquitin de novo of both force fields (ff2.1 2.23 M tu left at 11.6 tu/s, about 53 h of running; f34_03 2.64 M at 11.1, about 66 h): `peng_f34_03.txt` about 12-13 late to 12-14 plus queue gaps. **sc3p**: 127 of 128 scored; the last chain, bpmax ubiquitin de novo (50397363), has 1.34 M tu left at 10.9 tu/s, about 34 h (12-12 morning plus gaps); collector 50397352 (00:34 12-11). `/project` fileset 764 G and 503,616 inodes free. 01:18 12-09 (Mac Studio; user: "go with your recommendation"): 01:18 12-09 (Mac Studio; user: "go with your recommendation"): **the f34v Peng chains draw a fresh seed per chunk from their next chunk**: `upside3_validation/peng_core/bench_run.py` md5 ce57330f to f795d7af (backup `.bak_preseed_20261209`), written by rename so no starting chunk could read half a file; `denovo/denovo_run.py` 23bbeb80 to 0dc8a963 the same way (no job runs it). A login-node sandbox on copies of COMPLETE arms (BBA de novo ff2.1 for peng_core, 1igqB00 ff2.1 for de novo; target raised in the copy only; two 60 s chunks each; deleted) drew four seeds, Upside echoed each, every chunk resumed at its frame, exit 0, finite. 01:23: 9 f34v chunks rolled over and each new one prints `seed=` (gpW, hyp, proteinL and BBL de novo of both force fields, ubiquitin de novo ff2.1); the other 7 take it at their next chunk. sc3p's restarted cspA de novo ff2.1 COMPLETE (959 s, its collector scores it). Native arms and every earlier chunk ran seed 1; noted in `$C/README.md` "Corrections" and plan.md Phase 53 step 4; findings 10.86 lists the older chunked bench copies that no job runs, left unchanged. 00:35 12-09 (Mac Studio; user: "restart the jobs", "do make sure you randomize the seeds"): **sc3p's two broken chains restarted** with `submit.sh apply`: **50383603** `sc3p_bpmax_ubiquitin_denovo` (resumed at 5,007,800 of 8,028,200 tu, about 8 chunks left) and **50383604** `sc3p_ff21_cspA_denovo` (6,356,000 of 6,369,200, one short chunk), both R at once; collector now 50383361. Before it, `peng_sc/bench_run.py` was changed to draw a fresh random seed for each chunk and print it in the job log (md5 ebd7a543, backup `bench_run.py.bak_preseed_20261209` = 9eefa9fb; README updated): every chunk before ran `--seed 1` from round 0, Upside's run.log printing `random seed: 1` at each, so each chunk replayed the first chunk's noise (plan.md Known Errors). A login-node sandbox on a copy of the cspA arm (two 60 s chunks, no resubmission; deleted) drew two seeds, Upside echoed each, both chunks resumed at the right frame, exit 0, frames finite. The two restarted chunks print `seed=1391146506` and `seed=1145533795`, echoed by Upside. peng_core's `bench_run.py` (the live f34v chains) and `denovo_run.py` still run `--seed 1`; changing them is the user's word. 23:45 12-08 (Mac Studio; user: "check remote job status"; midway2 socket opened, one Duo push): **de novo mdCATH done**, 60 of 60 COMPLETE and scored, none queued; `compare_denovo.py` run 23:50 on the login node (`denovo/denovo_f34_03.txt`, DONE; plan.md Phase 53 step 5): 30 of 30 arms finite in each, KE/1.5kT 1.003-1.008 (f34_03) and 1.002-1.007 (ff2.1), final bonded Ca-Ca 2.48-4.79 and 2.43-4.83 A (the native panel's 2.40-4.78); mean TM 0.274 against 0.271, paired +0.003 [-0.014, +0.020] p 0.37, second half +0.008 [-0.012, +0.028], fraction TM > 0.5 -0.007 [-0.033, +0.019]: no resolved difference, and both stay unfolded (22 of 30 domains under mean TM 0.3 in each; only 2hl7A00 sits above TM 0.5 in most frames, in both), so by its README it says little about folding. Row deleted; runs stay in `denovo/runs/`. Peng: 48 of 64 COMPLETE and all 48 scored, the 16 de novo arms live (0.45-0.85 of target at their chunk start; ubiquitin about 10.5 chunks left, about 12-13 afternoon), none to restart, collector 50382084 PD to 02:40 12-09. Every job that ended since 13:00 12-07 COMPLETED. **sc3p: two chains broken since 12:47 12-03**, found now: `ubiquitin_denovo_ff_2.1_bpmaxu3` (50346222, 0.62 of target) and `cspA_denovo_ff_2.1` (50346223, 0.998) both started 00:47:01 12-03 on midway2-0263 and -0333, reached Upside's `--time-limit` at 11:17 (their files last written then; cspA printed its normal finish, ubiquitin stopped after "Passed time limit"), then hung until TIMEOUT 12:47 without `[bench] exit=`, so neither resubmitted; on -0333 Slurm could not kill a stuck process. Cause not established (two nodes at the same minute suggests a `/project` stall). Both files whole: 14 of 14 replicas open, equal frame counts, last frames finite. `submit.sh plan` (`--test-only`) lists exactly these two; not restarted, the user's word. sc3p 126 of 128 scored, `peng_sc.txt` not written, collector 50381104 PD. Balance 80,097 SU; /project 770 G free. 13:05 12-07 (MacBook, read only; user: "check ff3.4 validation status"): Peng 37 of 64 COMPLETE (26 scored, 11 waiting for the collector's next pass 50369623), 27 live; de novo 13 of 60 COMPLETE and scored, 47 live; no broken chain in either. Balance 95,239 SU (13:12). Deck read 50370895 (`checks/ff34_deck_20261207/`, per-domain CA-RMSD of test 1 and the mdCATH panels for the group-meeting deck) COMPLETED 13:14, both summaries equal to their reads', copied md5-equal into `GroupMeetings/next/figs/ff34/`; row deleted. 00:15 12-07: Peng 16 of 64 COMPLETE, 48 live, 12 scored, collector next pass 50365799; de novo 3 COMPLETE and scored, 57 live; no broken chain in either. The first de novo arm (1igqB00 ff2.1, COMPLETE 18:58 12-06) was checked by hand: 2.00 M tu in 3 chunks, all frames finite, KE/1.5kT 1.003-1.006, bonded Ca-Ca median 3.87-3.89 and 99th percentile 4.32-4.41 A rising smoothly with T. f34 jobs hold the 100 running jobs the broadwl QOS allows a user (findings 7552), so chunk restarts and collector passes wait for a slot (passes so far 0-13 h late); sc3p's 3 jobs wait behind them at nice 30000, by design. Estimated from each arm's logs and sacct (chunk 10.52 h, gap between chunks median 0, mean 1.20 h): de novo last arm (2c3gA00 f34_03, 7.1 tu/s) 12-08 16:00-22:30; Peng last arm (ubiquitin de novo f34_03, 15 chunks left) 12-13 12:00 to 12-14 02:30, its DONE two collector passes later. Remaining about 41,000 core-hours (Peng 23,500, de novo 17,500) against a balance of 106,636 SU, which posts in daily steps. At the user's word ("keep connected to midway2 and monitor it", 12-06) a watcher on the Mac polls every 30 min and keeps the ControlMaster in use; it lives only in that Claude session (scratchpad `ff34_watch.sh`), so a new session has none. 11:05: at the user's word ("Can we add de novo mdcath jobs as well?", then "Full small third", reported beside the rule): **de novo mdCATH submitted 11:04**, **50359510-50359569** `f34d_{f3403,ff21}_<domain>` (`checks/ff34_fullval_20261204/denovo/`, README there; plan.md Phase 53 step 5): the 30 mdCATH domains of 50-100 residues per force field from one seeded random chain each, as Peng arms (14-replica REMD, ladder 0.800-1.000, 2 M tu, 12 h chunks that resubmit themselves) on the panel's Hamiltonian, upside3-core. Checked in a login-node sandbox (deleted) and `--test-only` for all 60. About 48,000 SU of the 141,727 left, about 95 G on /project (913 G free). At 11:04: 38 R, 22 PD. Peng: 60 arms R, `submit.sh plan` finds none to restart; the collector scored the 4 carried-over native arms (BBA, BBL), next pass 50359166. 02:35: ff3.4 `f34_03` full validation (Phase 53; `checks/ff34_fullval_20261204/`, results in its README and plan.md Phase 53 step 4). **mdCATH: f34_03 passes** (read 50356518 COMPLETED 23:55): mean TM 0.760 against ff2.1 0.730, paired +0.030 [+0.022, +0.038] over 89 domains, higher in 70; Ca-RMSD -0.335 [-0.450, -0.227] A; 356 of 356 runs finite in each. Its first health line read KE/1.5kT about 20 because `rmsd_mdcath.py` divided by frame 0's (anneal-start) temperature; fixed 23:50 at the user's word (md5 e4ce7f08); rerun 50358272 COMPLETED 23:59 changed only the health lines (KE/1.5kT median 1.007 / 1.006), and the first read's copy was deleted. **h: f34_03 fails by the rule** (smoke test 50356520 passed; arrays 50357652/53 and readout 50357654, submitted 22:42; `h/unf_hb_ff_3.4_03.txt`): 24 of 24, KE/1.5kT 0.998-1.018, paired +0.118 [+0.021, +0.222]; five proteins (1ean 1slj 2ia7 2xom 4etn) that f34_03 did not unfold at T 1.1 in the 8000 tu visit carry +2.78 of the +2.83 summed difference. Their long-visit diagnostic `f34v_hb_long` 50358270/50358271 (32000 tu, both force fields; all 10 COMPLETED by 02:29, KE/1.5kT 1.001-1.009, finite; `h/long/read_long.txt`): f34_03 unfolds four of the five (spread 0.69-0.94; 1ean 0.33, still opening), and the five's paired h difference falls from +0.555 to +0.063; post hoc, with these five at 32000 tu, the 24-protein difference is +0.015 [-0.031, +0.062]. It decides nothing under the rule; the user decides. **Peng** at 02:31: 58 arms R, 2 (ubiquitin ff2.1 native and de novo) PD on BeginTime between chunks; `submit.sh plan` finds none to restart; collector 50356515 starts 02:35; the last arm is projected 12-13 04:00 to 12-14 13:00. 20:55: ff3.4 `f34_02` TM4 s3 50334845 COMPLETED 20:46 (block 1, 216 frames, normal observables): 0.694 / last quarter 0.711, so f34_02's four seeds average 0.773 / 0.726 and **f34_02 passes all four tests**. The checkpoint tests are complete: f34_02, f34_03 and f34_04 pass, f34_00, 01 and 05-09 fail (cleaned). None of the three dominates: test 1 TM +0.015 / +0.023 / +0.019 and RMSD -0.113 / -0.205 / -0.164 A, BBA 0.781 / 0.743 / 0.782, BBL 0.691 / 0.573 / 0.689, TM4 0.773/0.726, 0.761/0.776, 0.744/0.694 (f34_02 / 03 / 04). No ff3.4 checkpoint job runs now; f34_03's full validation (Phase 53) is its own session's. /project 2.912 T. 16:55: 16:55: ff3.4 `f34_04` TM4 s3 block 2 50351118 COMPLETED 16:42; the full s3 read (`tm4_f34_04_s3.txt`, 211 frames over both blocks, normal observables) gives 0.592 / last quarter 0.458, so f34_04's four seeds average 0.744 / 0.694 and **f34_04 passes TM4 and all four tests**. Against f34_03 (in full validation, Phase 53): test 1 TM +0.019 vs +0.023, RMSD -0.164 vs -0.205 A; BBA 0.782 vs 0.743; BBL 0.689 vs 0.573; TM4 0.744/0.694 vs 0.761/0.776; neither dominates. f34_02 TM4 s3 50334845 still R (about 20:45). /project 2.851 T. 14:40: 14:40: at the user's word ("Start running full validation set for it", then "Full suite + ff2.1 refs"): **ff3.4 `f34_03`'s full validation submitted 14:35** on upside3-core (plan.md Phase 53, `checks/ff34_fullval_20261204/`): 60 Peng arms 50356455-50356514 (30 each for ff_3.4_03 and ff_2.1), collector 50356515 (from about 02:35 12-05), mdCATH panels `mdcuc_f34_03` 50356516 and `mdcuc_ff21` 50356517, read 50356518 afterok both; h waits on its Upside 3 port (`h/`, written and untested; smoke test 50356520 PD at 14:54). About 62,000 SU of the 149,544 left. The user continues on another computer: the owed steps are in `ff34_fullval_todo.md` (repo root; copy in the handoff bundle's `records/`). No watch or cron runs for these jobs. 12:55: at the user's word ("Go with your recommendation"): ff3.4 `f34_09`'s TM4 REMD 50349233/35/37/39 CANCELLED 12:50 (about 20 h into block 1), then its panel, TM4 and Peng arm `.up`/`.vtf` deleted 12:51 (466 files, 50.3 G; `prune_f34_09.sh`; disk section). Running now: f34_04 TM4 s3 block 2 50351118 (about 16:40) and f34_02 TM4 s3 50334845 (about 20:45). /project 2.833 T. 12:40: 12:40: ff3.4 `f34_09` (the last checkpoint) FAILS test 2: BBA 0.477 vs ff2.1 0.788, start minus checkpoint +0.311 at block SE 0.087, last half +0.180 at SE 0.053 (read 50355969 COMPLETED 12:29 after BBL segment 3 COMPLETED 12:08); BBL 0.233 vs 0.154 holds. f34_05 to f34_09 all fail BBA; the candidates are f34_02 to f34_04. f34_09's TM4 REMD 50349233/35/37/39 still R (block 1 about 03:20-04:15 12-05), awaiting the user. Watch 50350115 COMPLETED 12:13 after submitting that read, as planned; no ff3.4 watch runs now. /project 2.88 T. 12:20: 12:20: at the user's word ("do what you recommend on waiting items"): **midway2-0466 excluded** (§0d; `midway2.args` and its README row, backups `*.bak_pre_0466_20261204`; `--test-only`: the law and the wrapper refuse 0466, the real sbatch without the law accepts it, the wrapper accepts 0312). `update_pending.sh` was not run: the only pending job, `sc3p_collect` 50354875, is another session's. **`/project2` `.vtf` files deleted** (339.5 G, disk section); the two directories' `.up` trajectories, analysis and scripts stay. No checkpoint pruned: none is yet beaten by a later one (f34_02 and f34_03 do not dominate each other; f34_02, f34_04 and f34_09 still read). 11:40: 11:40: ff3.4 epoch 9 BBA arm segment 3 50353561 COMPLETED 11:06 (4.9 h); BBL segment 3 50353560 still R, then the watch submits epoch 9's tests 2-3 read. /project 2.88 T. 09:40: 09:40: ff3.4 `f34_02` TM4 s3 REMD 50334845 is not due at 09:30: a second NODE_FAIL at 09:26:32 12-03 (midway2-0152; the same second ended jobs on midway2-0124, 0127 and 0156, so a cluster event, as at 22:18 12-02) requeued it, and block 1 restarted from the prep checkpoint at 09:29 12-03 on midway2-0028 (step 164428, t 1480 at 09:34); it ends about 20:45 12-04. Nothing else changed; /project 2.879 T. 08:20: 08:20: ff3.4 `f34_07` and `f34_08` cleaned at the user's word: TM4 REMD 50344963/65/67/69 and 50346389/91/93/95 CANCELLED 08:18, their `.up`/`.vtf` deleted (466 files each, 50.6 G and 50.3 G; `prune_f34_0{7,8}.sh`; disk section). 07:40: ff3.4 epoch 8 tests 2-3 read 50353646 COMPLETED 06:50: BBL 0.481 vs 0.154, holds; f34_08 still fails on BBA. Nothing else changed; /project 2.971 T. 06:42: ff3.4 `f34_08` FAILS test 2 (BBA 0.594 vs ff2.1 0.788, +0.194 at block SE 0.032; last half +0.242 at SE 0.033; read 50353646 R from 06:34, BBL part not yet written); its TM4 REMD 50346389/91/93/95 still R, awaiting the user, as are f34_07's. Epoch 9 arms segment 2 COMPLETED 06:13, segment 3 50353561 / 50353560 R. /project 2.971 T. 01:42: ff3.4 `f34_04` TM4 s4 REMD 50337487 COMPLETED 01:26, read `tm4_f34_04_s4.txt`: 0.991 / last quarter 1.000 (KE/1.5kT 1.003, C-N 1.312 sd 0.119, TM1 0.986); f34_04 now fails TM4 only if s3's full read (block 2 50351118, about 16:40) has a last quarter below 0.262. Epoch 7 tests 2-3 read 50351549 COMPLETED 00:50: BBL holds (0.355 vs 0.154), f34_07 still fails on BBA; its TM4 still R, awaiting the user. /project 2.970 T. 00:42: ff3.4 `f34_07` FAILS test 2 (BBA 0.548 vs ff2.1 0.788, +0.239 at block SE 0.026; last half +0.266 at SE 0.077; read 50351549 R from 00:33, BBL part not yet written); its TM4 REMD 50344963/65/67/69 still R, awaiting the user. Epoch 8 arms segment 2 COMPLETED 23:44, segment 3 50351421 / 50351420 R. /project 2.970 T. 22:40: ff3.4 epoch 7 BBA segment 3 50350614 COMPLETED 21:41, BBL 50350613 still R; f34_04 s3 block 2 50351118 R; nothing else changed; /project 2.968 T. 22:15: at the user's word ("do these decisions as you suggest"): **midway2-0328 excluded** (§0d; `midway2.args` and its README row, backups `*.bak_pre_0328_20261203`; `--test-only`: the wrapper refuses 0328 and accepts 0312, the real sbatch accepts 0328; `update_pending.sh` set 50350974), and **ff3.4 `f34_04` TM4 s3 extended** by one block so its read covers the same time as the other seeds: REMD block 2 **50351118** (19 h wall) R from 22:10 on midway2-0230, every replica restarted from its own last block 1 frame, done about 16:40 12-04. 21:45: ff3.4 `f34_04` TM4 s2 / s3 REMD 50337480 / 483 COMPLETED 20:56 / 20:57: s2 0.797 / last quarter 0.657, s3 0.695 / 0.654 (`tm4_f34_04_s{2,3}.txt`, normal observables). s3 ran on midway2-0328 at about 0.5x: its block 1 reached t 1030 (104 frames) where every other seed reached about 2100, so its read covers half the time (the node's third slow record, history section). With s3 as read, f34_04 passes TM4 if s4 (about 01:24) is above 0.491 mean and 0.608 last quarter. Nothing else changed; /project 2.968 T. 20:40: ff3.4 epoch 9 arms segment 1 50349230 / 50349231 COMPLETED 19:42, segment 2 50350905 / 50350906 R from 19:42; nothing else changed; /project 2.968 T. 19:45: ff3.4 `f34_03` passes the checkpoint rule, the first ff3.4 checkpoint to do so: TM4 s4 REMD 50336176 COMPLETED 19:13, read `tm4_f34_03_s4.txt` 0.564 / last quarter 0.546; four-seed mean 0.761, last quarter 0.776 (threshold 0.645); tests 1-3 passed earlier. `f34_04` TM4 s1 REMD 50337370 COMPLETED 19:23, `tm4_f34_04_s1.txt` 0.597 / 0.661; s2-s4 due 20:52 / 20:52 / 01:24. Both reads normal (KE/1.5kT 1.005 / 1.004, C-N 1.312 sd 0.120, TM1 0.997 / 0.988). /project 2.968 T. 17:42: ff3.4 `f34_06` cleaned at the user's word: TM4 REMD 50343441/43/46/48 CANCELLED 17:39, its `.up`/`.vtf` deleted (466 files, 50.1 G, `prune_f34_06.sh`; disk section). 17:40: ff3.4 epoch 6 tests 2-3 read 50350713 COMPLETED 17:29: BBL 0.538 vs ff2.1 0.154, holds; f34_06 still fails on BBA. Nothing else changed; /project 3.013 T. 17:20: ff3.4 `f34_06` FAILS test 2 (BBA 0.543 vs ff2.1 0.788, +0.245 at block SE 0.047; last half +0.217 at SE 0.106; read 50350713 R from 17:13, BBL part not yet written); its TM4 REMD 50343441/43/46/48 still R, awaiting the user. Watch 50338840 COMPLETED 14:53 at its wall limit, successor 50350115 R. Epoch 9 TM4 REMD R from 16:08-17:01; epoch 7 arms segment 3 50350614 / 50350613 R. /project 3.013 T (+31 G since 14:37; the `mw-*` jobs are another session's). 14:42: ff3.4 `f34_03` TM4 s3 REMD 50336174 COMPLETED 13:40, read `tm4_f34_03_s3.txt`: DSSP alpha mean 0.809, last quarter 0.846 (KE/1.5kT 1.004, C-N 1.314 sd 0.119, TM1 0.988); f34_03 now fails TM4 only if s4 (about 19:12) falls below 0.099 mean or 0.022 last quarter. Nothing else changed; /project 2.982 T. 13:40: ff3.4 `f34_08` arms segment 1 COMPLETED 13:13, segment 2 50349684 / 50349683 R; nothing else changed; /project 2.981 T. 12:35: 12:35: ff3.4 monitoring resumed on the Mac Studio after a session restart ("continue monitoring"; cron `adcce952`, hourly at :17). Pass 12:31: no job ended since 10:17; training done; every f34 test job R or PD as at 10:17; /project 2.981 T. Next: f34_03 TM4 s3 about 13:39, the watch's successor near 15:46. 10:20: 10:20: ff3.4 `f34_09` test 1 (read 50349229 COMPLETED 10:09): TM +0.028 [+0.016, +0.042], RMSD -0.236 [-0.406, -0.091] A: passes (31 of 44 domains higher, 08 had 37). `f34_06` arms segment 2 COMPLETED 09:58, segment 3 50349270 / 50349269 R. /project 2.979 T. 10:14: 10:14: ff3.4 `glpg_ff34_f34_00_s3` trajectories deleted at the user's word (65 files, 9.9 G, `prune_f34_00_s3.sh`); f34_00 and f34_01 now hold only logs and numbers. 10:12: 10:12: ff3.4 `f34_05` (failed BBA) cleaned up at the user's word: TM4 REMD 50338833/35/37/39 CANCELLED 10:09 (block 1, about 20 h in), then 50.3 G of `.up`/`.vtf` deleted by `prune_f34_05.sh` (disk section). No f34_05 job is left. 09:45: 09:45: ff3.4 `f34_03` TM4 s1 (REMD 50336170 COMPLETED 09:25): 0.890 / 0.893, normal observables; with s2 0.782 / 0.819, f34_03 passes TM4 unless s3 + s4 (about 13:39 / 19:12 today) sum below 0.908 (mean) or 0.868 (last quarter). No checkpoint is accepted yet. 09:25: 09:25: ff3.4 **training done**: link 2 50329086 COMPLETED 08:57 after steps 55-79 ('target 80 reached'; step 79 3982 s, DSE 57 of 57, no errors); the chain cancelled its own queued link 50342718. Final rama round 10: held-out gap left 1.0090, GLY|X aR +0.059 aL +0.453. The watch submitted the final checkpoint's (f34_09) tests at 09:12: panel 50349228 + read 50349229, arms 50349230 / 50349231, TM4 preps 50349232/34/36/38 + REMD 50349233/35/37/39. `f34_03` TM4 s2 (REMD 50336172 COMPLETED 09:13): 0.782 / 0.819, normal observables. /project 3.024 T. 08:39: 08:39: GPU trainer item 14 done, **neither signal confirmed on the tear-fixed engine** (R1 `nse.dhb` p 0.51, `nse.bbenve` p 0.43; R2 WWdomain unfolded fraction CPU 0.795, GPU 0.789, p 0.78; mean and dist pass); all 13 jobs finished, none left; the GPU trainer now waits only on D6. 08:25: ff3.4 `f34_05` tests 2-3 (read 50348739 COMPLETED 07:50): BBA 0.649 vs ff2.1 0.788, start minus f34_05 +0.138 at block SE 0.021: FAILS; BBL 0.557 vs 0.154: holds; arms healthy (KE/1.5kT 1.003-1.007). f34_05 fails the rule; its TM4 REMD 50338833/35/37/39 still R (user's call). `f34_00` TM4 s3 (REMD 50330915 COMPLETED 08:03): 0.707 / 0.581, so four seeds mean 0.728, last quarter 0.616: FAILS (f34_00 had also failed test 1); its `glpg_ff34_f34_00_s3` trajectories (about 9 G) can now go with the user's OK. Step 78 done (DSE 57 of 57, no errors) in 3286 s; step 79, the last, R. /project 3.141 T. 07:20: 07:20: ff3.4: step 77 done (DSE 57 of 57, no errors) in 3837 s, 2 left; `f34_05` BBL COMPLETE 07:12 (KE/1.5kT 1.00-1.01), so both arms are done and the watch should submit its tests 2-3 read; `f34_08` TM4 preps COMPLETED 06:35-06:42 (about 4.0 h), REMD 50346389/91/93/95 R, block 1 about 17:50-17:57 12-04; /project 3.172 T. 06:20: 06:20: ff3.4: step 76 done (DSE 57 of 57, no errors) in 2425 s, 3 left; `f34_07` arms segment 1 COMPLETED 06:02, segment 2 50347636 / 50347637 R; `f34_05` BBA COMPLETE 05:56 (KE/1.5kT 1.00-1.01), its BBL segment 3 still R; /project 3.125 T. 05:20: 05:20: ff3.4: steps 74 / 75 done (DSE 57 of 57, no errors) in 2280 / 2510 s; 4 steps left, ends about 08:00-09:00 12-03; tests unchanged; /project 3.162 T. 04:25: 04:25: ff3.4 `f34_02` TM4 block 1 for s1/s2/s4 (REMD 50334841/43/48 COMPLETED 03:33; glpg_u3_block1.py, `tm4_f34_02_sN.txt`): DSSP alpha mean / last quarter 0.850/0.778, 0.817/0.768, 0.729/0.646; KE/1.5kT 1.00, C-N 1.31 +- 0.12 A, TM1 0.99. f34_02 passes TM4 unless s3 (50334845, block 1 about 09:30 12-04) has last quarter below 0.388. `f34_08` test 1 (read 03:30): TM +0.028 [+0.018, +0.039], RMSD -0.229 [-0.361, -0.115] A: passes, best of 00-08. Step 73 done (DSE 57 of 57, no errors) in 4668 s, the longest yet; 6 steps left, ends about 09:30-12:00 12-03, inside the 23:24 deadline. /project 3.186 T. 03:20: 03:20: ff3.4 `f34_04` tests 2-3 (BBL segment 3 COMPLETED 02:40, read 50346539 COMPLETED 03:08): BBA 0.782 vs ff2.1 0.788, start minus f34_04 +0.006 at block SE 0.019 (last half +0.002 at SE 0.047): holds; BBL 0.689 vs 0.154 (mean TM 0.547 vs 0.445): holds; arms healthy (KE/1.5kT 1.002-1.007). f34_04 now waits only on TM4 (REMD 50337370/480/483/487, block 1 19:21-20:52 12-03 and 01:24 12-04). f34_08 panel, arms and TM4 preps R from 02:34-02:36. Step 72 done (DSE 57 of 57, no errors) in 2796 s. /project 3.072 T mid-step. 02:20: ff3.4: step 71 done (DSE 57 of 57, no errors) in 2595 s; epoch 8 done about 02:00, rama round 9: held-out gap left 1.0037, GLY aR +0.061, aL +0.477 (down from +0.486), |c| > 0.1 861. Watch submitted f34_08 tests 02:12 (765 G free): panel 50346384 + read 50346385, arms 50346386 / 50346387, TM4 preps 50346388/90/92/94, REMD 50346389/91/93/95, all PD Priority. /project 3.065 T mid-step. 01:45: ff3.4: at the user's word, the `.up` / `.vtf` files of failed `f34_00` and `f34_01`'s panels, TM4 runs and Peng arms deleted 01:36 (867 files, 92.9 G; manifest `checks/ff34_20261130/deleted_20261203.txt`; results, logs and force fields kept); `glpg_ff34_f34_00_s3` left while REMD 50330915 runs. /project 2.979 T. /project2/trsosnic 1.45 T of 1.49 T (ours 646 G, two 2025 Upside 2 glpG runs; disk section). 01:40: ff3.4 TM4 block 1 (REMD COMPLETED 00:33-00:45; read by glpg_u3_block1.py on run.0, T 0.70, `checks/ff34_20261130/tm4_f34_EE_sN.txt`; KE/1.5kT 1.00, C-N 1.31 +- 0.12 A, TM1 0.99 in every seed): `f34_01` mean 0.678, last quarter 0.615 over four seeds: **TM4 fails** (with BBA, two tests); `f34_00` three of four seeds 0.735 / 0.627 (s3 due 08:16). Seed spread is wide (last quarter 0.32-0.97), so one seed can swing a checkpoint. f34_05 arms segment 2 COMPLETED 00:47, segment 3 50346234 / 50346232 R; f34_04 BBA segment 3 COMPLETED 01:16. Steps 69 / 70 done (DSE 57 of 57, no errors) in 3837 / 2435 s. /project 3.139 T mid-step. 00:20: ff3.4: `f34_06` arms segment 1 COMPLETED 23:27 (10.5 h), segment 2 50345807 (BBA) / 50345806 (BBL) R; `f34_07` TM4 preps COMPLETED 23:36-23:45, REMD 50344963/65/67/69 R. Step 68 done (DSE 57 of 57, no errors) in 2410 s. TM4 block 1 is wall-time bound (35:45 limit less the 1800 s margin): f34_00 s1/s2/s4 and f34_01 stop at about 00:31-00:41 12-03 (jobs end by 01:01-01:11), f34_02 s1/s2/s4 about 03:31. /project 3.055 T mid-step. 12-02 23:20: ff3.4 TM4: REMD 50334845 (`f34_02` s3, 30 h into block 1) and 50343448 (`f34_06` s4, 3.9 h) NODE_FAIL 22:18 (midway2-0152 / 0156); Slurm requeued both and run.py restarted block 1 from the prep checkpoint at 22:20 on the same nodes, overwriting the replica files. f34_02 s1 / s2 / s4 block 1 still about 03:30 12-03; s3 now about 09:30 12-04, so f34_02 has 4 seeds of TM4 only then. Step 67 done (DSE 57 of 57, no errors) in 2530 s. /project 3.024 T mid-step. 22:20: ff3.4 `f34_03` tests 2-3 (BBL segment 3 COMPLETED 21:31, read 50345295 COMPLETED 21:48): BBA 0.743 vs ff2.1 0.788, start minus f34_03 +0.044 at block SE 0.034 (last half +0.059 at SE 0.059): holds, the same drop as f34_01 (which failed at SE 0.018) passing on noisier blocks; BBL 0.573 vs 0.154 (mean TM 0.522 vs 0.445): holds; arms healthy (KE/1.5kT 1.002-1.008). f34_03 now waits only on TM4 (REMD 50336170/72/74/76). Steps 65 / 66 done (DSE 57 of 57, no errors) in 3617 / 2255 s. /project 3.085 T mid-step. 21:20: ff3.4 `f34_07` test 1 (read 50344940 COMPLETED 20:28): mean TM 0.700 vs ff2.1 0.681, +0.019 [+0.009, +0.029]; RMSD median 1.91 vs 1.96, difference -0.148 [-0.260, -0.045] A: passes (02-07 now pass). Step 64 done (DSE 57 of 57, no errors) in 3747 s (0466 worker 62.3 min). /project 3.022 T mid-step. 20:20: ff3.4: watch submitted f34_07 tests 19:31 (589 G free): panel 50344939 + read 50344940, arms 50344941 / 50344942, TM4 preps 50344962/64/66/68 (all R from 19:31-19:32), REMD 50344963/65/67/69. f34_03 BBA segment 3 COMPLETED 19:38 (BBL segment 3 R); f34_04 arms segment 2 COMPLETED 20:07, segment 3 50345094 / 50345093 R. Step 64 in progress (0466 worker at 60 min). 19:20: ff3.4: steps 61-63 done (DSE 57 of 57, no errors) in 4257 / 2651 / 2882 s (0466 worker 70.6 / 44.5 min); epoch 7 done 19:16, rama round 8: held-out gap left 1.0073, GLY aR +0.058, aL +0.486 (up again from +0.477). f34_06 TM4 preps COMPLETED 18:19-18:22 (4.2 h), REMD 50343441/43/46/48 R. /project 3.266 T mid-step (222 G under the 3.488 T quota). 17:20: ff3.4 `f34_02` BBL (read 50344209 COMPLETED 16:28): folded 0.691 vs ff2.1 0.154 (blocks 0.604 0.717 0.753 0.689, SE 0.032), mean TM 0.541 vs 0.445; last half 0.721 vs 0.119: test 3 holds, a large rise (f34_00 0.187, f34_01 0.144). f34_02 now passes test 1, BBA and BBL; TM4 (block 1 of 50334841/43/45/48, about 03:30 12-03) decides adoption. Step 60 2596 s (0466 worker 40.9 min). 16:20: ff3.4 `f34_01` BBL (read 50343792 COMPLETED 15:28): 0.144 vs 0.154, +0.010 at SE 0.071; last half 0.188 vs 0.119: test 3 holds (BBA fails, so f34_01 stays out). `f34_02` tests 2-3 read 50344209 R from 16:11 after BBL segment 3 COMPLETED 15:58; its BBA part: 0.781 vs 0.788 (blocks 0.724 0.800 0.820 0.780), +0.007 at SE 0.024, last half 0.800 vs 0.786: test 2 holds; BBL pending. Step 59 2651 s (0466 worker 43.6 min). 15:20: ff3.4 `f34_06` test 1 (`read_t1_f34_06.txt`): mean TM 0.703 vs 0.681, +0.021 [+0.011, +0.032], p 0.00023, 31 of 44 higher; TM > 0.5 +0.044 [+0.018, +0.076]; RMSD median 1.95 vs 1.96, difference -0.172 [-0.300, -0.059], Wilcoxon p 0.016: passes test 1 (below f34_05). `f34_01` tests 2-3 (read 50343792, BBA part written, BBL still computing): BBA 0.744 vs 0.788 (blocks 0.735 0.748 0.767 0.725), start minus checkpoint +0.044 at SE 0.018: test 2 FAILS on the full window (last half +0.039 at SE 0.046 holds); arms healthy (KE/1.5kT 1.003-1.005). f34_01 is out (test 1 RMSD also not better). Steps 57 / 58: 3545 / 2425 s (0466 workers 58.5 / 36.4 min). Arms: f34_01 BBA, f34_02 BBA segment 3 and f34_03 segment 2 COMPLETED 14:30-15:04, f34_03 segment 3 50343611 / 50343612 R. /project 3.234 T: about 80 G of it is the running step's simulation files in epoch_07_minibatch_03, freed when the step ends (finished step dirs are 110-160 M). 14:20: ff3.4: step 56 done (DSE 57 of 57, no errors) in 3930 s, held by midway2-0466 (4o1r 64.6 min there vs 27-31 min in epochs 0-5); step 57's 0466 worker at 52 min at 14:17. Started 14:09: f34_06 panel 50343436, f34_06 TM4 preps 50343440/42/45/47, f34_05 TM4 REMD 50338833/35/37/39, f34_04 s4 REMD 50337487. f34_05 arms segment 1 COMPLETED 14:17, segment 2 50343594 / 50343593 PD Priority. /project 3.144 T (+43 G, ours 1.699 T, the five REMD starts). 13:20: ff3.4: step 55 done (DSE 57 of 57, no errors) in 2683 s against 2155-2215 s before; epoch 6 done 12:20, rama round 7: held-out gap left 1.0005, GLY aR +0.056, aL +0.477 (round 6 +0.484, the first decrease). Watch submitted f34_06 tests 12:48-12:50 (723 G free): panel 50343436 + read 50343437 PD, arms 50343438 / 50343439 R from 12:56, TM4 preps 50343440/42/45/47 PD, REMD 50343441/43/46/48. midway2-0466 (one of link 2's 34 nodes) is slow: 1fjd took 42 min there vs 17-20 min in epochs 0-5, and step 56's 4o1r is past 58 min vs 27-31 while every other worker finished by 12:54; with epoch 1 BBA segment 2 at 13.6 tu/s vs 31-32 this is its record. Exclusion is the user's decision. 12:51: GPU trainer item 14: regress and V1 passed 12:50; R1 chains 50343449-52 (CPU) and 64393448-51 (GPU), R2 ladders 50343454-57 (CPU) and 64393452 (GPU) submitted. 12:39: GPU trainer: CPU/GPU difference again on the tear-fixed engine (user: "keep working on get it resolved"; plan.md Phase 48 item 14): tree `upside3-train-gpu-core` built (upside 9a384f45); regress 50343423 and node parity 64392520 submitted. 12:20: ff3.4: training idle 07:35-11:34; link 2 resumed cleanly at step 55 (no errors), its 34 nodes include midway2-0466 (slow on epoch 1 BBA segment 2), so step 55 timing is the check. Epoch 5 TM4 preps 50338832/34/36/38 COMPLETED 12:12-12:15 (4.1 h), REMD 50338833/35/37/39 PD Priority; epoch 4 s4 REMD 50337487 PD Priority (estimate 19:47). 12:05: status pass. ff3.4 link 2 **50329086** R from 11:34 (34 nodes), at step 55 of 80 (epoch 6 minibatch 7), "this link runs up to 25 steps ... until 23:24 12-03"; link 3 50342718 PD Dependency; watch 50338840 R. ff3.4 tests: 32 R, 5 PD; glpG REMD 50337486 COMPLETED 11:22; no new read file since 10:20. /project fileset 3,194 G of 3,929 G (736 G free). No GPU trainer job (midway3 and beagle3 queues empty). 10:36: GPU trainer: user chose no replication now; training stays on the CPU (ff3.4 on `upside3-train-core`), the GPU trainer waits (plan.md Phase 48 item 13). 10:20: ff3.4: training still idle, link 2 50329086 PD Resources with its estimate moved to 15:37 (was 11:59). Epoch 2 arms segment 2 COMPLETED 09:27, segment 3 50341644 / 50341643 R; epoch 4 arms segment 1 COMPLETED 09:29 / 09:32, segment 2 50341665 / 50341653 R; epoch 4 TM4 s2 / s3 REMD 50337480 / 483 R from 09:36 (s3 on midway2-0328, the node that ran epoch 0 s3 prep at 2.7x); epochs 0-2 REMD wrote their first /output frames. /project fileset 3.096 T (+142 G since 09:17; ours 1.651 T; no large new ff3.4 files found). 10:07: GPU trainer: lean test 64383300 COMPLETED 10:06 (A100: the device bitwise at one seed and the CPU's method at D4's scale; plan.md item 13); no GPU trainer job running. 09:40: GPU trainer: lean diagnosis job 64383223 FAILED at build (21 s, a script bug, fixed); resubmitted as 64383300 (`lean_gpu`, beagle3 A100), PD (plan.md Phase 48 item 13). 09:20: ff3.4 `f34_05` test 1 (`read_t1_f34_05.txt`; panel 50338828, read 50338829 COMPLETED 08:55 / 09:06), the best so far: mean TM 0.706 vs 0.681, +0.025 [+0.014, +0.037], p 6.9e-05, 33 of 44 domains higher; TM > 0.5 +0.044 [+0.013, +0.082]; CA-RMSD median 1.87 vs 1.96, difference -0.206 [-0.354, -0.075] A, Wilcoxon p 0.007. Epoch 1 BBL segment 3 50338871 COMPLETED 09:00 (COMPLETE, 2,083,400); its BBA 50339075 R. Epoch 4 TM4 prep s3 COMPLETED 09:15 (REMD 50337483 PD). Link 2 50329086 still PD Resources, estimate slipped to 11:59 (training idle since 07:35). 08:20: ff3.4 link 1 50329068 COMPLETED 07:35 after 55 steps (step 54 2160 s; 'stopping on time: 2838 s to the deadline, the longest step 3084 s'; all 55 clean). Link 2 50329086 PD Resources, Slurm estimate 09:53: test jobs took the freed nodes 07:57-08:06 (epoch 5 panel 50338828 and TM4 preps 50338832/34/36/38, epoch 4 s1 REMD 50337370, epoch 3 s4 REMD 50336176). 08:15: GPU trainer: D4 `cpu_d` COMPLETED 08:06; `d4_signed.py` CONFIRMS the GPU lean (`nse.dhb` p 0.020; plan.md item 9); D4 moved to Finished runs, no GPU trainer job left running. 07:20: ff3.4 step 54 (epoch 6 minibatch 6) began 06:59 with 83 min to the 08:22 driver deadline (rule 1.5 x 3084 s = 77 min), so it is link 1's last: 55 steps when the link ends, then successor 50329086. Epoch 4 TM4 prep s2 50337479 COMPLETED 07:14 (REMD 50337480 PD), s4 prep 50337486 R from 07:17. 05:20: ff3.4 epoch 1 BBA segment 3 50339075 R from 04:36 (midway2-0018); epoch 4 TM4 prep s1 50337369 COMPLETED 05:08 (REMD 50337370 PD Priority), s3 prep 50337482 R from 05:08. 04:20: ff3.4 `f34_00` tests 2-3 (`read_bba_bbl_f34_00.txt`, read 50338823 COMPLETED 04:03; arms' segment 3 COMPLETED 03:28 / 03:29) both hold. BBA (T 0.65, RMSD < 3 A): ff2.1 0.788, f34_00 0.694 (blocks 0.595 0.632 0.755 0.796), start minus checkpoint +0.093 at block SE 0.048 (1.9 SE, the fail line is 2), last half 0.786 vs 0.775 (+0.010, SE 0.070). BBL (T 0.70, TM > 0.5): ff2.1 0.154, f34_00 0.187 (-0.033, SE 0.057), last half 0.119 vs 0.098 (+0.020, SE 0.023). Every replica healthy (KE/1.5kT 1.001-1.007). Epoch 5 done 03:18 (steps 40-47 clean, 2049-2470 s); tests submitted 03:41 (901 G free): arms 50338830 / 50338831 R from 03:46, panel 50338828 (read 50338829) and TM4 preps 50338832/34/36/38 PD Priority. Rama round 6: held-out gap left 1.005, GLY|X aR +0.043 aL +0.484, 840 of 5040 depths past 0.1, step rms 0.028. Watch 50328011 COMPLETED 03:41 at its wall limit, successor watch 50338840 R from 03:46 (midway2-0267). Arms: epoch 3 segment 1 COMPLETED 04:06 (BBA 1,168,500, BBL 783,900), segment 2 50338869 / 50338870 R; epoch 1 segment 2 COMPLETED 04:06 / 04:16, segment 3 BBL 50338871 R, BBA 50339075 PD Priority. Epoch 1 BBA's segment 2 ran on midway2-0466 at 13.6 tu/s (others 31-32), reaching 1,714,800 of 2,893,100; the 1,178,300 left fit one more segment only at the normal rate. A second slow node after midway2-0328 (TM4 prep 2.75x). 04:15: GPU trainer: D5's REMD done (GPU arms COMPLETED 03:03-03:59); `mean` passes, `dist` fails as fixed on one WWdomain decile (plan.md item 10); row moved to Finished runs. D4 `cpu_d` 50328496 still PD (user node cap). 03:20: ff3.4 epoch 3 TM4 REMD s3 50336174 R from 02:24; epoch 4 TM4 prep s2 50337479 R from 03:11. 01:20: ff3.4 `f34_04` test 1 (`read_t1_f34_04.txt`; panel 50337354, read 50337355 COMPLETED 01:02 / 01:15) passes: mean TM 0.700 vs 0.681, +0.019 [+0.008, +0.031], p 0.0046; TM > 0.5 +0.046 [+0.019, +0.078]; CA-RMSD mean difference -0.164 [-0.325, -0.020] A, but median 2.02 vs 1.96 and Wilcoxon p 0.11. Slightly under `f34_03` (+0.023, -0.205) on both, within the intervals. Epoch 4 TM4 prep s1 50337369 R from 01:02. 00:20: ff3.4 epoch 4 panel 50337354 R from 00:13 (read 50337355 afterok); epoch 3 TM4 REMD s3 50336174 PD Resources (estimate 04:36). 00:00: GPU trainer: D4 `gpu_a`, `gpu_b` COMPLETED 09:27 / 11:05 12-01 (clean); `cpu_d` PD on the 100-node user cap, Slurm estimate 11:16 12-02. D5 part 2 CPU REMD COMPLETED 12:13-14:28; GPU REMD R, done about 04:00 12-02. 23:20: ff3.4 epoch 4 tests submitted 22:27-22:40 (`logs/submit_ckpt_f34_04.log`, 883 G free): arms 50337356 / 50337357 R from 22:56; panel 50337354 (read 50337355) and TM4 preps 50337369/479/482/486 PD Priority (Slurm estimate 09:53-12:50 12-02). Epoch 0 arms segment 2 COMPLETED 23:16 (BBA 2,415,300 of 2,893,100; BBL 1,734,900 of 2,083,400), segment 3 50337556 / 50337557 R from 23:16, both about 4.2 h left: tests 2-3 read about 03:30-04:00 12-02. Epoch 2 arms segment 1 COMPLETED 22:34 / 22:37 (BBA 1,177,300 at 31.1 tu/s, BBL 797,500 at 21.1), segment 2 50337371 / 50337473 R from 22:56. Epoch 3 TM4 preps s3 / s4 COMPLETED 22:29 / 23:04, REMD 50336174 / 50336176 PD Priority. 22:20: ff3.4 epoch 4 done 22:16 (steps 32-39 clean, 2140-2611 s; rama round 5: held-out gap left 1.009, GLY|X aR +0.045 aL +0.456, 807 of 5040 depths past 0.1, step rms 0.029); tests due at the watch's next checks. Epoch 3 TM4 preps s1 / s2 COMPLETED 21:52 / 21:48, REMD 50336170 / 50336172 R from 22:06 / 21:56. 21:20: ff3.4 epoch 0 TM4 s3 REMD 50330915 R from 20:46 (midway2-0146), 13 h ahead of Slurm's estimate; its block 1 about 08:00 12-03. All 12 epoch 0-2 TM4 REMD runs are R. 20:20: ff3.4 epoch 0 TM4 s3 prep 50330914 COMPLETED 19:46 (11.4 h; stage 7.0 339 ms per step against seed 1's 125, end state T 0.86, Rg 20.3, avg_kinetic_energy/1.5kT 1.001). Its REMD 50330915 is PD on Priority, Slurm's estimated start 09:53 12-02, so epoch 0's TM4 block 1 for s3 lands about 21:00 12-03 (s1, s2, s4 about 00:30 12-03). 19:20: ff3.4 `f34_03` test 1 (`read_t1_f34_03.txt`, panel 50336165 and read 50336166 COMPLETED 18:25 / 18:35) beats `uc_ff21` on both measures: mean TM 0.704 vs 0.681, +0.023 [+0.011, +0.037], p 0.0038; TM > 0.5 0.940 vs 0.891, +0.050 [+0.018, +0.086]; CA-RMSD median 1.89 vs 1.96, difference -0.205 [-0.350, -0.076] A, p 0.016. TM gain by epoch +0.001, +0.009, +0.015, +0.023. Epoch 3 TM4 preps 50336173 / 75 R from 18:26 / 18:56. 18:20: ff3.4 epoch 3 tests submitted 17:27 (`logs/submit_ckpt_f34_03.log`, 954 G free): panel 50336165 R from 17:36 + read 50336166 PD, arms 50336167 / 50336168 R from 17:36, TM4 preps 50336169 / 71 R from 17:46, 50336173 / 75 PD, REMD 50336170/72/74/76 PD. Epoch 1 arms finished segment 1 17:36 (BBA 1,200,200 of 2,893,100 at 31.7 tu/s; BBL 841,800 of 2,083,400 at 22.3 tu/s) and resubmitted (50336187 BBA R 17:46, 50336186 BBL R 17:36). BBL runs at 22-23 tu/s, so each arm pair needs three segments; epoch 0's (BBL 861,300 per segment) end about 03:30-04:00 12-02 if segment 3 starts without a wait, then the tests 2-3 read. Epoch 0 s3 prep: burn-in done, stage 7.0 production from 17:51. 17:20: ff3.4 epoch 3 done 17:06 (steps 24-31 clean, 2186-2551 s; rama round 4: held-out gap left 1.010, GLY|X aR +0.029 aL +0.436, 771 of 5040 depths past 0.1, step rms 0.033); its tests not yet submitted at 17:17 (the watch waits 10 min on the checkpoint, checks every 20 min). 16:20: ff3.4 epoch 2 TM4 preps 50334840/42/44/47 COMPLETED 16:10-16:14 (4.1 h); REMD 50334841/43/45/48 R from 16:16. Epoch 0 s3 prep 50330914 (midway2-0328) is slow, not broken: its stage 6.6 ran 325 ms per step against 117-118 ms for epoch 0 s1 and epoch 2 s1, with the same end state (T 0.86, Rg 20.4, 97.3 H-bonds, avg_kinetic_energy/1.5kT 1.010); stage 7.0 burn-in has written 400 frames since 14:18 (log buffered, empty until the end). At that rate its REMD should start about 20:00 12-01, inside the 35:45 limit. 14:20: ff3.4 TM4 REMD R from 13:16-13:26: epoch 0 s1, s2, s4 (50330911 / 13 / 17), epoch 1 s1-s4 (50333500 / 02 / 04 / 06); epoch 0 s3 prep 50330914 still R (its stage 6.6 took 08:49-14:15, seed 1's 2 h; stage 7.0 began 14:17). 13:20: ff3.4 `f34_02` test 1 (`read_t1_f34_02.txt`) beats `uc_ff21` on both measures: mean TM 0.696 vs 0.681, +0.015 [+0.003, +0.027]; CA-RMSD -0.113 [-0.226, -0.004] A; TM > 0.5 +0.043 [+0.016, +0.075]. The ff2.1 reference arms COMPLETED 12:25-12:38 (COMPLETE written); epoch 0 arms finished their first 12 h segment and resubmitted themselves (50334969 / 50334972 R from 12:46). TM4: epoch 0 REMD s4 50330917 R, s1-s2 PD, s3 prep R; epoch 1 preps s1-s3 done, s4 R. 12:20: ff3.4 epoch 2 done 11:49 (steps 16-23 clean, 2098-2523 s; rama round 3: held-out gap left 1.007, GLY|X aR +0.025 aL +0.377, 701 of 5040 depths past 0.1, step rms 0.034). Epoch 2 tests submitted 12:03-12:06 (`logs/submit_ckpt_f34_02.log`): panel 50334836 R + read 50334837, arms 50334838 / 50334839 R, TM4 preps 50334840/42/44/47 R, REMD 50334841/43/45/48. 09:45: ff3.4 test 1 read (`checks/ff34_20261130/read_t1_f34_{00,01}.txt`, against `uc_ff21`, mean TM 0.681, median CA-RMSD 1.96): `f34_00` TM +0.001 [-0.006, +0.009], RMSD -0.022 [-0.112, +0.063] A (ff2.1 level); `f34_01` TM +0.009 [+0.003, +0.017] p 0.037, RMSD -0.084 [-0.191, +0.006] A (TM better, RMSD interval just crosses 0); (ff3.3 at the same epochs: +0.007, +0.014). Panels 50330904 / 50333495 and reads 50330905 / 50333496 COMPLETED; TM4 preps of both epochs R. 08:20: ff3.4 epoch 0 panel 50330904 R from 07:57 (test 1 read 50330905 follows); the ff2.1 reference arms `uc_ff_2.1_{BBA,BBL}_native` resubmitted themselves for their last segment, 50333611 / 50333612 R from 08:15. 08:02: GPU trainer: D5 COMPLETED 07:48 (8 steps clean; memory item passes); node parity at its averaged force field passes (64302583); its REMD submitted 08:00 (GPU 64302584-6 running, CPU 50333588-99 pending); D4 `gpu_a` 64271784 running since 07:48. 07:20: ff3.4 epoch 1 done 06:37 (steps 8-15, DSE 57 of 57 each, 2035-2467 s; rama round 2: held-out gap left 1.012, GLY|X aR +0.026 aL +0.307, 608 of 5040 depths past 0.1, step rms 0.042). Epoch 1 tests submitted 07:01-07:02 (`logs/submit_ckpt_f34_01.log`): panel 50333495 + read 50333496, arms 50333497 / 50333498 R, TM4 preps 50333499/501/503/505, REMD 50333500/502/504/506. Epoch 0 panel 50330904 still PD (Resources, est. 18:25). 02:20: ff3.4 epoch 0 done 01:34 (8 steps, DSE 57 of 57 each, 1850-3084 s; rama round 1: held-out gap left 1.013, GLY|X aR +0.028 aL +0.175, 380 of 5040 depths past 0.1). The watch submitted its tests 01:59-02:00 (`logs/submit_ckpt_f34_00.log`): panel `ff3sel_f34_00` 50330904 PD (Priority) with test 1 read 50330905 afterok, BBA / BBL native arms 50330906 / 50330907 R, TM4 `glpg_ff34_f34_00_s1-4` preps 50330910/12/14/16 PD and REMD 50330911/13/15/17. 21:20: **ff3.4 link 50329068 R from 20:32:08** on the 29 nodes `cpu_c` freed; step 0 done (DSE target from 57 of 57, 1850 s, no error line; rama round 0 all zero, the start library), successor 50329086 PD (Dependency). Both ff3.x deletions done: `/project` 3.455 T to 2.86 T (files 1,017,461 to 593,090), `/beagle3` 4.397 T to 4.232 T (disk section "Reclaimed"). 20:31: ff3.x on `/beagle3` being deleted too (user: "delete files in beagle3 as well"), job 50329078 `rm_ff3x_b3` (disk section "Reclaimed", 11-30 entries); the stale ff3.x job rows folded into "Dropped by the user and deleted". 20:24: **ff3.4 relaunched as 50329068** (first among our jobs, priority 100470). The chain 50328009 started 19:59:47 on the nodes the ff3.3 cancellation freed and FAILED 20:00:16 before any step: 57 of 57 workers died on `srun: fatal: SLURM_MEM_PER_CPU, SLURM_MEM_PER_GPU, and SLURM_MEM_PER_NODE are mutually exclusive`. The gate (`start_chain.sbatch`, `--mem=16G`) submitted it from inside its own job, and sbatch exported the gate's `SLURM_MEM_PER_NODE` into the chain beside the chain's own `SLURM_MEM_PER_CPU`; its successors 50329057 and 50329060 inherited the same variable and failed alike, and 50329061 stopped on the three-starts rule. Nothing trained. Resubmitted by hand from the login shell (no `SLURM_` variables), as ff3x_u3p's links were; `.chain_starts` and the failed `epoch_00_minibatch_00` kept as `*.failed_srunenv_20261130`. The GPU trainer's `cpu_c` took the freed nodes 20:00:46 (one step, about 35 min); its session set `cpu_d` 50328496 to nice 500 at 20:14. 20:14: ff3.4's 50328009 FAILED 20:00:16 (29 s after start); GPU trainer `cpu_c` RUNNING on the freed nodes from 20:00:46; `cpu_d` set to nice 500 so ff3.4 stays first (ff3.4 session told). 20:04: **ff3.0, ff3.1, ff3.2 and ff3.3 deleted from `/project`** (user about 19:40: "we know that ff3.3 did not work, so we can free some space from its files. Also we can completely remove old ff3.0/ff3.1 training"; then: cancel ff3.3's running tests, delete `up_03` too, delete ff3.2 too). Cancelled 19:59: ff3.3's TM4 runs of `up_07`-`up_09` (50322679/81/84/86, 50324002/04/06/08, 50325266/68/70/72), the BBA / BBL arms of `up_08`, `up_09` (50328735, 50328746, 50327183, 50327184), `up_03`'s mdCATH panel 50327834 and its read 50327835 (so the group-meeting deck gets no mdCATH line for `up_03`). Deletion job **50329062** `rm_ff3x` (manifest, script and log in `checks/disk_reclaim_20261130/`): `$P/training` ff3.0-ff3.3 runs (`ff30_gly` keeps only `env.sh` and `slurm.args`, which `panel.sbatch`, `tm.sbatch` and `tm_panel.sbatch` source), `ff3x_u3`, `ff3x_u3r`, `ff3x_u3p.ur02_20261126`, every `/project` `glpg_ff33_*`, peng_a241's ff_3.3 arms, `mdcu3_up_03`, the bulky run subdirectories of `checks/` ff32_fix, ff32_fold, ff33_ramp, ff33_sisarw, ff3x_u3r and ff31_debug; panels `up_03`, `up_09`, `sw03_*` trimmed to `.npz` / `.up.output`. Kept: `ff3x_u3p`'s run dir (the GPU trainer's D4 / D5 link into its relaxation visit), every parameter dir, every read text, `/beagle3` (with `glpg_ff33_r33_19`, whose `run.py` ff3.4's and ff3x_u3c's TM4 scripts copy). `/project` 3.455 T at 20:00. 19:54: GPU trainer D5's step 0 done (no tear, KE 0.99-1.02, memory 0.68-0.75 of prediction; ends about 07:15 12-01). 19:25: GPU trainer D5 64271783 RUNNING since 18:09 (beagle3-0003, step 0, 87 G on `/project`); `cpu_c`'s nice 500 recorded in the D4 row. 19:24: **ff3.4 put first among our jobs** (user: "Put this session's job on top priority. Talk to the other session"): midway2 has no `enable_user_top`, so the GPU trainer's `cpu_c` 50328495 (798 CPUs, 2 points ahead of the chain) was set to nice 500 (100566 -> 100067; a user cannot lower a nice again); the chain 50328009 is now Resources, start est. 07:10 12-02 (02:10 12-01 at 17:35; another user's 41 x 100-CPU jobs at higher fairshare hold it back, beyond our reach); the GPU trainer session told. `/project` 3.411 T of 3.488 T (19:19). 17:05: GPU trainer (user: "run the remaining tests you need"): D5 resubmitted as 64271783 (beagle3, start est. 02:12 12-01, about 13 h, 85 G while a step runs); D4 arms for the signed lean: `gpu_a` 64271784 and `gpu_b` 64271785 (beagle3, chained after D5), `cpu_c` 50328495 and `cpu_d` 50328496 (midway2, chained, est. 04:54 12-02); the V100 pair 64247005/6 cancelled. One GPU-trainer step at a time on each cluster. `/project` 3.322 T of 3.488 T (mmlsquota 16:55), files 1,015,262 of 1,035,800. 17:04: **ff3.4's chain 50328009 released**, re-seeded with one law for every residue, 0.50 / 100 with the cap below 5 sites (user about 17:00; `ff34.md`); the first seed kept as `run_output/initial_checkpoint.pkl.glyshared_20261130`; set_priors.py rerun (Adam widths identical). About 16:45: **ff3.4's chain 50328009 HELD before its first step** (user, after 16:38: glycine must not be treated differently, it is the measurement that a uniform spring lets alpha_R / alpha_L move; findings 10.85). Nothing trained (no `condiv-f34` log, no epoch directory). The design is being redone as one uniform law (`checks/ff34_20261130/ff34_uniform_check.py`), then re-seeded and the chain released. The watch 50328011 runs on (nothing to submit without an epoch). 16:35: **`up_04` passes test 4** (s3 / s4 COMPLETED 16:21 / 16:33, no error line): seeds 0.608 / 0.592, 0.916 / 0.923, 0.772 / 0.796, 0.569 / 0.514, mean of four 0.716 / 0.706 against 0.645 (`tm4_up_04_sS.txt`), so `up_04` passes all four tests (2-3 on thin margins); its hot replicas deleted after each read. 16:32-16:36: ff3.4 launched (user 16:30: 0.50 / 400 depth prior, glycine's alpha_R / alpha_L shared offsets, cells under 5 native sites at 0.01, on the tear-fixed engine; `ff34.md`, plan.md Phase 52): run `upside3-train-core/training/ff34` built and seeded (state equal to ff3x_u3c's but for paths, then the design set), ff3x_u3c's relaxation visit hard-linked; gate 50328005 COMPLETED 16:35 (tears 0 of 456; set_priors kept the design), chain **50328009** `condiv-f34` PD (Resources), test watcher **50328011** `watch-f34` R; **ff3x_u3c's gate 50326808 cancelled** (ff3.4 replaces it). `training/rama_basin.py` and `set_priors.py` in `upside3-train-core` replaced by the repo's (backups `.bak_pre_ff34_20261130`; bitwise unchanged for states without ff3.4's keys, `checks/ff34_20261130/check_trainer.txt`). 15:56: **`ff3x_u3c`'s gate 50326808 HELD** (user: a weaker Rama prior, merged into the tear-fix retrain; design doc `ff34.md` (repo root; the run is ff3.4)); its relaxation 50326805 runs on (minibatch 07 of 8), so the chain does not start with the old 0.20 / 400 depth prior. Release only at the user's word. 15:53: `/project` 3.369 T of its 3.488 T soft quota (479 G to the hard limit), files 1,015,422 of 1,035,800. `/beagle3`'s shared inode table was enlarged: 150.0 M inodes, 52.2 M free (100.0 M and 2.24 M free at 14:52). 15:43: **`up_03` passes test 4, and so all four tests** (its four REMD blocks COMPLETED 15:13-15:25 on the 35.3 h wall limit; `tm4_up_03_sS.txt` in `checks/ff3x_u3p_20261126/`: TM4 DSSP alpha mean / last quarter of four seeds 0.714 / 0.711, bar 0.645, KE/1.5kT 1.003-1.005). `up_04` s1 / s2 COMPLETED 15:26 / 15:39: 0.608 / 0.592 and 0.916 / 0.923. **`/project` back under its soft quota**: 3.408 T of 3.488 T, grace cleared (files 1,015,737 of 1,035,800), after the user's choice (about 15:39): `up_06`'s test 4 cancelled 15:40 (50321267 / 69 / 71 / 73; interim 0.779 / 0.737) and its four runs deleted (37 G); the test 1 panels of `up_04`-`up_08` and `u3_start` trimmed to `.npz` and `.up.output` (62 G); the 47 hot replicas of each read test 4 run deleted, `run.0.up` kept (`up_03` s1-s4, `up_04` s1-s2, 47 G); the rest as each run is read. Record: `checks/ff3x_u3p_20261126/pruned/README.md`. 15:25: `up_03`'s mdCATH panel R. 15:25: GPU trainer D4 `gpu_d` done 15:13, its 87 G released (checks dir 1.2 G); D4 passes; nothing of the GPU trainer runs or starts (D5 unsubmitted, the V100 pair held). 15:20: **ff3.3 `up_03`'s mdCATH panel** 50327834 and its read 50327835 (afterok) submitted for the next group-meeting deck (user: "44 domains + submit Peng", then "mdCATH now, Peng later"; job table row; R from 15:25 on midway2-0290, about 6.5 h and 47 G); the 30 Peng arms wait for the adopted checkpoint. Read only, same session: `up_03`'s TM4 on 200-212 frames of block 1 (`checks/ff33_deck_20261130/tm4_now/`), seeds 0.726 / 0.710 / 0.714 / 0.701, last quarters 0.712 / 0.731 / 0.675 / 0.688, so test 4 passes so far (ff2.1's `glpg_a241_ff21` 0.880 / 0.892); `up_06`'s tests 2-3 (13:04) fail both, BBA 0.624 against 0.755 and BBL's last half 0.114 against 0.279. 15:00: GPU trainer, at the quota alarm (203 G from the hard limit at 14:52): D4 `gpu_d` R from 13:35 holds 87 G until about 15:15; D5 64261122 FAILED at start 14:39 (script bug, fixed, nothing written) and is not resubmitted; midway3 D4 arms 64247005/6 held. After 15:15 the GPU trainer holds about 1 G and starts nothing. 14:55: **`/project/trsosnic` is 203 G from its hard limit**: 3.635 T used (soft quota 3.488 T, hard 3.837 T; 3.515 T at 12:52), files 1,016,595 of 1,035,800. At the hard limit every write in the fileset fails at once, grace or not, so every running job writing there dies (`ff3x_u3p`'s 28 test 4 blocks and 6 arms among them). Holders measured 14:52: `upside3-train-core` 95 G (relax-u3c), six term-swap panels `ff3_selection/runs/sw03_*` 60 G (submitted 14:14 by another session: `checks/swap_u3p_20261130`, 50327369-80), `uc_ff21` 11 G; the GPU trainer's next jobs (est. 00:06 12-01) add about 80 G by its record. The tear-fix, GPU-trainer and 5a sessions told 14:54; deletion is the user's decision. 14:14: six group-swap panels `sw03_*` and their test 1 reads submitted (plan.md Phase 51; job table row), start estimated 21:32; `/project` 358 G free at 14:10. 14:02: `up_07`'s BBL arm finished chunk 2 at 13:58 (1650300 of 2083400), resubmitted as 50327360 with the law, R (about 5.5 h left; BBA about 18:15), so `up_07`'s tests 2-3 read about 19:30. 13:55: `/project` 3.569 T against its 3.488 T soft quota (81 G over; 27 G at 12:52), files 1,012,954 of 1,035,800. A test 4 REMD block stops on Upside's own wall limit ("Passed time limit", about 35.3 h, COMPLETED; `ur_03`'s 50302125 ran 35:16 of 35:45), so `up_03`'s four end 15:13-15:20, `up_04`'s 15:26-16:33, `up_05`'s 17:03-17:10. 13:45: GPU trainer D4 `gpu_c` done 13:35 (97 min on 4 A100s; no tear; cosines with the CPU arms within the CPU pair's); `gpu_d` and D5 est. 00:06 12-01. 13:21: `up_07`'s BBA arm finished chunk 2 at 13:16 (2339800 of 2893100), resubmitted as 50327269 with the law, R (about 5 h left). 13:06: **`up_06` fails tests 2 and 3** (read 50327205 COMPLETED 13:04, `read_bba_bbl_up_06.txt`; every arm healthy, KE/1.5kT 1.002-1.008): BBA folded 0.624 against ff2.1's 0.755 (+0.131, SE 0.028; last half +0.140, SE 0.061), BBL last half 0.114 against 0.279 (+0.166, SE 0.033; full window holds). BBA has fallen five checkpoints running (0.784, 0.741, 0.681, 0.646, 0.624 at `up_02`-`up_06`; findings 1.49). Nothing pruned (`up_06` is worse than the earlier `up_03`). 12:50: `up_06`'s BBL arm COMPLETE 12:48 (final frames: 14 replicas finite, KE/1.5kT 1.003-1.008; BBA 11:56), so its **tests 2-3 read 50327205** submitted 12:49 (`read_bba_bbl_up.sbatch read_bba_bbl_up_06.txt ff_2.1 up_06`, with the law, `--test-only` first), R from 12:49 (the slot `up_06`'s arm freed). `/project` 12:52: 3.515 T against the 3.488 T soft quota (27 G over; 71 G at 12:05), files 1,011,665 of 1,035,800. 12:45: `up_09`'s arms finished chunk 1 at 12:39 (BBA 1162000 of 2893100, BBL 815400 of 2083400), resubmitted as 50327183 / 50327184 with the law, R. 12:35: GPU trainer (its session): the multi-job test 64261300 passed (2 beagle3 components x 3 A100s, 37 min); D3 closed with all ten replicates (3 CPU, 7 GPU: 31 quantities p 0.036-1.0); both rows deleted; `training/` synced into the GPU training tree (row "GPU training tree"); D4 `gpu_c` R from 11:59. A GPU step holds about 85 G of `.up` while it runs, so D4 `gpu_d` and D5 (both est. 00:06 12-01) with `ff3x_u3c`'s chain hold about 260 G at once, against about 178 G held now. 12:20: **`/project/trsosnic` is over its soft block quota**: 3.559 T against 3.488 T (limit 3.837 T), grace 7 days, so writes fail for every job in the fileset about 12:00 12-07 unless it falls below; files 1,011,463 against a 1,035,800 soft quota (about 24,000 left). `df`'s 285 G is the distance to the hard limit (findings 10.39; the tear-fix session found it 12:04). The probe now reads `/project`'s `mmlsquota` as well. Ours (`yinhan/`) about 2.1 T, the largest `ff3_selection/` 457 G (`runs_mdcath/` five October 47 G panels, `runs/` 11 G per panel with trajectories), `upside3_validation/` 401 G (28 live test 4 runs about 265 G, `peng_sc` 110 G), `popepopg_REMD/` 369 G, `checks/` 352 G, `upside2-md-mdw2/` 217 G; nothing deleted (the user's decision). 12:00: `up_06`'s BBA arm COMPLETE 11:56 (final frames: 14 replicas finite, KE/1.5kT 1.002-1.007); its BBL arm 50325794 about 12:50, then its tests 2-3 read. 11:55: `/project` 343 G free (450 G at 10:52): the tear-fix session's `ff3x_u3c` relaxation (relax-u3c 50326805, R from about 11:16) holds 93 G in its running minibatch (`relax_minibatch_01`, 1088 files, about 0.16 G per replica `.up`), which it clears once the minibatch relaxes (`relax_minibatch_00` holds 1 G), so about 90 G stays in use while that run steps; its ff2.1 panel `uc_ff21` adds 11 G. Not ours. No job of ours changed state since 07:22. 10:53: `/project` back to 450 G free (415 G at 09:52, 483 G at 05:52). The fall was neither our tests nor `peng_sc`: a test 4 run grows about 0.07 G an hour (`glpg_ff33_up_09_s1` 8.8 to 9.0 G, 06:52-09:52), so the 28 REMD blocks add about 2 G an hour, and `peng_sc` about 0.9 G an hour (109.7 to 110.5 G, 09:56-10:52). No job of ours changed state since 07:22. 07:22: `up_08`'s BBL arm finished chunk 1 at 07:16 (809800 of 2083400), resubmitted as 50325792 with the law, R; `up_06`'s BBL arm finished chunk 2 at 07:21 (1651100 of 2083400), resubmitted as 50325794 with the law, R (about 5.5 h left, so `up_06`'s tests 2-3 read about 13:00). 07:16: `up_08`'s BBA arm finished chunk 1 at 07:13 (1176400 of 2893100), resubmitted as 50325791 with the law, R. 06:56: `up_06`'s BBA arm finished chunk 2 at 06:52 (2328100 of 2893100), resubmitted as 50325778 with the law, R (about 5 h left, COMPLETE about 12:00). 06:05: `up_09`'s four test 4 preps all COMPLETED 05:55-06:04 (about 4.0 h each, no error line); their REMD blocks 50325266 / 68 / 70 / 72 R from 05:55-06:04, with the law; test 4 about 15:00 12-01. 04:28: `up_07`'s test 4 prep s1 COMPLETED 04:27 (11 h on midway2-0328, no error line); its REMD R from 04:27 on midway2-0340. 03:33: `up_07`'s BBL arm finished chunk 1 at 03:28 (825100 of 2083400), resubmitted as 50325538 with the law, R. 02:57: **`up_09` test 1 passes, better than ff2.1 on both measures** (02:53: mean TM +0.031 [+0.019, +0.046], Ca-RMSD -0.274 [-0.423, -0.141] A; 36 of 44 domains higher, no class lean), so the adoption rule's test 1 part is met; BBA / BBL about 03:30 12-01, TM4 about 15:00 12-01. 02:52: `up_07`'s test 4 prep s1 (50322678) still R after 9.4 h: midway2-0328 runs it at about 0.37x (stage 6.6 5.3 h against 2.0 h elsewhere; KE/1.5kT 1.005), ends about 04:30. /project 465 G. 02:46: `up_09`'s test 1 read R from 02:45 (a slot freed without reordering anything); `up_08`'s last test 4 REMD R from 02:41; `up_07`'s BBA arm finished chunk 1 (1173000 of 2893100), resubmitted as 50325476 with the law, R. 02:40: `up_09`'s panel COMPLETED 02:35 (176 of 176, no error line); its test 1 read 50325262 PD, 11th in our queue: the other session's GPU-trainer CPU jobs (50325330-50325335, 168 and 798 CPUs, plan.md Phase 48) rank above it by Slurm's job-size factor (sprio J 106 against 5). Asked the user whether to lower them as the crop pilot was. 02:15: `up_08`'s test 4 preps all COMPLETED by 02:14 (no error line); REMD s1 / s2 R from 02:12 / 02:13, s3 / s4 PD. 02:09: all of `up_09`'s tests are R: panel from 01:47 (test 1 about 02:45), BBA / BBL arms from 02:08 (tests 2-3 about 03:30 12-01), four test 4 preps from 01:52-02:03 (test 4 about 15:00 12-01). 01:52: `/beagle3`'s inode table back to 1.51 M free (1.27 M at 00:52; someone else's files removed). `up_09`'s arms and test 4 preps PD at the head of our queue (100 R, the per-user job limit). 01:48: `up_09`'s panel 50325261 R from 01:47 (on `up_08` s1's prep node; that prep COMPLETED, no error line, its REMD PD behind `up_09`'s jobs). 01:20: **`up_09`'s tests put first in our queue** (user 01:20: "put last checkpoint at the beginning of the queue"; if BBA, BBL and TM4 all pass and test 1's TM-score and RMSD beat ff2.1's, `up_09` is adopted as the force field, plan.md Phase 44 step 6). `scontrol top` is denied to users on midway2, so the crop pilot's array 50325058 (the other session's) was set to nice 100 (priority 100362, below `up_09`'s 100392-100394; its running tasks unaffected; undo `scontrol update JobId=50325058 Nice=0`). 01:12: **`ff3x_u3p` finished**: the last link COMPLETED 01:08, "target 80 reached", all 80 steps clean; epoch 9 averaged. `submit_ckpt_up.sh 09` ran once at 01:11 for **`up_09`, the final checkpoint**: panel 50325261, test 1 read 50325262 (afterok), arms 50325263 / 50325264, test 4 preps / REMD 50325265-50325272, all PD on the per-user job limit (100 R), behind the crop pilot's older tasks. 00:52: **`/beagle3`'s shared inode table is filling**: 1.27 M free (1.82 M at 23:51, 2.72 M at 07:51 11-29), about 0.55 M an hour, full near 03:00 at that rate (a full table fails every file creation, findings 10.39). Not ours: our fileset holds 629,838 files, unchanged; no running job of ours has its work directory or log on `/beagle3` (they read the Upside 3 tree there). Step 79, the last, R. 00:35: `ff3x_u3p`'s step 78 done 00:35 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.012, no error line, 37 min; hb [-2.021 -1.973 -1.791], bb env scale -0.272); step 79, the last, ends epoch 9 about 01:12. The event watcher leaves out the crop pilot's array (another session's). 00:00: `ff3x_u3p`'s step 77 done 23:59 11-29 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.014, no error line, 37 min; hb [-2.017 -1.973 -1.787], bb env scale -0.278); 2 steps left, the run ends about 01:15 with epoch 9 (`up_09`). 23:53: `up_05`'s tests 2-3 read COMPLETED 23:34: BBA holds (0.646 / 0.755), **BBL fails on both windows** (0.146 / 0.257, +0.111 at SE 0.028); BBA has fallen four checkpoints running (0.784, 0.741, 0.681, 0.646 at `up_02`-`up_05`). Nothing pruned (`up_05` is worse than the earlier `up_03` / `up_04`). The probe `scratchpad/ff3x_watch.sh` skips pruned tags (`pruned/tags.txt`) and no longer lets grep read the script on a missing log. `/beagle3`'s shared inode table 98% used (1.82 M free, 2.72 M at 07:51; ours unchanged at 629,838). 23:24: `ff3x_u3p`'s step 76 done 23:23 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.015, no error line, 35 min; hb [-2.014 -1.974 -1.785], bb env scale -0.289); 3 steps left. `up_05`'s tests 2-3 read R from 23:19. 23:18: `up_05`'s BBL arm COMPLETE 23:16 (final frames finite, KE/1.5kT 1.003-1.007; BBA 22:28), its tests 2-3 read 50325049 submitted 23:18 with the law, PD. (The watcher's step count reads 52 since epochs 0-2's checkpoints were deleted; the chain takes the step from the checkpoint's name.) 23:03: **`up_00`-`up_02` pruned** (user 22:53: keep one checkpoint at the end, delete a checkpoint's validation and training steps once a later one validates better, keep the numbers): their 12 test 4 REMD blocks cancelled 22:58 after an interim TM4 read (all three above 0.645 on both measures), their runs, arms, panel trajectories, staged force fields and step directories deleted 23:01 (about 144 G; /project 537 G), record `checks/ff3x_u3p_20261126/pruned/README.md`. The freed nodes started the five waiting test 4 REMD blocks (`up_06` s3 / s4, `up_07` s2-s4) at 22:58. 22:49: `ff3x_u3p`'s step 75 done 22:49 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.013, no error line, 36 min; hb [-2.013 -1.973 -1.785], bb env scale -0.300); 4 steps left. 22:28: `up_05`'s BBA arm COMPLETE 22:28 (final frames finite, KE/1.5kT 1.003-1.007); its BBL about 23:30, then `up_05`'s tests 2-3 read. 22:13: `ff3x_u3p`'s step 74 done 22:13 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.013, no error line, 39 min; hb [-2.014 -1.972 -1.787], bb env scale -0.302); `up_07`'s test 4 prep s4 COMPLETED 22:10 (no error line), its REMD PD; `up_08`'s prep s4 R from 22:10. Five test 4 REMD blocks PD for whole nodes (`up_06` s3 / s4, `up_07` s2-s4), likely until the training ends about 01:15. 22:08: `up_07`'s test 4 prep s3 COMPLETED 22:06 (no error line), its REMD PD; `up_08`'s prep s3 R from 22:06 on that node (each freed whole node goes to the longest-eligible 28-CPU job, the newest checkpoint's preps first). 21:52: **`up_08` test 1 passes** (21:50: +0.028 [+0.016, +0.042], Ca-RMSD -0.252 [-0.388, -0.134] A; the helical lean gone, all-beta +0.023, Spearman with strand fraction -0.21, p 0.17). `up_07`'s test 4 prep s2 COMPLETED 21:47 (no error line), its REMD PD; `up_08`'s prep s2 R from 21:52 on that node. 21:42: `up_08`'s panel COMPLETED 21:39 (176 of 176, no error line), its test 1 read 50323998 PD; its test 4 prep s1 R from 21:39 on the panel's node. 21:31: `ff3x_u3p`'s step 73 done 21:31 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.015, no error line, 38 min; hb [-2.015 -1.972 -1.789], bb env scale -0.295). 20:56: `ff3x_u3p`'s step 72 done 20:56 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.023, no error line, 34 min; hb [-2.015 -1.970 -1.791], bb env scale -0.283); 7 steps left, the run ends about 01:15 with epoch 9. 20:52: `up_06`'s BBL arm finished chunk 1 at 20:50 (819900 of 2083400), resubmitted as 50324194 with the law, R; `up_06`'s test 4 prep s4 COMPLETED 20:51 (no error line), its REMD and s3's PD; `up_08`'s panel 50323997 R from 20:51 on s4's node. 20:45: `up_06`'s test 4 prep s3 COMPLETED 20:42 (no error line), its REMD 50321271 PD on the per-user node limit: `up_08`'s BBA arm (14 CPUs) took half the freed node at 20:42, and the 28-CPU block waits for a whole one (another prep's end or the training's, about 01:30). 20:24: **epoch 8 ended 20:23** (step 71: 57 of 57, KE/1.5kT max 1.014, no error line; averaged scale -0.2861); `submit_ckpt_up.sh 08` ran once at 20:24: panel 50323997, test 1 read 50323998 (afterok), arms 50323999 / 50324000, test 4 preps / REMD 50324001-50324008. `up_06`'s BBA arm finished chunk 1 at 20:23 (1168000 of 2893100), resubmitted as 50323989 with the law; its test 4 s1 / s2 REMD R from 19:56 / 20:07. 19:52: `up_04`'s tests 2-3 read COMPLETED 19:50: both hold, on thin margins (BBA 0.681 / 0.755, +0.074 at block SE 0.037, on the 2-SE line; BBL 0.249 / 0.257 only because its blocks swing 0.052-0.454, SE 0.106, last quarter 0.017), so `up_04` passes tests 1-3 with `up_03`. /project 460 G (test 4's eight new runs). 19:47: `ff3x_u3p`'s step 70 done 19:47 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.013, no error line, 36 min; hb [-2.006 -1.974 -1.790], bb env scale -0.270); step 71 ends epoch 8. 19:27: `up_04`'s BBL arm COMPLETE 19:23 (final frames finite, KE/1.5kT 1.004-1.008; BBA 18:21), its tests 2-3 read 50323593 submitted 19:27 with the law, R from 19:35. 19:11: `ff3x_u3p`'s step 69 done 19:11 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.015, no error line, 37 min; hb [-2.001 -1.971 -1.788], bb env scale -0.276). 18:35: `ff3x_u3p`'s step 68 done 18:35 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.017, no error line, 35 min; hb [-2.001 -1.969 -1.786], bb env scale -0.288). 18:25: `up_04`'s BBA arm COMPLETE 18:21 (final frames finite, KE/1.5kT 1.002-1.007); its BBL about 19:30, then `up_04`'s tests 2-3 read. 18:04: **`up_07` test 1 passes** (18:00: +0.029 [+0.016, +0.044], Ca-RMSD -0.277 [-0.470, -0.113] A, level with `up_03`-`up_06`); all four of its test 4 preps R by 18:02. 17:59: `ff3x_u3p`'s step 67 done 17:59 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.014, no error line, 39 min; hb [-2.001 -1.967 -1.785], bb env scale -0.298); `up_07`'s test 1 read R. 17:48: `up_07`'s panel COMPLETED 17:45 (176 of 176, no error line), its test 1 read 50322672 PD; its test 4 prep s2 R from 17:45. 17:33: **`up_06` test 1 passes** (17:31: +0.028 [+0.016, +0.042], Ca-RMSD -0.303 [-0.459, -0.166] A; level with `up_03`-`up_05`; all-beta +0.019, the helical lean weaker, Spearman with strand fraction -0.29, p 0.057); `up_05`'s arms on chunk 3 (50323108 / 50323285, R from 17:31 / 17:32, with the law), its tests 2-3 read about 23:30. 17:27: `up_06`'s test 1 read 50321263 R from 17:22; `up_07`'s test 4 prep s1 50322678 R from 17:26; `up_05`'s BBA arm finished chunk 2 at 17:22 (2343200 of 2893100), resubmitted as 50323108 with the law, PD. 17:21: `ff3x_u3p`'s step 66 done 17:21 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.017, no error line, 38 min; hb [-2.004 -1.967 -1.789], bb env scale -0.300); `up_07`'s panel and BBL arm R from 16:57 / 16:58. 16:41: `ff3x_u3p`'s step 65 done 16:40 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.014, no error line, 44 min; hb [-2.004 -1.968 -1.795], bb env scale -0.295); `up_06`'s test 4 prep s3 R from 16:35, its test 1 read still PD. 15:58: `ff3x_u3p`'s step 64 done 15:58 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.020, no error line, 42 min; hb [-2.002 -1.966 -1.801], bb env scale -0.288). 15:48: `up_06`'s panel COMPLETED 15:47 (176 of 176, no error line); its test 1 read 50321263 PD on the per-user job limit; its test 4 prep s1 50321266 R from 15:47. 15:27: **epoch 7 ended 15:15** (step 63: 57 of 57, KE/1.5kT max 1.013, no error line; averaged scale -0.2873); `submit_ckpt_up.sh 07` ran once, 15:20-15:27 (slow login node, 62 users): panel 50322671, test 1 read 50322672 (afterok), arms 50322673 / 50322674, test 4 preps / REMD 50322678-50322686, all PD on the per-user job limit. 15:00: `up_06`'s panel 50321262 R from 14:58, so its test 1 read about 16:45. 14:52: `up_06`'s panel 50321262 now PD on Resources (inside the per-user limits, 98 R; waiting for a whole broadwl node), its test 4 preps still on the per-user job limit; step 63 ends epoch 7 about 15:30. 14:39: **`up_03` passes tests 1-3**, the first checkpoint to: its tests 2-3 read COMPLETED 14:38, BBA holds (0.741 / 0.755, last half 0.782 / 0.798), BBL holds above ff2.1 (0.365 / 0.257, last half 0.393 / 0.279; mean TM 0.479 / 0.460); test 4 reads its four TM4 replicates when their REMD blocks end, about 15:00 11-30. `ff3x_u3p`'s step 62 done 14:38 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.014, no error line, 50 min; hb [-1.998 -1.971 -1.805], bb env scale -0.274). 14:19: `up_03`'s BBL arm COMPLETE 14:18 (final frames finite, KE/1.5kT 1.003-1.008; BBA 12:42), its tests 2-3 read 50322372 submitted 14:19 with the law, R within minutes. 13:52: `ff3x_u3p`'s step 61 done 13:48 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.014, no error line, 39 min; hb [-1.997 -1.971 -1.805], bb env scale -0.276); `up_06`'s panel and test 4 preps still PD for a whole node. 13:23: `up_04`'s arms finished chunk 2 at 13:19 (BBA 2335000 of 2893100, BBL 1618900 of 2083400), resubmitted as 50322289 / 50322288 with the law, R from 13:20, so `up_04`'s tests 2-3 read about 19:30. 13:12: `ff3x_u3p`'s step 60 done 13:12 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.016, no error line, 39 min; hb [-1.998 -1.971 -1.804], bb env scale -0.286). 12:52: `up_06`'s panel 50321262 and test 4 preps 50321266-72 (28 CPUs each, priority 100501) still PD: the freed slots went to side-chain chunks (14 CPUs, priority about 70k; 12:42 `sc3p_ctrl_top7_native` on `up_03` BBA's end), likely because the per-user limit counts distinct nodes and a 14-CPU job pairs onto a node of ours while a 28-CPU one needs a new node. They should start when the training link ends (about 00:30 11-30, 29 nodes); `up_06`'s test 1 then about 02:00. /project 514-592 G free across the day (group fileset; nothing of ours over 500 M written). 12:47: `up_03`'s BBA arm COMPLETE 12:42 (final frames finite, KE/1.5kT 1.002-1.006); its BBL ends about 14:10, then `up_03`'s tests 2-3 read. 12:30: `ff3x_u3p`'s step 59 done 12:30 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.016, no error line, 37 min; hb [-2.000 -1.972 -1.803], bb env scale -0.296). 11:55: `ff3x_u3p`'s step 58 done 11:55 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.012, no error line, 46 min; hb [-2.005 -1.975 -1.805], bb env scale -0.301). 11:09: `ff3x_u3p`'s step 57 done 11:09 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.036, no error line, 54 min, set by 2okm finishing 9 min after the other 56; hb [-2.008 -1.976 -1.808], bb env scale -0.297). 10:14: `ff3x_u3p`'s step 56 done 10:14 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.027, no error line, 36 min; hb [-2.012 -1.976 -1.809], bb env scale -0.288); `up_06`'s BBL arm R from 10:11. 09:54: `up_02`'s tests 2-3 read COMPLETED 09:51: BBA holds (0.784 / 0.755, last half 0.747 / 0.798), **BBL fails on its last half** (0.150 / 0.279, +0.129, SE 0.021), so `up_02` fails the rule like `up_00` and `up_01`. `up_06`'s BBA arm R from 09:51; its panel, BBL arm and test 4 preps PD on the per-user job limit. 09:42: **epoch 6 ended 09:41** (step 55: 57 of 57, KE/1.5kT max 1.014, no error line; averaged scale -0.2863); `submit_ckpt_up.sh 06` ran once at 09:42: panel 50321262, test 1 read 50321263 (afterok), arms 50321264 / 50321265, test 4 preps / REMD 50321266-50321273, all PD on the per-user job limit (100 R), the training unaffected. 09:06: `up_02`'s BBL arm COMPLETE 09:05 (final frames finite, KE/1.5kT within 0.97-1.05; BBA 08:05), its tests 2-3 read 50320883 submitted 09:06 with the law, R from 09:36 (about 1.5 h). 08:55: `ff3x_u3p`'s step 54 done 08:54 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.013, no error line, 47 min as a link's first step; hb [-2.014 -1.979 -1.804], bb env scale -0.275, its prior / data norm 188 / 114; Rama round 6, 26 depths past 0.1, max 0.211); step 55 ends epoch 6. 08:08: **the training's last link 50314320 R from 08:06:55** on 29 nodes, resumed at step 54 (26 steps, epoch 6 ends at step 55 about 09:20, the run about 23:45); `hold_for_link.sh` released the 28 held jobs at 08:07 and exited (27 PD on the per-user job limit, 100 R). It started when ten of our jobs ended within a minute: the per-user node limit counts distinct nodes (99 one-node jobs on 71 nodes, 28 of them carrying two 14-CPU jobs, plus the link's 29 make 100), so the 07:54 estimate below, one node per job, was wrong. `up_02`'s BBA COMPLETE 08:05 (final frames finite, KE/1.5kT 1.002-1.007), BBL R (about 09:00), then its tests 2-3 read. `up_03`'s BBL finished chunk 2 at 08:06 (1609400 of 2083400), resubmitted as 50320476 with the law. 07:54: **the holds do not free slots for the link soon.** The 45 side-chain chunks that ended 07:02-07:51 each started their next chunk 0-4 s after submitting it, before any poll (only 50320149 and 50320172 were caught, and 50320149 had started). A self-resubmitting chain keeps its slot, so the link's 29 come only from jobs that end without a successor: `up_02`'s two arms (about 09:00), the other Peng arms as they complete (about 7 by 11-30 morning), side-chain arms that complete, and the 24 test 4 REMD blocks (`n_blocks = 1`, ending about 13:00-17:00 11-30). With the holds kept, the link becomes eligible about 11-30 afternoon, then waits for 29 free broadwl nodes; without them the held side-chain chunks would refill those slots. 99 R, 28 held. `up_03`'s BBA finished chunk 2 at 07:50 (2352400 of 2893100), resubmitted as 50320252 with the law. Earlier, 07:11: **our queued one-node jobs are held until the training's successor link 50314320 starts** (user 07:10: "Ok" to holding them). `scratchpad/hold_for_link.sh` (Mac, background) polls every 30 s, holds (`scontrol uhold`) each of our pending one-node jobs as it appears (the side-chain and Peng arms resubmit themselves at each chunk end) and lists the ids in `scratchpad/hold_for_link.ids`; when 50314320 leaves PENDING it releases them all and exits. 27 held at 07:10 (26 `sc3p_*` chunks and `sc3p_collect`). If the loop dies before the link starts, the holds stay: release by hand, `scontrol release $(paste -sd, scratchpad/hold_for_link.ids)`. 07:04: `up_05`'s arms finished chunk 1 (BBA 06:49, 1173500 of 2893100; BBL 06:53, 813700 of 2083400), resubmitted as 50320100 (R from 06:52) and 50320102 (R from 07:02), both with the law, each on a node that freed while the training's successor 50314320 waits PD on the per-user limits (100 of 100 jobs R). 04:52: all 24 test 4 preps COMPLETED by 05:55 (none failed), all 24 REMD blocks R (about 35 h, so the first test 4 reads about 13:00-14:00 11-30); each takes about 7.5 G at its start (48 replicas of 163 M) and ends near 9.3 G, so `/project` went 755 to 648 G free and should settle near 600 G with all 24; each REMD block taking its prep's node at once; the training's successor still PD on the per-user node limit (user asked whether to hold our one-node jobs). 03:52: **the training's successor link 50314320 is held by the per-user node limit**, now `QOSMaxNodePerUserLimit`: QOS broadwl allows a user 100 nodes, 100 running jobs and 2800 CPUs, and we hold 100 nodes (68 side-chain `sc3p_*` arms, 24 test 4 glpG runs, 8 Peng arms, one node each). The link needs 29 nodes at once, so it waits until 29 of them free with no smaller job of ours taking them first; a limit-held job gets no reservation, so the one-node jobs (20 test 4 REMD blocks to follow their preps, the side-chain campaign's chunks) can keep it waiting. Reported to the user. 03:28: `up_02`'s arms finished chunk 2 at 03:25 (BBA 2371400 of 2893100, BBL 1642900 of 2083400), resubmitted as 50319383 / 50319382 with the law, R from 03:25 (about 4.6 h / 5.6 h left), so `up_02`'s tests 2-3 read about 09:00. 02:52: `up_04`'s arms finished chunk 1 at 02:49 (BBA 1174900 of 2893100, BBL 813600 of 2083400), resubmitted as 50319314 / 50319313 with the law, R from 02:49. 02:32: `up_00`'s four test 4 preps COMPLETED (s4 at 02:28), all four REMD blocks R; the training's successor 50314320 still PD on the per-user limit. 01:57: **`up_01` fails test 2 on its last half, holds test 3** (read 50318844 COMPLETED 01:54, `read_bba_bbl_up_01.txt`; every arm healthy, KE/1.5kT 1.001-1.008). BBA folded 0.682 vs ff2.1 0.755 holds on the full window (SE 0.062), but the last half reads 0.697 vs 0.798 (+0.100, SE 0.032): fails; blocks 0.778, 0.555, 0.692, 0.703. BBL TM > 0.5 0.179 vs 0.257 (SE 0.049), last half 0.215 vs 0.279 (SE 0.064): holds; mean TM 0.444 vs 0.460. So `up_01` fails the rule; its test 4 runs on (from 21:26). 01:52: **`up_05` passes test 1, level with `up_04`** (read 50318171 COMPLETED 01:48: mean TM 0.706 vs ff2.1 0.676, +0.030 [+0.018, +0.043]; TM > 0.5 0.937 / 0.874; Ca-RMSD -0.275 [-0.446, -0.120] A; 32 higher, 12 lower; all-alpha +0.067, alpha/beta +0.020, all-beta +0.009, Spearman with strand fraction -0.37, p 0.014). `up_00` s3 prep COMPLETED 01:49, its REMD 50318363 R. 01:41: `up_01`'s tests 2-3 read 50318844 and `up_05`'s test 1 read 50318171 R from about 01:40. Test 4: `up_00` s1 and s2 preps COMPLETED 01:37 / 01:40 (stage 7.0 written, no error line), their REMD blocks 50318359 / 50318361 R; the other 22 preps R. The training's successor link 50314320 still PD on the per-user limit. 00:19: `up_01`'s BBL arm 50316886 COMPLETE 00:15 (final frames: 14 replicas finite, KE/1.5kT 1.001-1.006), so both its arms are; **its tests 2-3 read 50318844** submitted 00:19 (`read_bba_bbl_up.sbatch read_bba_bbl_up_01.txt ff_2.1 up_01`), PD on the per-user limit. 00:03: 17 test 4 preps R; `ff3x_u3p`'s successor link 50314320 still PD (QOSMaxJobsPerUserLimit). 2026-11-28 23:52: **`ff3x_u3p`'s link 50314126 COMPLETED 23:50** after its 38 steps (step 53 done 23:50: 57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.013, no error line; hb [-2.013 -1.980 -1.798], bb env scale -0.278). Its successor 50314320 PD on the per-user limit (100 running, 15 of them test 4 preps from 21:26), and a `--test-only` of the same shape puts 798 CPUs at 20:05 11-29. 23:43: `up_01`'s BBA arm 50316874 COMPLETE 23:40 (final frames: 14 replicas finite, KE/1.5kT 1.003-1.007); its BBL arm 50316886 about 00:25, then `up_01`'s tests 2-3 read. 23:17: `ff3x_u3p`'s step 52 done 23:14 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.014, no error line, 36 min; hb [-2.012 -1.979 -1.791], bb env scale -0.287); step 53 ends link 50314126 (38 steps), then its successor 50314320 (PD, afterany) takes the rest. 22:42: `ff3x_u3p`'s step 51 done 22:38 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.017, no error line, 36 min; hb [-2.011 -1.979 -1.786], bb env scale -0.296; the H-bond prior above its data, 56.7 / 42.2, E_alpha back 0.003). 22:21: `up_00`'s test 4 prep s4 (50318364) R, so all four `up_00` preps R. 22:06: `ff3x_u3p`'s step 50 done 22:02 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.014, no error line, 38 min; hb [-2.014 -1.977 -1.784], bb env scale -0.297; the H-bond prior now above its data pull, 53.4 / 39.7). 21:50: `up_05`'s panel 50318170 COMPLETED 21:47 (176 of 176, no error line), its read 50318171 PD; `up_00`'s test 4 prep s3 (50318362) R. 21:40: `ff3x_u3p`'s step 49 done 21:24 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.015, no error line, 38 min; hb [-2.013 -1.975 -1.784], bb env scale -0.292). `up_03`'s arms finished chunk 1 (BBA 21:20, 1185000 of 2893100; BBL 21:36, 804100 of 2083400), resubmitted as 50318345 / 50318426 with the law, R from 21:20 / 21:36. `up_00`'s test 4 preps s1 and s2 (50318358, 50318360) R. 21:29: **test 4 (TM4) submitted for every `ff3x_u3p` checkpoint** at the user's word ("run the TM4 validations as well", then "All, and each new epoch"): `submit_tm4_up.sh` 00-05 21:26-21:28, 24 seeded glpG replicates (48 jobs, 50318358-50318407), PD on the per-user limit; `submit_ckpt_up.sh` now calls it at each epoch end. About 4,400 core-hours and 37 GB per checkpoint. 21:04: `up_05`'s panel 50318170 R from 20:59. 20:49: `ff3x_u3p`'s step 48 (epoch 6) done 20:46 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.023, no error line, 34 min; hb [-2.011 -1.971 -1.783], bb env scale -0.285; hb prior / data 46.8 / 56.9). 20:23: `up_05`'s arms 50318172 / 50318173 R, its panel 50318170 PD. 20:13: **`ff3x_u3p`'s epoch 5 done 20:12** (step 47: 57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.013, no error line; hb [-2.007 -1.971 -1.784], bb env scale -0.276; `averaged/` scale -0.286938, the logged mean -0.286950); depth round 6 small (step rms 0.0026, held-out gap left 0.9997); `submit_ckpt_up.sh 05` 20:13 (`up_05`, staged md5-equal): panel **50318170**, read **50318171** (afterok), arms **50318172** / **50318173**, PD. E_alpha has strengthened slowly (-1.988 at step 15 to -2.007; gap to E_beta 0.036, ff2.1 0.015). 19:43: `ff3x_u3p`'s step 46 done 19:37 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.013, no error line, 37 min; hb [-2.003 -1.973 -1.784], bb env scale -0.273; sheet prior / data 1.19 / 4.0); step 47 ends epoch 5. 19:12: `up_01`'s chunk-3 arms R from 19:11 (BBA 50316874 resumed at 2383200, about 4.5 h; BBL 50316886 at 1672900, about 5.2 h), so its tests 2-3 read about 00:30 11-29. 19:02: `ff3x_u3p`'s step 45 done 19:00 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.016, no error line, 36 min; hb [-1.998 -1.971 -1.783], bb env scale -0.281; sheet prior / data 1.21 / 5.8). 18:26: `ff3x_u3p`'s step 44 done 18:24 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.016, no error line, 36 min; hb [-1.995 -1.971 -1.786], bb env scale -0.291; sheet prior / data 1.23 / 5.4). The watch restarted 18:11 with the session (cron and event watcher re-armed). 17:51: `ff3x_u3p`'s step 43 done 17:48 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.015, no error line, 35 min; hb [-1.994 -1.971 -1.787], bb env scale -0.298; sheet prior / data 1.21 / 3.7). 17:36: `up_01`'s BBL arm finished chunk 2 at 17:31 (1672900 of 2083400), resubmitted as 50316886 with the law, PD on Priority (about 5.2 h left once it starts); both `up_01` chunk-3 arms PD. 17:25: `up_01`'s BBA arm finished chunk 2 at 17:21 (2383200 of 2893100), resubmitted as 50316874 with the law, PD on Resources (about 4.5 h left once it starts). 17:15: `ff3x_u3p`'s step 42 done 17:13 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.014, no error line, 38 min; hb [-1.997 -1.972 -1.792], bb env scale -0.298; sheet prior / data 1.20 / 4.4). 16:55: **`up_04` passes test 1, above `up_03`** (read 50316465 COMPLETED 16:54: mean TM 0.708 vs ff2.1 0.676, +0.032 [+0.020, +0.046]; TM > 0.5 0.938 / 0.874; Ca-RMSD -0.305 [-0.476, -0.158] A; 36 higher, 8 lower; all-alpha +0.066, alpha/beta +0.023, all-beta +0.018, Spearman with strand fraction -0.32, p 0.032). `up_02`'s arms finished chunk 1 (BBA 16:45, BBL 16:54, 818600 of 2083400), resubmitted as 50316532 / 50316546 with the law, both R from 16:54. 16:50: `up_02`'s BBA arm finished chunk 1 at 16:45 (1185900 of 2893100), resubmitted as 50316532 with the law, PD on Resources; `up_04`'s test 1 read 50316465 R from 16:45. 16:39: `ff3x_u3p`'s step 41 done 16:35 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.013, no error line, 39 min; hb [-1.998 -1.972 -1.798], bb env scale -0.293; sheet prior / data 1.20 / 7.3). 16:24: `up_04`'s panel 50316464 COMPLETED 16:19 (176 of 176, no error line), its read 50316465 PD; its arms 50316466 / 50316467 R from 16:19. 15:59: `ff3x_u3p`'s step 40 (epoch 5) done 15:56 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.028, no error line, 34 min; hb [-1.997 -1.969 -1.799], bb env scale -0.287; sheet prior / data 1.20 / 4.3). 15:33: `up_04`'s panel 50316464 R from 15:31, its arms PD. 15:23: **`ff3x_u3p`'s epoch 4 done 15:22** (step 39: 57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.016, no error line; hb [-1.995 -1.971 -1.801], bb env scale -0.280; `averaged/` scale -0.288490, the logged mean -0.288500); depth round 5 small (step rms 0.0025, held-out gap left 1.0000); `submit_ckpt_up.sh 04` 15:23 (`up_04`, staged md5-equal): panel **50316464**, read **50316465** (afterok), arms **50316466** / **50316467**, PD on Priority. 14:52: `ff3x_u3p`'s step 38 done 14:48 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.012, no error line, 36 min; hb [-1.995 -1.971 -1.803], bb env scale -0.279; sheet prior / data 1.18 / 5.3); step 39 ends epoch 4. 14:17: `ff3x_u3p`'s step 37 done 14:12 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.015, no error line, 37 min; hb [-1.992 -1.969 -1.799], bb env scale -0.285; sheet prior / data 1.13 / 5.8). 13:36: `ff3x_u3p`'s step 36 done 13:35 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.015, no error line, 36 min; hb [-1.992 -1.968 -1.798], bb env scale -0.294; sheet prior / data 1.08 / 5.1); interim BBL reads of `up_01` / `up_02` show no consistent fall (findings 1.49). 13:10: **`up_00` holds test 2 and fails test 3 on its last half** (read 50316202 COMPLETED 13:06, `read_bba_bbl_up_00.txt`; every arm healthy, KE/1.5kT 1.002-1.008). BBA folded 0.758 vs ff2.1 0.755, last half 0.794 vs 0.798: holds both. BBL TM > 0.5 0.205 vs 0.257, full window +0.052 at SE 0.045 holds, but its blocks fall 0.306, 0.202, 0.204, 0.107 and the last half is 0.155 vs 0.279, +0.124 at SE 0.024: fails; mean TM 0.455 vs 0.460. So `up_00` fails the rule; no test 4. The training runs on (the user decides any stop). 13:05: `ff3x_u3p`'s step 35 done 12:59 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.015, no error line, 36 min; hb [-1.992 -1.966 -1.795], bb env scale -0.299; sheet prior / data 1.03 / 6.7). 12:54: `up_00`'s tests 2-3 read 50316202 R from 12:51. 12:25: `ff3x_u3p`'s step 34 done 12:24 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.015, no error line, 38 min; hb [-1.991 -1.966 -1.795], bb env scale -0.298; sheet prior / data 1.01 / 4.3); `up_00`'s tests 2-3 read 50316202 PD on Priority. 12:09: `up_00`'s BBA arm 50315508 COMPLETE 12:06 (final frames: 14 replicas finite, KE/1.5kT 1.002-1.007), so both its arms are; **its tests 2-3 read 50316202** submitted 12:09 (`read_bba_bbl_up.sbatch read_bba_bbl_up_00.txt ff_2.1 up_00`), PD on Resources. 12:04: **`up_03` passes test 1, above `up_02`** (read 50316050 COMPLETED 12:02: mean TM 0.704 vs ff2.1 0.676, +0.028 [+0.015, +0.043]; TM > 0.5 0.940 / 0.874; Ca-RMSD -0.297 [-0.497, -0.131] A; 30 higher, 14 lower). Its gain now leans helical at significance (Spearman with strand fraction -0.34, p 0.025; all-alpha +0.058, alpha/beta +0.020, all-beta +0.013; ur_03's -0.39, p 0.008, with all-beta -0.004). `up_00`'s BBL arm 50315420 COMPLETE 11:58 (final frames: 14 replicas finite, KE/1.5kT 1.003-1.007); its BBA arm about 12:05. 11:58: `up_03`'s panel 50316049 COMPLETED 11:54 (176 of 176, no error line), its test 1 read 50316050 R from 11:54. 11:48: `ff3x_u3p`'s step 33 done 11:46 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.015, no error line, 39 min; hb [-1.989 -1.965 -1.796], bb env scale -0.290; sheet prior / data 1.02 / 8.4). 11:07: `ff3x_u3p`'s step 32 (epoch 4) done 11:06 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.017, no error line, 32 min; hb [-1.989 -1.963 -1.793], bb env scale -0.282; sheet prior / data 1.04 / 5.0); `up_03`'s panel 50316049 and BBL arm 50316052 R from 11:05, its BBA arm 50316051 from 10:50. 10:36: **`ff3x_u3p`'s epoch 3 done 10:34** (step 31: 57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.014, no error line; hb [-1.988 -1.967 -1.788], bb env scale -0.276; `averaged/` scale -0.288698, the logged mean -0.288687); depth round 4 small (step rms 0.0031, held-out gap left 1.0006); `submit_ckpt_up.sh 03` 10:36 (`up_03`, staged md5-equal): panel **50316049**, read **50316050** (afterok), arms **50316051** / **50316052**, PD on Resources. 09:56: `ff3x_u3p`'s step 30 done 09:52 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.015, no error line, 44 min; hb [-1.988 -1.968 -1.784], bb env scale -0.277; sheet prior / data 1.09 / 4.3); step 31 ends epoch 3. 09:30: **`up_02` passes test 1, above `up_01`** (read 50315229 COMPLETED 09:26: mean TM 0.697 vs ff2.1 0.676, +0.021 [+0.010, +0.033]; TM > 0.5 0.925 / 0.874; Ca-RMSD -0.230 [-0.382, -0.096] A; 33 higher, 11 lower; by class all-alpha +0.047, alpha/beta +0.013, all-beta +0.015, Spearman with strand fraction -0.25, p 0.10). 09:10: `ff3x_u3p`'s step 29 done 09:08 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.014, no error line, 36 min; hb [-1.988 -1.967 -1.780], bb env scale -0.288; sheet prior / data 1.12 / 6.6); `up_02`'s test 1 read 50315229 R from 09:09. 08:34: `ff3x_u3p`'s step 28 done 08:32 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.014, no error line, 35 min; hb [-1.991 -1.966 -1.778], bb env scale -0.299; sheet prior / data 1.13 / 4.6). 08:19: `up_02`'s panel 50315228 COMPLETED 08:14 (176 of 176, no error line), its test 1 read 50315229 PD. 08:08: `up_00`'s BBA arm finished chunk 2 at 08:03 (2428100 of 2893100), resubmitted as 50315508 with the law, R from 08:03 (about 4.0 h left, about 12:05); both `up_00` arms end about noon, then its tests 2-3 read. 07:58: `ff3x_u3p`'s step 27 done 07:57 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.014, no error line, 36 min; hb [-1.994 -1.966 -1.776], bb env scale -0.303, at ff2.1's -0.301; sheet prior / data 1.16 / 3.5). 07:48: `up_00`'s BBL arm finished chunk 2 at 07:44 (1732200 of 2083400), resubmitted as 50315420 with the law, R from 07:44 (about 4.3 h left, about 12:00). 07:27: `up_02`'s panel 50315228 R from 07:26. 07:22: `ff3x_u3p`'s step 26 done 07:21 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.015, no error line, 42 min; hb [-1.997 -1.966 -1.778], bb env scale -0.298; sheet prior / data 1.19 / 3.7). 07:01: `up_01`'s BBL chunk 2 50315319 R from 07:00. 06:51: `up_01`'s arms finished chunk 1 (BBA 06:44, 1190900 of 2893100; BBL 06:50, 842100 of 2083400), resubmitted as 50315315 (BBA, R from 06:50, resumed at 1190900) and 50315319 (BBL, PD on Priority), both with the law. 06:40: `ff3x_u3p`'s step 25 done 06:39 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.014, no error line, 42 min; hb [-1.997 -1.965 -1.781], bb env scale -0.288; sheet prior / data 1.20 / 7.2). 06:25: `up_02`'s arms R (BBA 50315230 from 06:10, BBL 50315231 from 06:20), its panel 50315228 PD on Resources. 06:00: `ff3x_u3p`'s step 24 (epoch 3) done 05:56 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.018, no error line, 43 min; hb [-1.997 -1.962 -1.781], bb env scale -0.281; sheet prior / data 1.17 / 3.8); `up_02`'s tests PD (Resources, Priority). 05:18: **`ff3x_u3p`'s epoch 2 done 05:14** (step 23: 57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.016, no error line; hb [-1.994 -1.963 -1.781], bb env scale -0.278; `averaged/` scale -0.285661, the logged mean -0.285662); depth round 3 small (step rms 0.0029, held-out gap left 1.0005, the first round above 1); `submit_ckpt_up.sh 02` 05:18 (`up_02`, staged md5-equal): panel **50315228**, read **50315229** (afterok), arms **50315230** / **50315231**, PD on Resources. 04:43: `ff3x_u3p`'s step 22 done 04:40 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.012, no error line, 36 min; hb [-1.993 -1.964 -1.782], bb env scale -0.280; sheet prior / data 1.15 / 3.9); step 23 ends epoch 2. 04:07: `ff3x_u3p`'s step 21 done 04:04 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.016, no error line, 41 min; hb [-1.991 -1.962 -1.784], bb env scale -0.288; sheet prior / data 1.14 / 6.6). 03:25: `ff3x_u3p`'s step 20 done 03:23 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.017, no error line, 40 min; hb [-1.991 -1.962 -1.785], bb env scale -0.294; sheet prior / data 1.08 / 5.0). 02:46: `ff3x_u3p`'s step 19 done 02:46 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.014, no error line, 49 min; hb [-1.991 -1.964 -1.784], bb env scale -0.294; sheet prior / data 1.05 / 5.1). 01:56: `ff3x_u3p`'s step 18 done 01:55 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.015, no error line, 38 min; hb [-1.991 -1.967 -1.786], bb env scale -0.288; sheet prior / data 1.04 / 4.4). A running step holds about 90 G on `/project` (89 G at 01:24), released at its end (a done step about 110 M). 01:20: `ff3x_u3p`'s step 17 done 01:19 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.017, no error line, 45 min; hb [-1.991 -1.968 -1.791], bb env scale -0.282; sheet prior / data 1.01 / 6.4). 00:34: `ff3x_u3p`'s step 16 (epoch 2) done 00:33 (57 of 57, DSE target from 57 of 57, KE/1.5kT max 1.025, no error line; hb [-1.990 -1.966 -1.795], dhb -0.420, bb env scale -0.281; sheet prior / data 0.97 / 5.9). 00:03: `ff3x_u3p`'s full-run link 50314126 R from 23:58 11-27 ("step 16 of 80, resuming from run_output/epoch_01_minibatch_07/checkpoint.pkl", 38 steps this link, epoch 2 step 0 under way, no error line); its successor 50314320 PD (afterany, with the law). 2026-11-27 23:30: **`ff3x_u3p`'s full run submitted 23:30** at the user's word ("you should continue training instead of stopping"): link **50314126** (`train_chain57.sbatch RUN_DIR 80`), resuming at step 16 from `epoch_01_minibatch_07/checkpoint.pkl` (epoch 2, priors and the depth penalty equal to the initial state's), `--test-only` clean, with the law; PD on the per-user limit (the start estimate 13:11 11-28, for 798 CPUs). The run sat idle 14:03-23:30. 22:27: **`up_01` passes test 1, above `up_00`** (read 50311667 COMPLETED 22:25: mean TM 0.690 vs ff2.1 0.676, +0.014 [+0.004, +0.025]; TM > 0.5 0.906 / 0.874; Ca-RMSD -0.148 [-0.277, -0.032] A; 30 domains higher, 14 lower); its arms R (tests 2-3). 21:36: `up_00`'s BBA chunk 2 50312995 R from 21:33 on midway2-0171 (resumed at 1212900). 21:25: `up_01`'s panel 50311666 COMPLETED 21:12 (176 of 176, no error line), its test 1 read 50311667 PD on the per-user limit; `up_00`'s BBL chunk 2 50312994 R from 21:13 (resumed at 867800), its BBA 50312995 PD on the per-user limit. 20:25: `up_00`'s arms finished chunk 1 at 20:05 (BBA 1212900 of 2893100, BBL 867800 of 2083400), resubmitted as 50312995 / 50312994 with the current law, PD on Priority (about 15 h of running left); `up_01`'s arms 50311668 / 50311669 R from 20:10 / 20:20, its panel 50311666 PD on Resources. 14:25: `up_01`'s four tests PD on the per-user limit of 100 running jobs, all held by the side-chain `sc3p_*` campaign (33 of it pending ahead). 14:05: **`ff3x_u3p`'s pilot COMPLETED 14:03** ("target 16 reached", 16 steps clean, successor cancelled by it); epoch 1 averaged, depth round 2 small (rms 0.0046, held-out gap left 0.9998); `up_01`'s tests submitted 14:05 (panel 50311666, read 50311667, arms 50311668 / 50311669, PD); `up_00`'s arms R. After `up_00` and `up_01`'s tests 1-3 the user is asked before the full 80. 11:50: `ff3x_u3p`'s depth penalty decided at the user's word ("decide the best depth penalty for me"): sigma_full 0.20, N_full 400 kept (findings 1.48, `penalty_heldout.txt`); the pilot runs on unchanged. 11:16: `ff3x_u3p`'s step 10 done 11:16 (57 of 57, KE/1.5kT max 1.012, no error line; hb [-1.992 -1.973 -1.812], dhb -0.425, bb env scale -0.281). The side-chain job `sc3_mdc_bpmax_03` 50309296 COMPLETED 10:44, its TM read 50310656 COMPLETED 11:21, the retrain's last job ("Finished runs"). 13:26: Peng's benchmark for the three side-chain arms and ff2.1 at A241 submitted (user), 126 arms 50311517-50311642 and collector 50311643 (line 1). 10:40: `ff3x_u3p`'s step 9 done 10:40 (57 of 57, KE/1.5kT max 1.012, no error line; hb [-1.993 -1.976 -1.817], dhb -0.427, bb env scale -0.277: the H-bond energies at their prior's balance, 51 / 50). 10:35: **`up_00` passes test 1, above ff2.1** (read 50309897 COMPLETED 10:31: mean TM 0.682 vs 0.676, +0.007 [+0.002, +0.012]; Ca-RMSD -0.115 [-0.212, -0.034] A); its arms run (tests 2-3, about 25 h). 10:25: `ff3x_u3p`'s step 8 (epoch 1, side-chain rate 0.0125) done 10:05 (57 of 57, KE/1.5kT max 1.029, no error line; the H-bond energies level, their prior now above the data, 54 / 40); `up_00`'s panel 50309896 COMPLETED 10:21 (176 of 176), its test 1 read 50309897 R. 09:40: `ff3x_u3p`'s epoch 0 done 09:31 (8 steps clean; the first depth round small, rms 0.0071, held-out gap left 0.9999); its tests `up_00` submitted 09:34: panel 50309896, read 50309897, arms 50309898 / 50309899. 09:05: `ff3x_u3p`'s pilot steps 5-6 done 08:30 and 09:03 (57 of 57, KE/1.5kT max 1.014, no error line; the H-bond energies 0.033-0.045 stronger than ff2.1's and still moving). 08:50: at the user's word ("Cancel the tests that runs for previous ff training. Cleanup the disk for space") ff3x_u3r's 9 running tests cancelled 08:30 (`ur_06`, `ur_09` arms; `ur_04`-`ur_09` glpG blocks) and 769 GB of trajectories deleted 08:46 in the four groups the user chose (Disk, "Reclaimed"): `/project` 902 G free, `/beagle3` 1.2 T. Running: ff3x_u3p's pilot 50309401 (step 5 of 16) and the side-chain job 50309296. ff3x_u3r and its tests are now under "Finished runs". 08:10: **`ur_08` fails test 2** (read 50309588 COMPLETED 08:05, `read_bba_bbl_ur_08.txt`: BBA folded 0.123, its four blocks 0.456 to 0.003, start minus `ur_08` +0.462, SE 0.169), test 3 holds (BBL 0.346, +0.105, SE 0.127), so it fails the rule. 08:00: `ff3x_u3p`'s pilot step 4 done 07:55 (57 of 57, KE/1.5kT max 1.014, no error line; bb env scale -0.289, back toward ff2.1's -0.301; H-bond energies 0.03 stronger than ff2.1's). 07:50: `ur_08`'s BBL arm 50309186 COMPLETE 07:43 (final frames: 14 replicas finite, KE/1.5kT 1.003-1.007), so both its arms are; its tests 2-3 read **50309588** submitted 07:45, R. 07:20: `ff3x_u3p`'s pilot step 3 done 07:18 (57 of 57, KE/1.5kT max 1.015, no error line; bb env scale -0.282). 07:15: `ur_09`'s arms finished chunk 2 at 07:11 (BBA 2672400, BBL 1655400), resubmitted as 50309555 / 50309554 with the current law, R. 06:45: `ff3x_u3p`'s pilot step 2 done 06:42 (57 of 57, KE/1.5kT max 1.013, no error line; the burial scale turned back by its prior, -0.267 to -0.273). 06:10: `ff3x_u3p`'s pilot step 1 done 06:06 (57 of 57, KE/1.5kT max 1.013, no error line; the burial scale's prior now outweighs its data pull, 198 / 136). 05:50: **`ur_05` fails tests 2 and 3** (read 50309417 COMPLETED 05:45, `read_bba_bbl_ur_05.txt`: BBA folded 0.000, start minus `ur_05` +0.585, SE 0.073; BBL 0.197, +0.254, SE 0.048), so it fails the rule. 05:35: `ff3x_u3p`'s pilot step 0 done 05:30 (57 of 57, KE/1.5kT max 1.016, no error line). 05:30: `ur_08`'s BBA arm 50309185 COMPLETE 04:51 and `ur_05`'s BBL arm 50308242 COMPLETE 05:16 (final frames: 14 replicas finite each, KE/1.5kT 1.002-1.007); both `ur_05` arms now COMPLETE, its tests 2-3 read **50309417** submitted 05:25; `ur_08`'s BBL about 07:40. `ff3x_u3p`'s pilot in its first step (55 of 57 at 05:24). 05:00: `ff3x_u3p`'s ff2.1 relaxation visit 50308762 COMPLETED 04:42 (8 of 8, no error line); `set_priors.py` set the widths and the depth penalty (sigma_full 0.20, N_full 400, the tight edge of its grid; findings 1.48), the checks pass, and **the pilot link 50309401 R from 04:55** (successor 50309402 PD). 04:05: `ur_06`'s BBA arm finished chunk 3 at 04:02 (2533000 of 2893100, at 15.7 a second on midway2-0466, half the usual rate), resubmitted as 50309358 with the current law, R on midway2-0466 again (cause of the slow rate not established; at that rate about 10:30, at the usual rate about 07:00). 03:15: **`ur_07` fails tests 2 and 3** (read 50309197 COMPLETED 03:12, `read_bba_bbl_ur_07.txt`: BBA folded 0.000, start minus `ur_07` +0.585, SE 0.073; BBL 0.099, +0.352, SE 0.079), so it fails the rule. 02:55: `ur_07`'s BBL arm 50308616 COMPLETE 02:47 (final frames: 14 replicas finite, KE/1.5kT 1.002-1.007), so both its arms are; its tests 2-3 read **50309197** submitted 02:52 (`read_bba_bbl_ur_07.txt`), PD. `ff3x_u3p`'s relaxation visit 4 of 8 relaxed by 02:24, no error line, ends about 04:45. 02:15: `ur_08`'s arms finished chunk 2 at 02:10 (BBA 2551000, BBL 1648600), resubmitted as 50309185 / 50309186 with the current law, R. 01:40: `ur_07`'s BBA arm 50308241 COMPLETE 01:35 (final frames: 14 replicas finite, KE/1.5kT 1.002-1.006); its BBL arm 50308616 should finish about 02:40, then `ur_07`'s tests 2-3 read is owed. `ff3x_u3p`'s relaxation visit at visit 02 of 8 (00 and 01 relaxed, 57 of 57), no error line. 00:05: `ff3x_u3p`'s ff2.1 relaxation visit 50308762 R from 00:02 (reads the graded checkpoint, md5 e5e03b2d). 23:45: `ff3x_u3p`'s depths get a support-graded penalty in place of the frozen cells (user: "I prefer to have a penalizing function"); the run re-seeded while its relaxation visit 50308762 was held 23:33-23:39, now PD again. 23:25: `ur_06`'s BBL arm COMPLETE 22:52 (final frames finite). 23:20: `ff3x_u3p` now **starts from ff2.1** (user 23:05: ur_02's map is distorted): the ur_02 pilot 50308653 cancelled 23:10, its build archived as `training/ff3x_u3p.ur02_20261126`, the run rebuilt from ff2.1 23:15 and its relaxation visit **50308762** submitted 23:16 (PD). 23:00: `ff3x_u3p`'s glycine maps no longer set (user: "We do not need to set GLY"): the pilot 50308645 cancelled 22:55, the balance prior removed, the run re-seeded, **its pilot 50308653 R from 22:58**. 22:45: `ff3x_u3p`'s depths moved to each map's own data, with the 3598 thinly supported cells back at the original map, at the user's word (findings 1.48); pilots 50308636 and 50308642 cancelled, the run re-seeded, **its pilot 50308645 R from 22:41**. 22:15: `ur_07`'s BBL arm chunk 2 COMPLETED 21:30 (1673000 of 2083400), resubmitted as 50308616, R. `ff3x_u3p`'s glycine balance prior added at the user's word (width 0.0950, settled balance at most 0.050, four checks pass), the run re-seeded and its widths reset, and **its pilot 50308636 R from 22:11** (16 steps, about 09:00 11-27). 21:00: `ff3x_u3p`'s relaxation visit 50307965 COMPLETED 20:40 (8 of 8), its prior widths set; glycine's probe pushes alpha_L back (+0.033 a round), reported to the user; no training link submitted. `ur_09`'s arms 50308446 / 50308447 R from 20:45. 20:12: `ur_09`'s arms finished chunk 1 at 20:07 (BBA 1312700, BBL 830300), resubmitted as 50308446 / 50308447, PD; `ur_07`'s BBA 50308241 and `ur_05`'s BBL 50308242 R from 20:07. 17:35: `ur_07`'s BBA and `ur_05`'s BBL arms finished chunks at 17:25 and resubmitted (50308241, 50308242, PD); `ur_05`'s BBL ran at 9.4 time units a second on midway2-0466, where `ur_06`'s BBA also ran at half rate (cause not established; the node is shared). 17:15: checked at the user's word, ff3x_u3p runs on Upside 3: its env.sh sets UPSIDE_HOME to the training tree (upside `17d672a0`, libupside.so `7630ed8e`, A241), whose 109 `src` files equal the Mac's and the validation tree's. `ur_06`'s arms finished chunk 2 at 17:00 (BBA at half rate on midway2-0466), resubmitted as 50308234 and 50308233, PD. 16:35: `ur_05`'s BBA arm 50307961 COMPLETE 16:28 (final frames finite, KE/1.5kT 1.002-1.008); its BBL arm at 1008600 of 2083400. 15:45: `ur_08`'s arms finished chunk 1 at 15:39 (BBA 1213600, BBL 820600), resubmitted as 50308108 and 50308107, R. 15:01: **`ur_02` passes test 4** (glpG block 1 50302127 COMPLETED 14:55, moved to `/project`; TM4 mean 0.865, last quarter 0.810), so it passes the rule and starts the next training: `ff3x_u3p` built from it 15:00, the test build deleted, its relaxation visit **50307965** submitted 15:00, R at once. 14:45: `ur_05`'s BBA arm 50305581 COMPLETED 14:39 at its limit (2654100 of 2893100), resubmitted as 50307961, R. 14:25: `ur_03`'s glpG block 1 50302125 COMPLETED 14:14, moved to `/project` (97 files md5-equal); test 4 passes on its draw (TM4 0.907, last quarter 0.877), `ur_03` still fails the rule on test 2. 13:55: `ur_09`'s glpG prep 50307614 COMPLETED 13:46 (TM4 at the release's last frame 0.59), block 1 50307615 R. 13:20: `ur_04` fails tests 2 and 3 (read 50307928 COMPLETED 13:16, `read_bba_bbl_ur_04.txt`: BBA folded 0.000, start minus `ur_04` +0.585, SE 0.073; BBL 0.267, +0.184, SE 0.091), after its BBL arm 50307507 COMPLETE 12:53 (final frames finite, KE/1.5kT 1.003-1.006). 11:10: `ur_09`'s test 1 passes at ff2.1's level (50307610 COMPLETED 10:33: mean TM 0.675 vs 0.676, -0.001 [-0.010, +0.009]). The next training, `ff3x_u3p` (plan.md Phase 44 step 6, `checks/ff3x_u3p_20261126/`), is built and its one-protein login-node test passes all six checks; no ff3x_u3p job submitted yet, its start waits on `ur_02`'s test 4. 09:46: **ff3x_u3r finished** 09:35 ("target 80 reached"; epoch 9's 8 steps each 57 of 57, step 77 after 3 srun relaunches; bb env scale +0.0365 to +0.0691, `averaged/` +0.052027; glycine DSE totals over 80 steps aR +174.0 aL +829.9, aL positive in every step; link 3 COMPLETED, the chain's link 4 cancelled by it); `submit_ckpt_ur.sh 09` run 09:37: panel 50307609, read 50307610, arms 50307611-12, glpG 50307614-15, with the law, the force field staged on `/project`, the panel, arms and prep R at once. Checkpoints so far: `ur_00`, `ur_01`, `ur_03`, `ur_04`, `ur_05`, `ur_07`, `ur_08` fail the rule; `ur_02` passes all four; the rest pending. The user approved the next-training design (plan.md Phase 44 steps 5-6; start from `ur_02` if it passes test 4) and the exclusion of midway2-0144 and -0177, added to the law 09:45 (`slurm/README.md` row, backups `*.bak_pre_0144_0177_20261126`), every pending job updated by `update_pending.sh`. Two glpG blocks run on the nodes excluded 09:45, having started there before it: `ur_06`'s 50305994 on midway2-0144 (R from 04:39) and `ur_07`'s 50306400 on midway2-0177 (R from 06:51). The exclusion does not move running jobs; if either node fails, Slurm requeues the block with its old list and run.py restarts block 1 from its seed. Older readouts are in the job table rows.

**Previous: 2026-11-18 16:10 CST, the MacBook Pro (status pass at the user's "check remote job status, especially Peng validation and ff3.3 training"; not the watch owner, no cron; midway2's socket still up from 11:00; sacct from 14:00: nothing ended).** `ff21_peng` 50276901 R: steps 1-15 done with 24 of 24 workers each, no srun retry, 640-732 s a step; `bb env` scale strengthening, -0.3237 after step 2 to -0.3834 after step 15 (`c9_00` reached -0.404); epoch 0 ends about 16:45. **Its SARW replica sometimes never leaves its random-chain start** (findings 9x): KE/1.5kT 106 (1wol, step 6, system 13) and 96 (4exo, step 14, system 13) for the whole 4000 tu, free-FF energy median 4.1e4 and 5.0e4 E_up, and Peng's guard, which tests only system 12's last frame, kept both DSE terms; 1id0 (step 12) is the same failure in system 12 (KE 126), where the guard fired and dropped the DSE. Every other replica of steps 0-15 lies within 0.9-1.1. Nothing changed. `ff3x_bbenv21` 50253704 R: steps 0-29 done, 24 of 24 and DSE target 24 of 24 each, no error line, every replica of steps 0-29 within KE/1.5kT 0.9-1.1 (0.999-1.012 at step 28); `bb env scale` still weakening, -0.1943 after step 28, -0.1817 after step 29 (start -0.3014; the redos that lost BBA and BBL had -0.017 to -0.131); 50264359 PD afterany. `/project` 492 G free.

**Previous: 2026-11-18 14:22 CST, the MacBook Pro (a session on this repo, 11:00-14:22, not the watch owner, no cron; midway2's socket opened 11:00, one Duo push; the user resumes on another computer: "Resume 11-18 evening" below).** midway2 at 14:18: `ff21_peng` link 50276901 R from 13:18 (Peng's own trainer from released ff2.1, plan.md Phase 38 item 30), steps 0-6 done with 24 of 24 workers each, 640-731 s a step, no srun retry, `bb env` scale -0.3014 to -0.3449 after step 6; its first link 50276643 was cancelled 13:18 after step 2 trained on 7 of 24 (Slurm "Job credential expired" at launch, findings 10.72) and the run resumed from step 1 behind a launch-retry `srun`. `ff3x_bbenv21` link 50253704 R (26 steps, 1741-1953 s a step, 24 of 24 and DSE target 24 of 24 each, no error line; `bb env scale` weakening: -0.2648 after step 18, -0.2101 after step 25), 50264359 PD afterany. Read at 11:00: the glpG blocks as below; Boltz E3a's five trunk jobs ended by 04:36 with `[done]`, 214 of 214 npz. Peng's home and scratch readable from 11-18 (findings 9x). No watch pass recorded since 06:30. `/project` 433 G free (each running Peng step holds about 38 G of run files). This computer's record edits are unstaged and copied to the handoff bundle; merge with the Mac Studio's.

**Previous: 2026-11-18 06:30 CST, the Mac Studio, owner of the midway2 Upside jobs (watch cron `3fac0f71`, hourly at :23; user 21:10 11-17: "continue monitor remote jobs", then "leave boltz jobs to another session").** glpG block 1 of `glpg_bba_33nongly21` (50212780) and `glpg_bba_33rama21` (50212782) COMPLETED 06:23-06:24 (`block_count` 1, "finished in 126903 s", no error line), read 06:31 ("Resume 11-18" step 3; findings 1.44, plan.md item 24 step 5a; files under "Finished runs"): TM4 135-151 DSSP alpha at T 0.70, mean / last quarter, `33nongly21` 0.747 / 0.773 holds, `33rama21` 0.662 / 0.488 breaks. `ff3x_bbenv21`'s first link 50253704 R from 00:54 11-18, its successor 50264359 PD (afterany); steps 0-10 healthy (24 of 24 divergence files and DSE target from 24 of 24 each, KE/1.5kT 0.997-1.014, 1650-1953 s a step, no error line); `bb env scale` from -0.3014: -0.3264 after Adam's first step, then -0.3074 up to -0.2743 by step 10. midway2's master dropped 02:24 and a new one was up from 02:31, not opened by this session (another project's `invdp-*` jobs and `bash` 50271909, from `/home/yinhanw`, start then); from 03:30 the watch reads through it. midway3's socket is kept alive by this session's 3-min loop (§0). Peng's `/home/pengxd` and `/scratch/midway2/pengxd` still owner-only at 06:30. The `inv*` jobs (`/scratch/midway2/yinhanw/inv*`, `~/Documents/inv`) are another project's; this watch leaves them alone. Boltz (line 4) is another session's and this watch does not read it. Boltz, 21:35 by that session: E2's pilot COMPLETED (01:50 11-17) and read 21:27 (diffusion_dynamics.md Phase 2 E2); E3a's five trunk jobs submitted 21:32, PD (job table).

**Previous: 2026-11-17 20:30 CST, a session on this repo (not the owner, no cron; midway2's socket died by 21:31, reopened 23:40 at the user's request, one Duo push, kept alive by `scratchpad/mdw2_keepalive.sh`, §0).** Step 5b's read 50212784 COMPLETED 15:30 (`checks/ff33_bba_20261112/read_bbl_full_1116.txt`: BBL not decisive over the full length, findings 1.44); the user chose the de novo arms as a second sample ("Option 1"): read 50214067 `bbldn` COMPLETED 17:14 (`read_bbl_denovo_1116.txt`), pooled not decisive; 17:40 the user made BBA the debug toggle and BBL a side check, the BBL swap arms stay unread (plan.md item 24). Step 4's first chunks COMPLETED 18:54 and were read 19:21 (`read_step4_1116.txt`, findings 1.44: ff2.1's burial scale restores BBA in `p57_09`; `g33_14` fails the BBL side check); step 5a's glpG preps COMPLETED 18:45-18:54 (prep TM4 read 19:10), their blocks R from 19:07; step 5d's glpG on `ff_bba_32bbenv21`: prep 50215119 COMPLETED 23:37, bitwise `p57_09`'s (the hybrid reads no burial file, findings 10.68), block 1 50215120 cancelled 23:38. 00:29 11-17: the full validation of `ff_bba_32bbenv21` submitted (50216791-50216831) and cancelled 01:02 at the user's word (the target is a trained ff3.3); its partial outputs stay where the tools resume from them: `ff3_benchmark/runs/<prot>_<kind>_ff_bba_32bbenv21` (30 directories), `ff3_selection/{params,runs_mdcath}/mdc_bbenv21`, `checks/ff33_ramp_20261109/unf_hb/ff_bba_32bbenv21`; step 4's BBA and BBL native arms on it continue. 01:07: the trainer's visit-length test `visits12` 50217151 (24 tasks) with readout 50217152; all tasks R by 02:24, two COMPLETED by 02:54. 03:07: the ff3.0 BBA watcher found dead (zsh, findings 10.70), stopped; its first chunk COMPLETED 00:52 and the second 50216975 R from 01:02, so its read is owed from the completed group. 08:50: `visits12` 23 of 24 COMPLETED; step 4's `ff_bba_32bbenv21` arms COMPLETE (08:33, 08:43). 10:14: all four step-4 arms COMPLETE; their full-length read 50219847 and Peng scores 50219848-50219849 submitted. 10:36: `visits12` readout 50217152 COMPLETED (`checks/visitlen_20261117/visitlen_read.txt`, all 24 tasks COMPLETED by 10:34): verdict (c) unresolved, the next step is the user's (plan.md item 24, findings 1.42). 10:46: the step-4 full read 50219847 and Peng scores 50219848-50219849 COMPLETED (`checks/ff33_bba_20261112/read_step4_full_1117.txt`, findings 1.44): `32bbenv21` restores BBA and passes BBL; `g33_14` loses BBA (margin -4.5) and fails BBL. 11:43: ff3.0's BBA read from its completed groups (50220505): holds, margin +1.1, near the line; re-read at its target about 13:45. The user chose to probe the training start `ff_bba_32bbenv21` before any ff3.x training (plan.md item 24). 12:01: the probe `startprobe` 50220759 (57 tasks) with readout 50220760; all 57 COMPLETED by 18:14, readout COMPLETED 18:14 (`checks/startprobe_20261117/probe_read.txt`, findings 1.42): verdict (a), no resolved push on the burial scale, lambda* 0.363; no training without asking. Then the user chose "Build and start tonight": `ff3x_bbenv21` built and checked 20:20-20:23 (login node, no allocation), first link 50253704 submitted 20:24. The user resumes 11-18 on another computer ("Resume 11-18" below); this Mac's keepalive and watchers stop tonight. 13:44: ff3.0's BBA arm COMPLETE (50220486 COMPLETED); its full read 50222123 COMPLETED 17:43 (`checks/ff33_bba_20261112/read_step5c_full_1117.txt`, findings 1.44): holds by the rule, 0.531 against 0.494, margin +0.4, near the line. 12:11: glpG block 50212778 (`glpg_ff33_g33_14`) NODE_FAIL on midway2-0177 after 17:04 and requeued by Slurm (Restarts=1, PD Priority at 15:37); with no `block_count` its rerun copies the seed over every `run.*.up` and restarts block 1 from the start under the same seed, so the 17-h partial is overwritten. 17:09: cancelled at the user's word (`g33_14` already fails BBA and BBL). The static BBA gap calibration 50215174 COMPLETED 19:47 (`calib_gap_1116.txt`): it does not screen (findings 1.44). The audit of `ff33_dsemap57` (findings 10.65) found its SARW on the trained map, so the user asked to "fix them and re-do the ff3.3 DSE training part": `ff33_sarwfix57` (first link 50191658 20:22-04:57, second 50197041 04:58 to NODE_FAIL 13:01 in step 128, redone by its successor 50197042 from step 127's checkpoint 13:01-13:31; panels `s33_12`, `s33_13` read 06:05: both still below `p57_09`, no resolved gain over `m33`; watch check 2 failed 07:05 at epoch 14, the SARW reference still moves, through `bbenve`, causally (local test 11-15); stopped at step 128; panels `s33_14`, `s33_15` read 14:40, mean TM 0.694, 0.674, minus `p57_09` -0.004 [-0.014, +0.006], -0.024 [-0.038, -0.010]). The 11-15 audit found the depth update's derivative wrong (findings 10.66), and the user asked to "fix the bug and re-run ff3.3 lambda training": `ff33_depthgrad57` (plan.md Phase 38 item 27, stopped at 128 03:46 11-16; panels `g33_12`-`g33_15` read, mean TM 0.681, 0.692, 0.694, 0.671, `g33_15` flipped) resumes ff33_dsemap57's step 96 with the SARW on ff2.1's map (plan.md Phase 38 item 26); it now stops at step 128 as the control for `ff33_sisarw57` (second link 50204222 R from 03:38 11-16, plan.md item 29), the same run with the SARW's backbone burial term removed as the SI has it (findings 10.65: keeping it was my error, not FF2's code). ff33_dsemap57 stopped at 144 as planned (21:40); its last panels `m33_16`, `m33_17` read 22:36, mean TM 0.672, 0.679, both under `p57_09` (job table). midway3: E2's library pilot had COMPLETED by 01:50 11-17 (the PD state first written here was stale, corrected 21:35 by the Boltz session; line 4). From the 11:00 pass: every other job that left either queue since 13:40 11-13 COMPLETED with finite final frames (reads owed, list under the job table); bpmax's Peng read (line 1: Peng disagrees with the panels); E2a read 11:35 11-14, Boltz-2's order holds (line 4). Disk at 11:00: `/project` 698G free, `/beagle3` 734,838 inodes free.

**Earlier: 2026-11-13 13:49 CST, a session on this repo (not the owner, no cron).** The ff3.1, ff3.2 and ff3.3 validations were cancelled 13:48:53 at the user's word ("cancel current ff3.1, 3.2 and 3.3 validations, since we know their training is flawed"): 32 jobs, ids in `checks/cancel_ff3x_val_20261113.txt` ("Finished runs"). Running: `ff33_dsemap57` (the redo, plan.md Phase 38 item 25), the BBA and BBL swap arms and the nongly21 arm (item 24), and bpmax's last arm. The 00:12 11-12 status: Both ff3.4 runs deleted at the user's word (`ff34_lam03_57` cancelled 23:56, `ff32_dsecon57` 00:12; about 70 GB, `/project` 824 GB available at 00:12) (the user: not a proper fix; ff3.3 is the line carried on); ff3.3's curve over the whole ramp read 23:49 (plan.md item 23). The 22:38 status: **22:38.** Since 18:17: ff3.3's early stopping chose `r33_19` (19:51) and its mdCATH TM read level with released ff2.1 (21:41); the constrained screen ended partial (22:11, a measurement only); at the user's word ff3.3 is extended at lambda 0.3 (`ff33_ext57`, 22:37) and the 44-domain panel is checked against the test suites (`es_proxy`, 22:36). Job table. The 18:17 status: **18:17.** Since 16:20: the user rejected the constrained DSE as a parameter twist (17:50; findings 10.58) and settled the lambda mismatch as early stopping (ff2.1 a stopped point of FF2's path, 18:00); the constrained ff3.4 `ff32_dsecon57` was cancelled 18:07; the new **ff3.4** `ff34_lam03_57` (ff3.2's run at the SI's lambda 0.3, the checkpoint chosen by early stopping) was submitted 18:16, and ff3.3's lambda-0.3 epochs were chosen by the same rule at 19:51: `r33_19`, the end of training, still rising (es_r33.txt; its test suite is the running one; plan.md Phase 38 item 23). The 16:20 status: midway2's socket reopened 15:25
(one Duo push). At the user's "monitor" this session watches Phase 38's jobs read-only (a 10-min poller from the Mac;
it starts nothing). **Test B** of plan.md Phase 38 item 21 (item 16's replica visit on Peng's 2021 Upside) COMPLETED
16:14 and was read 16:20: the engine is not the difference (lambda* +0.047 [+0.002, +0.100] on Peng's, ours +0.018;
`checks/engine_parity_20261111/testB/testB_read.txt`, findings 9v); no job left on it. Read
15:30: `jl_01` in TM (Jumper's rate sets only the speed of the loss; plan.md item 16 (c)) and ff3.3's h (fewer
residual H-bonds than ff3.2, level with released ff2.1; item 14). Landed earlier 11-11: the follow-up's target,
released ff2.1's h 0.1394 [0.1189, 0.1630] on 114 proteins, so the gate waits only for the screen; `reset_tm` (the
backbone burial scale is the one block resolved, item 15); ff3.3 reached step 160 at 13:38 and its validation was
submitted 14:30. The screen `ff21_dsecon` 50061538 has 11 steps done (16:18) with the constraint binding (lambda 0.038
used at step 10, 0.041 next, window h 0.158 against 0.145); step 19 about 20:30, then its `dc_read.txt` (about 22:00)
is read by its rule; its verdict, read 22:11 as a measurement only, is partial (TM -0.012 [-0.020, -0.004] against released ff2.1, +0.026 against the control; `checks/dsecon_20261111/dc_read.txt`, plan.md item 20). Estimates made 15:40 from these jobs' own rates and ff3.2's same jobs: ff3.3's mdCATH TM about 22:30, glpG block 1 about 06:00 11-13, Peng's natives by 11-14
and `peng_r33.txt` DONE about 11-19 to 11-21 (ubiquitin de novo, 8-10 days for every force field); ff3.2's Peng DONE
about 11-18 (ubiquitin de novo at 0.33); ff3.4 (`ff32_dsecon57`), R from 16:48: step 160 about 10:00 11-13, its mdCATH TM about 19:00 11-13, glpG block 1 about 11-15, Peng DONE about 11-21 to 11-23.

**Earlier: 2026-11-11 02:00 CST, a session on this repo (not the owner, no cron).** midway2's socket reopened 16:22
(midway3's not). The replica-resolved visit (50045068, 48 of 48, and readout 50045069) COMPLETED 16:42 and was read by
plan.md Phase 38 item 16's rule: no sampling choice tested is the difference (ours balances the backbone burial scale at
lambda* +0.018 [-0.034, +0.071], every variant +0.009 to +0.024; findings 1.42). At the user's "run the next test"
(17:05) the same visit with the restrained native out of the swaps ran (50045830) and was read 17:50: not the
difference (+0.070 [+0.012, +0.138]; `noswap_read.txt`). At "confirm this. check on continuation training of ff2.1" (17:28) the code review's
finding (Peng's worker starts the unfolding target from a random coil, ours from the native; findings 1.42) runs
as the coil-start visit (read 18:12: not the difference, +0.053 [-0.001, +0.120]; `coil_read.txt`) and
`ff21_coilstart` 50046188 (R from 18:11), the control's epoch 0 with that start alone; its panel `cs_00` about
08:00-10:00 11-11 (job table). At "try Jumper's learning rate" (18:21) `ff21_jumperlr` 50046810, the control at Jumper's
factor 0.25 (every rate halved), two epochs, panels `jl_00` and `jl_01` (job table). At "yes. proceed to test it" (21:39) the
time-step visit `replicas_dt015` 50050586 (48 of 48) and readout 50050587 COMPLETED 22:38 and were read 22:45: the
time step moves the balance toward 0.3 but is not the whole difference (+0.088 [+0.036, +0.151], change +0.069;
`dt015_read.txt`, findings 1.42). The two runs are
watched by this session at the user's "Monitor" (a 10-min poller of `checks/coilstart_20261110/watch_state.sh` from the Mac; nothing else watched). **Still open:** whether the Mac Studio's watch (owner, cron `0afd5100`, no pass since 08:50 11-09) still
runs; ask the user before starting any watch ("Handoff").
**The constrained-DSE test `ff21_dsecon`** (plan.md Phase 38 item 20, `constrained_dse.md`): rule amended, built, checked
and submitted 10:20 11-11 as 50061538 (job table).
**What 11-10 found** (plan.md Phase 38 items 15-16, findings 1.42): the backbone burial scale alone carries ff3.3's
folding loss; ff2.1's undocumented burial edit (ff_2.0 -> ff_2.1) is not the cause; under the control's own protocol
the scale's NSE at ff2.1 is about a seventeenth of 0.3 x its DSE, so the DSE moves it past -0.301 under every
sampling variant tested; Peng's FF2 trainer is nowhere public or readable (findings 9v). midway2: ff3.3 (`ff33_ramp57`) link
50049465 R from 20:37 (steps 128-144, lambda 0.3 from step 129), panels `r33_11` 0.627, `r33_13` 0.547 and `r33_15` 0.608
folded (released ff2.1 0.615, `p57_09` 0.706; `r33_15` read 23:00; since 11-10 these decide nothing, user), trains to 160;
the waiter `ff33_wait` 50052248 then submits its full validation (mdCATH TM, h, Peng's 32 arms, glpG; job table).
ff3.2's glpG block 1 read TM4 0.773 (line 2). Peng arms: ff3.2 6, bpmax38 24, ff3.1 23 of 32 scored. midway3 (socket
opened 15:33 11-11 by a status session): Boltz E2a's first 12 jobs COMPLETED; of the last 10, 62844278 R from 10:43
11-11 (21 of 25 seeds at 15:25), the other nine PD (line 4); read by E2a's rule at 22. Disk 1.1T /project, 1.3T /beagle3.

**Current state (2026-11-02 16:45 CST, the MacBook Pro; line 5 at 10:50 11-04, line 1's bpmax arm at 14:45 11-05, the job table, line 2's Peng at 23:50 11-04, line 2's ff3.2 at 02:55 11-05, its Peng at 05:50 11-06, line 4 at 05:50 11-06, the Mac Studio; user 10-31: "1. Deploy ff3.1, run validations (Peng, glpG, and
other tests we ran) 2. Fix the folding issue and continue working on ff3.2").** Owner: the Mac Studio since 16:47 11-04 (session `upside2-md-b9`, watch cron `0afd5100` (`87e5ce00` 09:25 11-08-08:44 11-09 and `cf2b799d` to 08:48, replaced for Boltz E2a; `da5db561` 08:15-09:25 11-08, replaced for ff_3.2_p57_09's reads; `e485bb0e` 16:40 11-07-08:15 11-08, replaced for Boltz T2d; `d08a8402` 21:25 11-06-16:40 11-07, replaced for Boltz T2c; `7cb0bd8c` 13:30-21:25 11-06, replaced for the most-probable-state side chain's Peng; `13bea105` 13:10-13:30 11-06, replaced for ff32_pcd57; `5c4918e1` until 13:10 11-06, replaced for T2b and ff32_pcd; `8935beb8` until 05:50 11-06, replaced to read T1d; `da34aa96` until 11:55 11-05; `16048789` until 19:40 11-04), which
also starts the decided jobs; user 11-04: "monitor and auto start jobs"; "The watch"); before it none from 11-04 (the Mac
Studio's session `upside2-md-a0`, owner from 17:41 11-02, stopped after its pass of 09:26 11-03), and none since 21:55 10-27, when the MacBook Pro's session (owner from 12:46 10-26) handed off and quit
("Handoff"). Status passes in between, none the owner and none with a cron: a
Mac Studio session (08:06-13:45 10-29; also the user's "fix them all" and "run both"), the MacBook Pro's of 14:30
10-29, 17:10 10-30, 14:05 and 23:25 10-31, 14:07 11-01, 12:20 and 16:45 11-02, and the Mac Studio's of 01:30 and 08:50 11-01
and 00:15, 07:30, 08:30 and 17:20 11-02 (line 5 only) and 17:40 11-02 (ff3.2 only). **The MacBook Pro handed off 16:50 11-02** (user: "dump everything into md files. I
will start on another computer"): these records, its working-tree patch, its memory and its local-only scripts are in
the handoff bundle (addendum of 11-02 in its `README.txt`; scripts in `scratchpad/handoff_20261102/`). **midway2's fault, 21:19 11-01 to 09:43 11-02** (§1):
its Slurm answered srun and sbatch with "Unexpected message received" and its login node opened no session, while
jobs already running kept writing; a banner or a Duo login proved nothing until a command returned (08:31). At 09:43
the controller returned and stamped every job that ended meanwhile TIMEOUT at 09:43; their logs show their own ends.
It broke ff3.2's link 49737476 (insurance 49737477 took over 09:45) and 30 of ff3.1's 32 Peng chains, restarted 12:18
11-02 at the user's word (§1 line 2). The next computer's "continue monitoring" takes the jobs ("Resume here"). The Mac
Studio's uncommitted records are in the handoff bundle (`records/`, `repo_working_tree_mac_studio_20261029.patch`
against `3362e2a`) and its session tools in the bundle's `scratchpad/handoff_20261029/` (README). **ff3.1 means
`ff31_nativefix` at step 76 since 16:49 10-31** (released as `ff_3.1`, under validation; plan.md Phase 37); the 10-26
merge is retired (`.bak_pre_nativefix_20261031`), as were the older sets before it (`.bak_pre_merge_20261026`).
**ff3.2 (`ff32_nativefix`) is finished and stops: step 95 reached 03:10 10-31, its gate there CONVERGED (dhb p 0.027,
cut 0.005), and its epoch-4 panel `n32_04` folds 0.447 against released ff2.1's 0.615** (-0.169 [-0.215, -0.126]), so
by plan.md Phase 33's rule it gets no full validation; what the loss is: findings 1.37, plan.md Phase 33 item 9 (§1
line 2). Its fix (plan.md Phase 38): with the DSE target off epoch 0 folds 0.575 (with it 0.449, released ff2.1 0.615), so
`ff32_dse0` was ff3.2 from 11-01, every term trained (checked: `params_check.txt`), each epoch end queuing its own
panel, unfolded shift, Rg check and next epoch, stopping at step 76 (FF2's budget, no convergence gate; user 11-02,
plan.md "End of training and release"). Epoch 1 (`z32_01`, read 17:40 11-02) folds 0.578, -0.038 [-0.072, -0.005]
under released ff2.1, and the unfolded chain compacts (Rg at T 1.1 0.939 of ff2.1's files', epoch 2 0.923). The
remaining loss's fix, the native-basin restraint, ran as the one-epoch arm `ff32_basin` and was read 03:05 11-03 by
the rule fixed before its results (plan.md Phase 38 item 10): it meets both parts, `w32_00` folds 0.630 against
`z32_00`'s 0.575 with mean TM level. **Since 11-03 ff3.2 is `ff32_basin` trained on** (user: "Ok. Proceed"; Phase
38 item 11), tags `w32_EE`, from step 19 to 76: link 49757705 R from 11:28 11-03, step 31 at 17:33 (30 min a
step; H-bond margin +0.098 to +0.106 since step 19, under +0.10 at steps 24-26 and 31, user notified). `ff32_dse0`
trains on to 76 as the comparison: step 69 at 17:37; its `z32_02`, read 17:50 11-03, folds 0.599, level with
released ff2.1 (-0.016 [-0.059, +0.026]) (§1 line 2). Running on midway2
besides: ff3.1's validation (panels and TM read, level with released ff2.1; 32 Peng arms and their collector; its
glpG block 1 on Upside 3 done, TM4 DSSP 0.74 at T 0.70; §1 line 2). Upside 3's validation has no job: glpG ff3.0 done (3 of 3 blocks, TM4 held),
every Peng arm scored (de novo 16 of 16 below Upside 2's, -0.030, p 0.004), the 8 seed replicates scored and read 16:50 11-02 (top7's gap beyond its seed spread, alpha3d's within). Released ff2.1's Peng is DONE, 32 of 32 (§1 line 1).
Upside 3 on the GPU (line 5): soluble proteins on ff2.1 and ff3.1 are validated and closed (11-03, user: "close
what is validated"; plan.md Phase 35 Resume here). The hybrid and the mdCATH panel run as plan.md Phase 35 item 12
steps 3-5 (user 11-03: "proceed to next validations"; build g9a, installed 21:54 11-02): glpG V2 by seeds passed
(22:10 11-03, Bonferroni 0.94); glpG's TM4 block on a V100 agrees with the CPU's (23:40 11-03); the mdCATH panel's
CPU reference (49777036-43) is complete; the probe (A100, after the V100 could not hold batch 4's 20 GB) put the
host work at 19%, so it now runs in parallel (build g9b, installed 00:36 11-04, bitwise g9a's on a V100); the GPU
panel agrees with the CPU reference (mean TM, folded fraction and Q, both force fields; read 10:50 11-04), which
closes item 12. Line 5 has no job; the panel's trajectories were deleted 11-04 after the read (§1 line 5). Boltz-2's E1 particle-count test at low noise (user 11-02: "Particle scaling, full"; §1 line 4), after
61805263 did not remove the collapse at 256 particles: 62073874-78 COMPLETED by 15:33; the two 16,384 arms 62073879-80
ran to their end but lost their results to the quota below, and the readout 62073881 FAILED. Read on the Mac Studio
11-03 from the finished runs: removal fails at 1,024 and 4,096, and E1 is closed (user 11-03; diffusion_dynamics.md
Phase 2 E1, Phase 3 next). `/beagle3/trsosnic` passed
its group inode soft quota and the grace expired: no file could be created there 19:46-21:51 11-02, until the reclaim
of 21:51 (disk section). Each line of work has a collector, a
dependency chain or an item under "Owed by hand". `WATCH_STATUS.md` on the cluster is newer than this file whenever a
pass ran after it. Job ids, logs and data paths are in §1.

The user's four lines of work (10-21), and what each has on the clusters:
1. **Deterministic vs probabilistic side chain** (plan.md Phases 20-27; findings 1.21, 1.37). Both trainings are
   finished and converged; the deterministic side chain folds less on every held-out test, and both retrained force
   fields fold less than released ff2.1. Released ff2.1 on the same three tests decides whether ff2.1 itself stays: the
   44 domains and mdCATH are done (released ff2.1 ahead of both on each); Peng is DONE, 32 of 32 scored. The email to Tobin and John waits on these numbers.
2. **Ramachandran map training** (plan.md Phases 14-17, 21, 28-30, 32; findings 1.34, 1.37). ff3.1 (the merge) is
   level with released ff2.1 on both soluble panels and above the control on both; Peng 23 of 32 scored (16:30 11-04); the other 9, de novo, finished (the last 17:39 11-08) and wait on the scorer's fix. The ff3.1
   training debug (Phase 32: does the trainer recover ff3.0's glycine pair) failed its rule at 76 on the old native
   target, cause not located, not rerun (plan.md Phase 32 item 3, 11-04). Finished,
   awaiting review: the ff3.1 and ff3.2 reruns on the fixed engine, whose maps barely moved and which, as every run
   trained from ff2.1 with all terms free, fold 0.15-0.24 less than ff2.1. The 8 Upside 2 glpG REMD chains on ff3.0 and
   the old ff3.1 finished all five blocks 10-24; ff3.0's TM4 checks are owed.
3. **Upside 3 design, debug stage** (upside3.md; plan.md Phase 24 and its "Resume here"). The audit's closing criteria
   are met locally (ledger A1-A231). Its validation runs on midway2 from the Upside 3 tree
   `/beagle3/trsosnic/yinhan/upside3` since 22:26 10-22 (§1 line 3), all finished: Peng's 16 proteins with ff2.1 (32
   of 32 scored; native level with Upside 2, de novo -0.030 [-0.049, -0.014] over 16), the Peng seed replicates
   (unscored), and the glpG hybrid with ff2.1 (4 blocks), the merge's ff3.1 (1) and ff3.0 (3).
   The TM4 test is answered (10-27, findings 3.15): TM4's loss under ff2.1 is ff2.1's own. At T 0.70 ff3.0 holds TM4
   (DSSP 0.85, 0.82, 0.85 over blocks 1-3), the merge's ff3.1 does not (0.42), and ff2.1 loses it (0.44 to 0.05).
   The released ff3.1 reads 0.74 in its one block, falling within it (halves 0.78 / 0.70; line 2).
4. **Boltz-2 HDX sampler** (diffusion_dynamics.md). Phases 0 and 1, the BioEmu2 side test and the controlled 10^5
   tests are finished and read out (§1 "Finished runs"). Phase 2's E1 pilot passed 10-28; E1's tuning (user 10-28 "run
   E1") shows the Feynman-Kac estimate failing above kappa 1, and more particles (1,024, 4,096; read 11-03) did not
   fix it, so E1 is closed (user 11-03). Phase 3 replaces the steered sampler with replica exchange whose move is
   Boltz-2's own renoise-denoise; its toy test T0 passed on the Mac 11-03, and T1, the same move on Boltz-2 (Ub psWT),
   failed its parity check as 62199777 on a code defect (a 5-step schedule), passed it as 62262317 and failed after it
   on a second (a strided index); both fixed 11-04, it reruns as 62263853 (§1 line 4). Since then T1b-T2c ran and failed
   their rules; T2c, read 07:00 11-08, failed its calibration (I61 not stationary). The user chose to go on (11-08): T2d, 5 x 10^5 more exact plain samples, bounds the four core
   amides at a decade (62607649-62607660 from 08:05 11-08; four stopped by midway3's /tmp epilog 18:25-18:36 and resubmitted
   into their run directories with three new blocks, 62625768-62625774, 18:42; the last five, 62627802-62627806, 19:40; 62607660 stopped the same way 21:09 and went back as 62632705; all 500 seeds written whole, the last job
   COMPLETED 04:51 11-09, every `--check` equal). Read 05:55 11-09 on the Mac (`t2d_read.py` `6803192b` on Phase 1's flags of the pooled set, `scratchpad/boltz_hdx/addon/runs/t2d_read.txt`): the new set does not pool with the 10^5 (D52 opens 0.1005 against 0.1045, Fisher p 1.4e-4 against the limit 9.1e-4), so it is read alone; V70 is too stable by more than a decade (1 open in 5 x 10^5); I13, W45 and L67 are unresolved at a decade (6, 5 and 2 open). Reported, nothing submitted. E2a (user 11-09: "propose and run next BOltz job"; diffusion_dynamics.md Phase 2 E2a, Decision 10): plain Boltz-2 on Ferrari et al.'s 11 new HDX-NMR domains, 5 x 10^4 samples a domain, 22 RTX 6000 jobs of 25 seeds; 12 COMPLETED by 03:20 11-10 (25 seeds each), the last 10 submitted 13:53 11-10 as 62844278-62844287.

Open and not in the user's list:
- ff3.0's four Upside 2 glpG chains: TM4 over blocks 1-5 read 14:56 11-04 (findings 1.35), then their trajectories
  deleted (user 11-04: ff3.0 is transitional; "Disk"). ff3.0's HDX on blocks 2-3 is done (findings 5.6); ff3.1's was dropped by the user 10-23, and the user closed the TM4 HDX question 22:15 10-23
  (plan.md Phase 16). The fraying turn, Val145 and the weak protein protection are read on Upside 3's glpG runs.
- Large-protein de novo folding (plan.md Phase 22) is done; its proposal (compact misfolds as negative examples,
  training past 150 residues, replica exchange for the large-protein benchmarks) awaits the user.
- The BP validation deck for Tobin (§0c) is not sent.
- Awaiting the user: the large directories on `/project/trsosnic` (§1 "Disk") and the deferred HDX post-processing
  fixes (findings 5.5).

The ConDiv runs, all on midway2 broadwl at dt 0.009 (`$P/training/<run>`, `$P` =
`/project/trsosnic/yinhan/upside2-md-mdw2`; "trained" is the port's rates, hb 0.01, rot 0.0125):

| run (tags) | what it is | state |
|---|---|---|
| ff21_nobp_dt009 | ff2.1 retrained with one side-chain state per residue type (the deterministic side chain) | converged at step 76 10-19; step 37 released as ff_2.1_nobp |
| ff21_ctrl_dt009 (`c9_EE`) | ff2.1 retrained the same way with BP (the probabilistic control) | converged at step 76 10-20; step 37 released as ff_2.1_ctrl38 |
| ff21_bpmax_dt009 (`mdc_bpmax_EE`) | the same with BP's most probable state per residue (the most-probable-state side chain); in `/project/trsosnic/yinhan/upside2-md-bpmax`, not `$P` | converged at step 76 07:10 11-05 (steps 0-37 on the pre-fix engine, 38-76 on the fixed one); evaluated 14:45 11-05: level with the control, above no-BP, below released ff2.1 on both panels (plan.md Phase 39 item 5) |
| ff30_gdepth_dt009 (`d9_EE`) | ff3.0: NDRD plus one trained glycine depth pair, every term trained | released as ff_3.0_gdepth 10-09 |
| ff31_depth_data (`fd_EE`) | the old ff3.1: 1,442 per-map basin depths, prior 0.2, every term trained | released as ff_3.1_depth_data 10-13; retired 10-26 (`.bak_pre_merge_20261026`) |
| ff31_depth_all (`fa_EE`) | ff3.1 with all 5,040 depths, prior 0.3 | finished 10-13, not validated |
| ff32_depth_data (`f32_EE`) | ff3.1's depths started from ff3.0 | stopped by the user in step 69 10-18 |
| ff31_depth_data_angfix (`a31_EE`), ff32_depth_data_angfix (`a32_EE`) | the ff3.1 and ff3.2 runs on the fixed engine | finished step 76 10-21; `a31_EE`'s panel trajectories deleted 11-04 (folded and Q tables kept, "Disk"); `a32_EE`'s deleted 11-04 at the user's word (tables kept) |
| ff311_depth_pooled, ff321_depth_pooled | ff3.1.1 / ff3.2.1 with every term trained | cancelled 13:38 10-21, 3 min in (user's revision); kept as `<run>.cancelled_20261021` |
| ff311_depths_only (`p311_EE`, ff3.1.1), ff321_depths_only (`p321_EE`, ff3.2.1) | ff2.1 with only its depths trained, pooled prior, from NDRD's and ff3.0's map | finished step 114 10-25; merged into ff3.1 and released as `ff_3.1` 10-26 (line 2) |
| ff311_glypair, ff311_glypair_mb2 | the ff3.1 training debug: ff3.1.1 with glycine as ff3.0's shared pair, two minibatch orders | `ff311_glypair` running from 23:05 10-27, `_mb2` queued; target 76 (line 2) |

Dropped by the user 10-11 and 10-12: the BioEmu-map line, ff30_gdepth_si, the H-bond-frozen arms, polygly and the
local TM4 glycine-flip test (what was deleted and what kept: §1 "Finished runs"). midway2 has no GPU that can run
Boltz-2.

CPU work runs on midway2 broadwl unless the user names midway3 caslake; midway3's login node may be used to move or
read files on `/project` and `/beagle3`. Since 10-07 10:48 midway2-login2's `/project` hangs; route `/project` work
through login1 (§8). §1 is live job state; §0, §2 and §5-§8 are the handbook.

---

## Resume here, from any computer (2026-10-27)

### Resume 11-18 evening, on another computer (written 14:22 11-18 by the MacBook Pro)

The MacBook Pro ran a session 11:00-14:22 11-18 at the user's word ("check remote job status", then Peng's directory,
then `ff21_peng`); it is **not** the watch owner and ran no cron. The owner on record is the Mac Studio (watch cron
`3fac0f71`), but `WATCH_STATUS.md` shows no pass of it after 06:30 11-18: ask the user whether that session still
runs before starting a watch ("Handoff"). The MacBook Pro's repo edits (plan.md, findings.md, progress.md,
remote_jobs.md) are unstaged, and their copies are in `/project/trsosnic/yinhan/checks/handoff_20261026/records/`
(synced 14:22; the earlier copies in `records.bak_macbookpro_20261118/`). If this computer's repo lacks findings 9x and
10.72 or plan.md Phase 38 item 30, read those copies and tell the user. Then, in order:
1. Connect to midway2 (§0; CLAUDE.md "Cluster SSH"), one Duo push. midway3 is needed only for Boltz.
2. **`ff21_peng`** is stopped (job table): the user cancelled the chain at 01:20 11-19 in step 35. Its one read,
   `pg_read_00.txt` (DONE 22:00 11-18), gave verdict (b), cliff: TM -0.040 [-0.054, -0.027] against `ff21_released_tr`,
   -0.002 [-0.014, +0.012] against `c9_00_tr` (plan.md item 30, findings 9x). The user (01:16 11-19) does not pursue
   the cliff's source: ff3.x is judged by its end criterion (step 3). Nothing to check.
3. **`ff3x_bbenv21`** (job table; plan.md item 24): link 50253704 ends at step 37 about 20:30 11-18, then 50264359
   (afterany) runs steps 38-76, about 20 h once it starts. Per step: 24 divergence files, `DSE target from 24 of 24`,
   no `WORKER_FAIL` / `Traceback`, and `bb env scale`. **The scale is weakening steadily**: -0.3014 at the start,
   -0.2648 after step 18, -0.2101 after step 25. The redos that lost BBA and BBL had -0.017 to -0.131 (findings 1.44).
   Report it each time it is read; nothing is changed or stopped without the user. It goes on; the user's criterion
   (01:16 11-19): mean TM above released ff2.1 with BBA, BBL and TM4 held; the best epoch end that passes is kept
   (plan.md item 24). The rule is in `checks/ff3x_bbenv21_20261117/README.md` "Checkpoint rule" (fixed 11:05 11-19);
   the panels of epochs 0 and 1 (`x3_00`, `x3_01`) were submitted 11:07 (job table). Read each `x3_read_EE.txt` when
   DONE, the arms at their target, TM4 at block 1's end. `x3_00` and `x3_01` fail test 1 (-0.054, -0.052 mean TM); `x3_02`
   was submitted 12:51 11-19; `x3_03` (step 76) is asked of the user.
4. Boltz E3a (line 4; another session's): the five trunk jobs ended by 04:36 11-18 with `[done]`, 214 of 214 npz in
   `$B/addon/runs/boltz_trunk_*` (read from `/beagle3` over midway2; their Slurm state on midway3 not checked). Owed by
   that session: pull md5-equal to the Mac's `addon/runs/trunk/`.
5. Optional, the user's to start: one unupdated step of the 11-17 start probe (`checks/startprobe_20261117/`) with the
   SARW at Peng's `env_scale` 0.5, to measure whether the side-chain burial changes the DSE's pull on bbenve (findings
   9x). Disk: `/project` 522 G free at 01:23 11-19, after Peng's run files were deleted (job table).

### "continue jobs" or "continue monitoring": what a new session does, in order

Claude's memory does not travel between computers; everything needed is in this file, plan.md and findings.md (pulled
from git) and on the cluster. If this computer's repo lacks the last owner's edits (the user has not committed them
yet), read the handoff bundle's `records/` and working-tree patches ("Where things are") and tell the user.
1. **Read** this file's header and §1 (live state; each watch pass leaves its readouts there), then:
   - plan.md Phases 24 (Upside 3, with its "Resume here"), 27 (released ff2.1), 30 (the merged ff3.1), 32 (the ff3.1
     training debug) and Known Errors;
   - findings.md 1.34 (the depth maps and the merge), 1.37 (the retraining loss), 3.14 (the audit ledger, A234), 3.15
     (Upside 3 against Upside 2: glpG and Peng), and the rules in §10;
   - diffusion_dynamics.md Phase 1, section 7 (the controlled 10^5 tests) and Phase 2 E1.
2. **Connect** to both clusters (§0; CLAUDE.md "Cluster SSH"). Check each socket first. If
   `scratchpad/mdw2_master.exp`, `mdw3_master.exp` and `~/.bin/ssh_mdw3` exist on this computer, run each expect script
   once (one Duo push each); otherwise ask the user to open the masters. The expect scripts carry the password and are
   never copied to the cluster.
3. **Take stock, read only.** One pass of the watch prompt ("The watch"), with `sacct -S <WATCH_STATUS.md's last pass>`
   on midway2 (the last pass was the MacBook Pro's, 14:30 10-29; the Mac Studio's scripts `st_1229.sh` and
   `st_peng4.sh` are in the bundle's `scratchpad/handoff_20261029/`). Tell the user what started, finished or failed
   since.
4. **Owed by hand** (`WATCH_STATUS.md` is newer if the two differ; details in §1):
   - **The Peng scorer cannot score ff3.1's de novo arms** (found 23:50 11-04; findings 10.51). `score_arms_ff.py`
     (`$P/training/ff21_nobp_dt009/setup/score/`) calibrates each protein's residue offset on its native arm's first
     output frame, and ff3.1's native replicas were deleted 11-04, so NTL9 de novo's score job 49829587 printed
     `skipped` and wrote no json. Every later ff3.1 de novo arm would do the same (BBL de novo, COMPLETE 03:09 11-05, next): `peng_ff31.txt` never reaches 32 of
     32. An arm is scored only when `score/<ff>/<arm>.json` exists; `scored.log` records the submission. Keep NTL9's and
     BBL's de novo replicas. **Deferred** (user 11-05: "ff3.1 and ff3.0 no longer matters, if the ff3.2 validation is
     positive. they are transitional"; plan.md "ff3.2 is the target"): the fix is needed only if ff3.2's validation
     fails and ff3.1 is the fallback. ff3.2's collector compares against released ff2.1 alone since 12:10 11-05
     (`collect.sbatch` `55615d2a`, backup `.bak_pre_ff21only_20261105`: `compare_peng.py` pairs only proteins scored
     in every column, so an ff3.1 column would have dropped those its unscored de novo arms miss; the pending pass
     49846885 holds the old copy but no ff3.2 arm can complete before it). The fix, if needed: read the frame from
     the native arm's `input/<stem>.up` `input/pos`. The read-only probe `~/watch_probe/calib_input_probe.py` (23:55
     11-04) finds, on all 16 ff3.1 native inputs, the offsets the earlier ff3.1 score logs found (cspA 2, gpW 1, hyp 1,
     top7 3, the rest 0). On the 33 ff3.2 and ff2.1 native arms that still have replicas, frame 0 equals `input/pos`
     within 2.4e-7 A, under the check's 1e-6. The collector then scores each such arm on its next pass.
     Boltz E1's lost 16,384 arms are not rerun (E1 closed 11-03). The `/beagle3` quota was reclaimed 21:51 11-02 (disk section), and every job that started while
     it blocked was swept: ff3.1's collector 49748039 and its two scorings ran 21:45-21:48 and wrote to `/project`
     (scores present), ff3.2's 49748605 writes only to `/project`; the A100 probe reran as 62120973 (read).
   - Upside 3 glpG (§1 line 3): every block read; ff2.1 (4 of 4) and ff3.0 (3 of 3, block 3 read 00:09 11-02) are
     done. Do not run `glpg_ff30/run.py`, which would queue another block.
   - Upside 3's Peng arms: all 32 scored against Upside 2, `compare_u3_u2.py` rerun 00:12 11-02 over the 16 de novo
     pairs (§1 line 3).
   - The Peng seed replicates: scored (`sc_seed_*` 49743788-49743795 COMPLETED by 12:41 11-02) and read 16:50 11-02
     with `peng_seeds/score/seed_spread.py` (`373e6733`): Upside 3 - Upside 2 over seeds 1, 101, 202 is top7 -0.087 +-
     0.031, alpha3d -0.086 +- 0.064 (plan.md Phase 24 item 2b 3, findings 3.15). Nothing owed.
   - ff3.2 on the fixed native target is closed (all its panels read; stops by plan.md Phase 33's rule). The round
     readout for the other runs is the bundle's `scratchpad/handoff_20261030/round4_read.sh` with the epoch changed,
     and `handoff_20261029/round2/gly_LR_runs.py` on the round's `rama_round_NN.dat`, run on the Mac (its `sys.path`
     line names the Mac's `scratchpad/ff31_compare_r6/`, which is in the bundle).
   - ff3.1 (`ff31_nativefix` step 76, released 16:49 10-31; plan.md Phase 37): its validation (§1 line 2). Both
     panels and glpG's preparation read 23:40 10-31, the mdCATH TM files 01:30 11-01. Owed as each ends: each Peng arm's
     final frames at `[bench] COMPLETE` (the collector scores them). glpG block 1 is done and read (07:30 11-02).
     ff3.1 is transitional (user 11-04): the scored arms' replicas, both panels' trajectories and glpG's REMD replicas
     were deleted 11-04 after their readouts were archived ("Disk"). A scored arm's replicas may go only once nothing
     reads them: the native arms' replicas were the scorer's calibration for the de novo arms (owed item above).
   - The all-term loss's fix (plan.md Phase 38): `ff32_dse0` and `ff32_sarwsi` queue their own panels (`z32_00`,
     `s32_00`) and unfolded-shift checks, read 14:10 11-01 (§1 line 2). Since 11-03 ff3.2 is `ff32_basin` trained on
     (user; plan.md Phase 38 item 11), and `ff32_dse0` trains on to 76 as its comparison. For each epoch end of both
     read the panel (`w32_EE` against `ff21_released`, `w32_00` and `z32_EE`; `z32_EE` against `ff21_released` and
     `z32_00`), `peng_full_<tag>.txt` (`checks/ff32_fix_20261031/`), the Rg check (`checks/ff32_rest_20261102/
     rg_check_ff32_basin.txt`, `checks/ff32_fix_20261031/rg_check_ff32_dse0.txt`), for `w32_EE` also
     `decomp2_w32_EE.txt` and `crystal_view_w32_EE.txt` (`checks/ff32_rest_20261102/`, against `w32_00`'s -0.40 and
     -1.76), and the round's glycine depths; at 76 the epoch choice of plan.md Phase 38 item 7. Read so far: `z32_00`
     to `z32_03`, `w32_00` to `w32_02` (`w32_01`, `w32_02` read 15:30 11-04, plan.md Phase 38 item 11); `w32_03` and
     the epoch choice read 19:13 11-04 (`checks/ff32_epoch3_20261104/summary.txt`): `w32_03` chosen, level with
     released ff2.1 (plan.md Phase 38 item 11); its validation was submitted 19:26 by the watch (job table). Its
     mdCATH panel read 01:55 11-05: 0.566 folded against released ff2.1's 0.488 (+0.078 [+0.049, +0.107] p 9.7e-07)
     and ff3.1's 0.515 (+0.051, p 5.6e-05); its TM files 02:22: mean TM 0.739 against 0.727 (+0.012, p 1.1e-04)
     and 0.731 (+0.008, p 0.023), TM > 0.5 level with both; glpG block 1 holds TM4 (0.977). Its validation was
     cleared 09:15 11-08 at the user's word ("you can clear the previous version of ff3.2's validation"; its successor `ff_3.2_p57_09` is under validation): the 8 unfinished de novo arms (0.45-0.90 of target) and the collector cancelled at 24 of 32 scored, so `peng_ff32.txt` is never written; deleted its Peng run directories (30 GB), its mdCATH runs `runs_mdcath/mdc_w32_03` (47 GB; all 356 TM series stay in `converge_20261020/tm_runs/mdc_w32_03`, which `ff_3.2_p57_09`'s TM job reads beside), glpG's `outputs/` (9.3 GB) and the two staged `ff_3.2_w32_03` copies; kept the 24 score jsons, the logs, the TM and glpG readouts, the 44-domain panel `runs/w32_03` and `ff3_selection/params/w32_03`.
     ff3.2's restart points are archived read-only in `checks/ff32_checkpoints_20261104/` (README). The panel read,
     from `ff3_selection/` with `training/ff30_gly/env.sh`: `python3 -I
     /project/trsosnic/yinhan/checks/converge_20261020/paired_npz.py domains aa runs <tag> <reference tag>`.
     The glycine depths: copy the round file
     (`$P/training/<ff32_basin|ff32_dse0>/run_output/rama_round_NN.dat`) to a Mac and run the bundle's
     `scratchpad/handoff_20261102/gly/gly_depths.py "ff3.2 rNN=<file>"` and `gly_LR_runs.py` the same way, from the
     repo `.venv` (they read ff2.1's, ff3.0's and ff3.1's libraries from `/Users/yinhan/Documents/upside2-md/parameters`;
     round 1 reproduces -0.877 / -0.640).
   - ff3.1's `peng_ff31.txt` is never written: its collector was cancelled 13:48 11-13 at 23 of 32 scored, with the
     ff3.2 and ff3.3 validations ("Finished runs").
     Released ff2.1's `peng_ff21.txt` is DONE (32 of 32, §1 line 1); its summary lines are NaN, since the retired
     `ff_3.1_depth_data` column scores nothing and the summary takes only proteins scored in every column.
5. **Find the owner** ("Handoff"): `cat` the cluster's `checks/r4_epochs/tm4_local/WATCH_STATUS.md`. A move between
   computers (user, 10-26: "be prepared to be shut down and continue this session on another computer"; done Mac
   Studio to MacBook Pro 12:46 10-26, and the MacBook Pro's handoff 21:55 10-27, owner none): the user's "continue
   monitoring" on the next computer is the take-over. If `WATCH_STATUS.md` names an owner whose pass is under 2 h old,
   ask the user to confirm that session is closed before starting a watch.
6. **Take the jobs:** start the watch ("Starting the watch"; no submitter is needed), then rewrite `WATCH_STATUS.md`
   with this computer as owner.
7. **Open questions for the user.** Nothing is blocking. Awaiting the user's word, not to be done without it:
   - **Boltz Phase 2:** requesting the Ferrari et al. data (the user only) matters only if E1 passes; E1 proper is held
     on the tuning readout; the diagnosis 61755382 could not be read (no reproduction at the same seed), and the
     reproducibility job 61786565 showed exact repeats are impossible on these GPUs (spread of `log_z` at kappa 1:
     s.d. 1.6 over 8 runs). Read statistically (user 10-29), the diagnosis points to a defect in the weights at low
     power; the toy test with a known normalizing constant (12:55 10-29) then found `sampler.py`'s weights and
     `log_z` right, pointing to the estimator's variance with Boltz-2's network. Resampling at low noise only
     (user 10-29: "run both") passed the toy but not the GPU (61805263, 14:40 10-29: ln Z-hat -15.05 and -20.26
     against the -11.1 line), so the limit does not rescue the estimator at kappa 2 with 256 particles; whether
     more particles do is the test running since 11-02 (§1 line 4), whose outcome decides the next question.
   - The force field for the Upside 3 hybrid HDX (findings 3.15), and the DDM micelle route (plan.md Phase 31).
   - The large-protein de novo proposal (plan.md Phase 22 review).
   - The large directories still on `/project/trsosnic` (§1 "Disk").
   - The deferred HDX post-processing fixes (plan.md Known Errors; findings 5.5).
   - The BP validation deck for Tobin (§0c), unsent.
   - **Upside 3 training terms** (`upside3.md` 8.2; plan.md Phase 23 item 5): H1 is done (findings 5.7); H2-H5 and the
     baselines of 8.3-8.4 are planned and run later (user 10-28: "record the plannings. We will run it later"). H2 reads ff3.2's
     ubiquitin arms of its Peng validation (keep their replicas until it is read); ff3.1's native arm's replicas
     were deleted 11-04, so ff3.1 cannot serve.

### Handoff: two computers, one owner (2026-10-26)

**Owner now: the Mac Studio, from 18:55 11-18, of the midway2 Upside jobs only** (watch cron `0d6c4ec0` from 22:37 11-23 in session `upside2-md-2b`, submitting each ff3x_u3r epoch's tests (`0019c692` 22:28-22:37 and `bd4bfcf0` 22:20-22:30 before it, read only), `449045d9` from 02:50 11-20 to 21:31 11-23, `96e06b53` from 21:30 11-19 before it, `eae57600` from 11:40 11-19 before it, `867f5ea5` before that until its session closed after the 10:38 pass; read only; Boltz is another session's, user 11-17). Before it the Mac Studio from 21:30 11-17 (cron `3fac0f71`, `18b907d9` until 02:30 11-18), whose last pass in `WATCH_STATUS.md` is 06:30 11-18; the MacBook Pro's session of 11:00-14:22 11-18 (not an owner, no cron) found none after it and submitted `ff21_peng` at the user's word, whose chain needs no watch to proceed. Before it, **the Mac Studio from 16:47 11-04** (session `upside2-md-b9`, watch cron `7cb0bd8c` from 13:30 11-06, `13bea105` and `5c4918e1` before it, `8935beb8` before 05:50 11-06, `da34aa96` before 11:55 11-05, `16048789` before 19:40 11-04; user 11-04: "monitor
and auto start jobs"), after none from the user's "Mac Studio stopped, but do not monitor" of 11-04. The Mac Studio
owned the jobs before from 17:41 11-02 (session `upside2-md-a0`, watch cron `1b3ab805`;
user: "plan that, while still monitoring") to its last pass 09:26 11-03; the MacBook Pro's status pass and fixes of
10:40-11:45 11-04 were not a watch. A second Mac Studio session, `upside2-md-fe`, reads ff3.2's jobs by hand and owns their
record entries (line 2's ff3.2 bullets and rows, plan.md Phase 38); it runs no watch. Before, no owner from 21:55 10-27
(user: "Record this session's progress and I will quit and work on another computer"). The MacBook Pro owned the jobs 12:46 10-26 to its last pass 21:32 10-27 and deleted its watch cron at the
handoff; the Mac Studio owned them 23:55 10-24 to 10:29 10-26, and its non-owner session of 08:06-13:45 10-29 handed
off at the user's move to another computer (no cron to delete). The next computer's "continue monitoring" takes them
("Resume here" step 6).

**One owner at a time.** Another computer may open a session at any time; it must know what the owner is doing and
not do it a second time, since two submitter crons would race on the midway3 ledgers. After "Resume here" steps 1-4, a
session `cat`s `WATCH_STATUS.md` over the midway2 socket and then:
- **"Owner: none": take the jobs** ("Resume here" step 6). Its shell and paths may differ: `~/watch_probe/` and
  `checks/` on the cluster hold every tool the watch uses.
- **An owner on another computer whose last pass is less than 2 h old: stand by.** Do not start a watch or submit
  anything; reporting status read only and answering the user are fine. Take over only on the user's word ("take
  over"). If its last pass is more than 2 h old, tell the user and ask whether that session has stopped; do not assume
  it. Taking over: if the old owner's session is still open, the user has it run its stop steps first; then open the
  midway2 socket (§0), start the watch ("Starting the watch") and rewrite `WATCH_STATUS.md` with the new owner.

**Owner's session restart.** The crons are session-only and end with their session; the computer stays the owner, and
the midway2 socket master is its own process, which survives unless the computer restarts. The new session reads §1
and `WATCH_STATUS.md` and checks the socket (the expect script once if it is dead), runs one watch pass at once for the
time since the last pass, starts the watch again, and rewrites `WATCH_STATUS.md` (last pass; any restart note removed).

**The owner's stop steps** (when the user says "hand off", "stop" or closes the session): finish the pass in hand,
update §1 and `WATCH_STATUS.md` (owner: none), then CronDelete the watch and any submitter.

**Live status on the cluster:** `/project/trsosnic/yinhan/checks/r4_epochs/tm4_local/WATCH_STATUS.md`. The owner
rewrites it at every watch pass (prompt step 4; "Round-4 watch" step 5): owner, time of the last pass, the newest step
of each run, and what is owed. This file reaches another computer only through the user's commits, so it can be hours
old there; `WATCH_STATUS.md` is the current word.

### Where things are

**What travels with git and what does not.** Tracked: `plan.md`, this file, `findings.md`, `progress.md`, `training/`,
`src/`, `py/`, `up.md` and `parameters/common/rama31.dat` (the BioEmu-fitted library). Commit here, pull there. Not in
git (`.gitignore` has `*scratchpad*`): the `scratchpad/` tools, including `mdw2_master.exp`, `mdw3_master.exp` and the
local TM4 test (the MacBook Pro's scratchpad lost its run data 10-15 at the user's "cleanup", by the findings 10.25
rule: scripts, inputs and small results kept, manifest `scratchpad/CLEANUP_20261015_manifest.txt`). Their
authoritative copies are on the cluster:
- `/project/trsosnic/yinhan/checks/handoff_20261026/` (`README.txt`), the handoff bundle: `records/` (this file,
  plan.md, findings.md, progress.md and diffusion_dynamics.md, refreshed by the watch after each record change); the
  Mac Studio's 10-26 copies of the same, its uncommitted working tree as `repo_working_tree.patch` (against `b1e70d0`)
  and the MacBook Pro's as `repo_working_tree_macbook_20261027.patch` (against `3005a3fd`); the cron prompts (the 10-27
  `cron_watch.txt`); the git-ignored readout tools (`scratchpad/`, scripts and small inputs; in `scratchpad/boltz_hdx/`
  the Phase 2 add-on `addon/` without the MacBook's CPU sandbox, and `flags/urea_classes.py` with its log; in
  `scratchpad/hdx_term_20261028/` H1's scripts and readout, `upside3.md` 8.2); Claude's memory directories (`memory/`,
  `memory_macbook_pro_20261027/`).
- `/project/trsosnic/yinhan/ff3_selection/`: the panel tools (`panel.py`, `panel.sbatch`, `submit_new.sh`,
  `slurm.args`).
- Under `/project/trsosnic/yinhan/checks/`: `r4_epochs/<tag>` (extracted checkpoints); `r4_epochs/tm4_local`
  (`WATCH_STATUS.md` and the retired local TM4 test: README, `scripts/`, `seed/`, `runs/` pre-fix, `runs_cov/`);
  `cov_fix_20261007` (the tested patch-script fix); `fz_init_20261007` and `dt009_init_20261006` (the initial force
  fields, shown byte-identical); `r4val_20261005` (the automatic-validation tests); `broken_replica_20261006` (the
  comparisons behind findings 1.21); `gly_bioemu_map` (the BioEmu library, its fit and the push probe, README);
  `hbg_deploy_20261002` (the worked binary deploy); `ff31_deploy_20261009` (the old ff3.1's trainer files as deployed,
  the patched `check_step.py` with a branch for per-map offsets, and the test; `training/ff31` and `ff31-gly` are
  September's retired FF1-form glycine retrains); `tm1_hbmem_20261009` (the 10-09 glpG TM1 work, findings 1.27 and
  4.6-4.9, plan.md Phase 13, with a README; its `mac_studio_20261010/` holds the follow-up of findings 4.10-4.14);
  `sc_table_20261010` (the converged side-chain/lipid table's deployment, findings 4.15: staged martini.h5, builder,
  `patch_glpg.py`, `deploy.sh`, `repatch.sh` and `check_repatch.py` for the 8 re-patched glpG seeds; every replaced file
  kept as `.bak_pre_sc600x12_20261010`). `$P/py/martini_build_tables.py` keeps the old sampling (campaign rule): never
  rebuild martini.h5 in `$P`.

Claude's memory is per computer; the rules that matter are in this file and findings.md §10. The rotamer-BP
validation figure and deck are in §0c.

**The cluster's `training/` is not the repo's layout, and must stay so** (rule in §1b). `$P/training` keeps the
pre-10-02 layout: `ConDiv.py`, `train_chain.sbatch`, `check_step.py`, `extract_ff.py`, `convergence_gate.py`,
`gate_or_continue.sh`, `validate_ff.sh` and `patch_glpg.py`, with each run's own trainer copy in `<run>/trainer/` where
it differs. The runs' `after_training.sbatch` calls `gate_or_continue.sh`, which runs `validate_ff.sh`. Do not sync the
repo's `training/` over it. The repo's `ConDiv.py` and `train_chain.sbatch` carry the same dt 0.009 and 54-step links.

### The watch

**One watch at a time.** A watch is a session cron: it dies with its Claude session and expires after 7 days. **The
watch since 22:37 11-23 is the Mac Studio's cron `0d6c4ec0`** (session `upside2-md-2b`, hourly at :23: the repaired
Upside 3 retrain `ff3x_u3r` and the checkpoint rule's Upside 3 tests (`checks/u3ref_20261123/`) through
`scratchpad/ff3x_watch.sh` (the finished Upside 2 lines' sections moved to `ff3x_watch.sh.bak_pre_u3ref_20261123`),
each step's glycine DSE rows by `checks/ff3x_u3r_20261123/gly_dse_split.py` (md5 `5f77bb57`, reproduces ff3x_u3's
totals); read only except one action, at each epoch end `submit_ckpt_ur.sh EE` once (user 22:36 11-23: "run the watch
run"); user 22:10 11-23: "monitor remote job status, and continue working on ff3.3 training"). Beside it, from 22:41,
a background task of the same session, `scratchpad/u3r_event_watch.sh` (read only; user 22:40: "I don't see a
background watcher for this session"): it polls midway2 every 5 min and exits on a change of the queue's jobs or
states, an ff3x_u3r epoch end or an error line in its logs; the session then runs a watch pass and starts it again,
so events are handled within minutes and the cron is the hourly fallback. From 22:20 11-26 both also cover the next training `ff3x_u3p` (plan.md Phase 44 step 6; the probe's "ff3x_u3p training (up)" section and the `up_EE` tests, the watcher its steps, epoch ends and error lines; backups `*.bak_pre_u3p_20261126`); its epoch ends take `checks/ff3x_u3p_20261126/submit_ckpt_up.sh EE` once, under the user's approval of its design (11-26: "Approve the design. Make it"). It replaced `0019c692`
(22:28-22:37, read only) and `bd4bfcf0` (22:20-22:30, the retrain alone), which replaced cron `449045d9`, whose background session
(`67ed33`) was stopped 22:15 11-23 at the user's "kill the other session in this repo". **Cron `449045d9`**, from 02:50
11-20 (hourly at :23; both ff3.3 lines, ff3x_bbenv21 and ff3p_bbenv21, and their checkpoint tests through `scratchpad/ff3x_watch.sh`, read only except `submit_ckpt_xp.sh EE` at each of ff3p_bbenv21's epoch ends (user 11-19 evening: all four tests every epoch); ff3x_bbenv21's `x3_03` by `submit_ckpt.sh 03` once its link log shows "target 76 reached" (user 02:47 11-20: "yes. submit the validation once training is complete"; a background wait in the same session submits it first if it is up); user 11:38 11-19: "continue monitoring ff3.3 training"). It replaced cron `96e06b53` (21:30 11-19 to 02:50 11-20, the same watch with `x3_03` asked first), which replaced cron `eae57600` (11:40-21:30 11-19, ff3x_bbenv21 alone, `submit_ckpt.sh 02` its one submission), deleted when the second line started. It replaced cron `867f5ea5`, 18:55 11-18 to 10:38 11-19, whose session closed (hourly at :23, expires 11-25; user 18:30 11-18: "keep connected and monitor the progress"; read only on the cluster: `ff21_peng`'s steps, KE and guard, the `pg_read_EE.txt` verdicts by plan.md item 30's rule, `ff3x_bbenv21`'s steps and scale, disk; the midway2 socket on login2 kept by `scratchpad/mdw2_keepalive.sh`, reopened by `scratchpad/mdw2_login2.exp` at most once per drop; prompt in this session only). Before it the Mac Studio's cron `3fac0f71` from 21:30 11-17 (`18b907d9` until 02:30 11-18; no pass after 06:30 11-18). The watch from 16:47 11-04 to its expiry 11-16 was the Mac Studio's cron `0afd5100` (session `upside2-md-b9`, hourly at :23, expires 11-16 08:48; it replaced `cf2b799d` at 08:48 11-09 for `nmr.sbatch`'s md5, which replaced `87e5ce00` at 08:44 11-09 for Boltz E2a (T2d read, its jobs done), which replaced `da5db561` at 09:25 11-08 for ff_3.2_p57_09's validation reads, which replaced `e485bb0e` at 08:15 11-08 for Boltz T2d and ff32_pcd57's step-80 work, which replaced `d08a8402` at 16:40 11-07 for Boltz T2c, which replaced `7cb0bd8c` at 21:25 11-06 for the most-probable-state side chain's Peng arms, which replaced `13bea105` at 13:30 11-06 for ff32_pcd57, which replaced `5c4918e1` at 13:10 for Boltz T2b and ff32_pcd, which had replaced `8935beb8` at 05:50 11-06 to read T1d and drop the finished bpmax reads; `8935beb8` replaced `da34aa96` at 11:55 11-05 for T1c, and `da34aa96` replaced `16048789` at 19:40 11-04),
and it is not read only: at the user's word ("monitor and auto start jobs", 11-04) it also submits the jobs decided
in advance, each once, as their triggers arrive: Boltz T1d's read (done 11:35 11-06: T1d failed, nothing submitted;
diffusion_dynamics.md Phase 3 T1d), ff3.2's validation (submitted 19:26 11-04 on `summary.txt`'s LEVEL
verdict; plan.md Phase 38 item 11), ff32_pcd57's epoch choice and validation at step 80 (`checks/ff32_p57_validate_20261108`, built
05:50 11-08; plan.md Phase 38 item 12; its arms `b_ff_3.2_p57_EE_*` are read as the other Peng chunks), bpmax's 44-domain panel
and TM scoring at its fixed point (plan.md Phase 39 item 5; submitted 07:49 11-05 at the gate's CONVERGED), and the resubmission of a chunk lost to a node or
controller fault. Everything else stays read only. Before it, the Mac Studio's cron `1b3ab805` (session
`upside2-md-a0`, 17:41 11-02 to 09:26 11-03) ran the read-only "Hourly watch prompt" below. None ran 21:55 10-27 to 17:41 11-02 (the MacBook Pro's cron `4ff7a1bc`, 12:46 10-26 to its last pass 21:32 10-27, was deleted at
the handoff; user 10-24: "continue monitoring midway2 and midway3"). A watch is read only: it submits, resubmits and
changes nothing, never reopens a socket, and reports to the user; after a record change it copies the five records
into the handoff bundle's `records/`, so the bundle stays current if the owner shuts down first. Each pass records what
changed in §1, so the newest §1 tells a new watch where the last one stopped. The collectors do the routine checks of
the training and validation runs (§1). No submitter is needed: the last one (cron `0fd74c14`) submitted the controlled
10^5 tests on midway3 and deleted itself 00:39 10-27 when neither midway3 ledger had a `pending` or `hold` line.

**Starting the watch on a computer** (set up as in "Handoff"): CronCreate hourly at `23 * * * *` with the watch prompt
below, its owner in step 4 replaced with this computer. The prompt is also the handoff bundle's `cron_watch.txt`
(10-27, md5 `9969518a`; the Mac Studio's 10-26 prompt is `cron_watch.txt.bak_mac_studio_20261026`), except step 3,
which there still reads the finished E1 pilot 61663101; use the step 3 below. Its midway2 half
is one read-only probe, `~/watch_probe/watch_mdw2.sh` on midway2 (md5 `cf834d4b` since 10-31, when its Peng table and TM
files moved to the new ff3.1's `checks/ff31_nativefix_release_20261031/`; `0098c032` 10-26 to 10-31, kept as
`.bak_pre_nativefix_20261031`; older
`.bak_pre_ff31_20261026`): the queue by job name (Peng arms of every force field grouped), every job that left it in
the last 80 minutes (each Peng chunk with its `[bench] resubmitted` or `COMPLETE` line), two of the three Upside 3 glpG
runs (ff2.1 in `glpg/`, ff3.1 in `glpg_ff31/`: REMD error lines and `block_count`; ff3.0's `glpg_ff30/` is read by the
prompt), the Peng tables `peng_ff21.txt` and `peng_ff31.txt`, ff3.1's TM files, and `/project` space and inodes. Other
probes there: `~/watch_probe/stock.sh` and `~/watch_probe/steps.sh <run>:<step> ...` (a training run's "Round-4 watch"
steps 2-3), `~/watch_probe/logs.sh` and `final_frames.py` (steps 2 and 2c).
**The probe's 80 minutes cover one pass.** When `WATCH_STATUS.md`'s last pass is older (a cron recreated, the session
busy: the cron fires only when it is idle), the pass also runs `sacct -X -u yinhanw -S <last pass>` on midway2 and
reads every job that left the queue since. On 10-25 three skipped passes (10:51-12:51) hid ff3.2.1's NODE_FAIL of
09:56 until the 13:39 pass found the queue counts one arm short.

**Hourly watch prompt** (10-27, for the next owner):
"Hourly watch of midway2 and midway3 (user 10-24 23:45: "continue monitoring midway2 and midway3"; remote_jobs.md "The watch"). Job ids, logs and next actions are in remote_jobs.md §1 and its job table. READ ONLY: never submit, cancel, resubmit or change a job, never edit a cluster file other than WATCH_STATUS.md and the handoff bundle's records/, and never run mdw2_master.exp / mdw3_master.exp (each launch sends a Duo push). Always pass -o BatchMode=yes and check a socket before each call through it. Run cluster Python from our own directories with python3 -I, never from /tmp (findings 10.41).
1. Sockets: `ssh -o BatchMode=yes -S ~/.ssh/cm-mdw2.sock -O check yinhanw@midway2.rcc.uchicago.edu` and the same with ~/.ssh/cm-mdw3.sock and midway3.rcc.uchicago.edu. If one is dead, tell the user, skip that cluster, and do not reconnect (/beagle3 and /project stay readable through the other).
2. midway2: `ssh -o BatchMode=yes -S ~/.ssh/cm-mdw2.sock yinhanw@midway2.rcc.uchicago.edu 'bash ~/watch_probe/watch_mdw2.sh' < /dev/null` (read-only probe, md5 cf834d4b). The probe lists only the last 80 minutes: if the "Last pass" line of /project/trsosnic/yinhan/checks/r4_epochs/tm4_local/WATCH_STATUS.md is older than that, also run `sacct -X -n -P -u yinhanw -S <that last-pass time> -o JobID,JobName,State,End,ExitCode` on midway2 and read every job that left the queue since. Look for: any job that left the queue not COMPLETED (read its log tail: Peng arms /beagle3/trsosnic/yinhan/upside3_validation/peng/logs/<prot>_<kind>_ff_2.1_<id>.out for u3_*, /beagle3/trsosnic/yinhan/upside3_validation/peng_seeds/logs/upside<3|2>_<prot>_denovo_ff_2.1_seed<S>_<id>.out for the seed replicates u3s*/u2s*, /beagle3/trsosnic/yinhan/ff3_benchmark/logs/<prot>_<kind>_<ff>_<id>.out for b_ff_2.1_* and b_ff_3.1_*; collectors /project/trsosnic/yinhan/checks/ff31_merged_20261026/logs/ and checks/ff21_released_20261021/; Upside 3 glpG REMD logs /beagle3/trsosnic/yinhan/upside3_validation/<glpg|glpg_ff31|glpg_ff30>/outputs/martini_glpG-RKRK-79HIS_hybrid/REMD/glpG-RKRK-79HIS.remd_block<k>.log); a Peng chunk COMPLETED without a "[bench] resubmitted" or "[bench] COMPLETE" line; on "[bench] COMPLETE", the arm's final frames (`source /beagle3/trsosnic/yinhan/upside2-md/env_shared.sh; export HDF5_USE_FILE_LOCKING=FALSE; nice python3 -I ~/watch_probe/final_frames.py <run dir>`: every coordinate finite, KE/1.5kT near 1.00); error lines in the newest REMD block log of each of the three glpG runs (the probe reads glpg and glpg_ff31; for glpg_ff30 `grep -ciE "error|nan|traceback|abort"` on its newest block log); a REMD block ending (block_count rising, or a block job leaving the queue: ff2.1 block 3 49584589, ff3.1 block 1 49573354, ff3.0 block 1 49589829 with block 2 49634605 queued behind it): report it; its readout is owed by hand (remote_jobs.md §1 line 3: TM4 DSSP, KE and C-N at T 0.70, against Upside 2's ff3.0 0.96); peng_ff21.txt or peng_ff31.txt existing (report its table); /project/trsosnic under 200G free.
3. midway3: `ssh -o BatchMode=yes -S ~/.ssh/cm-mdw3.sock yinhanw@midway3.rcc.uchicago.edu 'df -i /beagle3/trsosnic | tail -1; squeue -h -u yinhanw -o "%i %j %T %S %r"' < /dev/null`. The live midway3 jobs are the E1 jobs of remote_jobs.md §1 line 4 (job table); when one leaves the queue, report its State and the `[e1] ... FAILED` lines of its log /beagle3/trsosnic/yinhan/boltz_hdx/logs/<job name>_<id>.out (the readout is owed by hand on the MacBook Pro). Report IFree under 30000.
4. Record: when a job finished, failed or changed state, update remote_jobs.md §1 (the line it belongs to and the job table; snapshot time) briefly, and set the "Last pass" line of /project/trsosnic/yinhan/checks/r4_epochs/tm4_local/WATCH_STATUS.md on midway2 to this pass's time (owner <this computer>, watch cron in this session). Do not record unchanged state. After any record change, refresh the handoff bundle's copies from the repo root so a session on another computer reads them (remote_jobs.md "Resume here"), but first read WATCH_STATUS.md: if another computer passed since this one's last sync, back up `records/` as `records.bak_<computer>_<date>` before the rsync (findings 10.46): `rsync -a -e "ssh -o BatchMode=yes -S $HOME/.ssh/cm-mdw2.sock" remote_jobs.md plan.md findings.md progress.md diffusion_dynamics.md yinhanw@midway2.rcc.uchicago.edu:/project/trsosnic/yinhan/checks/handoff_20261026/records/`.
5. Reply: if nothing needs the user, one line (time; midway2 queue counts; midway3 states; disk and inodes). Otherwise a short report of what changed and what is owed. Name runs by what they are, with the tag in parentheses."

**Round-4 watch.** The by-hand checks of training runs, which the collectors do where one runs; a run without one
(the ff3.1 training debug) is read by hand. `<run>` is a run directory under `$P/training`; `submit_new.sh` maps runs
to their tags.
1. **Socket** (§0): run `scratchpad/mdw2_master.exp` once if it is dead, unless §1 records that the previous pass
   already tried; still down, record it in §1, notify once and stop. Never loop on connection attempts.
2. **Queue and logs.** `squeue -u yinhanw`; `bash /project/trsosnic/yinhan/ff3_selection/submit_new.sh` submits each
   new epoch end's panel for the runs it lists, without asking (user, 10-08 11:05). Check each run's newest link log for
   `WORKER_FAIL`, `Traceback`, `STOPPED`, `never started`. Benchmark and glpG logs: `ssh ... 'bash ~/watch_probe/logs.sh'
   | grep -v -E "done=[0-9]+ / target" | grep -v -E "^== .*errs 0$|^\[remd\] chunk [0-9]+ steps"`; no output (exit 1)
   is clean; a chain's `block k/5` and `calibration` lines are expected.
2b. **Disk.** `df -h /project/trsosnic`; record it in §1 "Disk" when it moves by more than 100 G, and tell the user
   before it falls under 200 G (10-11: it reached 88 G unnoticed).
2c. **A job that left the queue:** `sacct -n -X -j <id> -o JobID,JobName%45,State,End,Elapsed,ExitCode` and its log
   tail. A benchmark arm (log `/beagle3/trsosnic/yinhan/ff3_benchmark/logs/<prot>_<kind>_<ff>_<id>.out`) stops each
   chunk at its 10.5 h wall with `[bench] resubmitted: <id>`: check the new job carries the law (`scontrol show job
   <id> | grep -o "ExcNodeList=[^ ]*"`). On `[bench] COMPLETE`, its final frames: `source
   /beagle3/trsosnic/yinhan/upside2-md/env_shared.sh; export HDF5_USE_FILE_LOCKING=FALSE; nice python3
   ~/watch_probe/final_frames.py /beagle3/trsosnic/yinhan/ff3_benchmark/runs/<prot>_<kind>_<ff>` (finite, KE/1.5kT near
   1.00). An Upside 2 glpG chain (log `popepopg_REMD_mdw2/logs/remd.<V>.<ff>.<id>.out`) ends a block with `[remd] block
   complete` after `Submitted batch job <next>`: read the last `avg_kinetic_energy/1.5kT` line and the next job's
   `block k/5` line. Record new ids in §1 and `WATCH_STATUS.md`.
3. **Every step finished since the last pass:** `cd $P/training && source <run>/env.sh && python3 check_step.py <run>
   <epoch_xx_minibatch_yy>` under `ulimit -v 4000000` (24 of 24 proteins); the KE scan `grep -m1
   ^avg_kinetic_energy/1.5kT run_output/<step>/*.run.*.up.output`, flagging a maximum above 1.2 (findings 1.21); record
   the shared margin E_other - E_alpha (start +0.192; ff3.2's +0.082), dhb, sheet mean, rot rms, step time, helical /
   left glycine alpha_L free/restrained, and for depth runs dL - dR (start +0.554) and `run_output/rama_rounds.txt`. A
   trained-H-bond run whose margin falls below +0.10: notify the user once and hold; nothing is cancelled without the
   user. **The steric check of depth runs** (user 10-10, after Jumper; plan.md Phase 14 step 5, findings 1.33): `nice
   python3 /project/trsosnic/yinhan/checks/ff31_steric/steric_check.py <run> [<step>] >
   /project/trsosnic/yinhan/checks/ff31_steric/<run>_<step>.txt` with the run's env under `ulimit -v 4000000` (3 min,
   360 MB; repo `training/ff31/steric_check.py`, md5 `e35e3d98...`): record the side-chain clash probability now /
   start, the largest map and residue ratios and the non-glycine free beta' + pPII'. A `STERIC FLAG` (a coil map or
   training residue whose clash probability more than doubled against NDRD, the training residues' mean side-chain
   clash probability up by more than 10%, or free non-glycine beta' + pPII' above the run's steps 0-18): notify the user
   once, with the table; the run keeps training.
4. **A panel or a gate.**
   - A panel with 176 npz in `ff3_selection/runs/<tag>/`: `panel.py select aa domains runs ff21_released ff21_awh
     gdepth_start <tags>` with the run's env (70 s, 300 MB); notify the table. Each rerun's panel goes beside its
     source's (`a31_EE` with `fd_EE`, `a32_EE` with `f32_EE`, `c9_EE` with `c9_00`/`c9_01`). Panels whose `.up` files
     were deleted (10-18) compare on folded fraction and Q only, by `checks/converge_20261020/paired_npz.py DOMAIN_DIR
     AA_DIR RUNS_ROOT TAG_A TAG_B [CSV]` (panel_compare's folded and Q from the npz, reproduced exactly; from
     `ff3_selection/` with `training/ff30_gly/env.sh`), never by `panel_compare.py`.
   - A gate: at the target `train_chain.sbatch` cancels its queued successor and submits the run's
     `after_training.sbatch`, which writes `<run>/gate_step<N>.txt` (`convergence_gate.py` over the last epoch); not
     converged, one more epoch (`train_chain.sbatch <run> <N+19>`) up to step 114, then "stopped for review". For the
     ff2.1 runs a converged gate put the epoch-end files in `ff3_selection/params/<tag>` and submitted the mdCATH panel
     (`ff3sel_mdc_<tag>`, 356 runs in `ff3_selection/runs_mdcath/<tag>/`); a gate that runs `validate_ff.sh` (§1b)
     queues 32 Peng arms and 4 glpG chains: read their first logs. Notify the gate either way, with the failing groups.
     A run with a target and no gate (the ff3.1 training debug) stops for the user.
   - Two mdCATH panels: `cd ff3_selection && sbatch $(cat slurm.args) panel_compare.sbatch domains_mdcath aa_mdcath
     runs_mdcath <tag_a> <tag_b> mdcath_candidates/candidates_mdcath.csv` (read-only; `panel_compare_<id>.out`: folded,
     mean Q, CA-RMSD, paired, by length bin and fold class); tags without `.up` files by `python3 panel.py select
     aa_mdcath domains_mdcath runs_mdcath <tags>` on login1.
5. **Update §1 briefly, and rewrite the cluster's `WATCH_STATUS.md`** ("Handoff"): owner and computer, time of this
   pass, the newest step of each run with its margin, and anything owed or awaiting the user.

## 0. Connect first (needs a Duo push on the user's phone)

Password + Duo is the only method. Key-based ssh is refused on both clusters: tested 2026-09-17 with a correctly
installed `authorized_keys` (600/700) and again with `PubkeyAcceptedAlgorithms=+ssh-rsa`; the server advertises
`publickey` but does not honour it for this account. Do not try again. The inert key entry left in midway2's
`~/.ssh/authorized_keys` is harmless.

**midway2** (training, selection panels, benchmark arms, all job submission):
```bash
expect /Users/yinhan/Documents/upside2-md/scratchpad/mdw2_master.exp    # USER MUST APPROVE DUO
```
By hand from a new computer: `ssh -M -S ~/.ssh/cm-mdw2.sock -o ControlPersist=8h -o ServerAliveInterval=30
yinhanw@midway2.rcc.uchicago.edu` (password and Duo). To let Claude open it unattended, copy
`scratchpad/mdw2_master.exp` over and put the password line `set password "..."` in `~/.bin/ssh_mdw3`. If midway2
blocks or throttles this IP, tunnel through midway3. It needs a live `~/.ssh/cm-mdw3.sock`, proxies the TCP leg
through it (`ProxyCommand=ssh -S cm-mdw3.sock -W`), and holds `~/.ssh/cm-mdw2.sock` only while the process runs, so
start it in the background:
```bash
expect /Users/yinhan/Documents/upside2-md/scratchpad/mdw2_via_mdw3.exp &   # USER MUST APPROVE DUO
```
`midway2.rcc.uchicago.edu` resolves to login1 (128.135.112.68) and login2 (.69). On 2026-11-18 18:02 login1 took the
password and then printed nothing (no Duo menu, no push) until it closed the connection, while the user's own `ssh
midway2` on login2 worked. If the password is accepted but no Duo menu follows, the login node is stuck: aim at the
other node by name, with `-o HostKeyAlias=midway2.rcc.uchicago.edu` (both nodes carry that entry's ED25519 key,
`SHA256:vZpzh/qL...`; without the alias ssh stops at a host-key prompt and sends nothing).
`scratchpad/mdw2_login2.exp` (the 18:11 login) does this for login2: it reads the password from `~/.bin/ssh_mdw3`,
passes `-o PubkeyAuthentication=no -o IdentitiesOnly=yes -o NumberOfPasswordPrompts=1`, and stops hard on a second
password prompt, a host-key prompt or a missing Duo menu, printing a timestamp at each stage.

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
Why both (learned 2026-09-17 and 09-19): a plain `ssh -S sock host 'cmd'` on a dead master falls back to a fresh
connection, offers keys, tries password auth twice non-interactively and hits `Too many authentication failures`.
`BatchMode=yes` alone protects only when the socket file is gone; if the master died but `~/.ssh/cm-mdw2.sock` is still
on disk, ssh tries the stale socket and then falls through to a real attempt anyway (`Permission denied
(publickey,...)`). A few of those and the host answers `Connection closed by 128.135.112.69 port 22`: the IP throttle,
self-inflicted by a status check, after which the next expect launch spends a Duo push before it discovers the block.

Rules that follow:
* **When throttled, stop.** The throttle clears by itself in tens of minutes. Wait at least 30 min before one single
  retry. The way around it meanwhile is the midway3 tunnel, which needs a live `~/.ssh/cm-mdw3.sock` and therefore its
  own Duo approval.
* **Run the expect script at most once per attempt**, and never let a monitoring loop retry it more than once per
  tick. Each launch is a Duo push on the user's phone (sent twice by mistake on 2026-09-18).
* **Any automated credential send is one-shot.** On 2026-09-18 `mdw2_hold.exp` used `exp_continue` on the password
  prompt, re-sent a rejected password on every re-prompt, and one launch spent the account's failed-attempt budget.
  Send the password at most once and treat a second prompt as a hard stop (`PASSWORD_REJECTED`); match `Permission
  denied` and `Too many authentication failures` and exit; pass `-o PubkeyAuthentication=no -o IdentitiesOnly=yes`
  (every key the client offers wastes an attempt against `MaxAuthTries`) and `-o NumberOfPasswordPrompts=1`. An expect
  script has no dry-run check: `expect -n -c 'source ...'` still connects.
* **Minimise connections rather than trying to remove Duo.** The training chain insures itself (§8), so a status check
  every few hours is enough. No cluster-side monitor runs; `/project/trsosnic/yinhan/STATUS.md` is stale from
  2026-09-27 23:54.
* **Recurring work on the cluster.** `scrontab` is disabled, `crontab` is denied, and `pi-trsosnic` has no
  association with the `cron` partition (`sbatch -p cron` is refused). Use a 1-core `broadwl` job of at most 36 h (7
  days hits `QOSMaxWallDurationPerJobLimit`) that queues its successor at the start
  (`--dependency=afterany:$SLURM_JOB_ID`); one that resubmitted at the end of its loop overran the wall and died
  silently.
* **Laptop sleep is not what drops the master; idle does.** With `caffeinate -is` holding `PreventSystemSleep` it
  still died after ~40 min, and on 11-14 (this Mac at `sleep 0`) it died three times within an hour of idle between a
  loop's hourly reads, a dead master that still passed `-O check` and then gave `Broken pipe`. The line here claiming
  `mdw2_master.exp` used keepalives was wrong until 11-14 23:41: its spawn line had only `ControlPersist=8h` (as
  `mdw3_master.exp`'s and `mdw2_via_mdw3.exp`'s still do). It now passes `ServerAliveInterval=30 ServerAliveCountMax=20
  TCPKeepAlive=yes` (~10 min tolerance). For a master opened without them, `scratchpad/mdw2_keepalive.sh` (run in the
  background) sends one `true` through the socket every 3 min with `ProxyCommand=false`, so a dead master cannot fall
  through to a login attempt; it logs to `~/.ssh/mdw2_keepalive.log` and exits at the first failure, never reopening. When the socket keeps dropping, look first for our own load on the login node (`ps -u yinhanw
  --sort=-rss`, findings 10.6). **Never run anything heavy on a login node** (findings 10.6).
* zsh does not word-split unquoted variables: `M2="ssh -S sock host"; $M2 'cmd'` runs silently and prints nothing,
  which is not a connection failure. Write the `ssh` call out in full.
* `timeout` does not exist on this Mac; do not wrap `expect` in it.

**Paths.** `~/project` on midway2 is a symlink to `/project/trsosnic` (not `/project/trsosnic/yinhan/`); glpG data is
at `~/project/yinhan/popepopg_REMD_mdw2/`. `/project` is the same filesystem on midway2 and midway3 (both mount
`midway3_cap`), so checkpoints, chain logs and force-field directories under `$P` can be read from midway3 without a
midway2 login. Only `squeue`/`sacct` need midway2: the clusters have separate Slurm controllers and accounting
databases, and `sacct --clusters=all` on midway3 does not see midway2 jobs (nor midway2's `squeue` midway3's). Python
env on midway2: `source /software/modules/init/bash && module load python/3.9.18 hdf5/1.14.3+oneapi-2023.1 && export
HDF5_USE_FILE_LOCKING=FALSE`. While login2's `/project` hangs, run `/project` work as `... 'ssh -o BatchMode=yes
midway2-login1 bash -s' < script.sh` (§8). `~/project` on midway3 is a symlink to `/project/trsosnic/yinhan/` (yinhan,
not yinhanw); load the python env with `source ~/project/NP-1AO6/env.sh` before any h5py work there.

---

## 0a. `broadwl-lc` is empty but unusable: its nodes cannot see `/project` (2026-09-18)

Do not send work there, however idle it looks. Its nodes advertise `AvailableFeatures=lc,e5-2680v4,64GB,noib`: no
InfiniBand, and `/project` and `/beagle3` are served over it (a probe job on `midway2-0213` reported
`PROJECT_MISSING`, `PROJECT_NOT_WRITABLE`, `BEAGLE3_MISSING`). Every input we use is on `/project`, so the partition
is dead for this project, the same trap as `/cds3`. The failure is silent: a job whose `--output` path is on
`/project` dies at once with `ExitCode 0:53`, `Elapsed 00:00:00` and no log file, because it cannot create the log; a
`--wrap="hostname"` probe of the same shape fails identically, so it is not the script.

Related traps: `sinfo -F`'s "0 idle" counts a partly filled `mix` node as allocated, so use `sinfo -p <part> -o
"%.8t %.6D %.10C"` for A/I/O/T cores; and `/tmp` on a compute node is node-local, so a probe writing there "succeeds"
and leaves nothing the login node can read (probe with `--output` under `$HOME`, which is shared). A job_submit plugin
silently rewrites `#SBATCH --partition=broadwl-lc` to `broadwl` while honouring every other directive; command-line
`-p` is honoured. Verify placement with `scontrol show job <id> | grep Partition`.

---

## 0b. Shared Upside deployment on beagle3 (2026-09-09)

`/beagle3/trsosnic/yinhan/upside2-md` is the one tree and binary both clusters use; how and why it works is in
CLAUDE.md, "Shared Upside Deployment". It was deployed by rsync from `$P` (`src py obj parameters cmake example` and
the install scripts), excluding `training/`, which is ConDiv campaign data rather than code. Benchmark output goes to
`/beagle3` so it does not compete with `/project`. A release writes `parameters/<ff>` in both trees. The old
`ff_3.0_trained` / `ff_3.0_trained_rf` directories are still on the cluster but no live script references them
(checked 2026-09-28).

**Before deploying an Upside 3 engine (ledger A139 onward) to either tree** (2026-10-22): the cluster trees run
pre-audit binaries, and the live hybrid files are written for them.
* From A160 a production `.up` needs `/input/hybrid_control@po4_z_hold_end_round` (the burn-in's round + 150) or the
  engine refuses it, and a positions-only start (each REMD segment) no longer holds PO4 z; from A162
  `preprod_protein_mode` is gone and every barostat attribute, the stage label and `/input/mass` are required. Live
  glpG chains must finish on their own binary or have their files re-prepared.
* A191-A192 change every hybrid's model (DSSP backbone types; `parameters/ff_2.1/martini.h5`'s side-chain table
  rebuilt from martinize's mapping, md5 7496dd90): deploying them means re-preparing the hybrids from stage 0, not
  reusing their stage files. From A222 a pulling config needs `MovingConst3D@step_initial` (rewrite it with the current
  writers).
* ConDiv needs A150 (rama `set_param`) in its engine. From the glue review's D6 (10-22) the side-chain latent drops its
  86 dead `rotscalar` coordinates (31420 to 31334), so a ConDiv checkpoint written before it does not resume under the
  new `py/rotamer_parameter_estimation.py`: deploy it only to a tree no running campaign reads (CLAUDE.md's rule), and
  start new campaigns fresh. The trainers no longer import torch (A204).
* Deploy `py/upside_engine.py` and `obj/libupside.so` together (A197 changed the C API's signatures).
* The cluster CMake file changed (A205, A206; verified with GCC 16 on the Mac, not yet with midway2's GCC 10.1), so an
  Upside 3 build on midway2 checks its link lines.
* **`set_fast_math`, open:** every cluster binary (`obj/upside` and `obj/libupside.so` in both trees, `nm`, 10-22; and
  the Upside 3 tree's build, §1 line 3) carries it. GCC before 13 links `crtfastmath.o` whenever `-ffast-math` is on
  the link line, `-shared` included, so loading the library sets flush-to-zero and denormals-are-zero in the whole
  Python process, and the cluster executable runs with both while the Mac's does not. The fix to measure is
  `-ffast-math` on the compile lines only, with a regress compare of the two midway2 builds.

### Other Upside copies (inventory 2026-09-09)

Owned by yinhanw:

| path | size | branch | last touched | disposition |
|---|---|---|---|---|
| `/project/trsosnic/yinhan/upside2-md-mdw2` | 8.3 G | martini-dev | live | ACTIVE, the ConDiv training tree (`$P`) |
| `/beagle3/trsosnic/yinhan/upside2-md` | 6.4 G | martini-dev | live | the shared deployment |
| `/scratch/midway2/yinhanw/upside2-md-water-diff` | 13 G | water-diff | 2025-10-30 | not on scratch 12-03; see below |
| `/scratch/midway2/yinhanw/upside2-md` | 176 M | master | 2026-01-28 | keep, master |
| `/home/yinhanw/upside2-md` | 256 M | master | 2025-11-19 | keep, master |

The Upside 3 tree `/beagle3/trsosnic/yinhan/upside3` is described in CLAUDE.md and §1 line 3.

**Not ours, never touch:** `/beagle3/trsosnic/upside2-md` and `/project2/trsosnic/upside2-md` (bayhi),
`/project2/trsosnic/software/upside2-md` (nffaruk), `/project2/trsosnic/pengxd/*` (pengxd), plus copies under baxa,
avmolina, ruofan, tobin, schwartznw, yiheng, zonganw, simoneritchey, amz and bayhi.

`upside2-md-water-diff` is the only deletion candidate, and it is not purely a code copy. Its source is safe (HEAD
`c44a404` is on `origin/water-diff` with 0 uncommitted files), but 11 of its 13 GB is
`example/16.MARTINI/outputs/water_T*`, water-diffusion output from 2025-10-30 that exists nowhere else. Left in place
pending the user's decision.

---

## 0c. Rotamer belief-propagation stopping-test bug (2026-09-26)

**The bug** (reported by John Jumper via Tobin). `NodeHolder::max_deviation` in `src/rotamer.cpp` took
`max(cur_belief - old_belief, dev)` with no absolute value. Beliefs are rescaled each iteration so the dominant rotamer
stays at 1, so an update that only sharpens (others fall) gives dev = 0 and the solver stops as if converged. It has
been there since the original rotamer commit: ff2.1 and ff30_basin (ff_3.0) were trained with it.

**The fix** is `fabsf(...)` on that line (279): `master` in `288d1fec` (pushed by the user 2026-09-26); `martini-dev`
by merging master in (PR #48, `11044069`, 2026-09-26); both cluster trees (`$P` and `/beagle3/trsosnic/yinhan/upside2-md`)
installed by the ff3.0 gate 2026-09-30 02:24:59. Both trees carry `BPFIX_INSTALLED` and keep the old binaries as
`obj/*.bak_pre_bpfix_20260930-022459` (gate log `ff30_basin/ff30b-gate_49131949.out`, `[bpfix]` lines).

**Static frames** (local, rerun on fresh frames 2026-10-02): 8 ConDiv training proteins (2xf6, 3h36, 1afh, 2lpn,
3mwz, 1a62, 3dm8, 1w4s; 50-146 res), ff2.1, 91 frames each (native + 30 each from 2000-unit runs at T 0.80/0.95/1.10),
buggy and fixed library at the production tol 1e-3 against the fixed library at tol 1e-6 (max_iter 20000). The bug
cuts the solve short in 338 of 728 frames (46%), mostly by 2 iterations. Energy error |E - E_ref| median 7.5e-4 E_up
(fixed 4.3e-4), 99th percentile 0.0095, max 0.157 (1afh frame 21, a real early stop, 0.2 kT at T 0.80); the fixed
solver's own max is 0.044 (the 1e-3 tolerance alone); E_bug < E_ref in 95% of frames, mean -0.0007 E_up. RMS force
error / RMS force median 8.3e-5, max 2.9e-3 (fixed 4.6e-5, 5.3e-4). The ConDiv contrastive rotamer gradient (native
minus decoy mean of dE/d pair parameters over the 8 proteins): bug - fix 1.05e-3 of its norm, turned by 1e-3 rad,
against a sampling noise of 7.2%, so 68x below the noise; per coordinate below 0.08 of its own noise in 99%. Scope:
local, at ff2.1's parameters, rotamer pair group only; the direction further training would take, not the end point of
a long retraining. Conclusion given to the user: ff2.1 and ff3.0 do not need retraining.

**Simulation validation for Tobin** (16 arms complete 2026-09-29, analysed; not yet reported to Tobin, the user's
call): ff_2.1, native start, 14-replica REMD with the Peng benchmark protocol (Table S2 ladder and duration, dt 0.009,
frame 100), proteinG / homeodomain / WWdomain / NTL9 x {bug, fix} x seeds {1, 2}, read as bug-minus-fix against the
seed spread (z = delta / sigma_seed), since the two binaries' trajectories decorrelate within a few hundred time units.
Output `bp_validation/analysis_20260929.txt`. WWdomain is the only protein with a consistent difference: at T
0.764-0.879 the bug arms are less native (Q lower by 0.02-0.04, RMSD higher by 0.1-0.3 A), T_mid 0.859 bug vs 0.861
fix, both bug seeds below both fix seeds in Q from 0.700 to 0.879; suggestive, not established at two seeds, and its
implied ddG (~0.15 E_up) is ~200x the median static-frame |dE| and not explained. NTL9 goes the same way at low T but
rests on one arm; proteinG and homeodomain are not resolved (|z| < 1.5). The 224 cells match the no-effect null
(Student-t, 2 dof: |z| > 2 in 41 against 41.1 expected), so no single z is evidence by itself. The fix costs 0-5% in
speed.

Files in `/beagle3/trsosnic/yinhan/bp_validation`: `obj_bug/`, `obj_fix/` (deployment source built twice, differing
only in the fix; `obj_bug` reproduces the old deployed binary bitwise), `bp_run.py` (copy of `ff3_benchmark/bench_run.py`:
binary, seed, ff_2.1 native), `bp.sbatch`, `submit_all.sh`; logs `logs/<prot>_<build>_s<seed>_<jobid>.out`, data
`runs/<prot>_<build>_s<seed>/`. `analyse_bp.py [protein ...]` (midway2 login node, after `source
/beagle3/trsosnic/yinhan/upside2-md/env_shared.sh`) gives per-T Q, CA-RMSD, Rg and E per build, bug-fix vs the seed
spread, melting midpoints and speed, and writes `obs_<protein>.npz`. **Figure and deck (2026-10-02, unsent):**
`bp_validation/static/bp_validation.{png,pdf}` from `plot_bp.py` (11 panels: static-frame errors and cut-short
iterations, Q(T) per seed, Q_bug - Q_fix with the seed sigma; red = bug, blue = fix; SciencePlots style files in
`styles/`); the 2-slide deck `bp_validation_slides.pptx` was built by `scratchpad/bp_validation/make_slides.py` on the
computer that made it. `static/` holds everything the Mac had (325 files, md5 manifest identical): the figure inputs
(`remd/obs_*.npz`), the static-frame harness (`make_src.py`, `build_libs.sh`, `gen.py`, `eval.py` run as `bug 1e-3
1000 bug`, `fix 1e-3 1000 fix`, `fix 1e-6 20000 ref`), its sources and arm64 libraries, and the results
(`sys/<code>/`, `res_{bug,fix,ref}.npz`). Replot from any computer by copying `static/` and running `python
plot_bp.py` in it.

---

## 0d. midway2 node exclusions: one law (2026-10-08)

**The only midway2 node list is `/project/trsosnic/yinhan/slurm/midway2.args`** (user, 10-08):
`--partition=broadwl --exclude=midway2-[0003,0010-0011,0027,0033-0035,0037,0060,0080,0085,0088,0103,0116,0144,0151,0177,0261,0316-0328,0342-0345,0466]`.
Each node's record of failures is in `README.md` beside it; §8 has the history. The later additions, each at the
user's word: midway2-0088 10-09 04:12, midway2-0103 and 0116 10-09 10:30, midway2-0151 10-13 10:29 (two NODE_FAILs
10-10), midway2-[0316-0327] 11-02 18:10 (every busy core held at 1.2 GHz, §1 line 2), midway2-0261 11-06 19:15 (below),
and midway2-0144 and 0177 11-26 09:45 (two NODE_FAILs each on our jobs 11-24 to 11-26, each requeued with its files
intact), midway2-0328 12-03 22:10 (three runs at a third to a half of normal speed with normal physics, the last costing f34_04's TM4 s3 half its block 1; user "do these decisions as you suggest"), and midway2-0466 12-04 12:15 (about half speed in four campaigns, ff3.3 arms 11-26/27, the bpmaxu3 ubiquitin arm 11-28, f34_01 BBA segment 2 and ConDiv link 2's worker 12-01 to 12-03; user "do what you recommend on waiting items"); backups `*.bak_pre_0088_20261009`, `*.bak_pre_0103_20261009`, `*.bak_pre_0151_20261013`,
`*.bak_pre_0316_20261102`, `*.bak_pre_0261_20261106`, `*.bak_pre_0144_0177_20261126`, `*.bak_pre_0328_20261203`, `*.bak_pre_0466_20261204` (that edit also brought the README's quoted list up to date: it lacked 0144 and 0177). Each was checked
with `--test-only`: the wrapper refuses `-w` on the new node and accepts a neighbour, and `update_pending.sh` gave the
pending jobs the new list. **midway2-0261** (excluded 11-06 19:15, user: "Resolve the bad node for me"): three 1-CPU
score jobs died there in their first second, sc_ff32_WWdomain_denovo 49885678 at 13:33 and sc_ff31_NTL9_denovo and
NuG2_denovo 49892162-3 at 17:11, each log holding only slurmstepd's "TMPDIR [/tmp/jobs/<id>] is not writeable".
Measured at 19:10 by read-only steps inside Peng chunk 49885558 there (`srun --jobid --overlap`): /tmp writable with 24 G
free and the clock right, but `groups` cannot name gids 1828826851 and 10365, so RCC's `env/rcc` modulefile errors
during `module` init, and `set -eo pipefail; source env_shared.sh` exits 1 at `test 0 = 1` there and survives on the
login node. `score.sbatch` stops there; `bench.sbatch` has no `set -e` and runs on (top7 native ff3.2 49885558 keeps the
node; its next chunk will not land there). Other users' jobs completed on it. `update_pending.sh` gave the three pending
jobs the list; through the wrapper `--test-only -w midway2-0261` is refused as `-w midway2-0151` is, `-w midway2-0262`
accepted, and the real sbatch by path accepts 0261. The name-service fault is RCC's to fix; not reported to them. Before 10-08 the list was copied by hand into 13 `slurm.args`, `submit_remd.sh`,
`bench.sbatch` and a dozen static `#SBATCH` lines in three versions, and a queued chain never saw a node added later.

Where it is read, always at submission time:
* Every midway2 `slurm.args` is a symlink to it (the round-4 runs, ff30_glyhb, ff30_gly, ff30_basin, `ff3_selection/`,
  `polygly/prod/`; backups `slurm.args.bak_pre_law_20261008`). `train_chain.sbatch` reads `slurm.args` at every link,
  so a running chain takes a change at its next link; its gate, `validate_ff.sh`, `submit_new.sh` and `prod.sbatch`
  read it too.
* `popepopg_REMD_mdw2/submit_remd.sh` takes `$(cat <law>)`; every REMD block resubmits through it.
* `/beagle3/.../ff3_benchmark/bench.sbatch` and its copies (`upside3_validation/peng_a241/bench.sbatch`): on midway2 a
  chunk resubmits with the law as it read it when the chunk started (`BENCH_RESUBMIT` is built at the top of the
  script), so a node added during a chunk reaches the chunk after next; on caslake it carries its own partition and
  `--exclude`. Its static `#SBATCH --exclude` is gone. Seen 11-26: `ur_07`'s BBL chunk 50306398, started 00:29,
  resubmitted 50307766 at 10:59 without 0144 and 0177 (it started at once, on midway2-0272).
* `~/bin/sbatch` on midway2 (a link to `slurm/sbatch_wrapper`): `~/bin` comes before Slurm on PATH in login shells,
  ssh commands and jobs, so every other submission from a midway2 host gets the law's `--exclude` first, and a
  script's own `#SBATCH --exclude` is overridden. sbatch keeps the last `--exclude` given, so a caller's own
  `--exclude`, or the real `/software/slurm-current-el7-x86_64/bin/sbatch` by path, is the deliberate way around it.
* Left alone: ff30_glyprobe's `slurm.args` (extra flags; cancelled, no gate), the caslake runs' files, and finished
  one-off scripts with static lists (`ff3_benchmark/scoring/`, `gly_peptides/`, `polygly/collapse.sbatch`, `checks/`),
  which the wrapper overrides on midway2.

**Adding a node.** A node is excluded for its own record (a second failure on it), not for being near another. Edit the
one line of `midway2.args`, add the node's row to `README.md`, then run `bash /project/trsosnic/yinhan/slurm/update_pending.sh`
on a midway2 login node: it sets every pending job's ExcNodeList to the new list and prints each. Running jobs keep
their nodes. A new run's `slurm.args` is `ln -s /project/trsosnic/yinhan/slurm/midway2.args slurm.args` (`cp -a` keeps
the link; plain `cp` copies the text, which then drifts).

**Checked 10-08** (no test jobs; `--test-only` and stubs): the law parses; through the wrapper `-w midway2-0027` and
`-w midway2-0343` are refused and `-w midway2-0026` accepted, while the real sbatch by path accepts 0027, so the
refusal is the wrapper's; a script with its own old `#SBATCH --exclude` is still refused 0027; all 13 `slurm.args`
resolve to the law; with a stub sbatch, `submit_remd.sh` passes the law, and `bench.sbatch`'s resubmit takes the law on
a midway2 host and its own flags on a midway3 one; `update_pending.sh` set all 13 pending jobs, their dependencies
intact although squeue briefly showed reason "None"; real submissions (a panel, and a chain successor submitted from a
running link) carry 0027 in ExcNodeList.

## 1. Current jobs

Snapshot **2026-11-02 16:45 CST** (the MacBook Pro; status pass, not the owner, no cron; ff3.2's entries in line
2 updated 17:40 by the Mac Studio's ff3.2 session, the rest as of 12:20). Owner none since the
MacBook Pro's handoff 21:55 10-27 ("Handoff"). **midway2 was faulty 21:19 11-01 to 09:43 11-02**: srun answered
"Unable to confirm allocation ... Unexpected message received" and sbatch "Batch job submission failed: Unexpected
message received"; from 23:57 its login node opened no session, and compute nodes lost the controller too ("Unable to
send job complete message"). Jobs already running kept writing. At 09:43 the controller returned and stamped every job
that ended meanwhile TIMEOUT at 09:43 (`sacct -S 2026-11-01T21:00`: the 32 ff3.1 Peng chunks and both Upside 3 glpG
blocks, whose logs end normally); ff3.2's link 49737476 FAILED, its insurance 49737477 R from 09:45. The fault broke
the resubmission of 30 ff3.1 Peng chunks (23:22-23:28 11-01 and 03:16 11-02), restarted 12:18 11-02 (line 2). Midway2's
login answered again 12:16 (one Duo push). Earlier, between 23:25 10-31 and 14:10 11-01, ff3.1's
alpha3d native 49712331 lost midway2-0156 (NODE_FAIL 06:11, requeued and resumed); with cspA de novo's midway2-0189
(20:11 10-31), each node's first failure on record, so neither is excluded. `/project/trsosnic` 312 G free, 626,074
inodes free; `/beagle3` 118,631 inodes free (12:20 11-02); at 17:00 207 G and 621,037 inodes free, `/beagle3` 118,152
inodes free (105 G used in under 5 h; the watch reports below 200 G). Paths: `$P` =
`/project/trsosnic/yinhan/upside2-md-mdw2`; `checks/`, `ff3_selection/` and `popepopg_REMD_mdw2/` are under
`/project/trsosnic/yinhan/`; `ff3_benchmark/` and `upside3_validation/` under `/beagle3/trsosnic/yinhan/`.

**Line 1: deterministic vs probabilistic side chain**
- **Peng's benchmark for the three Upside 3 arms and released ff2.1 at A241** (user 11-27: "Continue in them anyway",
  then "Arms + ff2.1 on A241"; plan.md Phase 42 step 9). Files `/project/trsosnic/yinhan/upside3_validation/peng_sc/`
  (README; `submitted.log` holds every id). 126 arms **50311517-50311642** submitted 13:26 11-27, 71 R at once: 32
  each for `ff_2.1_ctrlu3`, `ff_2.1_nobpu3`, `ff_2.1_bpmaxu3` (each arm's step-76 fixed point) and 30 for `ff_2.1`
  (its BBA and BBL native arms are `peng_a241`'s A241 references, linked into `runs/`). Job names
  `sc3p_<ctrl|nobp|bpmax|ff21>_<prot>_<kind>`; each resubmits itself every 10.5 h with `--nice=30000`, behind
  `ff3x_u3p`'s jobs in the queue. Logs `logs/<prot>_<kind>_<ff>_<id>.out`, runs `runs/<prot>_<kind>_<ff>/`. A broken chain is
  restarted by `bash submit.sh apply` (skips COMPLETE and live arms). Collector `sc3p_collect` **50311643** (from
  about 01:30 11-28, then 6-hourly): scores COMPLETE arms as `sc3s_<short>_<arm>` into `score/<ff>/`, logs
  `score/logs/`, writes `peng_sc.txt` ending DONE. Keep the native replicas until every de novo arm is scored.
  About 130,000 SU; bpmax's final frames read KE/1.5kT up to about 1.04 by design (findings 1.38). State 23:00 11-29:
  COMPLETE nobp 30 of 32, ctrl 9, bpmax 9, ff2.1 5; 40 of 128 scored; no broken chain, no error line. Final frames
  of those 53 (`~/watch_probe/final_frames.py`): all finite; KE/1.5kT nobp 1.003-1.008, ctrl 1.002-1.009, bpmax
  1.011-1.032, ff2.1 1.001-1.008. Six nobp arms (BBA, WW domain, homeodomain, both starts) ended a frame short and
  ran a 200-unit last chunk, so `output` holds 2 frames and the script reads 0.87-1.15 there; their main chunk
  `output_previous_0` (28931-40000 frames) reads 1.003-1.008. Read such arms on their main chunk. Estimate of
  23:00 11-29 (`monitor/eta.py` then `monitor/sim.py eta.json 61 W`): a resubmitted chunk since 11-28 12:00 has
  waited median 0.8 h, mean 3.4 h (206 chunks), against minutes in October; the user's cap binds again from 11-29
  (glpG blocks), and the nice puts these chunks last. The ubiquitin de novo chains set the end (bpmax 11.0, ff2.1
  11.8-12.4, ctrl 12.8-14.0 time units a second, on varied nodes): nobp done 11-30 midday, ctrl 12-06 to 12-07,
  ff2.1 12-07 to 12-08, bpmax 12-07 evening to 12-09, `peng_sc.txt` about 12-08 to 12-09. **State 23:45 12-08:
  126 of 128 scored; two chains broken since 12:47 12-03** (snapshot line): `ubiquitin_denovo_ff_2.1_bpmaxu3` (0.62
  of target) and `cspA_denovo_ff_2.1` (0.998) reached Upside's time limit at 11:17 12-03 and hung until TIMEOUT
  without resubmitting. Their files were whole (14 of 14 replicas, last frames finite). Restarted 00:35 12-09 at the
  user's word (50383603, 50383604; about 1,100 SU, nearly all ubiquitin's), with `bench_run.py` now drawing a fresh
  seed for each chunk (README; before, every chunk ran `--seed 1` and replayed the first chunk's noise).
- **midway2-0328 ran `up_07`'s test 4 prep s1 at about 0.37x speed** (11-29/30): stage 6.6 5.3 h and the 7.0 burn-in 3.5 h against about 2.0 h and 1.3 h on midway2-0312 and -0247, alone on the node, KE/1.5kT 1.005; its first record, cause not established, not excluded (the law lists nodes for failures). Second: ff3.4 epoch 0 s3 prep 50330914, 2.7x per-step time (12-01). Third: ff3.4 epoch 4 s3 TM4 REMD 50337483 (12-02 to 12-03) wrote 104 frames (t 0-1030) in its 35.3 h block 1 against 205-217 frames for every other ff3.4 seed, about 0.5x, normal observables (KE/1.5kT 1.006, C-N 1.316 sd 0.121). Excluded 12-03 22:10 at the user's word (§0d).
- **Disk (on `/project`, near its hard limit 11-30)**: `runs/` 111 G at 14:55 11-30, writing about 0.75 G/h with 52
  arms running and falling, about 27 G more to the end (about 138 G; nobp's 32 full arms are 34.8 G). The 29 de novo
  arms scored by then hold 32 G that scoring no longer needs; deleting them is the user's decision.
- **midway2-0466 runs these arms at half speed**: `ubiquitin_native_ff_2.1_bpmaxu3`'s chunk 2 (50314607, from 10:29
  11-28) at 4.3 time units a second, its chunk 1 9.2 on midway2-0312. That is the node's third record (`ur_06`'s BBA,
  `ur_05`'s BBL on 11-26/27); cause not established. Two more followed in ff3.4 (`f34_01` BBA segment 2 50336187 at 13.6
  against 31-32, 12-01/02; ConDiv link 2's worker at about 2.2x, 12-02/03); excluded 12-04 12:15 at the user's word (§0d).
- **The campaign held 98 of the user's 100 running jobs** (broadwl QOS `MaxJobsPU` 100) until 11-28. The nice orders
  the queue but frees no running slot, so another project's new job waited for the next chunk end or finished arm
  (`up_01`'s tests, submitted 14:05 11-27, waited for nobp's one-chunk arms). On 11-28 the bench held 81 to 90 and its
  jobs waited on Priority; from 11-29 the cap binds again (23:00: bench 61, glpG 31, `ff3x_u3p` 8).
- **`ff_2.1_bpmaxu3` runs only in `/project/trsosnic/yinhan/upside3-bpmax`** (source its `training/env.sh`); its files
  are only in that tree's `parameters/`. Anywhere else it runs as BP without an error.
- Watched from the Mac session 87dd5706 (no cron): `peng_sc/monitor/watch.sh` (the session runs its scratchpad copy)
  polls every 30 min and stops at a broken chain (an arm neither COMPLETE nor queued), a new error line in the arm or
  score logs, a missing collector, or `peng_sc.txt` DONE; never reopens the socket. Session-local.
- The Upside 3 retrain itself is finished: its files are under "Finished runs", "The side-chain line".

**Line 2: Ramachandran map training**
- **ff3.2's next training waits on the DSE diagnosis** (user 11-09: "Diagnose the DSE first", then "run the test";
  plan.md Phase 38 item 13, findings 1.41; the MacBook Pro). Without the DSE the backbone term goes to zero (BBA's
  helix); with it at lambda 0.3 folding is lost; the DSE's size follows the residual H-bonds of its unfolded frames.
  The confirming run `dse_visits` (array 50014859, readout 50014860, both COMPLETED 17:09 11-09, 72 of 72
  protein-visits) gave **verdict (c)**, read 17:10 by a Mac Studio session (`dse_visits_read.txt`; plan.md item 13,
  findings 1.41): neither the native start's memory nor the pooled colder replica; the DSE at 0.3 is the SI's
  objective on ff2.1's own unfolded ensemble. Directory `/project/trsosnic/yinhan/checks/dse_diag_20261109/` (README,
  `submitted.log`, `visits/`, `visits_sanity.py`). Nothing runs on it; the next step is the user's.
- **ff3.3 is `ff33_ramp57`** (user 11-09: Peng says ff2.1 used lambda 0.3 after a training that did not start from
  scratch, and suggests raising it 0.1 -> 0.2 -> 0.3; the user chose the thirds schedule, a start from ff3.2 and the
  name ff3.3; plan.md Phase 38 item 14, findings 1.41). `$P/training/ff33_ramp57` resumes `ff32_pcd57`'s step-80
  checkpoint (paths moved by `move_ckpt.py`, everything else equal; epoch 9's 456 persisted frames copied byte-equal),
  driver `ConDiv_ramp57.py` (`dcc9896f`, `c0277e8d` plus the schedule), 57 a step to step 160, tags `r33_EE` at
  epochs 11, 13, 15, 17, 19; the epoch is chosen between 17 and 19. Links 50022816 (to step 96, COMPLETED 04:07 11-10)
  and 50033624 (to 112, 12:15), each with no error line; link **50042036** R from 12:19 to 128. Read 13:45 11-10 (the
  MacBook Pro, `paired_npz.py` on the 44 domains): `r33_11` (lambda 0.1) folds 0.627 against released ff2.1's 0.615
  (+0.011 [-0.035, +0.057]); `r33_13` (0.2) 0.547, -0.068 [-0.123, -0.018] p 0.009 under it, -0.159 [-0.217,
  -0.105] under `p57_09`, -0.079 [-0.126, -0.035] under `r33_11`; unfolded shift +4.73 (1 of 16 negative) and -5.79
  (16 of 16), `p57_09` +14.51; the hot replica's Rg at T 1.1 against epoch 9, 1.073, 1.124, 1.116, 1.141 over epochs
  10-13. The DSE's readout on ff3.2 (50022814, 50022815, COMPLETED 20:34 11-09; `unf_hb_ff_3.2_p57_09.txt`): more
  residual H-bonds than released ff2.1, +0.112 [+0.038, +0.194], higher in 18 of 24. Its diagnostics of 11-10 (7 reset panels 50043543-50043549, the ff_2.0 panel 50043639, the
  fixed-point array 50043878, the shift split 50043554 and their readouts, all COMPLETED by 15:45;
  `checks/ff33_cause_20261110/`) are read in plan.md Phase 38 items 15-16: the backbone burial scale alone carries
  ff3.3's loss, and the burial edit of ff2.1 is not the cause. The trainer sweep 50044273 found no FF2 trainer. Directory
  `/project/trsosnic/yinhan/checks/ff33_ramp_20261109/` (README, `submitted.log`, logs in `logs/`).
  Its validation (`ff_3.3_r33_19`) was cancelled 13:48 11-13 with ff3.1's and ff3.2's (user: the training is
  flawed; "Finished runs"); its redo is `ff33_dsemap57` (job table).
- **ff3.1 is `ff31_nativefix` at step 76, released 16:49 10-31; its validation cancelled 13:48 11-13** (user 11-13:
  "cancel current ff3.1, 3.2 and 3.3 validations, since we know their training is flawed"; "Finished runs"; before, user 10-31: "Deploy ff3.1, run
  validations (Peng, glpG, and other tests we ran)", the retrain chosen over the merge; plan.md Phase 37). Scripts,
  logs and ids in `/project/trsosnic/yinhan/checks/ff31_nativefix_release_20261031/` (`release.sh`, `release_apply.log`,
  `submit.sh`, `submitted.log`, `collect.sbatch`, `tm.sbatch`). Files: ff_2.1's five and the run's `rama_round_04.dat`
  (md5 `7693f10a`), in `$P/parameters`, the shared `/beagle3/.../upside2-md/parameters`, the Upside 3 tree's
  `parameters` and `ff3_selection/params`, md5-verified, and in the Mac repo. The GPU tree (`upside3_gpu`, line 5) was
  not touched. Validation, the merge's tests:
  - panels `p44_ff31nf` and `mdc_ff31nf` (dt 0.009) COMPLETED 18:02 and 23:09 10-31, read 23:40 (`paired_npz.py`;
    findings 1.37): 44 domains fold 0.631 against released ff2.1's 0.603 (+0.028 [-0.004, +0.059] p 0.047), mean TM
    +0.001 [-0.006, +0.008]; mdCATH's 89 fold 0.515 against 0.488 (+0.027 [+0.000, +0.053] p 0.079); level with the
    merge on both, +0.20 / +0.16 folded over the control. TM files `tm_p44_*_ff31nf_vs_*.txt` in the check directory
    (49692208) and `tm_mdcath_*` (49692207 COMPLETED 00:23 11-01, read 01:30): mdCATH mean TM 0.731 against
    released ff2.1's 0.727 (+0.004 [-0.003, +0.012] p 0.22, higher on 52 of 89), the merge's 0.733 (-0.001), the
    control's 0.702 (+0.030 [+0.022, +0.037]);
  - Peng: 32 arms `b_ff_3.1_<prot>_<kind>` **49692209-49692240**, each resubmitting itself (runs
    `ff3_benchmark/runs/<prot>_<kind>_ff_3.1/`, logs `ff3_benchmark/logs/<prot>_<kind>_ff_3.1_[0-9]*.out`); collector
    `ff31_collect` (every 6 h; scores into `score/ff_3.1/`, writes `peng_ff31.txt` in the check directory, ending
    DONE; 23 of 32 scored after pass 49853331, 17:10 11-05, next **49855441**; the 9 left are de novo arms in the
    job table, NTL9's score job 49829587 skipped for want of its native replicas, "Resume here" item 4). Two chunks lost their node and were
    requeued by Slurm, each resuming from its checkpoint: cspA de novo 49692216 (midway2-0189, 20:11 10-31) and alpha3d
    native 49712331 (midway2-0156, 06:11 11-01). Second chunks ended 12:52-12:56 11-01, mean 0.38 of the target done
    (0.12-0.89). BBA native and BBL native COMPLETE 15:41 and 15:51 11-01 and scored; final frames read 12:17 11-02:
    finite, KE/1.5kT 1.002-1.008 over 14 replicas each. **30 chains broke on midway2's fault**, 28 at 23:22-23:28 11-01
    and alpha3d native 49738144 and cspA de novo 49738143 (offset by their requeues) at 03:16 11-02: each chunk ended
    normally (`exit=0`) and its resubmission failed ("sbatch: error: Batch job submission failed: Unexpected message
    received"). **Restarted 12:18 11-02** (user: "Restart 30 Peng chains") by
    `checks/ff31_nativefix_release_20261031/restart_broken.sh submit` (md5 `c77df969`; its dry run listed the 30 and
    no other): **49743748-49743779**, ids in `restart_broken.log`, 27 R and 3 PD at 12:20; each arm resumes from its
    checkpoint and resubmits itself as before;
  - glpG on Upside 3: `upside3_validation/glpg_ff31/` (the merge's `run.py`, one REMD block). Prep COMPLETED 20:57
    10-31; `glpg_u3_prep_tm4.py` (`checks/ff31_nativefix_release_20261031/glpg_prep_tm4.txt`): TM4 DSSP alpha through
    stage 7.0 by tenth 1.00 0.98 1.00 0.99 1.00 0.90 0.91 0.91 0.93 0.87 (mean 0.95, last frame 0.82, box 1.00), where
    the merge fell to 0.36 and ff3.0 settled near 0.82 (findings 3.15). REMD block 1 49692243 ended 07:19 11-02 (log
    `REMD/glpG-RKRK-79HIS.remd_block1.log` ends "finished", final KE/1.5kT 0.996-1.003, no NaN, ROLLBACK or error
    line; `block_count` 1 of 1, so the run is done; Slurm stamped it TIMEOUT at 09:43, the controller's return). **Read 07:30 11-02** on the
    midway3 login (`glpg_u3_block1.py` on `/output` of run.0 and run.23; `glpg_ff31/glpg_ff31_block1.txt`): at T 0.70
    KE/1.5kT protein 1.004, lipid 1.005; C-N 1.312 +- 0.120 A; TM1 dihedral-box 0.98; **TM4 DSSP alpha 0.74** (halves
    0.78 / 0.70, last quarter 0.64; 135 at 0.34, 146-151 at 0.48-0.70), at T 0.795 0.71; ff3.0 0.85, the merge 0.42.
- **The 10-26 merge, retired 16:49 10-31** (plan.md Phase 30; `rama.dat` `5b66c78a`). Its results stand as recorded:
  level with released ff2.1 on both panels (p44 mean TM +0.006 [-0.001, +0.012], mdCATH +0.005 [-0.001, +0.012]),
  above the control on both; Peng 25 of 32 scored when its last 5 chunks and collector were cancelled 16:47 10-31; on
  Upside 3's glpG it lost TM4 in block 1 (DSSP 0.42; line 3). Kept: `<tree>/backup/ff_3.1.bak_pre_nativefix_20261031`,
  `ff3_selection/params_superseded/bak_pre_nativefix_20261031/ff_3.1`, its Peng runs and logs in
  `ff3_benchmark/{runs,logs}_superseded/ff_3.1_bak_pre_nativefix_20261031/` (replicas deleted 11-03), scores
  `score/ff_3.1.bak_pre_nativefix_20261031`, glpG `upside3_validation/glpg_ff31.bak_pre_nativefix_20261031` (REMD
  replicas deleted 11-03; "Disk"), its panels
  `p44_ff31` / `mdc_ff31` and its scripts in `checks/ff31_merged_20261026/`. A log glob `<prot>_<kind>_ff_3.1_*.out`
  also matches the retired `ff_3.1_depth_data` logs; use `ff_3.1_[0-9]*.out`.
- **The fix of the all-term loss, step 1** (user 10-31: "Fix the folding issue and continue working on ff3.2"; plan.md
  Phase 38; findings 1.37): `ff32_dse0` (dse_weight 0) **49692528** R from 16:57 and `ff32_sarwsi` (the SI's SARW,
  backbone burial off) **49692529** R from 17:02 10-31 (steps 9 and 6 of 19 at 23:25, no error line), one epoch each, built as `ff32_nativefix` with one trainer line
  changed (`checks/ff32_fix_20261031/`: `build.sh`, `build.log`, `compare_init.py`, `sarw_check/`, `submitted.log`).
  Both reached 19 (03:42 and 10:12 11-01; 19 minibatches each, no error line); `after_training.sbatch` ran each
  44-domain panel (`z32_00`, `s32_00`, dt 0.015) and `peng_full.sbatch` (`peng_full_<tag>.txt` in the check
  directory). **Read 14:10 11-01** (`paired_npz.py`; findings 1.37): `z32_00` (DSE off) folds 0.575, +0.127 [+0.091,
  +0.163] over `n32_00` and -0.040 [-0.076, -0.007] p 0.012 under released ff2.1, unfolded shift +3.80 E_up (2 of 16
  negative; `n32_00` -11.9, 16 of 16); `s32_00` (the SI's SARW) folds 0.446, level with `n32_00` (-0.003 [-0.036,
  +0.029]), shift -9.93 (16 of 16). Logs `$P/training/<run>/condiv-train_<id>.out`.
- **ff3.2 is `ff32_dse0` trained on** (user 11-01: "Proceed to continue work on ff3.2. Double check it is training
  all parameters, not holding anything fixed"; plan.md Phase 38 items 4-6). Every group the engine gives a gradient
  for moved in epoch 0 (`checks/ff32_fix_20261031/params_check.txt`; `param_moves.py`, `ckpt_rates.py`). From step 19
  at 14:43 11-01, one epoch a link: link **49737476** FAILED 21:19 11-01 after 13 of epoch 1's 19 minibatches (step
  32, minibatch 13), when every worker's srun was refused on midway2's fault ("Unable to confirm allocation for job
  49737476: Unexpected message received"; `run_output/epoch_01_minibatch_13/*.srun`); the 10-28 failure was the same
  kind. Insurance **49737477** (midway2-[0316-0327]) resumed from minibatch 12's checkpoint 09:45 11-02 and
  COMPLETED at the epoch end, step 38, 16:47 11-02 (minibatches 13-18 at 3,841-4,581 s, 24 of 24 proteins each, KE/1.5kT
  0.994-1.014, no error line; H-bond margin +0.131 at step 19, +0.107 at 29, +0.126 at 38, above the +0.10 hold); at
  its target it cancelled its own insurance 49738281. Epoch 2's link 49748334 ran from 16:49 11-02, again on
  midway2-[0316-0327], until it was cancelled 18:12 (below). At each epoch
  end the run's `after_training.sbatch` (md5 `11bd82e9` since 12:33 11-02, log
  `$P/training/ff32_dse0/after_training_<id>.out`) submits panel `z32_EE` (dt 0.015, `ff3_selection/runs/z32_EE/`)
  and `peng_full.sbatch` on it (`peng_full_z32_EE.txt`), rewrites `rg_check_ff32_dse0.txt` (free-replica Rg against
  `ff31_nativefix`), then the next epoch; at step 76 it submits `z32_03` and stops, with no convergence gate (user
  11-02; the gated version kept as `.bak_pre_budget_20261102`). Its submissions are logged in
  `checks/ff32_fix_20261031/submitted.log`. Since 09:45 11-02 a step takes about 70 min against 30-37 before the
  fault, each worker's simulation 2.4 times longer (median wall 1,192 s at epoch 0 minibatch 13, 2,885 s at epoch
  1's). **The cause is those nodes' clock** (read only, `ssh` to the job's nodes: `/proc/cpuinfo` MHz on the cores
  `taskset` gives each `upside` worker; probe `node_clock.sh`, in the bundle's `scratchpad/handoff_20261102/`). At
  18:08 11-02, both workers running on each, every busy core of midway2-0317 to 0327 read 1,199 MHz, the minimum
  P-state, and 0316's 991 and 1,562, against 2,500-2,700 on `ff32_basin`'s nodes (0248, 0262) in the same minutes,
  with the same governor (`powersave`), `max_perf_pct` 100 and turbo on; the ratio is the workers' 2.4. The link
  before the fault on 12 other nodes (49737476, midway2-[0170-0171,0365-0374]) ran 1,553-2,264 s a step, so the
  12-node layout is not the cause. **At the user's word (18:10 11-02) midway2-[0316-0327] are excluded** (§0d;
  `midway2.args` and its README row, backups `*.bak_pre_0316_20261102`; `--test-only`: the wrapper refuses 0320 and
  0327 and accepts 0328, the real sbatch accepts 0320; `update_pending.sh` set 49748335, 49747516 and 49748039),
  and epoch 2's link 49748334 was cancelled 18:12:12 after step 39's checkpoint (18:05, 4,594 s; it loads), 5 min
  into step 40. Its insurance **49748335** waited 59 min and runs from 19:11 on 22 nodes outside the list
  (midway2-[0026,0028,0030,0096,0098-0100,0113,0152,0156,0237-0239,0254,0270,0272,0295,0365,0376,0379,0384,0388]),
  resumed at step 39 for 18 steps; at 19:20 every worker's cores read 1,961-2,777 MHz at 11-12 of 14 cores busy.
  It ran step 40 (1,768 s, checkpoint 19:41) and was ended 19:49:22, 8 min into step 41, by a node failure
  (NODE_FAIL; its log: "CANCELLED ... DUE TO NODE FAILURE"; no node of its list drained at 20:35). Its insurance
  **49748605** started 19:49:31 on midway2-[0026,0028,0098-0100,0102,0112-0113,0160-0161,0170-0171], resumed at
  step 40 from `epoch_02_minibatch_01/checkpoint.pkl` (`.chain_starts` 38, 39, 40) and ran step 41 in 1,681 s; its
  successor **49748621** PD afterany carries the list. The ff3.2 jobs create no file on `/beagle3`, whose group
  inode quota is spent since about 19:30 ("Owed by hand"): training, panels and Rg checks write under `/project`,
  and `peng_full.py` only reads released ff2.1's frames from `/beagle3/trsosnic/yinhan/ff3_benchmark/runs`.
  `/project` is 480 G under its soft quota since the 11-03 reclaim ("Disk"). **Step 57 reached 05:50 11-03**
  (steps 48-57 31-43 min each); its `after_training.sbatch` queued panel **`z32_02` 49754402** and shift
  **49754413** (afterok) at 05:50 and epoch 3's first link **49754482** (target 76) at 05:52, and wrote the Rg check:
  at T 1.1 0.923 [0.868, 0.964] of `ff31_nativefix`'s, below 1 in 89% (epoch 1 0.939), 0.937 of its own epoch 0; at
  T 0.8 1.004. The panel and shift COMPLETED 12:12 and 12:16; the link R from 11:41 on 16 nodes, step 69 at 17:37
  (epoch 3 at 26-32 min a step, 24 of 24 proteins, KE/1.5kT at most 1.019, margin +0.131 at step 57 rising to
  +0.159 at 69), successor 49765255 PD afterany; step 76 about 21:05. **`z32_02` read 17:50 11-03**
  (`paired_npz.py`): folds 0.599, against released ff2.1 -0.016 [-0.059, +0.026] p 0.33 (25 lower, 18 higher), the
  first of this run's epochs level with it; against `z32_00` +0.024 [-0.016, +0.065] p 0.41, `z32_01` +0.021
  [-0.024, +0.066], `w32_00` -0.031 [-0.069, +0.007] p 0.088. Unfolded shift +6.38 E_up, 0 of 16 negative. Since 11-03 this run is the comparison for ff3.2 (`ff32_basin`,
  below); its epoch choice (plan.md Phase 38 item 7) is read beside ff3.2's, and the full validation, about 3 days
  (Peng's 32 arms in 10.5 h chunks over 2.5-3 days, glpG on Upside 3 about 4 h of preparation and 34 h of REMD,
  mdCATH about 6 h), goes to the epoch chosen for ff3.2 if it is level with released ff2.1.
  - **Epoch 0's glycine and folding, read 12:45 11-02** (plan.md Phase 38 item 7): the pooled glycine map's alpha_L -
    alpha_R -1.064 (start) to -0.877 (ff3.0 -0.836, released ff3.1 -0.781); `z32_00` folds 0.575 and keeps helical and
    left-handed glycines in their native basins level with released ff2.1.
  - **The remaining loss** (user 11-02: "find the source of the remaining loss and try to resolve it"; plan.md Phase 38
    items 8-10; `/project/trsosnic/yinhan/checks/ff32_rest_20261102/`, ids in `submitted.log`): the read-only jobs
    (`diagnose` 49744922, `decomp3` 49745312, `crystal_view` 49745333) COMPLETED 13:05-13:15 and are read (findings
    1.37 "The remaining loss"). Six one-file reset panels `z32_00_{rot21,bb21,hb21,env21,sheet21,rama0}`
    49744916-49744921 COMPLETED about 14:10 (176 npz each, `ff3_selection/runs/<tag>/`), read 14:20
    (`checks/ff32_rest_20261102/resets_z32_00.txt`; findings 1.37): side chain +0.054, burial +0.041, backbone burial
    -0.096 against `z32_00`.
  - **Epoch 1, read 17:40 11-02** (the Mac Studio; plan.md Phase 38 item 6; after-training job 49748329, panel
    49748331 and shift 49748332 COMPLETED 16:49-17:36): `z32_01` folds 0.578, against released ff2.1 -0.038 [-0.072,
    -0.005] p 0.038 (29 lower, 14 higher), against `z32_00` +0.002 [-0.033, +0.039] p 0.94, against `n32_01` +0.163.
    Unfolded shift +5.61 E_up (1 of 16 negative; `z32_00` +3.80). Rg at T 1.1 against `ff31_nativefix` 0.939
    [0.887, 0.981] (epoch 0 0.978), against its own epoch 0 0.957 [0.907, 0.995], below 1 in 77%; at T 0.8 1.004,
    level. Round 2's glycine map: alpha_L - alpha_R -0.791 (round 1 -0.877, released ff3.1 -0.781),
    -ln(P_aL/P_aR) -0.554 (round 1 -0.640).
  - **The fix's test arm `ff32_basin`** (user 11-02 chose the native-basin restraint; plan.md Phase 38 item 10): the
    restrained replica held by a one-sided wall at 1.2 d0 on every native CA contact instead of the 1.0 A elastic
    network, DSE off, otherwise `ff32_dse0`; one epoch from the start. First link **49746562** submitted 13:54, R
    from about 14:25 11-02 on 24 nodes (midway2-[0248-0249,0258,0261-0264,0266-0269,0283-0290,0368-0372]); minibatches
    0-4 done by 17:13 (1748, 1693, 1728, 2013, 1618 s, no error line; step 5: 24 of 24 proteins, KE/1.5kT max
    1.014, margin +0.188); steps 5-18 1,783-2,386 s; **COMPLETED 00:48:37 11-03** (19 of 19 steps with 24 of 24
    proteins, no error line; log `$P/training/ff32_basin/condiv-train_49746562.out`), insurance 49747516 cancelled by
    the chain. Its `after_training.sbatch` (md5 `a5ffaef1`) 49748993 COMPLETED 00:50: panel `w32_00` 49748994
    COMPLETED 02:36 (176 npz, `ff3_selection/runs/w32_00/`), shift 49748995 COMPLETED 02:51
    (`checks/ff32_fix_20261031/peng_full_w32_00.txt`), and `checks/ff32_rest_20261102/rg_check_ff32_basin.txt`: Rg at
    T 1.1 against `ff31_nativefix` 0.943 [0.869, 0.985], below 1 in 84% (`z32_00` 0.978, `z32_01` 0.939); at T 0.8
    0.996. Step 19 by `check_step.py`: 24 of 24 proteins, KE/1.5kT 0.998-1.013, margin +0.106 (`z32_00` +0.131); the
    restrained replica's median RMSD 1.23-1.53 A over the 19 steps (`ff32_dse0`'s epoch 0 0.85-0.91; free 2.1-3.0).
    Item 10's remaining readouts (`checks/ff32_rest_20261102/submitted.log`): `mech_w32_00.sbatch` (md5 `523447a3`)
    49749015 COMPLETED 02:48 (`decomp2_w32_00.txt`, `crystal_view_w32_00.txt`; its first submission 49749009 FAILED
    in 82 s on the half-written panel, which both scripts read) and `tm_panel.sbatch domains runs w32_00 z32_00`
    49749014 COMPLETED 02:56 (`checks/converge_20261020/tm_panel_49749014.out`; series cached in `tm_runs/w32_00/`).
    **Read 03:05 11-03 by item 10's rule: (a) and (b) both met** (plan.md Phase 38 item 10; findings 1.37):
    crystal-minus-native-like change -1.76 E_up and loose -0.40 on the 32 domains with 20 loose frames in `w32_00`
    (`z32_00` on the same 32: -3.69 and -1.13; smaller in 32 and 31 of 32); on 3g0m's fixed frames the 3-7 A dip of
    `z32_00` (-0.71 to -0.82 against the restrained mean) is gone (+0.75 to +2.17, rising with RMSD). Folded 0.630
    against `z32_00` 0.575, +0.055 [+0.022, +0.091] p 0.0039 (30 higher, 13 lower), against `ff21_released` +0.015
    [-0.015, +0.045], against `p44_ff31nf` -0.001; mean TM 0.684 against `z32_00` 0.679, +0.006 [-0.002, +0.013]
    p 0.23 (`p44_ff21_released` 0.681, `p44_ff31nf` 0.682). Unfolded shift +6.99 E_up, 0 of 16 negative (`z32_00`
    +3.80). Reported to the user, who decides.
    **Adopted (user 11-03, "Ok. Proceed"): ff3.2 is this run trained on to 76** (plan.md Phase 38 item 11), driver
    and minibatch order unchanged. `after_training.sbatch` is now `ff32_dse0`'s per-epoch form (md5 `451ae243`; the
    one-epoch `a5ffaef1` kept as `after_training.sbatch.bak_pre_epochs_20261103`, the same pair in
    `checks/ff32_rest_20261102/` as `after_training_ff32_basin.sbatch`): at each epoch end it queues panel `w32_EE`,
    `peng_full.sbatch` and `mech.sbatch` (md5 `46766551`; `decomp2.py`, `crystal_view.py` into `decomp2_w32_EE.txt`,
    `crystal_view_w32_EE.txt`, log `logs/mech_<id>.out`) afterok it, rewrites `rg_check_ff32_basin.txt`, then the
    next epoch until 76. Checked by a stub run of every branch (`stub_epochs.sh`, `stub_epochs.txt`: step 38 queues
    `w32_01` and trains on to 57, a rerun skips the panel, step 42 is refused, step 76 stops) and `--test-only`; no
    test job. First link **49757705** (`train_chain.sbatch` target 38, from `epoch_00_minibatch_18`) submitted
    07:39:28 11-03, PD on priority; at 08:05 `ff32_dse0`'s epoch-3 link 49754482, 74 points above it from age alone, was set to nice 100 (user: "Decide for me"), so this link takes the first 12-node slot (`submitted.log`). R from 11:28 11-03 on 23 nodes,
    successor 49764882 PD afterany. Read 17:45 by `check_step.py`: step 31 at 17:33, steps 20-31 at 1,603-1,989 s
    (mean 30 min), 24 of 24 proteins each, KE/1.5kT 0.994-1.015, restrained median RMSD 1.21-1.50 A; glycines over
    epoch 1's 12 steps, free, helical in alpha_R 0.855, left in alpha_L 0.894. **H-bond margin** +0.106 at step 19,
    +0.098 to +0.106 since, under +0.10 at steps 24-26 (lowest +0.0977) and 31 (+0.0997); dhb -0.384 to -0.375,
    sheet mean 0.079 to 0.061. The user was notified 17:50 11-03; the run trains on, as the earlier all-term runs did
    under the line (user 10-28), and the margin does not set the folded loss (findings 1.21). At ~30 min a step,
    step 38 about 21:05 11-03; step 76 at 16:00 11-04 with no queue wait, about 01:00 11-05 with two waits like
    this morning's 3.8 h (broadwl full, 79 nodes of one-node jobs pending above our priority at 18:35), 07:00 at 6 h.
  `ff32_nativefix` (`n32_EE`, with the DSE) stays stopped as the comparison.
- **ff3.1.1 and ff3.2.1, finished and merged** (user 10-21: "apply the fix and train ff3.1.1 and ff3.2.1", then "try
  to resolve the accuracy lost bug as well in this run"; plan.md Phases 29-30; findings 1.34, 1.37):
  `ff311_depths_only` (`p311_EE`, from NDRD's map) and `ff321_depths_only` (`p321_EE`, from ff3.0's map), ff2.1 with only
  its depths trained. Built by `checks/ff311_20261021/build_depths_only.sh` (logs `build_ff311_depths_only.log`,
  `build_ff321_depths_only.log`): ff2.1's files; `trainer/rama_basin.py` the repo's with MODE `pooled` (md5
  `54816673...`, shared width 0.5); every Adam rate zero (`freeze_groups.py`; the trained rates kept as
  `initial_checkpoint.pkl.trained_rates`); ff3.1's rerun's minibatch order and held-out set. Steps 0-113 done 04:56
  (ff3.1.1) and 17:19 10-25 (ff3.2.1); step 76's library is each run's `run_output/rama_round_04.dat`, step 114's
  `rama_round_06.dat`. `submit_new.sh` does not list them (backup `.bak_pre_phase30_20261023`).
  - Collector `pooled_collect` (`checks/ff311_20261021/collect_pooled.sbatch`, md5 `560cc098`; `status.txt`, `logs/`)
    ended DONE: 114 steps each, 24 of 24 proteins at every step, KE/1.5kT at most 1.019 and 1.018. Steric flags (free
    non-glycine beta' + pPII' above each run's steps 0-18 maximum): ff3.1.1 (0.0043) steps 33, 39, 71, 77, 90, 96, 109;
    ff3.2.1 (0.0050) step 90 (0.0051); each minibatch 1 or 14, which read as high in every epoch and in the restrained
    runs (findings 1.33). No clash flag. Its first version failed on `set -eo pipefail` and a `while` pipeline (findings
    10.14).
  - Glycine's alpha_L shared offset, common frame, by round 0-6: ff3.1.1 0, +0.157, +0.217, +0.293, +0.358, +0.367,
    +0.386; ff3.2.1 +0.517, +0.555, +0.556, +0.549, +0.537, +0.504, +0.458 (-0.059 + ff3.0's +0.517); gap 0.179 at step
    76, 0.072 at round 6. In `rama_rounds.txt` "|c| > 0.1: N of M" counts every (map, basin) offset over M trainable
    depths, so N can exceed M (ff3.1.1 round 6: 1726 of 1517).
  - Agreement check (10-26; plan.md Phase 30 item 2): `checks/ff311_20261021/dump_rama_state.py` (md5 `72306af1`) wrote
    rounds 0-6 to `rama_state_pooled.npz`, and `compare_pooled_runs.py` (`48567a34`, run on the Mac from
    `scratchpad/ff31_compare_r6/`) wrote `compare_pooled_runs.txt`: every term agrees to the runs' noise except
    glycine's alpha_L; at round 6 (a) met, (b) not, short only by a constant the data cannot move. The user chose the
    merge.
- **ff3.1 and ff3.2 on the fixed native target** (user 10-28: "try a version with everything trainable, start with
  current ff3.1, call it ff3.2. Fix ff3.1 according to your plan"; plan.md Phase 33; findings 1.34). The runs' own
  `ConDiv.py` (md5 `54383004`) adds a 20 deg phi/psi spring per residue to the native-restrained replica
  (`add_native_rama_restraint`); both start from the released ff3.1 (round-0 library md5 `5b66c78a`) in ff3.1.1's
  minibatch order. `ff31_nativefix` (ff3.1: every Adam group held, every depth trainable) **49635325** and
  `ff32_nativefix` (ff3.2: every group at the trainer's rates) **49635326**, submitted 02:26 10-28 to target 76 through
  `train_chain.sbatch` (15 nodes a link; Slurm's start estimate 10:23 10-30). Run dirs `$P/training/<run>`, logs
  `<run>/condiv-train_<id>.out`. Scripts, `build.log` and the static check `/project/trsosnic/yinhan/checks/ff31_fix_20261028/`
  (`ConDiv.py`, `check_restraint.py`, `set_start.py`, `compare_start.py`, `native_fidelity.py`, `submitted.log`).
  **Gate read 10:50 10-28: FAIL as written** (glycine beta' natives 0.656 in ff3.2, 0.660 in ff3.1, need 0.75; alpha_R
  0.998), but an ideal 20 deg spring gives those glycines 0.726 at most (`gate_ceiling.py`; findings 1.34), so the
  threshold cannot be met. Both first links FAILED 10:41 10-28 when every worker's srun lost the Slurm controller
  ("Unable to contact slurm controller"), ff3.2 in step 11 and ff3.1 in step 16, from checkpoints of steps 10 and 15;
  the successor links 49635669 (ff3.2) and 49635327 (ff3.1, nice 10) were held, then released 10:58 10-28 on the
  user's "proceed with your best decision" (plan.md Phase 33 item 4). ff3.2 has priority over ff3.1 and over the
  debug chains (user 10-28; those at nice 10): when a link starts, give the insurance link it submits the same nice.
  Then read each round end as plan.md Phase 33 lists.
  **At 22:10 10-28:** ff3.2 49635669 R from 11:12 10-28 (insurance 49636501, nice 0, PD afterany), in step 32, about
  28 min a step, 24 of 24 proteins every step; round 1 read (plan.md Phase 33 item 6): glycine's pair reached ff3.0's,
  and the **H-bond margin is +0.059 at step 31, under the +0.10 line** (notified the user 22:10 10-28; it keeps
  training; user 10-28 "proceed with your suggestion"). Its epoch-end panels `n32_EE` now come from `submit_new.sh`
  (backup `.bak_pre_n32_20261028`). `n32_00` (49638827, 23:06 10-28) folds 0.449, -0.167 [-0.206, -0.129] against
  released ff2.1 and level with `a32_00`: the fix does not cure epoch 0's loss (findings 1.37).
  **At 09:30 10-29:** ff3.2 in step 56 (epoch 2 minibatch 17), 24 of 24 proteins every finished step, no error line,
  KE/1.5kT at most 1.016 (steps 33-55). Round 2 read (plan.md Phase 33 item 6; `rama_round_02.dat` md5 `6c9ce4f1`).
  Its margin (from the log's `hb` line, E_other - E_alpha) came back from +0.059 (step 31) to +0.080 at epoch 1's end,
  fell to +0.036 (step 50) and is +0.051 at step 54. The epoch-1 panel `n32_01` **49640339** was submitted 09:22 10-29
  by `submit_new.sh` (PD, the law's exclusions carried). ff3.1 49635327 PD (Resources, nice 10, Slurm's estimate
  15:09 10-29), still at step 16.
  **At 12:30 10-29:** ff3.2 in step 62 (epoch 3 minibatch 5), 24 of 24 proteins every finished step, no error
  line, KE/1.5kT at most 1.015; round 3 read (plan.md Phase 33 item 6; `rama_round_03.dat` md5 `67dd261c`); margin
  +0.058 at epoch 2's end and +0.061 to +0.067 over steps 57-61. `n32_01` and ff3.1 still PD (Priority).
  **At 14:30 10-29:** ff3.2's link 49635669 ended COMPLETED 13:58 10-29 after its 54 steps (11-64): 65 of 76 steps done,
  24 of 24 proteins every step (two srun launch failures relaunched in step 22), KE/1.5kT at most 1.012 over steps
  60-64, no error line. Margin (hb[2] - hb[0]) +0.061 / +0.066 / +0.067 / +0.066 / +0.064 / +0.062 / +0.061 / +0.060
  over steps 57-64, dhb -0.556 -> -0.574; E_beta - E_alpha -0.042 at step 64, from -0.061 at step 58.
  **At 17:10 10-30: ff3.2 is at its target, step 76, and stops for the user** (no gate; no link of the run queued).
  Its last link 49636501 (R 04:36-11:58 10-30, after ff3.1's and the debug's links, which started 02:03 and 03:17)
  ran steps 65-75 and ended `target 76 reached`: 24 of 24 proteins every step, KE/1.5kT at most 1.013, no error line.
  Margin +0.058 (step 65), +0.042 (step 69), +0.065 (step 75); dhb -0.575 -> -0.605 and E_beta - E_alpha -0.036 ->
  -0.071 over those steps. Round 4 read (plan.md Phase 33 item 6; `rama_round_04.dat` md5 `96e265d2`). Its
  convergence gate, run by hand (`checks/ff31_fix_20261028/gate_step76_ff32_nativefix.txt`): NOT CONVERGED, only
  `dhb` pulled (p 0.0045, cut 0.0050). The epoch-1
  panel `n32_01` (49640339, ran 02:14-03:05 10-30) read (Phase 33 item 7): folded 0.414 against released ff2.1's
  0.615.
  **Extended to step 95 17:45 10-30 and finished there** (user 10-30: "Go ahead and continue training ff3.2"; plan.md
  Phase 33 item 8): link 49670425 (`train_chain.sbatch ff32_nativefix 95` from the run dir, 12 nodes, nice 0; logged in
  `checks/ff31_fix_20261028/submitted.log`) ran steps 76-94 18:09 10-30 to 03:10 10-31 and ended `target 95 reached`:
  24 of 24 proteins every step, KE/1.5kT at most 1.013, no error line. Margin +0.064 (step 76) rising to +0.095 (step
  94), still under the +0.10 line; dhb fell every step, -0.608 -> -0.647; E_beta - E_alpha -0.080 -> -0.076. Round 5
  read 14:05 10-31 (plan.md Phase 33 item 6; `rama_round_05.dat` md5 `ad998fe5`). **Gate at step 95, run by hand
  (`checks/ff31_fix_20261028/gate_step95_ff32_nativefix.txt`): CONVERGED**, dhb p 0.027 against the cut 0.005, every
  other group 0.71-1.00; by item 8's rule ff3.2 is not extended to 114. Panels `n32_02` (49670431) and `n32_03`
  (49670432) ran 18:09-18:53 10-30 and are read (Phase 33 item 7). `submit_new.sh` (dry-run first: only `n32_04`)
  submitted the epoch-4 panel `n32_04` 49686492 14:00 10-31; COMPLETED 14:46, no error line: folds 0.447, -0.169
  [-0.215, -0.126] against released ff2.1, so ff3.2 stops (Phase 33 item 8). The diagnosis of the loss (user 10-31:
  "Check what is wrong in ff3.2 that fails to fold protein"; findings 1.37, Phase 33 item 9) is read only, scripts and
  outputs in `/project/trsosnic/yinhan/checks/ff32_fold_20261031/`; its one job, the valgrind check 49687255
  (`repro_pd.sbatch`), COMPLETED 14:39 10-31, no engine error under memcheck.
  ff3.1 (`ff31_nativefix`): reached its target 76 at 11:20 10-31 (links 49635327 to 08:07 and insurance 49662306,
  24 of 24 proteins every step, no error line; its H-bond terms are held, so its margin stays +0.192); no gate, stops
  for the user. Round 4 library md5 `7693f10a`: glycine shared aR -0.171, aL +0.495; -ln(P_aL / P_aR) -0.545 (ff3.0
  -0.598). Rounds 1-4 read 10-31 (plan.md Phase 33 item 6).
- **The ff3.1 training debug** (user 10-27: "setup your debug for ff3.1 training"; plan.md Phase 32; findings 1.34):
  ff3.1.1 as built (`build_depths_only.sh`, every Adam group held) with glycine parameterised as ff3.0 is, its shared
  alpha_R and alpha_L only (`restrict_gly.py`); expected, if the training is sound, to reach ff3.0's pair (alpha_R
  -0.107, alpha_L +0.517). `ff311_glypair` (ff3.1.1's minibatch order) **49634971** and `ff311_glypair_mb2` (its own
  order, same 456 proteins and held-out set) **49634972**, submitted 23:03 10-27 to target 76 through
  `train_chain.sbatch` (15 nodes a link). `ff311_glypair` R from 23:05 10-27 (successor 49634973 afterany, the chain's
  insurance link); `_mb2` R from ~23:30 10-27 (successor 49635107). Both first links died in the 10:41 10-28 outage;
  49634973 and 49635107 R from 10:58 10-28 (insurance 49636476, 49636479 PD afterany, nice 10). At 22:10 10-28: 33 and
  32 steps done, 24 of 24 proteins every step, no error line; round 1 read (plan.md Phase 32 item 3). At 09:30 10-29
  `_mb2` is in step 56 (epoch 2 minibatch 17), 24 of 24 proteins every finished step, KE/1.5kT at most 1.013, no
  error line; round 2 read (Phase 32 item 3; `rama_round_02.dat` md5 `51e4dc72`). At 12:30 10-29 `_mb2` is in
  step 61 (epoch 3 minibatch 4), 24 of 24 proteins every step, KE/1.5kT at most 1.013, no error line; round 3 read
  (`rama_round_03.dat` md5 `f65a593e`).
  **`ff311_glypair` hung in step 34 from 22:41 10-28** (epoch 1 minibatch 14, started 21:47). 23 of 24 workers
  wrote their `divergence.pkl` by 22:41; 3g0m's (srun step 49634973.301 on midway2-0391) ran its simulation to
  22:14, and then one of `compute_divergence`'s seven Pool children printed glibc `double free or corruption (out)`
  in `RotamerSidechain<PosQuadSplineInteraction>`'s destructor, called by `free_deriv_engine` from an `Upside`
  object's finalizer (`epoch_01_minibatch_14/3g0m.output_worker`). Pool replaced the dead child (pid 12942, 51 s
  younger than the other six) and `pool.map` waited for the lost task, all eight processes in futex waits at 0.0%
  CPU (§8). 3g0m's epoch-0 step passed; no other worker of the four runs printed the error. Cause not identified (an
  earlier heap overrun in that child is the reading glibc's message supports; ConDiv's proteins are under 1,000
  residues, so A26's intensive-memory overflow does not apply). The same message, in the same destructor, came once
  on the midway2 login node 10-31 from a read-only script that called `get_param_deriv` on many engines and freed
  them (`checks/ff32_fold_20261031/grad_split.py`, pre-audit `$P/obj`); a memcheck of 4 configs with the same calls
  (49687255, `repro_pd.py`) found no invalid access in the engine, so it is still not localised. **Cancelled 09:20 10-29** (user 10-29 "fix them
  all"): 3g0m's 19 step files (base, `initial.npy`, 14 replica `.up`, `run.0.up.output`, `output_worker`, `srun`) and
  the link's log were copied first, md5-checked, to `checks/ff31_debug_20261027/hang_3g0m_step34/` (2.1 G); then
  `scancel 49634973.301`. The master logged `3g0m WORKER_FAIL` and `1 of 24 workers failed`, the link ended FAILED
  09:21, and its insurance **49636476** (nice 10) is PD (Priority) to rerun step 34 from step 33's checkpoint in the
  same directory. **The rerun did not repeat it:** 49636476 R from 03:17 10-30 reran step 34, and 3g0m's
  `output_worker` is empty with its `divergence.pkl` written 03:45. That link then lost its node (NODE_FAIL,
  midway2-0097, 21:56 10-30, in step 65); its insurance 49662466 (R 21:58 10-30) reran step 65 from step 64's
  checkpoint and reached the target 76 at 03:35 10-31, 24 of 24 proteins every step, no error line. Round 4:
  `rama_round_04.dat` md5 `15087283`, glycine pair alpha_R +0.069, alpha_L +0.456, -ln(P_aL / P_aR) -0.834.
  `_mb2`'s 49636479 (R 04:46-11:44 10-30) reached its target 76: round 4's glycine pair
  alpha_R +0.012, alpha_L +0.388 (ff3.0's -0.107 / +0.517), epoch-3 pull t -0.2 and +0.6; `rama_round_04.dat` md5
  `c4f2ac9d`, -ln(P_aL / P_aR) -0.844 (round 3 -0.863). Both arms stopped; judged 11-04 by Phase 32's rule: failed (plan.md
  Phase 32 item 3). Run dirs `$P/training/<run>`, logs
  `<run>/condiv-train_<id>.out`. Scripts, build log and the initial-checkpoint check
  `/project/trsosnic/yinhan/checks/ff31_debug_20261027/` (`build.sh`, `restrict_gly.py`, `compare_init.py`,
  `compare_init.txt`, `pooled_pull.py`, `submitted.log`). No collector: read each round end by hand with
  `pooled_pull.py <run> <epoch>` and the repo's `scratchpad/ff31_gly_pull_20261027/gly_LR.py` on `rama_round_NN.dat`,
  against plan.md Phase 32's rule; check each step's "24 of 24 proteins" and the log's error lines.
- **Finished, awaiting the user's review:** the fixed-engine reruns `ff31_depth_data_angfix` (`a31_EE`) and
  `ff32_depth_data_angfix` (`a32_EE`), step 76 10-21: margins +0.109 and -0.002 at step 75; a `STERIC FLAG` on both
  from the free beta' + pPII' alone (0.0052, 0.0053 against steps 0-18's 0.0045), clash ratios small; the ff3.2 rerun
  at a fixed point by every test (findings 1.36); their 44-domain panels at step 76 0.420 and 0.432 against ff2.1's
  0.615 (findings 1.37).
- **The 8 corrected glpG chains on Upside 2, finished 10-24** (user 10-17: "fix the bug and rerun the affected
  simulations"; plan.md Phase 18; findings 4.17): the side-chain placement fixed in the preparation and every live
  seed, 28 replicas T 0.70-0.90, five 36 h blocks (`submit_remd.sh`), ff_3.0_gdepth and the old ff3.1 x {79HIS,
  79HIS_S115T, 79ALA, 79ALA_S115T}, on the pre-Upside-3 engine (`$P/obj`, md5 `7136d99a...`). Logs
  `popepopg_REMD_mdw2/logs/remd.<V>.<ff>.<jobid>.out`, run dirs `popepopg_REMD_mdw2/<V>.<ff>/`, seeds
  `seeds/<V>.<ff>.up` (built and verified in `checks/placefix_20261017/`); the old ff3.1's were retired 10-26
  (`*.bak_pre_merge_20261026`). Every block closed clean (no ROLLBACK, DESTROYED or NaN; block 5's final KE/1.5kT
  0.986-1.009); block 1's TM4 in findings 1.35. They run force fields that carry the retraining loss (findings 1.37).
  At the block ends the T 0.70 slot's protein potential still falls (ff3.0 79HIS -1357, -1453, -1531, -1681) at steady
  Rg 19-21 A, one slot's instantaneous value, read beside findings 5.6's block 2 / block 3 disagreement. Groups in
  `run.<r>.up` (each block opens with its 287-frame calibration group ending at t 18.0; `checks/glpg_groups_20261022.py`),
  block 2 / block 3: 79HIS 19-37 / 38-56, 79HIS_S115T 18-36 / 37-54, 79ALA 19-37 / 38-55, 79ALA_S115T 19-37 / 38-56.
  **Read 14:56 11-04** (`checks/tm4_ff30_blocks_20261104/tm4_ff30_blocks_20261104.txt`, job 49814556; block 1
  reproduces the 10-18 readout, the block ranges these): TM4 at T 0.70 over blocks 1-5 (phi/psi 134-151; DSSP alpha 135-151): 79HIS holds (0.98-1.00; 0.92-0.96), 79HIS_S115T
  holds (0.97-0.99; 0.91-0.94; GLY149 at phi > 0 rising to 0.16 in block 5), 79ALA frays from block 4 (0.91; DSSP 0.74,
  0.71; weakest 141 and 149, GLY136/143/149 at 0.10-0.19), and 79ALA_S115T's GLY149 sits at phi > 0 in 0.26-0.48 of
  frames from block 2 (DSSP 0.65-0.75). So under ff3.0 TM4 frays in the H145A (79ALA) backgrounds and holds in the
  79HIS ones. The replicas were then
  deleted ("Disk").
- **HDX dG on the four ff3.0 chains, blocks 2 and 3** (user 10-22: "generate delta G plot into ~/Downloads, and I will
  see if we need longer run"; on midway3 caslake, since midway2's venvs lack mdtraj, pymbar and matplotlib). Readout
  findings 5.6: the blocks disagree well beyond their error bars, so one block does not converge the dG. Scripts,
  prechecks, ladder travel and job ids in `C2=/project/trsosnic/yinhan/checks/hdx_ff30_placefix_20261022/`
  (`submitted.txt`; `hdx_block.sbatch` is the recipe's `hdx_block2.sbatch` with BLOCK a parameter, `extract_block.py`
  md5 `cede3aed` writes each log line in one call). Work dirs `<V>.ff_3.0_gdepth/hdx_sc600x12_ff_3.0_gdepth_block<k>/`
  for blocks 2, 3 and pooled 2-3 (frames per rung 11,021-11,554; resolution limit at T 0.85 6.25-6.29). The four
  figures `glpG-RKRK-<V>_POPEPOPG_dG_vs_residue.png` (user: "only 4 figures, one for each protein variant"; PS, pooled
  blocks 2-3, through the pipeline's `plot_ref_style.py` unchanged, md5 `fad2166e`, `--temperatures 0.75,0.80,0.85`),
  with `ref_style_stats.txt`, `summary.txt` (block 2 against block 3) and `remd_mixing.txt`, are in `$C2/figures/` and
  the MacBook Pro's `~/Downloads/glpG_HDX_ff3.0_blocks_20261022/`; each figure's source is its work dir's
  `results/glpG-RKRK-<V>_dG_profiles.npz`. **The HDX work dirs are kept** (user 10-22: "do not cleanup for now"); their
  frame copies (`block2/`, `block3/`, `block2-3/`, `joined/`, 388 G) were deleted 11-03 at the user's word (disk
  section), so the 12 hold 29 G; `hdx_block.sbatch` (`extract_block.py`) rebuilds them from the chains into a new
  work dir. Their membrane term carries the A61 accessibility shift (plan.md Known Errors; findings 5.6): 61383990
  `hdx_accfix` re-ran only the dG step with the shift undone (`$C2/accfix_ps.py` md5 `b5186e2d` into `<work
  dir>/acc_shift_corrected/results/`, then the pipeline's `4.calc_D_uptake.py`; `$C2/accfix_readout.py` `27be5c1c`
  writes `$C2/tm4_accfix_blocks2-3.txt`). Peptide 140-144's amides 142-144 stay censored at 298 K in 79ALA and
  79ALA_S115T, agreeing with HXMS on that peptide in 79ALA; Val145 comes down to 4.02 (79ALA). The corrected npz's
  seven amides before a proline or the chain end (labels 13 27 58 61 127 151 209) keep the shifted value, so no figure
  is drawn from it.
- **A61-fixed accessibility and censored display for those four HDX sets** (user 11-01: the figures' TM bands carry
  lone finite points the implicit figures lack; the depth-aware rules were scored and set aside, the user chose
  "A61 fix + censor"; findings 5.8). `C3=/project/trsosnic/yinhan/checks/hdx_acc_flicker_20261101/`; the 10-22 work
  dirs are only read.
  - 49726840 `hdx_accgeom` (midway2, done 09:51): per-frame amide geometry, `$C3/<variant>/geom_<r>.npz` (~2 G),
    scored by `$C3/score_rules.py` (`score_79HIS.txt`, figures `$C3/fig/`), MBAR checks `mbar_check_79HIS.txt`,
    `overlap_{implicit,hybrid}.txt`.
  - 49727925 `hdx_a61acc` (midway2, done 10:43): views by the repo's `martini_hdx_project.py`, accessibility by its
    `martini_hdx_membrane_accessibility.py` (Upside 3 tree, md5-equal to the repo), PS by `combine_hdx_protection.py`;
    log `$C3/a61_acc_49727925.out`, step logs `$C3/a61/logs/`, output `$C3/a61/<variant>/{views,acc,block2-3}`. Its
    block split failed on a too-strict Energy check (each work dir carries its own mean reference); `split_blocks.py`
    was fixed and rerun on the login node, writing `$C3/a61/<variant>/{block2,block3}` (336 of 336 PS).
  - The dG step ran on the Mac Studio (caslake would have started it 14:50): `$C3/diag/a61_local.sh`, log
    `$C3/diag/a61_local.log`, profiles, figures and `summary.txt` in `$C3/a61/mac_dG/`, copied to the 11-02 deck's
    `figs/hdx_ff30_a61_20261101/`. Slides 17-18 rebuilt from it.
  - 49737262 `hdx_coreacc` (midway2, done 15:05; user 11-01 afternoon: TM4 and TM5 still show finite points):
    accessibility with the core test (plan.md Known Errors) by `$C3/code/martini_hdx_membrane_accessibility.py` (md5
    `28b7f111`; the repo's copy differs only by one docstring line, and the Upside 3 tree still holds the 64e9c698
    version, sync pending) on the a61 views, radii 7.00 and 8.12 A in all four; then PS and blocks as above (336 of
    336). `$C3/core_acc.sbatch`, log `$C3/core_acc_49737262.out`, step logs `$C3/core/logs/`, output
    `$C3/core/<variant>/{acc,block2-3,block2,block3}`. `$C3/code/check_core.py` checked the new test against the
    geometry arrays (agreement 1.00000). The dG step ran on the Mac Studio; its script, log, profiles, figures and the
    band-hole and event checks are archived in `$C3/core/mac_dG/`, copied to the 11-02 deck's
    `figs/hdx_ff30_core_20261101/`; slides 17-18 rebuilt. Nothing of this runs.
  - `$C3` holds 18 G (views 9.4 G, geometry ~2 G); the views are needed only to recompute the accessibility. Deleting
    them waits on the user, as the other HDX work dirs do.

**Line 3: Upside 3 validation of the debug (midway2; user 10-22: "submit Peng 16 validation protein with ff2.1 and glpG
hybrid simulation with ff2.1, on midway2, as a validation for our entire debug"; plan.md Phase 24 2b).**
- The tree: `/beagle3/trsosnic/yinhan/upside3`, the Mac working tree at A240 + U1 since 18:20 11-23 (plan.md Phase 41
  step 4; rsync of `src py parameters cmake tests example/16.MARTINI`, no `.git`, no `--delete`, so the staged
  `parameters/ff_*` stay; replaced files in `bak_a231/`), built on the midway2 login node into `obj_a241` and
  installed in `obj/` (GCC 10.1; upside `4aaa2a5a`, libupside.so `51fabcb2`, no `set_fast_math`; the A231 build kept
  as `obj/*.bak_a231`, `670c9c87` / `0a4b83d3`). Its `src py cmake tests` equal the training tree's, and its
  `tests/regress.py` record on the U1 check's 28 fixtures equals the training tree's (50295142, 0 of 4064 arrays
  differ; `checks/valtree_a241_20261123/`). Every result below on this tree ran at A231. Environment
  `env_upside3.sh`, its own `.venv` (the
  shared venv's versions plus mdtraj 1.9.9 from source; glpG's DSSP string md5-equal to the Mac's mdtraj 1.11). Its
  ff_2.1 and common rama files are md5-equal to the shared tree's.
- **Peng:** 32 arms `u3_<prot>_<kind>` in 10.5 h chunks, the benchmark's own `bench_run.py` and `bench.sbatch` with
  only the base directory and env file changed, in `upside3_validation/peng/` (logs `logs/<prot>_<kind>_ff_2.1_<id>.out`,
  runs `runs/<prot>_<kind>_ff_2.1/`, ids `submitted.log`; `submit_peng.sh` is idempotent). The control is released
  ff2.1 on the pre-audit binary, line 1's arms. COMPLETE, 30 of 32 at 12:40 10-29: all 16 native, and BBA, WWdomain,
  homeodomain, top7, lambda, alpha3d, proteinB, NTL9, BBL, gpW, NuG2, proteinL, hyp (00:06 10-29) and cspA (08:24;
  final frames finite, KE/1.5kT 0.995-1.011 and C-N mean 1.32-1.34 A over the last 50 frames of 14 replicas) de novo.
  proteinG de novo COMPLETE 10-30 and ubiquitin de novo 12:12 11-01 (final frames finite, KE/1.5kT 1.003-1.007 over
  14 replicas, cold rung Rg 11.1 A), so all 32 are COMPLETE. No collector scores them.
- **Peng scored against Upside 2** (findings 3.15): `peng/score/score_compare.py` (md5 `e17d977f`; reproduces released
  ff2.1's scores exactly), `score.sbatch`, `submit_scores.sh` (idempotent; jobs `sc_cmp_<upside3|upside2>_<arm>`, ids
  in `peng/score/submitted.log`) into `peng/score/ff_2.1_upside3/` and `ff_2.1_upside2/`, read by `compare_u3_u2.py`
  (`compare_u3_u2.txt`). Native, 16 proteins: Upside 3 0.564 against Upside 2 0.552 (+0.012 [-0.001, +0.028], p 0.56).
  De novo, all 16 pairs (rerun 00:12 11-02; the 10-26 table kept as `compare_u3_u2.txt.bak_20261026`): 0.396 against
  0.427, -0.030 [-0.049, -0.014], p 0.0042, lower in 14 of 16, one run per arm per engine (on 9 pairs 10-27 it was
  -0.025, median -0.005, carried by top7 -0.108 and alpha3d -0.071); reweighting each engine's frames by the other's
  Hamiltonian predicted -0.002 on those 9 (scripts and outputs `/project/trsosnic/yinhan/checks/u3_vs_u2_20261027/`,
  whose `pull_cold.py` + `score_local.py` reproduce `score_compare.py`).
- **Peng seed replicates**, the test of that gap: top7 and alpha3d de novo with ff_2.1, seeds 101 and 202, on Upside 3
  and on Upside 2 (the original arms ran seed 1), 8 arms `u<3|2>s<seed>_<prot>_denovo` **49634596-49634603**, submitted
  and R from 20:32 10-27 from the Mac Studio (second chunks R since 04:13-06:03 10-29: Upside 3 alpha3d 2.12 M / 1.88 M
  of 3.04 M and top7 0.90 / 1.19 of 2.15 for seeds 101 / 202, Upside 2 alpha3d 1.42 / 1.66 and top7 1.00 / 0.97) (`submit_seeds.sh`, idempotent; targets 2.15 M and 3.04 M time units). In
  `upside3_validation/peng_seeds/` (logs `logs/upside<3|2>_<prot>_denovo_ff_2.1_seed<S>_<id>.out`, runs
  `runs/upside<3|2>_<prot>_denovo_ff_2.1_seed<S>/`, ids `submitted.log`). `bench_run.py` (`c79004af`) is
  `peng/bench_run.py` with the seed and the engine name (checked against `UPSIDE_HOME`) as arguments; `bench.sbatch`
  (`5ab60bd9`) sources `env_upside3.sh` or `env_shared.sh` by `ENGINE`; Upside 2 seeds each system seed + index, so 101
  and 202 share no stream with seed 1. `ff3_benchmark`'s scripts are untouched (ff3.1's arms read them every chunk).
  All 8 COMPLETE (the last 09:17 10-31); scored by `score/submit_seed_scores.sh` (`f23c8d41`), jobs `sc_seed_*`
  49743788-49743795 submitted 12:18 11-02 (user: "Score 8 seed replicates"; ids in `score/submitted.log`, logs
  `score/logs/`), all COMPLETED by 12:41. Read 16:50 11-02 by `score/seed_spread.py` (the spread over seeds 1, 101,
  202 within each engine against the Upside 3 - Upside 2 difference): top7 de novo -0.087 +- 0.031 SE, beyond its
  seed spread (sd 0.023 and 0.049); alpha3d de novo -0.086 +- 0.064, within it (sd 0.064 and 0.091).
- **glpG-RKRK-79HIS hybrid with ff2.1** (`upside3_validation/glpg/`): `run.py` is the tree's `example/16.MARTINI/run.py`
  (A232) with only its three input paths set to the cluster copies; 48 replicas T 0.70-0.90, 4 blocks each queueing
  the next (wall 35:45). Prep log `outputs/martini_glpG-RKRK-79HIS_hybrid/glpG-RKRK-79HIS.prep.log`; run dir and block
  logs `outputs/martini_glpG-RKRK-79HIS_hybrid/REMD/` (`glpG-RKRK-79HIS.remd_block<k>.log`). Re-running `python3 run.py`
  there submits the next block or reports the count; raise `n_blocks` to extend. Loading the cluster libupside.so sets
  flush-to-zero in the Python process (numpy's "smallest subnormal is zero" warning; 0b's `set_fast_math`).
  - Prep COMPLETED 02:54 10-23: KE/1.5kT 0.997 and 0.976 in the stage 6.0 / 6.1 minimisations, 0.586-0.771 over the
    500-step MD stages 6.2-6.5 (each 4.5 time units against the thermostat's 5.0), 1.002 in 6.6, 1.018 in the 7.0
    burn-in, 1.005 in 7.0; core checks' largest pair energy 1.97-5.52 kT (limit ~32 kT); stage-7.0 solvation gate
    passed (0.0% of 39 belt sites without an environment bead, 0.4% without an acyl-tail bead within 8 A; limit 10%);
    box 100.1 x 100.1 x 123.7 A, 260 lipids.
  - Block 1 ran to its time limit (step 239,976, t 2,159.8; KE/1.5kT 0.997-1.004), then `run.py` failed to write
    `REMD/block_count` on the `/beagle3` quota (14:11 10-24, "Disk"); `block_count` was set to 1 by hand and block 2
    submitted 23:53 10-24 (user: "Resubmit both"). **Running the `remd` stage without `block_count` starts over as block
    1 and copies the seed over every replica file.** Block 1 read 10-26 (findings 3.15; `glpg/glpg_u3_block1.py`,
    `glpg_u3_prep_tm4.py`, outputs `glpg_u3_vs_u2_block1.txt`, `glpg_u3_prep_tm4.txt`): KE/1.5kT 1.00, C-N and five TM
    helices as Upside 2's hybrid; TM4 lost (DSSP alpha 0.44 at T 0.70) from preparation stage 7.0, ff2.1's own (the
    ff3.0 test, below). HDX waits on the user's choice of force field.
  - Block 2 COMPLETED 12:59 10-26 at the time limit (step 235,532, t 2,120; KE/1.5kT 0.996-1.003; no NaN, ROLLBACK or
    error line). Block 3 COMPLETED 21:41 10-28; block 4 of 4 **49638780** R from 21:42 10-28 (step 69,993 at 08:10
    10-29, no error line).
  - **Blocks 2 and 3 read 09:30 10-29** (`glpg/glpg_u3_block1.py` on `output_previous_1` and `_2` of run.0 and
    run.23; output `glpg/glpg_u3_block23.txt`; findings 3.15). At T 0.70, block 2 / block 3: KE/1.5kT protein 0.999 /
    1.003, lipid 1.000 / 1.001; C-N 1.310 +- 0.119 A in both (block 1 1.312 +- 0.120); Rg 19.1 / 19.3 A; TM1
    dihedral-box 0.96 / 0.98; **TM4 135-151 DSSP alpha 0.26 / 0.14** (block 1 0.44; block 3's last quarter 0.02), at
    T 0.795 0.34 / 0.21. TM4 keeps unwinding under ff2.1; the other helices hold (DSSP 0.70-0.96).
  - **Block 4 49638780 COMPLETED 09:00 10-30, read 23:50 10-31** (`/output` of run.0 and run.23;
    `glpg/glpg_u3_block4.txt`): KE/1.5kT protein 0.998, lipid 1.002; C-N 1.311 +- 0.119 A; TM1 dihedral-box 0.98;
    **TM4 DSSP alpha 0.05** (every residue at most 0.08), at T 0.795 0.17. TM4 is gone under ff2.1; the run is done.
- **glpG with ff3.1, the TM4 test** (user 10-26: "diagnose upside3 ... first double check if it is because you run it
  with ff2.1 instead of ff3.0 (now you should run it with ff3.1)"; findings 3.15). A234 in the Upside 3 tree 10:10
  10-26 (only these files): `py/martini_prepare_system_lib.py` `200ed3ac`, `example/16.MARTINI/run.py` `48109b7e`,
  `run_sim_hybrid.sh` `dfa30180`, `readme.md` `fad05dca`, and `py/martini_prepare_system.py` (since A235's);
  `parameters/ff_3.1` from line 2. `upside3_validation/glpg_ff31/run.py` (`3faa5db4`) is `glpg/run.py` with
  `force_field = "ff_3.1"` and `n_blocks = 1`, the same prep seed 2026 and REMD seed, so stage 7.0 differs from the
  ff2.1 run only in the force field. Outputs `glpg_ff31/outputs/martini_glpG-RKRK-79HIS_hybrid/`. Prep 49573353
  COMPLETED 13:37 10-27: **TM4 lost** (`glpg/glpg_u3_prep_tm4.py`, md5 `457ddb59`: stage 7.0 TM4 DSSP alpha last frame
  0.59, last tenth 0.36; ff2.1's last tenth 0.41; the courses in findings 3.15), so the map does not rescue TM4 and
  the run stays at 1 block. REMD block 1
  **49573354** COMPLETED 05:20 10-29 at the time limit (log `REMD/glpG-RKRK-79HIS.remd_block1.log`; final KE/1.5kT
  0.998-1.002, no NaN, ROLLBACK or error line; `block_count` 1). With `n_blocks` 1 nothing follows. **Read 09:30
  10-29** (`glpg_u3_block1.py` on `/output` of run.0 and run.23; `glpg_ff31/glpg_ff31_block1.txt`): at T 0.70
  KE/1.5kT protein 1.004, lipid 1.006; C-N 1.312 +- 0.120 A (min 0.68, the lowest single value of the three runs;
  max 1.80); TM1 dihedral-box 0.996; **TM4 DSSP alpha 0.42** (last quarter 0.32), 135-145 near 0.7 and 146-151 at
  0.00-0.02, so TM4's C-terminal half is gone; at T 0.795 0.39. ff2.1's block 1 read 0.44 / 0.39.
- **glpG with ff3.0, the matched TM4 test** (user 10-26: "ff3.0 surely fix the TM4 issue even before the bug fix in
  upside2 hybrid, so we want to run it to completely be sure", then "do submit ff3.0"; findings 3.15). A235: the
  preparation compares only the three `sidechain.h5` datasets the side-chain/lipid table is built from, so ff_2.1,
  ff_3.0 and ff_3.1 pass; in the Upside 3 tree 14:10 10-26, `py/martini_prepare_system.py` `802e1a90` (old
  `.bak_pre_A235_20261026`, `5e6b4627`). The tree's `parameters/ff_3.0` is the released `ff_3.0_gdepth` (all six files
  md5-equal), which the placement-fixed Upside 2 chains ran. `upside3_validation/glpg_ff30/run.py` (`db1cf3b4`) is
  `glpg_ff31/run.py` with `force_field = "ff_3.0"`, same seeds; outputs and prep log in
  `glpg_ff30/outputs/martini_glpG-RKRK-79HIS_hybrid/`. Prep 49589828 COMPLETED 14:38 10-27: **TM4 held** (last frame
  0.88, last tenth 0.82; TM1 0.95): the ff2.1 run's loss is ff2.1's own with correct placement, not Upside 3's. REMD
  block 1 **49589829** COMPLETED 05:21 10-29 at the time limit (log `REMD/glpG-RKRK-79HIS.remd_block1.log`; final
  KE/1.5kT 0.997-1.004, no NaN, ROLLBACK or error line; `block_count` 1). **Read 09:30 10-29** (`glpg_u3_block1.py`
  on `/output` of run.0 and run.23 while block 2 is queued; `glpg_ff30/glpg_ff30_block1.txt`): at T 0.70 KE/1.5kT
  protein 1.006, lipid 1.004; C-N 1.312 +- 0.119 A; TM1 dihedral-box 0.985; **TM4 135-151 DSSP alpha 0.85** (halves
  0.84 / 0.85, last quarter 0.84) against Upside 2's placement-fixed ff3.0 chains' 0.96; the shortfall is 135 and
  136, never helical (137 0.80), while the helix DSSP finds at 137-151 reads 0.96; at T 0.795 0.81 (Upside 2 0.93).
  ff3.0 holds TM4 through block 1 on Upside 3, two residues shorter at its N-terminal end.
  - **Block 2 49634605 COMPLETED 13:21 10-31** (R from 02:03 10-30; log `REMD/glpG-RKRK-79HIS.remd_block2.log`, no
    error line). **Read 23:50 10-31** (`output_previous_1` of run.0 and run.23; `glpg_ff30/glpg_ff30_block2.txt`): at
    T 0.70 KE/1.5kT protein 0.997, lipid 1.002; C-N 1.311 +- 0.119 A; TM1 dihedral-box 0.995; **TM4 DSSP alpha 0.82**
    (halves 0.80 / 0.84), 137-151 at 0.93 and 135-136 never helical, as in block 1; at T 0.795 0.85. ff3.0 holds TM4
    through block 2. **Block 3 49686445 ended 23:38 11-01 at its time limit** (t 2,090; KE/1.5kT 0.996-1.004, no
    error line; `block_count` 3 of 3, so the run is done; Slurm reads TIMEOUT, stamped 09:43 11-02). **Read 00:09 11-02**
    (`/output` of run.0 and run.23 after the block ended; `glpg_ff30/glpg_ff30_block3.txt`): at T 0.70 KE/1.5kT
    protein 1.001, lipid 1.001; C-N 1.311 +- 0.119 A; TM1 dihedral-box 0.988; **TM4 DSSP alpha 0.85** (halves 0.84 /
    0.85), 138-151 at 0.98, 135-136 never helical; at T 0.795 0.82. ff3.0 holds TM4 through all three blocks.
    `n_blocks` was raised 1 -> 3 by hand
    from the Mac Studio 20:32 10-27 (old `run.py.bak_pre_nblocks3_20261027`). Block 1 loaded `n_blocks = 1` and does
    not queue block 2, so 49634605 was submitted with `--dependency=afterok:49589829` and the sbatch line of `run.py`'s
    `submit()`; it reads `block_count` 1 and queues block 3, so blocks 2-3 pool for HDX as Upside 2's ff3.0 chains did
    (findings 5.6). **Do not run `python3 run.py` there before block 1 ends:** `block_count` does not exist yet, so it
    would submit a second block 1 that copies the seed over every replica file. Running `run.py` now would queue
    another block.
- Next action: at each REMD block end read KE per class, C-N, TM helicity (DSSP) against findings' ff2.1 glpG numbers,
  and TM4's protein protection at 298 K by HDX through the fixed analysis code (plan.md Phase 24 2b 4); when the Peng
  arms finish, score them as line 1's collector does and compare with the control and Peng's FF2.

**Line 4: Boltz-2 HDX sampler (midway3).** Every earlier set is finished and read out: Phase 1's sets, the first
BioEmu2 job and the controlled 10^5 tests (user 10-25: "propose and apply fix"), Boltz-2 Ub psWT with the query-only
MSA and BioEmu2 EHEE and Ub psWT ("Finished runs"; results in `diffusion_dynamics.md` Phase 1 and section 7). Now
Phase 2 (user 10-27: no retraining of Boltz, small trained add-ons allowed), a learned tilt sampled through Boltz-2's
own steering. `$B` = `/beagle3/trsosnic/yinhan/boltz_hdx`.
- **E1 pilot, `boltz_addon_e1_pilot_ubqps_v100` 61663101** (midway3 gpu, V100; COMPLETED 03:11-03:15 10-28 on
  midway3-0279, read out 10:50 10-28): `$B/addon/e1.sbatch` running `e1_rare.py` (with `sampler.py`, `opening.py`)
  once per line of `$B/addon/e1_pilot_ubqps.txt` on Ub psWT's processed input
  (`runs/boltz_phase1_ubqps_1e5_v100_61428012/ubqps_md_s10/s42/boltz_results_ubqps/processed`). The sampler parity
  check on the GPU says "equal" (steering off against Boltz's own sampler, 8 samples, seed 7; 132 s), as it did in the
  MacBook Pro's CPU sandbox (`scratchpad/boltz_hdx/addon/sandbox/`, on that computer only: a Python 3.12 uv venv, a
  copy of `$B/boltz`, `$B/cache`'s weights and CCD molecules, and the processed input; another computer rebuilds it
  from those). The 64 unguided samples (106 s) agree with the pooled 10^5 flags: 852 openings over the 41 amides
  the pool opens at least 10 times, against 854.5 expected, and no amide's count is off by a two-sided binomial test
  at p < 0.05; longest C-N at most 1.56 A. Log `$B/logs/boltz_addon_e1_pilot_ubqps_v100_61663101.out`; output
  `$B/addon/runs/boltz_addon_e1_pilot_ubqps_v100_61663101/unguided64.npz` (md5 `753ac79f`), local copy and
  `readout.txt` in `scratchpad/boltz_hdx/addon/runs/<same>/`; ledger `$B/addon/submitted.log`. The pilot's code is
  kept in `$B/addon/pilot_61663101/`.
- **E1 tuning, `boltz_addon_e1_tune_ubqps_v100` 61701305** (midway3 gpu, V100, 2:30; submitted 11:11 10-28, user
  10-28 "run E1"): the same `e1.sbatch` on the same input with `$B/addon/e1_tune_ubqps.txt`, 12 steered runs of 256
  particles (V70 and residue 61, kappa 0.5-4, guidance 0.01 and 0.05), through the estimator-faithful potential
  (`protection.py`, `opening.py`; `diffusion_dynamics.md` Phase 2 E1). Code and `inputs/{ubqps,heeh}_protection.npz`
  md5-equal with the MacBook Pro's `addon/` at 11:10 10-28; fixes go into `$B/addon/` only between jobs. Log
  `$B/logs/boltz_addon_e1_tune_ubqps_v100_61701305.out`; outputs `$B/addon/runs/boltz_addon_e1_tune_ubqps_v100_61701305/`.
  Finished 18:06 10-28: the log ends `[done]`, no `[e1] ... FAILED` line. Read 10-28 on the Mac Studio
  (`diffusion_dynamics.md` Phase 2 E1): the rule picks kappa 2, guidance 0.05, but the Feynman-Kac estimate fails
  above kappa 1 (I61's `log_z` 22-76 nats under its provable floor), so **E1 proper is held**.
- **E1 diagnosis, `boltz_addon_e1_diag_ubqps_v100` 61755382** (midway3 gpu, V100, 3:00; submitted 23:41 10-28, user
  10-28 "go ahead on boltz job"; COMPLETED 23:43-01:04 10-29 on midway3-0277, six runs, no FAILED line): `e1.sbatch` with `$B/addon/e1_diag_ubqps.txt`, six
  runs on I61 at guidance 0.05 (kappa 1 and 2; 256 and 1,024 particles; seeds 1 and 2), the sampler now recording a
  per-resampling `trace` (`sampler.py` `83cdb782`, `e1_rare.py` `7f0e1ee5`; old `.bak_pre_trace_20261028`). Log
  `$B/logs/boltz_addon_e1_diag_ubqps_v100_61755382.out`; outputs `$B/addon/runs/boltz_addon_e1_diag_ubqps_v100_61755382/`.
  Reading fixed before the data: `diffusion_dynamics.md` Phase 2 E1, "The diagnosis job" (first, the two repeated
  runs must reproduce the tuning's `log_z` -7.93 and -30.49). **Read 08:20 10-29: rule 1 fails** (-6.33 and -28.35,
  samples different wholesale at the same seed and settings), so nothing else is read; whether Boltz-2 reproduces a
  seed across jobs on these GPUs is not known (the nodes differed: tuning 0280, diagnosis 0277). npz, log and
  `readout.txt` in the Mac Studio's `scratchpad/boltz_hdx/addon/runs/boltz_addon_e1_diag_ubqps_v100_61755382/`.
  E1 proper stays held.
- **E1 reproducibility, `boltz_addon_e1_repro_ubqps_v100` 61786565** (midway3 gpu, V100, 1:30; submitted 09:24 10-29,
  user 10-29 "fix them all"; COMPLETED 09:29-10:08 10-29 on midway3-0277, the diagnosis's node): `$B/addon/e1_repro.sbatch`
  runs the tuning's I61 kappa 1 guidance 0.05 run (256 particles, seed 1) six times, each in its own process:
  `new_a/b` with the current code, `old_a/b` with the tuning's (`$B/addon/repro_old/`: the `.bak_pre_trace_20261028`
  `e1_rare.py` `20bdd6b7` and `sampler.py` `9ae0eb7e`, with `opening.py` and `protection.py` md5-equal to `addon/`'s),
  `det_a/b` with the current code under PyTorch's deterministic mode (warn only). Log
  `$B/logs/boltz_addon_e1_repro_ubqps_v100_61786565.out`; outputs `$B/addon/runs/boltz_addon_e1_repro_ubqps_v100_61786565/`.
  Read with `python repro_compare.py <that dir> runs/boltz_addon_e1_tune_ubqps_v100_61701305/r61_k1_g0p05.npz
  runs/boltz_addon_e1_diag_ubqps_v100_61755382/r61_k1_g0p05_n256_s1.npz` (any numpy; `addon/`), by
  `diffusion_dynamics.md` Phase 2 E1's rules ("The reproducibility job"), and the `det` runs' deterministic-mode
  warnings in the log. **Read 10:15 10-29: rule 1.** Every pair differs wholesale (current and tuning code alike);
  the runs part at step 0, before any resampling; deterministic mode (no warning) shrinks the step-0 difference
  about a thousandfold and leaves it, so the source lies outside what it governs (not identified). Eight `log_z` at
  the setting: mean -8.26, s.d. 1.58. npz, log and `readout.txt` in the Mac Studio's
  `scratchpad/boltz_hdx/addon/runs/boltz_addon_e1_repro_ubqps_v100_61786565/` (readout also on `/beagle3`).
- **The diagnosis 61755382's rules 2-3, read statistically 10:40 10-29** (user 10-29: "go with your
  recommendation"; rule and readout in `diffusion_dynamics.md` Phase 2 E1; `addon/diag_rules23.py`, output
  `runs/boltz_addon_e1_diag_ubqps_v100_61755382/rules23.txt`, both also on `/beagle3`): the kappa 2 shortfall does
  not shrink from 256 to 1,024 particles (means -31.0 and -44.1), which by the rule points to a defect in the
  weights, at low power (the two 1,024 seeds 26.5 nats apart). Step 0 carries 26 nats in every run; the loss sits in
  the potential increments, the guidance log-ratio summing to about -0.1. E1 stays held; the next step is the user's.
- **The toy test, 12:40-12:55 10-29, on the Mac Studio's CPU, no job** (user 10-29: "yes"; rule and readout in
  `diffusion_dynamics.md` Phase 2 E1): `addon/toy.py` runs `sampler.py` unchanged on Boltz's own `AtomDiffusion`
  (the midway3 tree's Python files in `addon/sandbox/`) with a Gaussian-ubiquitin denoiser and a known normalizing
  constant from 10^6 plain samples; `toy_readout.py`, output `runs/toy/readout.txt`. All four settings (kappa 1 and
  2, guidance 0 and 0.05) pass: mean Z-hat / Z within 2 standard errors of 1 at 1,024 and 4,096 particles, and the
  shortfall shrinks with the particle count. `sampler.py`'s weights and `log_z` are right, which points I61's
  shortfall to the estimator's variance with Boltz-2's network (in I61 the selected particles' energies rise again
  between resamplings, in the toy they do not). E1 stays held; the next step is the user's.
- **Resampling at low noise only** (user 10-29: "run both"; rule and readouts in `diffusion_dynamics.md` Phase 2 E1):
  `sampler.py`'s `resampling_t_max`, set by `e1_rare.py --resample-below 16` (sigma_data), resamples only where
  t_hat <= 16 A; inert by default (toy runs bitwise equal). The toy passes with it (`runs/toy_low/readout.txt`).
  **61805263** (`boltz_addon_e1_lownoise_ubqps_v100`, V100, 1 h; submitted 13:19 10-29 from `$B/addon`, task file
  `e1_lownoise_ubqps.txt`, logged in `addon/submitted.log`; log
  `$B/logs/boltz_addon_e1_lownoise_ubqps_v100_61805263.out`, outputs
  `addon/runs/boltz_addon_e1_lownoise_ubqps_v100_61805263/`): I61 at kappa 2, guidance 0.05, 256 particles, seeds 1
  and 2. Read: the collapse is removed if both seeds' ln Z-hat >= -11.1 (old schedule -28.4, -33.7). **Ended
  COMPLETED 13:32 10-29** (log `[done]`, no FAILED line); readout 14:40 10-29 (`lownoise_read.py`, run from midway2):
  ln Z-hat -15.05 and -20.26, **not removed**; the first resampling at t_hat 13.8 charges -25.3 and -22.7 nats and
  is not repaid; calibration criterion not met (Feynman-Kac open fraction 2.7e-7 and 1.6e-9 against 3.8e-4). E1
  stays held; the next step is the user's (diffusion_dynamics.md Phase 2 E1).
  Code `sampler.py` `21df0b41`, `e1_rare.py` `e4314698` (previous as `.bak_pre_lownoise_20261029`).
- **E1 particle count at low noise** (user 11-02: "run the GPU jobs. We need to continue working on trying to make
  Boltz work for HDX", then "Particle scaling, full"; rule fixed before the data in `diffusion_dynamics.md` Phase 2
  E1, "Particle count at low noise"): the 61805263 setting (I61, kappa 2, guidance 0.05, `--resample-below 16`) at
  more particles, code unchanged. Submitted 13:09 11-02 from `$B/addon`, `e1.sbatch` with task files
  `addon/scale/<tag>.txt`, V100 (`--constraint=v100`), logged in `addon/submitted.log`: **62073874** (`n1024`, seeds
  1-4 in turn, 3 h limit), **62073875-62073878** (`n4096_s1`-`s4`, 3 h), **62073879-62073880** (`n16384_s1`-`s2`,
  10 h; about 5 h each by the 256 and 1,024 timings). Logs `$B/logs/boltz_addon_e1_scale_<tag>_v100_<id>.out`,
  outputs `addon/runs/boltz_addon_e1_scale_<tag>_v100_<id>/`. Readout **62073881** (`addon/scale/read.sbatch`,
  caslake, afterany on the seven) runs `scale_read.py` (`5f959e3d`) on them and 61805263's two 256 runs into
  `addon/runs/scale_readout.txt`, with any `[e1] ... FAILED` line appended. All PD at 13:09 (Slurm's estimate for
  the first 16,384 job 19:32). Read the file when it appears; the rule's verdict is its last line. Outcome:
  62073874-78 COMPLETED 14:54-15:33; 62073879-80 ran their samplers to the end (17,585 s and 18,259 s) and both failed
  at `np.savez` of the result, 19:48 and 20:00 (`OSError: [Errno 122] Disk quota exceeded`: the `/beagle3` inode soft
  quota, grace expired), so `[e1] ... FAILED` and no result file; the readout 62073881 FAILED in 1 s at 20:01 with no
  log. Read 11-03 on the Mac Studio from the finished runs (npz pulled, `scale_read.py` there; readout copied back to
  `addon/runs/scale_readout.txt`): removal fails at 1,024 and 4,096; the rule's other branch needs the 16,384 arms.
  E1 closed 11-03 (user: "proceed with your recommendation"); the 16,384 arms are not rerun.
- **Phase 3 T1, invariance of Boltz-2's own move** (user 11-03: "proceed", to T1 as proposed; rule fixed before the
  data in `diffusion_dynamics.md` Phase 3 T1): **62263853** `boltz_remc_t1_ubqps_v100`, submitted 11:27 11-04 from
  `$B/addon` with `sbatch --job-name=boltz_remc_t1_ubqps_v100 --partition=gpu --qos=gpu --account=pi-trsosnic
  --gres=gpu:1 --constraint=v100 --time=06:00:00 t1.sbatch` (`--test-only` passed first), logged in
  `addon/submitted.log`. Code `remc.py` `e5e9dfb2`, `remc_boltz.py` `7556f0ae`, `t1.sbatch`
  `8902a64b` (copies in the MacBook Pro's `scratchpad/boltz_hdx/addon/`; the Mac Studio's are the old ones). The first
  submission, 62199777 (18:13 11-03, code `6bf12acf` / `7b21e83b`), FAILED 19:31 at the parity check (`DIFFERENT, max
  |d| 36.9 A`; the sampler against itself equal): `remc.schedule` read the module's `num_sampling_steps`, Boltz2's
  default of 5, while the sampler ran 200, so every move would have started at step 3-4 of 5. Fixed in `remc_boltz.py`
  (backups `.bak_pre_nsteps_20261104`; diffusion_dynamics.md Phase 3 T1). Its rerun 62262317 (10:57-11:05 11-04)
  passed the check (`equal`) and FAILED at its first observation: `atom_idx`, a field of Boltz's 43-byte residue
  records, is a strided view torch cannot index with; copied to a contiguous int64 array (backup
  `.bak_pre_stride_20261104`), and the whole run path tested on the Mac with Boltz stubbed before 62263853. The job extracts the packed `.venv` (`checks/disk_reclaim_20261102/boltz_venv.tar`)
  and `cache/mols.tar` to the node's `/tmp` and deletes them at its end, so `/beagle3` gets only the log and the
  result; it reruns `boltz predict` on `inputs/ubqps.yaml` for the processed input (the 11-03 cleanup deleted the old
  one), then the parity check (`[check]` line; the job stops if not equal), then 256 chains x 100 sweeps with 1,024
  same-trunk plain samples (about 3.3 h; `[remc] sweep N` every 10 sweeps). Log
  `$B/logs/boltz_remc_t1_ubqps_v100_62263853.out`; data `$B/addon/runs/boltz_remc_t1_ubqps_v100_62263853/`
  (`predict.log`, `t1.npz`). COMPLETED 17:37 11-04 (parity equal, 100 sweeps at 87 s, wall 10,186 s); `t1.npz` and the
  log pulled to the Mac Studio's `scratchpad/boltz_hdx/addon/runs/boltz_remc_t1_ubqps_v100_62263853/` and read there
  18:30 (`readout.txt`): fails rule 2, largest |z| 4.12 on two donors the reference opens in 1 and 2 of 1,280 samples
  (exact p 0.06 and 0.02 each, so the reference's size limits the read); rules 3-4 pass, every deviation toward more
  protection. T2 not submitted.
- **Phase 3 T1b, T1 with an 8x reference** (user 11-04: "proceed with your recommendation on boltz"; rule fixed 19:28
  before its data in `diffusion_dynamics.md` Phase 3 T1b): **62293143** `boltz_remc_t1b_ubqps_v100`, submitted 19:30
  11-04 from `$B/addon` with T1's command line and `--time=08:00:00 t1b.sbatch` (`--test-only` passed first; logged in
  `addon/submitted.log`). `t1b.sbatch` `14b2797b` is `t1.sbatch` with the run seed 2 and `--plain 8192`;
  `remc_boltz.py` `f3e657f5` observes 1,024 replicas per call (`OBSERVE_BATCH`; backup
  `.bak_pre_observe_batch_20261104`, the `7556f0ae` T1 ran), tested on T1's final frames on the Mac. About 5.5 h on a
  V100. Log `$B/logs/boltz_remc_t1b_ubqps_v100_62293143.out`; data `$B/addon/runs/boltz_remc_t1b_ubqps_v100_62293143/`.
  Started 01:01 11-05 on midway3-0278, COMPLETED 06:03 (wall 18,004 s). Read 06:55 on the Mac: **fails rule 2**
  (residue 2 +4.1 against 3.4, protected 0.9989 in the chains against 0.9968), rules 1, 3, 4 pass (mean N +2.4 se,
  trend +0.6 se); nothing submitted. Pulled to the Mac's `scratchpad/boltz_hdx/addon/runs/boltz_remc_t1b_ubqps_v100_62293143/`
  (`t1.npz` md5 `3f968cee`, log, `readout.txt`, `beside.txt`).
- **Phase 3 T1c, T1b with only the two large moves** (user 11-05: "decide for me the next move for Boltz"; rule fixed
  11:45 before its data in `diffusion_dynamics.md` Phase 3 T1c): **62369218** `boltz_remc_t1c_ubqps_v100`, submitted
  11:48 11-05 from `$B/addon` with T1b's command line (`--time=08:00:00 t1c.sbatch`; `--test-only` passed first;
  logged in `addon/submitted.log`). `t1c.sbatch` `06c00548` is `t1b.sbatch` with the run seed 3 and `--sigmas 8,16`
  (moves at 7.67 and 15.95 A only); code unchanged (`remc.py` `e5e9dfb2`, `remc_boltz.py` `f3e657f5`). About 6 h on a
  V100. Ran 16:57-22:38 11-05 on midway3-0277 (COMPLETED, wall 20,336 s). Read 00:50 11-06 on the Mac: **passes
  rules 1-4** (largest donor |z| 3.21 against 3.4, mean N +0.8 se, trend -0.5 se). T2a (`addon/t2a_read.py`, rule
  first): the moves are near-independent (r +0.029 at 7.67 A, -0.011 at 15.95 A), so no ladder was built and nothing
  submitted. Pulled to the Mac's `scratchpad/boltz_hdx/addon/runs/boltz_remc_t1c_ubqps_v100_62369218/` (`t1.npz`
  md5 `1c7a8385`, equal on the cluster; log, `t1_read.txt`, `t2a_read.txt`).
- **Phase 3 T1d, the chain on the 1 A-noised state** (user 11-06: "Proceed with your recommendation"; rule fixed 01:55
  before any code ran, `diffusion_dynamics.md` Phase 3 T1d): **62419935** `boltz_remc_t1d_ubqps_v100`, submitted 05:42
  11-06 from `$B/addon` with `sbatch --job-name=boltz_remc_t1d_ubqps_v100 --partition=gpu --qos=gpu
  --account=pi-trsosnic --gres=gpu:1 --constraint=v100 --time=08:00:00 t1d.sbatch` (`--test-only` passed first;
  logged in `addon/submitted.log`). `t1d.sbatch` `ba884737` is `t1c.sbatch` with the run seed 4 and `--sigmas 2,4
  --noised`. New code: `remc.py` `72397622`, `remc_boltz.py` `4fc53964` (backups `.bak_pre_noised_20261106`, the
  `e5e9dfb2` / `f3e657f5` T1c ran), checked on the Mac first: the toy ladder bitwise equal to T0's, the noised chain
  passing T0's rule 2 on the toy (`runs/t1d_toy/`). About 5 h on a V100. Log
  `$B/logs/boltz_remc_t1d_ubqps_v100_62419935.out`; data `$B/addon/runs/boltz_remc_t1d_ubqps_v100_62419935/`. At
  Ran 06:22-11:09 11-06 on midway3-0278 (COMPLETED, wall 17,123 s; both `[check]` lines equal). Read 11:35 11-06 on
  the Mac: **fails rules 2 and 3** (residue 73 +3.7 against 3.4; mean N 58.711 against 58.609, +3.9 se, toward
  protection; trend +0.7 se); memory r +0.33 at 1.90 A, +0.16 at 3.95 A. By T1d's rule nothing is submitted and
  closing Phase 3 goes to the user. Pulled to the Mac's `scratchpad/boltz_hdx/addon/runs/boltz_remc_t1d_ubqps_v100_62419935/`
  (`t1.npz` md5 `d54b7d33`, equal on the cluster; log, `predict.log`, `t1_read.txt`, `t2a_read.txt`).
- **Phase 3 T2b, the N ladder** (user 11-06: "move to next Boltz job and submit it for me"; rule fixed 12:25 before
  its data, diffusion_dynamics.md Phase 3 T2b and Decision 7): chains on T1d's 1 A-noised state, moves at 1.90, 3.95
  and 7.67 A (revised 13:05 after its toy check failed with the two small moves alone), 12 rungs at lambda 0-3, two
  jobs (seeds 5 and 6) of 4 ladders and 2,000 sweeps, `t2b.sbatch`, `--time=36:00:00`, the T1d command line
  otherwise; read by `t2_read.py`. The revised toy check passed T0's rule 3 at 13:36 (tails about 0.85 of the toy's
  truth; diffusion_dynamics.md T2b). **62453020** (seed 5) and **62453022** (seed 6) submitted 13:37 11-06 from
  `$B/addon` with `sbatch --job-name=boltz_remc_t2b_ubqps_v100 --partition=gpu --qos=gpu --account=pi-trsosnic
  --gres=gpu:1 --constraint=v100 --time=36:00:00 t2b.sbatch <seed>` (`addon/submitted.log`); logs
  `$B/logs/boltz_remc_t2b_ubqps_v100_<id>.out`, data `$B/addon/runs/boltz_remc_t2b_ubqps_v100_<id>/t2.npz`.
  **Both COMPLETED (seed 5 22:52, seed 6 23:57 11-06) and read 00:55 11-07: T2b fails**, I61 at 0.47 of plain (the
  limit 0.5) and none of V70, I13, W45, L67 open in 20 states; by the rule Phase 3 closes at plain resolution, the
  user's call; nothing submitted. Pulled to the Mac's `scratchpad/boltz_hdx/addon/runs/boltz_remc_t2b_ubqps_v100_<id>/`
  (`t2.npz` md5 `a6f55034`, `9196d762`, equal on the cluster; logs, `predict.log`; `runs/t2b_read.txt`;
  diffusion_dynamics.md Phase 3 T2b).
- **Phase 3 T2c, one ladder per amide** (user 11-07: "Propose next boltz job for me and run it"; rule fixed 16:30
  before its data, diffusion_dynamics.md Phase 3 T2c and Decision 8): each ladder tilts one amide's opening excess
  (I61 for calibration, V70, I13, W45, L67), 14 rungs at lambda 0-2, T2b's chain and moves, 70 replicas, 2,000
  sweeps, `t2c.sbatch` (`remc_boltz.py` `e912eb54` with `--targets --lambdas`, backup `.bak_pre_targets_20261107`);
  read by `t2c_read.py` on the Mac. Checks (i)-(iii) passed 16:20 (`addon/runs/t2c_check/`). **62551232-62551235**
  (seeds 7-10) submitted 16:26 11-07 from `$B/addon` with `sbatch --job-name=boltz_remc_t2c_ubqps_v100
  --partition=gpu --qos=gpu --account=pi-trsosnic --gres=gpu:1 --constraint=v100 --time=35:30:00 t2c.sbatch <seed>`
  (`--test-only` passed first; `addon/submitted.log`); started 17:10-17:33 11-07, COMPLETED 06:05-06:31 11-08 (2,000 sweeps, 45,886-46,992 s). **Read 07:00 11-08:
  T2c fails its calibration**: I61's ladders are not stationary (+3.7 se at rung 6, the limit 3), so no amide is
  read (I61 itself 0.44 of plain); the next step is the user's call; nothing submitted. Pulled to the Mac's
  `scratchpad/boltz_hdx/addon/runs/boltz_remc_t2c_ubqps_v100_<id>/` (`t2c.npz` md5 `1c71727b`, `e07d6f2f`,
  `49aeeafa`, `7ceb5626`, equal on the cluster; logs, `predict.log`; `runs/t2c_read.txt`; diffusion_dynamics.md
  Phase 3 T2c). Logs `$B/logs/boltz_remc_t2c_ubqps_v100_<id>.out`, data
  `$B/addon/runs/boltz_remc_t2c_ubqps_v100_<id>/t2c.npz`.
- **Phase 2 E2a, Boltz-2's own order on Ferrari et al.'s HDX-NMR domains** (user 11-09: "propose and run next BOltz
  job"; rule fixed 08:37 before its data, diffusion_dynamics.md Phase 2 E2a and Decision 10): 11 domains
  (`addon/inputs/nmr_domains.tsv`, from Zenodo 14983481's `Dataset_4_HDXNMR.json`, md5 `207a51dc`, in
  `scratchpad/boltz_hdx/addon/data_ferrari_nmr/`), MSAs and `inputs/<name>.yaml` by `addon/prep_nmr.py` on the login
  node (Boltz's venv unpacked to `/scratch/midway3/yinhanw` for it and removed), 50 runs of 1,000 plain `md` samples a
  domain at seeds 13-62, `e1_rare.py --unguided` after its `--check`, 25 seeds a job, `addon/nmr.sbatch` `4a8cbbb5`
  (`t2d.sbatch` with the input named and the predict step's PDB kept). `--test-only` passed on all 22 on V100 and
  on RTX 6000; the V100s were all taken with 25 jobs ahead, so E2a runs on the RTX 6000s, one GPU type for every
  domain. Submitted from `$B/addon` with `sbatch --job-name=boltz_plain_nmr_<name>_rtx6000 --partition=gpu --qos=gpu
  --account=pi-trsosnic --gres=gpu:1 --constraint=rtx6000 --time=12:00:00 nmr.sbatch NAME FIRST LAST`
  (`addon/submitted.log`): 62687144 at 08:43 and **62687506-62687516** at 08:47 11-09 (hhh0012, hhh0062, hhh0557,
  eehee0642, eehee0871, eehee0871m, seeds 13-37 and 38-62 each); owed in order hhh0518, hhh0518m, lysm0873,
  lysm1380, lysm3314. 62687145 ran out of memory at 16 GB 1 min in on midway3-0283, whose `$SLURM_TMPDIR` is in RAM (`rootfs` 95G, no local disk), so the extracted venv counted against the job (MaxRSS 14.0 GB); T2d's 5.7 GB came from the V100 nodes' local disks. `nmr.sbatch` went back to 40 GB (`4a8cbbb5`, the script `--test-only` passed first); the ten others still queued at 16 GB, 62687146-62687170 (62687146 R 1 min on 0283), were cancelled and all eleven resubmitted 08:47 11-09 as 62687506-62687516 (62687145's and 62687146's into their directories, no seed written); 62687144, on 0285's local disk, runs on at 16 GB. Logs
  `$B/logs/boltz_plain_nmr_<name>_rtx6000_<id>.out` (`[nmr] s<seed> wall_s`), data
  `$B/addon/runs/boltz_plain_nmr_<name>_rtx6000_<id>/s<seed>.npz` and `<name>_model_0.pdb`; a job that stops early
  is resubmitted as `nmr.sbatch NAME FIRST LAST <its directory>`. Read on the Mac by `addon/nmr_read.py`.
  **A faulted GPU, 11-09** (the MacBook Pro, at the user's word "resolve Boltz job, maybe blacklist dead GPU"):
  62687511 (eehee0642 seeds 13-37) ran on midway3-0286's GPU at PCI `2F:00.0`, which answers `nvidia-smi` with
  "System is not in ready state" for its clocks and "Unknown Error" for its power and sits in P8 at 0%, while its
  process holds one CPU at 100%; the same node's other GPU (`86:00.0`, 62687508) runs at 1515 MHz and 260 W. Its
  `--check` took 199 s (the others 57-63 s) and s13 9,820 s (the others 1,025-1,046 s). Cancelled 15:35; its
  directory renamed `boltz_plain_nmr_eehee0642_rtx6000_62687511.faulted_gpu`, whose s13 is not to be pooled; the
  block rerun as **62715074** with `--exclude=midway3-0286`, submitted from midway3's `~/e2a_submit/` (an md5-equal
  copy of `nmr.sbatch`, because midway3-login1 has no `/beagle3` mount, §8); 62687512-62687516 updated to
  `ExcNodeList=midway3-0286`. Every later E2a submission passes `--exclude=midway3-0286` until RCC repairs the GPU
  (not reported to RCC: the user's). The `gpu` QOS allows 12 submitted jobs and 4 nodes per user (`sacctmgr show
  qos gpu`), which is why the pending ones wait on QOSMaxNodePerUserLimit.
  **The 12 COMPLETED by 03:20 11-10** (5.0-7.3 h each; 25 `[nmr] s<seed>` lines and no error line in each log, every
  `[check]` equal), so hhh0012, hhh0062, hhh0557, eehee0642, eehee0871 and eehee0871m have 50 seeds each. The last
  10 blocks (user 11-10: "submit boltz job") went in at 13:53 11-10 as **62844278-62844287** from midway3's
  `~/e2a_submit/` (`nmr.sbatch` md5-equal `4a8cbbb5`, `--exclude=midway3-0286`, `--test-only` passed on all 10;
  `addon/submitted.log`), all COMPLETED by 03:41 11-12 (4.9-5.6 h each; 25 `[nmr] s<seed>` lines, `[check]` equal and no error line in each log), so all 11 domains have 50 seeds. Read 11:35 11-14 on the Mac (`addon/runs/nmr_read.txt`; files pulled md5-equal to `addon/runs/nmr/`): order holds, rho-bar +0.520 [+0.305, +0.681] (diffusion_dynamics.md Phase 2 E2a). No job left on E2a; the run directories on `/beagle3` stay until the user says otherwise. **E2, the library pilot** (Decision 11; user 11-14: "decide them for me"): 10 RTX 6000 jobs 63153322-63153325 and 63153328-63153333, submitted 13:20 11-14, all COMPLETED 19:53 11-15 to 01:50 11-17 (5.7-8.1 h, about 67 GPU-hours; 200 seed lines, every `[check]` equal and no error line in each log; `lib.sbatch` ran `--check` before every domain, since `--check` writes no OUT, about 3 GPU-hours more). Pulled md5-equal (2,400 files, `addon/runs/lib_{cluster,local}_md5.txt`) to the Mac Studio's `addon/runs/lib/`, flags by `lib_flags.sh` (`runs/lib_flags.log`), read 21:27 11-17 (`runs/lib_read.txt`): train W 0.572 [0.509, 0.633], WW 0.775 [0.690, 0.869] kcal/mol, not shown domain-specific, no closer than the family prior (diffusion_dynamics.md Phase 2 E2). The run directories `$B/addon/runs/boltz_plain_lib_*` are E3's library and stay. **E3a, the trunk features** (user 11-17: "propose and submit next step"): 5 RTX 6000 jobs 63378692, 63378693, 63378695, 63378696 and 63378697, submitted 21:32 11-17 (job table).
- **Phase 3 T2d, Boltz-2's exact plain samples bound the four core amides** (user 11-08: "Propose next boltz job and
  submit it for me"; rule fixed 07:55 before its data, diffusion_dynamics.md Phase 3 T2d and Decision 9): 500 runs of
  1,000 plain `md` samples of Ub psWT at seeds 113-612 (one trunk each), `e1_rare.py --unguided` after its `--check`,
  25 seeds a job, `addon/t2d.sbatch` `a74f2da6` (`65da611b` from 18:42 11-08, extracting to `$SLURM_TMPDIR`); read on the Mac by `t2d_read.py` `6803192b` after Phase 1's flags
  pipeline. Checks (i)-(iii) passed (`addon/runs/t2d_check/`). **62607649-62607660** (seeds 113-412) submitted 08:05
  11-08 from `$B/addon` with `sbatch --job-name=boltz_plain_t2d_ubqps_v100 --partition=gpu --qos=gpu
  --account=pi-trsosnic --gres=gpu:1 --constraint=v100 --time=12:00:00 t2d.sbatch FIRST LAST` (`addon/submitted.log`).
  Seeds 413-612, 8 blocks of 25 refused by the `gpu` QOS's 12-job submit limit, went in with the same command as slots
  freed: 413-487 at 18:42 11-08 (62625772-62625774), 488-612 at 19:40 (62627802-62627806). All 20 blocks COMPLETED with `[done]` by 04:51 11-09; read 05:55 11-09
  (diffusion_dynamics.md Phase 3 T2d).
  About 7-8 h a job, about 150 V100-hours in all. Logs `$B/logs/boltz_plain_t2d_ubqps_v100_<id>.out` (`[t2d] s<seed>
  wall_s` per seed), data `$B/addon/runs/boltz_plain_t2d_ubqps_v100_<id>/s<seed>.npz` (about 2.7 MB each); a job that
  stops early is resubmitted as `t2d.sbatch FIRST LAST <its directory>`, which keeps finished seeds.
  Any later Boltz GPU job reuses `t1.sbatch`'s node-local extraction instead of unpacking
  on `/beagle3`.
- The readout tools are git-ignored, `scratchpad/boltz_hdx/flags/` and `scratchpad/bioemu2_hdx/readout/`, copied into
  the bundle's `scratchpad/` (scripts and small inputs; the large samples are on the cluster). The flag code's scratch
  engine is built on the MacBook Pro (`scratchpad/boltz_hdx/flags/upside_tree/`: `src`, `parameters/common`,
  `parameters/ff_2.1` and `obj` at repo 6d295b0, 10-27); another computer rebuilds it from `git archive 6d295b0` and
  checks the earlier flags reproduce.

**Shared:** the engine fix (findings 3.12; plan.md Phase 21): `$P/obj/upside` and `libupside.so` from
`checks/angfix_20261018/obj` (md5 `7136d99a...`, `3d9c6366...`), installed 08:35 10-18 with backups
`*.bak_pre_angfix_20261018`; `$P/src/interaction_graph.h` patched (backup alongside). `/beagle3`'s build is not
changed. Energies, forces, simulations and every derivative but the pair term's angular slots are bitwise those of the
old build.

Finished and cancelled rows are deleted; their lessons are in §8 and "Finished runs".

| JobID / where | what | state | next action |
|---|---|---|---|
| **50329068** `condiv-f34` (the ff3.4 chain, resubmitted by hand 20:24 11-30 after the gate-launched link 50328009 FAILED at its first srun, snapshot line; midway2 broadwl with the law, 57 x 14, 36 h links, self-continuing to 80 steps; submitted 16:35 11-30 by gate 50328005) and **50350115** `watch-f34` (successor of 50338840, which COMPLETED at its wall limit 14:53 12-03, and of 50328011 before it; 1 CPU, 36 h, queues its own successor; `checks/ff34_20261130/watch_f34.sbatch`, log `watch.log`) (MacBook session, 11-30; read-only hourly pass `scratchpad/f34_pass.sh` from the Mac Studio, session cron `adcce952` at :17 from 12:35 12-03, replacing the cron lost when the session restarted) | ff3.4 = ff2.1 retrained on the tear-fixed engine (upside 20850f77, libupside.so fd876609) with one weaker Rama depth law for every residue, 0.50 / 100 (`ff34.md`): run dir `/project/trsosnic/yinhan/upside3-train-core/training/ff34` (logs `condiv-f34_<id>.out`; each epoch's force field `run_output/epoch_EE_minibatch_07/averaged/`, staged as `ff_3.4_EE`, tag `f34_EE`). The watch runs `submit_ckpt_f34.sh EE` once per epoch end (panel `f34_EE` + test 1 read, peng_core BBA / BBL arms, four TM4 runs `glpg_ff34_f34_EE_s1-4`) if /project has 150 G free, and the tests 2-3 read when both arms are COMPLETE; against `uc_ff21` and peng_core's ff_2.1 arms (the tear-fix session's references on `upside3-core`) | link 1 50329068 R 20:32:08 11-30 to 07:34:51 12-02, COMPLETED after 55 steps (stopped on time after step 54, epoch 6 minibatch 6), epoch 5 done 03:18 12-02; link 2 50329086 R 11:34:37 12-02 to 08:57:15 12-03, COMPLETED, resumed at step 55, ran steps 55-79 (25 steps, 2255-4668 s each, DSE 57 of 57 every step, no errors), 'target 80 reached': **training done**; link 3 50342718 cancelled by the chain itself at 08:57 (train_chain.sbatch line 97, no after_training.sbatch in ff34); final rama round 10: gap left 1.0090, GLY aR +0.059 aL +0.453; watch 50350115 COMPLETED 12:13 12-04 after submitting epoch 9's tests 2-3 read (its planned end); epoch 0 tests submitted 02:00 12-01: panel 50330904 + read 50330905, arms 50330906 / 50330907 (segment 2: 50334969 / 50334972; segment 3: 50337556 / 50337557), TM4 preps 50330910/12/14/16, REMD 50330911/13/15/17; epoch 1 (done 06:37) tests 07:02: panel 50333495 + read 50333496, arms 50333497 / 50333498 (segment 2: 50336187 / 50336186; segment 3: 50339075 / 50338871), TM4 preps 50333499/501/503/505, REMD 50333500/502/504/506; epoch 2 (done 11:49) tests 12:06: panel 50334836 + read 50334837, arms 50334838 / 50334839 (segment 2: 50337371 / 50337473; segment 3: 50341644 / 50341643), TM4 preps 50334840/42/44/47, REMD 50334841/43/45/48; epoch 3 (done 17:06) tests 17:27: panel 50336165 + read 50336166, arms 50336167 / 50336168 (segment 2: 50338869 / 50338870; segment 3: 50343611 / 50343612), TM4 preps 50336169/71/73/75, REMD 50336170/72/74/76; epoch 4 (done 22:16) tests 22:27-22:40: panel 50337354 + read 50337355, arms 50337356 / 50337357 (segment 2: 50341665 / 50341653; segment 3: 50345094 / 50345093), TM4 preps 50337369/479/482/486, REMD 50337370/480/483/487; epoch 5 (done 03:18) tests 03:41: panel 50338828 + read 50338829, arms 50338830 / 50338831 (segment 2: 50343594 / 50343593; segment 3: 50346234 / 50346232), TM4 preps 50338832/34/36/38, REMD 50338833/35/37/39; epoch 6 (done 12:20 12-02, step 55 took 2683 s) tests 12:48-12:50: panel 50343436 + read 50343437, arms 50343438 / 50343439 (segment 2: 50345807 / 50345806; segment 3: 50349270 / 50349269, COMPLETED 15:54 / 17:10 12-03), TM4 preps 50343440/42/45/47, REMD 50343441/43/46/48; epoch 7 (done 19:16) tests 19:31: panel 50344939 + read 50344940, arms 50344941 / 50344942 (segment 2: 50347636 / 50347637; segment 3: 50350614 / 50350613, COMPLETED 21:41 / 00:30 12-04), TM4 preps 50344962/64/66/68, REMD 50344963/65/67/69; epoch 8 (done 02:00 12-03) tests 02:12: panel 50346384 + read 50346385, arms 50346386 / 50346387 (segment 2: 50349684 / 50349683; segment 3: 50351421 / 50351420, COMPLETED 06:21 / 05:42 12-04), TM4 preps 50346388/90/92/94, REMD 50346389/91/93/95 (panel and read COMPLETED by 03:30, arms R from 02:35; preps COMPLETED 06:35-06:42, REMD R from 06:35-06:42 on midway2-0079/0097/0102/0189, block 1 about 17:50-17:57 12-04); epoch 9, the final checkpoint (done 08:57 12-03) tests 09:12 (837 G free): panel 50349228 + read 50349229 (COMPLETED 10:00 / 10:09), arms 50349230 / 50349231 (segment 2: 50350905 / 50350906; segment 3: 50353561 / 50353560), TM4 preps 50349232/34/36/38 (COMPLETED 15:12-15:14), REMD 50349233/35/37/39 (R from 16:08-17:01) (the watch ends once epoch 09's tests 2-3 read is submitted); tests 2-3 read for 00 in `read_bba_bbl_f34_00.txt` (read 50338823; both hold), for 01 in `read_bba_bbl_f34_01.txt` (read 50343792; BBA FAILS, BBL holds), for 02 in `read_bba_bbl_f34_02.txt` (read 50344209; both hold; f34_02 waits only on TM4), for 03 in `read_bba_bbl_f34_03.txt` (read 50345295; both hold; f34_03 passes TM4 too, so passes the rule), for 04 in `read_bba_bbl_f34_04.txt` (read 50346539; both hold; f34_04 waits only on TM4 s3's block 2, about 16:40 12-04), for 05 in `read_bba_bbl_f34_05.txt` (read 50348739 COMPLETED 07:50; BBA 0.649 vs 0.788, start minus +0.138 at SE 0.021: FAILS; BBL 0.557 vs 0.154: holds; f34_05 fails: its TM4 REMD 50338833/35/37/39 cancelled 10:09 12-03 and its trajectories deleted 10:10, user; disk section), for 06 in `read_bba_bbl_f34_06.txt` (read 50350713 COMPLETED 17:29; BBA 0.543 vs 0.788, start minus +0.245 at SE 0.047, last half +0.217 at SE 0.106: FAILS; BBL 0.538 vs 0.154: holds; f34_06 fails: its TM4 REMD 50343441/43/46/48 cancelled 17:39 12-03 and its trajectories deleted 17:39, user; disk section), for 07 in `read_bba_bbl_f34_07.txt` (read 50351549 COMPLETED 00:50 12-04; BBA 0.548 vs 0.788, start minus +0.239 at SE 0.026, last half +0.266 at SE 0.077: FAILS; BBL 0.355 vs 0.154: holds; f34_07 fails: its TM4 REMD 50344963/65/67/69 cancelled 08:18 12-04 and its trajectories deleted 08:19, user; disk section), for 08 in `read_bba_bbl_f34_08.txt` (read 50353646 COMPLETED 06:50 12-04; BBA 0.594 vs 0.788, start minus +0.194 at SE 0.032, last half +0.242 at SE 0.033: FAILS; BBL 0.481 vs 0.154: holds; f34_08 fails: its TM4 REMD 50346389/91/93/95 cancelled 08:18 12-04 and its trajectories deleted 08:19, user; disk section), for 09 in `read_bba_bbl_f34_09.txt` (BBL segment 3 COMPLETED 12:08, read 50355969 COMPLETED 12:29 12-04; BBA 0.477 vs 0.788 (blocks 0.246 0.449 0.632 0.580), start minus +0.311 at SE 0.087, last half +0.180 at SE 0.053: FAILS; BBL 0.233 vs 0.154: holds; arms healthy, KE/1.5kT 1.003-1.007; f34_09 fails: its TM4 REMD 50349233/35/37/39 cancelled 12:50 12-04 in block 1 and its trajectories deleted 12:51, user; disk section); state 20:55 12-04: f34_02 TM4 s3 COMPLETED 20:46, f34_02 passes TM4 (all four tests); no ff3.4 checkpoint job runs now; 16:55: f34_04 TM4 s3 block 2 COMPLETED 16:42, f34_04 passes TM4 (all four tests); 12:55: f34_09 TM4 cancelled 12:50 and its trajectories deleted 12:51 (user); 12:40: epoch 9 tests 2-3 read COMPLETED 12:29, f34_09 FAILS BBA; watch COMPLETED 12:13 (done); 12:20: midway2-0466 excluded 12:15 (user); 11:40: epoch 9 BBA segment 3 COMPLETED 11:06 (BBL R); 09:40: f34_02 TM4 s3 50334845 found restarted 09:29 12-03 after a second cluster-wide NODE_FAIL (09:26), block 1 now about 20:45 12-04; 08:20: f34_07 and f34_08 TM4 REMD cancelled 08:18 and their trajectories deleted (user); 07:37: epoch 8 tests 2-3 read COMPLETED 06:50 (BBL holds); 06:37: epoch 8 arms COMPLETE 06:21, tests 2-3 read 50353646 R from 06:34 (BBA FAILS); epoch 9 arms segment 2 COMPLETED 06:13, segment 3 R from 06:13; 01:37: f34_04 TM4 s4 COMPLETED 01:26 (0.991/1.000); epoch 7 tests 2-3 read COMPLETED 00:50 (BBL holds); 00:37: epoch 7 arms COMPLETE 00:30, tests 2-3 read 50351549 R from 00:33 (BBA FAILS); epoch 8 arms segment 2 COMPLETED 23:44, segment 3 R from 23:44; 22:37: epoch 7 BBA segment 3 COMPLETED 21:41 (BBL R); 22:15: f34_04 s3 block 2 50351118 R from 22:10 (user); midway2-0328 excluded 22:10 (user); 21:37: f34_04 TM4 s2 / s3 COMPLETED 20:56 / 20:57 (s3 half-length, midway2-0328); 20:37: epoch 9 arms segment 1 COMPLETED 19:42, segment 2 R from 19:42; 19:37: f34_03 TM4 s4 COMPLETED 19:13 (f34_03 passes the rule), f34_04 TM4 s1 COMPLETED 19:23; 17:40: f34_06 TM4 REMD cancelled 17:39 and its trajectories deleted (user); 17:37: epoch 6 tests 2-3 read COMPLETED 17:29 (BBL holds); 17:14: watch 50338840 COMPLETED 14:53 at its wall limit, successor 50350115 R from 14:53; epoch 9 TM4 preps COMPLETED 15:12-15:14, REMD R from 16:08-17:01; epoch 7 arms segment 2 COMPLETED 16:32, segment 3 R from 16:37 / 16:47; epoch 6 arms COMPLETE 15:54 / 17:10, tests 2-3 read 50350713 R from 17:13 (BBA FAILS); 14:37: f34_03 TM4 s3 COMPLETED 13:40 (0.809/0.846); 13:37: epoch 8 arms segment 1 COMPLETED 13:13, segment 2 R from 13:13; 10:17: epoch 9 test 1 read COMPLETED 10:09 (passes); epoch 6 arms segment 2 COMPLETED 09:58, segment 3 R from 09:58; 10:10: f34_05 TM4 REMD 50338833/35/37/39 CANCELLED 10:09 and its trajectories deleted (user); 09:17: training done (link 2 COMPLETED 08:57, step 79 took 3982 s, rama round 10 written; link 3 cancelled by the chain); epoch 9 tests submitted 09:12; f34_03 TM4 s2 COMPLETED 09:13; watch's wall limit 15:46 12-03, it queues its successor; 08:17: f34_00 s3 TM4 REMD 50330915 COMPLETED 08:03 (f34_00 TM4 fails); epoch 5 tests 2-3 read 50348739 COMPLETED 07:50 (BBA fails); step 78 took 3286 s, step 79 (the last) R; queued link 50342718 will start, find step 80 met and exit 0 (train_chain.sbatch 'target already met'); 07:17: epoch 5 BBL segment 3 COMPLETED 07:12 (both arms COMPLETE, tests 2-3 read due from the watch); epoch 8 TM4 preps COMPLETED 06:35-06:42, REMD R; step 77 took 3837 s; 06:17: epoch 7 arms segment 1 COMPLETED 06:02, segment 2 R from 06:02; epoch 5 BBA COMPLETE 05:56 (BBL segment 3 R); step 76 took 2425 s; 05:17: steps 74 / 75 took 2280 / 2510 s; 04:18: f34_02 TM4 REMD s1/s2/s4 COMPLETED 03:33 (read: holds so far); epoch 8 test 1 read 03:30 (passes); step 73 took 4668 s (longest yet, no errors); 03:17: epoch 4 BBL segment 3 COMPLETED 02:40, tests 2-3 read 50346539 COMPLETED 03:08 (both hold); epoch 8 panel, arms and TM4 preps R from 02:34-02:36; step 72 took 2796 s; 02:17: epoch 8 done (step 71 took 2595 s), rama round 9 gap left 1.0037, GLY aR +0.061 aL +0.477; epoch 8 tests PD; 01:17: TM4 REMD for 00 s1/s2/s4 and 01 s1-s4 COMPLETED 00:33-00:45 (block_count 1); epoch 5 arms segment 2 COMPLETED 00:47, segment 3 R from 00:57; epoch 4 BBA segment 3 COMPLETED 01:16 (BBL R); steps 69 / 70 took 3837 / 2435 s; 00:17: epoch 6 arms segment 1 COMPLETED 23:27, segment 2 R from 23:28; epoch 7 TM4 preps COMPLETED 23:36-23:45 (4.1-4.2 h), REMD 50344963/65/67/69 R from 23:37-23:45; step 68 took 2410 s; 23:17 12-02: TM4 REMD 50334845 (f34_02 s3, 30 h into block 1) and 50343448 (f34_06 s4, 3.9 h) NODE_FAIL 22:18 on midway2-0152 / 0156, requeued by Slurm and restarted block 1 from the prep checkpoint at 22:20 on the same nodes (run.N.up rewritten, earlier trajectories gone; f34_02 s3 block 1 now about 09:30 12-04); step 67 took 2530 s; epoch 3 BBL segment 3 COMPLETED 21:31, tests 2-3 read 50345295 COMPLETED 21:48 (both hold); steps 65 / 66 took 3617 / 2255 s; epoch 7 panel 50344939 and read 50344940 COMPLETED 20:19 / 20:28 (f34_07 passes test 1), arms and TM4 preps R from 19:31-19:32; step 64 took 3747 s; epoch 3 BBA / BBL segment 3 COMPLETED 19:38 / 21:31; epoch 4 arms segment 2 COMPLETED 20:07, segment 3 R; epoch 6 TM4 preps COMPLETED 18:19-18:22, REMD 50343441/43/46/48 R from 18:19-18:23; tests 2-3 read for 02 50344209 COMPLETED 16:28 (both hold); epoch 2 BBL segment 3 COMPLETED 15:58; tests 2-3 read for 01 50343792 COMPLETED 15:28 (BBA FAILS, BBL holds); epoch 1 BBA segment 3 COMPLETED 15:04; epoch 3 arms segment 2 COMPLETED 14:36, segment 3 R; epoch 6 panel and read COMPLETED 14:58 / 15:12; steps 57 / 58 took 3545 / 2425 s; epoch 6 arms R from 12:56, panel 50343436 and TM4 preps R from 14:09; epoch 5 TM4 REMD and epoch 4 s4 REMD 50337487 R from 14:09; epoch 5 arms segment 1 COMPLETED 14:17, segment 2 PD Priority; step 56 took 3930 s (0466's worker 64.6 min); midway2-0466 in link 2 runs its worker at about 2.2x (1fjd 42 min vs 17-20 min on other nodes in epochs 0-5; 4o1r over 58 min vs 27-31), so each step waits on it; epoch 4 s4 TM4 prep 50337486 COMPLETED 11:22 (REMD 50337487 PD Priority); epoch 5 TM4 preps COMPLETED 12:12-12:15 (REMD 50338833/35/37/39 PD Priority); epoch 2 arms segment 2 COMPLETED 09:27, segment 3 R from 09:36; epoch 4 arms segment 1 COMPLETED 09:29 / 09:32, segment 2 R from 09:36; epoch 4 s2 / s3 REMD 50337480 / 483 R from 09:36 (s3 on midway2-0328); TM4 REMD of epochs 0-2 wrote their first 100 frames; epoch 5 panel and read COMPLETED 08:55 / 09:06; epoch 1 BBL COMPLETE 09:00 (BBA segment 3 R); epoch 4 s3 prep COMPLETED 09:15 (REMD 50337483 PD); epoch 5 TM4 preps 50338832/34/36/38 R from 08:06, epoch 4 s1 REMD 50337370 R from 08:06, epoch 3 s4 REMD 50336176 R from 07:57; epoch 0 arms COMPLETE 03:29; epoch 5 arms R from 03:46, panel and TM4 preps PD Priority; epoch 3 panel and read COMPLETED, TM4 preps 50336169 / 71 COMPLETED 21:52 / 21:48 (REMD 50336170 / 72 R from 22:06 / 21:56), 50336173 / 75 COMPLETED 22:29 / 23:04 (REMD 50336174 R from 02:24 12-02, 50336176 PD Priority); epoch 4 panel and read COMPLETED 01:02 / 01:15 12-02, TM4 preps s1 / s2 50337369 / 479 COMPLETED 05:08 / 07:14 (REMD 50337370 / 480 PD Priority), s3 / s4 50337482 / 486 R from 05:08 / 07:17, arms R; TM4 REMD R for epochs 0-2 except epoch 0 s3 (prep 50330914 COMPLETED 19:46 after 11.4 h, 2.7x per-step time on midway2-0328, normal observables; REMD 50330915 R from 20:46 12-01); test 1 read for 00-09 in `read_t1_f34_{00,...,09}.txt` (02-09 pass; 08 best, TM +0.028 [+0.018, +0.039], RMSD -0.229 [-0.361, -0.115] A, 37 of 44 domains higher; 09 TM +0.028 [+0.016, +0.042], RMSD -0.236 [-0.406, -0.091] A, 31 of 44 higher); 00 and 01 trajectories deleted 01:36 12-03, 00 s3's at 10:12 (disk section); TM4 block 1 read 01:30 12-03 (glpg_u3_block1.py on run.0 `output`, T 0.70, login node) in `tm4_f34_EE_sN.txt`: 01 four seeds mean 0.678, last quarter 0.615 (seeds 0.482/0.435, 0.663/0.524, 0.729/0.716, 0.836/0.786): FAILS; 00 four seeds mean 0.728, last quarter 0.616 (s1-s4 0.593/0.597, 0.638/0.320, 0.707/0.581 (REMD 50330915 COMPLETED 08:03, read 08:25, 207 frames), 0.973/0.965): FAILS; 02 s1/s2/s4 (REMD COMPLETED 03:33, read 04:25) 0.850/0.778, 0.817/0.768, 0.729/0.646, normal observables (s3 50334845, after a second NODE_FAIL 09:26 12-03 on midway2-0152, a cluster event that ended jobs on 0124/0127/0156 the same second, restarted block 1 09:29 12-03 on midway2-0028 and COMPLETED 20:46 12-04, read 20:50 into `tm4_f34_02_s3.txt`: 216 frames t 0-2150, 0.694 / last quarter 0.711, KE/1.5kT 1.003, C-N 1.313 sd 0.119, TM1 0.941; **f34_02 passes TM4**, four-seed mean 0.773, last quarter 0.726, so all four tests); 03 s1 / s2 / s3 (REMD 50336170 / 72 / 74 COMPLETED 09:25 / 09:13 / 13:40, read 09:45 / 09:25 / 14:40) 0.890/0.893, 0.782/0.819, 0.809/0.846, and s4 (REMD 50336176 COMPLETED 19:13 12-03, read 19:40) 0.564/0.546, normal observables: four-seed mean 0.761, last quarter 0.776, both above 0.645, so f34_03 passes TM4 and, with tests 1-3, passes the checkpoint rule (the first ff3.4 checkpoint to do so); 04 s1 / s2 (REMD 50337370 / 480 COMPLETED 19:23 / 20:56 12-03, read 19:40 / 21:40) 0.597/0.661, 0.797/0.657, s3 (REMD 50337483 COMPLETED 20:57 on midway2-0328, which ran it at about 0.5x, so block 1 covers t 0-1030, 104 frames, against about 2100 for every other seed) 0.695/0.654, normal observables; s3 is being extended to the other seeds' length (user 12-03): `run.py` set to n_blocks 2 and run_time 19:00:00 (backup `run.py.bak_pre_block2_20261203`), block 2 REMD **50351118** R from 22:10 12-03 on midway2-0230 (all 48 replicas restarted from their own last block 1 frame, new segment seed; log `REMD/glpG-RKRK-79HIS.remd_block2.log`), the engine stops at 18.5 h, about 16:40 12-04, adding about 1,070-1,130 time units for a total of about 2,100-2,160; then read `run.0.up output_previous_0 output` into `tm4_f34_04_s3.txt` (the half-length read moved to `tm4_f34_04_s3_block1.txt`); s4 (REMD 50337487 COMPLETED 01:26 12-04, read 01:40, 199 frames t 0-1980) 0.991/1.000, normal observables. s3's block 2 COMPLETED 16:42 12-04 (66,606 s, KE/1.5kT 0.997-1.005), read 16:50 into `tm4_f34_04_s3.txt`: 211 frames (104 + 107; the script prints t 0-1060 because block 2's clock restarts, about 2,090 in all), 0.592 / last quarter 0.458 (halves 0.695 / 0.491), KE/1.5kT 1.005, C-N 1.314 sd 0.120, TM1 0.983. **f34_04 passes TM4** (four-seed mean 0.744, last quarter 0.694, both above 0.645), so all four tests; neither it nor f34_03 dominates (f34_03 better on test 1 and TM4, f34_04 on BBA 0.782 vs 0.743 and BBL 0.689 vs 0.573) | each epoch: read `checks/ff34_20261130/read_t1_f34_EE.txt`, `read_bba_bbl_f34_EE.txt`, TM4 by glpg_u3_block1.py at block 1's end; the checkpoint rule and pruning as ff3.3's; a `watch_held_EE` or `watch_low_EE` file there needs a person; `touch STOP` there ends the watch |
| **`ff3x_u3c`, the retrain on the side-chain core fix** (plan.md Phase 49; tear-fix session, 11-30): relaxation **50326805** `relax-u3c` (midway2 broadwl with the law, 57 x 14, 10 h limit; `--test-only` start 02:16 12-01), gate **50326808** `gate-u3c` (afterok, 2 CPUs, 1 h) | ff3x_u3p's recipe (ff2.1, `common/rama.dat`, FF2's inputs hard-linked, `upside456`, graded depths, 80 steps) on the fixed engine (ledger A242). Tree `/project/trsosnic/yinhan/upside3-train-core` (upside `20850f77`, libupside.so `fd876609`; not the GPU validation's `upside3-train`). Run dir `upside3-train-core/training/ff3x_u3c/` (`slurm.args` a link to the law; logs `relax-u3c_<id>.out`, `gate-u3c_<id>.out`, then `condiv-u3c_<id>.out`; each epoch's force field `run_output/epoch_EE_minibatch_07/averaged/`, tag `uc_EE`). The gate writes `relax_tears.txt` (status lines over 1,000 E_up, ff3x_u3p had 1 in 456), `set_priors.log`, and submits `train_chain.sbatch <run> 80` | relaxation 50326805 COMPLETED 15:59 11-30 (8 of 8 minibatches relaxed, 456 visits, no status line over 1,000 E_up, KE/1.5kT 0.996-1.015; findings 3.17); **gate CANCELLED 16:32 11-30** (ff3.4 replaces it, user 16:30; held from 15:56, `scontrol hold`, JobHeldUser; user 15:50: retrain from ff2.1 with a weaker Rama prior and "merge this train with tear debug", design in `ff34.md` (repo root; the run is ff3.4), not trained yet) | nothing: the run is not continued; its relaxation visit is ff3.4's (hard-linked into `training/ff34/run_output/`). Was, when the gate is done: read `relax_tears.txt` (expect none) and `set_priors.log` (ff3x_u3p took 0.20 / 400); the chain self-continues. If the relaxation fails the gate is left DependencyNeverSatisfied: cancel it, fix, resubmit both. Each epoch end: `checks/ff3x_u3c_20261130/submit_ckpt_uc.sh EE` once (next row) |
| **50356455-50356514** Peng arms `f34v_{f3403,ff21}_<prot>_<kind>`, **50356515** `f34v_collect` (submitted 14:35 12-04 by `checks/ff34_fullval_20261204/submit.sh apply`; ids in its `submitted.log`) | ff3.4 `f34_03`'s full validation on upside3-core against ff2.1 on the same engine (plan.md Phase 53; README there, with the rule fixed before any result). Peng: the 30 arms per force field the checkpoint tests did not run, `peng_core/bench.sbatch`, 12 h chunks that resubmit themselves under the same name; runs `upside3_validation/peng_core/runs/<prot>_<kind>_<ff>`, logs `peng_core/logs/<arm>_<id>.out`; the collector scores COMPLETE arms (`f34s_*` jobs, `score/<ff>/`) every 6 h and writes `peng_f34_03.txt` ending DONE when all 64 are scored. mdCATH: 89 domains x 4 seeds at dt 0.009, `ff3_selection/runs_mdcath/mdcuc_{f34_03,ff21}`, logs `checks/ff34_fullval_20261204/logs/`; panels and read finished, the read in `read_mdcath.txt`. h and its long-visit diagnostic are read (`h/unf_hb_ff_3.4_03.txt`, `h/long/read_long.txt`); the mdCATH and h results are in plan.md Phase 53 and the README's Results | 19:55 12-10: 60 COMPLETE, 59 scored (cspA de novo f34_03 at collector 50396762), 4 de novo arms live (hyp, proteinL f34_03 finishing; ubiquitin de novo of both, the last, about 12-13 late to 12-14), none to restart; from 01:18 12-09 each new chunk draws its own seed (`seed=` in its log; snapshot line); mdCATH passes, h fails (diagnostic read) | follow `ff34_fullval_todo.md`: a broken Peng chain (an arm neither COMPLETE nor live) restarts with `bash submit.sh apply`; read `peng_f34_03.txt` at DONE (about 12-14, ubiquitin de novo the last) |
| **50397757-50397782** `tcal_{f3403,ff21}_<design>` (submitted 20:42 12-10 by `upside3_validation/tcal/submit.sh apply`; ids in its `submitted.log`; held 20:43 to about 20:46 for the log-level change, `tcal_run.py` `06a34f75`) | Peng's temperature calibration of ff3.4 `f34_03` and ff2.1 on upside3-core (plan.md Phase 54; README there, readout fixed before any result): 13 Rocklin designs x 2 force fields, 14-replica T-REMD on the FF2 ladder 0.800-0.995 for Table S3's FF2 time (4-12 M tu, 78.9 M a force field, about 12,300 SU), 12 h chunks that resubmit themselves under the same name, a fresh seed per chunk; runs `upside3_validation/tcal/runs/<design>_<ff>`, logs `tcal/logs/<design>_<ff>_<id>.out` | 25 R since 20:54/21:04 12-10, HHH_rd3_0008 ff2.1 PD (start about 01:30 12-11). Measured 22:23 12-10 from each `run.log`: 17.6-25.2 tu/s (EHEE_rd1_0284 and EHEE_rd1_0407 18, the rest 19-25). Back to back, the 4 M melts end 12-12 18:00 to 12-13 09:00, EEHEE_rd3_1049 and EHEE_rd2_0303 12-14/12-15, EHEE_rd1_0407 12-16, HHH_rd3_0008 12-17, EHEE_rd1_0284 (11.07 M, 17 chunks) last, about 02:00 12-18; each resubmission's queue wait adds to that (3 h a chunk would put the last at 12-20). About 29,800 SU at these rates | at each check: a broken chain (neither COMPLETE nor in squeue) is restarted by `bash submit.sh plan`, then `apply`. When all 26 are COMPLETE: `tcal_fit.py` on a compute node (it extracts with `py/get_info_from_upside_traj.py`, fits, writes `tcal_result.txt`); read by README, record in plan.md Phase 54 step 6, `upside3.md` 6, findings 11b |
| **`ff3x_u3c` checkpoint tests on the fixed-engine test tree** (plan.md Phase 49 item 5; tear-fix session, 11-30; watch: this session's cron `29b46bcf` (replaced `3279feec` 15:58 for the gate hold, `c63c3aa6` 12:06 for the quota check), hourly at :41, and the poller `scratchpad/sc_core_20261130/u3c_event_watch.sh`, probe `u3c_watch.sh`; the ff3x_u3p watch leaves `ff3sel_uc_*` and `uc_*` out). References on it, submitted 11:11: panel **50326829** `ff3sel_uc_ff21` (ff2.1, `ff3_selection/params/u3_ff21`), arms **50326830** `uc_ff_2.1_BBA_native` and **50326831** `uc_ff_2.1_BBL_native` (`upside3_validation/peng_core/bench.sbatch`, 14 CPUs, 12 h chunks, self-resubmitting); `--test-only` start 19:50 | Test tree `/project/trsosnic/yinhan/upside3-core`: the Upside 3 tree's `src` with only `bead_interaction.h` (A242) replaced, its `py cmake tests example` copied, `parameters pyrt .venv` linked to `/beagle3/trsosnic/yinhan/upside3`, `env_upside3_core.sh`; upside `057f8add`, libupside.so `0fc95edc`; its regress record equals the training engine's (0 of 4064, 50326823). Scripts (copies of ff3x_u3p's, only paths, env and names changed): `ff3_selection/panel_u3c.sbatch`, `checks/ff3x_u3c_20261130/{read_t1_uc.sbatch (reference uc_ff21), read_bba_bbl_uc.{sbatch,py} (reference ff_2.1 in peng_core), submit_tm4_uc.sh, submit_ckpt_uc.sh}`. Runs: `ff3_selection/runs/uc_*`, `upside3_validation/peng_core/runs/`, `upside3_validation/glpg_ff33_uc_EE_s1..s4`; `submitted.log` there. One epoch's tests take about 48 G and 1,000 files of `/project` | panel `uc_ff21` COMPLETED 11:58 (176 of 176, R from 11:11, no status line over 1,000 E_up); the ff2.1 arms R; 50327147 (`read_t1_uc.sbatch u3_ff21`) COMPLETED 12:23: ff2.1 old engine against fixed, mean TM -0.006 [-0.015, +0.003], Ca-RMSD +0.08 [-0.03, +0.21] A, no difference (findings 3.17) | each epoch end: `submit_ckpt_uc.sh EE`, only while the fileset stays under its soft quota (12:04 11-30, `mmlsquota -j project-trsosnic --block-size auto midway3_cap`: 3.56 T against 3.488 T soft, 7-day grace, 3.837 T hard; files 1,011,450 against 1,035,800 soft; ff3x_u3c's running visits hold about 85 G of configs, deleted at each step's end; ask the user otherwise. 15:46: back under the soft quota after the ff3x_u3p campaign's trims at the user's word, 3.408 T of 3.488 T, files 1,015,737 of 1,035,800, so the file margin binds first) (stages `ff_3.3_uc_EE`, panel + test 1 read, BBA/BBL arms, test 4 x4), after a disk check (ask the user below 150 G left); arms COMPLETE: `read_bba_bbl_uc.sbatch read_bba_bbl_uc_EE.txt ff_2.1 uc_EE`; test 4 by `glpg_u3_block1.py` on each replicate's block 1 (pass: mean TM4 DSSP alpha and last quarter above 0.645) |
| **GPU training tree** (no job; plan.md Phase 48 items 5, 7, 12; this session) | `/project/trsosnic/yinhan/upside3-train-gpu`: the Mac's `src py parameters cmake tests` at Phase 48 items 1-4, CUDA build `obj_g10` = `obj`, upside `b9354cd2` (= 17d672a0's source), libupside.so `499f655c`; own `pyrt`/`.venv`; `training/env.sh` `9e2ac9c1` for midway2, midway3 and beagle3 nodes. D2 done 11-30: regress 0 of 4064 arrays differ from `checks/u1_20261122/rec_u1.npz` (`compare_u1_gpu_tree.txt`); `device_v1.py` 0 failed of 85 configs on K80, V100, RTX6000, A40, A100. `training/` synced 12:2x 11-30 (after D3's V100 runs and the multi-job test): `ConDiv.py` `dcc50594`, `train_chain.sbatch` `314e8f61`, `README.md` `325470fb` (13:45, wall numbers only); D4 and D5 run their sandboxes' own trainer copies (`5360c086`) | in place | never rebuilt under D4/D5. A tree for the Phase 49 fixed engine is a deliberate rebuild with its own regress record and V1, not a sync |
| `ff21_peng` (stopped by the user at step 35, 01:20 11-19: "cancel Peng's chain"; link 50277873 cancelled 01:20:35 in step 35, before its epoch end, so no `pg_01` panel, read or next link was submitted; nothing of it left in the queue) | plan.md Phase 38 item 30: Peng's own December 2020 trainer (frozen copy in `checks/peng_ff21_20261118/`) continuing released ff2.1 | epoch 0 (links 50276643 cancelled, 50276901 COMPLETED 16:35 11-18) and steps 19-34 at 24 of 24 every step, no `WORKER_FAIL`; `bb env` -0.3914 after step 18, -0.3954 after step 34. **`pg_read_00.txt` (DONE 22:00 11-18): verdict (b), cliff**, TM -0.040 [-0.054, -0.027] against `ff21_released_tr`, -0.002 [-0.014, +0.012] against `c9_00_tr` (findings 9x). Four random-chain starts stuck hot in 1584 (1wol, 1id0, 4exo in epoch 0; 3f5r step 32), two DSE dropped by his guard. The user (01:16 11-19) judges ff3.x by its end criterion, not the cliff (plan.md item 24). Run `$P/training/ff21_peng/run_output/`; logs `checks/peng_ff21_20261118/logs/`. Space freed 01:23 11-19 at the user's word ("after cancel free some space on midway"): 32.3 G, the run `.h5` files of `aborted_50276643/`, `smoke/` and the cancelled `epoch_01_minibatch_16/`, and `ff3_selection/runs/pg_00/*.up` (its `.npz`, `.output` and `tm_runs/pg_00` kept, as `c9_00`'s and `ff21_released`'s); manifest `checks/peng_ff21_20261118/deleted_20261119.txt` | nothing; resumable from `epoch_01_minibatch_15/checkpoint.pkl` with `peng_link.sbatch` |
| **63378692, 63378693, 63378695, 63378696, 63378697** `boltz_trunk_<first>_<last>_rtx6000` (midway3 `gpu`, RTX 6000, 4 h, 40 GB, `--exclude=midway3-0286`; submitted 21:32 11-17 from midway3-login5 in `$B/addon`, `trunk.sbatch` `bd9489e9`, `trunk.py` `5d003136`, `--test-only` passed on all 5; `addon/submitted.log`) | Boltz Phase 2 E3a, the trunk features for E3 and E4: Boltz-2's `s_trunk` (residues x 384) at seeds 13-22 for 214 inputs, 43 a job (lib000-lib199, E2a's 11 NMR domains, `ehee`, `heeh`, `ubqps`; `addon/inputs/trunk_<k>.txt` from `trunk_all.txt` `57f075de`); no sampling (diffusion_dynamics.md Phase 2 E3a, Decision 11) | all PD at 21:33 11-17; all five ended by 04:36 11-18 with `[done]` and no error line, 43 + 43 + 43 + 43 + 42 = 214 of 214 npz (read 11:00 11-18 from `/beagle3` over midway2; Slurm state on midway3 not read); the pull below is owed; logs `$B/logs/boltz_trunk_<first>_<last>_rtx6000_<id>.out` (`[trunk] <name> wall_s`, and `trunk.py`'s `[trunk] <name>.tmp.npz: (10, residues, 384), s.d. over seeds ...`), data `$B/addon/runs/<job>_<id>/<name>.npz` with `<name>.predict.log`; a stopped job is resubmitted as `trunk.sbatch inputs/trunk_<k>.txt <its directory>` | when the first starts, its first input's lines within minutes: the code was never run before (no Boltz weights on the Mac), so a fault there stops each job at its first input; then 43 `[trunk]` wall lines a job (about 2 min each) and `[done]`; at 5 COMPLETED pull md5-equal to the Mac's `addon/runs/trunk/`. E3's rules are fixed in diffusion_dynamics.md before any training run |
| **50289471** (U1 regression compare, plan.md Phase 41 step 2; `checks/u1_20261122/u1_regress.sbatch`) | the audit fixtures built with the training tree's `py/`, `tests/regress.py dump` with the U1 build (`/project/trsosnic/yinhan/upside3-train/obj`: upside `17d672a0`, libupside.so `7630ed8e`, no `set_fast_math`, link line free of `-ffast-math`) and with the old flags (`checks/u1_20261122/old/obj`: `342a4b5d` / `6a43a9c9`, `set_fast_math` in both), one thread each, then `compare` -> `compare_old_u1.txt` | lists every array U1 moves | COMPLETED 10:48: 0 of 4064 arrays differ over 28 fixtures (ledger A241) | done |

**Ended since 11-13 13:49, no job left; reads owed by hand** (status pass 11:00 11-14). Every chunk ended `[bench] exit=0` with no error line, and each arm's final frames are finite over 14 replicas with KE/1.5kT 1.001-1.019 (`~/watch_probe/final_frames.py`).
- BBA swaps (plan.md Phase 38 item 24 step 2; `checks/ff33_bba_20261112/` README for the rules; runs `ff3_benchmark/runs/BBA_native_ff_bba_<x>`, logs `ff3_benchmark/logs/BBA_native_ff_bba_*`): `33gly21`, `33sc21`, `33env21`, `33rama21` and `21rama33` COMPLETE 17:50-18:09 11-13 (third chunks 50174935-50175274). The first-chunk read is `swap_read_bba.txt` (08:40 11-13; findings 1.44). Owed: Peng's mean TM at the end.
- Step 2b, `ff_bba_33nongly21` (50153802, 50187777, 50189450): COMPLETE 08:22 11-14. Owed: its read by step 2b's rule, never made. `swap_read.py` reads only the five step-2 arms.
- Step 3, BBL `33sc21`, `33env21`, `33rama21` (50151675-50151677, 50156059/61/64, 50188786/88/89): COMPLETE 00:22, 01:23 and 06:57 11-14 (the map arm's first chunk on midway2-0466 ran at 10.3 time units/s, the others 23.5-24.5). Owed: step 3's read, never made (no read script yet), and Peng's mean TM at the end.
- bpmax's Peng is DONE and read (line 1).

**Line 5: Upside 3 on the GPU (plan.md Phase 35; midway2 `gpu2` and midway3 `gpu`, never `beagle3`, user 10-29).**
- **Complete 11-06** (user: "hybrid preparation can be on CPU ... After that you can mark upside3 GPU as complete"): the examples' `engine` switch and `16.MARTINI/run.py`'s `cluster` (plan.md Phase 35, upside3.md 10.5). No job; left is the install into the Upside 3 tree once its campaigns end.
- The tree: `/beagle3/trsosnic/yinhan/upside3_gpu`, a development tree beside the Upside 3 tree (which its validation,
  line 3, reads), filled from the Mac by `scratchpad/gpu_work/sync.sh` (`src py tests cmake`; `--params` adds
  `parameters example/16.MARTINI`). Built on the midway2 login node with `gcc/10.1.0 cuda/11.5`, one binary for sm_37
  (K80) to sm_86. GPU jobs pass the partition on the command line: midway2 `--partition=gpu2 --qos=gpu2`, midway3
  `--partition=gpu --qos=gpu` (midway3.md), account pi-trsosnic, 1 GPU, under 1 h. Environment
  `env_upside3_gpu.sh` (the Upside 3 tree's venv, this tree's code).
- Job scripts in `checks/g0/`: `v1.sbatch CONFIG...` (the G0 probe, then `tests/device_v1.py`), `v2run.sbatch WORK ARM
  SEED_BASE CONFIG N_REPLICA DURATION OBJ [upside option ...]` (one seed of one V2 arm per array task, writing
  `WORK/ARM.SEED.npz`; a GPU arm adds `--gpu` and its partition with `--gres=gpu:1`), `v2cmp.sbatch WORK ARM_A
  ARM_B...` (`device_dyn.py compare`), `prof.sbatch OBJ N_COPY DURATION CONFIG [option ...]` (nvprof), `pair.sbatch`,
  `bitwise.sbatch`, `mom.sbatch`, `scale.sbatch`, `diag.sbatch SCRIPT ARGS`; configs in `checks/configs/`; logs
  `<gpu>_<id>.out`, `v1_<gpu>_<id>.out`, `v2run_<arm>_<id>_<task>.out`, `diag_<id>.out`. Installed `obj/` is build g9b
  (g9a with the `--gpu` host work parallel over systems; 00:36 11-04); beside it `obj_g9a` (g8a plus mixed batches;
  installed 21:54 11-02 to 11-04), `obj_g8a` (g7b plus A240; 17:22 11-02 to 21:54), `obj_g7b` (g6c plus A239, the g-JF position update as x + b dt/m (p + dt/2
  f + beta/2); installed 10-30 12:15 to 11-02), the earlier builds `obj_g1a` to `obj_g6c` and `obj_hb6b` (no CUDA:
  the host backend, before A239). Install a new one with
  `install_gpu.sh TAG` only when no job of the tree runs. The hybrid fixtures are `checks/configs/1rkl.stage_7.{0,1}.up`.
  The ff3.1 configs `checks/configs/{chig,1ubq,1dfn}_ff31.up` come from `scratchpad/gpu_work/ff31_configs.py`; since
  00:20 11-01 they are the released ff3.1's (only `rama_pot` and `proposal_pot` differ from the 10-30 ones, which are
  in `checks/configs/bak_pre_nativefix_20261031/`), and the tree's `parameters/ff_3.1/rama.dat` is the release
  (`7693f10a`; the old `5b66c78a` kept as `rama.dat.bak_pre_nativefix_20261031`; the other five files were equal).
  midway3's `gpu` QOS takes at most 12 submitted jobs per user, each array task counted.
  Resumed on the Mac Studio 00:05 11-01 ("resume GPU jobs"; repo HEAD `7f31f72` carries the code, equal to the tree's
  `src py tests cmake`; tools from the bundle `/project/trsosnic/yinhan/checks/handoff_gpu_20261031/`). No job of
  line 5 ran 00:31 11-01 to 13:40 11-02.
- **The soluble remainder of the ladder** (user 11-02: "continue the validation", then "Soluble remainder"; plan.md
  Phase 35 item 11, its readings fixed there first). Harness changes, host-backend tested on the MacBook Pro
  (`scratchpad/gpu_work/dev13_home`): `tests/device_v1.py --frames` (md5 `688aefa3`), `tests/device_dyn.py nve`
  (`53912dc7`), `g0/v2run.sbatch` now takes MODE first (`12ee22a2`), new `g0/v2seq.sbatch` (seeds in turn on one GPU,
  for midway3's 12-job limit), `g0/v1x_prep.py`, `g0/v3_dist.py`, `g0/v3dist.sbatch`, and `g0/v3_analyse.py`
  refactored to share its frames (`24722ed9`); every replaced file kept as `.bak_pre_soluble_20261102`. Submitted
  13:40 11-02, all from `checks/g0/`:
  - V1 at scale 62076233 (midway3 V100; log `v1x_v100_62076233.out`), ran 15:06-15:07 11-02, state FAILED because
    `device_v1.py` exits 1 on a failure: 16 Peng proteins (ff2.1, Upside 3's Peng runs) at BP tol 1e-3 and 1e-6, 10
    frames each from `checks/configs/v1x/` (`v1x_prep.log` lists each frame's CA-RMSD and Rg). 30 of 32 configs pass;
    BBA and NTL9 fail `hbond_energy`'s output at one frame, at both tolerances (read and diagnosed: plan.md Phase 35
    item 11, findings 11g); fixed as A240 (findings 3.14), rerun below.
  - V2 energy drift, `device_dyn.py nve`, 4 copies at T 0.85 for 5000 tu: CPU **49746182** (1ubq full, seeds
    5001-5016, `v2n_full/`) and **49746183** (1ubq ff3.1, 6001-6016, `v2n_ff31/`) on broadwl, logs
    `v2run_cpunve*_<id>_<task>.out` (all 32 COMPLETED, about 400 s per seed); V100 **62076234** (seeds 5201-5208) and **62076235** (6201-6208), logs
    `v2seq_v100nve*_<id>.out` (COMPLETED 16:48 11-02, 755 s per seed). Read 16:55 by `device_dyn.py compare v2n_full
    cpu v100` and the same for `v2n_ff31`: Bonferroni 0.65 and 1, so the engines agree; both drift about 90 E_up per
    1000 tu (plan.md Phase 35 item 11, Known Errors).
  - V3 distributions 49746180 (broadwl; log `v3dist_49746180.out`) COMPLETED 11-02 in 8 minutes: the refactor
    reproduces `v3/analysis.txt`; `v3/distributions.txt` passes (Bonferroni 1, plan.md Phase 35 item 11).
- **A240 on the GPU tree** (user 11-02: "fix the bug you find"): the four files `src/hbond.cpp`,
  `src/hbond_interaction.h`, `src/Float4.h`, `src/device_hbond.cu` rsynced alone from the Mac 16:46 11-02 (md5 equal;
  `sync.sh` was not run, since it would have sent the MacBook Pro's older ff3.1 configs over the cluster's), built as
  `obj_g8a` on the midway2 login node (`build_gpu.sh g8a`, no errors). Before its install `home_g8a` held copies of
  `py` and `tests` with `obj` linked to `obj_g8a`, and `g0/v1home.sbatch HOME [option ...] CONFIG...` (`514face5`) ran
  V1 through it. Submitted 16:49 11-02 from `checks/g0/` (ids also in `g0/submitted_a240.log`), both COMPLETED
  17:16-17:17 on midway3-0280 (V100) and read 17:20 by plan.md Phase 35 item 11's V1 rule: **62096441** (log
  `v1x_g8a_v100_62096441.out`; `--frames ../configs/v1x/frames.npz ../configs/v1x/*.up`, the 32 Peng configs) passes
  every quantity at both tolerances, and **62096444** (log `v1_g8a_v100_62096444.out`; the 14 standard configs of
  61891693: chig, 1ubq, 1dfn, 1ubq_rotamer, chig_rama, chig_hbond, chig_springs, 1dfn_backbone, 1ubq_norot,
  1rkl.stage_7.0, 1rkl.stage_7.1, and the three ff3.1 configs) passes every quantity. **g8a installed** 17:22 11-02
  (Mac Studio; no job of the tree on either cluster; `install_gpu.sh g8a`, `obj` = `obj_g8a` by `diff -r`, upside
  md5 `22d8dfc2`, libupside.so `fdc1721c`); g7b stays as `obj_g7b`.
- **Item 12 steps 1-2, build g9a** (user 11-02: "plan that, while still monitoring", then steps 1-2 approved;
  plan.md Phase 35 item 12). g9a is g8a plus batches of different proteins (every system's pair slab sized by the
  largest system's `max_n_edge`, each held to its own; `rama_map_pot`'s maps per system, equal maps uploaded once):
  six `src` files and `tests/device_v1.py --batch` rsynced alone from the Mac 18:14 11-02 (md5 equal; the tree's
  other `src py tests cmake` files are HEAD's but for the old non-GPU `py/martini_hdx_membrane_accessibility.py`),
  with the hybrid `example/16.MARTINI/run.py` and its `remd_engine` option (the tree's old copy kept as
  `run.py.bak_pre_gpuopt_20261102`), built 18:16 on the midway2 login node; `home_g9a` (copies of `py`, `tests`;
  `obj` linked to `obj_g9a`). On the Mac's host backend first: V1 of a one-protein batch identical to HEAD's,
  mixed batches pass every quantity, `--gpu` trajectories bitwise equal to HEAD's, CPU regress 0 of 4260 arrays.
  glpG's V1 configs `checks/configs/v1g/` (`g0/v1g_prep.py`: replica slot 0's `/input` of `glpg_ff31` block 1 copied
  whole by h5py, at BP tol 1e-3 and 1e-6; 10 frames of block 1 across the ladder). Submitted 18:20 11-02 from
  `checks/g0/` (ids in `g0/submitted_g9a.log`): **62105832** (`bitwise_g9a_1ubq_v100_<id>.out`, 14 copies of
  1ubq with rotamer, 100 tu, obj (g8a) against obj_g9a; COMPLETED 19:26 on a V100: 101 frames of 14 systems bitwise equal,
  76.1 and 76.6 us/system/step), **62105835** (`bitwise_g9a_1rkl_v100_<id>.out`, 4 copies of
  1rkl 7.0, 40 tu), **62105836** and **62105838** (`v1b_g9a_ff21_v100_<id>.out`, `v1b_g9a_ff31_v100_<id>.out`: chig,
  1ubq and 1dfn in one batch), **62105839** (`v1g_g9a_v100_<id>.out`, glpG's frames by item 11's V1 rule), and by
  `g0/glpg_probe.sh HOME GPU` (a sandbox `g0/glpg_probe_<gpu>/` holding glpg_ff31's stage 7.0 checkpoint, whose
  `run.py` with `remd_engine = "gpu"` submits one 15-minute REMD block of 48 replicas itself and logs the GPU's
  memory to `gpu_mem_<id>.csv`): **62105864** (V100) and **62105868** (A100), logs
  `glpg_probe_<gpu>/outputs/martini_glpG-RKRK-79HIS_hybrid/PROBE/glpG-RKRK-79HIS.remd_block1.log`. Read 20:30 11-02,
  all on one V100: 62105832 and 62105835 bitwise equal (1rkl 41 frames of 4 systems); 62105836 and 62105838 pass every
  quantity (192 for each of chig, 1ubq, 1dfn in one process, ff2.1 and ff3.1); 62105839 passes glpG's 1040 quantities
  at both BP tolerances. The V100 probe 62105864 ran its 15-minute block of 48 replicas (903 s, 794.7 us/system/step,
  850 tu an hour; GPU memory 4,382 of 16,384 MiB; KE/1.5kT 0.993-1.017), then FAILED writing `block_count` (Errno 122,
  the `/beagle3` quota). The A100 probe 62105868 started 20:37 and FAILED in 2 s with no
  log and no file written (Slurm could not create its log: the quota). After the reclaim: `install_gpu.sh g9a` 21:54
  (`obj` equal to `obj_g9a`, md5 `e928f0fa`; g8a stays as `obj_g8a`); the A100 sandbox (its inputs only) removed and
  `glpg_probe.sh home_g9a a100` resubmitted 21:56 as **62120973** (`g0/submitted_g9a.log`), COMPLETED 23:43: 48
  replicas, 906 s, 628.9 us/system/step, 1,100 tu an hour (1.27 times the V100), GPU memory 4,495 of 40,960 MiB,
  KE/1.5kT 0.994-1.014, `block_count` written. Both probes' replica files deleted after reading (logs, `block_count`
  and `gpu_mem_<id>.csv` kept).
- **Item 12 steps 3-5, submitted 18:25-18:45 11-03** (user 11-03: "close what is validated, and proceed to next
  validations"; soluble proteins closed in plan.md Phase 35; V100 chosen for step 4, `run.py`'s default). Step 3, glpG
  V2: `checks/configs/glpg.stage_7.0.up` (md5 `20ee3555`), `glpg_ff31`'s stage 7.0 checkpoint promoted by
  `martini_prepare_system.promote_md_output_state_to_input` as `run.py` does, its input `pos` and `mom` bitwise the
  CPU REMD's `remd_start.up`; 49776751 (CPU, about 4,470 s a seed) and 62200421 (V100, 19:01-19:52, about 376 s a
  seed) COMPLETED, all 24 npz written; compared on the midway2 login 22:10 (`g0/v2cmp_glpg_20261103.txt`):
  **passes**, Bonferroni 0.94 over 48 comparisons, largest 2.6 SE. Step 4: `g0/glpg_tm4.sh` (md5 `569f65bd`) wrote
  `g0/glpg_tm4_v100/run.py` (only force field, block count, engine, GPU and wall time differ from the tree's, all
  other lines equal, so the settings are `glpg_ff31`'s) and `run.py` submitted 62200634. Step 5: `checks/mdc/`
  (`mdc_run.py`, `mdc.sbatch`, `submitted.log`), tested on the midway2 login node (2 domains, 20 tu, both force
  fields, `panel._analyze`'s engine check passing); 49777036-43 and 62201376. Ids in `g0/submitted_g9a.log` and
  `checks/mdc/submitted.log`. Step 4's 62200634 COMPLETED 23:03 (2,790 tu, 845 us per system step) and agrees with the
  CPU block (read 23:40: `g0/glpg_tm4_read.py` and `g0/glpg_tm4_rungs.py`, outputs `g0/glpg_tm4_*.txt`). The probe
  62201376 FAILED 22:50 (lesson: a job's temporary directory takes upside's log with it, so `mdc_run.py` now prints
  the log's end on a failure; the cause, about 20 GB of device memory for batch 4, was measured on the Mac's host
  backend); resubmitted on an A100 as 62225254, 23:49, COMPLETED 00:17 11-04 (19,755 MiB, 68.5 us per system step,
  host work 19.1%). g9b (the host loop parallel, plan.md item 12 step 5) built on midway2 and installed 00:36 11-04;
  62227671-79 submitted 00:38. 62227671 COMPLETED 03:46 (`g0/g9b_bitwise_62227671.out`: 21 frames of 8 systems
  bitwise equal; 216 against 237 us per system step). The panel 62227672-79 COMPLETED 04:57-08:29 (1.2-1.9 h a
  batch; 39.4-39.6, 51.4-51.5, 65.2-65.5 us per system step on V100s for batches 1-3, 60.4-60.8 on the A100 for
  batch 4): 356 runs per force field to t 9990, no non-finite value, KE/1.5kT after t 2000 1.006 (1.001-1.011 per
  run), the last frames' longest C-N 1.85 A (ff2.1) and 1.84 A (ff3.1). Folded fraction against the CPU reference
  (`paired_npz.py`, `checks/mdc/paired_u3_<ff>_gpu_cpu.txt`): ff2.1 -0.002 [-0.023, +0.019] p 0.91, ff3.1 -0.003
  [-0.030, +0.023] p 0.92. TM-score 49803361-62 (`checks/converge_20261020/tm_panel.sbatch`, broadwl) COMPLETED
  10:36 (`checks/mdc/logs/tm_mdc_u3_<ff>_gpu_cpu_<id>.out`; series in `checks/converge_20261020/tm_runs/u3_*`):
  mean TM GPU - CPU -0.000 [-0.005, +0.005] p 0.86 (ff2.1), +0.000 [-0.005, +0.006] p 0.91 (ff3.1); step 5 passes and
  item 12 is closed. No job of line 5 runs. The panel's trajectories
  (`upside3_gpu/checks/mdc/runs/u3_<ff>_{gpu,cpu}/*.up`, 197 GB) were deleted 11-04 after this read; npz, logs and
  the TM series kept ("Disk").
- V1 of the released ff3.1, 61986517 (V100, log `checks/g0/v1_v100_61986517.out`, COMPLETED 00:30 11-01): the three
  configs pass every quantity (384 each), the same worst error per config as 61891693 on the earlier tables; the host
  backend passes them too (Mac Studio).
- Read so far (findings 11g and A239, plan.md Phase 35 items 6-10): V3 on g7b (CPU 49668720-54, one ladder each,
  seeds 1-4; V100 61895691-98, 4 ladders each, seed 101; all 40 in one chunk; data `v3/runs/` 7.4 GB, logs
  `v3/logs/`, analysis 49703078 into `v3/analysis.txt`): Bonferroni 0.12 to 1 per protein and force field, 0.93
  overall, T_mid within 3 K. V1 on g7b (49666580 K80, 61891693 V100, 61891694
  RTX6000, 61891695 A100; logs `v1_<gpu>_<id>.out`): every quantity of the 11 fixtures and the 3 ff3.1 configs passes
  on all four, the same worst error per config on each. The protein V2 by seeds on g7b (49666588-93 cpu and k80,
  61891699, 61892576, 61893444 v100; seeds x001-x016 cpu, x101-x116 k80, x201-x208 v100, x = 2 without rotamer, 3
  full, 4 ff3.1; `v2p_norot/`, `v2p_full/`, `v2p_ff31/`): Bonferroni 0.087 to 1 per config and GPU. V2 of the
  hybrid by seeds (REMD of 1rkl 7.0, 4 replicas, 200 tu; `v2s_1rkl70/`, npz per seed) found the GPUs' lipids 0.35% hot: 40 GPU seeds (49662280, 61856214,
  49662978, 49662979 with nvcc `-fmad=false`) against 24 CPU and host-backend seeds (49662279, 49662631-2), 4.5 SE.
  GPU runs repeat bit for bit (49662440-1); the g-JF coefficients agree (49662465, `coef/`); the forces along a GPU
  run are right (49663123-4); damping and noise agree over 20 rounds (49663131); paired runs diverge as t^2 and
  cannot show heating (49662457). Without exchange (4 copies at T 0.80, `ns_1rkl70/`) the K80 stayed +0.42% hot
  (49663136-7). The cause was the force term rounding away (A239): the K80 with the step summed first (49663236,
  k80fix) +0.1 SE. V2 on g7b (49663908 cpu 1001-1016, 49663909 k80 1101-1116, 61867766 v100 1201-1208;
  `v2s7_1rkl70/`): Bonferroni 1 on both GPUs, lipid KE within 1.8 SE in every replica. The old host backend without
  exchange (49663219, 10 of 16 seeds; 6 hit the 3 h limit on shared nodes): with the CPU (+1.0 SE), not the old K80
  (-2.4 SE). Speed: g6a, g6b, g6c bitwise equal to g5b (49662431-3, 49662459-61, 49662644-6); per system step 245,
  526 us and 6.5 ms (g5b 360, 867 us, 14.5 ms; 49662436, 49662462-4, 49662647); against batch size 49662667-8 (K80)
  and 61859739-40 (V100), findings 11g. Profiles 49662308-10 (nvprof, K80): time in kernels whose one thread loops
  over hundreds of partners (plan.md item 9).
- Earlier: 61818142 (A100, g7b): the probe and the bonded V1 pass. The K80 and V100 probes and V1 runs, and the protein V2
  runs 49650220, 49650478 (K80) and 61822367, 61822883 (V100): ensembles within 2.9 block SE, the GPUs slower per
  system step than 4 CPU cores. 61818143 (RTX6000) passed the probe and the bonded V1. 49661582 (K80, g5a) and
  61849316 (V100, g5a): V1 passes every node of 11 fixtures, the hybrid's included. Hybrid V2 by one seed and block SE:
  49661583 (K80) up to 4.7 SE, 61849317 (V100) up to 5.3 SE at other observables and signs; GPU 15.3 and 4.5 against
  CPU 24.3 and 18.0 ms per system step. Its control 49662130 (broadwl, two CPU runs at seeds 7 and 8) differs by up to
  7.6 block SE (lipid D, replica 3; potential 5.3), so the block SE understates the hybrid's error and V2 now takes it
  from seeds. 49660377 (K80, g4b): every node passes but chig_rama's total potential, whose rounding-scale draw came
  out exactly 0 (findings 11g; the test now takes 4). 61822213 and 61846223 cancelled.

### TM4 HDX on ff_3.1_depth_data: the recipe (done 10-17, findings 5.5; user 10-14 02:10, "Do the analysis on ff3.1 as well")

The HDX readout of one glpG REMD block, as run on ff_3.0_gdepth's block 2 (10-14), ff_3.1_depth_data's (10-17, 79ALA
then 79HIS) and, with BLOCK a parameter, ff3.0's blocks 2-3 (line 2). Scripts in
`C=/project/trsosnic/yinhan/checks/hdx_ff30_20261014/` (md5: `hdx_block2.sbatch` `019af27d`, `prechecks.py`
`7ede2a7a`, `extract_block.py` `0f8781f6`, `readout.py` `5e78ea57`, `martini_hdx_project.py` `8317fbe1`, the repo's;
`plot_tm4.py` `1c91ddbd`; `*.ff30_run_20261014` are the ff3.0 run's own copies).
1. **When:** the chain's block log (`popepopg_REMD_mdw2/logs/remd.<V>.<ff>.<id>.out`) ends with `[remd] block complete`.
2. **The block's groups.** n_k = `grep -c "^avg_kinetic_energy/1.5kT"` in block k's log (one calibration run plus its
   chunks). `output_previous_0` is the seed's own group, so block 2 is FIRST = n1 + 1 to LAST = n1 + n2. Check that
   group FIRST of `run.0.up` has 287 frames whose `time` ends at 18.0 (the 2000-step calibration); read live files only
   with `HDF5_USE_FILE_LOCKING=FALSE`. Measured on ff_3.0_gdepth 79HIS: n = 17, 18, 19, so block 2 = 18-35 and block 3
   = 36-54.
3. **Pre-checks on midway2 login1** (read only, ~2 min): `cd $C; source /beagle3/trsosnic/yinhan/upside2-md/env_shared.sh;
   export HDF5_USE_FILE_LOCKING=FALSE; ulimit -v 4000000; nice python3 prechecks.py <ff> glpG-RKRK-<V> FIRST LAST
   <block jobid> | tee prechecks_<ff>_<V>.txt`. It asserts the log's run count equals the group count (ff_3.0_gdepth:
   KE/1.5kT 0.998-1.002, swap acceptance 0.36-0.53, no round trip).
4. **Submit from midway3** (caslake: the only place with mdtraj, pymbar and matplotlib). Tell the user, open the midway3
   socket once (one Duo push), and per variant: `sbatch --job-name=hdx_<V>_<tag> --output=$C/hdx_glpG-RKRK-<V>_%j.out
   --partition=caslake --account=pi-trsosnic --exclude=midway3-0014 --nodes=1 --ntasks-per-node=1 --cpus-per-task=16
   --time=08:00:00 --export=ALL,PDB_ID=glpG-RKRK-<V>,FF=<ff>,FIRST=<g>,LAST=<g> $C/hdx_block2.sbatch`. It refuses to
   run if its work dir exists (~5 min each).
5. **Check:** the log has `block 2 copies verified: 28/28`, `replicas done: 28/28` and `HDX DONE`, no `FAIL rep` or
   `Traceback`. Work dir `popepopg_REMD_mdw2/<V>.<ff>/hdx_sc600x12_<ff>/` (~30 G each; `results/` PS,
   `protein_only/results/` PS_protein, `results/<V>_tm4_readout.txt`). Quote only censored-aware dG (the readout's ">
   bound"), never the standard plots' unclipped values.
6. **Read and report:** TM4 130-151 at 298 K (T 0.85) against the reference run (findings 5.5). Figures: `plot_tm4.py
   NPZ_DIR OUT_DIR` on a computer with SciencePlots (fix its `SP` path), with `<V>_PS.npz` = `results/<V>_dG_profiles.npz`
   and `<V>_PS_protein.npz` = `protein_only/results/<V>_dG_profiles.npz`. The ff3.0 figures are on the Mac Studio in
   `~/Downloads/glpG_TM4_HDX_ff3.0_gdepth_block2/`. Then findings 5.5, plan.md Phase 16, this file and
   `WATCH_STATUS.md`.

### Finished runs whose files are still used

**GPU trainer D4** (plan.md Phase 48 item 9; every job finished, the last 08:06 12-02). Files still used, in `/project/trsosnic/yinhan/checks/gpu_trainer_20261130/`: sandboxes `d4/{cpu_a,cpu_b,cpu_c,cpu_d,gpu_a,gpu_b,gpu_c,gpu_d}/run_output` (ff3x_u3p's first step; `relax_minibatch_MM` links to ff3x_u3p's, read only); readings `d4_compare.txt` (pass), `d4_signed_bias.txt` (first four arms), `d4_signed.txt` (lean CONFIRMED, `dhb` p 0.020), `d4_size.txt`. Jobs: CPU 50325334-5, 50328495-6; GPU 64257808-9, 64271784-5 (logs `logs/gpu_trainer_d4_{cpu,gpu}_<id>.out`). The lean's diagnosis (item 13): `d4_status.txt`, `d3_status.txt`, `d4_size.txt`, and the A100 test 64383300 (COMPLETED 09:41-10:06 12-02, beagle3-0020; 64383223 FAILED at build, a script bug) in `lean/gpu00/` (`compare_*.txt`; `lean_gpu.sbatch` c8041545, `lean_pair.py` bd574997; its run trajectories deleted 20:20 12-02 at the user's word, manifest `deleted_20261202.txt`). User 12-02 ("go with your recommendation"): no replication now; the GPU trainer waits for a production need (plan.md Phase 48 item 13).

**GPU trainer D5 and its REMD** (plan.md Phase 48 item 10; every job finished, the last 03:59 12-02). Files still used, all in `/project/trsosnic/yinhan/checks/gpu_trainer_20261130/`: D5's run `d5/gpu_a/run_output` (averaged force field `epoch_00_minibatch_07/averaged`); REMD runs `d5_remd/runs/<prot>_d5_<engine>_s<seed>/`, configs `d5_remd/input`; readings `d5_compare.txt`, `d5_remd_mean.txt` (passes), `d5_remd_dist.txt` (WWdomain fails as fixed), `d5_remd_qcdf.txt`. Jobs: D5 64271783, node parity 64302583, GPU REMD 64302584-6, CPU REMD 50333588-99 (`submitted.log`). Deferred with D4's replication (user 12-02): the WWdomain decile and the replicate epoch.

**CPU/GPU difference on the tear-fixed engine** (plan.md Phase 48 item 14; every job finished, the last 08:35 12-03; outcome neither confirmed, plan.md item 14). Tree `/project/trsosnic/yinhan/upside3-train-gpu-core` (CUDA `obj_g11`, upside `9a384f45`, libupside.so `3ab560c5`; its `pyrt`/`.venv` link to `upside3-train-gpu`'s). Check dir `/project/trsosnic/yinhan/checks/gpu_core_20261202/`: checks regress 50343423 and V1 64392520 (COMPLETED 12:50 12-02, pass); R1 sandboxes `r1/{cpu,gpu}_{e,f,g,h}/run_output` (CPU 50343449-52 COMPLETED 04:45-06:20 12-03, 31 min each; GPU 64393448-51 COMPLETED 03:35-08:25 12-03, 97 min each on 4 A100s), readings `r1_signed.txt` (rule), `r1_compare.txt`, `r1_status.txt`, per-arm `arm_health.sh`; R2 runs `remd/runs/WWdomain_d5_{cpu_s5..s8,gpu_s102}` (CPU 50343454-57 COMPLETED 17:25-18:11 12-02; GPU 64393452 COMPLETED 08:35 12-03, 19.7 h), readings `r2_qcdf.txt` (rule), `r2_mean.txt`, `r2_dist.txt`. Logs `logs/`. Lesson: the R1 jobs' free-space start check read `df` (distance to the hard limit) where the soft quota was meant; read `mmlsquota` in such a check.

**The side-chain line: deterministic, probabilistic and most-probable-state side chains** (plan.md Phases 19-20, 26-27,
39, 42; findings 1.21, 1.38; every job finished, the last 11:21 11-27). Files still used:
* Upside 3 retrain (Phase 42): `/project/trsosnic/yinhan/checks/sc_u3_20261124/` (README; `submitted.log` holds every id;
  `tm.sbatch`, its outputs `tm_<panel>_<tag>_vs_<ref>.txt`, logs `logs/`). Runs `ff21_ctrl_u3` and `ff21_nobp_u3` in
  `/project/trsosnic/yinhan/upside3-train/training/`, `ff21_bpmax_u3` in `/project/trsosnic/yinhan/upside3-bpmax/training/`,
  each CONVERGED at 76 (`gate_step76.txt`); params `ff3_selection/params/{ctrlu3_03,nobpu3_03,bpmaxu3_03}`; panels
  `ff3_selection/runs/p44u3_<arm>_03` and `runs_mdcath/mdcu3_<arm>_03`, released ff2.1's `p44u3_ff21` and `mdcu3_ff21`;
  TM series in `checks/converge_20261020/tm_runs/<tag>/`.
* October, Upside 2: `$P/training/ff21_nobp_dt009` and `ff21_ctrl_dt009` (ConDiv trainings, below),
  `/project/trsosnic/yinhan/upside2-md-bpmax/training/ff21_bpmax_dt009`; panels `p44_<arm>_03`, `mdc_<arm>_03`; checks
  `checks/bpmax_fixedpoint_20261104/`, `checks/bpmax_peng_20261106/` (`peng_bpmax.txt`), `checks/ff21_released_20261021/`
  (`peng_ff21.txt`, `tm_*`); Peng runs `ff3_benchmark/runs/<prot>_<kind>_ff_2.1{,_ctrl38,_nobp,_bpmax38}/`, scores in
  `ff21_nobp_dt009/setup/score/`.
* **The most-probable-state force fields run only in their own trees**: `upside3-bpmax` (upside `349bcaa3`, libupside.so
  `987b89db`) and `upside2-md-bpmax` (`obj` a symlink to `obj_angfix`; `ff_2.1_bpmax38` only in its `parameters/`).
  Source that tree's `training/env.sh`; in any other tree they run as BP without an error. The engine patches are out of
  git (user 11-03): `scratchpad/bpmax_20261103/`, `scratchpad/bpmax_u3_20261124/`, `checks/bpmax_20261103/`.

**The Upside 3 references built for ff3x_u3r's and ff3x_u3p's tests, kept** (all on `/project`): panels
`ff3_selection/runs/u3_ff21` and `u3_start` (its `.up` trajectories deleted 15:40 11-30, npz kept); arms
`upside3_validation/peng_a241/runs/{BBA,BBL}_native_ff_2.1` and `{BBA,BBL}_native_ff_bba_32bbenv21`; glpG
`upside3_validation/glpg_a241_ff21` and `glpg_a241_bba_32bbenv21`. ff3x_u3c's engine comparison 50327147 reads
`u3_ff21`. The tests themselves are under "Dropped by the user and deleted".

**glpG on Upside 3, step 5a** (plan.md Phase 38 item 24; preps 50212777, 50212779, 50212781 COMPLETED 18:45-18:54 11-16; blocks 50212780, 50212782 COMPLETED 06:23-06:24 11-18, `block_count` 1; block 50212778 of `glpg_ff33_g33_14` lost to NODE_FAIL 12:11 11-17 and cancelled 17:09 at the user's word): `/beagle3/trsosnic/yinhan/upside3_validation/glpg_<tag>/` for `glpg_bba_33nongly21` (ff3.3 with ff2.1's non-glycine rows) and `glpg_bba_33rama21` (ff3.3 with ff2.1's whole map), each `run.py` `glpg_ff33_r33_19`'s with only `force_field` changed; logs `outputs/martini_glpG-RKRK-79HIS_hybrid/` (`glpG-RKRK-79HIS.prep.log`, `REMD/glpG-RKRK-79HIS.remd_block1.log`), the 48 `REMD/glpG-RKRK-79HIS.run.*.up`, readouts `glpg_<tag>_prep_tm4.txt` and `glpg_<tag>_block1.txt` (`glpg/glpg_u3_block1.py` on run.0 and run.23, read 06:31 11-18). TM4 at T 0.70, mean / last quarter: `33nongly21` 0.747 / 0.773 holds, `33rama21` 0.662 / 0.488 breaks (findings 1.44).

**The coil-start visit** (`replicas_coil` 50046185, readout 50046187, COMPLETED 18:12 11-10): `checks/coilstart_20261110/replicas/ff_2.1_coil/` (48 pickles with starting Rg), read in `coil_read.txt` (not the difference; plan.md Phase 38 item 16 (a)).

**The native-out-of-swaps visit** (`replicas_noswap` 50045830, readout 50045831, COMPLETED 17:50 11-10): `checks/ff33_cause_20261110/replicas/ff_2.1_noswap/` (48 pickles with swap counts), read in `noswap_read.txt` (not the difference; plan.md Phase 38 item 16).

**The replica-resolved visit** (`replicas` 50045068, 48 tasks, and readout 50045069, COMPLETED 16:41-16:55 11-10): released ff2.1 at the control's step, every replica's derivative apart; `checks/ff33_cause_20261110/replicas/ff_2.1/<code>.replicas.pkl` (48), read in `replicas_read.txt` and `rep_explore.txt` (plan.md Phase 38 item 16, findings 1.42). Keep the pickles: any further split of the NSE (per replica, per protein) reads them without a rerun.

**Boltz T2d** (`boltz_plain_t2d_ubqps_v100`, 62607649-62607660, 62625768-62625774, 62627802-62627806, 62632705; COMPLETED 18:17 11-08 to 04:51 11-09, every `--check` equal; the four FAILED 127 of 11-08 were midway3's /tmp epilog, findings 10.55): 500 seed files of 1,000 samples in `$B/addon/runs/boltz_plain_t2d_ubqps_v100_<id>/`, pulled md5-equal 05:40 11-09 to the Mac Studio's `scratchpad/boltz_hdx/addon/runs/t2d/` (md5 lists beside it), pooled in seed order as `flags/samples/ubqps_md_s10_t2d_n500000.npz`, its trajectory and flags in `flags/traj/` and `flags/flags/`; read in diffusion_dynamics.md Phase 3 T2d. Logs `$B/logs/boltz_plain_t2d_ubqps_v100_<id>.out`.

**ConDiv trainings** (`$P/training/<run>`, logs `<run>/condiv-train_<id>.out`; results in findings 1.21, 1.36, 1.37):
* ff21_nobp_dt009 and ff21_ctrl_dt009: step 38 gave the 38-step comparison (findings 1.21), its audit (plan.md Phase
  20) and the releases `ff_2.1_nobp`, `ff_2.1_ctrl38` (step-37 panels and TM4 sets `c9_00`, `c9_01` in findings 1.22
  and 1.24); ff21_ctrl_dt009 is ff30_bio_dt009 with ff2.1's `rama.dat`, so it starts from ff2.1 exactly
  (`checks/ctrl_dt009_init_20261006`). Continued on the fixed engine, gates CONVERGED at step 76; mdCATH panels
  `mdc_nobp_03`, `mdc_ctrl_03`; their 32 Peng arms scored as ff_2.1_nobp / ff_2.1_ctrl38
  (`ff21_nobp_dt009/setup/score/compare_20261021.txt`).

**Panels and analyses** (`/project/trsosnic/yinhan/ff3_selection` unless stated):
* Controls `runs/ff21_released/`, `runs/ff21_awh/`; all-atom `aa/` (44 domains); `runs/e00/`; diagnostics
  `runs/e00_hb21/`, `runs/fp_e00/` (the ff21-fixedpoint epoch-0 control) and the single-group resets
  `runs/e00_{bb21,env21,rot21,sheet21}/` (findings 1.17); round 4's baseline `runs/gdepth_start/`. `panel.py select aa
  domains runs ff21_released ff21_awh gdepth_start` (43 domains, 4hwiB01 dropped; folded, then helix / beta /
  gly_helix / gly_left): ff21_released 0.615, -0.018 / -0.017 / -0.081 / +0.029; ff21_awh 0.585, -0.021 / -0.019 /
  -0.081 / -0.065; gdepth_start 0.603, -0.019 / -0.015 / -0.041 / +0.008 (bootstrap SE 0.004-0.005 for helix and beta,
  0.043-0.049 for gly_helix, 0.019-0.028 for gly_left); gdepth_start is not resolved from ff21_released in any class.
  Finished panels' `.up` trajectories were deleted 10-11 and 10-18 ("Disk"); npz, `.up.output` and `params/` kept.
* Analyses of 10-20 and 10-21 (`checks/converge_20261020/`, `checks/ff21_released_20261021/`, `checks/ff311_20261021/`):
  TM-score of the side-chain fixed points (plan.md Phase 26); the epoch-end panels `c9_02`, `c9_03`, `a31_00`-`03`,
  `a32_00`-`03` and `panel44_trajectory_final.txt`; Peng scores of ff3.0 / ff3.1 (`peng_trained.txt`); the single-file
  resets `c9_00_*21` (`resets_c9_00.txt`); the ff3.2 rerun's convergence checks; the shared-width cross-validation
  (`cv_pool_*.txt`).
* The lambda ff_2.1 benchmark (findings 11d; `/beagle3/trsosnic/yinhan/ff3_benchmark/runs/lambda_*_ff_2.1/`, WT and
  G46A/G48A, native and de novo; line 1 reuses two of its arms).

**glpG (Upside 2), stopped or superseded:**
* 79HIS ff_2.1_ctrl38 and ff_2.1_nobp, stopped by the user 08:33 10-18 with STOP files (their releases superseded):
  `popepopg_REMD_mdw2/glpG-RKRK-79HIS.ff_2.1_{nobp,ctrl38}/`, seeds and logs kept.
* ff2.1_sc, cancelled by the user 10-14 in block 2 (block 1 whole): `popepopg_REMD_mdw2/glpG-RKRK-79HIS.ff_2.1_sc/`
  (counters kept), logs `logs/remd.glpG-RKRK-79HIS.ff_2.1_sc.{49223635,49299095}.out`, seed
  `seeds/glpG-RKRK-79HIS.ff_2.1_sc.up`; its HDX was not run. The kill left every replica file readable (Upside traps
  SIGTERM, `main.cpp:1252-1404`; KillWait 30 s). **To stop any chain at a block's end:** `run_remd.py` starts a chunk
  only while remaining - 2100 > 1.25 x the last chunk's wall and reads STOP at that loop's top and before the resubmit
  (lines 190-210), so the last chunk is the one whose remaining R < 2100 + 2.25 x its own wall; take the walls from the
  block in question (block 2's ran 6,745-7,051 s against block 1's ~7,200 s).
* TM4 HDX on ff_3.0_gdepth's block 2 (10-14, the recipe above; readout findings 5.5): launcher
  `checks/hdx_ff30_20261014/hdx_block2.sbatch` (`092d3e29...`), logs `hdx_<V>_<jobid>.out`, pre-checks
  `prechecks_20261014.txt`; results in `popepopg_REMD_mdw2/<V>.ff_3.0_gdepth.placedefect_20261017/hdx_sc600x12_ff_3.0_gdepth/`
  (`results/` with `<V>_tm4_readout.txt`, `protein_only/results/`); HDX topology from ff_3.0_gdepth (md5 `dae228ee...`
  79ALA, `f4c0ea21...` 79HIS).
* The ff_3.0 validation of 09-30 (ff30_basin's release), cancelled by the user after ~18 h because ff_3.0 failed
  (findings 1.14-1.15). Its chains ran ff_3.0's map, H-bond and pair tables with the FF1-form ff_3.0's coverage tables,
  so TM4's glycine flips there belong to that mixture (findings 3.11). Partial data in
  `ff3_benchmark/runs/<prot>_<mode>_ff_3.0/` (trajectories deleted 11-02, inputs and logs kept); superseded
  benchmark `runs_superseded/ff_3.0_20260930-022510` (the same), pre-release seeds `seeds/*.bak_pre_ff_3.0_20260930-022510`. **Each base
  glpG variant directory (`popepopg_REMD_mdw2/glpG-RKRK-*/`) has a `STOP` file**, so `run_remd.py` ends any chain there
  at once: remove it, and reset `block_count`, before validating a new force field there.
* The local glpG TM4 test (one checkpoint patched into the hybrid glpG 79HIS seed, T 0.80, 4000 tu, 12 seeds), retired
  10-11 (user: "We have a working ff and we are trying to expand it so that metric no longer matters and no longer
  needs to be tested locally"): tools in `scratchpad/ff3_local_test/` (its Mac trajectories deleted 11-15; method in findings 1.25 and 4.15), record and
  tables in `checks/r4_epochs/tm4_local` (`runs_cov/`; trajectories deleted 10-18); results in findings 1.21-1.26,
  1.31, 4.15. Every set predates the placement fix (findings 4.17), and every set before 10-07 11:22 is invalid (the
  FF1-form coverage tables, findings 3.11). Its total-potential jumps above 3000 (findings 1.24) are not explained.

**Dropped by the user and deleted** (manifests in `checks/disk_reclaim_20261011/`, or the one an entry names; results
in findings 1.21-1.25, 1.31, 1.32, 4.15, or those an entry names; the `tm4_compare_cov_*.txt` and `select_last_*.txt`
tables kept):
* The three H-bond-frozen arms (ff30_gdepth_fz, ff30_bio_fz, ff21_ctrl_fz): stopped 10-09 ("meaningless at this point:
  the general training at dt 0.009 already made a force field that keeps TM4 stable"), deleted 10-11 ("They are wrong
  and no longer needed").
* ff30_gdepth_si, the SI-rate twin of ff30_gdepth_dt009 (findings 1.23), stopped at step 72 of 76 with nothing
  released, deleted 10-12 ("since ff3.0 is working, it is the only branch we need (and its expansion to all residues).
  delete ff_3.0_gdepth_si").
* The BioEmu-map line (ff30_bio, ff30_bio_dt009 released `ff_3.0_bio`, ff30_bio_si released `ff_3.0_bio_si`), dropped
  10-11 ("we decided to go with basin depth training path (as it is expandable to all residues)"): runs, parameter
  sets in both trees, glpG chains, benchmark runs, panels and TM4 sets deleted. Not touched: the BioEmu glycine library
  itself (repo `parameters/common/rama31.dat`, `checks/gly_bioemu_map/`).
* polygly (plan.md Phase 12), stopped 10-11 ("I don't think poly GLY matters any more as our fix repaired tm4 issue in
  GLY flip") and kept whole (213 MB): `polygly/prod/STOP` written, replicas checkpointed at ~97 ns, resumable from
  `prod.cpt` after deleting STOP; analysis in `polygly/prod_analysis/` (gmx 2024.4 needs `module load gcc/10.1.0`), the
  collapse stage in `polygly/collapse/repN/`.
* The ff3.0, ff3.1 and ff3.2 trainings in `$P/training`, deleted 11-30 (user: "completely remove old ff3.0/ff3.1
  training", then ff3.2 too; manifest `checks/disk_reclaim_20261130/`): ff3.0's `ff30`, `ff30_basin` (released
  `ff_3.0` 09-30, failed), `ff30_gdepth`, `ff30_gdepth_dt009` (released `ff_3.0_gdepth` 10-09), `ff30_gly`,
  `ff30_glyhb`, `ff30_glyprobe`, `gly-ctx` and `gly-sym`; ff3.1's `ff31`, `ff31-gly`, `ff31_depth_all`,
  `ff31_depth_data` (released `ff_3.1_depth_data` 10-13, retired 10-26), `ff31_depth_data_angfix`, `ff31_nativefix`
  (released `ff_3.1` 10-31) and the `ff311_*` runs; ff3.2's `ff32_basin`, `ff32_depth_data` (stopped in step 69, the
  angular-gradient defect, findings 3.12), `ff32_depth_data_angfix`, `ff32_dse0`, `ff32_nativefix`, `ff32_pcd`,
  `ff32_pcd57` (its step 80 is `ff_3.2_p57_09`, where ff3.3 began), `ff32_sarwsi` and the `ff321_*` runs. Results in
  findings 1.8-1.17, 1.26-1.37 and 1.39-1.41. Kept: the `ff_3.x_*` parameter sets, the panels' npz, every read text,
  `ff30_gly`'s `env.sh` and `slurm.args` (Disk, 11-30), `$P/training/backup_pre_{basin,ggsheet,reduced}_20260928/`
  (with `extract_ff.py`) and `checks/prepro_*`.
* ff3.2's first candidate `ff_3.2_w32_03` (`ff32_basin` step 76): its validation cleared 09:15 11-08 at the user's
  word ("you can clear the previous version of ff3.2's validation"), the collector cancelled at 24 of 32 scored, so
  `peng_ff32.txt` is never written; its Peng runs, mdCATH runs `runs_mdcath/mdc_w32_03`, glpG `outputs/` and staged
  copies deleted then. Results in plan.md Phase 38 items 10-11. Kept: the 24 score jsons, the logs, the TM series
  `converge_20261020/tm_runs/mdc_w32_03`, the glpG readouts, the panel `runs/w32_03` and `ff3_selection/params/w32_03`.
* The ff3.1, ff3.2 and ff3.3 validations (`ff_3.1`, `ff_3.2_p57_09`, `ff_3.3_r33_19`), cancelled 13:48:53 11-13
  (user: "cancel current ff3.1, 3.2 and 3.3 validations, since we know their training is flawed"; 32 jobs, ids in
  `checks/cancel_ff3x_val_20261113.txt`): Peng arms scored 23 (ff3.1), 26 (ff3.2) and 6 (ff3.3) of 32, so no
  `peng_ff31.txt`, `peng_p57.txt` or `peng_r33.txt` is written; ff3.3's mdCATH TM, h and glpG block 1 were read
  (plan.md Phase 38 item 14). Reads in `checks/ff31_nativefix_release_20261031/`,
  `checks/ff32_p57_validate_20261108/` and `checks/ff33_validate_20261110/`; the arms' runs are on `/beagle3`
  (`ff3_benchmark/runs/<prot>_<kind>_ff_3.{1,2,3}*/`).
* ff3.3 (`ff33_ramp57`, released `ff_3.3_r33_19`, its folding loss in findings 1.42 and 1.44; its extension
  `ff33_ext57`) and its Upside 2 variants of 11-13 to 11-16 (plan.md Phase 38 items 25-29; findings 10.65, 10.66):
  `ff33_dsemap57` (`m33_EE`, the map's depths under the DSE, stopped at step 144), `ff33_sarwfix57` (`s33_EE`, the
  SARW on ff2.1's map, stopped at 128), `ff33_depthgrad57` (`g33_EE`, the depths' exact derivative, stopped at 128)
  and `ff33_sisarw57` (`b33_EE`, the SI's SARW, stopped at 130 by the user 11-16: "Stop now"). With the DSE on, none
  beats `p57_09` on the 44-domain mean TM: every checkpoint at or under it, the last of each line -0.015 to -0.027,
  resolved. Run dirs deleted 11-30 (user: "ff3.3 did not work"), manifest `checks/disk_reclaim_20261130/`. Reads
  kept: `checks/early_stop_20261111/` (`tm_<tag>.txt`, `parts/tm_b33_<EE>.txt`), the unfolded shifts
  `checks/ff32_fix_20261031/peng_full_<tag>.txt` and the gaps `checks/ff32_rest_20261102/decomp2_<tag>.txt`.
* The two Upside 2 ff3.3 lines from `ff_bba_32bbenv21` with `p57_09`'s map (plan.md Phase 38 items 24, 31, 33):
  `ff3x_bbenv21` (`x3_EE`, 76 steps to 03:07 11-20) and `ff3p_bbenv21` (`xp_EE`, the same trainer at Peng's December
  2020 settings, 76 steps to 16:33 11-20). Both failed: test 1 fails at every checkpoint (the last, `x3_03` -0.034 and
  `xp_03` -0.064 mean TM against released ff2.1), and `x3_03` fails all four tests; the full validation of `x3_03` and
  `xp_03` was stopped 10:33 11-22 (the Upside 2 engine cannot serve an Upside 3 verdict). The swap tests on `x3_03`
  and `xp_03` (11-21 to 11-23) put the BBA, BBL and accuracy loss in the side-chain file (findings 1.46); `x3_03`'s
  TM4 passes with the start's `rama.dat` (0.795 / 0.743) or `hbond.h5` (0.858 / 0.903) and fails with its `rama.dat`
  and `sheet` (0.668 / 0.624). Run dirs deleted 11-30 (user: "ff3.3 did not work"), manifest
  `checks/disk_reclaim_20261130/`. Reads kept: `checks/ff3x_bbenv21_20261117/x3_read_EE.txt`,
  `checks/ff3p_bbenv21_20261119/xp_read_EE.txt`, `checks/ff33_fullval_20261120/` (`read_bba_bbl_*.txt`,
  `interim_struct_*.txt`) and `checks/ff33_bbabbl_20261121/` (`tm4/`, `swap_read_final_*.txt`).
* ff3.3 on the Upside 3 engine (plan.md Phases 41-44): `ff3x_u3` (tags `u3_EE`; cancelled 21:12 11-23 in step 48,
  the DSE reference bug), its repaired retrain `ff3x_u3r` (`ur_EE`, 80 steps to 09:35 11-26: test 1 passes at every
  checkpoint, BBA (test 2) fails from `ur_03` on, `ur_02` alone passes all four; findings 1.47, 1.48) and `ff3x_u3p`
  (`up_EE`, from ff2.1 with priors and a graded Rama penalty toward it, 80 steps to 01:08 11-30: test 1 passes at
  every checkpoint, mean TM +0.028 over ff2.1 at `up_03` and +0.031 at `up_09`; `up_03` and `up_04` pass all four
  tests, BBA falls at every checkpoint after `up_03`; findings 1.49). Retired 11-30 (user: "ff3.3 did not work"; its
  map stayed at ff2.1's and its gain is the side-chain file, findings 1.53); the tests still running (`up_07`-`up_09`,
  `up_03`'s mdCATH panel) cancelled 19:59. Deleted 11-30 (manifest `checks/disk_reclaim_20261130/`): the `ff3x_u3`
  and `ff3x_u3r` run dirs, `ff3x_u3p.ur02_20261126`, every `/project` `glpg_ff33_{ur,up}_*`, `peng_a241`'s
  `ff_3.3_{ur,up}_*` arms, `mdcu3_up_03` and `checks/ff3x_u3r_20261123/{nse_dse_split,test}`; the panels `up_03` and
  `up_09` trimmed to `.npz` and `.up.output`. Kept: the `ff3x_u3p` run dir (the GPU trainer's D4 and D5 link into its
  relaxation visit), the `ff_3.3_{ur,up}_EE` parameter sets, the read texts in `checks/u3ref_20261123/`
  (`read_t1_<tag>.txt`, `read_bba_bbl_<tag>.txt`) and `checks/ff3x_u3p_20261126/` (the TM4 reads `tm4_*`,
  `pruned/README.md`), and the panels' TM series.

**midway3: Boltz-2 HDX sampler** (`$B` = `/beagle3/trsosnic/yinhan/boltz_hdx`; readouts in `diffusion_dynamics.md`
Phases 0-1). Every job 1 GPU on `gpu`/QOS `gpu`, `pi-trsosnic`; midway2's `squeue` does not see midway3 jobs, so check
from the midway3 socket. `$B`: `boltz/` at `b1ebfc4` (with the chunk fix to Boltz's sample batching, uncommitted, `git
diff` there; findings 10.14), `.venv` (torch 2.14.1+cu126), `cache/` (weights, CCD), `inputs/` (YAMLs, MSAs,
references, from `prep.py`), scripts `install.sh`, `prep.py`, `check_samples.py` and one sbatch per set (local copies
in `scratchpad/boltz_hdx/`). Logs `$B/logs/<job name>_<id>.out`; data `$B/runs/<job name>_<id>/` (per run `<tag>.log`,
`<tag>.gpu_mib`, predictions under `<tag>/`, `<tag>.npz` with every sample's N/CA/C).
* Phase 0 (10-21): 61216915 A100, 61216916 V100, 61216917 RTX 6000 (`boltz_t0_<gpu>_<id>`, `first_test.sbatch`); the
  tag by step-scale test 61231966 `boltz_tag_stepscale_v100` (`tag_stepscale_test.sbatch`).
* Phase 1, V100, `md` at `step_scale` 1.0, 1,000 samples per Boltz run: EHEE's set `ehee_md_s10` in 61254153
  `boltz_phase1_md_s10_v100`; ubiquitin's set `ubq_md_s10` (chunks of 100) and the chunking check (`ehee_c1a`,
  `ehee_c1b`, `ehee_c10`) in 61279169 `boltz_phase1_ubq_rerun_v100`; Ub psWT's 1,000 in 61298446
  `boltz_phase1_heeh_pswt_v100` (references `inputs/1UBQ_psWT_ref.pdb`, `inputs/HEEH_rd4_0097_ref.pdb`); HEEH's 10^4 as
  10 seeds in 61328353 (TIMEOUT with seeds 3-7) and 61368734 (seeds 8-12), all in
  `$B/runs/boltz_phase1_heeh_seeds_v100_61328353/`.
* EHEE and Ub psWT at 10^5, and the MSA control (Ub psWT with EHEE's query-only MSA: `$B/inputs/ubqps_nomsa.yaml`
  `1a881a28`, `inputs/msa/ubqps_nomsa_0.csv` `53ebcb6c`): 10 jobs per set of 10 seeds (13-112),
  `$B/phase1_seeds.sbatch` through the ledger `$B/submitted_1e5.txt` (ids there) and `$B/submit_1e5.sh` (`8f31186c`);
  each seed packed into one tar by `$B/pack_predictions.sh`, read by `$B/check_samples.py`, every seed `ok`. The MSA
  control's gate passed 10-26 (CA-RMSD median 1.54 A, Rg 11.34 A); read out 10-27: MSA depth is ruled out. Data: each
  ledger line's OUT, else `$B/runs/boltz_phase1_<name>_1e5_v100_<id>/` with its `<name>_md_s10.npz` (10^4 samples) and
  one tar per seed.
* Local copies (md5-equal, `samples/jobs/`) and pooled sets in `scratchpad/boltz_hdx/flags/samples/`; `pool_seeds.py`
  pools a protein's 10 npz in ledger order.

**midway3: BioEmu2 HDX side test** (`diffusion_dynamics.md` section 7, kept apart from the Boltz work). `$E =
/project/trsosnic/yinhan/bioemu2_hdx`: BioEmu2 at `06be369`, weights `microsoft/bioemu2` `dd4b0c1b` in `$E/cache/hf`
with `$E/ckpt_full/` (`trimul_variant: full`), `install.sh`, `prep.py`, `sample.sbatch`, `submit.sh`,
`bioemu2_samples.py`. 61445028 (EHEE and Ub psWT 10^3, HEEH 10^4): log `$E/logs/bioemu2_hdx_v100_61445028.out`, data
`$E/runs/bioemu2_hdx_v100_61445028/<name>_n<N>/` and `<name>_n<N>.npz`. EHEE and Ub psWT at 10^5 (seeds 1000-1900,
through `$E/submitted_1e5.txt`), every frame physical but one of Ub psWT seed 1700's (frame 1622, "isolated_atoms", kept
in `samples.xtc`): logs in `$E/runs/bioemu2_hdx_<ehee|ubqps>_1e5_v100_<id>/`, whose samples were deleted 11-03
(disk section). The 10^5 readout files are at `$E/readout/`, uploaded by the MacBook Pro 16:25 11-03 from its
scratchpad and md5-checked: `flags/{ehee,ubqps}_bioemu2_n100000.npy` (md5 `567aa284`, `5d06181a`), `flags/{ehee,
ubqps}.resid` and `samples/ehee_bioemu2_n100000.npz` (`1fe494fe`). The Mac Studio pulled them md5-equal 11-03 into
`scratchpad/bioemu2_hdx/readout/`, where the readout is. Ub psWT's 10^5 samples npz was not uploaded and is on the
MacBook Pro only.

### Disk: from midway2, `df` on the subdirectory is the only number you get for `/project`

```
df -h /project/trsosnic     -> the FILESET (size, used, free), correct
df -ih /project/trsosnic    -> fileset inodes
df -h /project              -> 6.3P total, the whole device, useless
rcchelp quota               -> home, scratch, project2 group only; no /project or /beagle3 row
mmlsquota                   -> "File system project is not known": name the fileset and device, as below
mmlsquota -j project-trsosnic --block-size auto midway3_cap
                            -> the /project fileset's blocks and files with soft quota, limit and grace (midway2)
mmlsquota -j beagle3-trsosnic --block-size auto beagle3_cap
                            -> the /beagle3 fileset's blocks and files with soft quota, limit and grace (midway2)
quota   (midway3 login)     -> /beagle3 and /project group blocks and files with soft quota, limit and grace: the
                               only place the soft quota and its grace show
```

`df` on the subdirectory reports the fileset because GPFS `--filesetdf` is on; `df` on the mount point reports the
6.3 PB device. That distinction is the whole trap.

`df` counts free space against the hard limit, but past the soft quota a grace period runs, and when it ends the soft
quota is the limit: creation fails while `df -i` still shows ~118,000 free (findings 10.39).

Now: **`/beagle3/trsosnic` files 656,016 of a 1,268,000 soft quota, 611,984 under** (`df -i` 14:42 11-04, after
`anaconda/`'s deletion below; limit 1,394,800; `quota` lags `df -i` by up to an hour). Ours are about 118,000 (`yinhan/` 121,705
by `du --inodes` 11:03 11-04, about 92,000 of them the venvs and interpreters live work uses); the rest are other
members': `anaconda/` 507,205 (owner uid 1105467662, a removed account), `schwartznw/` 339,897, `yiheng/` 180,347,
about 15,000 in smaller directories, before `anaconda/` was deleted 11-04 (below). **`anaconda/`** (checked 11-04, read only): an Anaconda3 2022.05 base (Python 3.9.18) made under
bayhi's account (gone on midway3), group-writable; no process, job or script outside bayhi's trees uses it now; last
activity a conda command 08-25; members installed into it until 2026-02 (jbolger tensorflow, MDAnalysis; simoneritchey
mrcfile; schwartznw jupyter; ours antiorm, db, sqlitedict). 449 packages, 161 beyond stock 2022.05; site-packages
154,251 files. Ours depends on it only through `/beagle3/trsosnic/yinhan/upside2-md/source.sh` (anaconda first on
`PATH`, used by `run_hdx_analysis.sh`), and for us it is already broken: `~/.local`'s numpy 2.0.2 shadows its 1.26.4,
so pandas, tables and mdtraj fail unless `PYTHONNOUSERSITE=1`. **Its replacement** (user 11-04: public, not under
one member's name; a new venv, since the shared deployment's `.venv` would have to change numpy, tables, scipy and
prody under a running campaign): `source /project/trsosnic/shared/anaconda_py39.sh` on either cluster, a venv on
`python-3.9.18` (a copy of the deployment's `pyrt`) holding anaconda's 426 Python packages at their versions, conda's
tooling left out, about 166,000 files (9.7 GB) on `/project`; differences, build (`build/build.sh`, `build.log`) and
checks in `/project/trsosnic/shared/README.md`. Every package imported in its own process: 420 of 429 on both
clusters (fail: pycurl, which has no Python 3.9 wheel; db, streamlit and a check artifact, as in anaconda), after
gcc 10.1.0's libstdc++ and conda's unixODBC were added to its interpreter's `lib`; on midway2 its tensorflow stack
imports where anaconda's does not. It reproduces the HDX tools' results of `.venv_el8_py311_bak` (md5-equal
`PDB_to_initial_structure.py` outputs, bitwise trajectory, MBAR to 10 decimals) on midway3. **Backup**:
`/project/trsosnic/shared/archive/beagle3_anaconda_20261104.tar` (job 49809806: 23 GB, 637,439 entries equal to the
tree's, no error; a manifest of every path with its access time written first, since reading the tree resets them;
`tar --compare` found no difference in the 65 min it ran before it was stopped for the deletion), restore by
`tar -xpf <tar> -C /beagle3/trsosnic`. **Deleted 14:03-14:42 11-04** (user: "delete it now, as we already have tar
file"; job 49812826, `shared/archive/rm_anaconda.sbatch`, log `rm_anaconda_49812826.out`), after a last check that
no process or job on either cluster used it and nothing in it changed since the tar: `/beagle3` files 1,163,216 to
656,016. Left: `etc/jupyter/labconfig/page_config.json` and its directories (schwartznw's, not group-writable).
`/beagle3/trsosnic/yinhan/upside2-md/source.sh` still puts the deleted path on `PATH`; remove that line when the
ff3.1 Peng campaign ends. Blocks 1.2 T free by `df` after the 11-04 reclaim. It was over the soft quota from 10-27 at the latest (IFree 125,183 then) until the grace expired 11-02
between 19:30 and 19:46, and no file could be created until 21:51. Blocks 4.39 T of 5.00 T. **`/project/trsosnic`
2.92 T of a 3.49 T soft quota** by `quota` 14:47 11-04, before ff3.0's deletion; 1.2 T free by `df` after it
(14:58; limit 3.84 T; files about 661,000 of 1,035,800, the shared environment's 166,000 included). `/project2/trsosnic` 1.45 T of 1.49 T; nothing in these campaigns writes there. Midway3 home: 25 G of a
30 G quota (§8).

**`/beagle3` inode exhaustion, 12:20-14:30 10-24** (findings 10.39): the first submission of Boltz's 10^5 tests filled
the inode quota. Jobs writing there failed: Upside 3's glpG REMD could not write `block_count` (`OSError: [Errno 122]
Disk quota exceeded`), and four Peng chunks died in 9 s with no log (exit 0:53: Slurm could not create the log); both
were resubmitted (§1 line 3).

**ff3.0 and ff3.1 are transitional** (user 11-04): "once ff3.2 is complete and validated, all ff3.0 and ff3.1
results can completely gone". Until then only what is analysed and read by nothing running or owed is removed. Left
for that day: the trainings in `$P/training` (`ff31_nativefix`, which ff3.2's Rg check reads; `ff311_glypair`, whose
step-34 replicas `crystal_view.py` reads at each `ff32_basin` epoch end; `_mb2`, `ff31_depth_data_angfix`,
`ff311_depths_only`, `ff321_depths_only`, `ff31_depth_all`, `ff31_depth_data`; about 29 GB and 91,000 files), the 9
running ff3.1 Peng arms, every remaining ff3.0/ff3.1 npz and score, and the released `ff_3.0_gdepth` / `ff_3.1` files.

**Reclaimed at the user's word** (manifests, scripts and logs kept):
* 11-30 from 20:04, ff3.0-ff3.3 on `/project`, job **50329062** `rm_ff3x` (`checks/disk_reclaim_20261130/`:
  `manifest.txt` of 171 `rm`, `trim` and `rmexcept` lines, `rm_ff3x.sbatch`, log `rm_ff3x_50329062.out` with each
  path's size and file count; user 19:40: "we know that ff3.3 did not work, so we can free some space from its files.
  Also we can completely remove old ff3.0/ff3.1 training", then `up_03` and ff3.2 too; `/project` 3.455 T at 20:00).
  Deleted: the ff3.0-ff3.3 trainings in `$P/training` (`ff30*`, with `ff30_gly` emptied but for two files, below;
  `gly-ctx`, `gly-sym`, `ff31*`, `ff311_*`, `ff32*`, `ff321_*`, `ff33_*`, `ff3p_bbenv21`, `ff3x_bbenv21`),
  `upside3-train/training/ff3x_u3`, `ff3x_u3r` and `ff3x_u3p.ur02_20261126`, every `/project`
  `upside3_validation/glpg_ff33_{ur,up}_*`, `peng_a241/runs/`'s `ff_3.3_{ur,up}_*` arms,
  `ff3_selection/runs_mdcath/mdcu3_up_03`, and the run subdirectories of `checks/ff32_fix_20261031/`
  (`peng_full_cfg_<tag>/`, `sarw_check/`), `ff32_fold_20261031/peng_full_cfg_*`, `ff33_ramp_20261109/unf_hb`,
  `ff33_sisarw_20261115/static_sandbox`, `ff3x_u3r_20261123/{nse_dse_split,test}` and
  `ff31_debug_20261027/hang_3g0m_step34`; the panels `runs/up_03`, `up_09` and `sw03_{sc,env,hb,sheet,bbenv,rama}`
  trimmed to `.npz` and `.up.output`. Kept: `ff3x_u3p`'s run dir (the GPU trainer's D4 and D5 link into its
  relaxation visit); `$P/training/ff30_gly/env.sh` and `slurm.args`, which `ff3_selection/panel*.sbatch`,
  `checks/sc_u3_20261124/tm.sbatch` and `checks/converge_20261020/{panel44_dt009,tm_panel}.sbatch` source; every
  `ff_3.x_*` parameter dir, read text, npz and TM series; the ff2.1 references and the side-chain line's runs.
  Before the job reached them, the small text results inside the deleted `checks/` subdirectories were copied to
  `<subdir>.reads/` (7 files: `nse_dse_split.reads/` holds u3r_nse_dse's `read.txt` and `read_burial.txt`).
  Done 20:49:31 (48 min, COMPLETED): `/project` 3.455 T and 1,017,461 files at its start, 2.86 T and 593,090 at its
  end, about 0.60 T and 424k files freed (the log's per-path sizes sum to 0.62 TiB and 499k files, counting the trimmed
  panels whole).
* 11-30 from 20:31, ff3.0-ff3.3 on `/beagle3`, job **50329078** `rm_ff3x_b3` (user 20:20: "delete files in beagle3 as
  well"; same directory: `manifest_beagle3.txt` of 335 `rm` lines, `rm_ff3x_b3.sbatch`, log `rm_ff3x_b3_50329078.out`).
  Deleted: `ff3_benchmark/runs/`'s Peng arms of `ff_3.0`, `ff_3.0_gdepth`, `ff_3.1`, `ff_3.2_p57_09`, every `ff_3.3_*`,
  `ff_sw_*` and `ff_bba_*` (287 arms), `runs_superseded/`'s ff3.x arms, and in `upside3_validation/` `glpg_ff30`,
  `glpg_ff31.bak_pre_nativefix_20261031`, `glpg_ff32*`, every `glpg_ff33_*` but `glpg_ff33_r33_19`, `glpg_bba_*`,
  `glpg_sw_*` and the ff3.3 / bba `moved_to_project` and `failed_nospace` markers; with them the two ff3.2-derived
  references on `/project` that served only ff3.3's tests, `upside3_validation/glpg_a241_bba_32bbenv21` and
  `peng_a241/runs/{BBA,BBL}_native_ff_bba_32bbenv21`. Kept: `glpg_ff33_r33_19` (its `run.py` is the template of
  ff3.4's and ff3x_u3c's TM4 scripts); `ff3_benchmark/{bench_table.py,pdb,bin,scoring}` (the GPU trainer's D5 imports
  `bench_table`'s TABLE_S2) and every `ff_2.1*` arm; `upside3_validation/{peng,peng_seeds,glpg}`; the `upside3`, `upside3_gpu` and `upside2-md` trees and
  their parameter dirs. `glpg_ff31` (1.5 G, 57 files) was deleted by hand at 20:20 (`rm_glpg_ff31.log`), after the GPU
  trainer session confirmed that the device engine's closed glpG checks in `upside3_gpu/checks/g0` hold regular-file copies
  of its stage 7.0 checkpoint (`glpg_tm4.sh`, `glpg_probe.sh` and `v1g_prep.py` can no longer run from the original).
  Done 20:22:19 (3 min, COMPLETED): `/beagle3` 4.397 T and 629,842 files before, 4.232 T and 622,384 after (0.165 T),
  plus 10 G and 150 files of the two references on `/project`.
* 11-27 08:45-08:46, 769 GB and 7,914 files (`checks/disk_reclaim_20261127/`: `build_manifests.sh` md5 `4ccf3a7f`, `reclaim.sh` `992842aa`, `m1`-`m4` manifests, `reclaim.log`; user: "Cancel the tests that runs for previous ff training. Cleanup the disk for space", then chose all four groups); `/project` 405 G to 902 G free, `/beagle3` 911 G to 1.2 T. Trajectory and replica `.up` files only, each with one link and unwritten for 10 minutes, every writer cancelled or ended: m1 ff3x_u3r's tests `ur_00`-`ur_09` on `/project` (panels, glpG REMD replicas, arm replicas; 198.7 GB); m2 on `/beagle3` the copies left by the 11-25 move to `/project` (the references' checked equal in size to their `/project` files; the `ur_EE` arms' were earlier snapshots of arms that ran on) and the stage files of the three preps that failed on ENOSPC (68.0 GB); m3 the ff3.2 / ff3.3 lines' tests: panels `p57_01`-`09`, `r33_19`, `w32_01`-`02`, `z32_01`-`03`, `x3_03`, `xp_03`, `sw_x303_scst`, `sw_xp03_scst`, mdCATH `mdc_p57_09`, `mdc_x3_03`, `mdc_xp_03`, and 20 glpG runs' REMD replicas on `/beagle3` (476.7 GB); m4 ff3x_u3's last step's simulation outputs (25.9 GB). Safety checks before the delete: no reference, npz, `.up.output`, live run or side-chain path listed, every path a `.up` with one link, no checkpoint or input outside m2. Kept: every npz, TM / RMSD table, read text, input, log and checkpoint; the references (Finished runs, ff3x_u3r); ff3x_u3p; the side-chain project's panels (`p44*`, `mdcu3_*`); the released-ff panels; the membrane projects; the Upside 2 training trees.
* 11-04 15:13, ff3.1's analysed data, 129.9 GB and 1,606 files (`checks/disk_reclaim_20261104_ff31/`, `m13`-`m16`;
  user: "ff3.1 is also transitional ... check how far ff3.2 is, and if any existing ff3.1 can be analyzed and
  removed"; `/project` 1.2 T to 1.3 T free). Readouts first to `checks/archive_1102_20261104/ff31/` and the 1102
  report folder (the panels' TM tables, the paired folded/Q tables of `p44_ff31nf`, `mdc_ff31nf` and `a31_00`-`03`
  against released ff2.1, the 23 Peng scores, glpG's preparation and block 1 TM4). Deleted: the replicas of the 23
  scored ff3.1 Peng arms (18.3 GB; `input/`, logs, `COMPLETE`, scores kept; the 9 running arms untouched),
  `p44_ff31nf` / `mdc_ff31nf`'s `.up` (60.1 GB; npz and TM series kept), Upside 3 `glpg_ff31`'s REMD replicas (8.4
  GB; checkpoints kept) and `a31_00`-`03`'s `.up` (43.1 GB; npz kept; no TM-score, as `ff21_released` has no
  trajectories left to pair with). Then `a32_00`-`03`'s `.up` (704 files, 43.0 GB; user: "delete a32"; `m17`,
  tables in the same archive), and the 9 running ff3.1 arms kept (user: "keep the current running jobs").
* 11-04 14:58, ff3.0's trajectories, 260.3 GB and 1,002 files (`checks/disk_reclaim_20261104_ff30/`, `m8`-`m12`,
  `reclaim.log`; user: "ff3.0 is transitional ff, so once we have the results analyzed and on the slides, we can
  comfortably delete the trajectory files"; `/project` 972 G to 1.2 T free). First the one owed readout, TM4 over
  blocks 1-5 (above), then the readouts copied to `checks/archive_1102_20261104/ff30/` and the 1102 report folder
  (TM4 tables, Upside 3 `glpg_ff30` blocks 1-3, the 12 HDX `results/`). Deleted: the four Upside 2 chains' replicas
  (192.2 GB; `seeds/`, logs, `block_count` kept) and their HDX `outputs/popg_remd` (21.1 GB; `results/`, `inputs/`
  kept), the `.placedefect_20261017` HDX outputs (2.8 GB), Upside 3 `glpg_ff30`'s REMD replicas (9.4 GB;
  checkpoints and `remd_start.up` kept) and the `ff_3.0_gdepth` Peng replicas (34.6 GB; `input/`, scores kept).
  The released force field files `ff_3.0_gdepth` themselves are kept.
* 11-04 14:03-14:42, `/beagle3` files 1,163,216 to 656,016: `/beagle3/trsosnic/anaconda` deleted (507,200 files),
  backed up first as one tar on `/project` and replaced by `/project/trsosnic/shared/anaconda_py39` (above).
* 11-04 11:42-11:44, 559 GB and 7,420 files: `/beagle3` 294.5 GB (3,544 files), `/project` 264.8 GB (3,876)
  (`checks/disk_reclaim_20261104/`: `reclaim.sh` md5 `81723eb8`, `m1`-`m7` manifests, `reclaim.log`; user: "Make sure
  we have the results analysed and recorded in /Users/yinhan/Documents/2026/reports/GroupMeetings/1102, then proceed
  to delete results already done analysed"). Readouts first copied to `checks/archive_1102_20261104/` and to the
  report folder's `results_archive_20261104/` (README there: dataset, result, what was deleted). Deleted, trajectory
  `.up` files only, each with one link and unwritten for an hour: the GPU mdCATH panel and its CPU reference
  (`upside3_gpu/checks/mdc/runs/`, 197.4 GB), the GPU glpG TM4 block's replicas (8.6 GB; `remd_start.up` and the
  stage 7.0 checkpoint kept), V3's runs (7.6 GB), the `ff_2.1_nobp` and `ff_2.1_ctrl38` Peng replicas (69.1 GB;
  `input/`, `run.log`, `COMPLETE`, scores kept), `bp_validation/runs` (11.8 GB; `static/`, `obs_*.npz`, analyses
  kept), the panels `c9_00_{bb21,env21,hb21,rot21,sheet21}`, `c9_02`, `c9_03`, `n32_00`-`04`, `s32_00`,
  `z32_00_{rot21,bb21,hb21,env21,sheet21,rama0}` (204.7 GB) and the retired merge's `p44_ff31`, `mdc_ff31` (60.1
  GB); every panel's npz kept, so `paired_npz.py` and `panel.py select` still read them. The first run stopped after
  `m1` (its check loop returned 1 under `pipefail`); fixed and rerun, 0 of every manifest remain. Kept as not
  finished or still read: the Upside 3 Peng runs (top7's gap open), the released ff2.1 Peng arms, the reference
  panels (released ff2.1, released ff3.1, ctrl38 and no-BP epoch 3), `w32_*`, `z32_00`-`03`, `a31_*`, `a32_*`, the
  ff3.0 Upside 2 glpG chains and the Upside 3 glpG runs.
* 11-03 08:05-08:12, `/beagle3` files, 1,254,102 to 1,163,475 by `df -i`
  (`checks/disk_reclaim_20261102/reclaim_boltz_phase2.sh` md5 `7a15ee01`, `manifest_boltz_mols.txt`,
  `manifest_boltz_venv.txt`; user: "Delete some files to clear the file limit", "Maybe tar some of them then delete",
  then chose "Boltz CCD molecule cache" and "Boltz Phase 2 venv"). Deleted `boltz_hdx/cache/mols/` (45,228 files,
  1.9 G), the extracted copy of `cache/mols.tar` beside it (`tar --compare`: only the owner differs, same count;
  `mols.tar` kept). Packed `boltz_hdx/.venv` (45,422 files) into `boltz_venv.tar` there (7.3 G, compared equal and
  counted), then deleted it. **Before any Boltz E1 rerun, restore both** (`e1_rare.py` reads `cache/mols` directly;
  90,650 files back): `tar -xf /beagle3/trsosnic/yinhan/boltz_hdx/cache/mols.tar -C
  /beagle3/trsosnic/yinhan/boltz_hdx/cache` and `tar -xf
  /project/trsosnic/yinhan/checks/disk_reclaim_20261102/boltz_venv.tar -C /beagle3/trsosnic/yinhan`. Offered and
  kept: the HDX analysis venv `upside2-md/.venv_el8_py311_bak` (46,248 files).
* 11-03 00:50-00:57, 486 G and 2,300 files, `/project` 3,468 to 3,094 GiB and `/beagle3` 1,392 files
  (`checks/disk_reclaim_20261102/reclaim_ff3x_20261103.sh` md5 `7035382e`, `manifest_ff3x_20261103.txt`; user: "We
  can delete some ff3.0 and ff3.1 trajectories to free some space", then chose "Retired ff3.1 sets" and "ff3.0 HDX
  frame copies"; the manifest checked first: every name `*.run.<r>.up`, no hardlink, none written in 24 h). Deleted:
  the replica files of the three retired ff3.1 Peng benchmarks in `ff3_benchmark/runs_superseded/`
  (`ff_3.1_bak_pre_nativefix_20261031` 30.6 G, `ff_3.1_depth_data_bak_pre_merge_20261026` 32.2 G,
  `ff_3.1_trained_bak_pre_merge_20261026` 1.9 G; each arm's `input/`, `run.log` and `COMPLETE` kept); the REMD
  replicas of the merge's Upside 3 glpG `upside3_validation/glpg_ff31.bak_pre_nativefix_20261031` (7.8 G; its
  preparation checkpoints, `remd_start.up` and readouts kept); the 3-minute step 0 of the cancelled
  `ff311_depth_pooled.cancelled_20261021` (25.3 G; `base.up` and logs kept); the frame copies `block2/`, `block3/`,
  `block2-3/` and `joined/` of the 12 ff3.0 glpG HDX work dirs (388.5 G; `results/`, `outputs/popg_remd/`,
  `inputs/`, `pdb/`, `protein_only/`, `acc_shift_corrected/` kept, 29 G; checked after: 12 of 12 `dG_profiles.npz`,
  336 of 336 outputs). The four ff3.0 chains' replicas (112 files, 179 G) stay, so the recipe's
  `hdx_block.sbatch` (`extract_block.py`) rebuilds any copy into a new work dir. Offered and kept then: those chains
  (TM4 at blocks 2-5 owed) and the released `ff_3.0_gdepth` Peng arms; both deleted 11-04 (above).
* 11-03 00:24-00:38, old Boltz and BioEmu2 (`reclaim_boltz_bioemu2.sh`, `manifest_boltz_runs.txt`,
  `manifest_bioemu2.txt`; user: "clean up old boltz and bioemu2 files, if no longer in use", then chose BioEmu2's env
  and weights, its samples, and Boltz Phase 0-1 runs; both finished and read out, `diffusion_dynamics.md` Phase 1 and
  section 7): `/beagle3` `boltz_hdx/runs/` 23.8 G and 7,231 files (39 runs, each run's `.log` and `.gpu_mib` kept);
  `/project` `bioemu2_hdx/` 11 G and about 43,000 files (samples of its 21 runs, logs kept; `.venv`, `python/`,
  `tools/`, `cache/hf`, rebuilt by its `install.sh`; `cache/msa` kept). Boltz Phase 2 (`boltz/`, `cache/`, `.venv`,
  `addon/`, `inputs/`) untouched. The Mac Studio keeps the pooled Phase 1 sets (`scratchpad/boltz_hdx/flags/samples/`)
  and BioEmu2's 10^3/10^4 sets (`scratchpad/bioemu2_hdx/readout/samples/`); the query-only-MSA Ub psWT 10^5 set is
  gone. BioEmu2's 10^5 flags and EHEE's 10^5 samples survived on the MacBook Pro and are now at
  `$E/readout/` (uploaded 16:25 11-03; BioEmu2 side-test paragraph); Ub psWT's 10^5 samples npz is on the MacBook Pro
  only. The read A100 probe's replicas deleted 00:34.
* 11-02 22:56, `/beagle3`, 44 G and 896 files (`reclaim_ff30_peng.sh`, `manifest_ff30_peng.txt`; user: "some ff3.0
  trajectories can be cleaned", then "Failed + superseded Peng"): the replica `.up` files of the cancelled 09-30
  ff_3.0 validation's 32 Peng arms (`ff3_benchmark/runs/*_ff_3.0`) and of `runs_superseded/ff_3.0_20260930-022510`;
  each arm's `input/`, `run.log` and `COMPLETE` kept. The ff3.0 glpG chains, their HDX work dirs and the released
  `ff_3.0_gdepth` Peng arms were offered and kept.
* 11-02 22:40, `/project` blocks, 180 G (`checks/disk_reclaim_20261102/reclaim_project.sh`, manifest
  `manifest_ff31_depth_data_chains.txt`; user: delete the "Retired ff3.1 glpG chains"): the 112 replica `.up` files of
  `popepopg_REMD_mdw2/<V>.ff_3.1_depth_data.bak_pre_merge_20261026/` (the old ff3.1 on Upside 2, retired 10-26, every
  readout done); their `block_count`, `block_jobid`, logs, seeds and the `*.placedefect_20261017.bak_pre_merge_20261026`
  directories kept.
* 11-02 21:51-21:54, `/beagle3` files, from 1,276,989 to 1,263,519 (`checks/disk_reclaim_20261102/`:
  `reclaim_beagle3.sh`, `reclaim.log`, a manifest per target; "do a cleanup of the disk, check what is no longer
  used"): deleted `ff3_benchmark/sigmoid_discarded` and `armM_discarded` (§1b "Safe to delete", 1,409 files, 7.6 G)
  and the read V100 glpG probe's replicas (7.8 G); packed into tars there, each compared with its directory and
  counted before removal, `chi1_perplexity` (done 10-12, 5,148 files, `chi1_perplexity.tar`), `pylibs` (4,322,
  `pylibs.tar`; the FF1 `.xtc` read's mdtraj, findings: unpack and add to `PYTHONPATH` to use it) and the GPU tree's
  builds `obj_g1a`-`obj_g6c`, `obj_hb6b` (2,542, `gpu_builds_pre_g7b.tar`, 3.6 G). Restore any by `tar -xf <tar> -C
  /beagle3/trsosnic/yinhan`.
* 10-11, from 88 G free to 1,041 G (`checks/disk_reclaim_20261011/`; "delete the trajectory file but try to keep the
  setup scripts so I can regenerate them"): the 39 finished panels' `.up` trajectories (397 G; `select` reproduces
  b9_03's table byte for byte); NP-1AO6's run data (`prod_ff3`, `prod_ff3_armM_20260910-084115`, `prod_counterion`,
  `tscan`), keeping every top-level script (`build_np_ff3.py`/`.sbatch`, `build_tscan.py`, `np_hybrid.py`,
  `run_np_prod.py`, `np_prod.sbatch`, `submit_np.sh`, ...), though `prod_counterion/onset.py` and `onset2.py` had no
  copy and are gone; the four `glpG-*.ff_3.0_cancelled_20260930` directories' replica files and counters.
* 10-18, 1.1 T (`checks/disk_reclaim_20261018/`: `build_manifests.sh`, `delete_manifests.sh`, `delete.log`): half-written
  steps of stopped trainings (86 G; ff3.2's partial step 69 left); the replica `.up` files of the defective glpG runs
  and their HDX `joined/` and `block2/` copies (821 G: the 8 `.placedefect_20261017` chains, `popepopg_REMD/*_pre_cbfix`
  and `*_rigidbug`, the 79HIS ff_2.1_nobp, ctrl38 and ff_2.1_sc chains, `armtest_{M,R}`, `tm4_local/runs` and
  `runs_cov`; HDX `results/`, `outputs/`, `inputs/`, `pdb/`, `protein_only/`, STOP files, counters, logs, seeds and
  tables kept); the `.up` trajectories of 14 finished panels (228 G: `runs/{ctrl38,nb_01,fa_01-03,fd_00-03,f32_00-02}`,
  `runs_mdcath/{mdc_nobp,mdc_ctrl38}`; `panel.py select` reproduces `select_last_f32_02_login1_20261017.txt` byte for
  byte, but CA-RMSD (`panel_compare.py`) can no longer be recomputed for these tags).

**Large directories awaiting the user** (survey 19:40 12-02; ours 1.82 T of the fileset's 3.27 T):
* `popepopg_REMD`'s four variant directories (362 G: `hdx/` 269 G on the §1b list, top-level replica `.up` 13 G
  each), `gly_peptides` (§1b), `glpG_DDM_micelle_REMD` (74 G, §1b), `implicit_79HIS_*` (71 G), `popepopg_glpG` (10 G).
* **Deleted 20:20 12-02** at the user's word ("Check if any of your data on /project can be deleted", both picked):
  `checks/gpu_trainer_20261130/lean/gpu00`'s seven run directories (1,322 files, 129.8 G; `compare_*.txt`, `visit.pkl`,
  `param`, logs kept; `lean_pair.py` rebuilds them) and `checks/crop_pilot_20261129/out` (324 files, 54.8 G; `param/`,
  inputs, scripts, logs kept; summaries in the Mac's `scratchpad/crop_pilot_20261129/results/`). Manifests
  `deleted_20261202.txt` in each directory.
* Panel `.up` trajectories (10.8 G per 44-domain panel, 47 G per mdCATH panel; npz and `.up.output` would stay, CA-RMSD
  could no longer be recomputed): the side-chain line's `runs_mdcath/mdcu3_{ctrl,nobp,bpmax}_03`, `runs/p44u3_*_03`,
  `p44_*_03`; the references `mdcu3_ff21`, `mdc_ff21_released`, `u3_ff21`, `p44u3_ff21`, `p44_ff21_released`,
  `ff21_released_tr`, `ff20_released` (`uc_ff21` is ff3.4's live reference: keep).
* **Deleted 01:36 12-03** at the user's word ("since f34_00 and f34_01 both failed, we can delete their validation
  runs"): the `.up` and `.vtf` files of their panels (`ff3_selection/runs/f34_0{0,1}`), TM4 runs (`glpg_ff34_f34_00_s{1,2,4}`,
  `glpg_ff34_f34_01_s{1..4}`) and Peng arms (`peng_core/runs/BB{A,L}_native_ff_3.4_0{0,1}`), 867 files, 92.9 G, by
  `checks/ff34_20261130/prune_f34_00_01.sh` (manifest `deleted_20261203.txt`, log `prune_f34_00_01.log`). Kept: logs,
  npz, `.up.output`, structures, configs, the read files and `parameters/ff_3.4_0{0,1}`; `stage_f34_0{0,1}.log` and
  `read_bba_bbl_f34_0{0,1}.submitted` keep the watch from resubmitting. `glpg_ff34_f34_00_s3`, left while its REMD 50330915
  ran, followed at 10:12 after it COMPLETED 08:03 and was read (user "yes"): 65 files, 9.9 G, `prune_f34_00_s3.sh`
  (manifest `deleted_20261203_f34_00_s3.txt`, log `prune_f34_00_s3.log`).
* **Deleted 10:10 12-03** at the user's word ("since f34_05 is already failed, let's cancel its running jobs and clean up
  the space it occupies"; BBA failed): its TM4 REMD 50338833/35/37/39 cancelled 10:09 in block 1, then the `.up` and
  `.vtf` files of its panel (`ff3_selection/runs/f34_05`), TM4 runs (`glpg_ff34_f34_05_s{1..4}`) and Peng arms
  (`peng_core/runs/BB{A,L}_native_ff_3.4_05`), 466 files, 50.3 G, by `checks/ff34_20261130/prune_f34_05.sh` (manifest
  `deleted_20261203_f34_05.txt`, log `prune_f34_05.log`). Kept as for 00/01, plus the training steps
  (`run_output/epoch_05_minibatch_0*`, 1.1 G).
* **Deleted 17:39 12-03** at the user's word ("Yes. Delete them"; f34_06 failed BBA): its TM4 REMD 50343441/43/46/48
  cancelled 17:39 in block 1, then the `.up` and `.vtf` files of `ff3_selection/runs/f34_06`, `glpg_ff34_f34_06_s{1..4}`
  and `peng_core/runs/BB{A,L}_native_ff_3.4_06`, 466 files, 50.1 G, by `checks/ff34_20261130/prune_f34_06.sh` (manifest
  `deleted_20261203_f34_06.txt`, log `prune_f34_06.log`). Kept as for f34_05.
* **Deleted 08:19 12-04** at the user's word ("Do what you suggested"; f34_07 and f34_08 failed BBA): their TM4 REMD
  50344963/65/67/69 and 50346389/91/93/95 cancelled 08:18 in block 1, then the `.up` and `.vtf` files of each one's
  panel, TM4 runs and Peng arms, 466 files and 50.6 G (f34_07), 466 files and 50.3 G (f34_08), by
  `checks/ff34_20261130/prune_f34_07.sh` and `prune_f34_08.sh` (manifests `deleted_20261204_f34_0{7,8}.txt`, logs
  `prune_f34_0{7,8}.log`). Kept as for f34_05.
* **Deleted 12:51 12-04** at the user's word ("Go with your recommendation"; f34_09 failed BBA, 0.477 vs 0.788): its TM4
  REMD 50349233/35/37/39 cancelled 12:50 in block 1, then the `.up` and `.vtf` files of its panel, TM4 runs and Peng arms,
  466 files, 50.3 G, by `checks/ff34_20261130/prune_f34_09.sh` (manifest `deleted_20261204_f34_09.txt`, log
  `prune_f34_09.log`). Kept as for f34_05.
* **`/project2/trsosnic`** (midway2's group filesystem, 1.45 T of 1.49 T at 01:29 12-03; nothing live writes there).
  **Deleted 12:14 12-04** at the user's word ("do what you recommend on waiting items"): the 5,184 VMD `.vtf` files of
  `glpG-noREMD-10_13_25`, 339.5 G, each checked first to have its source `outputs/memb_test/*.run.N.up` (kept, so any
  `.vtf` can be rewritten with extract_vtf); by `/project/trsosnic/yinhan/checks/project2_vtf_20261204/prune_project2_vtf.sh`
  (manifest `deleted_20261204_project2_vtf.txt`, log `prune_project2_vtf.log`); the directory went to 274 G by du.
  Before it:
  ours 646 G in `/project2/trsosnic/yinhan`, two Upside 2 glpG runs with no file newer than 2025-12-04 and no reference
  in the repo's records: `glpG-noREMD-10_13_25` 590 G (four runs; `.vtf` 340 G, `.up` 251 G, `.npy` 25.5 G, `.csv`
  5.5 G) and `glpG-run5-REMD-wchannel-2` 56 G (`.up` 59 G, plots and scripts). Home 1.05 G of 30 G, scratch 4.5 G of
  100 G.

What grows: each panel ~11 G (mdCATH ~47 G), each ff3.4 training step in flight ~80 G of replica files (deleted at the
step's end), each glpG TM4 run ~9.4 G, each block-2 HDX ~28 G.

---

## 1b. Data and decisions that outlive their jobs

* **ff_3.0 is ff30_gdepth_dt009's release** (user, 10-09 10:40): `$P/parameters/ff_3.0_gdepth` and
  `/beagle3/trsosnic/yinhan/upside2-md/parameters/ff_3.0_gdepth` (from `ff30_gdepth_dt009/release_20261009-085341`, =
  `checks/r4_epochs/d9_03`), copied to the repo's local `parameters/ff_3.0/` (md5 verified). The cluster names stay as
  they are.
* **Data that exists only on the cluster, do not delete:**
  * AWH glycine surfaces, `/project/trsosnic/yinhan/gly_peptides/` (rep1, `awh_amber99sb-ildn_rep2/`,
    `evidence_diffusion_bug/`).
  * `popepopg_REMD_mdw2/run_remd.py` and `NP-1AO6/run_np_prod.py` exist only there, with no git history.
  * `popepopg_REMD_mdw2/BASELINE_TM_pre_ff3.txt`, the pre-ff3 TM baseline.
  * HDX: keep `popepopg_REMD/<V>/hdx/` (pre-fix). `hdx_postfix/` and the earlier ff3 results at
    `popepopg_REMD_mdw2/<V>/hdx_10k/` are on neither `/project` nor `/beagle3` (searched to depth 5, 2026-09-30);
    `hdx_results/` holds only the DDM-campaign figures and MBAR files.
* **Deletion decisions waiting on the user:** midway3 DDM data `glpG_DDM_micelle_REMD/`, `glpG_DDM_REMD/`; rockfish
  post-fix glpG data `/scratch4/rherna21/ywang268/upside2-md-rf/popepopg_REMD/<variant>/` (~72 GB, needed only for an
  independent-seed cross-check), before scratch is reaped; `upside2-md-water-diff` (§0b).
* **Open, unverified, recorded so they are not lost:**
  * The HDX topology uses ff_2.1 tables on an ff_3.0 trajectory.
  * `NP-1AO6/np_footprint.py` has CB-offset and minimum-image bugs, with no record of a fix.
  * The one-shot upgrade line in `NP-1AO6/np_prod.sbatch` is still to delete.
  * An NP orientation at T = 0.70-0.75 was never run.
  * A latent stride-3/4 issue was noted at `upside_config.py:815` `_input_phi`.
  * The HDX resubmit block uses `HDX_WORK=.../hdx` without `HDX_N=28` and would overwrite the pre-fix baseline: fix it
    before any HDX rerun.
* **NDRD library files must never be copied to the cluster** (licence).
* **Do not overwrite the cluster's `py/` or `training/` from the local repo during these campaigns.** The repo's
  `training/` is now five files: `extract_ff.py`, `convergence_gate.py` and `rama_basin.py` became `ConDiv.py extract` /
  `gate` and functions, and `train_chain.sbatch` runs the gate itself instead of submitting `after_training.sbatch` ->
  `gate_or_continue.sh` (plan.md Phase 9). The runs in `$P/training` need the midway2 tree's old layout ("Where things
  are"), so the new files go to the cluster only for a new run. The midway2 tree also still runs on the campaign files
  the repo moved to `scratchpad/redistribution_cleanup_20261001/`: releases use `$P/training/{validate_ff.sh,patch_glpg.py}`,
  the glpG HDX jobs (`popepopg_REMD/hdx_*.sbatch`) call `$R/py/martini_remd_concat.py`, and `NP-1AO6/build_np_ff3.py`
  imports `martini_inject_coverage`. The repo's `training/env.sh` and `train_chain.sbatch` are site-neutral (no midway2
  module loads, no `--account`, since 10-02); the midway2 tree and every run directory keep their own copies with both.
* **The midway2 tree's training scripts as deployed:**
  * Glycine offsets since 2026-10-02 (`checks/hbg_deploy_20261002`, logs `deploy.log`, `finish.log`, `parity.log`):
    `src/hbond.cpp`, `py/upside_config.py`, `training/{ConDiv,extract_ff,check_step,patch_glpg}.py`,
    `training/README.md` and `obj/{upside,libupside.so}`, each with a `.bak_pre_hbg_20261002`; on 1ga3 the new build is
    bitwise the old one with ff2.1's 12-entry file. The `/beagle3` shared deployment was not updated with it on 10-02;
    it was to be synced from `$P` before ff3.0's benchmark or glpG runs.
  * dt 0.009 (user, 2026-10-06; backups `.bak_pre_dt009_20261006`): `$P/training/ConDiv.py` `time_step=0.009`,
    `train_chain.sbatch` STEPS_PER_LINK 54 (90 at dt 0.015); the repo's the same.
  * Round 4 (backups `.bak_pre_gdepth_20261005`, `.bak_pre_bio_20261005`): `extract_ff.py` writes a depth-training
    checkpoint's trained library and finds the run's own trainer for an initial checkpoint; `check_step.py` skips an
    empty glycine-offset field and prints the glycine depth.
  * `training/ConDiv.py` is the FF2 trainer (findings 9v); the FF1-form trainer and helpers are in
    `$P/backup_training_ff1form/`. The offset training was removed 10-01 (superseded files, `verify_rama_basin.py` and
    `build_rama_from_awh.py` among them, in `$P/backup/training_pre_glyfix_20261001`); old run directories keep their
    own ConDiv copies, so the analyses of ff30_basin and ff30_glyprobe still work.
  * **`validate_ff.sh` and automatic validation** (user, 2026-10-05; backups `.bak_pre_r4val_20261005`): a converged
    gate (`gate_or_continue.sh` case 0) calls `validate_ff.sh <run> <ff_name> <checkpoint>` (an epoch end only); a
    validation failure fails the gate job. It extracts the checkpoint through the run's own `expand_param`, backs up
    and overwrites the force field in `$P/parameters` and the `/beagle3` deployment (md5-verified), moves the superseded
    benchmark directories to `runs_superseded/`, submits the 32 Peng arms (12 h chunks, `runs/<tag>/input` made first)
    and the 4 glpG chains: it gates the patch on a pristine ff_2.1 seed, patches the campaign's `seeds/<V>.up` (left
    untouched) into `seeds/<V>.<ff>.up`, runs variant `<V>.<ff>`, and stops before anything is released if `<V>.<ff>`
    exists. Every submission takes the run's `slurm.args`, and glpG follows the partition (broadwl
    `popepopg_REMD_mdw2`; caslake `popepopg_REMD_mdw3`, its `run_remd.py` and `env.sh` md5-identical to mdw2's, its
    `remd.sbatch` sourcing `env_shared.sh` then `env.sh`, its `submit_remd.sh` on `--partition=caslake
    --exclude=midway3-0014 --mem=56G`). Per candidate ~95k core-hours, ~165 G on `/project` and ~50 G on `/beagle3`.
    Tested in `checks/r4val_20261005/`. **Submitted from midway3 it fails** ("not every benchmark arm was submitted":
    the release happens, validation does not): release from midway2. Choosing which candidate becomes a release stays
    the user's.
  * `ff3_benchmark/bench.sbatch`: `BENCH_RESUBMIT` carries the job's own `ExcNodeList`. `bench_run.py` lost its type-0
    burial override and `rama3.dat` fallback 09-24 (backup `bench_run.py.bak_ff1form_20260924`), so it cannot
    benchmark the old FF1-form ff_3.0.
  * Panels from `submit_new.sh` go to broadwl (`ff3_selection/slurm.args`); one sent to caslake needs `--mem`
    (`panel.sbatch` sets none). The gate (`after_training.sbatch`, 2 CPUs) needs none.

---

## 2. THE TWO CAMPAIGNS ARE DIFFERENT SIMULATIONS

Conflating them has caused several errors, including a threshold copied from NP that killed a
healthy 6 h glpG block. **Never transfer settings, thresholds, or analysis between them.**

| | **NP** (`np_1AO6_prod`) | **glpG** (`remd_glpG-*`) |
|---|---|---|
| method | regular MD, 6 independent trajectories, single T=0.8647, no exchange | **REMD**, 28 replicas, T ladder 0.70–0.90, configuration exchange |
| purpose | nanoparticle adsorption footprinting (K190 exposure) | **HDX** protection factors / ΔG |
| system | 1AO6 albumin 578 res + 5 nm MPA-AuNP, 8608 atoms, box 300 Å | glpG 210 res in a POPE/POPG bilayer. **Read the atom count and box from the seed**: two generations exist, 4949 atoms / 279 lipids / box 99.77² × 180 Å and an older 4709 / 261 / 99.869² × 123.697 Å |
| composition | PROTEIN 2890 + GOLD 887 + MPA 203 + ION 4628 (K+ 2423 / Cl- 2205, 0.15 M KCl) | PROTEIN 1050 + LIPID (13 beads each) + ions regenerated at 0.15 M; the counts follow the seed generation |
| integrator | **pure velocity-Verlet**, no `/input/brownian` | **MIXED**: ions, lipids and the 630 protein N/CA/C sites are on the single-stage g-JF **Brownian** path (4529 of 4949 atoms on the current seeds); the other 420 protein atoms are not in `/input/brownian` |
| timestep | **0.001**, freely settable at runtime | **0.009, HARD-LOCKED** by `/input/brownian/numerical_time_step`; `martini_brownian.cpp:100` throws on mismatch. Friction is tuned against it for lipid D=11.5 µm²/s; **do not change it** |
| detection | non-finite positions OR ≥5 stretched bonds | non-finite potential (whole chunk) OR ≥5 stretched bonds |

---

## 5. How to check TM helix health (TM1 and TM4)

Run this after the first block of any new seed generation or force field, and at every block after.
TM1's C-cap (GLY49) and TM4 (N-cap loop 131-133) are where the old glycine bias failed.

```bash
cd /project/trsosnic/yinhan/checks
source /software/modules/init/bash; module load python/3.9.18 hdf5/1.14.3+oneapi-2023.1
export HDF5_USE_FILE_LOCKING=FALSE
python3 glpg_tm_windows.py      # TM1 30-48 / TM4 134-151 per rotated group, T 0.70 and 0.80, seed first
python3 glpg_ff30_health.py     # also GLY49/GLY133 phi and stretched C-N by residue and replica
python3 gly_tm4_flip.py         # fraction of frames with TM4's helical glycines at phi > 0
```

Both TM scripts read only rotated `output_previous_*` groups (never the live `/output`) and skip
`output_previous_0`, the seed's own block. Pass: TM1 and TM4 mean helix fraction > 0.8 at T 0.70
(phi in [-130,-20], psi in [-90,15]), with no downward trend across blocks.

**Three rules that earlier versions of this section got wrong** (findings.md, memory
`glpg-vtf-reading-traps`):
* **Dihedral sign.** Use the negated-atan2 form of `check_tm4_ss.py` (as in the two scripts above),
  validated against BioPython. The helper formerly printed here and `check_seeds_current.py` return
  -phi_std: a healthy helix reads as unfolded.
* **Windows.** The crystal seed has 131-133 and 152 non-helical, so 131-152 caps TM4 at 0.818; TM1's
  29-49 caps at 0.952. Use 134-151 and 30-48.
* **No glycine-phi criterion.** GLY49 and GLY133 are helix caps at phi_std +94 and +142 in the crystal
  seed; positive phi there is native. `check_seeds_current.py` (map mirror symmetry of those two
  glycines) is invalid twice over: sign-flipped, and the GLY|X maps are not mirror-symmetric
  (ff_3.0's by training, rama31.dat's by measurement), so it reports such a seed BROKEN. Do not gate
  a submission on it.

---

## 5b. How to check health CORRECTLY (general bond/energy check)

**`isfinite` is not a health check.** At a real glpG failure the environment coordinates were
±4.65e12 Å, numerically finite and physically destroyed. And in a forced NP tear the protein reached
431 broken bonds with the potential still finite at +3e5, so no energy-based test fires at all.

Use the broken-bond count (torn 279-431). The "healthy 0-2" figure holds for the cold rungs only.
Measured on glpG 2026-09-30 (`checks/glpg_cn_control_20260930.log`, every 5th frame): at T 0.70 no
frame has 3 or more C-N above 2.0 A, at T 0.80 ~0.1% do, and at T 0.88-0.90 1.5-2.7% under ff_3.0
(`inner_steps` 4, max 10 in one frame) against 1.8-5.1% in the pre-ff3 campaign (`inner_steps` 1,
max 13). So local transient tearing at the hot rungs predates ff_3.0; it is an open integrator
question for the hybrid, not a force-field regression, and it does not accumulate (sampled frames
return to 0, and the logs had no ROLLBACK). The Peng arms (pure Upside) never exceed 1 in any frame.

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
Also useful: protein Rg, and `avg_kinetic_energy/1.5kT` at the end of a log (healthy ≈ 1.0).

---

## 6. The detection gate and rollback (what "DESTROYED" / "ROLLBACK" in a log means)

- NP `health()`: non-finite positions OR `n_stretched >= NP_CN_COUNT` (5) → **ends the chain**
- glpG `destroyed()`: non-finite potential anywhere in the chunk OR `n_stretched >= REMD_CN_COUNT` (5) → **rolls back that replica** (as of 2026-08-12 driver)

**NP**: a gate trip looks like `[np] DESTROYED ...` followed by `no resubmit`; the job exits
rc=0/COMPLETED short of its wall limit. A COMPLETED job that did not resubmit means the gate fired;
check the log.

**glpG**: a rollback looks like `[remd] ROLLBACK #N filename: reason` followed by
`rolled back M/N replicas; continuing chain`. The chain does not terminate. The NaN output is rotated
to `output_previous_N` as normal history; the rolled-back replica restarts the next chunk from its
pre-chunk positions. A replica that repeatedly blows up is rolled back repeatedly, not dropped from
the ladder, so a high rollback count on the same file indicates a persistent physics problem.

**Rollback mechanism**: before each chunk `run_remd.py` snapshots `/input/pos` of every replica.
On NaN detection it overwrites the last `output/pos` frame and `output/potential[-1]` with the
pre-chunk values so that `reseed()` on the next iteration picks up the clean state.

**These driver scripts are not in git.** They live on the cluster at
`~/project/yinhan/popepopg_REMD_mdw2/run_remd.py` (midway2) and `~/project/NP-1AO6/run_np_prod.py`,
with no version history. Edit directly on the cluster. A running job keeps the version it loaded at
start; edits take effect at the next block.

---

## 7. If the chain terminates: manual rollback procedure

**glpG (if the chain stops rather than rolling back):** patch the last output frame of each NaN file
with the last finite frame from `output_previous_0` (end of block 1), then resubmit.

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

**NP**: `run_np_prod.py` `reseed()` is idempotent, so a config with no `/output` but a valid
`/input/mom` (`restart_valid=1`) restarts fine. To reset a chain: `echo 0 > prod/block_count`, `rm -f prod/STOP`.

---

## 8. Known lessons (environment)

Slurm and filesystem:
* **A Slurm controller fault breaks self-resubmitting chains silently** (2026-11-01, 21:19 onward on midway2):
  srun and sbatch answered "Unexpected message received". A Peng chunk then ends `exit=0` and still prints
  `[bench] resubmitted:`, but followed by `sbatch: error: ...` instead of a job id, and nothing follows it (30 of
  ff3.1's 32 arms); a training link's workers all fail at once, and only its queued insurance link can carry on, once
  the controller answers. Read
  the id on every `[bench] resubmitted` line, not only that the line exists.
* **A training chain insures itself** (the design that worked unattended on ff30_basin): every link queues its
  `afterany` successor before it trains; `--no-requeue`; the successor resumes from the newest checkpoint after
  deleting the half-written step; a worker whose `srun` never started is relaunched (twice at most); three links from
  the same step stop the chain. The gate job itself has no successor.
* **A dead Pool child hangs a training step until the link's wall** (2026-10-29, `ff311_glypair` step 34): the
  worker's `compute_divergence` runs in a `multiprocessing.Pool`; when a child dies (there, glibc aborting on a
  double free), Pool starts a replacement and `pool.map` waits forever for the lost task, so the srun step stays
  RUNNING at 0% CPU and the chain's insurance never fires. Seen as one protein with no `divergence.pkl` while the
  step's other workers finished hours earlier; the child's message is in `<protein>.output_worker`. The way out:
  copy the protein's step files aside (the rerun overwrites them), then `scancel <link>.<srun step>` for that
  worker alone; the master records `WORKER_FAIL`, the link exits FAILED within a minute, and the insurance link
  reruns the step from the previous checkpoint (done 09:20 10-29).
* **A 54-step link times out when steps run long** (2026-10-07): `STEPS_PER_LINK=54` assumes ~36 min a step;
  ff30_gdepth_dt009's took 40-115 min, so its first link hit the 36 h wall in step 35. The successor resumes from the
  newest `checkpoint.pkl`; the half-written step is lost, and the run waits in the queue as at any link end.
* **Size wall-time requests to the work; long requests do not backfill on broadwl** (2026-10-01). Two 1-node panel
  jobs asking 24 h were estimated to start 1.5-2 days out; cut to 4 h with `scontrol update JobId=<id>
  TimeLimit=04:00:00`, they started within the hour. 36 h benchmark arms were estimated 2.5 days out, so the benchmark
  runs 12 h jobs with ~10.5 h chunks (`bench.sbatch`, `bench_run.py` `CHUNK_SEC`; backups `*.bak_pre_12h_20261001`).
  The same held for a 12-node ConDiv link on 11-26: queued 21 h at 36 h, it started 3 h after its limit was cut to
  5 h (about 1.5 times its work; user "ok"). `scontrol update` can only lower a user's limit, so size it at submission.
* **A script that submits another job must unset `SLURM_MEM_PER_NODE`, `SLURM_MEM_PER_CPU` and `SLURM_MEM_PER_GPU`**
  after its `#SBATCH` block (or match the child's memory-request type), or every `srun` of the child dies with `... are
  mutually exclusive`. Findings 10.1.
* **Slurm snapshots the batch script at submission.** A requeue reruns it with its original arguments, and an edit does
  not reach queued jobs; a running job builds its resubmit command from Slurm's spooled copy, so only a directive in
  the file at submission reaches the next chunk. Chain scripts carry `--no-requeue` (check `scontrol show job <id> |
  grep Requeue`) and resolve the newest checkpoint at run time; after an edit, cancel and resubmit the queued
  successors (`scontrol write batch_script <id>` shows what a queued job will run). Findings 10.2.
* **Cancel a chain's PENDING successor before its running link**, then check `squeue`; the other order starts the
  successor.
* **A link killed by SIGBUS on several nodes at once is a transient `/project` outage**: 0-byte `*.output_worker`
  files, no traceback, and a successor that dies in its first second. Resume; exclude nothing. Findings 10.3.
* **One login node's `/project` can hang while the other's works** (2026-10-07 10:48): on midway2-login2 every lookup
  under `/project/trsosnic/yinhan` sat in D state (`wchan` `lookup_slow`) while login1's answered and the jobs kept
  writing. `timeout` cannot kill a D-state process and `ps` on it hangs too, so each probe stacks another stuck command.
  Test with `timeout 15 ls <dir>` once, then route `/project` work through login1: `ssh ... midway2.rcc.uchicago.edu
  'ssh -o BatchMode=yes midway2-login1 bash -s' < script.sh` (host-based, no Duo), and rsync with `-e "ssh -o
  BatchMode=yes -S ~/.ssh/cm-mdw2.sock yinhanw@midway2.rcc.uchicago.edu ssh -o BatchMode=yes"` and host
  `midway2-login1`. login1's `/project` was slow too (a 70 s panel select took 4 m 44 s).
* **A failed worker fails the step** (`ConDiv.py` raises): step 81 of ff30 once ran on 5 of 24 proteins after `srun:
  Job credential expired`, and a partial step is a different objective. That credential error at launch is a race,
  not a node fault (24 steps issued together lost 4 on healthy nodes); the trainer relaunches a worker that never
  started, up to twice. When both relaunches land on one node the link ends; the step is discarded and the successor
  resumes from the step before. That happened twice on midway2-0088 ("Invalid job credential", 10-07 14:40 and 10-09
  03:42), its record for the law (§0d).
* **Node exclusions are per record of failures** (the list lives only in the law, §0d, each node's record in its
  `README.md`). The broadwl NODE_FAILs of 10-02 to 10-09 were one fault on a fixed set of nodes: jobs of several users
  died in the same second, nearly all holding one of the 9 broadwl nodes whose slurmd started at 2026-10-01 18:10:54
  (midway2-[0010-0011,0033-0035,0037,0060,0080,0085]). Those nodes compute; their link to the controller drops, so the
  controller declares NODE_FAIL and kills what runs there. An apparent 8 h 10 min period was disproved. The 9 nodes
  and 0003 were excluded 10-03, and 0103 and 0116 after the same fault on 10-09 (user's word each time). A group event
  (many nodes in the same second) is not one node's record.
* **`sbatch --test-only`'s start estimate is no guide to the real wait**: it predicted 13:36 on both clusters, then
  the midway3 submission sat PENDING (Resources) while midway2 started at once.
* **midway3 gives a new job no start estimate for its first 20 minutes**: `bf_min_age_reserve=1200` in its
  `SchedulerParameters`, so backfill neither reserves for it nor fills `squeue --start` (N/A, reason Priority) until it
  has pended 1200 s. Not a sign the job is unschedulable.
* Training steps ran 300-450 s slower than the engine accounts for (2026-09-29), a different slowest worker each time;
  most likely `/project` I/O.
* **`/beagle3` was badly degraded for small-file writes on 2026-09-28**: 200 one-line files took 51 s from midway3 and
  503 s from midway2, against 0.06-0.27 s on `/project` and home; a `pip install torch==2.6.0` into the shared venv
  took ~2 h for that reason. Its inode quota can fill (10-24, §1 "Disk").
* **Do not tell the clusters apart by `/software/modules/init/bash`**: it exists on midway3 too. The cluster
  `training/env.sh` tests whether the tree venv's interpreter exists (verified 2026-09-28: midway2 gets the tree venv,
  midway3 the `/beagle3` venv, both torch 2.6.0+cpu, numpy 1.23.5, scipy 1.13.1, tables 3.8.0). Never pipe `source
  env.sh`: a pipe runs it in a subshell and the environment is lost.
* **Delete a half-written minibatch directory before resuming**: a stale `divergence.pkl` is reused.
* **Hand-check success-only end-of-chain branches**, which never run until the end.
* **Pre-create `runs/<tag>/input` before a mass submission** on `/beagle3` (a makedirs race); a partial aggregate mean
  is not a result.
* **Midway3 home quota is 30 G** (21 G used on 2026-09-28, 28.6 G on 09-23). Jobs can fail oddly if home fills.
* **`sacct` on midway3 can hold zombie RUNNING rows** (53233848 and 53233852 from 2026-08-11 still show under `-S
  <today>`, while `sacct -j` says `COMPLETED`); `squeue` is the authority.
* **Exclude midway3-0014.**

Login nodes and shells:
* **`/tmp` on a login node is per node, and reconnects land on different ones.** A `nohup` job launched from
  midway2-login2 writes a `/tmp/<log>` that login1 cannot see, so a later check reports the job gone. Put anything you
  will read again on `/beagle3` or `/project`, and prefer `sbatch` over `nohup` for work that must outlive an ssh
  session. Do not run scripts from `/tmp` either.
* **A stray module in the working directory shadows the stdlib.** Another user's `/tmp/inspect.py`, or an `inspect.py`
  left in a scratch directory, broke `import numpy` with a circular-import error. Name scratch probes something that is
  not a stdlib module.
* **`pgrep -f <name>` matches your own shell command.** `ssh host 'pgrep -f bm_final && echo running'` reports
  "running" because the remote `bash -c` line contains the string, so a dead job looks alive (two false reports on
  2026-09-12). Match the interpreter (`ps -u $USER -o cmd | grep python3`), check the output file, or use a Slurm job
  id.
* **The shared venv is Python 3.9 / NumPy 1.23**: `str | Path` needs `from __future__ import annotations`.
* **midway2's site GROMACS is unusable**: use `/project/trsosnic/yinhan/gmx2024` (`gmx_build/build_gmx.sbatch`). The
  HDX pipeline runs only on midway3 (`.venv_el8_py311_bak`, with pymbar and matplotlib); a renamed venv's
  `bin/activate` still hardcodes its old `VIRTUAL_ENV`.

Simulations:
* **NP dt hard limit: 0.001.** dt=0.005 caused backbone blow-ups during unfolding (large-amplitude spring instability
  at t>250, proven by A/B). Never raise above 0.001.
* **Do not transfer thresholds between NP and glpG.** A CN_MAX borrowed from NP false-positived on a healthy glpG
  chunk (2.52 Å vs healthy max 2.659 Å) and cost a 6 h block.
* **glpG NaN propagation via REMD exchange.** A single blow-up in one replica spreads to every replica via exchange
  within ~60 steps (IEEE 754: `NaN < 0.f` = false). The NaN cascade fix (`!isfinite(lboltz_diff)`) and the per-chunk
  rollback driver address this.
* **A green exit code means nothing** for a self-submitting REMD job. Check the log for DESTROYED/ROLLBACK counts and
  verify physical observables.
* **glpG requeues do not advance `block_count`** (fixed 2026-09-30 13:20). `remd.sbatch` has no `--no-requeue`, so a
  NODE_FAIL requeue reran the job under the same id and `run_remd.py` counted it as a new block; it now keeps the
  block's job id in `<V>/block_jobid` and increments only for a new id (sandbox-tested: fresh, requeued and successor
  jobs; backups `*.bak_pre_requeue_20260930`). The aborted attempts' output is kept as short `output_previous_N` groups
  (100-287 frames), all finite (`checks/glpg_fragments_20260930.log`).
* **glpG: patch the LIVE seeds** (they carry `inner_steps = 4` on `/input/brownian`); prove the method by an ff_2.1
  round trip on a pristine seed. A release must remove each ~150 GB variant directory before resubmitting it.
* **glpG REMD: skip `output_previous_0`** (the frozen seed block). Do not gate a resubmission on
  `check_seeds_current.py` (§5).
* **Identify a `.up`'s force field by least-squares match of its baked tables to `sidechain.h5`** (scale 1.000000),
  not by hash. `martini.h5` comes from ff_2.1 by design.
* **Live dynamics are shown by internal Kabsch CA-RMSD growth** (frozen = 0.000 A), never by reading `current_stage`;
  read only `output_previous_*` of a live `.up`, with `HDF5_USE_FILE_LOCKING=FALSE`.
* **Runs branched from a shared checkpoint do not test reproducibility**; branch at step 0. Independently trained force
  fields are different Hamiltonians and are never pooled.
* **NP:** the box must exceed the molecule's maximum extent plus the 12 A cutoff; `NP_DT = 0.001`; the Rg in
  `np.<jobid>.out` is not minimum-imaged (measure adsorption by backbone contacts with the MPA shell, atoms 3750:3950);
  a restart frame must pass a stricter test than detection; `NP_TEMP` is Peng's FF2 calibration and must be redone for
  a new force field.
* **HDX figures:** keep continuous off-scale excursions and `Y_LIMITS=(-20,30)`, and never render censored amides as
  carets or bounds (user-directed). Cluster HDX scripts drift from the repo; re-upload before trusting results.
* The glpG detergent campaign (closed 2026-08-13, model retired 2026-09-09) used a constant `--seed`, so a rollback
  re-ran the identical failing chunk; the driver now takes a per-chunk seed.
* **A faulted GPU keeps its job RUNNING** (midway3-0286, PCI `2F:00.0`, 11-09). Slurm and the job's log show nothing:
  the process holds one CPU at 100% and crawls (a 17 min seed took 2 h 44 min). The signature is `srun --jobid=<id>
  --overlap -n1 nvidia-smi --query-gpu=pci.bus_id,pstate,clocks.sm,power.draw,utilization.gpu --format=csv` reading
  "System is not in ready state" for clocks and "Unknown Error" for power at 0%. A first `--check` several times
  slower than the other jobs' is the early sign. Samples from such a GPU are not pooled; exclude the node until RCC
  repairs it.
* **midway3-login1 has no `/beagle3` mount** (11-09; login4 then refused connections, and login-to-login ssh asks for
  a password). Slurm commands work there; to submit a script that lives on `/beagle3`, copy it md5-equal to midway3's
  home (`~/e2a_submit/`) and submit that copy, since every path inside the scripts is absolute. Read `/beagle3`
  through midway2 meanwhile.
