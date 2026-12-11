# ff3.4 `f34_03` full validation: what is left to read

Written 2026-12-04 by the MacBook Pro session that submitted the validation (plan.md Phase 53); brought up to date
11:05 12-05 by the Mac Studio session, which read mdCATH and h and added the de novo mdCATH arms; the Mac Studio read
de novo mdCATH 23:50 12-08. Peng is left. No watch or cron runs for these jobs, so a session that continues them
checks by hand.

What it is: `f34_03` (ff34's epoch 3 checkpoint) is the likely ff3.4 release. It passes all four checkpoint tests and
beats ff2.1 on test 1's TM and Ca-RMSD; f34_02 and f34_04 also pass all four, and none of the three dominates
(remote_jobs.md, 20:55 12-04). The full validation runs f34_03 and ff2.1 side by side on the tear-fixed engine
`upside3-core`. The rule, fixed before any result, is in `checks/ff34_fullval_20261204/README.md` on midway2: f34_03
passes if no TM interval (mdCATH, Peng native, Peng de novo) lies wholly under 0 and h's interval does not lie wholly
above 0. The user decides the release.

Paths below are on midway2: `C=/project/trsosnic/yinhan/checks/ff34_fullval_20261204`,
`B=/project/trsosnic/yinhan/upside3_validation/peng_core`. Job ids are in `remote_jobs.md` (the `f34v_*` row), the
only place they are recorded; this file names the jobs.

## Resume here

1. **Connect** to midway2 (CLAUDE.md "Cluster SSH"), one Duo push if the socket is dead.
2. **mdCATH and h are read** (plan.md Phase 53 step 4; `$C/README.md` "Results"): f34_03 passes mdCATH and fails h by
   the rule; h's long-visit diagnostic is read beside it. Nothing is owed on either.
3. **Peng** (running, last arm 12-13 to 12-14). See "Peng" below.
4. **De novo mdCATH is read** (beside the rule; plan.md Phase 53 step 5). Nothing is owed. See "De novo mdCATH" below.
5. **Record** every result in `remote_jobs.md` (the `f34v_*` row and the snapshot line), plan.md Phase 53 step 4, a
   short progress.md entry, and this file. Delete this file when the validation is read.

## Peng

60 arms (30 per force field; BBA and BBL native came from the checkpoint tests), 12 h chunks that
resubmit themselves under the same name (`f34v_{f3403,ff21}_<prot>_<kind>`); runs `$B/runs/<prot>_<kind>_<ff>`, logs
`$B/logs/<arm>_<id>.out`. Collector `f34v_collect` from about 02:35 12-05, then every 6 h: it scores COMPLETE arms
(`f34s_*` jobs into `$C/score/<ff>/`) and writes `$C/peng_f34_03.txt` ending DONE once all 64 are scored, about
12-14 (ubiquitin de novo is the last).
- At each check: a broken chain is an arm neither COMPLETE nor in `squeue`. `bash $C/submit.sh plan`, then `apply`,
  restarts only those: it skips COMPLETE and live arms, a live collector, and the mdCATH block once a panel is queued
  or has run. At 02:31 12-05 all 60 chains were live (58 R, 2 PD between chunks) and `plan` found none to restart.
  From chunk 1's rates the earliest arms (BBA de novo) complete about 12-06 and the last, ubiquitin de novo f34_03
  (11.1 tu/s, 20 chunks), 12-13 04:00 to 12-14 13:00, depending on the queue gap between chunks.
- From 01:18 12-09 each new chunk draws its own seed (`seed=` in its log); the native arms and every earlier chunk ran
  `--seed 1`, replaying the first chunk's noise (plan.md Phase 53 step 4, findings 10.86). Say so beside the table.
- Before reading the table: every arm's final frames finite and KE/1.5kT near 1, as the `health` function of
  `checks/ff34_20261130/read_bba_bbl_f34.py` checks them. An arm that ended a frame short reads its main chunk
  (`output_previous_0`), as remote_jobs.md "Line 1" notes for the side-chain bench.
- At 14:36 12-04 all 52 started arms began at t 0 with no error line, and each config carries its own force field's
  H-bond energy (f34_03 -2.0147, ff2.1 -1.9609).

## De novo mdCATH

Added 12-05 at the user's word, reported beside the rule (plan.md Phase 53 step 5): the 30 mdCATH domains of 50-100
residues per force field from a random chain, as Peng arms (`f34d_{f3403,ff21}_<domain>`). Everything is in
`$C/denovo/README.md`. **Read 23:50 12-08** (`$C/denovo/denovo_f34_03.txt`, 60 of 60 COMPLETE and scored): health
normal (finite, KE/1.5kT 1.002-1.008); paired mean TM +0.003 [-0.014, +0.020] p 0.37, no resolved difference, and
both force fields stay unfolded in most domains, so it says little about folding. The runs stay in `$C/denovo/runs/`.

Do not poll with an agent: the chains and the collector run themselves; check them by hand when asked.
