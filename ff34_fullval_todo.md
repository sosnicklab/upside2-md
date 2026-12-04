# ff3.4 `f34_03` full validation: todo for the next computer

Written 2026-12-04 by the MacBook Pro session that submitted the validation (plan.md Phase 53). The user continues on
another computer. This session ran no watch and no cron, so nothing here has an owner until the next session takes it.

What it is: `f34_03` (ff34's epoch 3 checkpoint) is the likely ff3.4 release. It passes all four checkpoint tests and
beats ff2.1 on test 1's TM and Ca-RMSD. The full validation runs it and ff2.1 side by side on the tear-fixed engine
`upside3-core`. The rule, fixed before any result, is in `checks/ff34_fullval_20261204/README.md` on midway2: f34_03
passes if no TM interval (mdCATH, Peng native, Peng de novo) lies wholly under 0 and h's interval does not lie wholly
above 0. The user decides the release.

Paths below are on midway2: `C=/project/trsosnic/yinhan/checks/ff34_fullval_20261204`,
`B=/project/trsosnic/yinhan/upside3_validation/peng_core`. Job ids are in `remote_jobs.md` (the `f34v_*` row and the
ff3.4 row), the only place they are recorded; this file names the jobs.

## Resume here

1. **Records.** If this computer's repo lacks plan.md Phase 53, the MacBook Pro's unstaged edits are in
   `/project/trsosnic/yinhan/checks/handoff_20261026/records/` (copied 12-04 with this file; `repo_working_tree.patch`
   there is their `git diff` against 9a8de472). Read them there, or apply the patch, and tell the user.
2. **Connect** to midway2 (CLAUDE.md "Cluster SSH"), one Duo push.
3. **h** (not yet submitted). See "h" below.
4. **mdCATH** (submitted). See "mdCATH" below.
5. **Peng** (running, about 10 days). See "Peng" below.
6. **Two other ff3.4 reads owed today** (remote_jobs.md, the ff3.4 row; both decide whether `f34_02` or `f34_04` stay
   candidates beside `f34_03`):
   - `f34_04` TM4 s3 block 2 ends about 16:40 12-04. Read `run.0.up` `output_previous_0` and `output`
     with `glpg_u3_block1.py` into `checks/ff34_20261130/tm4_f34_04_s3.txt`. f34_04 passes TM4 unless that read's last
     quarter is below 0.262.
   - `f34_02` TM4 s3 ends about 20:45 12-04. Read into `tm4_f34_02_s3.txt`. f34_02 passes unless its
     last quarter is below 0.388.
7. **Record** every submission and result in `remote_jobs.md` (the `f34v_*` row and the snapshot line), tick plan.md
   Phase 53, add a short progress.md entry, and update this file. Delete it when the validation is read.

## h

The unfolded state's residual H-bonds: for 24 proteins, h = (unfolded - SARW) / (native - SARW) of the summed
per-residue H-bond derivatives in one trainer visit, paired f34_03 minus ff2.1. The old scripts
(`checks/ff33_ramp_20261109/unf_hb*.py`) import Upside 2's ff32_pcd57 trainer, so a port to ff3.4's own trainer on
`upside3-train-core` was written into `$C/h/` by a background agent of the MacBook Pro session.

State at 15:00 12-04: the port is written but **untested**. `$C/h/README.md` is its full record (files and md5s,
protocol, smoke test, the exact submit commands, open points). In short:
- `h/unf_hb.py` runs one visit through ff3.4's own trainer functions (`build_visit`, `run_visit_cpu`, then
  `analyse_visit`, in a work directory `relax_<code>`, so every replica starts at the native), and asserts that the
  trainer picks the same unfolded frames as the port. It keeps the per-frame check of the H-bond derivatives against
  the engine's own value.
- Where ff3.4's trainer differs from the Upside 2 worker, the port follows ff3.4's: the restrained replica has the
  native-basin wall only (no phi/psi springs), and the SARW frames are reweighted to the two unfolded rungs. So h here
  is not comparable with the Upside 2 values; only the paired f34_03 minus ff2.1 difference counts.
- ff2.1 is `ff3_selection/params/u3_ff21`: five files md5-equal to the ff34 run's `init_param/`, `rama.dat` NDRD.

To do, in order:
1. **Smoke test** `f34v_hb_smoke` (array index 16: 3a02, f34_03, 1000 tu, output `$C/h/smoke/`) was queued on
   Resources at 14:54. Nothing watches it. When it has ended, check its log as `h/README.md` "Smoke test" says:
   no AssertionError, `has_dse` and the readout's keys present, every coordinate finite, KE/1.5kT near 1, and the wall
   time. A 1000 tu visit may give `has_dse` False, which is not a failure of the port.
2. **Review the port** before any array runs: it was written by an agent and no person has read it. Read
   `h/unf_hb.py` against the ff34 trainer's `build_visit` / `run_visit_cpu` / `analyse_visit`
   (`upside3-train-core/training/ff34/trainer/ConDiv.py`) and `h/unf_hb_read.py` against
   `checks/ff33_ramp_20261109/unf_hb_read.py` (same formula and rule).
3. **Set the array's time limit** from the smoke test's wall time (the 2 h in `h/unf_hb.sbatch` is copied from the
   Upside 2 job), scaled from 1000 tu to the trainer's full sim_time.
4. **Submit** with the three commands in `h/README.md` "Submit, only after the smoke test passes": the f34_03 array,
   the ff2.1 array, and the readout afterany both. Record the ids in `remote_jobs.md`.
5. **Read** the readout: its health line first, then the paired difference by the rule (fails only if wholly above 0).

Expected time: each protein's visit took 10-26 min on 14 CPUs on the old engine; the new engine's time comes from the
smoke test. Both arrays are 48 tasks, and the user's 100-running-job cap leaves about 29 slots while the Peng arms run,
so about two rounds, about 1 h once they start. About 100 SU per force field.

## mdCATH

Panels `mdcuc_f34_03` and `mdcuc_ff21` (jobs `f34v_mdc_{f3403,ff21}`; 89 domains x 4 seeds, dt 0.009, about 6.5 h
each once started; queued on Resources at 14:50 12-04), read `f34v_mdc_read` afterok both, into `$C/read_mdcath.txt`
ending DONE. Read its two health lines first (every run finite, final CA-CA range, KE/1.5kT near 1), then the TM
interval (the rule's measure), then Ca-RMSD (beside, deciding nothing). If a panel fails, the read never runs: check
`$C/logs/f34v_mdc_*`.

## Peng

60 arms (30 per force field; BBA and BBL native came from the checkpoint tests), 12 h chunks that
resubmit themselves under the same name (`f34v_{f3403,ff21}_<prot>_<kind>`); runs `$B/runs/<prot>_<kind>_<ff>`, logs
`$B/logs/<arm>_<id>.out`. Collector `f34v_collect` from about 02:35 12-05, then every 6 h: it scores COMPLETE arms
(`f34s_*` jobs into `$C/score/<ff>/`) and writes `$C/peng_f34_03.txt` ending DONE once all 64 are scored, about
12-14 (ubiquitin de novo is the last).
- At each check: a broken chain is an arm neither COMPLETE nor in `squeue`. `bash $C/submit.sh plan`, then `apply`,
  restarts only those: it skips COMPLETE and live arms, a live collector, and the mdCATH block once a panel is queued
  or has run.
- Before reading the table: every arm's final frames finite and KE/1.5kT near 1, as the `health` function of
  `checks/ff34_20261130/read_bba_bbl_f34.py` checks them. An arm that ended a frame short reads its main chunk
  (`output_previous_0`), as remote_jobs.md "Line 1" notes for the side-chain bench.
- At 14:36 12-04 all 52 started arms began at t 0 with no error line, and each config carries its own force field's
  H-bond energy (f34_03 -2.0147, ff2.1 -1.9609).

Do not poll with an agent: the chains and the collector run themselves; check them by hand when asked.
