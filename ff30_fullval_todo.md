# ff3.0 (`f34_03`) full validation: what is left to read

ff3.0 (tag `f34_03`, cluster `parameters/ff_3.4_03`; called ff3.4 before 2026-12-19). Paths, job names and tags below
keep the old name (`ff34_fullval_20261204`, `f34d_*`, `denovo_f34_03.txt`).

Written 2026-12-04 by the MacBook Pro session that submitted the validation (plan.md Phase 53); the Mac Studio read
mdCATH and h (12-05), de novo mdCATH (12-08) and Peng (12-15), and on 12-19 moved the rule's unfolded-state test from
h to the tcal melts at the user's word. No watch or cron runs, so a session that continues checks by hand.

What it is: `f34_03` (epoch 03 of the ff3.0 training, run `ff34`) is ff3.0, the release. It passes all four checkpoint tests and
beats ff2.1 on test 1's TM and Ca-RMSD; f34_02 and f34_04 also pass all four, and none of the three dominates
(remote_jobs.md, 20:55 12-04). The full validation runs f34_03 and ff2.1 side by side on the tear-fixed engine
`upside3-core`. The rule is in `checks/ff34_fullval_20261204/README.md` on midway2: f34_03 passes if no TM interval
(mdCATH, Peng native, Peng de novo) lies wholly under 0 and the unfolded-state test's interval does not lie wholly
above 0. That test was h until 12-19 (user: h is our own, which neither Jumper nor Peng uses, "if not we do not need
it"); it is now Peng's residual H-bond ratio at Tm from the tcal melts, fixed in `tcal/README.md` before any of their
H-bonds were read. The user adopted `f34_03` on 12-04 ("we most likely will adapt f34_03. It gives best TM score and
RMSD, and holds all test cases") and named it ff3.0 on 12-19; this validation reports it against ff2.1.

Paths below are on midway2: `C=/project/trsosnic/yinhan/checks/ff34_fullval_20261204`,
`T=/project/trsosnic/yinhan/upside3_validation/tcal`. Job ids are in `remote_jobs.md`, the only place they are recorded.

## Resume here

1. **Connect** to midway2 (CLAUDE.md "Cluster SSH"), one Duo push if the socket is dead.
2. **Read and owed nothing** (plan.md Phase 53 steps 4-5; `$C/README.md` "Results"): mdCATH passes, Peng passes
   (native -0.009 [-0.037, +0.020], de novo +0.036 [-0.005, +0.084]; the native arms ran `--seed 1` in every chunk,
   say so beside the table), de novo mdCATH is level and beside the rule. h failed the original rule (+0.118
   [+0.021, +0.222]) and stays beside with its long-visit diagnostic.
3. **The unfolded-state test** (plan.md Phase 54 step 7; remote_jobs.md row tcal): when all 26 melts are COMPLETE,
   `$T/tcal_fit.py` on a compute node writes `$T/tcal_result.txt`; its "Residual H-bond ratio" section ends in a
   VERDICT line, final only at 13 of 13 designs passing coverage under both force fields. Read the health lines first.
4. **Record** the verdict in plan.md Phase 53 (Decisions and step 4), remote_jobs.md Line 2 and the snapshot, a short
   progress.md entry, and `$C/README.md`. Then delete this file and tell the user: the release is theirs.

## De novo mdCATH

Added 12-05 at the user's word, reported beside the rule (plan.md Phase 53 step 5): the 30 mdCATH domains of 50-100
residues per force field from a random chain (`f34d_{f3403,ff21}_<domain>`, `$C/denovo/README.md`). Read 23:50 12-08
(`$C/denovo/denovo_f34_03.txt`, 60 of 60 COMPLETE and scored): health normal (finite, KE/1.5kT 1.002-1.008); paired
mean TM +0.003 [-0.014, +0.020] p 0.37, no resolved difference, and both force fields stay unfolded in most domains, so
it says little about folding. The runs stay in `$C/denovo/runs/`.
