# Upside 4 Progress Log

## 2026-12-26
- **Phases 0-4 complete:** Implemented full Upside 4 stack in `/Users/yinhan/Documents/upside4-md/upside4/`:
  - `constants.py`, `geometry.py`, `physics.py` (CHARMM22*-matched `E_phys`), `model.py` (SE(3)-invariant residue-frame EBM + AF2 Local Triangle Updates + AF2 Local Geometric Point Attention + AF3 AdaLN-Zero + Evolutionary `EvoBridgePotential` & CFG dual conditioning), `integrator.py` (BAOAB + exact $\sigma$-HREX + MBAR), `data.py`, `fetch_mdcath.py`, `build_dataset.py`, `fetch_msa.py`, `extract_evo.py`, `train.py`, `run_train.py`, `run_gate.py`, `eval_panel44.py`.
- **Verification:** `23/23` pytest tests pass in 16.7s (4th-order FD < 1e-8, SE(3) + L/D chirality, CPU & MPS double-backward, BAOAB equipartition, exact analytical 10 kT double-well MBAR, unbiased MBAR under a wrong-way intermediate-$\sigma$ bridge, mixed static-native + evo CFG step).
- **Local baseline pilot (`runs/pilot32_base`):** Trained 400 S1 + 100 S2 steps on `data/mdcath_pilot32.h5` (29 train / 3 val domains, 462s on M1 Ultra MPS): `val_force_rmse` 12.21 -> 11.78, `val_dsm` 3.74 -> 0.87. 600-step local gate readout passed all health checks (`KE/1.5NkT` 0.966-1.025, `CNmax` 1.45-1.58 A, swap acceptance 0.19-0.50, zero IDR collapse on ACTR & A1-LCD).
- **Local AF2/AF3 + Evo pilot (`runs/pilot32_af23`):** Completed 400 S1 + 100 S2 steps (1044s on M1 Ultra MPS): `val_force_rmse` 12.01 -> `11.19` (-0.82 vs baseline's -0.43), `val_dsm` 1.54 -> `0.747`/`0.782`. 600-step local gate readout beat baseline on every metric: RNase HI coil stayed uncollapsed (`glob = 0.00`, `acc = 0.39` vs T-REMD `0.15`), all four natives stayed tighter (`0.60–0.75 A`, `Q = 0.982–0.996`). Fixed initial random-coil steric clash (`relax_coil_e_phys` in `physics.py`, peak initial force 2609 -> 206 kcal/(mol*A)).
- **~500-protein dataset & A100 submission (`beagle3-0001`):**
  - Packed 556 training domains (`456 upside456` + `100` strictly held-out mdCATH domains, zero overlap with 44-domain CATH, 89-domain mdCATH, or gate PDBs) into single-file `data/train_u456_mdcath100.pt` (157.5 MB, 1 inode) on `/beagle3/trsosnic/yinhan/upside4-md/data/`.
  - Fetched ColabFold MSAs for all 695 targets (median depth 256) into single-file `data/msa_cache.json.gz` (5.2 MB, 1 inode) on `/beagle3`.
  - Submitted and verified (`gres/gpu=1`) on midway3 `beagle3`: `66008379` (`u4_evo`, COMPLETED 18m, 695/695 Boltz-2 PairFormer embeddings), `66008380` (Stage 1 6,000 steps DONE, `best.pt` `val_force_rmse = 11.16`, `val_dsm = 0.4503`), `66015934` (Stage 2 1,500 steps DONE with per-term `.backward()` VRAM fix), `66022952` (`u4_gate500`, COMPLETED 2h31m across `none`/`bridge`/`dual`), and `66021388` (`u4_eval500`, `panel44_none.json` COMPLETE: 44/44 unseen CATH domains mean TM `0.800`, `TM > 0.5 = 1.000`, trimmed RMSD `1.41 A`).
- **GitHub push:** Merged `origin/martini-dev` (`f3984cf`, containing `origin/master` `840e588`) cleanly into `upside4` and pushed `origin/upside4` (`0d0ca5f`).

## 2026-12-27
- **Phase 6 complete (v2 bug-fix implementation, A100 retraining, and benchmark readout):**
  - Implemented all four v2 fixes (`RMSNorm` on Boltz-2 `(s, z)` + 34/33/33 CFG + margin-bounded Stage 2 CD; batched `torch.matmul` + static-shape CUDA-Graph `compile_for_md` + `dt=3.0 fs, gamma=0.005`; nonlinear & adaptive $\sigma$-HREX ladder; 45 PED disordered ensembles in `data/train_u456_mdcath100_idp45.pt` + 740/740 Boltz-2 embeddings `66042093`).
  - **Training (`66043201`, 2h50m, zero OOMs):** `val_force_rmse` `12.31 -> 10.9455 kcal/(mol*A)` (beats v1's `11.16`), `val_dsm = 0.5050`, `val_dsm_evo = 0.5330`, Stage 2 `cd` bounded at `+0.33`.
  - **6-system gate (`66054198`, COMPLETED `0:0` in 3h54m, `runs/u4_v2_601_fixed/gate_{none,bridge,dual}.json`):** CUDA-Graph speedup `7.4x` step (`11.1x` ns/day) on `L=40`, `2.7x` (`4.1x`) on `L=76`, `1.4x` (`2.1x`) on `L=155`; `A1-LCD` `glob` dropped to `0.00` in all three modes (`Rg = 30.7–35.0 A`); `Ub_psWT` native improved in `dual` (`1.59 vs 1.88 A`); `bridge` matched `none` identically at $\sigma = 0$.
  - **44-domain CATH panel (`66054199`, `10,000` steps = `30 ps` at `gamma=0.005`, `panel44_{none,dual}.json` COMPLETE):** `dual` beat `none` (`mean TM 0.625 vs 0.610`, `TM > 0.5 0.865 vs 0.824`, trimmed RMSD `2.41 vs 2.46 A`), reversing v1's `-0.06` evolutionary degradation. `panel89` hit PyTorch 2.14 Inductor `MixOrderReduction` bug on `L~140`; fixed locally via `torch._inductor.config.triton.mix_order_reduction = False` in `compile_for_md()`.
  - **Remaining physics items diagnosed for potential v3:** (1) lower Stage 2 `cd_margin` from `3.0` to `~0.35 kcal/mol/res` so 16-rung $\sigma$-HREX reaches `acc >= 0.25` and round trips; (2) add explicit long-range Debye-Huckel electrostatics beyond `12 A` for charged IDRs (`ACTR`, net charge `-8`).
- **Phase 7 started (v3 physics calibration implemented, verified 27/27 pytest, submitted on `beagle3`):**
  - Diagnosed v2 HREX/T-REMD wall directly on `u4_v2_601_fixed/best.pt`: `CondEmbedding`'s `16*pi` Fourier frequencies created a `500–1,800 kcal/mol` cliff at $\sigma \in (0, 0.07)$ (`log_acc = -88.75`) and `80 kcal/mol` ripples in $T$, freezing HREX (and trapping `ACTR` rung-0 at its `14.92 A` initial coil).
  - Implemented low-order smooth `CondEmbedding`, physical `s_min = 0.20 rad`, `dsm_energy_reg = 1e-3` gauge anchor, `cd_margin = 0.35 kcal/mol/res`, and exact $C^2$ aqueous Debye-Huckel electrostatics in `PhysicalBaseline` (4th-order FD < 1e-8; `27/27` pytest pass).
  - Synced to `/beagle3/trsosnic/yinhan/upside4-md/` and submitted chained A100 jobs (`gres/gpu=1` verified): `66077497` (`u4_v3_train`, COMPLETED 2h57m, `val_force_rmse=10.9741`), `66077498` (`u4_v3_gate`, COMPLETED 4h15m, synced locally: `RNaseHI` T-REMD `acc=0.40`, `ACTR`/`A1-LCD` `glob=0.00`, folded HREX `acc=0.20–0.26`), `66077499` (`u4_v3_eval`, `panel44_{none,dual}.json` synced: `TM=0.420/0.416`; `panel89` running cleanly with `mix_order_reduction=False` at `[30/89]` as of 10:37 CST; monitoring stopped per user request).
  - All v2+v3 edits remain unstaged locally awaiting user review.

## 2026-12-28
- **Redesign started at M1** (`upside4.md` 4). The PyTorch prototype is retired; work moves back into the
  Upside spline/engine path. `upside4/plan.md` rewritten around M0-M5.
- **M1.1, the one side-chain definition.** New `py/sidechain_cg.py` (states, conformers, martini22 beads, the
  CG centroid bead and its F4b frame) and `py/dry_martini.py` (the published nonbonded form).
  `py/martini_build_tables.py` refactored onto both. Verified: the conformer output is bitwise identical for
  all 18 residues with MARTINI beads; a full rebuild of `ff_3.0`'s `martini.h5` matches the shipped file on
  every dataset and attribute except 2,385 of 9.04 M float32 entries of `sc_table/rotamer_full_energy_eup`,
  all at `|E| <= 7.3e-6 E_up`, from the cutoff now being the published 1.2 nm instead of `12.0 A x 0.1`
  (`findings.md` 4.1). `parameters/ff_3.0/martini.h5` was not overwritten.
- **M1.2, the CG-DM pair free energy.** New `py/cg_pair_dm.py`: the Boltzmann sum over both states' conformers
  of dry MARTINI's form, the six pose coordinates F4 reads, the orientation-averaged radial profile, and
  association integrals. New `tests/test_cg_pair_dm.py`, 10 pytest checks, all passing: SE(3) invariance of
  the free energy and of the pose coordinates, exactly zero past the cutoff and nonzero just inside it,
  reduction to the pair energy at one conformer each, the Boltzmann sum bracketed by its lowest conformer
  pair, orthonormal frames at the state centroid, the nonbonded form equal to its published expression, and
  zero interaction for ALA and GLY.
- **M1.3, BU2 and the cutoff measurement.** Both reported in `findings.md` 4.2 and 4.3; both are now blockers
  for the user in `plan.md`.
- **M1.4a, the BU3 diagnostic.** New `py/cg_pair_forms.py`: F0/F2/F3/F4b fitted by relative entropy with the
  radial tables pinned to zero at the cutoff (which also fixes the constant the fit would leave free), the
  distance importance-sampled from the orientation-averaged free energy (TRP-TRP's effective sample size rose
  from 3.9% to 13.6% of 50,000 poses), and F4b's smoothness weight chosen by two-fold cross-validation inside
  the fitted half. On TRP-TRP that turned F4b from a 7.45 held-out blow-up into 0.137 held-out against 0.128
  fitted, beating F0's 0.249 and cutting the Boltzmann-weighted residual from 1.42 to 0.97 kT.
- **M1.3 and M1.4 decisions taken by the user.** Carry on with CG-DM despite BU2; split the pair interaction
  into a short state-resolved part and a long residue-pair part; F4b where F0 leaves more than 0.25 kT.
- **M1.4b, the form map.** F0 fitted to all 171 CG-DM type pairs in five parallel runs (~7.5 s a pair):
  55 pairs over the cut, and they are exactly the pairs with an aromatic partner (`findings.md` 4.7).
- **Groundwork for M1.5 in place:** `sidechain_cg.frame_from_bead` and `cg_pair_dm.residue_model` (a
  residue's states merged at their Dunbrack priors onto one bead), which the long-range term reads.

## 2026-12-28 (continued): M1.4 closed, M1.5 running

**Three defects found and fixed in the fit, each invisible to the residual that was being reported.** A
table can have an excellent held-out relative entropy and still carry a deep artificial basin, because that
residual is Boltzmann-weighted by the reference and so is blind exactly where the reference is repulsive.
`false_well_depth_kt` now measures it directly and every pair carries the number.
1. Unbounded F0, today's engine form, digs false wells: 156 kT below the true minimum on ASN-TRP, 1500 of
   null held-out on GLU-TRP. Bounding every angular table ("F0b") is a gauge fix, not a restriction.
2. The importance sampler that fixed F4b's effective sample size drew nothing from the repulsive wall, so
   the objective was free there: bounded F0b still put a 19 kT basin at 4.0 A on LEU-ILE while reporting
   0.019 of null. A mixture proposal, 80% tilted and 20% uniform in the ball, fixes it for nothing.
3. The fit's basis was a scipy B-spline, not the engine's. It is now the engine's own convention, checked
   against a transcript of `deBoor_value_and_deriv` to 1.8e-15, and the shipped ff2.1 tables round-trip
   through its end conditions with zero error.

**The form map, remeasured clean**: 51 of 171 pairs take F4b, every one an aromatic pair, and no pair now
shows the false-well signature (`findings.md` 4.7).

**The long-range term was redesigned against measurement** (`findings.md` 4.11, `plan.md` Revised
Decisions). The planned [5, 7] A switch leaves poses carried by neither term, because a state's bead sits
up to 3.76 A from the merged one. Fitting to the merged bead's own free energy invents a tail where there
is none, turning ASN-SER's 0.054 kT into 1.2 kT. The table that works spans the full range and is fitted to
the state pairs' own free energies pooled at their priors, over the poses past 7 A alone: it beats
truncation on every pair tested and never hurts one.

Files: `py/cg_pair_forms.py` (engine basis, bounded forms, mixture sampler, false-well audit, sample grown
to the form), `py/cg_pair_build.py` (new, the M1.5 builder and its merge), `py/cg_pair_tail.py` (new, where
the long table can end). `tests/test_cg_pair_dm.py` passes throughout.

## 2026-12-29: M1.5 closed

- The 9-shard build finished overnight, 8 h 37 min, 3,570 state-pair fits and 171 long-range fits, no
  error in any log. Merged into `parameters/cg_dm/sidechain_pair.h5` with the completeness check passing;
  every shard's table is bit-identical in the merged file.
- Read the residual distribution from the logs and recorded it (`findings.md` 4.12): total RMS median
  0.162 kT, p90 0.626, max 1.724, worst pairs all TRP-TRP and PHE-TRP.
- Audited all 3,570 tables against their own derivation on fresh uniform poses, independently of the fit
  (`/private/tmp/.../audit_tables.py`, results in `runs/cg_dm_audit/`). The RMS distribution reproduces
  the logs, so the reported numbers describe the stored tables.
- The audit found three Glu/Asp-Lys bead pairs with a false well of 11 to 20 kT at 2.8 to 3.3 A, invisible
  to the held-out residual because the reference is repulsive there. Carried as a blocker in `plan.md`.
- One false alarm worth keeping: the first audit reported 300 to 700 kT errors that were an artifact of
  converting the table's energy rather than its coefficients. The F0b form is cubic under a uniform
  coefficient scaling. Lesson recorded in `findings.md` 4.12.
- Files touched: `upside4/plan.md`, `upside4/findings.md`, `upside4/progress.md`. No source change.

## 2026-12-29 (continued): the contact shell, and the gate that decides

- Diagnosed the Glu/Asp-Lys false wells: `sample_poses` drew its uniform component uniform in volume, so
  only 73 poses of 30,000 fell inside 3.5 A, too few to fix 30 angular coefficients at contact.
- Fixed it with a third mixture component uniform in `r` over the short table's range. Checked unbiased
  against 400,000 uniform poses. Contact shell occupancy up 12-fold.
- Rebuilt GLU-LYS, ASP-LYS and ASN-MET and merged them over the originals; `merge_tables` now lets a later
  shard replace a pair, and the completeness check also refuses a pair that appears under both forms.
  Verified with a marked repair shard that exactly one row changes.
- Added `table_energy_floor_kt` (the deepest energy a stored table can reach, exact for F0b) and a `well`
  column to the build log, so the next build reports the gate per fit.
- Re-gated all 3,570 tables by minimising the model over 400,000 poses and reading the reference at the
  pose it picks. The Lys wells are gone. Two classes remain, both recorded in `plan.md`: aromatic
  over-binding of 1 to 3 kT at the real contact minimum, and seam wells at the 7 A cutoff on charged
  pairs, worst ARG-ARG at 20 kT.
- Files: `py/cg_pair_forms.py`, `py/cg_pair_build.py`, `parameters/cg_dm/sidechain_pair.h5` (+ `.bak`),
  `upside4/{plan,findings,progress}.md`. Tests 10/10.

## 2026-12-29 (third): the gate was wrong, and the rebuild that follows

- Found that the false-well gate measures the model's deepest pose, which is an upper bound on the error
  and not the error. Replaced it with the potential of mean force shell by shell, now
  `py/cg_pair_gate.py`, and checked it reads a real well at full depth (-25.1 kT on the pre-repair
  ASP1-LYS0) and an artifact at zero (ASN0-MET2, 13.4 kT on the old gate, 0.004 here).
- Gated all 3,570 shipped tables: error at each pair's own PMF minimum median 0.021 kT, worst 0.631;
  no spurious PMF well anywhere (worst -0.21 kT). The two blockers in `plan.md` were artifacts and are
  retired. One systematic error is left, 1 to 4.7 kT too repulsive at 3.3 to 4.4 A on 884 pairs.
- Proved its cause by rebuilding ARG-ARG three ways: the contact sampler makes F0b *worse* (2.8 to
  5.5 kT) and F4b fixes it (to 0.45-1.34). The angular form is what binds.
- Found and fixed a cohesion bias in the long-range table: relative entropy on a 17.5 A term weights the
  contact well it never carries, leaving TRP-TRP 1.0 kT too attractive at 9 to 12 A. Refitted by least
  squares on the uniform-pose measure: same RMS, shell-weighted mean error -0.138 to -0.017 kT.
- Fixed two h5 layout defects (merged attributes landed in the wrong group, `/long/form` misnamed and
  redundant) and re-merged the shipped file through the fixed writer, bit-identical tables.
- `cg_pair_build.py` now takes `--form` instead of a screen log and a threshold; `table_energy_floor_kt`
  and the build's `well` column are gone, superseded by the gate.
- Rebuilt all 171 pairs on F0b (15:56 to 20:59, 9 shards) and gated them in 10 min: **72 pairs, 1,830 of
  3,570 bead pairs, are over the user's 1.5 kT cut**, among them all 11 false wells and 13 pairs with no
  aromatic partner that 4.7's screen could not see. The long-range fix holds in production: signed mean
  error median 0.000 kT, never over 0.006. Rebuilding those 72 on F4b since 21:14; merge and re-gate next.
- Files: `py/cg_pair_forms.py`, `py/cg_pair_build.py`, `py/cg_pair_gate.py` (new),
  `parameters/cg_dm/sidechain_pair.h5`, `upside4/{plan,findings,progress}.md`. Tests 10/10.

## 2026-12-30: four defects in the tables, fixed and rebuilding
- An independent audit of the M1 code and the built h5 reported four table defects and five tooling ones.
  **Every one reproduced before it was touched** (`findings.md` 4.16). Stopped the running F4b build at
  310 of 1,830 fits and discarded it: all four are baked into anything a fit writes.
- Fixed: the unit conversion now scales radial coefficients only (it had scaled the dimensionless angular
  tables too, leaving an engine 11.3% short on every F0b product and 25.8% on every F4b one, worth
  1,111 E_up at ILE1-PRO0's median pose); F4b's azimuth is damped by `sin^2(theta)` at the poles, where it
  had given one geometry a 20.8 kT spread and an unbounded force; homotypic pairs share their angular
  tables, which the engine's `check_compatible` requires and 53 of 60 F0b tables violated; and each
  product is fitted against its own angular mean, a gauge that removes the flat direction the fit had
  walked to 248,601 E_up on ASN4-HIS3. An L2 penalty was tried for the last one and rejected on
  measurement: it both failed to bound the coefficients and moved the fitted energy 0.85 kT.
- Also fixed: `--over` ignored over-attractive pairs and `deep`; the gate scored a reversed `--pairs` name
  against the wrong bead order; `merge_tables` raised on a pair under both forms, so the planned merge of
  the F4b repairs onto the all-F0b build would have failed; `/long` had no `correction`; `cg_pair_tail.py`
  seeded its RNG with a constant.
- New `tests/test_cg_pair_tables.py`, 9 tests, each checked against the defect it guards before keeping.
  Suite 19/19. Smoke builds on both forms verified end to end: radial coefficients 65 E_up against
  248,601, exchange symmetry to 3.6e-15, zero azimuth dependence at the pole, `THR1-SER1` now scoring
  identically to `SER1-THR1`.
- Rebuilding the whole force field in one pass from 00:38 (9 shards, 1,830 F4b + 1,740 F0b bead pairs),
  using the 2026-12-29 gate's map, since the gauge preserves the fitted energy and the unit fix changes
  only storage. The full gate afterwards is the acceptance test.
- Files: `py/cg_pair_forms.py`, `py/cg_pair_build.py`, `py/cg_pair_gate.py`, `py/cg_pair_tail.py`,
  `tests/test_cg_pair_tables.py` (new), `upside4/{plan,findings,progress}.md`.

## 2026-12-30 (second): the damping was too blunt
- A second audit found two more defects; both reproduced (`findings.md` 4.17). Stopped the 00:38 rebuild at
  40 of 3,570 fits. Applied and verified one at a time, as asked.
- **`/long/correction` was 54 wide against a table 84 wide**, because `_width` took the form from its caller
  and the radial range from a constant. Wrote the shape test first and watched it fail, then fixed it and
  renamed the helper `_short_width`.
- **The `sin^2(theta)` azimuth damping killed the polar dependence too.** It sends all eight F4b products
  to zero at `cos_polar = +-1`, so a tip-facing and a backbone-facing approach got the same `V_iso(r)` and
  F4b stopped being a superset of F0b; measured on a built table, both poles gave exactly `V_iso(3.5 A)`.
  Held-out error was worse on 31 of the 31 state pairs built both ways, median +0.078. Replaced with
  `cos^2(theta) P_bar + sin^2(theta) P(phi)`, which damps the variation and not the factor: ARG-TYR 0,0
  back to 0.247 from 0.384, ASN-PHE 0,2 to 0.043 from 0.101, both within noise of undamped. It also makes
  the 4.16 gauge exact for F4b, since the factor averages to `P_bar` at every polar angle.
- Two of the M1.5d tests had encoded the over-damping (they asserted the azimuth factor vanishes at the
  pole). Replaced with threshold-free ones: the factor's range is exactly `sin^2(theta)` of the table's,
  and an F4b table with its added factors set to one reproduces the F0b table it came from everywhere,
  poles included. Dropped one redundant test of my own rather than loosen its arbitrary threshold.
- `diagnose_pair` now shares a homotypic pair's angular tables too: 49 free parameters against 64.
- Suite 21/21. Smoke build audited end to end: `/long` 84 wide on both datasets, exchange symmetry 3.6e-15,
  zero azimuth spread at both poles, radial coefficients 41.8 E_up. Full rebuild relaunched 01:54 into
  `runs/cg_dm_v2`.

## 2026-12-31, the built force field gated, and what it sends back

- **The rebuild finished 2026-12-30 23:44**: 18 shards, 1,740 F0b + 1,830 F4b = 3,570 bead pairs, merged to
  `runs/cg_dm_v2/all_v2.h5` (171 residue pairs). `audit_tables`, added for the reviewer's float32 check,
  reports long max|coef| 8.34 E_up and short/f4b 113, with `V_iso` positive at 0.7 A on every short table.
  The one outlier, short/f0b 2.49e5 on HIS5-ILE0 at 2.80 A, was investigated and is harmless: `V_iso`
  171,762 against `V_prd` -87,629 spans 84,133 to 259,391 E_up over all orientations, so there is no sign
  change and no cancellation, and float32's 0.015 E_up step sits against 1e5 E_up/A gradients.
- **Full PMF gate, 3,570 bead pairs**: `W_max` median 0.381 kT (shipped build 0.625, all-F0b 0.770), p90
  1.127, p99 1.980, max 4.468; deepest false well -2.714 against the all-F0b build's -16.232; **20 of 171
  pairs over the 1.5 kT cut** against 72, and **one false well** against 11.
- **Paired-product form** (`findings.md` 4.18), applied and tested on its own. Verified the pattern first:
  every diagonal state pair of all four homotypic aromatics fitted worse than every off-diagonal pair of
  the same residue pair. Rebuilt two of them: `PHE2-PHE2` 0.488 to 0.202 held-out and `W_max` 4.468 kT at
  contact to 1.586 at the 7 A seam, `HIS4-HIS4` 0.202 to 0.093 and -2.786 to +0.895. Off-diagonal controls
  moved within noise. The test that asserted `product[2] is product[1]` was asserting the mechanism and
  would have refused the better one; rewritten to assert `E(i,j) = E(j,i)` to 1e-12.
- **The one false well is the objective's measure, not a stuck fit** (`findings.md` 4.19). Refitting
  `ARG-ARG` moved the well from `ARG1-ARG3` to `ARG1-ARG4` at the same 5.075 A. Isolated the two changes:
  the same sample at `max_iter` 600 and 1000 wells at the same place, 1.158 against 1.708 kT, so the draw
  decides which pair and the cap only the depth. In that shell 23% of poses sit over 2 kT low and carry 81%
  of its Boltzmann weight, and the refit of `ARG1-ARG3` left 21% of poses low with 3.4% of the weight: it
  lifted the table rather than fitting them. Per-shell divergence is 7.42 at the well against 0.85 on a
  clean pair. Normalising the objective per shell is ruled out on proof, not preference: a shell-local
  relative entropy is shift-invariant inside the shell, so it frees one radial offset per shell, and a
  probe drove the 1.225 A shell to -146 kT. **Held-out residual, RMS and past-7 A error are all normal on
  `ARG1-ARG4`**; only the gate sees the well.
- **Repair prepared for review, not submitted**: 17 type pairs, 336 F4b fits, 93 tasks, `--array=0-3` at
  BLOCK=24 on broadwl, 81.6 core-hours and about 1.4 h wall (the longest task is one 6-fit group).
  `sbatch --test-only` is accepted. Shipped tree verified: builder md5-identical to local, 33 files, no
  bytecode, `out/` empty. `cg_pair_shard.sbatch`, `sync.sh` and `fetch.sh` now take the task list, output
  directory and merge base, so the repair runs the path the pilot measured rather than one of its own.
- Suite 22/22, including the new `test_a_repair_shard_moves_a_pair_between_forms`.

## 2026-12-31 (second): the repair ran, merged and installed; M1 is done but for the engine

The repair array `50497426_[0-3]` on midway2 broadwl, 4 nodes of 24 single-threaded workers over 93 tasks,
all four rows `COMPLETED 0:0`, longest 1:39:03 against 1.4 h predicted, peak 10.7 G of 56 G, 93 of 93
shards. Merged onto `base.h5` into `runs/cg_dm_v3/all_v3.h5` and installed over
`parameters/cg_dm/sidechain_pair.h5`; the file it replaced, the 12-29 pre-audit build with the four defects
of `findings.md` 4.16, is the `.bak` beside it.

- **The merge is exact, not approximately right.** `short/f0b` 1,740 to 1,542 and `short/f4b` 1,830 to
  2,028, a shift of **198**, which is what the 9 promoted pairs' state counts predict independently. The
  verifier reports 198 form changes, 336 coefficients moved (every bead pair of the 17 type pairs) and
  **0 bead pairs outside the repair set moved**, and the gate agrees: 3,234 of its rows are bitwise
  identical to the v2 run, the gate's per-pair seed being fixed.
- **The post-merge coefficient check the PMF gate cannot do** (the review's point about float32 force
  jitter): `short/f4b` max `|coeff|` came down 113 to 110, `short/f0b` is unchanged at 2.49e5 on HIS5-ILE0,
  which is not a repaired pair, and no short table is non-positive at 0.7 A in either group. Every
  `correction` dataset is exactly zero and every table finite.
- **Gate, whole force field**: `W_max` median 0.383 to 0.363, p99 1.986 to 1.976, max **4.468 to 3.600**,
  deepest well **-2.714 to -1.648**, type pairs over the 1.5 kT cut **20 to 10**.
- **The nine F0b promotions all landed**, from 1.50 to 1.86 kT down to 0.83 kT at worst (HIS-LYS), with
  ARG-ASN, GLU-THR and GLU-SER now reading 0.20 to 0.24.
- **The paired-product form did what it was derived to do and no more** (`findings.md` 4.18): HIS, PHE and
  TYR diagonals close onto one band and their outliers go; CYS, LYS, MET and TRP, already level, move by
  under 0.08 kT.
- **Two residuals are now understood rather than merely left.** `TRP-TRP` reads 2.19 to 2.28 kT on all 36
  state pairs equally and barely moved, so the aromatic inner wall is the form failing to represent that
  contact, not a fit artifact, and `PHE-TRP` 3.600 is the same between two aromatics. The `ARG-ARG` well
  moved a third time (`ARG1-ARG3` -2.714 to -0.055, new wells at `ARG1-ARG4` -0.796 and `ARG3-ARG3`
  -1.648): draw, iteration cap and form each move it, which is what a property of the objective's measure
  looks like. Both go to M1's correction term.
- Ledger row `cgdm-repair` deleted from `upside2-md/remote_jobs.md`, its measured packing cost kept in 1b.

M1.6, the engine side, is the only open item in M1.

M1.6 opened on the contract rather than on code, and two things came out of reading it. The two-branch
`is_compatible` rule was run over all 3,570 installed tables: each class is accepted by exactly one branch
and bitwise, 1,986 heterotypic F4b direct and 42 homotypic F4b crossed, so neither branch is optional.
And the form has no `r < 0.7 A` envelope where the engine's own spline has one, giving a tangential force
of 69,212 E_up/A at 0.1 A on HIS5-ILE0 (`findings.md` 4.20); the fix damps each product's angular
deviation toward its mean rather than damping the product, which is the only version that keeps the
gauge's coefficient-space fold-back exact.

**Step 1 of M1.6 applied and tested** (`py/cg_pair_forms.py`: `core_envelope`, cached
`ANGULAR_MEAN_WEIGHT`, the envelope in `pose_features`, `form_energy` and `stored_table_energy`; two new
tests). CG-DM suite 26/26, from 22. Checked against the prior baseline both ways: ten re-gated bead pairs
including HIS5-ILE0 and ARG3-ARG3 are identical in all ten columns, so the installed force field is
untouched at and beyond the first knot; and the tangential-force bound on HIS5-ILE0, which grew as
9,886 -> 19,771 -> 69,200 -> 692,000 E_up/A from 0.70 to 0.01 A, now turns over at
9,886 -> 10,161 -> 4,424 -> 910.

One claim had to be corrected in the doing. The region is **not** invisible to the fit: the reference-side
weight is 1e-307, but the symmetrised objective's reverse term multiplies the model's weight by the
reference energy, up to 1e16 kT, so three poses in 60,000 carry 0.67% of ARG1-GLN0's objective. A rebuilt
table would differ slightly. Still not rebuilding, on the measured margin instead: the shift is at most
0.92% on any pair tried and always improves with the stored coefficients. No `src/` code written yet.

**Step 2 of M1.6, the CPU C++, is done** (2026-12-31). Piece 1: `periodic_deBoor_value_and_deriv`,
`periodic_spline_mean` and the pole-safe `damped_azimuth`, whose gradient is exactly zero on the axis with
no division to protect. Piece 2: `placement_fixed_point_vector_vector`, the 9-dim instantiation of the
existing placement template, with the second vector's torque pulled back to N, CA and C. Piece 3a: the
short-range node `cg_pair_short`, one 661-wide block per ordered bead-type pair, F0b and F4b on the one
belief-propagation solver with the product count dispatched per edge. Piece 3b: the long-range node
`cg_pair_long`, a plain sum over residue pairs out to 17.5 A on the merged residue bead, outside belief
propagation and on a 6-dimensional bead, since its form has no azimuth and so needs no normal.

Files: `src/cg_pair_interaction.h`, `src/cg_pair.cpp` and `py/cg_pair_config.py` (new); `src/spline.h`,
`src/rotamer.cpp`, `src/placement.cpp`, `src/device_placement.cu`, `src/CMakeLists_M1.txt`,
`src/CMakeLists_Other.txt`, `py/upside_config.py`, `tests/node_fd.py`, `tests/test_cg_pair_tables.py`.

Tests: table versus engine worst 5.99e-06 (short, 170 poses) and 5.05e-07 (long, 108 poses), both
including the poles, the sub-knot core and mirrored blocks; `node_fd.py` bad 0 on force and on every
parameter derivative of both nodes, repeated for the short one on a two-type table where every live slot
is differenced; `param_deriv` against the float64 table derivative worst 1.53e-06 and 1.45e-06, which is
what reaches the core term; `regress.py compare` 0 of 4,055 arrays moved; CG-DM suite 19 tests.

Cost on ubiquitin: short 0.746 ms for 3,192 state pairs, long 0.100 ms for 1,490 residue pairs; on a
319-residue protein 2.233 ms and 0.340 ms. The 17.5 A list, M1.6's one open question, is 11 to 13% of
the pair cost, and the short node's per-edge product-count dispatch is worth 31%.

A NaN that appeared while timing was not left as a timing artifact: it came from the timing hack itself
(forcing 8 products strips each F0b pair's angular factor and the bare isotropic table overflows the
solver), and the padded edge was then shown finite and equal to that isotropic table to 3.0e-06.


**A review of Step 2 found a real out-of-bounds spline read** (`findings.md` 4.22), fixed before Step 3.
At `cos = +1` the cosine coordinate sits exactly at the top of its domain and the old reader took its
four coefficients from one bin too far; `polar_b` ends the long-range block, so the read left the
parameter array and the parameter derivative wrote past `Vec<84>`. AddressSanitizer on a standalone
kernel call is the only thing that sees it, since the fourth weight is zero and the numbers are
bit-identical either way. `bounded_deBoor_lane` and `bounded_deBoor_coeff_deriv` fix it without changing
any value, checked at an exact pole on the last residue pair against the table (3.7e-08) and its float64
derivative (5.3e-07).

Skipping the azimuth work on F0b edges went in with it and is worth 3.4% on the CPU. It moves the short
node's energy by one float32 ulp through FMA contraction; the two changes were separated and measured
one at a time to establish that the bounds fix itself is bitwise inert.


**Step 3's source is written and passes on the host backend** (2026-12-31). The device engine carries
both CG-DM nodes through one scalar kernel: `compute_edge` is now a template over the lane type, the
host's four lanes reach it through `cg_pair::four_lanes`, `DeviceRotamer` in `src/device_rotamer.cu` is a
template over the bead kernel instantiated for ff2.1 and CG-DM, and the long-range term is a small
`DeviceNode` in the new `src/device_cg_pair.cu`. Files: `src/device_cg_pair.cu` (new);
`src/cg_pair_interaction.h`, `src/cg_pair.cpp`, `src/device_rotamer.cu`, `src/device_nodes.h`,
`src/rotamer.cpp`, both CMake lists, `tests/device_v1.py`, `tests/test_cg_pair_tables.py`.

One portability defect was found before it reached nvcc: the cosine gauge weights were a namespace-scope
constant array, which device code may not read (`findings.md` 4.23), and are now a function's local
table.

Tests: `device_v1.py` 0 failed on `chig_cg.up` and on all 10 device-capable fixtures of
`runs/m16_baseline/fixtures`, ff2.1's rotamer configs included; `regress.py compare` 0 of 4,055 after
each of the two source changes; the equality tests return their earlier worst differences to the digit;
`node_fd.py` bad 0 on both nodes; 29 CG-DM tests.

A pole and core parity test was added on top: five two-element configs at 0.10 to 17.4 A with both bead
directions on the line, so each polar cosine sits within 2e-7 of +/-1. All pass, four of them only with
`--moves 60`, because at exactly the pole the cosine clamp's derivative is one-sided and the two engines
take different branches; the CPU does the same to itself under a 4-ulp move of its coordinates (median
196% of the gradient's RMS). `--moves` is a new option that samples the test's own rounding scale better
and leaves the pass rule and the default alone.

Left for the cluster: the nvcc build, parity on an A100 and the two nodes' GPU speed.


**Step 3 is done** (2026-12-31): the CUDA build and the GPU run, which closes M1.6 but for the
correction. Cluster tree `/project/trsosnic/yinhan/upside4` (`env_upside4.sh`, `build_gpu.sh`, CUDA 11.5
on the midway2 login node), job `66515066` on beagle3 (`remote_jobs.md` line `upside4-cgdm-gpu`). The
build was clean at the first attempt, and on an A40 every parity test passed: `chig_cg` and `ubq_cg`,
the five pole-and-core configs with `--moves 60`, and four ff2.1 configs, all 0 failed. A whole
evaluation, one core against the GPU: ubiquitin 1.049 against 1.137 ms at one system and 16.9 against
1.54 ms at sixteen; the 319-residue protein 3.14 against 1.41 ms and 50.4 against 2.37 ms.

The run also found a real defect, in the solver rather than the port (`findings.md` 4.24): at a frame
with 1.0 A of noise on every atom the potential is NaN on both engines, because bead overlaps put 9 of
332 rotamer-pair edges above the 87.3 E_up spread where `expf` underflows and one residue's belief has
nothing left to normalize. No guard was added; M2 measures whether dynamics reaches it.


## M2 step 1: the CG-DM protein config and the two-protein check (2026-12-31)

The config is written (`upside4/cg_dm_config.py`, `py/upside_config.py`'s `write_cg_pair`, `--cg-pair-table`
with `--cg-pair-library`): the released ff3.0 backbone, CG-DM's two pair terms, and the rotamer library's
own backbone-dependent prior as belief propagation's 1-body energy, aligned to `bead_order` and to the
ALA/GLY-skipped elements (`cg_pair_config.short_onebody_energy`). No trained side-chain parameter is in it;
`plan.md` M2 carries the term-by-term reasons, including the two holes it leaves on purpose (no side-chain
to backbone nonbonded term, no burial). The run temperature is `0.9420 T_up`, which is dry MARTINI's own
303.15 K: a PMF is the potential of mean force at the temperature it was integrated at, so CG-DM needs no
calibration of its own.

Checks of the 1-body term: `node_fd.py` bad 0 on 20 lines, a new test that it equals `-log rotamer_prob` of
the state each bead type names (30 CG-DM tests pass), and, against the engine, a state shift of one moves
the placed energy by 9 to 23 E_up where the claimed alignment sits 0.22 E_up from the library's own map,
which is bilinear against the engine's cubic interpolation. `device_v1.py` 0 failed on all four configs,
on the Mac's host backend and on an A40.

**What the check found (`remote_jobs.md` `upside4-m2-smoke`, job `66520901`, and `findings.md` 4.24):**
ubiquitin under CG-DM at zero correction holds its fold on the Mac over 20,000 tu of the panel's own
protocol, `TM 0.633` at the last frame and `0.608` over the run, against ff3.0's `0.697` and `0.764` on the
same seed and time step; `KE/1.5kT 0.92-1.21`, `CNmax 1.93 A`, `Rg 11.2 A` against a native 11.5, and 878 s
against ff3.0's 471 s. On the cluster the same config file and seed **goes NaN 18 steps from the native
structure**. The
builds agree: on the Mac's own 223 frames the cluster engine returns a non-finite potential on 37 of them
and the Mac engine on none, deterministically, at one thread or four, with `node_energy` agreeing to 3.4e-6
and `edge_energy` to 2e-3 E_up on 80 E_up and the same 50 infinite entries. Belief propagation in linear
float32 cannot carry this energy scale, and which build survives a frame is decided by rounding. M2's
panels are blocked on the log-domain solver.

## M2a: belief propagation in logarithms, CPU and CUDA (2026-12-31)

The solver defect of `findings.md` 4.24 and 4.25 fixed rather than worked around, and the panels unblocked.
`CGShortPairInteraction` carries `log_domain = true` and `PosQuadSplineInteraction` carries false;
`NodeHolder` and `EdgeHolder` are templates on that trait (`src/rotamer.cpp`) and `DeviceRotamer` runs the
same schedule on the same trait (`src/device_rotamer.cu`). Beliefs and messages are logarithms shifted to a
largest entry of zero, every product is a sum, every sum a `logsumexp` shifted by its own row maximum, and
the Bethe free energy carries both logarithms, so a rotamer pair of probability zero contributes the exact
limit `q log q -> 0`. No guard, clamp or epsilon floor was added, and the `1e-30f` of the linear path does
not appear in the log one. New file `tests/test_rotamer_log_domain.py`; `upside4/m2_smoke.py` takes
`--device` in place of `--gpu`, so a GPU node runs the device arm alone.

**Verified** (numbers in `findings.md` 4.26): `tests/regress.py compare` **0 of 4,055** against
`runs/m16_baseline/pre_m16.npz`, so ff2.1 is bitwise untouched; the one-edge THR-TRP graph's potential is
float64 `-log Z` to **6.0e-05** at spreads out to 3,462 E_up, where the linear solver is 8.5 to 69 E_up
wrong; `node_fd.py` **bad 0** on 28 lines; `device_v1.py` **0 failed** on the Mac host backend for
`chig_cg`, `ubq_cg`, the 10 device-capable fixtures and the five pole-and-core configs (`--moves 60`), and
**0 failed** on all eleven on an A40 (`remote_jobs.md` `upside4-m2a-log`, job `66529085`, 17 min, exit 0);
36 CG-DM tests pass.

**What it unblocks.** Ubiquitin's CG-DM config at `T = 0.9420`, `dt = 0.015`, the file that went NaN 0.27
tu in on the cluster, now runs 20,000 tu finite with **0 bad solves** on three Mac seeds (1,945 to 1,964 s)
and on the A40 (1,010 s), with **no underflowed rotamer-pair probability on any of 223 frames** against 20
to 34 per frame before, and no residue losing a rotamer on any of 15,164 residue-frames. It carries
within-edge spreads of 62,989 to 107,151 E_up where two beads come within 0.09 A, while every linear run
reports its largest finite spread as the float32 ceiling of 103.3. The same three seeds with the linear
solver put back: **one goes NaN at frame 98 on the Mac with 750,046 bad solves**, the other two finish.
`TM` over the run is 0.472, 0.340, 0.497 and 0.394 in log against 0.608 and 0.380 for the two linear runs
that finish, so the fix sits inside the seed scatter, and a 20,000 tu trajectory is chaotic at that scale:
two log runs of one seed on two engines differ by 0.08. The cost is 2.7x on the node and 2.2x on the
trajectory.

M2a was audited and committed as `f68c72b`.

## 2027-01-01 M2b launched: the zero-correction evaluation on both ff3.0 panels

**Built** (`plan.md` M2b): `upside4/m2b_panel.py` writes a CG-DM config per domain, runs a whole panel as
one `upside --gpu` process a seed, and scores TM, CA-RMSD, radius of gyration and health;
`upside4/m2b_meta.py` gives each domain its fold class from DSSP on the native backbone, with the
carbonyl O placed by Upside's own `Infer_H_O` rule; `upside4/m2b_diagnose.py` reads the three fingerprints
of what the zero correction leaves out. Cluster work directory `/project/trsosnic/yinhan/upside4/m2b`,
submission scripts `upside4/cluster/m2b_*.sbatch`, jobs in `remote_jobs.md` row `upside4-m2b`.

**The scorer reproduces ff3.0's published panel exactly.** Run over the release's own `f34_03` files in
the release's window, it returns mean TM **0.704**, TM > 0.5 **0.940**, RMSD median **1.89** and mean
**2.02 A** on panel44, which are the four numbers
`checks/ff34_20261130/logs/f34_read_t1_50336166.out` reports. The comparison therefore rests on one
scorer rather than on two, and ff3.0 now has per-domain values in the same strata as CG-DM.

**The fold classes reproduce the release's too.** DSSP on the native backbone puts 88 of the 89 mdCATH
domains in the class `candidates_mdcath.csv` drew them for, so the mdCATH fold rows can be read against
ff3.0's published ones, and panel44, which has no published classes, gets the same definition.

**The smoke passed end to end** (job `66539664`, A100): 2 domains x 2 seeds x 2,000 tu, every frame
finite, KE/1.5kT 0.83-1.25, CNmax 1.92 A, 1 belief-propagation non-convergence in four runs, which is
the solver's iteration limit and not a NaN. Throughput on that A100 is 364 steps/s for a 44-system
process and 108 for an 89-system one.

**Ran**: panel44 (`66540606`, 1 GPU, 2 h 44 min) and mdCATH89 (`66541143`, 2 GPUs, 5 h 59 min) on
beagle3, 20,000 tu, four seeds, T = 0.9420 T_up, plus a T = 0.8 control of each at ff3.0's own 10,000 tu
(`66556508` 1 h 24 min, `66565939` 4 h 44 min). A first mdCATH submission died at 40 s on a `--mem` I set
too tight for two 89-system processes; the resubmission takes the node's default share and peaked at
22.3 G.

**Result** (`findings.md` 4.27): zero-correction CG-DM holds **TM 0.365** on panel44 and **0.438** on
mdCATH89 where ff3.0 holds 0.704 and 0.760, paired **-0.340 [-0.367, -0.312]** and **-0.322 [-0.340,
-0.305]**, with CA-RMSD 5.63 and 6.66 A against 1.89 and 2.71. Every one of the 1,064 runs is finite,
`KE/1.5kT` per domain 1.020-1.086, largest C-N bond 2.13 A, and belief propagation missed its convergence
test on about 4e-5 of its solves without ever producing a NaN. Nothing has settled by 10,000 tu: read over
the whole 20,000 the two panels fall to 0.331 and 0.404.

**Diagnosis**: the temperature carries 0.146 of panel44's 0.339 gap and 0.113 of mdCATH89's 0.322, the
force field the rest (0.193 and 0.209), but the
structural fingerprints are identical at either temperature. Against each domain's own native structure, a
side-chain bead reaches 0.42 A of a foreign backbone atom where the native reaches 1.04, and sub-3 A pairs
run 8x to 10x the native count in every domain of both panels: the absent BB-SC table. Side-chain
neighbours run 15% and 19% above the native in every domain: the absent burial term. Charged overbinding
is not supported, opposite-charge contacts rising 0% and 16% where like-charge contacts rise 147% and
106%, so charge specificity is weaker than the native's rather than stronger.

**Stopped here for review**: M2c (the integrated carbonyl O) and M3 are not started.

## M2c: the integrated carbonyl O (2027-01-01)

**Built**: `upside_config.py --integrated-o` writes the four-atom `(N, CA, C, O)` layout; without it the
writer emits today's bytes. O is placed at `Infer_H_O`'s own geometry in the initial structure and held
there by the backbone's own spring constants (C=O bond `r0 = 1.24 A` at `k = 48`, the CA-C-O and
O-C-N_next angles at 175, a `Dihedral_oop`/`Spring_oop` planarity at 30), a set whose minimum is exactly
the placement for any backbone geometry. New node `infer_H_read_O` reads O from `pos` on CPU
(`src/hbond.cpp`) and GPU (`src/device_hbond.cu`) and emits the same 6-wide donors-then-acceptors output,
so no consumer's indices change and `Infer_H_O` keeps serving ff2.1, ff3.0 and the hybrid. `PivotSampler`
lost its two explicit C and next-N blocks for a `pivot_range` starting at the pivoted residue's C, which
is bitwise identical at stride 3 and correct at stride 4. The readers (`mdtraj_upside.py`,
`extract_vtf.py`, `get_info_from_upside_traj.py`, `get_protection_state.py`) and the test layer
(`index_oracle.py`, `device_dyn.py`, `invariance.py`, three new fixtures, `tests/test_integrated_o.py`)
take the stride from the config.

**Verified** (`findings.md` 4.29, `plan.md` M2c Checks): legacy configs bitwise unchanged
(`regress.py compare` **0 of 4,055**, `config_diff.py` clean on 28 fixtures, `index_oracle.py` 0
mismatches on 31); `node_fd.py` **bad 0** on all three four-atom fixtures; plumbing exact to float32
rounding (worst 1.739e-06, the `rotamer` node); `device_v1.py` **0 failed** on the Mac host backend and
on a beagle3 A40 (`66618160`); `pytest tests/` 40 passed; 24 short runs of 2,000 tu over four arms and
two timesteps all finite with `KE/1.5kT` 0.998-1.045 and both bonds thermal.

**Measured cost**: the fastest bonded mode rises from 767.61 to 944.80 E_up/A^2 on chignolin, 2.5% of it
from the C=O bond alone, which is why the plan's original "must not rise" rule was dropped for a
resolution statement (13.6 steps per period at `dt 0.015`, against a stability bound of `dt_max` 0.072).
O's thermal spread about the placement is 0.23 A on ff3.0 and scales as `sqrt(T)`.

**Stopped here for review**: the 44-domain panel (`upside3.md` 7.5 item 4) and M3 are not started.

## M2c audit fixes & M3a start (Antigravity, 2027-01-01)

- **M2c audit fixes:**
  - `src/monte_carlo_sampler.cpp`: `PivotSampler` now accepts both unified `[C, n_atom)` and legacy pre-built
    stride-3 `[nextN+1, n_atom)` `pivot_range` conventions (rotating `C` and `nextN` explicitly when outside
    `pivot_range`), restoring compatibility with existing `ff2.1`/`ff3.0` `.up` files on disk.
  - `py/advanced_config.py`: replaced all 16 hardcoded stride-3 formulas with config-derived `atoms_per_res`
    (3 or 4, raising cleanly on hybrid).
  - Added `test_pivot_moves_legacy_and_integrated_o` and `test_advanced_config_stride4` to
    `tests/test_integrated_o.py`. Rebuilt engine; `pytest` 47/47 passed.
- **M3a tables built (`py/cg_bb_sc_dm.py`, `parameters/cg_dm/bb_sc.h5`, `tests/test_cg_bb_sc.py`):**
  - Built all `5 x 84 = 420` dry MARTINI `BB-SC` spline tables (`P5, P4, Nda, N0, C5` x 84 SC states, `K = 4`
    damped-azimuth bounded products, `cutoff = 15.4 A`, exact zero correction beside `/table`) in 57.5 s on
    8 cores: `0 / 420` over the 1.5 kT cut, median `|W_max| = 0.229 kT`, p99 `0.736 kT`, max `0.739 kT`,
    deepest error `-0.062 kT`, min repulsive wall `+2.41 kT`, min core `+10.79 E_up`, max `|coeff| = 43.4`.
  - `tests/test_cg_bb_sc.py`: 5/5 passed. Next: CPU + CUDA `cg_bb_sc` 1-body node.
- **M3a CPU + CUDA engine, verification & cluster `panel44` launch (`findings.md` 4.30):**
  - Added `CGBBBead` (`cg_bb_bead`) + `CGBBSC` (`cg_bb_sc`) + `CGBBSCInteraction` in
    `src/{cg_pair_interaction.h,cg_pair.cpp,device_nodes.h,device_cg_pair.cu}`, wired via `--cg-bb-sc-table`
    in `py/{cg_pair_config.py,upside_config.py,run_upside.py}` and `upside4/{cg_dm_config.py,m2b_panel.py,m2b_diagnose.py}`,
    and documented in `up.md`.
  - Verified: `pytest` 48/48 passed; `node_fd.py` bad 0 on both 3-atom and 4-atom integrated-O configs;
    `regress.py compare` 0 of 4,055; `device_v1.py` 0 failed on Mac host + `beagle3` A40 (`66627452`, 1,464
    quantities across 5 configs); local ubiquitin 2,000 tu dynamics eliminated sub-3 A BB-SC clashes
    (`3.20 -> 0.00/frame`, trimmed RMSD `2.25 -> 1.33 A` 3-atom / `1.64 A` integrated-O, finite, healthy KE).
  - Submitted isolated `panel44` zero-correction `CG-DM + BB-SC` evaluation on `beagle3` (`66627993`
    `T=0.9420` running at 417 steps/s on A40, `66627994` `T=0.80`; recorded in `remote_jobs.md`). Moving to M3b.
- **M3b Stage A zero-init spline correction + GPU ConDiv trainer (`findings.md` 4.31):**
  - Added `/correction` loading (`py/cg_pair_config.py`) + radial-only mask & FD-verified grad projector
    (`py/cg_correction.py`, `tests/test_cg_correction.py` 2/2 passed; caught and fixed symmetric `InteractionGraph`
    2x factor).
  - Implemented `clamped_deBoor_basis_and_deriv` (`src/spline.h`), `DeviceNonlinearCoupling` (burial + D2b
    400 untied weights), D1 `bb_burial_pairing_spline`, D2 `cg_residue_density` + `cg_density_pair`, and D3
    per-type H-bond offsets (`py/cg_stage_a.py`, `py/upside_config.py`, `tests/test_cg_stage_a.py` 2/2 passed).
  - Built GPU ConDiv + L4 misfold replay + N2 class-balanced trainer (`upside4/train_stage_a.py`,
    `tests/test_train_stage_a.py` 2/2 passed).
  - Verified: 54/54 pytest, `node_fd.py` bad 0 on all nonzero Stage A nodes, `regress.py compare` 0/4,055,
    and `beagle3` A40 parity + 2-step GPU ConDiv smoke (`66629908`, 0/1,584 failed, `STAGE_A_DONE`). Moving to M3c.
- **M3c Zero-retraining pH + small-molecule ligand + CG-AA two-limit burial (`findings.md` 4.32):**
  - Added pure-NumPy `py/cg_ph_dm.py` (`tests/test_cg_ph.py` 2/2), `py/cg_ligand_dm.py` (`tests/test_cg_ligand.py`
    2/2), and `py/cg_aa_pilot.py` (`tests/test_cg_aa_pilot.py` 3/3). All three run on CPU and CUDA (`device_v1.py`
    0 failed) with **zero C++/CUDA engine changes** and zero retraining of `dE_theta`.
  - Verified full Upside 4 pytest suite (61/61 passed across engine + torch splits) and `regress.py compare` 0/4,055.
- **M4 experimental reweighting hooks (`py/cg_exp_targets.py`, `upside4/train_stage_a.py`, `findings.md` 4.33):**
  - Added exact Boltzmann/DiffTRe gradients for `I1` (IDR SAXS `Rg`), `N3` (Tsuboyama `dG_fold`/`ddG`), and
    `H5` (frozen-estimator mHDX-MS opening `dG_op`) and wired them as opt-in flags into `train_stage_a.py`.
  - Verified `< 2e-3` central FD through `ue.Upside` + 1-step `run_step` isolation (`tests/test_cg_exp_targets.py` 2/2, `tests/test_train_stage_a.py` 2/2).
  - Added holdout-guarded `upside4/prep_m4_targets.py` (`tests/test_prep_m4_targets.py` 4/4 passed; caught 3 `B0` leaks in `idp_ped45.pt`) and `upside4/stage_a_report.py` (`1/1 passed`).
- **M3a 44-domain `panel44` results (`findings.md` 4.30, all 3 GPU jobs `66627993`, `66627994`, `66631357` + 6 `broadwl` jobs COMPLETED `0:0`):**
  - Zero-correction `CG-DM + BB-SC` jumped `panel44` mean TM `0.365 -> 0.635` (`+0.270`, `p=1e-13`) at `T=0.942` and `0.511 -> 0.663` (`+0.152`, `p=3e-11`, beta `0.716`) at `T=0.80`, dropping sub-3 A BB-SC clashes `8.3 -> 0.0/domain` and closing ~79% of the gap to trained `ff3.0` (`0.704`).
  - Integrated carbonyl O (`panel44_bbsc_intgo_t080`) matched placed-O (`0.663` vs `0.663` TM, `2.26` vs `2.27 A` RMSD) with zero GPU overhead and `+0.005 Rg/Rg_nat` (`p=6e-5`). Fixed stride-4 native load in `upside4/m2b_diagnose.py`.
