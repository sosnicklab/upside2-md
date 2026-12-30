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
