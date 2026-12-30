# Upside 4 Plan

## Project Goal
Build Upside 4 as one additive Hamiltonian, `E_total = E_CG_ref(x) + dE_theta(x)`: a swappable physical
reference-force-field spline base with zero trained parameters, plus a correction layer that starts at exact zero.
The full specification, the measured v1-v3 scorecard and the milestones M0-M5 are in `upside4.md` (repo root).
This file tracks execution only.

## Retired: the PyTorch prototype (v1-v3, 2026-12-26 to 12-27)
`upside4/*.py` is the standalone 3-atom neural EBM (568k params) of prototypes v1-v3. It is superseded by the
redesign and is kept only for the reusable pieces named in `upside4.md` 2 (smooth `CondEmbedding`, aqueous
Debye-Huckel baseline, PED IDP data, CUDA-Graph settings) and for its measured scorecard. Four root causes closed
it: mismatched multi-sigma objectives, a 50 fs Stage 2 replay that never saw real misfolds, high-variance CG force
labels on 90 force-labelled proteins, and atomistic springs capping dt at 3 fs. Detail in `findings.md` 3 and
`progress.md`.

## Architecture and Key Decisions (redesign)
1. **Two separately stored parts.** `E_CG_ref` is physically derived and auditable against its derivation;
   `dE_theta` is trained, zero-initialised, L2-pulled toward zero. The runtime table is their exact sum, since a
   spline is linear in its coefficients.
2. **CG-DM is the first parent.** Dry MARTINI holds its solvent in its parameters, so every one of the 210 type
   pairs is a numerical Boltzmann integral with no umbrella sampling, and the same parent covers protein-protein
   and protein-lipid interaction in the hybrid. CG-AA (DES-Amber / TIP4P-D) follows through the same builder
   interface, and only CG-AA needs the two-limit burial mixing `U_dry + lambda(N_A, N_B)(W_water - U_dry - dB)`;
   CG-DM is a water-everywhere table by construction (`upside3.md` 7.4, "A second version").
3. **One side-chain definition** (states, conformers and weights, CG bead, F4b frame) read by both the pair-table
   builder and the hybrid `/sc_table` builder. It lives in `py/sidechain_cg.py`; `py/martini_build_tables.py`
   imports it rather than keeping its own copy.
4. **The CG bead is a mapping fixed before the derivation**, not a fitted parameter: each state's heavy-atom
   centroid (F1's mapping), with ff2.1's bead direction, and for F4 a second axis making a frame.
5. **F4b, not F4.** Unbounded F4 puts false wells where its data do not reach (`upside3.md` 7.4: 7.6 and 31 kT
   below the fitted half's minimum on MET-LEU and TRP-ILE). Every angular table is bounded in [-1, 1] through its
   coefficients, which a cubic B-spline cannot leave.
6. **The engine stays the validated C++/CUDA `upside --gpu`.** No PyTorch MD in the production path.

## Execution Phases

### M0: audit and freeze baselines (read-only)
- [ ] Confirm the `ff3.0` reference numbers used as gates: `panel44` TM 0.704 / RMSD 1.89 A, `mdCATH89` TM 0.760 /
      RMSD 2.71 A. Do not touch `parameters/ff_3.0` or the active `hdx-hi` / `hdx-urea` trees.

### M1: unified reference-FF spline builder (CG-DM first)
- [x] **M1.1** `py/sidechain_cg.py`: the shared definition (states, conformers, martini22 beads, CG centroid bead,
      F4b frame). `py/martini_build_tables.py` refactored onto it with its conformer output proved bitwise
      unchanged (coherence refactor: no result may move).
- [x] **M1.2** `py/cg_pair_dm.py`: the CG-DM pair free energy over the relative pose, by Boltzmann integration of
      dry MARTINI's published form (potential-shifted LJ + reaction field, `eps_r = 15`, cutoff 1.2 nm) over both
      states' conformers. Tests: SE(3) invariance, exact agreement with the analytic form, exactly zero past the
      cutoff plus bead reach, single-conformer reduction.
- [x] **M1.3** BU2 exposed checks on dry MARTINI's beads: guanidinium-acetate and butylammonium-acetate
      association constants against 0.37 and 0.31 M^-1 (Springs & Haake 1977).
- [x] **M1.4a** `py/cg_pair_forms.py`: F0, F2, F3, F4b fitted by relative entropy, residual read per pair as
      the fraction of the null model's relative entropy and as the Boltzmann-weighted RMS error in kT.
- [x] **M1.4b** The form each pair gets, against the 0.25 kT cut: 51 of 171 take F4b, every one of them an
      aromatic pair (`findings.md` 4.7). Three defects were found and fixed first, all invisible to the
      held-out residual: unbounded F0 digs false wells (4.8), the importance sampler starved the repulsive
      core (4.8), and the fit's basis was not the engine's spline (4.9).
- [x] **M1.5** All 171 type pairs built, merged and audited. The build ran 2026-12-28 16:48 to 12-29 01:25
      (8 h 37 min, 9 shards on the Mac), 2,388 F0b and 1,182 F4b state-pair fits plus 171 long-range fits,
      no errors in any log. `parameters/cg_dm/sidechain_pair.h5` holds 171 long tables, 2,388 F0b and
      1,182 F4b short tables, each beside a correction of the same shape that is exactly zero.
      1. The merge refused nothing: all 171 residue pairs and 3,570 bead pairs have a table, and every
         shard's table survives it bit for bit.
      2. Residual distribution over the 3,570 fits (`findings.md` 4.12): total RMS median 0.162 kT,
         p90 0.626, max 1.724. F0b median 0.095, F4b median 0.464. The F4b median is higher because F4b
         went to the aromatics, whose long-range tail is the hard part.
      3. The tables were checked against their own derivation, independently of the fit: 20,000 fresh
         uniform poses per bead pair, h5 coefficients through the engine's spline against
         `cg_pair_dm.pair_free_energy_kj_mol`. The RMS distribution reproduces the logs (median 0.162,
         p90 0.626, max 1.818), so the fit's reported numbers describe the stored tables.
      This audit found one defect the held-out residual cannot see, repaired in M1.5b.
- [x] **M1.5b** The contact shell is sampled and the false-well gate decides (`findings.md` 4.13).
      `sample_poses` gained a third mixture component, uniform in `r` over the short table's range, which
      takes the 3.0 to 3.5 A shell from 57 poses to 685 of 60,000 and leaves the estimator exact. GLU-LYS,
      ASP-LYS and ASN-MET were rebuilt and merged over the originals, which `merge_tables` now supports by
      letting a later shard replace a pair; the four Lys-carboxylate wells of 120 to 519 kT and ASN0-MET2's
      13 kT are gone (0.37 to 0.52 kT), with the RMS unmoved and an untouched control unchanged.
      Backup of the pre-repair file: `parameters/cg_dm/sidechain_pair.h5.bak`.
- [ ] **M1.5c** The force field is rebuilt on the gate that measures what a simulation feels
      (`findings.md` 4.14). Three defects were found and two are fixed in the builder; the third is
      recorded above as the split's cost.
      1. The long-range objective is least squares on the uniform-pose measure. Done.
      2. The form map is re-decided by the PMF gate at the user's 1.5 kT cut, which needed an F0b table
         for every pair first. The all-F0b build and its gate are done and put **72 of 171 residue
         pairs (1,830 of 3,570 bead pairs) over the cut**, every one of the 11 false wells among them.
         Done, and the map stands; the tables built from it were discarded with M1.5d's four defects.
- [ ] **M1.5d** The four defects an independent audit found in the built tables, each reproduced before it
      was fixed and each now covered by `tests/test_cg_pair_tables.py` (`findings.md` 4.16): the unit
      conversion applied to the angular tables, F4b's undamped azimuth at the poles, homotypic tables
      fitted asymmetrically, and the radial tables' flat direction. All four are fixed and the whole force
      field is being rebuilt in one pass from 2026-12-30 01:54. The build that was running when the audit
      landed was stopped at 310 of 1,830 fits and discarded.
- [ ] **M1.5e** A second audit found the azimuth damping of M1.5d too blunt and `/long/correction` written
      at the short table's width (`findings.md` 4.17). Both fixed and tested one at a time, each verified
      against the defect before the next was touched; the 00:38 rebuild was stopped at 40 of 3,570 fits.
      3. Two file-layout defects fixed: `merge_tables` wrote the `short` group's attributes onto
         `short/f0b` and `short/f4b` instead, so a merged file did not have a shard's layout, and
         `/long/form` held each residue pair's *short* form beside `/long`'s own `form` attribute. The
         dataset is redundant with the `f0b` and `f4b` subgroups and is gone. Re-merging the existing
         shards through the fixed writer left every table bit-identical.
- [ ] **M1.6** The engine side: `src/` reads the two tables and the correction. F4b's eight products with
      both azimuths and the 17.5 A long-range pair list are both new to the C++, and the long-range pair
      list's cost has not been measured.

### M2: zero-correction evaluation (BU5) and the carbonyl O
- [ ] CG-DM at `dE_theta = 0` on `panel44` and `mdCATH89`; integrated carbonyl O checked per `upside3.md` 7.5.

### M3-M5
Per `upside4.md` 4: zero-init spline correction (Stage A, `D1-D4`) with `L4` misfold replay and `N2` class
balance; experimental targets `H5`, `N3`, `I1` one at a time; then the Stage B decision.

## Decisions (user, 2026-12-28)
- **CG-DM carries the pipeline** despite failing BU2 by 16-28x on its one charged-bead pair. It exercises the
  shared definition, the diagnostic, the engine's new forms and the correction's training while CG-AA's
  explicit-water sampling runs, and the size of the correction its charged pairs need becomes a measured
  entry in the FF-alignment diagnostic rather than a hidden error.
- **The pair interaction splits at short and long range.** Today's state-resolved table and belief
  propagation keep the engine's 7 A cutoff; the free energy past it becomes one F0b table per residue-type
  pair on the prior-merged residue bead, on a longer pair list and outside belief propagation. The
  measurement that justifies it is `findings.md` 4.3: past 7 A the tail carries at most 0.2 kT of state
  dependence. It keeps F0's angular form because the tail has angular structure (4.5) and gains nothing
  from more (4.11).

## Revised Decisions
- **A table's unit conversion touches its radial coefficients only** (2026-12-30, `findings.md` 4.16). The
  angular tables are dimensionless and bounded in [-1, 1]; the form is linear in the radial coefficients
  and multilinear in the rest, so a factor applied to the whole stored vector gives
  `lambda V_iso + lambda^3 V_prd A1 A2` on F0b and `lambda^6` on F4b's products instead of `lambda E`.
  The first build applied it to the whole vector and the gate divided the whole vector back, which is
  self-consistent and wrong: an engine reading the file would have been 11.3% short on every F0b angular
  product and 25.8% short on every F4b one. The gate now converts the energy, never the coefficients, so
  it measures the file rather than the fit.
- **An azimuth table is damped toward its own mean at its bead's poles** (2026-12-30, `findings.md` 4.16
  and 4.17). At `cos_polar = +-1` the line is the bead's own axis and the azimuth does not exist, while its
  Cartesian gradient grows as `1/sin(theta)`; the first build's F4b tables gave one geometry a 20.8 kT
  spread of energies there on PHE0-PHE0. The factor is
  `cos^2(theta) P_bar + sin^2(theta) P(phi)`, which holds the azimuth's variation to `O(sin(theta))` while
  leaving the polar dependence whole. Damping the factor itself by `sin^2(theta)` was tried first and
  rejected on measurement: it sends all eight F4b products to zero at the poles, so `V_iso(r)` alone
  carries a tip-facing and a backbone-facing approach alike, F4b stops being a superset of F0b, and
  held-out error rose on 31 of the 31 state pairs built both ways. The damping is part of the table, so the
  engine's F4b node must carry it too.
- **A homotypic pair shares its two angular tables** (2026-12-30, `findings.md` 4.16). Two identical beads
  carry no labels, so `E(i,j)` must equal `E(j,i)`; `check_compatible` in `src/interaction_graph.h` reads
  a homotypic pair's one table as both orders and refuses a set whose two angular blocks differ. The first
  build fitted them independently and left 53 of 60 F0b and all 24 F4b homotypic tables asymmetric.
- **Each product is fitted against its own angular mean, as a gauge** (2026-12-30, `findings.md` 4.16).
  `V_iso + V_prd A1 A2` is exactly degenerate wherever the angular factor is constant, and the first build
  walked that flat direction to `V_iso = +248,601 E_up` against `V_ang = -144,581` on ASN4-HIS3, a
  difference float32 cannot hold. Fitting `V_iso + V_prd (A1 A2 - <A1 A2>)` removes the direction and
  removes no function from the family; the offset is folded back into the isotropic table at storage, so
  the engine reads the form it always did. An L2 penalty on the magnitude was tried first and rejected: it
  trades fit quality against magnitude instead of removing the degeneracy, and at a weight heavy enough to
  bound the coefficients it moved the fitted energy by 0.85 kT.
- **`dE_theta` corrects the long-range table too**, which now carries a zero-initialised `correction` of
  its own, per `upside4.md` 102's "same grid as `V_CG_ref`".
- **The rebuild is one pass with the gate's map, not two** (2026-12-30). The gauge preserves the fitted
  energy exactly and the unit fix changes storage only, so a heterotypic F0b table's energy is what the
  2026-12-29 gate already measured; rebuilding all 171 pairs on F0b again to re-derive the same map would
  cost 2.5 h for nothing. The 72 pairs over the cut are built on F4b and the other 99 on F0b in one pass,
  and the full gate afterwards is the acceptance test. A pair that still exceeds the cut is repaired by a
  shard named last, which `merge_tables` now applies as a change of form.
- **The form map is decided by the PMF gate at a 1.5 kT cut** (user, 2026-12-29, `findings.md` 4.14).
  It replaces BU1's "F4b where F0's Boltzmann-weighted RMS residual exceeds 0.25 kT", which was set after
  the data but on a residual weighted by the reference, and so could not see the one error that is left:
  the tables are too repulsive by 1 to 4.7 kT at 3.3 to 4.4 A on 884 of 3,570 bead pairs, because a
  product of two bounded angular tables cannot carve a cone as narrow as the one dry MARTINI forbids.
  Rebuilding ARG-ARG as F4b takes 2.4-5.5 kT to 0.45-1.34. A pair now takes F4b when F0b's largest PMF
  error over the range the pair visits exceeds 1.5 kT, measured by `py/cg_pair_gate.py` on a full F0b
  build rather than on a screen's proxy. `cg_pair_build.py` therefore takes `--form` instead of a map file
  and a threshold, and which pairs took which is read off the built file's `short/f0b` and `short/f4b`.
- **The long-range table is fitted by least squares on the uniform-pose measure**, not by relative
  entropy (2026-12-29, `findings.md` 4.14). Either relative entropy weights a pose by the isolated pair's
  own Boltzmann factor, which for a 17.5 A term is dominated by a contact well the term never carries;
  it left TRP-TRP 1.0 kT too attractive from 9 to 12 A, worth 5.5 kT of spurious cohesion per TRP at 40
  neighbours. The new objective leaves the RMS unchanged and takes the shell-weighted mean error, the
  part that accumulates over neighbours, from -0.138 kT per pair to -0.017. The short-range tables keep
  the symmetrised relative entropy: inside 7 A the energy is unbounded and the pair's own measure is the
  one that matters.
- **The force field's acceptance gate is `py/cg_pair_gate.py`**, the error in the potential of mean force
  shell by shell, with the clash fraction beside it. The witness gate (deepest model pose, reference read
  there) and `table_energy_floor_kt` are retired: the first overstates a narrow cone by three orders of
  magnitude, the second flags every F4b table. The witness gate's finding stands where it was a real
  well; `findings.md` 4.14 shows the new gate reads those at full depth (-25.1 kT on pre-repair
  ASP1-LYS0) and reads the artifacts at zero.
- **The long-range table spans the full range and is fitted on the pooled state pairs, past 7 A only**
  (2026-12-28, `findings.md` 4.11). The plan had it switched on over [5, 7] A by a C2 quintic and fitted to
  the merged bead's own free energy. Both parts were wrong and the measurement says so:
  - A start radius leaves poses carried by neither term, because the two terms read different beads and a
    state's bead sits up to 3.76 A from the merged one. The switch is gone; the table runs the whole way in
    (inside the spline, through its coefficients, so there is still nothing extra for the engine to
    evaluate) and the short table corrects it where both act.
  - The merged bead's own free energy is a log-sum-exp over state pairs, so it follows the most attractive
    one and invents a tail where there is none: it turned ASN-SER's 0.054 kT tail into a 1.2 kT error. The
    target is instead the state pairs' own free energies, pooled at their Dunbrack priors, over the poses
    past 7 A where the long term is the whole model.
- **The long table's cutoff is 17.5 A**, the shortest on the engine's 0.7 A knot grid that covers every
  pair's measured tail at 0.05 kT (`findings.md` 4.10). Its runtime cost is not yet measured.

## Known Errors / Blockers
- **BU2 fails on CG-DM, by the rule's own margin.** Dry MARTINI's `Qd-Qa` pair gives an association constant
  of 10.3 M^-1 (bound) or 5.9 M^-1 (excess) against 0.37 and 0.31 M^-1 by experiment, and it cannot tell
  guanidinium from butylammonium because its map gives both heads the same bead type. `upside3.md` 7.4's rule
  ("stops for the user" past a factor 2) is met. Ruled on above: carry on, and read the correction's size.
- **The split is not exact, and TRP-TRP is where it costs most.** Past 7 A one state-blind table carries
  the whole interaction, and for TRP-TRP that leaves 1.5 kT against the 3.0 kT truncation would leave
  (`findings.md` 4.11). A richer angular form does not help; only state resolution would, and that is what
  the split exists to avoid. This is the largest single error in the CG-DM base and it is reported, not
  assumed small.
- **The 17.5 A long-range pair list has not been costed.** It is 15.6 times the volume of the 7 A list,
  against one bead per residue instead of up to six states and no belief propagation. If it proves too
  slow, the trade is a shorter cutoff, whose cost `findings.md` 4.10 gives pair by pair.
- **The split leaves the aromatics 1.9 kT out at 6.5 to 8.5 A**, the largest error that survives the
  rebuild. For TRP0-TRP0 the PMF is 1.89 kT too repulsive at 7.2 A, where the state-blind long table on
  the merged bead is the whole model and TRP's state bead sits up to 3.76 A from the merged one. Neither
  objective reaches it (`findings.md` 4.14) and only state resolution past 7 A would, which is the cost
  the split exists to avoid. Reported, bounded, not repaired.
- **Retired as mis-measured** (`findings.md` 4.14): the "7 A seam loses charge repulsion, 20 kT on
  ARG-ARG" and the "170 aromatic pairs over-bind by 1 to 3 kT" entries. Both were depths at the model's
  own favourite pose. In the PMF the first is 0.02 kT for ARG3-ARG3 at 6.5 A and the second is 0.3 to
  0.5 kT of *under*-binding at the minimum. Nothing was done about them because there was nothing there.
- **ALA and GLY get an identically zero CG-DM table**, since martini22 gives them no side-chain bead.
