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
- [x] **M1.5c-e** The force field is rebuilt on the gate that measures what a simulation feels, with the
      defects two independent audits found fixed first, each reproduced before it was fixed, applied and
      tested one at a time, and each now covered by `tests/test_cg_pair_tables.py` (`findings.md` 4.14,
      4.16, 4.17). They were: the long-range objective; the unit conversion applied to the angular tables;
      F4b's undamped azimuth at the poles and then its over-blunt first damping; homotypic tables fitted
      asymmetrically; the radial tables' flat direction; `/long/correction` at the short table's width; and
      two file-layout defects in `merge_tables` and `/long/form`. The form map is the PMF gate's at the
      user's 1.5 kT cut, which needed an F0b table for every pair first: that build put **72 of 171
      residue pairs (1,830 of 3,570 bead pairs)** over the cut, every one of the 11 false wells among them.
      The rebuild on that map ran 2026-12-30 01:54 to 23:44 into `runs/cg_dm_v2/all_v2.h5`, 171 pairs and
      3,570 bead pairs, and is gated (`findings.md` 4.19): `W_max` median 0.381 kT against the shipped
      build's 0.625, p99 1.980, **20 of 171 pairs over the 1.5 kT cut** against the all-F0b build's 72, and
      **one false well** against 11.
- [x] **M1.5f** What the gate on that build sent back, repaired in one array of **17 type pairs, 336 F4b
      fits, 93 tasks** on midway2 broadwl (`50497426_[0-3]`, 4 nodes x 24 workers, all `COMPLETED 0:0`,
      longest row 1:39:03), merged onto `all_v2.h5` into `runs/cg_dm_v3/all_v3.h5` and installed over
      `parameters/cg_dm/sidechain_pair.h5` (the backup beside it is now the 12-29 pre-audit build).
      1. The **9 pairs the gate promoted from F0b to F4b**, all of them too repulsive at contact
         (`CYS-MET, ARG-ASN, ARG-VAL, ARG-SER, GLU-THR, HIS-LYS, ARG-GLN, HIS-SER, GLU-SER`): every one
         now reads under 0.83 kT, from 1.50 to 1.86 before.
      2. The **8 homotypic F4b pairs** on the paired-product form of `findings.md` 4.18
         (`ARG, CYS, HIS, LYS, MET, PHE, TRP, TYR`): the form does what it was derived to do and no more.
         Where a residue had a diagonal outlier the outlier is gone and the diagonals close onto one band
         (HIS 0.82-2.04 with one at -2.79 becomes 0.853-0.895; PHE 1.58-4.47 becomes 1.59-1.92; TYR
         1.18-2.83 becomes 1.22-1.41); where they were already uniform nothing moves (CYS, LYS, MET, TRP).
      3. The merge is arithmetically exact: `short/f0b` 1,740 to 1,542 and `short/f4b` 1,830 to 2,028, a
         shift of **198**, which is what the 9 promoted pairs' state counts predict, and the 3,234 gate
         rows outside the 17 type pairs are bitwise unchanged.
      4. The residuals left for M1's correction, **not** chased here: the 7 A split seam; the aromatic
         inner wall, now shown to be a representation limit of the form rather than a fit artifact, since
         `TRP-TRP` reads 2.19-2.28 kT on all 36 state pairs equally and `PHE-TRP` 3.60 is the force field's
         worst row; and the `ARG-ARG` false well, which the repair moved rather than removed (item 2 of the
         Revised Decision below, `findings.md` 4.19).
- [ ] **M1.6** The engine side: `src/` reads the short table, the long table and the correction. Steps
      1, 2 and 3 are done, so both tables run on the CPU and on a GPU, the 17.5 A list is measured at
      11 to 13% of the pair cost, and sixteen systems evaluate 11 to 21 times faster on an A40 than on a
      core. What is left is the correction, which neither node reads yet: it is exactly zero in the shipped file, so nothing in the
      numbers above depends on how it enters, but adding it to the base at write time would put one
      parameter set where the design has two and M3 would then train the sum. How it enters is M3's
      decision and is taken there.
      1. **The energy the kernel must evaluate is `stored_table_energy`, exactly** (`findings.md` 4.20):
         `E = B(r).c_iso + sum_k (B(r).c_k_rad) prod_t (D_t.c_k_t)`, with `B` the cardinal cubic basis at
         `clip(r/0.7, 1, count-2)`, which is the engine's `clamped_deBoor` already. **Neither `tanh` nor
         the `product_mean` subtraction appears**: both are fit-side and are folded into the stored
         coefficients, `tanh(free)` into the angular tables and the mean offset into the isotropic radial
         one. Reapplying either in the kernel would make the engine disagree with the file. The angular
         designs are `CosineSpline` for `polar_a`, `polar_b` and `twist` (15 coefficients, cosine mapped
         to `(cos+1)(count-3)/2 + (count-1)/2`, the existing `angular_coord`) and `AzimuthSpline` for
         `azimuth_a` and `azimuth_b` (12 coefficients, **periodic** on `[-pi, pi)`, which the engine does
         not yet have), each azimuth damped by `(1 - cos^2 theta) D + cos^2 theta / count` against its own
         bead's polar cosine (`findings.md` 4.17).
      2. **Nothing in the new nodes or readers hardcodes a count.** The residue-type and bead-type counts
         and the table dimensions are read from the file, off `residue_order`, `bead_order` and each
         table's own shape, never written as 18, 84, 54, 660 or 84 in the C++ or CUDA. Constant-pH
         titration adds `ASH`, `GLH`, `HIP`, `LYN` and `CYM` as types of their own and a ligand adds its
         own bead types, both of which `upside4.md` 3 puts on this same builder with no retraining; a
         hardcoded count turns each of them into an engine rewrite. The same rule is what lets a future
         parent force field be swapped in without touching `src/` (`upside4.md` Pillar 1 2).
         * The distinction that makes this implementable: a **count** (how many residue types, bead types,
           pairs) is a property of the system and is read; a **width** (54, 660, 84) is a property of the
           functional form, is a `constexpr` of the form's struct as `PosQuadSplineInteraction` already
           does, and is **checked** against the dataset's second dimension with both numbers named in the
           error. A ligand bead type changes the first and never the second.
      3. **The exchange relation has to hold for heterotypic and homotypic pairs by different routes**
         (user, 2026-12-31). `interaction_param` is read as a dense `(n_type1, n_type2, n_param)` array
         covering **both orders** (`src/interaction_graph.h:355`), while the force-field file stores one
         table per *unordered* bead pair. So the relation appears twice and both halves must agree.
         * **The writer** fills `p_ji` as `p_ij` with the two beads exchanged: within each product, swap
           `polar_a` with `polar_b` and `azimuth_a` with `azimuth_b`, leaving radial and twist alone and
           **leaving the product order alone**. Slot `k` maps to slot `k`.
         * **The check**, `is_compatible(p1, p2)` (`src/bead_interaction.h:184`, reached from
           `check_compatible` at `:398` because `symmetric = true`), is given `p_ij` and `p_ji` for a
           heterotypic pair but **the same block twice** for a homotypic one. It must accept, for each
           product pair `(2m, 2m+1)`, either
           - **direct slot match**, `swap_ab(p1[k]) == p2[k]`, which is the heterotypic case, where all
             eight products are fitted free and `2m` and `2m+1` carry different radial and twist tables,
             and is also the tied homotypic case; or
           - **crossed pair match**, `swap_ab(p1[2m]) == p2[2m+1]` and `swap_ab(p1[2m+1]) == p2[2m]`,
             which is the paired homotypic form of `findings.md` 4.18, where `2m+1` *is* `2m` exchanged.

           Either branch makes the product multiset invariant under the exchange, so the summed energy is
           symmetric; a block that is neither is refused. Run over the installed file, each class is
           accepted by exactly one branch and bitwise: 1,986 heterotypic F4b pairs direct, 42 homotypic
           F4b pairs crossed, 1,500 + 42 F0b pairs direct (`findings.md` 4.18). Testing only the direct
           match refuses all 42 of the second, and testing only the crossed match refuses all 1,986 of
           the first.
         * **`is_compatible` must return `false`, not throw.** The present one throws
           `"bad angular match"` from inside its angular loop, which cannot be caught and retried, so a
           disjunction written on top of that shape silently becomes its first branch alone.
      4. **The `r < 0.7 A` envelope goes into the form, not the kernel, and damps the deviation rather
         than the product** (`findings.md` 4.20). The left end condition fixes the slope, not the value, so
         the clamped spline is flat at a nonzero value below the first knot and a product's tangential
         force grows as `1/r`, reaching 69,212 E_up/A at 0.1 A on HIS5-ILE0.
         * The naive form of the fix, multiplying each product term by `x^2 (3 - 2x)` as
           `src/bead_interaction.h:65` does, **breaks the gauge**: `fitted_coefficients` folds the
           `product_mean` offset back in coefficient space, so damping the product alone leaves
           `(1 - env) sum_k <A_k> R_k(r)` unfolded, measured at up to 2,654 E_up on HIS5-ILE0.
         * Use `E = B.c_iso + sum_k (B.c_k_rad) [env A_k + (1 - env) m_k]` with `m_k = <A_k>`, which
           collapses to the fitted form with the envelope on the gauge-centred deviation and is therefore
           exact at every radius. Below the first knot the energy is exactly the fitted isotropic table,
           flat and orientation-free, and that core plateau is positive on all 3,570 tables (minimum
           10.567 E_up).
         * `m_k` is a fixed weight vector against the stored angular coefficients, constant per bead pair
           and product. It is formed inside the kernel rather than precomputed at load (piece 3a): the
           graph has no per-type-pair load hook, a value derived from `interaction_param` would be
           silently stale after `set_param` during M3 training, and `1 - env` is exactly zero at and
           beyond the first knot, so in a normal run the means are never formed at all.
         * It goes into `stored_table_energy` and `form_energy` in `py/cg_pair_forms.py` as well as the
           kernel, so the gate measures what the simulation feels; a kernel-only version would be a clamp
           making the engine disagree with its own file.
         * **No rebuild, on a measured margin rather than on invisibility.** The region is visible to the
           fit through the reverse KL, whose multiplier is the reference energy (up to 1e16 kT), so three
           poses in 60,000 can carry 0.67% of a pair's objective. The envelope shifts the objective by at
           most 0.92% on any pair tried and always in the improving direction with the coefficients
           already stored, so the installed tables sit within that margin of the enveloped optimum
           (`findings.md` 4.20). Revisit only if M2 shows the core height mattering.
      5. **The long-range term is a second node, not a second table in the first.** One F0b table per
         *residue* pair on the prior-merged residue bead, 17.5 A, outside belief propagation, against the
         short table's per-rotamer-state pair at 7 A inside it. Its radial count is 27 against the short
         table's 12. The 17.5 A pair list was the one real unknown in M1.6; measured in piece 3b it is
         11 to 13% of the pair cost, so the design stands.
      6. **How it is verified**, in this order: a table-versus-engine equality test that evaluates the
         installed `.h5` through `stored_table_energy` and through the new node at the same poses and
         requires agreement to float32 rounding, which is the spline-table rule stated as a test;
         `tests/node_fd.py` on each new node; then `tests/regress.py compare`, which must show no array
         moving, since nothing in ff2.1 or ff3.0 reads these nodes.
         * The worktree had never been built and its `.venv` lacked `tables`, `scipy` and `prody`, so the
           harness could not run at all. Both are fixed, and the **pre-M1.6 baseline is recorded**:
           `runs/m16_baseline/pre_m16.npz`, 4,055 arrays over the 28 fixtures in
           `runs/m16_baseline/fixtures`, taken while the only source change was additive. Rebuild with
           `python tests/fixtures.py <dir>` then `python tests/regress.py dump <work> <out.npz> <dir>/*.up`.

      **Step 3's source is written and runs on the host backend** (2026-12-31). The device engine now
      carries both CG-DM nodes, and the way it does is the point: there is **one scalar kernel**, and the
      two engines differ only in how they reach it. `compute_edge` became a template over the lane type,
      `float` for the device's one edge per thread and `Float4` for the host's four, with
      `cg_pair::four_lanes` turning a host group into four calls of the same function. The solver itself
      needed no second copy either: `DeviceRotamer` in `src/device_rotamer.cu` is now a template over the
      bead kernel, instantiated for `PosQuadSplineInteraction` and `CGShortPairInteraction`, since the
      schedule reads nothing from the kernel beyond the edge. The long-range node is its own small
      `DeviceNode` in the new `src/device_cg_pair.cu`: it sums the graph's edges into the system's
      potential, sets every edge's sensitivity to one and propagates, which is the CPU node line for
      line. `rotamer.cpp`'s `RotamerDeviceNode` trait gained the CG specialisation and `CGLongPair` a
      `make_device`; both `.cu` files are in `DEVICE_SRC` of both CMake lists.
      * **One portability defect found and fixed before it reached nvcc.** The cosine gauge weights were
        a namespace-scope `constexpr float[15]` read inside the kernel. Device code may use a
        namespace-scope constant of builtin scalar type by value but **not one of array type** (CUDA C++
        Programming Guide, const-qualified variables), and the gauge is part of the energy in the core,
        so the device evaluates it. They are now the local table of a `cosine_mean_weight(j)` function,
        which both engines compile. The numbers are the same vector and the same test holds them against
        `py/cg_pair_forms.py`.
      * **Verified on the host backend**, which is the device code compiled as C++ and run serially, so
        it exercises the device node shapes and index arithmetic but not nvcc's codegen:
        `tests/device_v1.py` on `chig_cg.up` **0 of 156 failed**, and on the 10 device-capable fixtures of
        `runs/m16_baseline/fixtures` **0 failed** of 384 quantities each, ff2.1's own rotamer configs
        included, so templating the solver moved nothing there. `tests/regress.py compare` against
        `runs/m16_baseline/pre_m16.npz` **0 of 4,055**, twice (after the lane template, after the gauge
        function), and the table-versus-engine equality tests return the same worst differences to the
        digit (short 5.879e-06, long 2.381e-07). `tests/node_fd.py` on `chig_cg.up` is bad 0 on both
        nodes' forces and both parameter derivatives.
      * **The pole and core poses are a test of their own** (`tests/device_v1.py --frames`, the generator
        is in the session scratchpad): five two-element configs, three short and two long, each at
        separations of 0.10, 0.35, 0.70, 3.50 A and out to the cutoff, with both bead directions on the
        line between them so each polar cosine sits within 2e-7 of +/-1. **0 failed** on all five. Four of
        them need `--moves 60` rather than the default 4, and the reason is physics, not tolerance: at
        exactly the pole the cosine clamp's derivative is one-sided (`findings.md` 4.23), the two engines'
        placement outputs differ in the last bits, and they land on opposite branches. The CPU does the
        same to itself: under a 4-ulp move of the atom coordinates its own gradient at that pose moves by
        a median of 196% of its RMS. `--moves` only samples the test's existing rounding scale better; the
        pass rule is unchanged, and the default stays 4.
      **Step 3 is done** (2026-12-31): the nvcc build and the GPU run. The tree is
      `/project/trsosnic/yinhan/upside4` (`env_upside4.sh`, `build_gpu.sh`, CUDA 11.5 on the midway2
      login node, `obj_c2` installed as `obj`), the job `66515066` on beagle3, and the record is
      `remote_jobs.md` line `upside4-cgdm-gpu`. It compiled with no error and no new warning, and on an
      A40 every config passed: `chig_cg` and `ubq_cg` **0 failed**, the five pole-and-core configs **0
      failed** with `--moves 60`, and ff2.1's `1ubq`, `1ubq_rotamer`, `chig` and `chig_springs` **0
      failed**, which is the templated solver on a real GPU.
      * **Speed**, one whole evaluation (energy and derivative), one CPU core of the node against its
        GPU: ubiquitin (68 residues, 288 beads) 1.049 ms against 1.137 ms at one system and 16.9 ms
        against 1.54 ms at sixteen (**10.9x**); the 319-residue protein 3.14 ms against 1.41 ms
        (**2.24x**) and 50.4 ms against 2.37 ms (**21.3x**). One small system does not fill an A40, which
        is the expected shape: the win is in holding many systems, which is how a REMD ladder runs.
      * **One real defect came out of the GPU run, and it is the solver's, not the port's**
        (`findings.md` 4.24). At `ubq_cg`'s 1.0 A-noise frame the potential is NaN on both engines: bead
        overlaps the noise creates put 9 of 332 rotamer-pair edges above the 87.3 E_up spread where
        `expf` underflows, 170 combinations have a probability of exactly zero, and one residue's belief
        then has nothing to normalize. ff2.1's trained tables have no such core, so this is the CG-DM
        energy scale meeting a float32 solver. No guard was added. M2 has to measure whether dynamics
        ever reaches it; the fix, if it does, is the scaling the code's own FIXME names, and it is a
        deliberate departure since it moves ff2.1 bitwise.

      **Step 2 piece 3b is done** (2026-12-31), which closes Step 2: the long-range node, `cg_pair_long`
      in the new `src/cg_pair.cpp`, a plain sum over residue pairs out to 17.5 A on the bead a residue's
      rotamer states merge to at their Dunbrack priors, outside belief propagation. Its bead is 6-dim
      (position, direction) on the existing `placement_fixed_point_vector_only`, since the long form has
      no azimuth and so needs no normal; the group name carries a `_cg` suffix, which the node type
      matches as a prefix, to keep it apart from ff2.1's placement of its own side-chain bead. Both terms
      are now written by one `write_cg_pair`, and both sit at the integrator's slow level: the attribute
      defaults to the fast one, which would have put the 17.5 A tail on a shorter timestep than the 7 A
      table.
      * **The 17.5 A pair list is cheap, which is what item 5 left to measure.** On ubiquitin it is
        **0.100 ms** for 1,490 residue pairs against 0.746 ms for the short term's 3,192 state pairs; on
        a 319-residue protein (183 of them carrying a bead) **0.340 ms** for 5,105 pairs against 2.233 ms
        for 8,857. The long term is **11 to 13%** of the pair cost at both sizes. The 17.5 A sphere holds
        15.6 times the volume of the 7 A one, but it is searched over one bead per residue rather than
        4.1 rotamer states, and each edge is one product of four spline evaluations with no solver, so
        the long range costs a fraction of the short.
      * Verified: **table versus engine** worst **5.05e-07** over 6 pair/order combinations x 18 poses,
        including a mirrored block, both poles, 0.35 and 0.10 A inside the core and 17.49 A at the cutoff
        edge; **`tests/node_fd.py`** on the config carrying both terms, force and both parameter
        derivatives **bad 0** on both frames and for both nodes; **`param_deriv` against the float64
        derivative of `stored_table_energy`** worst **1.45e-06** over 5 pairs x 6 radii;
        **`tests/regress.py compare`** against `runs/m16_baseline/pre_m16.npz` **0 of 4,055**; the CG-DM
        suite 19 tests, two of them new and holding the config's dense tables and the engine's widths
        against the file. A 20-unit dynamics run of ubiquitin with both terms keeps Rg at 11 A and
        `avg_kinetic_energy/1.5kT` at 0.996.
      * `max_n_edge` needs no attribute on either node: its default of `n_elem^2/2` is above the
        complete graph on both, so no conformation can overflow the pair list.

      **A spline read past the end of the long block, found in review and fixed** (2026-12-31).
      `deBoor_lane` takes its bin from the integer part of its coordinate, so at the very top of a
      table's domain (`cos = +1`, coordinate 13.0 of 15 coefficients) it reads a fourth coefficient that
      is not there. Where a cosine table has another table after it the fourth weight is zero and only
      the read is wrong; `polar_b` **ends the long block**, so there it read past the parameter array and
      `deBoor_coeff_deriv` wrote past `Vec<84>`. AddressSanitizer on a standalone call of the kernel
      reports `heap-buffer-overflow ... 0 bytes after 336-byte region` at the pole and nothing one ulp
      away from it.
      * Fixed with `bounded_deBoor_lane` and `bounded_deBoor_coeff_deriv` in `src/spline.h`, which hold
        the bin at the last one and carry the position within it to 1. That is the same cubic on four
        coefficients that exist: a bin's right end gives the basis `(0, 1, 4, 1)/6` and the slope the
        next bin would have given at its left end. Below the top the bin is the one `deBoor_lane` picks
        and the arithmetic is identical. Both CG kernels use it for every cosine table.
      * **The fix changes no number.** The same pose through the pre-fix kernel, compiled without the
        sanitizer so the read is not trapped, gives a bit-identical energy: the fourth weight is exactly
        zero, so what was read never entered the arithmetic. What it was is an illegal access, which on
        CUDA faults rather than passing silently.
      * Checked at an exact `cos_polar_b = +1` on the **last** residue pair, which is the last block of
        the allocation: energy against `stored_table_energy` to **3.7e-08** and `param_deriv` to
        **5.3e-07** at five radii, all under AddressSanitizer. The engine cannot be steered onto the
        exact pole (its frames round, reaching 0.999999523), so this check calls the kernel directly;
        through the engine the same pair agrees to 4.3e-08 with `node_fd` force **bad 0**.
      * ff2.1's `PosQuadSplineInteraction` has the same reader but puts its two angular tables first and
        its two radial tables last, so its off-the-end read lands on the next table inside the same block
        and never leaves the allocation. Nothing to fix there, and `regress.py compare` stays 0 of 4,055.
      * One consequence to record: moving the azimuth work behind the form test changed the short node's
        energy on ubiquitin by one float32 ulp (-102.186974 to -102.186981), through FMA contraction,
        since dropping the known-zero azimuth terms changes the fused chain of the terms before them.
        The bounds fix alone reproduces the original bitwise, which is how the two were separated. No
        baseline is broken: the CG nodes are not in the regression record, the table-versus-engine worst
        case is unchanged at 5.987e-06, and `node_fd` is bad 0 either way.

      **Step 2 piece 3a is done** (2026-12-31): the short-range node, `src/cg_pair_interaction.h` and
      `RegisterRotamerSidechain<CGShortPairInteraction> cg_pair_short`, written by
      `write_cg_pair_short` in `py/upside_config.py` from the pure construction in `py/cg_pair_config.py`.
      F0b and F4b pairs share the one existing belief-propagation solver and its `EdgeHolder`, which they
      can because CG-DM's residues have 3 or 6 rotamer states, counts `calculate_n_elem` already carries.
      * **One graph, one 661-wide block, dispatched per edge.** F4b-ness is a property of a *pair*, not
        of a bead, so the beads cannot be split into two type spaces and two dense graphs would walk
        every edge twice. Slot 0 of a block holds the product count, 1 or 8, so an F0b edge evaluates one
        product and reads no twist or azimuth table and its padded slots are never touched. The slot is a
        count, not a coefficient: its parameter derivative is zero and `int(p[0] + 0.5f)` survives
        `node_fd`'s largest step (0.202). Measured on ubiquitin, the dispatch is worth 31%: **0.738 ms**
        against **1.074 ms** for the same energy with every F0b block rewritten as an equal-valued
        8-product block. An F0b edge also skips the third frame axis and both `atan2f` calls, worth a
        further 3.4% on the CPU and more on a GPU, where the arctangent is dearer.
      * **One scalar kernel for both engines**, called four times per `Float4` group, rather than a
        four-lane kernel. The azimuth table is periodic, so the four coefficients a point reads wrap and
        cannot be loaded as four consecutive floats; sixteen of a full edge's forty-nine spline
        evaluations and both `atan2f` calls are scalar whatever else is done; and the product count
        differs from edge to edge, which a four-lane kernel could only dispatch on when all four edges
        happened to agree. Bitwise CPU/GPU parity in Step 3 follows from there being one kernel.
      * Verified, in the order item 6 sets out:
        - **Table versus engine**, 10 pair/order combinations x 17 poses: worst relative difference
          **5.99e-06**. Three of the ten read a mirrored block, and the poses include both poles at once
          (`cos_polar_a = +1`, `cos_polar_b = -1`) at 3.50, 0.70 and 0.35 A, and off-axis core poses at
          0.35 and 0.10 A.
        - **`tests/node_fd.py`** on `chig_cg.up`: force **bad 0** on both frames (median 3.2e-04 and
          3.6e-04), parameter derivative **bad 0** for `cg_pair_short` [4,664,016] and for the placement
          node [756]. Its 200-slot sample of 4.66 M parameters is mostly dead on a 10-residue protein, so
          it was repeated on a cut-down two-type table where every live slot is differenced: **bad 0** on
          4 pairs x 4 poses, 1,158 live slots of 2,644 at a core pose.
        - **`param_deriv` against the float64 derivative of `stored_table_energy`**, which is the only
          check free of the engine's float32 noise and the only one that reaches the `1 - env` term:
          worst **1.53e-06** over 6 pairs x 5 poses (0.35, 0.50, 0.69, 2.6 and 4.5 A), both forms, three
          mirrored blocks.
        - **`tests/regress.py compare`** against `runs/m16_baseline/pre_m16.npz`: **0 of 4,055 arrays
          differ**, none only in either record.
      * Cost and mix on ubiquitin (288 elements, `cg_pair_short` alone): 2,652 edges, **792 F4b (29.9%)**
        and 1,860 F0b, **0.738 ms** per energy evaluation with the solver, 0.28 us per edge.
      * `src/rotamer.cpp` gained a `RotamerDeviceNode<BT>` trait because `device_rotamer.cu` names
        `PosQuadSplineInteraction` outright; the CG type returns `nullptr` from `make_device` until Step 3
        gives it a kernel. Legacy behaviour is unchanged, which the regression record shows.
      * A NaN seen while timing was chased to its cause rather than left: forcing every block to 8
        products to measure the dispatch zeroes each F0b pair's angular factor, leaving the bare
        isotropic table at up to 1,243 E_up on one edge, which overflows the solver. The padded edge
        itself is finite and reproduces the isotropic table to 3.0e-06, so the kernel is clean and the
        honest timing is the equal-energy one quoted above.

      **Step 2 piece 2 is done** (2026-12-31): `placement_fixed_point_vector_vector`, the 9-dim
      `(point, vector, vector)` instantiation of the existing `PlacementNode` template, plus
      `max_pos_dim` 8 to 9 in `src/device_placement.cu` so the device path can carry it. The frame is
      `frame_from_bead` in `py/sidechain_cg.py`, fixed in the backbone frame, so it adds no degree of
      freedom and the two vectors rotate without translating.
      * Values checked against the existing 6-dim node on the same affine: dims 0:6 **bitwise equal**, a
        variant whose third slot repeats the first vector has dims 6:9 **bitwise equal** to its own 3:6,
        and `|w|` and `w.v` are preserved to 1.9e-6, which is what separates a rotated VECTOR from a
        translated POINT at that slot.
      * The pullback could not be reached by `tests/node_fd.py`, which differences a potential leaf and
        so sees a CoordNode only through a consumer, and nothing consumes this one until piece 3. Rather
        than argue from the template's symmetry, a throwaway `cg_place_probe` potential
        (`E = sum w[d] x[d]`, sensitivity the constant `w`) was registered to force the chain through:
        **force bad 0 and parameter derivative [774 = 86 x 9] bad 0 on both frames**, which covers the
        second VECTOR's torque into `affine_alignment` and on to N, CA and C. The probe is removed.
      * `tests/regress.py compare` against `runs/m16_baseline/pre_m16.npz`: **0 of 4,055 arrays differ**,
        none only in either record. The one `bad 1` that `node_fd` reports on
        `rotamer param placement_fixed_point_vector_only` is pre-existing, reproduced on the untouched
        fixture, and is a marginal finite-difference noise case in ff2.1 code.
      * The permanent writer for this node belongs with piece 3's config writing; piece 2's configs were
        built ad hoc in the check.

      **Step 2 piece 1 is done** (2026-12-31): `periodic_deBoor_value_and_deriv` and
      `periodic_spline_mean` in `src/spline.h`, and `damped_azimuth` with `core_envelope` in the new
      `src/cg_pair_interaction.h`. Checked against `py/cg_pair_forms.py`: value to 2.5e-7 and mean to
      2.7e-8, both float32 rounding; the analytic gradient matches central differences to 1e-5 away from
      the pole; at the exact pole the factor is the table's mean and the gradient is exactly `0, 0`, with
      the finite difference falling as `O(h)` (10.00x and 9.92x per decade, reaching 0 at `h = 1e-4`),
      which is what confirms the analytic zero rather than hiding a divergence.

### M2: zero-correction evaluation (BU5) and the carbonyl O

**What the CG-DM config carries, and what it deliberately does not.** M2 measures what `E_CG_ref` is worth
on its own, so no trained side-chain parameter goes into it. Every backbone term is the released ff3.0 one
and is identical in anything M2 compares, so it cancels from the comparison; every side-chain term is
CG-DM's or is off.

| term | M2's CG-DM config | why |
|---|---|---|
| bonded springs (bond 48, angle 175, omega 30) | as released | geometry, not a fitted energy |
| Ramachandran (`parameters/ff_3.0/rama.dat`, `sheet`, `common/rama_reference.pkl`) | as released | the NDRD baseline of `upside4.md` 3 is not built yet, so ff3.0's trained basin depths are the one trained backbone input M2 carries |
| backbone sterics (`--backbone`: N, CA, C, CB) | as released | fixed radii |
| backbone H-bond (`parameters/ff_3.0/hbond.h5`) | as released | trained strength, same in both arms of any comparison |
| side-chain pair | `cg_pair_short` + `cg_pair_long` | the CG-DM base itself |
| side-chain 1-body | Dunbrack `rotamer_prob`, aligned to `cg_pair_short`'s `bead_order` | `rotamer_prob` is bitwise identical in `ff_2.1` and `ff_3.0`, so it is the published library rather than a trained parameter, and belief propagation without it would make every rotamer equally likely a priori, which is also what the long-range table's prior-merged bead assumes |
| side-chain to backbone (`hbond_coverage`, `hbond_coverage_hydrophobe`) | **off** | both are trained ff2.1 tables indexed by ff2.1's own bead types, and they are many-body corrections Stage A owns. CG-DM has no BB-SC table yet, so side-chain to backbone nonbonded energy is **zero** in M2. Expect over-packing, since only N, CA, C, CB hold two backbones apart and nothing stops a backbone crossing a neighbour's side-chain bead. Measuring that cost is the point; the repair is a CG-DM BB-SC table, which is M1 work |
| burial and environment (`environment.h5`, `bb_env.dat`) | **off** | trained against ff2.1's own pair term, and its burial dependence double counts what the explicit 17.5 A tail now carries. Stage A's `D1`/`D2` reintroduce burial zero-initialized |

- [x] the 1-body Dunbrack prior: `cg_pair_config.short_onebody_energy` and a `placement_scalar_cg` node on
      `cg_pair_short`, in `short_elements` order, checked by `node_fd.py` and against `-log p` directly.
- [x] `py/run_upside.py` passes `cg_pair_table` and `cg_pair_library` through, so a panel script can build
      a CG-DM config the same way it builds an ff3.0 one.
- [x] a 2-protein end-to-end smoke test (chignolin, ubiquitin) on CPU and GPU before any panel
      (`upside4/m2_smoke.py`): ubiquitin holds its fold on the Mac over 20,000 tu, `TM 0.608` over the run
      against ff3.0's `0.764` on the same seed, and the same config goes NaN 18 steps in on the cluster,
      which is `findings.md` 4.24 and 4.25 reached by ordinary dynamics rather than by a noise frame.
- [x] **the log-domain solver, which the panels waited on** (user 12-31, done 12-31): `logsumexp` shifted
      by the row maximum, on both engines, scoped by the compile-time trait `log_domain` so ff2.1's
      `PosQuadSplineInteraction` keeps its linear solver. `findings.md` 4.26 holds the measurements.
      * **ff2.1 is bitwise untouched**: `tests/regress.py compare` against `runs/m16_baseline/pre_m16.npz`
        **0 of 4,055**, re-measured after the device port and again after the comment pass.
      * **Exact where the answer is known**: on a one-edge THR-TRP graph the potential is float64 `-log Z`
        to **6.0e-05** at rotamer-pair spreads from 27 to 3,462 E_up, and the marginals to 2.7e-05, where
        the linear solver is 8.5 to 69 E_up out. New test `tests/test_rotamer_log_domain.py`, 6 cases; the
        CG-DM suite is 36 tests and passes in either collection order.
      * **`tests/node_fd.py`** on `chig_cg.up`: **bad 0** on all 28 lines, both CG nodes' forces and all
        four parameter derivatives.
      * **`tests/device_v1.py`**: on the Mac host backend **0 failed** on `chig_cg` and `ubq_cg` (264
        quantities each, the 1.0 A-noise frame included, which the linear solver returned NaN on), on the
        10 device-capable fixtures of `runs/m16_baseline/fixtures`, and on the five pole-and-core configs
        with `--moves 60`. On an **A40** (`beagle3`, job `66529085`) the same eleven configs, **0 failed**
        on every one, ff2.1's `1ubq`, `1ubq_rotamer`, `chig` and `chig_springs` included.
      * **The run that died 18 steps in now runs**: ubiquitin's CG-DM config, `T = 0.9420`, `dt = 0.015`,
        20,000 tu, three seeds on the Mac and seed 1 again on the A40, **223 frames finite with 0 bad
        solves every time** and **no rotamer-pair probability underflowed on any frame**, against 20 to 34
        per frame under the linear solver. The same three seeds with the linear solver put back: one
        **goes NaN at frame 98 on the Mac with 750,046 bad solves**, the other two finish. `TM` over the
        run is 0.472, 0.340, 0.497 and 0.394 in log against 0.608 and 0.380 for the two linear runs that
        finish, so the fix sits inside the seed scatter rather than below it. The log solver carries
        within-edge spreads of 62,989 to 107,151 E_up at bead approaches of 0.09 to 0.18 A, where every
        linear run reports its largest finite spread as the float32 ceiling of 103.3.
      * **Cost**: `cg_pair_short` is 1.556 ms against 0.575 ms on ubiquitin, 2.7x the node and 2.2x the
        whole trajectory. No guard, clamp or floor was added, and no tolerance was moved.
- [x] **M2b: CG-DM at `dE_theta = 0` on `panel44` and `mdCATH89`** (done 2027-01-01, `findings.md` 4.27:
      mean TM **0.365** and **0.438** against ff3.0's 0.704 and 0.760, paired **-0.340** and **-0.322**;
      the temperature carries 0.146 of panel44's gap and 0.113 of mdCATH89's, the force field the rest;
      the absent BB-SC table and the absent burial term show in every domain of both panels, charged
      overbinding does not), against ff3.0's `TM 0.704` / `0.760`
      and `RMSD 1.89` / `2.71 A` (`checks/ff34_20261130/logs/f34_read_t1_50336166.out`,
      `checks/ff34_fullval_20261204/read_mdcath.txt`). The panels are `ff3_selection`'s, read and never
      written; the protocol is `ff3_selection/panel.py`'s, so the number is native stability, not de novo
      folding: start from the domain's native structure, heat from `T/20` to `T` between `t 96` and
      `t 400`, seeds 1 to 4, frame interval 10, pivot MC every 5 tu, `dt 0.015`, TM every 10th frame after
      `t 2,000` by the benchmark's own `tmscore.py` at `step 2`, CA-RMSD over every frame after `t 2,000`
      with 10 residues trimmed from each terminus. Code `upside4/m2b_panel.py` and `upside4/m2b_meta.py`,
      cluster work directory `/project/trsosnic/yinhan/upside4/m2b`.
      Two settings depart from ff3.0's panel on purpose, and the report carries both:
      * **`T = 0.9420 T_up`** (303.15 K on ff3.0's calibration) where the panel ran `0.8`. A potential of
        mean force is the free energy only at the temperature it was integrated at, so CG-DM's tables have
        one physically meaningful temperature and it is not the panel's. The confound this creates is
        answered by a control arm of CG-DM at `T = 0.8` on `panel44`, which meets ff3.0's published
        numbers at their own temperature.
      * **20,000 tu** where the panel ran 10,000, scored in both ff3.0's window (`t 2,000` to `10,000`)
        and the whole run, so the second half says whether the structures are still moving.

      The diagnosis of what the zero correction leaves out is `upside4/m2b_diagnose.py`, three
      fingerprints read on the scored frames with each domain's native structure as the reference:
      the closest approach of a side-chain bead to a foreign backbone atom and the count of such pairs
      under 3 A (the absent BB-SC table), side-chain neighbours within 10 A (the absent burial term),
      and contacts within 6 A between opposite charges against contacts between like charges (dry
      MARTINI's `Qd`-`Qa` attraction, which the panel's implicit solvent would screen). The like-charge
      count is the control that separates charge overbinding from plain collapse.
- [x] **M2c: integrated carbonyl O** (`upside3.md` 7.5), before M3 so the correction is built on the final
      backbone. O becomes a real particle in `pos` with its own bonded springs, and a node reads it for the
      terms that used the placement. H stays placed, the hybrid keeps its derived O, and ff2.1 and ff3.0
      configs stay bit for bit what they are. The design below was settled before any source change, on the
      two layout audits recorded in `findings.md` 4.28.

      **1. Opt-in.** `upside_config.py --integrated-o`, passed through `run_upside.upside_config`. Without
      it the writer emits today's bytes, which `tests/config_diff.py` checks against the frozen
      `runs/m16_baseline/fixtures`. `advanced_config.py` reads the stride from the config it opens and
      raises if an option it cannot express under stride 4 is asked for.

      **2. Layout.** `N, CA, C, O` at `4i .. 4i+3`, the hybrid's order (`up.md` 5), uniform over every
      residue including each chain's last. Two things decide the order. A psi pivot rotates
      `{O_i, N_{i+1}, ...}`, which is one contiguous range only if O sits between C and the next N; and
      `tests/index_oracle.py`'s `Layout`, `tests/device_dyn.py` and the hybrid's `(n_res, 4)` map already
      read this order, so they gain a case rather than a branch. `upside_config.py` gets one source of
      truth for the map (`atoms_per_res` and `atom_N/CA/C/O(res)`) and every writer in `findings.md` 4.28's
      list goes through it; at stride 3 the helpers return today's indices, so the output is unchanged.
      The config records the layout as `/input/pos._v_attrs.atoms_per_residue`, since `hybrid_control` also
      implies the BB block and the fixed-slot treatment, which integrated O must not inherit.

      **3. The initial O.** `--integrated-o` keeps taking the three-atom `.initial.npy` and inserts the O
      rows itself at `Infer_H_O`'s own placement, `O = C - 1.24 unitvec(unitvec(C-CA) + unitvec(C-N_next))`.
      Nothing in the training tree or in `PDB_to_initial_structure.py` has to be regenerated, and Check 2
      becomes exact by construction. Each chain's last residue has no next N: its O goes in the N-CA-C
      plane at 120 degrees from CA-C on the far side from N, which is where its springs put it.

      **4. Bonded terms for O**, physical, fixed before the tests, and reusing the existing nodes. The
      C=O bond is a row appended to `Distance3D` and `Spring_bond`, `r0 = 1.24 A`, `k = 48 E_up/A^2`, the
      backbone's own `--bond-stiffness`, which is the cap `upside3.md` 7.5 argues for at unit mass. The
      two angles CA-C-O and O-C-N_next are rows appended to `Angle` and `Spring_angle` at
      `cos 120 deg`, and the planarity term is a new `Dihedral_oop` and `Spring_oop` on
      `(O, C, N_next, CA)` with target `pi` and `pbc` as the omega spring has. Each chain's last residue
      gets the bond and the CA-C-O angle only; its azimuth about CA-C is a free coordinate, which is what
      a terminal carboxylate O has and costs nothing since it is not an acceptor.

      This set has its **exact minimum at the placement for any backbone geometry**, which is why it is
      this set. `Angle` reads a cosine of normalised vectors and `Distance3D` a length, so radius and
      direction separate: the bond fixes `|O-C| = 1.24`, and with `u = unitvec(CA-C)`, `v = unitvec(N-C)`
      and the O direction `n`, the angle energy `(u.n - c0)^2 + (v.n - c0)^2` has gradient
      `2(-cos phi - c0)(u+v)` at `n = -unitvec(u+v)`, which is parallel to `n` and so has no tangential
      part whatever the CA-C-N angle `2 phi` is. The angles alone leave the out-of-plane direction flat at
      `2 phi = 120 deg` and unstable below it, which is the planarity term's job, and that term is exactly
      `pi` at the placement for any `phi`. The residual gradient at the placement is measured, not assumed.

      The angle and planarity stiffnesses are the backbone's own constants for the same kind of term, 175
      and 30. The rule this plan first wrote for them, that the integrated layout's fastest bonded mode must
      not exceed the three-atom layout's, cannot be met at any angle stiffness and has been replaced by the
      measurement. The largest eigenvalue of the bonded Hessian on chignolin is 767.61 E_up/A^2 placed and
      944.80 integrated; the attribution run (k_O_angle = 0, k_oop = 0) gives 786.80 for the C=O bond alone,
      787.67 with the planarity term and 944.80 with the angles, so the bond by itself raises the spectrum
      2.5% because C gains a bonded neighbour, whatever the angles are set to. What the timesteps need is
      resolution, not a frozen spectrum: 1/omega_max falls from 15.1 steps per fastest bonded period to 13.6
      at dt 0.015 and from 25.2 to 22.7 at dt 0.009, both far from the stability bound (dt_max 0.072 and
      0.065). The bond's own stiffness, the one `upside3.md` 7.5 names, is met exactly at 48.

      **5. The node that reads O.** New type `infer_H_read_O` (CPU `src/hbond.cpp`, device
      `src/device_hbond.cu`), same 6-wide output and same donors-then-acceptors order as `infer_H_O`, so
      no consumer's `index1`/`index2` changes. Donors are inferred exactly as today from
      `donors/id (n,3)` and `donors/bond_length`. Acceptors read `acceptors/id (n,2) = (C, O)` and emit
      position `O` and direction `d = unitvec(O - C)`; the pullback is exact, `sens_v = (sens_d -
      (d.sens_d) d)/|O-C|`, to `O` with `+sens_pos + sens_v` and to `C` with `-sens_v`. The writer picks
      the group name from one module variable, so the twelve consumers of `b'infer_H_O'` follow it.
      `Infer_H_O` is untouched and keeps serving ff2.1, ff3.0 and the hybrid.

      **6. The pivot fix** (`findings.md` 4.28): delete the two explicit blocks that rotate C and the next
      N, narrow the disjointness check to `rama_atom[0..2]`, and write `pivot_range = [C_i, n_atom)`.
      Bitwise identical at stride 3, correct at stride 4.

      **7. Readers.** `mdtraj_upside.py` reads the O column instead of rebuilding it and takes the
      previous C from the map; `extract_vtf.py`, `get_info_from_upside_traj.py` and
      `get_protection_state.py` follow the map; `tests/index_oracle.py` and `tests/device_dyn.py` gain the
      stride-4 non-hybrid case; `tests/invariance.py` stops naming atoms by `% 3`; `tests/registry.py`
      gains the new node type and the new writers; `tests/fixtures.py` gains an integrated-O fixture, built
      into a fresh directory so `runs/m16_baseline/fixtures` stays frozen.

      **Checks**, all four run; the numbers are in `findings.md` 4.29.
      - [x] 1. `tests/node_fd.py`: `chig_intgo` 69 lines, `chig_intgo_hbbb` 75 and `1ubq_intgo` 69, all
            **bad 0**. `Spring_oop`'s large median error on frame 0 is the native frame sitting at the
            minimum (`E = 2.05e-11`, `max|F| = 3.40e-05`); the noise frame gives a median of 4.7e-05.
      - [x] 2. **Plumbing.** With every O at the placed engine's own `infer_H_O` acceptor position, the
            worst shared node differs by **1.739e-06** (`chig_intgo`, `chig_intgo_hbbb`) and **6.37e-07**
            (`1ubq_intgo`), in both cases `rotamer`, whose belief propagation amplifies float32 rounding;
            every other node is at or below 3.2e-08. The bonded gradient at the placement is
            **2.48e-05** E_up/A on chignolin and **2.67e-04** on ubiquitin, against 1.15e+01 and 3.10e+01
            on the backbone.
      - [x] 3. **Regression and parity.** `tests/regress.py compare` against `runs/m16_baseline/pre_m16.npz`:
            **0 of 4,055 differ, 0 only in A, 0 only in B**. `tests/config_diff.py` on the 28 frozen
            fixtures: no dataset and no attribute differs apart from the `/input/args` strings.
            `tests/index_oracle.py`: **0 mismatches on 31 fixtures**. `tests/device_v1.py` **0 failed** on
            the Mac host backend and on a beagle3 A40 (`66618160`), 12 configs each. `pytest tests/`:
            **40 passed**.
      - [x] 4. **Short dynamics**, 24 runs of 2,000 tu from the native, seed 1, ubiquitin and the panel44
            domains `3udcA02` and `1w0tA00`, four arms at both timesteps (`upside4/m2c_dynamics.py`,
            `runs/m2c_dyn`): every run finite, **0 NaN**; 0 bad solves in 23 of 24, the exception being
            CG-DM `1w0tA00` at `dt 0.009` with the O **placed** (9). `KE/1.5kT` run means 0.998-1.045
            with the new degrees of freedom counted; `C=O` 0.685-1.831 A and `C-N` 0.744-1.905 A, both
            about 4.3 sigma of `sqrt(kT/48)` over 22,500 samples a run; O's spread about the placement
            0.230-0.234 A on ff3.0 and 0.249-0.259 A on CG-DM, timestep-independent and scaling as
            `sqrt(T)` between the arms. The H-bond term does not notice on ff3.0 (24.631 bonds against
            24.603, `hbond_energy` -102.491 against -102.497 E_up); CG-DM's +2.0 bonds is trajectory
            divergence at T 0.942, which Check 2 rules out as an energy difference. TM is higher with the
            O integrated in 10 of the 12 pairs (+0.044 ff3.0, +0.056 CG-DM), which one seed an arm cannot
            separate from sampling.

      **Audited and fixed (Antigravity, 2027-01-01):**
      - `src/monte_carlo_sampler.cpp`: restored backward compatibility with legacy pre-built stride-3 `.up`
        files (`pivot_range = [nextN+1, n_atom)`), which previously threw on load; `PivotSampler` now accepts
        both unified `[C, n_atom)` and legacy `[nextN+1, n_atom)` ranges while rejecting axis overlap or
        partial inclusion (`tests/test_integrated_o.py::test_pivot_moves_legacy_and_integrated_o`).
      - `py/advanced_config.py`: replaced all 16 hardcoded stride-3 calculations with config-derived
        `atoms_per_res` (3 or 4, raising on hybrid) (`tests/test_integrated_o.py::test_advanced_config_stride4`).

### M3-M5 & Burn-Mode Schedule (2027-01-01, per `ANTIGRAVITY.md`)

**Quota window plan (11:00 to 23:45 CST, ~13 h to weekly reset; Antigravity implementing M3 directly while
Claude 5's M2c session is idle / free for parallel cluster runs):**
- **Claude 5 estimated hours:** 0 h remaining on M2c (exited cleanly at 11:00 CST); optional 1.5–2 h if
  delegated a cluster `panel44` comparison later, leaving local `src/` and `py/` free for Antigravity.
- **Window 1 (11:00–16:00 CST):**
  - [x] Audit M2c, fix `PivotSampler` legacy `.up` compatibility and `advanced_config.py` stride-4 support,
        verify `pytest` (47 passed) and `regress.py compare` (0 of 4,055), commit & push M2c.
  - [x] **M3a (CG-DM `BB-SC` table + CPU/CUDA 1-body node):**
        1. [x] `py/cg_bb_sc_dm.py` + `parameters/cg_dm/bb_sc.h5` (5 dry MARTINI BB types `P5, P4, Nda, N0, C5`
               x 84 SC states = 420 K=4 bounded tables out to 15.4 A, `0 / 420` over 1.5 kT cut, median
               `|W_max| = 0.229 kT`, max `0.739 kT`, `tests/test_cg_bb_sc.py` 5/5 passed).
        2. [x] CPU + CUDA `cg_bb_sc` 1-body energy node (`CGBBBead` emitting `(bb_com, h_j)` from
               `pos` + `protein_hbond`, and `CGBBSCInteraction` blending the residue's `(h=0, h=0.5, h=1)`
               triplet via quadratic Bernstein weights `(1-h)^2, 2h(1-h), h^2` with exact `dE/dh` pullback
               to `protein_hbond` and exact `param_deriv`), wired as a 1-body argument to `cg_pair_short`.
        3. [x] Verified `node_fd.py` bad 0, `regress.py compare` 0/4,055, `device_v1.py` 0 failed on Mac host +
               `beagle3` A40 (`66627452`, 1,464 quantities), and full 44-domain `panel44` zero-correction
               evaluation (`66627993`, `66627994`, `66631357`; `findings.md` 4.30): `T=0.942` TM `0.365 -> 0.635`
               (`+0.270`, `p=1e-13`), `T=0.80` TM `0.511 -> 0.663` (`+0.152`, `p=3e-11`, beta `0.716`, `100% > 0.5`),
               sub-3 A BB-SC clashes `8.3 -> 0.0/domain`, integrated-O matches placed-O (`0.663` vs `0.663`,
               `+0.005 Rg/Rg_nat` `p=6e-5`, zero GPU speed overhead).
- **Window 2 (16:00–21:00 CST):**
  - [x] **M3b (Stage A zero-init spline correction + GPU ConDiv trainer):**
        1. [x] Separate `/correction` loading and radial-only trainable mask (`py/cg_pair_config.py`,
               `py/cg_correction.py`, `tests/test_cg_correction.py` 2/2 passed with FD verification and
               homotypic F4b symmetry tie; `/table` stays bitwise immutable).
        2. [x] Zero-init `D1–D3` Stage A burial/coverage spline nodes on CPU + CUDA
               (`DeviceNonlinearCoupling` + D2b 400 untied weights, D1 `bb_burial_pairing_spline`,
               D2 `cg_residue_density` + `cg_density_pair`, D3 per-type `hbond_energy` offsets;
               `node_fd.py` bad 0, `regress.py compare` 0/4,055, `device_v1.py` 0 failed on Mac host
               and `beagle3` A40 job `66629908` over 1,584 quantities).
        3. [x] `L4` coil-collapsed misfold replay + `N2` class-balanced GPU ConDiv trainer
               (`upside4/train_stage_a.py`, `tests/test_train_stage_a.py` 2/2 passed, 54/54 total pytest,
               2-step GPU smoke test on `chig` + `ubq` passed in `66629908`), launching 12-domain pilot
               training on `beagle3`.
- **Window 3 (21:00–23:45 CST):**
  - [x] **M3c (Zero-retraining pH + ligand builder + `CG-AA` `DES-Amber / TIP4P-D` pilot harness):**
        1. [x] Constant-pH titratable state tables (`ASH/GLH/HIP/LYN/CYM`, `py/cg_ph_dm.py`) + dynamic BP
               6-state `CYS/CYM` titration and static 6-rotamer `ASP/ASH` swap verified (`tests/test_cg_ph.py`
               2/2 passed, `device_v1.py` 0 failed, zero engine changes).
        2. [x] Small-molecule ligand builder (`py/cg_ligand_dm.py`: 3-atom rigid frame + `affine_alignment`
               + `Distance3D/Spring` + 1-state `cg_pair_short`/`cg_pair_long`) verified on benzene and
               benzoate (`tests/test_cg_ligand.py` 2/2 passed, FD torque/force check, `device_v1.py` 0 failed,
               zero engine changes).
        3. [x] Force-field-agnostic `CG-AA` two-limit burial builder + `BU2` gate + OpenMM `DES-Amber / TIP4P-D`
               umbrella driver (`py/cg_aa_pilot.py`, `tests/test_cg_aa_pilot.py` 3/3 passed, `cg_density_pair`
               exposed vs buried verified in `ue.Upside`, `device_v1.py` 0 failed, zero engine changes).
  - [ ] **Cluster evaluation & M4 prep (running on `beagle3`):**
        1. [x] Scored & diagnosed all 3 `m3a_panel44` arms (`panel44_bbsc_t0942`, `panel44_bbsc_t080`,
               `panel44_bbsc_intgo_t080`) on `broadwl` (`findings.md` 4.30).
        2. Monitor `m3b_pilot12` (`66630041`, steps 0-4 clean, `gap` turned over at step 4, `salt_bridge` #1
           FF-alignment correction) and evaluate `pilot12/final_tables/` on held-out `panel44`.
        3. [x] Added M4 experimental targets (`I1` IDR SAXS `Rg`, `N3` Tsuboyama `dG_fold`/`ddG`, `H5`
               frozen-estimator mHDX-MS opening) in `py/cg_exp_targets.py`, wired opt-in hooks into
               `upside4/train_stage_a.py` (`tests/test_cg_exp_targets.py` 2/2 passed, `< 2e-3` central FD),
               and added holdout-guarded dataset exporter `upside4/prep_m4_targets.py` (`4/4 passed`,
               3 PED45 `B0` leaks caught and excluded).

Per `upside4.md` 4: zero-init spline correction (Stage A, `D1-D4`) with `L4` misfold replay and `N2` class
balance; experimental targets `H5`, `N3`, `I1` one at a time; then the Stage B decision. Three constraints
from `upside4.md`'s 2026-12-31 revision bind this work before it starts.
- **The builder stays force-field agnostic.** It takes any source of `U_dry`, `W_water` and transfer burial
  `B` and emits the one `.h5` spline layout, so CG-AA (`DES-Amber / TIP4P-D`, checked against
  `ff19SB / OPC`) and later a polarizable QM-MLIP parent plug in with no engine change and are scored by
  `||dE_theta||`. CG-DM goes to M1.6 and then CG-AA; nothing waits on PENNe.
- **Long-range physics stays explicit and every correction stays conservative.** The 17.5 A table,
  Debye-Huckel electrostatics and burial mixing stay analytical. A Stage B neural residual, if M4 justifies
  one at all, is strictly local (`O(L*k)`, `k <= 24`) and is a scalar energy differentiated to forces.
  **No direct derivative or Hessian head goes into the MD engine**; HIP-style tools are offline
  preprocessing only, and only if M4 ever needs flexible-ligand conformer entropies.
- **Flow matching stays outside the Hamiltonian.** A pretrained flow sampler may seed multi-basin starts or
  generate `L4` compact decoys for `upside --gpu` to reweight exactly. `E_total(x)` is never replaced by a
  velocity field and no flow or score loss is mixed into the Cartesian energy training.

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
- **A build longer than about two hours runs on midway2, not the Mac** (user, 2026-12-30). The job is
  `upside4/cluster/cg_pair_shard.sbatch`, **36 jobs of 24 single-threaded workers** over the 843 lines of
  `tasks.txt`, one line per (residue pair, state of A). The largest line is 6 fits, so the wall time is one
  line rather than the whole force field. It is packed into node-sized jobs rather than submitted as an
  843-task array because broadwl's QOS allows `MaxSubmitPU=500` and `MaxJobsPU=100`
  (`MaxTRESPU=cpu=2800,node=100`, measured 2026-12-30): `sbatch --array=0-842` is refused with
  `QOSMaxSubmitJobPerUserLimit`, and a one-core-per-task array would run only 100 cores at once whatever
  the submit limit allowed. Packed, it runs about 860 cores at once, gives each worker 2.3 GB, and writes
  843 files rather than 1,686. `sync.sh` ships `py/`,
  `sidechain.h5` and the dry MARTINI itp to `/beagle3/trsosnic/yinhan/upside4-md/build`; `fetch.sh` merges
  the shards there and brings back one file. Startup is 0.5 s a worker and the long-range fit, 84 s against
  a pair's 6 fits, is repeated in each of a pair's lines, so the split costs about 2% and needs no second
  stage or cross-task dependency.
  **CG-DM is not rebuilt on the cluster.** The 2026-12-30 local build stands: its finished shards were
  audited whole (shapes matched, every value finite, no table over 500 E_up, no negative core), and
  redoing it would spend 500 to 800 SU to replace a build that was already nearly done. The cluster job is
  for the next force field and for repairs, not for this one.
  **beagle3 was measured busy, not free** (19 free GPUs of 176 on 2026-12-30, with 9 of the account's own
  glpG calibration jobs pending), and no cluster venv has both CUDA torch and h5py, so the fit goes to
  `broadwl`. The builder gained `--device` and `--threads`, and a CYS-CYS build with `--device cpu
  --threads 1` is bitwise identical across all 9 datasets to the build before that change. The
  `--device cuda` path is written but untested and claims no speedup: the fit is float64 LBFGS on small
  dense tensors, where a GPU is launch-bound, so the question is open until a one-task benchmark answers it.
- **A fit's sample is keyed to what the fit is for, not to its position in the run's list** (2026-12-30).
  `np.random.default_rng([seed, index])` with `index` the position in `--pairs` made a pair's table depend
  on which shard built it: the same pair built alone and built inside the force field came out different,
  and the M1.5b repair shards already drew different samples from the build they replaced. The long table
  now draws from a stream keyed to the residue pair's place in `combinations_with_replacement`, and each
  short fit from one keyed to that plus both state numbers. A pair's long table is then the same table in
  every task that builds part of it, which is what lets the array split below the residue pair at all.
  Verified on CYS-CYS: the three `--state-a` tasks partition its six bead pairs with no overlap, every
  short table is bitwise identical to the whole-pair build, and the long table is identical in all three.
  This moves every table within fit noise, so a build under it needs its own gate; it is not a
  reproduction of the 2026-12-30 Mac build.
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
- **A homotypic F4b pair's products are paired, not tied inside** (2026-12-31, `findings.md` 4.18). Product
  `2m+1` is product `2m` with the beads exchanged: same radial and twist tables, polar and azimuth tables in
  the opposite slots. Exchange symmetry is then exact to 1e-12 with 321 free parameters instead of the tied
  form's 417, and each half may carry an asymmetric arrangement such as a T-shaped aromatic dimer. Tying
  inside a product cost every diagonal state pair of all four homotypic aromatics; pairing takes
  `PHE2-PHE2` from `W_max` 4.468 kT at contact to 1.586 at the 7 A seam and `HIS4-HIS4` from -2.786 to
  +0.895. It applies to any even product count, so F0b's single product keeps the tied form.
  **The engine must read the pairing**, not compare a product's two angular blocks (M1.6).
- **A false well is a known residual of the CG-DM base, not something to reseed away** (2026-12-31,
  `findings.md` 4.19). The one well in the 2026-12-30 build, `ARG1-ARG3` at -2.714 kT, is not a fit that
  failed to converge: `max_iter` 600 and 1000 give the same answer, and refitting moved the well to
  `ARG1-ARG4` at the same 5.075 A. The fit minimises one symmetrised relative entropy normalised over every
  radius at once, so a single 0.35 A shell can sit 2 kT low for almost nothing, while the gate measures one
  Boltzmann average per shell. Normalising the objective per shell is not the fix and is ruled out on
  proof: a shell-local relative entropy is invariant to a constant added to the model inside that shell, so
  it frees one radial offset per shell and a probe drove the 1.225 A shell to -146 kT. Reaching zero false
  wells by reseeding would be passing the gate by luck, which the project's rules forbid. The well is
  recorded with its mechanism and left to M1's data-fitted correction term.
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
