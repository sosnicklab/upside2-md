# HX-MS Analysis Workflow

These scripts analyse hydrogen exchange measured by mass spectrometry (HX-MS) and the same exchange computed from Upside simulations, with one procedure for both. Each peptide's uptake curve is fitted to a stretched exponential, giving its cooperativity (beta_rel) and effective stability (dG_eff). The simulation goes through the same fit at the experiment's time points, pD and temperature, so experiment and simulation produce the same tables and figures. `analysis.sh` runs the numbered scripts in order; its settings are at the top of the file, marked `# checkme`.

## Quick Start

1. Make a run directory two levels below the repository root, for example `example/glpG_run1/`. `analysis.sh` and steps 2 and 3 source `../../source.sh` (which sets `UPSIDE_HOME`) relative to it.
2. Put the inputs in it (see Inputs): `inputs/<pdb_id>.fasta` and the other Upside inputs, the trajectories in `outputs/<sim_id>/`, and the HX-MS table in `pdb/`.
3. Edit the settings at the top of `example/00.AnalysisScripts/analysis.sh` (see Settings). Set `skip_experiment_data=true` for a simulation without HX-MS data.
4. Run it from the run directory:

```bash
cd example/glpG_run1
source ../../source.sh
bash ../00.AnalysisScripts/analysis.sh
```

Alternatively set `work_dir` in `analysis.sh` to the run directory and run `bash analysis.sh` from `example/00.AnalysisScripts`. Set `runner=slurm` to submit the whole workflow as one Slurm job (see Slurm).

The workflow accepts ordinary Upside trajectories by default. Full dry-MARTINI hybrid trajectories are projected onto the ordinary protein HDX trajectory contract before the numbered analysis steps run; the HDX estimators themselves are not duplicated (see Full dry-MARTINI hybrid trajectories).

## Workflow Order

Steps are named by their script number; `analysis.sh` runs them in this order.

- Step 0, `0.run_HXMS.py`: normalizes the HX-MS uptake data and fits each peptide's stretched exponential (skipped if `skip_experiment_data=true`)
- Step 1, `1.config.py`: builds the Upside HDX configuration `inputs/<pdb_id>-HDX.up`
- Step 2, `2.traj_ana.sh`: per-replica Energy, Rmsd, Rg, Hbond and T arrays (and a VTF) from each trajectory
- Step 3, `3.get_protaction_states.sh`: per-replica protection states (PS) and `results/<pdb_id>.resid`
- Step 4, `4.calc_D_uptake.py` with `analysis_mode=uptake`: MBAR frame weights, the RMSD filter, per-residue open fractions and simulated uptake; then with `analysis_mode=stability`: residue stability summaries over temperature (`helpers/calc_hdx_ht.py`)
- Step 5, `5.analyze_D_uptake.py` with `analysis_mode=uptake`: runs the simulated open fractions through the step 0 procedure (state `Upside`) and compares beta_rel and dG_eff with the experiment (skipped if `skip_experiment_data=true`); then with `analysis_mode=dg_summary`: residue dG summary across the proteins in `pdb_ids`
- Step 6, `6.generate_hx_plots.py`: legacy HX overview plots (optional, runs only when its inputs exist)
- Step 7, `7.plot_cooperativity.py`: cooperativity figures and tables from the step 0 and step 5 fits (skipped if `skip_experiment_data=true`)

## Inputs

All paths are relative to the run directory.

| Path | Used by | Content |
|---|---|---|
| `inputs/<pdb_id>.fasta` | 0, 1, 4, 5 | sequence as simulated, one header line; HX-MS peptides are checked against it |
| `inputs/<pdb_id>.chain_breaks`, `inputs/<pdb_id>.initial.npy` | 1 | Upside configuration inputs; `initial.npy` only for a native start (`is_native`, default true) |
| `inputs/<pdb_id>-HDX.up` | 3 | written by step 1 |
| `inputs/<pdb_id>.chi` | 4 | PDB residue numbering, as `py/PDB_to_initial_structure.py` writes it |
| `outputs/<sim_id>/<pdb_id>.run.<i>.up`, i = 0 to n_rep - 1 | 2, 3 | Upside trajectories, one file per replica |
| `pdb/<pdb_id>_rawuptake_HXMS.csv` | 0 | HX-MS uptake table (below) |
| `pdb/<exp_data_file>` | 4 | the same kind of table, for step 4's temperature search; can be the same file |
| `pdb/<pdb_id>.pdb` | 7 | optional; structure for the beta_rel B-factor PDBs |

The HX-MS table has one row per peptide, state and time point, with the columns `Protein State`, `Start`, `End`, `Sequence`, `Deut Time (sec)`, `%D`, `maxD` and `Theor Uptake #D` (an HDExaminer uptake summary export). Steps 0, 5 and 7 read `Start` and `End` as positions in the FASTA; step 4 reads them as PDB residue numbers from `inputs/<pdb_id>.chi`. Both check each peptide's sequence and stop on a mismatch, so one table serves both when the structure is numbered 1 to N along the FASTA (as the GlpG construct is).

`results/` is created by the workflow and receives everything else; step 0 writes to `outputs/<sim_id>/`.

## Settings

In `analysis.sh` (each can also be set from the environment, as in the hybrid example below):

| Setting | Default | Used by | Meaning |
|---|---|---|---|
| `runner` | `local` | driver | `local`, or `slurm` to submit the workflow with `sbatch` |
| `work_dir` | `./` | driver | run directory |
| `python_env_cmd` | empty | driver | command that activates Python (e.g. `module load ...`); empty uses `$UPSIDE_HOME/.venv` if present, else `python` on PATH |
| `pdb_id` | `glpG-RKRK-79HIS` | all | file prefix of inputs, trajectories and results |
| `sim_id` | `memb_test` | all | trajectory subdirectory and array infix |
| `n_rep` | 48 | 2, 3, 4 | number of replicas (trajectory files) |
| `start_frame` | 100 | 4 | frames before it are dropped as equilibration |
| `trajectory_mode` | `upside` | driver, 2, 3 | `upside`, or `martini_hybrid` to project full hybrid trajectories first |
| `hybrid_source_dir`, `hybrid_source_pattern`, `hybrid_project_overwrite` | empty, `<pdb_id>.stage_7.{segment}.up`, `true` | 2 | hybrid H5 directory, file pattern with `{replica}` or `{segment}`, and whether to rewrite existing views |
| `water_accessibility_dir`, `water_accessibility_pattern` | empty | 3 | optional external water-accessibility arrays shaped like PS |
| `skip_experiment_data` | `false` | driver, 4 | `true` for simulation only: skips steps 0, 5 (uptake) and 7, and step 4's experimental part |
| `hxms_method` | `stretch_exp` | 4, 5 | name in the step 0 output files |
| `protein_state` | `pd9` | 4, 5 | HX-MS state whose time points, pD and temperature the simulation uses (substring match in step 4) |
| `exp_data_file` | GlpG table | 4 | HX-MS table in `pdb/` for step 4's temperature search |
| `T_fit_exclude_through` | 11 | 4 | peptides starting at or before this PDB residue are left out of step 4's temperature fit (GlpG's 11-residue tag); 0 fits all |
| `pD_corr` | 9.0 | 0, 4 | pD_read + 0.4, for the intrinsic exchange rates (k_chem) |
| `analysis_T` | empty | 4 | Upside temperature for the per-residue file; see Analysis Temperature |
| `rmsd_cutoff` | `auto` | 4 | `auto`, a CA RMSD in Angstrom, or `none`; see RMSD Filter |
| `exp_temperature_K` | 296 | 0 | temperature of the HX-MS experiment |
| `hxms_alld_state` | `pd9` | 0 | state whose point after `hxms_tcut` is the all-D control |
| `hxms_tcut` | 1.5e6 | 0 | s; points before it are fitted |
| `hxms_tmin` | 0 | 0 | s; points at or before it are dropped and, if > 0, subtracted as forward exchange |
| `residue_offset` | 66 | 7 | added to FASTA numbering for plot labels and `coop_table_peptides` |
| `coop_ss_ranges` | GlpG helices | 7 | shaded ranges in FASTA numbering, `a-b,c-d` |
| `coop_extra_runs` | empty | 7 | other runs' `outputs/<sim_id>/<pdb_id>_cooperativity.csv` to overlay on effective time |
| `coop_table_peptides` | GlpG list | 7 | peptides for the Table-1 style summary, `start-end` after `residue_offset` |
| `hx_plot_enabled` | `auto` | 6 | `auto` (run when its inputs exist), `true` or `false` |
| `hx_plot_*` | | 6 | prefix, state and input files of the legacy plots |
| `slurm_*` | | driver | job name, time, CPUs, memory, partition, account for `runner=slurm` |

Read from the environment only (set them before calling a script, or add them to `workflow_env` in `analysis.sh`):

| Variable | Default | Used by | Meaning |
|---|---|---|---|
| `mol_type` | `poly` | 4 | intrinsic-rate parameters: `poly` (polypeptide) or `oligo` |
| `ff`, `is_native` | `ff_2.1`, true | 1 | force field directory and native start |
| `workflow_action` | `config` | 1 | `select_h5_frames` runs `helpers/select_h5_frames.py` instead (frame extraction with its own `rmsd_limit`, unrelated to the RMSD filter) |
| `HXMS_SUBWORKFLOW` | `all` | 0 | `normalized` (uptake arrays only), `stretched` (fits only) or `all` |
| `T_targets`, `plot_T_targets`, `target_T`, `m_sens`, `reference_temperature` | 0.80,0.85,0.90; 0.70 to 0.90; 0.8; 0.04; 0.85 | 4 (stability) | temperatures and denaturant sensitivity of the stability summaries |
| `legacy_T_range` | 1.14 | 4 | comma-separated Upside temperatures for step 4 when `analysis_T` is empty; see Analysis Temperature |
| `pdb_ids` | `pdb_id` | 5 | comma- or space-separated proteins for the dG summary and uptake plots |

## Running Steps Alone

Every script reads its settings from the environment and its files relative to the current directory, so run them from the run directory with the script path. For example, step 4 on arrays that already exist in `results/`, for a 48-replica REMD run analysed at T 0.85 without HX-MS data:

```bash
cd example/glpG_run1
source ../../source.sh
source ../../.venv/bin/activate
S=../00.AnalysisScripts

pdb_id=glpG-RKRK-79HIS sim_id=memb_test n_rep=48 start_frame=100 pD_corr=9.0 \
    analysis_T=0.85 rmsd_cutoff=auto skip_experiment_data=true analysis_mode=uptake \
    python $S/4.calc_D_uptake.py
```

The full sequence, with GlpG WT settings:

```bash
export pdb_id=glpG-RKRK-79HIS sim_id=memb_test n_rep=48 start_frame=100 pD_corr=9.0 exp_temperature_K=296

HXMS_ALLD_STATE=pd9 HXMS_TCUT=1.5e6 HXMS_TMIN=0 python $S/0.run_HXMS.py
workflow_action=config python $S/1.config.py
bash $S/2.traj_ana.sh
bash $S/3.get_protaction_states.sh
analysis_mode=uptake protein_state=pd9 rmsd_cutoff=auto \
    exp_data_file=glpG-RKRK-79HIS_rawuptake_HXMS.csv python $S/4.calc_D_uptake.py
analysis_mode=stability python $S/4.calc_D_uptake.py
analysis_mode=uptake protein_state=pd9 HXMS_method=stretch_exp python $S/5.analyze_D_uptake.py
analysis_mode=dg_summary python $S/5.analyze_D_uptake.py
hx_plot_prefix=glpg hx_plot_state=pd9 python $S/6.generate_hx_plots.py
residue_offset=66 coop_ss_ranges=29-47,82-102 coop_table_peptides=155-170,184-205 \
    python $S/7.plot_cooperativity.py
```

Steps 5 and 7 need the step 0 outputs in `outputs/<sim_id>/` (copy them from the experiment's run directory when the simulation runs elsewhere), and step 5 needs step 4's `results/<pdb_id>_percentD_feats.csv`. To redo only the simulation side after changing a step 4 setting, rerun steps 4, 5 and 7.

## Analysis Temperature

Step 4 reweights all frames (from `start_frame` on) with MBAR and writes the per-residue file `results/<pdb_id>_percentD_feats.csv`, which steps 5 and 7 use, at one Upside temperature:

- `analysis_T`, if set. Use this for replica exchange or pooled temperatures. Upside T maps to Kelvin as T_K = T x 298 / 0.85 (T 0.85 is 298 K, 1.00 is 351 K).
- otherwise `legacy_T_range`, if set in the environment;
- otherwise, when all replicas share one temperature (a constant-temperature run), that temperature;
- otherwise 1.14.

Step 4 stops if the analysis temperature lies outside the sampled replica temperatures.

Step 4 prints the effective sample size N_eff of the weights. A constant-temperature run reweighted to another temperature has N_eff near 1, so analyse such runs at their own temperature. Simulated k_chem uses the analysis temperature for the per-residue file; step 5 then takes only the open fraction f = k_obs / k_chem from it and recomputes k_chem at the experiment's pD and temperature.

## RMSD Filter

Upside can unfold some proteins that then never refold. The open fractions of the stable residues then come from those unfolded frames, which open most residues, and the simulated dG_eff of the stable peptides drops to a few kcal/mol. Step 4 therefore leaves out frames above a CA RMSD cutoff: they get zero weight at the analysis temperature, the remaining weights are renormalized, and N_eff, the open fractions and the floor (below) come from the kept frames. The MBAR free energies still use every frame. The RMSD is `results/*_Rmsd.npy`, to each trajectory's first frame (`helpers/get_info_from_upside_traj.py`).

Use:

- `rmsd_cutoff=auto` (default): step 4 finds the cutoff for each protein and temperature from the RMSD distribution, as below. Without a separate unfolded population it sets no cutoff and keeps every frame.
- `rmsd_cutoff=<number>`: a fixed cutoff in Angstrom. Step 4 stops with a message if it leaves no frame.
- `rmsd_cutoff=none`: no filter.

Check after every run:

- The printout, e.g. `RMSD cutoff (auto) at T=0.850: 14.3 A, weight kept 0.9626; auto profile: native basin at 6.9 A, unfolded basin at 34.6 A, barrier 1.8 kT at 22.2 A`, or `none, weight kept 1.0000` when nothing was cut. A small kept weight means much of the ensemble unfolded at the analysis temperature; treat the simulated stabilities with care.
- `results/<pdb_id>_rmsd_profile.png`: the free energy F of the RMSD (unfiltered frames) with the cutoff in red. A native run shows one well. If it shows a second well at large RMSD that `auto` did not cut (a barrier below 1 kT), or a cut you disagree with, set a number on the native side of the dip and rerun steps 4, 5 and 7.
- `rmsd_cutoff` and `kept_weight` columns of `results/<pdb_id>_percentD_feats.csv`.

How `auto` works (`rmsd_cutoff_auto` in `helpers/hxfunctions_clean.py`): F = -ln p(ln RMSD) of the weighted frames, a weighted histogram smoothed with Scott's bandwidth at the Kish N_eff. The native basin is the lowest-RMSD minimum of F within ln 20 of the deepest one. An unfolded basin is a higher-RMSD minimum behind a barrier at least 1 kT (`RMSD_MIN_BARRIER`) above the higher of the two minima. The cutoff lies on the native side of that barrier, where F first rises to the unfolded basin's lowest F (and at least 1 kT above the native minimum), because an unfolded frame that passes the cutoff changes the stable residues far more than a native-tail frame left out.

What `auto` does not catch: an ensemble already unfolded in every replica has one basin and is not filtered (its native basin then sits at a large RMSD in the printout), and an unfolded population that merges into the native basin's high-RMSD tail without a barrier is kept. On GlpG (79HIS and 79ALA, constant T 0.80 to 1.20, and the pooled temperatures reweighted to 0.85 and 0.90) it sets no cutoff. In 96 synthetic cases, 1 to 16 of the 48 replicas at T 0.85 switched at a random frame to T 1.15 frames for good, it found the unfolded basin in 94 (the two misses had 0.1% and 2.4% of the frames unfolded), kept no unfolded frame and left out a median 0.3% (79ALA) to 1.1% (79HIS) of the native frames, at most 7%. In the 48 of these cases built with protection states, at most 5 residues had open fractions more than 2x from those of the native frames alone (111 to 143 without the filter). The RMSD selection in `helpers/get_info_from_upside_traj.py` (CA atoms, residues 1 to 11 excluded) is set for GlpG; flexible termini of other proteins widen the native basin.

## Full dry-MARTINI hybrid trajectories

Set `trajectory_mode=martini_hybrid`, the directory containing the full hybrid
H5 files, and a filename pattern. `{replica}` numbers the files of a REMD
ladder (`<pdb>.run.{replica}.up`); `{segment}` numbers the consecutive
continuations of one run (`<pdb>.stage_7.{segment}.up`, the default), which are
joined in order into one trajectory, so a pattern without `{replica}` needs
`n_rep=1`. Step 2 calls `py/martini_hdx_project.py` to create ordinary
protein-only trajectory views in `outputs/<sim_id>/`. The views contain mapped
N/CA/C coordinates but retain the full protein-plus-bilayer potential and the
original Upside temperature for MBAR; the projection refuses a hybrid whose
sequence, H-bond donors and acceptors, or residue numbering differ from the HDX
topology. Steps 2 to 7 then run through the same code used by `example/04.HDX` and
the ordinary workflow.

```bash
work_dir=/path/to/hdx_work \
pdb_id=1rkl sim_id=martini_hybrid n_rep=1 start_frame=100 \
trajectory_mode=martini_hybrid \
hybrid_source_dir=/path/to/martini_1rkl_hybrid_full/checkpoints \
hybrid_source_pattern='1rkl.stage_7.{segment}.up' \
legacy_T_range=0.8647 T_targets=0.8647 plot_T_targets=0.8647 target_T=0.8647 \
skip_experiment_data=true \
bash analysis.sh
```

Every analysis temperature must lie on the sampled ladder; step 4 refuses one
that does not. For a single-temperature trajectory that is the sampled
temperature itself. `example/16.MARTINI/run_hdx_analysis.sh` reads it from
replica 0 and supplies these settings automatically.

The work directory must contain the normal `inputs/<pdb>.fasta`,
`inputs/<pdb>.initial.npy`, `inputs/<pdb>.chi`, `inputs/<pdb>.chain_breaks` (for
more than one chain) and `pdb/` directory, as `py/PDB_to_initial_structure.py`
writes them. `1.config.py` builds the same heavy-atom-coverage
`inputs/<pdb>-HDX.up` used for ordinary Upside HDX analysis. Per-residue results
carry the PDB numbering from `inputs/<pdb>.chi`.

Step 3 always saves the unmodified protein result as
`<prefix>_PS_protein.npy`. For a hybrid analysis it then measures the membrane
term with `py/martini_hdx_membrane_accessibility.py`: an amide is
water-inaccessible in a frame where a lipid tail bead lies within the first
minimum of the tail-tail g(r), or, inside the hydrocarbon core between the
leaflets' ester planes, within the first minimum of the core amide N-tail g(r);
both are measured once over all replicas and written to
`results/<pdb>_<sim>_all_ACC_radius.txt`. `<prefix>_PS.npy` combines the two as

```text
protection = 1 - (1 - protein_protection) * water_accessibility
```

An external per-frame accessibility array may be supplied instead with
`water_accessibility_dir` and a `water_accessibility_pattern` containing
`{replica}`; it must match PS shape and contain values in `[0,1]`. An ordinary
Upside analysis without one keeps `<prefix>_PS.npy` identical to the protein
result.

### Arrays from steps 2 and 3

Step 2 writes the same per-replica arrays for an Upside run and for a projected hybrid trajectory; step 4 reads only these:

| File | Shape | Content |
|---|---|---|
| `<pdb>_<sim>_<rep>_Energy.npy` | `(n_frames,)` or `(n_frames, 1)` | per-frame potential energy |
| `<pdb>_<sim>_<rep>_Rmsd.npy` | `(n_frames,)` | per-frame CA RMSD |
| `<pdb>_<sim>_<rep>_Rg.npy` | `(n_frames,)` | per-frame radius of gyration |
| `<pdb>_<sim>_<rep>_Hbond.npy` | `(n_frames,)` | per-frame total hbond count |
| `<pdb>_<sim>_<rep>_T.npy` | scalar | simulation `kT` in Upside units, for example `0.8647` |
| `<pdb>_<sim>_<rep>_PS.npy` | `(n_frames, n_nh)` | per-frame protection probability in `[0,1]` |
| `<pdb>.resid` | text, one int per line | NH donor residue indices (non-prolines) |
| `<pdb>.fasta` | FASTA | protein sequence (in `inputs/`) |

Rmsd and Rg should be in Angstroms. `T.npy` is not Kelvin: step 4 uses it
directly in `beta=1/T`, then performs a separate Kelvin conversion for intrinsic
exchange chemistry. PS columns must match the order of residues in `.resid`.
Hbond.npy can be zeros because step 4 does not use it. Energy.npy can be constant
only when no per-frame energies are available; for a hybrid trajectory it must
be the full coupled-system potential, not the protein-only analysis energy.

### Timescale interpretation

The uptake model is EX2-like and uses equilibrium protection probabilities:
`k_obs = k_chem * (1 - <PS>)`. Simulated elapsed time is not used as the HX
labeling time. A mismatch between lipid lateral diffusion and the empirical
protein clock therefore does not directly rescale the calculated uptake curve.
It does affect decorrelation and convergence. Quantitative results require
replica overlap or independent-seed agreement, block convergence of every
residue's protection probability, timestep convergence, and experimental
peptide-level validation.

## Slurm

Set `runner=slurm` in `analysis.sh` and adjust the `slurm_*` settings. The driver submits itself with `sbatch` and runs the workflow inside the job.

The job runs on a compute node with the environment of the shell that submitted it, and activates `$UPSIDE_HOME/.venv` there. Two things follow:

- Load the modules `obj/libupside.so` needs at run time (the C++ runtime it was compiled with, and HDF5) before running `analysis.sh`.
- Build `.venv` from a Python that the compute nodes have and that can load `libupside.so`. A venv made from a login node's system Python reports missing modules on a compute node. Some cluster Pythons put an older `libstdc++` on their own library path, and then loading the library fails with `GLIBCXX_... not found`.
- Keep the library path free of a zlib older than the one Python was built with. An HDF5 module that loads its own old zlib makes `import tables` fail with `zlib.error: ... inconsistent stream state` when nothing else is imported first, which is how `py/extract_vtf.py` starts. Adding only the HDF5 library directory to `LD_LIBRARY_PATH`, instead of loading the module, avoids it.

To check a setup, run this on a compute node in the environment you will submit from (`tables` first, alone):

```bash
source $UPSIDE_HOME/.venv/bin/activate
python -c "import tables, ctypes, scienceplots; ctypes.CDLL('$UPSIDE_HOME/obj/libupside.so'); print('ok')"
```

## Outputs

- per-replica arrays in `results/`: Energy, Rmsd, Rg, Hbond, T, PS
- whole-protein and peptide uptake in `results/`: `*_percentD*.csv`
- per-residue file `results/<pdb_id>_percentD_feats.csv`, one row per residue: `res`, `res_idx`, intrinsic rate terms `Fa_a`, `Fb_b`, `Fb_w` and `k_chem`, `mean_pf` (1 - open fraction), `k_obs` (k_chem x open fraction), `at_floor`, `dGhx_T`, `rmsd_cutoff` (NaN when none), `kept_weight`
- RMSD profile `results/<pdb_id>_rmsd_profile.png`
- uptake plots: `D_uptake*.pdf`, `D_uptake*.png`
- dG and stability plots (step 4 stability mode)
- experiment-simulation comparison plots (if exp data available)
- cooperativity fits in `outputs/<sim_id>/`: `<pdb>_cooperativity.csv`, `<pdb>_cooperativity_points.csv`
- Upside cooperativity fits in `results/`: `<pdb>_upside_cooperativity.csv`, `<pdb>_upside_cooperativity_points.csv`
- cooperativity figures and tables in `results/`: `<pdb>_cooperativity_compare.*`, `<pdb>_coop_*`, `<pdb>_beta_rel_<state>.pdb`

## Cooperativity Analysis

Each peptide's normalized uptake is fitted to a stretched exponential, D(t) = 100 [1 - exp(-(k_str t)^beta)], in log10 time, with beta between 0 and 1. The procedure follows the lab's HX-MS analysis notebooks (M. Baxa) and lives in `fit_peptide` in `helpers/hxfunctions_clean.py`, so experiment and simulation go through the same code.

- `beta_exp`: beta of the measured curve.
- `beta_chem`: beta of the same fit to the unstructured-peptide curve, the mean of 1 - exp(-k_chem t) over the exchanging residues (Start+2 to End, prolines excluded). k_chem uses the Bai/Englander rates at `pD_corr` (pD_read + 0.4) and `exp_temperature_K`; the grid runs in 0.2-decade steps from one decade below min(1/k_max, first fitted time) to one decade above max(1/k_min, last fitted time).
- `beta_rel = beta_exp / beta_chem`. A value of 1 means every exchanging residue in the peptide has the same protection factor; lower values mean a spread of protection factors.
- `dG_eff = RT ln PF_ave`, with the average protection factor from the two fits (`pfave` in `helpers/hxfunctions_clean.py`).

Normalization (step 0): each state is fitted separately from its own rows, with no averaging over states or replicates (for GlpG H145A the paper uses `H145A pd6 Rep 1`). The max-D reference D_max of a peptide is the larger of (a) its last %D before `HXMS_TCUT` (default 1.5e6 s), taking the largest such value over all states in the file, and (b) its all-D control, the %D of state `HXMS_ALLD_STATE` after `HXMS_TCUT`. The fitted points are those with `HXMS_TMIN` < t < `HXMS_TCUT`, normalized as (D - D_fwd) / (D_max - D_fwd). D_fwd is the forward-exchange level, the %D of `HXMS_ALLD_STATE` at 0 < t <= `HXMS_TMIN`; it is zero when `HXMS_TMIN` = 0 (default, as for GlpG). Peptide sequences are checked against `inputs/<pdb>.fasta`.

Filters: a peptide is fitted if it has more than 4 measured points (including t = 0 and the all-D point). A fitted peptide is kept if D_max >= 40%, its normalized uptake rises by at least 40% from the first to the last fitted point (`delta_D_norm`), its last normalized point is at most 110% (`D_final_norm`), and dG_eff >= 0.3 kcal/mol. The thresholds are constants in `helpers/hxfunctions_clean.py`. Figures, tables and the step 5 comparison use kept peptides.

Step 0 writes `<pdb>_cooperativity.csv` (one row per state and peptide: `fitted`, `kept`, `D_max`, `delta_D_norm`, `D_final_norm`, `log10_kstr`, `beta_exp`, `beta_chem`, `beta_rel`, `dG_eff` and their errors) and `<pdb>_cooperativity_points.csv` (every measured point, raw and normalized, with `fit` marking the fitted window) to `outputs/<sim_id>/`. The CSV also records `pD_corr`, `temperature_K`, `t_min_s` and `t_cut_s`.

Step 5 (`uptake` mode) runs the simulation through the same procedure, as state `Upside`. From step 4 it takes only each residue's open fraction, f = k_obs / k_chem in `results/<pdb>_percentD_feats.csv`. For every peptide of `protein_state` it computes %D at that peptide's measured times, 100 * mean(1 - exp(-f k_chem t)) over the exchanging residues, with k_chem at the experiment's pD and temperature. The all-D reference of a simulated peptide is 100% and there is no forward exchange; the fit window, fit and filters are the experiment's. Peptides with residues missing from the simulation are skipped. It writes `results/<pdb>_upside_cooperativity.csv` and `_points.csv` (step 0 columns plus `n_at_floor`), and `results/<pdb>_cooperativity_compare.csv` and `.pdf` (beta_rel and dG_eff of the peptides kept in both).

Step 4 sums each residue's open fraction over the frame weights w at the analysed temperature and sets open fractions below 1/N_eff to 1/N_eff, where N_eff = 1 / sum(w^2) is the Kish effective sample size: the open fraction of one opening in a frame of average weight, the smallest the sampled frames resolve. This covers residues never seen open and, with unequal weights (replica exchange, pooled temperatures), residues opened only in frames of near-zero weight, which would otherwise rank as more stable than residues never seen open. With equal weights (a constant-temperature run) a single opening gives 1/N_eff and also counts as at the floor (the test allows a relative 1e-3, since the float32 reduced potentials in MBAR leave equal-temperature weights unequal by about 3e-5). Step 4 prints N_eff and the number of residues at this floor; peptides containing them have `n_at_floor` > 0 and are drawn as hollow red points. Upside peptides with every exchanging residue at the floor are not kept, since their beta_rel = 1 and dG_eff = RT ln N_eff follow from the floor. A small N_eff means the frame weights are dominated by a few frames, as when a constant-temperature run is reweighted to another temperature (see Analysis Temperature).

Step 7 writes to `results/`. When `results/<pdb>_upside_cooperativity.csv` exists, it adds state `Upside` to this run, so every figure and table below has an Upside version on the same time axis.

- `<pdb>_coop_profile.pdf`: beta_rel and dG_eff of every kept peptide along the sequence, one page per state, with `coop_ss_ranges` shaded.
- `<pdb>_coop_residue.csv` and `<pdb>_beta_rel_<state>.pdb`: per-residue beta_rel, the mean weighted by 1/N_HX over the kept peptides with dG_eff >= 2 kcal/mol that cover the residue (status `mapped`). Other residues are `low_dG` (covered only by kept peptides below 2 kcal/mol), `filtered` (covered only by fitted peptides that fail the filters) or `none`. The PDB B-factor holds beta_rel for mapped residues, -1 for filtered, -2 otherwise. In PyMOL: `color white; color gray, b > -1.5 and b < -0.5; spectrum b, blue_white_red, b > -0.5, 0, 1.2`.
- `<pdb>_coop_uptake.pdf`: one page per peptide fitted in any state, showing every state of this run and of the runs listed in `coop_extra_runs` (paths to their `_cooperativity.csv`). Kept peptides show normalized %D with the fit and the unstructured-peptide curve (dashed); others appear as raw %D. With extra runs the x axis is effective time: each extra run's times are multiplied by the peptide's geometric-mean k_chem ratio, k_chem(extra run) / k_chem(this run), over its exchanging residues (GlpG WT pD 9.0 vs H145A pD 6.0 at 296 K: 997.6). Steps 5 and 7 take pD and temperature from the step 0 CSV.
- `<pdb>_coop_report.csv`: every kept peptide per state with beta_rel, beta_exp, beta_chem, dG_eff and their errors, D_max, delta_D_norm and D_final_norm.
- `<pdb>_coop_table.csv`: the report rows for `coop_table_peptides` and their 1/N_HX weighted mean and SD of beta_rel.

`coop_ss_ranges` is in construct numbering; plot labels and `coop_table_peptides` use construct numbering + `residue_offset`.

## REMD Analysis

`helpers/analyze_remd.py`, a standalone helper outside the HX-MS steps, analyses temperature-REMD runs. Upside REMD writes one `.up` per slot at a fixed
temperature (`output/temperature`, in Upside units so kT equals that value in E_up). The tool reads all
replicas, tabulates per-temperature observables, and reconstructs `F(CV)` at a target temperature by
MBAR-reweighting the pooled samples (falls back to a per-temperature histogram if `pymbar` is absent).

```bash
python helpers/analyze_remd.py 'outputs/sim/prot.run.*.up' results/prot --cv rg --target-kT 0.8647
python helpers/analyze_remd.py 'outputs/sim/prot.run.*.up' results/prot --cv dist --cv-atoms 12 87
```

Outputs `*_remd_obs.csv` (T, ⟨E⟩, ⟨CV⟩), `*_remd_fes.npy` (cv, F), `*_remd.png`.
