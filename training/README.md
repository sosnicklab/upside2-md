# ConDiv training of the Upside core force field

The FF2 dual-target contrastive-divergence trainer (`ConDiv.py`; the method is ff2.1's, Peng et al., JCTC 2022, SI
"Parameterization by Contrastive Divergence"), on the Upside 3 engine. The module docstring lists every departure from
the SI with its reason. The code began as the trainer of the ff3x_u3p run (pre33; ConDiv.py md5 `6d146241`, rama_basin.py
`c3515c54` on midway2). The build and seed reproduce that run's seeded checkpoint, and `set_priors.py` its prior widths
bitwise (checked 2026-11-29; plan.md Phase 46). The one exception is the depths' native-site counts, equal to 8e-15
relative: that run summed them in an unseeded order. The GPU engine (2026-11-30, plan.md Phase 48) left the CPU's
visits unchanged: a visit before and after that edit, same engine and seed, gives bitwise equal outputs.

The repo holds code and protein lists only. Structures, prepared inputs, run directories and trained files stay out;
`.gitignore` keeps everything in `training/` out except the files below.

## Files

| file | what it is |
|---|---|
| `ConDiv.py` | the trainer: `initialize`, `relax` (the relaxation visit), `restart` (training steps), and the worker every step runs, per protein on the CPU or per group of proteins on a GPU |
| `rama_basin.py` | the Ramachandran basin depths: their parameters, exact derivative, priors and the once-per-epoch update |
| `build_run.sh` | builds a run directory from a start force field, prepared inputs and a training set, runs `initialize` on the set's `pdb_list` and `minibatches`, then `seed.py` |
| `seed.py` | sets the depths to mode 'graded' with ff3.0's widths and centres every prior on the start |
| `set_priors.py` | sets the prior widths from the relaxation visit |
| `relax.sbatch` | the relaxation visit, one Slurm job |
| `train_chain.sbatch` | self-chaining training links, each queueing its successor |
| `env.sh` | this tree's `.venv`, `py/` and `obj/`; a cluster adds its module loads to the run directory's copy |
| `sets/upside456/` | the original training set |
| `sets/expanded/` | the enlarged training set with AlphaFold structures (plan.md Phase 45) |
| `membrane/` | the implicit membrane model's trainer, which imports this trainer's native-state visit (its README) |

## The two training sets

Two force fields are to be published, one from each set, trained by the same code.

- **`upside456`**: the 456 proteins of FF2's training (`pdb_list`; Peng et al. 2022 SI reuses FF1's set). Jumper et
  al. 2018 (S1 Text) chose FF1's as follows:
  - from PISCES, X-ray below 2.2 A, under 30% sequence identity, one chain per structure;
  - log Rg against log N outliers removed;
  - no backbone gaps or non-standard residues;
  - homologs of the folding benchmark removed;
  - the published length rule is 50-100 residues, but the list runs 50-150 (findings 1.50).

  `minibatches` is the deal ff3x_u3p trained with: 8 minibatches of 57, one per line, in order.
- **`expanded`**: PDB chains selected by the same rules on today's PDB, plus AlphaFold structures filtered by pLDDT,
  PAE and TMbed's membrane prediction, split by CATH topology into training, validation and test (`protein_list.tsv`:
  4,146 training proteins, 2,852 of them AlphaFold, and 188 val and 187 test chains, all experimental; its README has
  the rules, counts and rebuild). Its force field is to be ff3.1. Its `pdb_list` (`write_pdb_list.py`) has the 3,287
  training proteins whose inputs were built and that pass the coordinate checks (`coordinate_checks.py`: Rg, exposed
  hydrophobic surface, fold leakage; 841 left out): 1,183 of up to 150 residues train whole, 2,104 of 151-500 as crops
  (below). `minibatches` deals them into 25 of 131 or 132.

**Crops** (`upside3.md` 8.3.5 L5; `ConDiv.py` CROPS). A `pdb_list` line may give a crop after the code, `start-end`
(1-based, inclusive, in the prepared input's residues; `-` or nothing for a whole protein). That window of 100 residues
moves; every other residue's N, CA and C are frozen at the native (`/input/fix_rigid/atom_indices`, `up.md` 1.4). A
crop's visit is 13 systems, no SARW and no DSE, MD only with re-centering off; its RMSD, Rg, depth rows and native sites
are the window's. A whole protein's configs, native sites, depth rows and GPU groups are bitwise those of the trainer
before crops (checked 2026-12-21, plan.md Phase 57).

## What a run needs

`upside_input/` holds, per protein, `<code>.fasta`, `<code>.initial.pkl` (native N, CA, C coordinates) and `<code>.chi`,
plus `rama.dat`, the depths' base library. It is not in the repo:
- for `upside456` these are FF2's own training inputs (about 265 MB);
- for `expanded` they are built from the listed structures by `sets/expanded/build_inputs.py`, through
  `py/PDB_to_initial_structure.py`'s residue reader.

A `*` in a FASTA marks the peptide bond before that residue cis, as in the native (`*P` is a cis-proline); the
omega spring holds it cis. upside456's FASTA files mark only cis-prolines, as FF2 prepared them.

The start force field is a directory of the five trained files (`environment.h5`, `bb_env.dat`, `sidechain.h5`,
`hbond.h5`, `sheet`) and its Ramachandran library. ff3.0 started from ff2.1's files and `parameters/common/rama.dat`;
`seed.py` sets ff3.0's depth widths (0.50 at 100 native sites, at most 0.01 under 5), which `set_priors.py` keeps.

## Running

```bash
bash training/build_run.sh RUN_DIR START_FF_DIR START_MAP UPSIDE_INPUT_DIR training/sets/upside456 cpu
# then in RUN_DIR: slurm.args (--account=... --partition=... [--exclude=...]); the cluster's module loads in env.sh
sbatch $(cat RUN_DIR/slurm.args) RUN_DIR/relax.sbatch RUN_DIR           # the relaxation visit
python3 -I training/set_priors.py RUN_DIR                               # login node, after the visit
sbatch $(cat RUN_DIR/slurm.args) RUN_DIR/train_chain.sbatch RUN_DIR 80  # 10 epochs of 8 steps
```

`RUN_DIR` must lie inside an Upside tree, since `env.sh` finds `py/` and `.venv` above itself. The inputs must be on
`RUN_DIR`'s filesystem, since the build hard-links them.

**On GPUs** (plan.md Phase 48), build with `gpu`, from a tree whose engine is a CUDA build (`-DUPSIDE_CUDA=ON`), and
give the tasks in `slurm.args`, one a GPU, e.g. `--partition=gpu --qos=gpu --ntasks=16 --gpus-per-task=1
--cpus-per-task=8 --mem-per-cpu=4000M --constraint=v100`. The minibatch is the deal's: the driver packs each step's proteins
into one group a GPU (`gpu_groups`, by cost under a device-memory model; the groups are in `<step>/gpu_groups.txt`).
A group's worker runs every protein's 13 restrained and free replicas in one `upside --gpu` process, ladders side by
side, and their SARW replicas in one CPU process beside it; the analysis is the CPU's. The engine is only the visits'
sampler: the configs, parameter files and parameter derivatives are the CPU run's, so a checkpoint from either engine
is one force field for both.

**Where a job may hold only a few GPUs**, a step spans several components of one heterogeneous job, each of which
Slurm counts as a job for its limits. beagle3 caps a job at 4 GPUs and lets a user hold 32 GPUs, 8 nodes and 256 CPUs,
so `slurm.args` there repeats one node's flags up to eight times, joined by ` : `:

```
--account=<account> --partition=beagle3 --qos=beagle3 --constraint=a100 --nodes=1 --ntasks=4 --gpus-per-task=1
--cpus-per-task=8 --mem-per-cpu=4000M --time=48:00:00 : <the same flags> : ...
```

(one line in the file). The driver gives a group to every component's tasks (`gpu_slots`), so a 57-protein step takes
about 36 min on 32 A100s, near a CPU step, against 97 min on one job's 4 (findings.md 1.51). The components must share
one GPU type, because the groups are packed for the batch node's GPUs, and they start together, so a link waits for that
many free nodes.

**Each epoch's force field** is in its last step, `run_output/epoch_EE_minibatch_07/averaged/` for upside456's 8
minibatches. It holds the five files and `rama.dat`,
the mean of the parameters after each of the epoch's steps, with the epoch's depth round applied.

## Traps

- **On the CPU `--ntasks` must equal the minibatch size (upside456's 57) and `--cpus-per-task` the 14 systems.**
  `train_chain.sbatch` counts the run's `minibatches` lines as the steps of an epoch. A link runs until 1.5 times its
  longest step no longer fits before the job's end, so steps of any length fit the wall.
- **A GPU group holds whole proteins or crops, not both**, and its device memory grows as its systems times its
  longest chain squared, a crop's whole chain included. On A100-40GB a random minibatch of 57 of the expanded set
  needs 9 GPUs at the median and 12 at most, one of 129 needs 20 and 23 (plan.md Phase 57); `gpu_groups` stops the
  step when the minibatch fits no split.
- **What a step leaves is pruned** once it has written its checkpoint (`ConDiv.py` `prune`): the previous step's
  `checkpoint.pkl` unless it ended an epoch, and the previous visit's `free_final.npy` and engine logs.
- **`RUN_DIR/engine` is `cpu` or `gpu`**, read by both job scripts (`CONDIV_ENGINE`). A GPU worker that finds no
  `nvidia-smi` needs `CONDIV_GPU_MEMORY_GB` to pack groups (the host backend on a Mac).
- **`after_training.sbatch` is submitted with the run's `slurm.args`**, so a GPU run's would take GPUs. Give a GPU run
  none, and submit its CPU tests by hand on a CPU partition.
- **A run is continued only by its own code.** Every command runs `run_output/ConDiv.py`, the copy `initialize` wrote.
  The side-chain latent's layout is imported from the tree's `py/rotamer_parameter_estimation.py`. It has 31,334
  coordinates since 2026-10-22, so a checkpoint written before then (31,420) does not load in a newer tree.
- **The deal must match `pdb_list`.** `initialize` refuses a `minibatches` file whose line sizes differ by more than
  one or that does not hold exactly `pdb_list`'s proteins without a chain break, so a protein dropped from one is
  dropped from the other. Two builds from the same inputs and deal give the same checkpoint.
- **A worker that `srun` never starts is relaunched, up to twice; one that ran and failed fails the step**, and the
  chain's successor repeats the step from the last checkpoint. The reason a worker failed is in
  `run_output/<step>/<code>.output_worker`, not in the Slurm log. Three links in a row starting at the same step stop
  the chain (`.chain_starts`).
- **Without Slurm** the driver starts at most `CONDIV_LOCAL_WORKERS` workers at a time (default 1); one worker keeps
  about 10 cores busy.
- **Opening a `.up` with PyTables before constructing `ue.Upside` makes the engine fail to initialise.** Construct
  the engine first, then read arrays.

## Retired trainings (renamed 2026-12-19)

| name | called before 2026-12-19 | what it was |
|---|---|---|
| pre33 | ff3.3, here the tight-prior run `ff3x_u3p` | the run this trainer began as; ff3.0 (called ff3.4 before 2026-12-19) loosened its depth prior |

Run names and paths keep their old names. Full detail before this cleanup is in git history (last commit before
2026-12-19).
