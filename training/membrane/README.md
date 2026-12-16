# ConDiv training of Upside's implicit membrane potential

`ConDivMembrane.py` trains the membrane tables (`membrane.h5`) by contrastive divergence on the Upside 3 engine, the
core force field held fixed. The method is Peng's 2022 membrane training, which produced ff2.1's `membrane.h5`
(repo `findings.md` 11h). The visit is the core trainer's native-state contrast (`../ConDiv.py`), imported so the two
trainings share one protocol. The module docstring lists every departure from it, with the reason for each.

## Files

| file | what it is |
|---|---|
| `ConDivMembrane.py` | the trainer: `initialize`, `relax` (the relaxation visit), `restart` (training steps), and the worker every protein's visit runs |
| `build_inputs.py` | the per-protein inputs from OPM-oriented PDB files: `PDB_to_initial_structure.py`'s files and `<code>.thickness` |
| `build_run.sh` | builds a run directory from a core force field, a start `membrane.h5`, the inputs and a list, then runs `initialize` |
| `relax.sbatch` | the relaxation visit, one Slurm job |
| `train_chain.sbatch` | self-chaining training links, each queueing its successor |
| `pdb_list` | the training set: Peng's 45 alpha-helical channels (his `pdb_list2`) |

## The model trained

The regular membrane model, `--membrane-potential` (`cb_membrane_potential`, `hb_membrane_potential`):
- `cb_energy`, residue type x burial bin x 18 coefficients over depth;
- `hb_energy`, donor/acceptor x unpaired/paired x 18 coefficients over depth.

Each table trains as 15 of its 18 coefficients, the rest tied to them so that the energy is zero in bulk water
and the force is continuous where the spline turns flat at either end. A table that kept a value in water would act
on the extramembrane domains, and training would make it a correction of the fixed core there. The start is ff2.1's
tables less their water values. The files the trainer writes hold no channel tables, so `--channel-membrane-potential` refuses
them. The channel model cannot be trained yet: its surface score has no derivative, and its inner tables are outside
the engine's parameter interface (`findings.md` 11h; `plan.md` Phase 56).

## The training set

`pdb_list` is the set behind ff2.1's membrane tables: 45 OPM-oriented alpha-helical channels of 444-1,156 residues,
all multi-chain or gapped. The structures are Peng's OPM files (`Train/upside_input2/<code>.pdb`, on the MacBook Pro
under `~/Documents/Train` and in OneDrive `Train(1).zip`). OPM places the membrane normal on z with the bilayer centre
at z = 0, and gives the bilayer's half-thickness in line 1. They are not in the repo.

```bash
python3 training/membrane/build_inputs.py <dir of OPM PDBs> training/membrane/pdb_list <upside_input>
```

It removes, and prints, any residue that would be a chain segment of its own; in this set that is only 4y7j's D243.

## Running

```bash
bash training/membrane/build_run.sh RUN_DIR CORE_FF_DIR START_MEMBRANE UPSIDE_INPUT_DIR training/membrane/pdb_list
# then in RUN_DIR: slurm.args (on midway2: ln -s /project/trsosnic/yinhan/slurm/midway2.args slurm.args); the
# cluster's module loads in env.sh
sbatch $(cat RUN_DIR/slurm.args) RUN_DIR/relax.sbatch RUN_DIR            # the relaxation visit
sbatch $(cat RUN_DIR/slurm.args) RUN_DIR/train_chain.sbatch RUN_DIR 30   # 10 epochs of 3 steps
```

`CORE_FF_DIR` holds the core force field's five trained files and its `rama.dat`. Each epoch's membrane model is
`run_output/epoch_EE_minibatch_02/averaged/membrane.h5`: the mean of the tables after each of the epoch's steps.

## Traps

- **CPU only.** The device engine has no membrane node.
- **`--ntasks` must equal the minibatch size (15) and `--cpus-per-task` the 13 systems**, the job scripts' `#SBATCH`
  lines; `train_chain.sbatch` counts 3 steps an epoch (`MB_PER_EPOCH`).
- **The set must fill the minibatches**: `initialize` refuses a list whose length is not a multiple of 15.
- **A run is continued only by its own code**: every command runs `run_output/ConDivMembrane.py` and the
  `ConDiv.py` beside it, the copies `initialize` wrote.
- **A failed worker fails the step**, and the chain's successor repeats it from the last checkpoint; its reason is in
  `run_output/<step>/<code>.output_worker`.
