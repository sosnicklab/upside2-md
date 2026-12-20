# ConDiv training of Upside's implicit membrane potential

`ConDivMembrane.py` retrains Peng's channel membrane model (`membrane.h5`) by contrastive divergence on the Upside 3
engine, the core force field held fixed. It is Peng's own trainer of his run CD-channel3, the run that continued from
ff2.1's `membrane.h5` (`~/Documents/Train/CD-channel3/ConDiv.py`; repo `findings.md` 11h), ported to Python 3 with his
settings. The core force field changes, and the model's lipid-facing score is made smooth so that its energy has a
force. The module docstring gives the model, the visit, the contrast, the update and the schedule, and lists every
departure.

## Files

| file | what it is |
|---|---|
| `ConDivMembrane.py` | the trainer: `initialize`, `restart` (training steps), and the worker every protein's visit runs |
| `build_inputs.py` | the per-protein inputs from OPM-oriented PDB files: `PDB_to_initial_structure.py`'s files and `<code>.thickness` |
| `build_run.sh` | builds a run directory from a core force field, the start `membrane.h5`, the inputs and a list, then runs `initialize` |
| `train_chain.sbatch` | self-chaining training links, each queueing its successor |
| `pdb_list` | the training set: Peng's 45 alpha-helical channels (his `pdb_list2`) |
| `heldout.py` | the validation set: the candidates with no chain of 30% or more identity to a training chain |
| `val_list` | the validation set: 54 membrane proteins of 136-650 residues |
| `validate.py` | `run`: one validation protein under one force field; `compare`: the rule, new model against reference |
| `validate.sbatch` | one validation protein per array task |

## The model trained

Peng's channel model, `--surface --channel-membrane-potential` (`surface`, `cb_surf_membrane_potential`,
`hb_surf_membrane_potential`): `cb_energy` (residue type x burial bin x 18 coefficients over depth) and `hb_energy`
(donor/acceptor x unpaired/paired x 18) for residues facing the lipid, and `icb_energy` (residue type x 18) and
`ihb_energy` for residues facing the protein's interior, mixed per residue by the `surface` node's lipid-facing score
inside the slab. All four tables train.

Peng's `surface` node counted lipid-facing residues on voxels, a score with no derivative: its steps changed the
energy with no force, and MD felt none of the lipid-versus-interior preference, up to 3 E_up per residue in ff2.1's
tables (repo `findings.md` 11h). Upside 3's score is smooth, fit to Peng's over this training set, and the switch at
the slab's faces spreads over +-2 A (user 12-16). Each inner table is tied to its outer one whenever a `membrane.h5` is written (Peng's
`shift_inner_curve`). The start is ff2.1's `membrane.h5` as released, a fixed point of that tie.

The engine reports the derivatives of both tables of a channel node, `coeff` then `coeff_inner`, as Peng's training
engine did; Upside 2's channel nodes reported `coeff` alone.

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
bash training/membrane/build_run.sh RUN_DIR CORE_FF_DIR parameters/ff_2.1/membrane.h5 UPSIDE_INPUT_DIR training/membrane/pdb_list
# then in RUN_DIR: slurm.args, the cluster's flags (midway2: ln -s /project/trsosnic/yinhan/slurm/midway2.args
# slurm.args; caslake, submitted from midway3: a file holding --partition=caslake --account=pi-trsosnic); env.sh is the tree's
# training/env.sh, which on the cluster trees loads the modules and the portable runtime
sbatch $(cat RUN_DIR/slurm.args) RUN_DIR/train_chain.sbatch RUN_DIR <target_steps>
```

`CORE_FF_DIR` holds the core force field's five trained files and its `rama.dat`. A step's model is
`run_output/epoch_EE_minibatch_MM/membrane.h5`, the tables after its update; `visit_membrane.h5` beside it holds the
tables its visits ran on. Peng's runs took 14 steps (CD-channel2, whose step 14 is ff2.1) and 17 (CD-channel3).

## Validation

The retrained force field (ff3.0's core, retrained tables; ff3.0 is tag `f34_03`, cluster `parameters/ff_3.4_03`,
called ff3.4 before 2026-12-19) is judged against Peng's (ff2.1 core, ff2.1's tables): it
need not beat it and must not be worse. `validate.py`'s docstring gives the protocol, the observables and the rule.

`val_list` is Peng's earlier 60-protein training list (`Train/pdb_list`) and glpG (2XOV), from current OPM files
(`https://opm-assets.storage.googleapis.com/pdb/<code>.pdb`), less the 7 that share a chain of 30% or more identity
with a training chain (4x89, 4twk, 3ug9, 4msw, 1ors, 3ldc, 5aww):

```bash
python3 training/membrane/heldout.py <training OPM PDBs> training/membrane/pdb_list <candidate OPM PDBs> <candidate list> val_list
python3 training/membrane/build_inputs.py <candidate OPM PDBs> training/membrane/val_list <val_input>
```

Two OPM files carry a ligand the structure reader refuses, each removed from the copy read: 4xp9's 1WE (a HETATM
residue with backbone atom names) and 3wmg's chain B (a macrocyclic peptide with a D-tryptophan).

A validation directory lies inside an Upside tree and holds `validate.py`, `ConDivMembrane.py`, `validate.sbatch`,
`env.sh`, `slurm.args`, `val_list`, `upside_input/` and `models/<model>/`, each model the six core files and
`membrane.h5` (ff2.1's core has no `rama.dat` of its own: link `parameters/common/rama.dat`). Then, for each model:

```bash
sbatch $(cat VAL_DIR/slurm.args) --array=1-54 VAL_DIR/validate.sbatch VAL_DIR <model>
python3 VAL_DIR/validate.py compare VAL_DIR/upside_input VAL_DIR/val_list VAL_DIR/out/<reference> VAL_DIR/out/<new>
```

## Traps

- **CPU only.** The device engine has no membrane node.
- **`--ntasks` must equal the minibatch size (15) and `--cpus-per-task` the 8 replicas**, the `#SBATCH` lines of
  `train_chain.sbatch`, which counts 3 steps an epoch (`MB_PER_EPOCH`).
- **A run is continued only by its own code**: every command runs `run_output/ConDivMembrane.py`, the copy
  `initialize` wrote.
- **A failed worker fails the step**, and the chain's successor repeats it from the last checkpoint; its reason is in
  `run_output/<step>/<code>.output_worker`.
