#!/usr/bin/env python
"""The CG-DM protein config of M2's zero-correction evaluation, and the ff3.0 config it is read against.

M2 measures what the physical base `E_CG_ref` is worth with the correction at zero, so no trained
side-chain parameter goes into the CG-DM config: the side-chain pair free energy is `cg_pair_short` plus
`cg_pair_long`, the 1-body term is the rotamer library's own backbone-dependent prior, and the trained
side-chain terms of ff2.1 (its pair table, its two coverage tables and the burial environment) are all
absent. The backbone is the released force field's, identical in both configs, so it cancels from the
comparison: bonded springs, the Ramachandran map with its trained basin depths, the H-bond, and the rigid
N, CA, C, CB sterics. `upside4/plan.md` M2 carries the term-by-term reasons.

Two consequences are deliberate and are what the evaluation has to report, not defects to patch here:
side-chain to backbone nonbonded energy is zero, since CG-DM has no BB-SC table yet, and there is no
burial term, since Stage A reintroduces burial zero-initialized in M3.

`cg_dm_temperature_up` is the temperature the tables are free energies at. A PMF is only the potential of
mean force at the temperature it was integrated at, so a CG-DM run has one physically meaningful
temperature and it needs no calibration of its own.
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

UPSIDE_HOME = Path(os.environ["UPSIDE_HOME"])
sys.path.insert(0, str(UPSIDE_HOME / "py"))

import run_upside as ru                                                      # noqa: E402
from upside_units import DRY_MARTINI_TEMPERATURE_K, temperature_up           # noqa: E402


def cg_dm_temperature_up(force_field: str = "ff_3.0") -> float:
    """Dry MARTINI's parameterisation temperature in the force field's own units."""
    return temperature_up(UPSIDE_HOME / "parameters" / force_field, DRY_MARTINI_TEMPERATURE_K)


def _backbone(force_field: str) -> dict:
    """The backbone terms both configs share, as the force field releases them."""
    ff = UPSIDE_HOME / "parameters" / force_field
    return dict(
        rama_library=str(ff / "rama.dat"),
        rama_sheet_mix_energy=str(ff / "sheet"),
        reference_state_rama=str(UPSIDE_HOME / "parameters" / "common" / "rama_reference.pkl"),
        hbond_energy=str(ff / "hbond.h5"),
    )


def cg_dm_config(fasta, output, initial_structure="", chain_break_from_file="",
                 force_field: str = "ff_3.0", pair_table=None, bb_sc_table=None,
                 stage_a_table=None, **kwargs) -> str:
    """Write the CG-DM config and return what `upside_config.py` printed."""
    ff = UPSIDE_HOME / "parameters" / force_field
    table = Path(pair_table) if pair_table else UPSIDE_HOME / "parameters" / "cg_dm" / "sidechain_pair.h5"
    return ru.upside_config(
        str(fasta), str(output),
        initial_structure=str(initial_structure) if initial_structure else "",
        chain_break_from_file=str(chain_break_from_file) if chain_break_from_file else "",
        cg_pair_table=str(table),
        cg_pair_library=str(ff / "sidechain.h5"),
        cg_bb_sc_table=str(bb_sc_table) if bb_sc_table else "",
        cg_stage_a_table=str(stage_a_table) if stage_a_table else "",
        **dict(_backbone(force_field), **kwargs))


def reference_config(fasta, output, initial_structure="", chain_break_from_file="",
                     force_field: str = "ff_3.0", **kwargs) -> str:
    """Write the released force field's own config for the same protein, the control M2 reads against."""
    ff = UPSIDE_HOME / "parameters" / force_field
    return ru.upside_config(
        str(fasta), str(output),
        initial_structure=str(initial_structure) if initial_structure else "",
        chain_break_from_file=str(chain_break_from_file) if chain_break_from_file else "",
        rotamer_placement=str(ff / "sidechain.h5"),
        dynamic_rotamer_1body=True,
        rotamer_interaction=str(ff / "sidechain.h5"),
        environment_potential=str(ff / "environment.h5"),
        bb_environment_potential=str(ff / "bb_env.dat"),
        **dict(_backbone(force_field), **kwargs))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("fasta")
    parser.add_argument("output")
    parser.add_argument("--initial-structure", default="")
    parser.add_argument("--chain-break-from-file", default="")
    parser.add_argument("--force-field", default="ff_3.0")
    parser.add_argument("--pair-table", default=None,
                        help="the CG-DM tables (default parameters/cg_dm/sidechain_pair.h5)")
    parser.add_argument("--bb-sc-table", default=None,
                        help="optional CG-DM BB-SC tables (e.g. parameters/cg_dm/bb_sc.h5)")
    parser.add_argument("--reference", action="store_true",
                        help="write the released force field's own config instead of CG-DM's")
    args = parser.parse_args()

    write = reference_config if args.reference else cg_dm_config
    extra = {} if args.reference else dict(pair_table=args.pair_table, bb_sc_table=args.bb_sc_table)
    print(write(args.fasta, args.output, initial_structure=args.initial_structure,
                chain_break_from_file=args.chain_break_from_file, force_field=args.force_field, **extra))
    print("temperature of the CG-DM tables: %.4f T_up (%g K)"
          % (cg_dm_temperature_up(args.force_field), DRY_MARTINI_TEMPERATURE_K))


if __name__ == "__main__":
    main()
