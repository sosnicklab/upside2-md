#!/usr/bin/env python
"""The temperature calibration of a protein force field, read from its parameter directory.

parameters/<force field>/T_ref_K.dat holds the kelvin of one T_up, measured by matching the force field's
stabilities to experiment (upside3.md 6.2). It fixes E_up in kJ/mol, and with it the dry-MARTINI conversion.

    python py/upside_units.py <parameter directory> <temperature in K>     prints that temperature in T_up
"""

import sys
from pathlib import Path

import numpy as np

BOLTZMANN_KJ_PER_MOL_K = 8.31446261815324e-3
DRY_MARTINI_TEMPERATURE_K = 303.15   # the temperature dry-MARTINI is parameterised at


def reference_temperature_K(ff_dir):
    return float(np.loadtxt(Path(ff_dir) / "T_ref_K.dat"))


def energy_conversion_kj_per_eup(ff_dir):
    return BOLTZMANN_KJ_PER_MOL_K * reference_temperature_K(ff_dir)


def temperature_up(ff_dir, temperature_K):
    return round(temperature_K / reference_temperature_K(ff_dir), 4)


if __name__ == "__main__":
    print(temperature_up(sys.argv[1], float(sys.argv[2])))
