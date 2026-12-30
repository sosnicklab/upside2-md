#!/usr/bin/env python
"""Dry MARTINI's published nonbonded form, in its native units (nm, kJ/mol, e).

Every table derived from dry MARTINI is a representation of this function and never a variant of it
(AGENTS.md), so it is written once here and read by each builder: the hybrid's particle and `/sc_table`
grids (`py/martini_build_tables.py`) and the side-chain pair tables (`py/cg_pair_dm.py`).

The MARTINI 2 nonbonded contract is that both terms reach the cutoff smoothly:

  * Lennard-Jones under potential shift (GROMACS `vdw-modifier = Potential-shift`), E_LJ(r) - E_LJ(r_c);
  * Coulomb as a reaction field with a conducting boundary (`epsilon_r = 15`, `epsilon_rf` infinite),
    E(r) = k q1 q2 [1/r + r^2/(2 r_c^3) - 3/(2 r_c)], which is zero in value and slope at r_c.

A bare truncation instead leaves a step of k q1 q2 / r_c at the cutoff, about 3.5 kT for a charged pair at
1.2 nm, which the integrator gains or loses every time such a pair crosses it (findings 75, 79-80).
"""

import numpy as np

RELATIVE_PERMITTIVITY = 15.0
COULOMB_K_KJ_NM = 138.935458 / RELATIVE_PERMITTIVITY
NONBONDED_CUTOFF_NM = 1.2
# A numerical singularity guard on the distance, not a model parameter: the potential diverges at r = 0 and
# the Boltzmann factor there is zero either way.
DISTANCE_GUARD_NM = 1.0e-6


def pair_energy_kj_mol(
    dist_nm: np.ndarray,
    sigma_nm: float,
    epsilon_kj_mol: float,
    charge_product: float,
    dist_min_nm: float = DISTANCE_GUARD_NM,
    cutoff_nm: float = NONBONDED_CUTOFF_NM,
) -> np.ndarray:
    """Dry-MARTINI pair energy (kJ/mol) at an array of distances (nm): potential-shifted LJ plus
    reaction-field Coulomb, exactly zero past the cutoff."""
    dist_nm = np.asarray(dist_nm, dtype=np.float64)
    eff_dist = np.maximum(dist_nm, dist_min_nm)
    sr = sigma_nm / eff_dist
    sr2 = sr * sr
    sr6 = sr2 * sr2 * sr2
    src6 = (sigma_nm / float(cutoff_nm)) ** 6
    energy = 4.0 * epsilon_kj_mol * (sr6 * sr6 - sr6) - 4.0 * epsilon_kj_mol * (src6 * src6 - src6)
    if charge_product:
        kq = COULOMB_K_KJ_NM * charge_product
        r_c = float(cutoff_nm)
        k_rf = 1.0 / (2.0 * r_c ** 3)
        c_rf = 3.0 / (2.0 * r_c)
        coulomb = kq * (1.0 / eff_dist + k_rf * eff_dist * eff_dist - c_rf)
        energy = energy + np.where(dist_nm > 1e-10, coulomb, 0.0)
    return np.where(dist_nm > float(cutoff_nm), 0.0, energy)
