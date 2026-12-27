"""Physical constants, units, and amino-acid definitions for Upside 4.

Standard units throughout Upside 4:
- Length: Angstrom (A)
- Energy: kcal/mol
- Force: kcal/(mol * A)
- Temperature: Kelvin (K)
- Mass: amu (g/mol)
- Time: femtosecond (fs)
"""
from __future__ import annotations

import math

# Boltzmann constant in kcal/(mol * K)
KB: float = 0.001987204259

# Vacuum Coulomb constant e^2 / (4 * pi * eps_0) in kcal * A / (mol * e^2)
COULOMB_KCAL_A: float = 332.06371

# Acceleration conversion: (kcal / (mol * A)) / amu -> A / fs^2
# 1 kcal/mol = 4184 J/mol; 1 amu = 1e-3 kg/mol; 1 A = 1e-10 m; 1 fs = 1e-15 s
FORCE_TO_ACCEL: float = 4.184e-4

# Backbone heavy-atom masses (amu) for (N, CA, C)
BB_MASSES: tuple[float, float, float] = (14.007, 12.011, 12.011)

# Empirical CHARMM22* backbone bond lengths (A) and angles (rad)
# Verified on mdCATH 32-domain pilot (cuts residual force RMS from 22.85 to 11.44 kcal/mol/A).
BOND_N_CA: float = 1.4552
BOND_CA_C: float = 1.5240
BOND_C_N: float = 1.3481

ANGLE_N_CA_C: float = math.radians(111.77)
ANGLE_CA_C_N: float = math.radians(117.83)
ANGLE_C_N_CA: float = math.radians(123.53)

# Virtual site bond lengths (A) and L-amino acid CB local coordinates in (e1, e2, e3) frame
# Frame: origin = CA, e1 = unit(C - CA), e2 = unit(orth(N - CA, e1)), e3 = e1 x e2
# Verified on 1UBQ crystal structure (norm = 1.5337 A).
H_BOND_LEN: float = 1.01
O_BOND_LEN: float = 1.24
CB_LOCAL: tuple[float, float, float] = (-0.5492, -0.7563, -1.2160)

# Amino acid vocabulary
AA_LIST: str = "ACDEFGHIKLMNPQRSTVWY"
NUM_AA: int = len(AA_LIST)
AA_TO_IDX: dict[str, int] = {aa: i for i, aa in enumerate(AA_LIST)}
GLY_IDX: int = AA_TO_IDX["G"]
PRO_IDX: int = AA_TO_IDX["P"]

# Physiological pH 7.0 residue formal charges (e) indexed by AA_LIST order ("ACDEFGHIKLMNPQRSTVWY")
AA_CHARGES: tuple[float, ...] = tuple(
    -1.0 if aa in ("D", "E") else (1.0 if aa in ("K", "R") else 0.0)
    for aa in AA_LIST
)

THREE_TO_ONE: dict[str, str] = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "HSD": "H", "HSE": "H", "HSP": "H",
    "ILE": "I", "LYS": "K", "LEU": "L", "MET": "M", "ASN": "N",
    "PRO": "P", "CPR": "P", "GLN": "Q", "ARG": "R", "SER": "S",
    "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
}


def seq_to_indices(seq: str) -> list[int]:
    """Convert a 1-letter amino-acid sequence to integer indices 0..19."""
    out = []
    for ch in seq.strip():
        if ch == "*":
            continue
        if ch not in AA_TO_IDX:
            raise ValueError(f"Unknown amino acid code: {ch!r}")
        out.append(AA_TO_IDX[ch])
    return out
