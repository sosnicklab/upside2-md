"""Every threshold of the training-set list, in one place (plan.md Phase 45, findings 1.50)."""
from dataclasses import dataclass


@dataclass(frozen=True)
class Config:
    seed: int = 20261129

    # size classes, in residues of the kept chain: small (as today, trained whole) and large (trained as crops)
    size_min: int = 50
    small_max: int = 150
    size_max: int = 500

    # AlphaFold confidence (Jumper; AFDB bands, Varadi 2022): termini below the confident band are trimmed,
    # every kept residue must be confident, and the kept chain must be very high on average
    plddt_trim: float = 70.0
    plddt_mean_min: float = 90.0
    # PAE in Angstrom, mean of both directions: over the whole kept chain, and between any two TED domains
    pae_mean_max: float = 5.0
    pae_domain_pair_max: float = 5.0

    # redundancy and leakage, sequence identity at mmseqs2 coverage
    cluster_identity: float = 0.30
    leak_identity: float = 0.30
    coverage: float = 0.5

    # split of the PDB chains by CATH topology; AlphaFold entries are training only
    val_frac: float = 0.10
    test_frac: float = 0.10
    max_topology_frac_heldout: float = 0.02  # a topology this large stays in training
    af_per_pdb: int = 3                      # 75% AF / 25% PDB in each training size class (AF2 SI 1.2.4)


CFG = Config()
