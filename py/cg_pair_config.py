#!/usr/bin/env python
"""What a config needs to read the CG-DM side-chain pair tables: the bead each rotamer state carries, the
bead each residue carries once its states are merged, and both pair tables in the layout the engine reads.

A short-range block is the force-field file's own row behind one slot that says which form the pair
carries (`src/cg_pair_interaction.h`), because the two short forms share a prefix: an F0b row is the
isotropic radial table and one product of radial, `polar_a` and `polar_b`, which is the first 54 numbers
of the F4b layout, and an F4b row is all eight products. So the whole of a stored row is copied straight
in and the rest of the slot is zero and never read. A long-range block is the stored row with no slot in
front of it, since the long range carries one form.

A count here is read from the force-field file (how many bead types, how many states a residue has, how
wide a stored row is) and a width is a property of the form and is checked against what the file holds, so
that a protonation state or a ligand bead type adds rows without touching the engine (`upside4.md` 3).
"""

from pathlib import Path
from typing import Dict, List, Tuple

import h5py
import numpy as np

from sidechain_cg import cg_bead_frames, frame_from_bead, sidechain_conformers

# The widths of the two forms, as `src/cg_pair_interaction.h` holds them.
N_KNOT_RADIAL_SHORT = 12          # (12 - 2) x 0.7 A, the 7 A short-range cutoff
N_KNOT_RADIAL_LONG = 27           # (27 - 2) x 0.7 A, the 17.5 A long-range cutoff
N_KNOT_COSINE = 15
N_KNOT_AZIMUTH = 12
N_PRODUCT_SHORT = 8               # FORM_PRODUCTS["F4b"]
PRODUCT_WIDTH_SHORT = N_KNOT_RADIAL_SHORT + 3 * N_KNOT_COSINE + 2 * N_KNOT_AZIMUTH
N_PARAM_SHORT = 1 + N_KNOT_RADIAL_SHORT + N_PRODUCT_SHORT * PRODUCT_WIDTH_SHORT
N_PARAM_LONG = 2 * N_KNOT_RADIAL_LONG + 2 * N_KNOT_COSINE
# the groups of `short` and the number of products each form carries
SHORT_FORMS = (("f0b", 1), ("f4b", N_PRODUCT_SHORT))
# the engine packs a bead's rotamer and its residue's rotamer count into its id, 4 bits each (up.md 6)
N_BIT_ROTAMER = 4


def stored_row_width(n_product: int) -> int:
    """How wide a stored row of a form with this many products is, which is what the file must hold."""
    angular = 2 * N_KNOT_COSINE + (N_KNOT_COSINE + 2 * N_KNOT_AZIMUTH if n_product > 1 else 0)
    return N_KNOT_RADIAL_SHORT + n_product * (N_KNOT_RADIAL_SHORT + angular)


def exchange_slots() -> np.ndarray:
    """`block[exchange_slots()]` is the block of the same bead pair read in the other order.

    A product's two polar tables and its two azimuths read the two beads in order, so exchanging the beads
    exchanges them; its radial and twist tables are symmetric in the two beads and stay put. This is
    `exchanged_within_product` in `src/cg_pair_interaction.h`, which `is_compatible` checks the file
    against in both orders.
    """
    slot = np.arange(N_PARAM_SHORT)
    for k in range(N_PRODUCT_SHORT):
        polar_a = 1 + N_KNOT_RADIAL_SHORT + k * PRODUCT_WIDTH_SHORT + N_KNOT_RADIAL_SHORT
        polar_b = polar_a + N_KNOT_COSINE
        azimuth_a = polar_b + 2 * N_KNOT_COSINE
        azimuth_b = azimuth_a + N_KNOT_AZIMUTH
        for first, second, width in ((polar_a, polar_b, N_KNOT_COSINE),
                                     (azimuth_a, azimuth_b, N_KNOT_AZIMUTH)):
            slot[first:first + width] = np.arange(second, second + width)
            slot[second:second + width] = np.arange(first, first + width)
    return slot


def exchange_slots_long() -> np.ndarray:
    """`row[exchange_slots_long()]` is the long-range row of the same residue pair read in the other order.

    The long form is one product with no twist and no azimuth, so the exchange is the two polar tables and
    nothing else.
    """
    slot = np.arange(N_PARAM_LONG)
    polar_a = 2 * N_KNOT_RADIAL_LONG
    polar_b = polar_a + N_KNOT_COSINE
    slot[polar_a:polar_b] = np.arange(polar_b, polar_b + N_KNOT_COSINE)
    slot[polar_b:] = np.arange(polar_a, polar_a + N_KNOT_COSINE)
    return slot


def bead_order(pair_table_path) -> Tuple[List[str], List[str]]:
    """The bead types and residue types the force-field file carries, in its own order."""
    with h5py.File(str(pair_table_path), "r") as h5:
        return ([x.decode("ascii") for x in h5["bead_order"][:]],
                [x.decode("ascii") for x in h5["residue_order"][:]])


def bead_placement(pair_table_path, sidechain_library_path) -> Tuple[List[str], np.ndarray]:
    """Each bead type's (position, direction, normal) in the backbone frame, the 9 numbers the placement
    node carries. This is `cg_bead_frames` in `py/sidechain_cg.py`, the same mapping the tables were
    derived on, so the engine reads the pose the table was fitted to."""
    beads, residues = bead_order(pair_table_path)
    conformers = sidechain_conformers(Path(sidechain_library_path), residues)
    placement: Dict[str, np.ndarray] = {}
    for residue in residues:
        frame = cg_bead_frames(conformers[residue])
        for state in range(len(frame["position_ang"])):
            placement["%s%d" % (residue, state)] = np.concatenate(
                [frame["position_ang"][state], frame["direction"][state], frame["normal"][state]])
    missing = [name for name in beads if name not in placement]
    if missing:
        raise ValueError("%s has no rotamer state for bead type %s" % (sidechain_library_path, missing[0]))
    return beads, np.array([placement[name] for name in beads], dtype="f4")


def short_onebody_energy(pair_table_path, sidechain_library_path) -> np.ndarray:
    """The 1-body energy of every bead type as a map over (phi, psi), the `(n_bead_type, nx, ny, 1)` table
    the scalar placement node carries.

    It is the rotamer library's own backbone-dependent prior, `-log rotamer_prob`, on the state each bead
    type stands for. The same numbers that ff2.1 reads, reordered from the library's flat rotamer index to
    `bead_order` (`rotamer_prob` is bitwise identical in `parameters/ff_2.1` and `parameters/ff_3.0`, so it
    is Dunbrack's published distribution rather than anything trained). Belief propagation needs it because
    the long-range table's merged bead is the states averaged at this prior, so the short-range term has to
    weigh them by it as well, and without it every rotamer would be equally likely a priori.
    """
    beads, _ = bead_order(pair_table_path)
    with h5py.File(str(sidechain_library_path), "r") as h5:
        restype_order = [x.decode("ascii") for x in h5["restype_order"][:]]
        start_stop_bead = h5["rotamer_start_stop_bead"][:]
        prob = h5["rotamer_prob"][:]

    layer = []
    for name in beads:
        residue, state = name[:3], int(name[3:])
        start, stop, n_bead = (int(x) for x in start_stop_bead[restype_order.index(residue)])
        if n_bead != 1:
            raise ValueError("%s gives %s %d beads a rotamer, so which of their rows carries the state's "
                             "prior is undefined" % (sidechain_library_path, residue, n_bead))
        if not start + state < stop:
            raise ValueError("%s has no state %d of %s" % (sidechain_library_path, state, residue))
        layer.append(start + state)
    return -np.log(prob[:, :, layer].transpose(2, 0, 1))[..., None]


def residue_placement(pair_table_path) -> Tuple[List[str], np.ndarray]:
    """Each residue type's merged bead as (position, direction), the 6 numbers the placement node carries.

    The long-range term reads one bead per residue, the rotamer states merged at their Dunbrack priors
    (`residue_model` in `py/cg_pair_dm.py`), so its position is a constant of the residue type and the
    force-field file carries it. Its direction follows from the position through the same `frame_from_bead`
    the fit used, and the form has no azimuth, so the normal is not placed.
    """
    with h5py.File(str(pair_table_path), "r") as h5:
        residues = [x.decode("ascii") for x in h5["residue_order"][:]]
        offset = h5["bead_offset_ang"][:]
    frame = frame_from_bead(offset)
    return residues, np.concatenate([frame["position_ang"], frame["direction"]], axis=1).astype("f4")


def long_interaction_param(pair_table_path) -> np.ndarray:
    """The dense `(n_residue_type, n_residue_type, N_PARAM_LONG)` table the engine reads, covering both
    orders of every residue-type pair while the file stores one row per unordered pair."""
    _, residues = bead_order(pair_table_path)
    n_residue = len(residues)
    exchange = exchange_slots_long()
    param = np.zeros((n_residue, n_residue, N_PARAM_LONG), dtype="f4")
    written = np.zeros((n_residue, n_residue), dtype=bool)

    with h5py.File(str(pair_table_path), "r") as h5:
        pairs = h5["long/residue_pair"][:]
        base = h5["long/table"][:]
        corr = h5["long/correction"][:] if "long/correction" in h5 else np.zeros_like(base)
        if corr.shape != base.shape:
            raise ValueError("long/correction shape %s does not match long/table shape %s"
                             % (corr.shape, base.shape))
        table = (base.astype("f8") + corr.astype("f8")).astype("f4")
    if table.shape[1] != N_PARAM_LONG:
        raise ValueError("long/table is %d wide but the long form stores %d" % (table.shape[1], N_PARAM_LONG))

    for (first, second), row in zip(pairs, table):
        if written[first, second]:
            raise ValueError("residue pair (%s, %s) has more than one table" % (residues[first], residues[second]))
        param[first, second] = row
        written[first, second] = True
        if first != second:
            param[second, first] = row[exchange]
            written[second, first] = True

    if not written.all():
        first, second = (int(x[0]) for x in np.nonzero(~written))
        raise ValueError("%s has no long-range table for the residue pair (%s, %s)"
                         % (pair_table_path, residues[first], residues[second]))
    return param


def short_interaction_param(pair_table_path) -> np.ndarray:
    """The dense `(n_bead_type, n_bead_type, N_PARAM_SHORT)` table the engine reads, covering both orders
    of every bead-type pair while the file stores one row per unordered pair."""
    beads, _ = bead_order(pair_table_path)
    n_bead = len(beads)
    exchange = exchange_slots()
    param = np.zeros((n_bead, n_bead, N_PARAM_SHORT), dtype="f4")
    written = np.zeros((n_bead, n_bead), dtype=bool)

    with h5py.File(str(pair_table_path), "r") as h5:
        for form, n_product in SHORT_FORMS:
            pairs = h5["short/%s/bead_pair" % form][:]
            base = h5["short/%s/table" % form][:]
            corr_key = "short/%s/correction" % form
            corr = h5[corr_key][:] if corr_key in h5 else np.zeros_like(base)
            if corr.shape != base.shape:
                raise ValueError("%s shape %s does not match table shape %s"
                                 % (corr_key, corr.shape, base.shape))
            table = (base.astype("f8") + corr.astype("f8")).astype("f4")
            width = stored_row_width(n_product)
            if table.shape[1] != width:
                raise ValueError("short/%s/table is %d wide but the %d-product form stores %d"
                                 % (form, table.shape[1], n_product, width))
            block = np.zeros((len(pairs), N_PARAM_SHORT), dtype="f4")
            block[:, 0] = n_product
            block[:, 1:1 + width] = table
            for (first, second), row in zip(pairs, block):
                if written[first, second]:
                    raise ValueError("bead pair (%s, %s) has more than one table" % (beads[first], beads[second]))
                param[first, second] = row
                written[first, second] = True
                if first != second:
                    param[second, first] = row[exchange]
                    written[second, first] = True

    if not written.all():
        first, second = (int(x[0]) for x in np.nonzero(~written))
        raise ValueError("%s has no table for the bead pair (%s, %s)"
                         % (pair_table_path, beads[first], beads[second]))
    return param


def short_elements(fasta, beads: List[str]) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """One element per rotamer state of every residue that carries a side-chain bead: its bead type, the
    id belief propagation reads its residue and rotamer off, and the residue it is placed on.

    A residue type the force field has no bead for contributes nothing: dry MARTINI folds ALA's and GLY's
    side chains into the backbone bead, so their pair free energy is zero by construction rather than by
    omission (`py/cg_pair_dm.py`)."""
    n_state: Dict[str, int] = {}
    for name in beads:
        n_state[name[:3]] = max(n_state.get(name[:3], 0), int(name[3:]) + 1)
    bead_num = dict((name, index) for index, name in enumerate(beads))

    count_by_n_rot: Dict[int, int] = {}
    bead_type, bead_id, residue = [], [], []
    for number, name in enumerate(fasta):
        if name not in n_state:
            continue
        n_rot = n_state[name]
        base = (count_by_n_rot.get(n_rot, 0) << N_BIT_ROTAMER) + n_rot
        count_by_n_rot[n_rot] = count_by_n_rot.get(n_rot, 0) + 1
        for state in range(n_rot):
            bead_type.append(bead_num["%s%d" % (name, state)])
            bead_id.append(state + (base << N_BIT_ROTAMER))
            residue.append(number)
    return (np.array(bead_type, dtype="i4"), np.array(bead_id, dtype="i4"),
            np.array(residue, dtype="i4"))


def long_elements(fasta, residues: List[str]) -> np.ndarray:
    """The residue number of every residue the long-range term runs on, which is every residue whose type
    the force field carries a merged bead for. One element per residue, where the short-range term has one
    per rotamer state, so an ARG-ARG residue pair is one long-range edge against 36 short-range ones."""
    carries = set(residues)
    return np.array([number for number, name in enumerate(fasta) if name in carries], dtype="i4")


N_KNOT_RADIAL_BB = 24
N_PRODUCT_BB = 4
PRODUCT_WIDTH_BB = N_KNOT_RADIAL_BB + N_KNOT_COSINE + N_KNOT_AZIMUTH  # 51
N_PARAM_BB_SINGLE = N_KNOT_RADIAL_BB + N_PRODUCT_BB * PRODUCT_WIDTH_BB  # 228
N_PARAM_BB_TRIPLET = 3 * N_PARAM_BB_SINGLE  # 684


def bb_sc_interaction_param(bb_sc_table_path, pair_table_path) -> Tuple[np.ndarray, Dict[str, int]]:
    """Build the `(n_bb_triplet, n_bead, 684)` interaction table for `cg_bb_sc` and the residue-to-triplet
    index map, checking that `bead_order` and single-table width match `pair_table_path` and the engine."""
    beads, _ = bead_order(pair_table_path)
    with h5py.File(str(bb_sc_table_path), "r") as h5:
        bb_beads = [x.decode("ascii") for x in h5["bead_order"][:]]
        if bb_beads != beads:
            raise ValueError("%s bead_order does not match %s" % (bb_sc_table_path, pair_table_path))
        residues = [x.decode("ascii") for x in h5["residue_order"][:]]
        triplets = h5["residue_bb_triplets"][:]
        base = h5["table"][:]
        corr = h5["correction"][:] if "correction" in h5 else np.zeros_like(base)
        if corr.shape != base.shape:
            raise ValueError("%s correction shape %s does not match table shape %s"
                             % (bb_sc_table_path, corr.shape, base.shape))
        table = (base.astype("f8") + corr.astype("f8")).astype("f4")
        if table.shape[2] != N_PARAM_BB_SINGLE:
            raise ValueError("%s table is %d wide, engine expects %d"
                             % (bb_sc_table_path, table.shape[2], N_PARAM_BB_SINGLE))

    # Deduplicate (h=0, h=0.5, h=1) BB-type triplets so interaction_param stays compact (3 classes for canonical AA)
    unique_triplets: List[Tuple[int, int, int]] = []
    res_to_triplet: Dict[str, int] = {}
    for res, trip in zip(residues, triplets):
        key = (int(trip[0]), int(trip[1]), int(trip[2]))
        if key not in unique_triplets:
            unique_triplets.append(key)
        res_to_triplet[res] = unique_triplets.index(key)

    n_trip = len(unique_triplets)
    n_bead = len(beads)
    param = np.zeros((n_trip, n_bead, N_PARAM_BB_TRIPLET), dtype="f4")
    for ti, (b0, b1, b2) in enumerate(unique_triplets):
        param[ti, :, 0:N_PARAM_BB_SINGLE] = table[b0]
        param[ti, :, N_PARAM_BB_SINGLE:2 * N_PARAM_BB_SINGLE] = table[b1]
        param[ti, :, 2 * N_PARAM_BB_SINGLE:3 * N_PARAM_BB_SINGLE] = table[b2]
    return param, res_to_triplet
