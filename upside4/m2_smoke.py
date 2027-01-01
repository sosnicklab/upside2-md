#!/usr/bin/env python
"""M2's two-protein end-to-end check, before any panel is spent on CG-DM.

For each protein and each force field it writes the config, runs short constant-temperature dynamics from
the native structure, and reads the observables that say whether the run is physical rather than merely
finished (`AGENTS.md`, "Purpose: Make The Result RIGHT"): every coordinate finite, `KE / 1.5NkT` near 1,
the largest peptide C-N bond, the radius of gyration, and the CA TM-score to the native structure. The
released force field runs beside CG-DM on the same proteins, seeds, temperature and time step, so a number
that looks wrong can be read against a run that is known to work.

It also answers the question `findings.md` 4.24 leaves open, which is whether real dynamics reaches the
belief-propagation underflow: on every saved frame it re-evaluates the CG-DM config and reads the solver's
own edge energies, which are `offset - log(probability)`, so a rotamer combination whose float32
probability has already underflowed to zero shows up there as an infinite energy. It reports how many
combinations that is, the largest spread still finite, and the closest approach of two side-chain beads.

    python upside4/m2_smoke.py <work directory> [--duration 200] [--device cpu gpu] [--protein chig ...]
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path
from time import time

import numpy as np
import tables as tb

UPSIDE_HOME = Path(os.environ["UPSIDE_HOME"])
sys.path.insert(0, str(UPSIDE_HOME / "py"))
sys.path.insert(0, str(UPSIDE_HOME))

import upside_engine as ue                                                   # noqa: E402
from upside4.cg_dm_config import cg_dm_config, cg_dm_temperature_up, reference_config   # noqa: E402

# the two proteins of the check and the structure each is built from, both already in the repository
PROTEINS = {
    "chig": UPSIDE_HOME / "example/01.GettingStarted/pdb/chig.pdb",
    "ubq": UPSIDE_HOME / "example/07.MoreRestraints/pdb/1UBQ.pdb",
}
NORMAL_EUP = 87.3      # where expf(-x) leaves the normal float32 range (findings 4.24)
ZERO_EUP = 103.3       # where it reaches zero, the subnormals spent


def prepare(pdb: Path, work: Path, name: str) -> dict:
    """The fasta, the native coordinates and the chain breaks, as `PDB_to_initial_structure.py` writes them."""
    base = work / name
    subprocess.run([sys.executable, str(UPSIDE_HOME / "py/PDB_to_initial_structure.py"),
                    str(pdb), str(base), "--allow-unexpected-chain-breaks", "--record-chain-breaks"],
                   check=True, stdout=subprocess.DEVNULL)
    breaks = base.with_suffix(".chain_breaks")
    return dict(fasta=base.with_suffix(".fasta"), initial=base.with_suffix(".initial.npy"),
                chain_breaks=breaks if breaks.exists() else "")


def simulate(config: Path, output: Path, duration: float, frame_interval: float, temperature: float,
             time_step: float, seed: int, gpu: bool) -> float:
    """Run one trajectory into its own copy of the config and return its wall time in seconds."""
    shutil.copyfile(config, output)
    args = [str(UPSIDE_HOME / "obj/upside"), "--duration", "%f" % duration,
            "--frame-interval", "%f" % frame_interval, "--temperature", "%f" % temperature,
            "--time-step", "%f" % time_step, "--seed", str(seed), "--log-level", "detailed", str(output)]
    if gpu:
        args.append("--gpu")
    start = time()
    done = subprocess.run(args, capture_output=True, text=True)
    if done.returncode:
        raise RuntimeError("upside failed on %s:\n%s\n%s" % (output, done.stdout[-4000:], done.stderr[-4000:]))
    return time() - start


def read_trajectory(output: Path, native: np.ndarray) -> dict:
    """The observables of one finished run.

    A run that blows up is read as far as it got: the observables come from its frames up to the first
    non-finite one, which the report names, so a failure is a measurement with a time attached rather than
    a crash in the reader.
    """
    with tb.open_file(str(output)) as t:
        pos = t.root.output.pos[:, 0]                    # (frame, atom, 3), one system
        potential = t.root.output.potential[:, 0]
        kinetic = t.root.output.kinetic[:, 0]
        temperature = float(t.root.output.temperature[-1, 0])
        bad_solves = int(t.root.output.rotamer_bad_solves_cumulative[-1, 0]) \
            if "rotamer_bad_solves_cumulative" in t.root.output else 0

    alive = np.isfinite(pos).all(axis=(1, 2)) & np.isfinite(potential)
    n_alive = int(np.argmin(alive)) if not alive.all() else pos.shape[0]
    if n_alive == 0:
        raise RuntimeError("%s is non-finite at its first frame" % output)
    pos, potential, kinetic = pos[:n_alive], potential[:n_alive], kinetic[:n_alive]

    ca = pos[:, 1::3]
    reference = native.reshape(-1, 3)[1::3]
    # the logger already divides by the degrees of freedom (main.cpp's compute_logged_kinetic_energy
    # returns 1.5/n_dof times the sum of p^2/m), so the equipartition ratio is against 1.5 kT alone
    ke_ratio = kinetic / (1.5 * temperature)
    # the peptide bond joins residue i's C (atom 3i+2) to residue i+1's N (atom 3i+3)
    c_to_n = np.linalg.norm(pos[:, 2:-1:3] - pos[:, 3::3], axis=-1)

    return dict(
        frames=n_alive,
        finite=bool(alive.all()),
        first_nonfinite=-1 if alive.all() else n_alive,
        potential_last=float(potential[-1]),
        bad_solves=bad_solves,
        ke_ratio_min=float(ke_ratio.min()),
        ke_ratio_max=float(ke_ratio.max()),
        cn_max=float(c_to_n.max()),
        rg_native=float(radius_of_gyration(reference[None])[0]),
        rg_last=float(radius_of_gyration(ca[-1:])[0]),
        rg_mean=float(radius_of_gyration(ca).mean()),
        tm_last=float(tm_score(ca[-1], reference)),
        tm_mean=float(np.mean([tm_score(frame, reference) for frame in ca])),
        pos=pos,
    )


def radius_of_gyration(ca: np.ndarray) -> np.ndarray:
    centred = ca - ca.mean(axis=1, keepdims=True)
    return np.sqrt((centred ** 2).sum(axis=-1).mean(axis=-1))


def tm_score(model: np.ndarray, reference: np.ndarray) -> float:
    """CA TM-score after Kabsch superposition, Zhang and Skolnick 2004's `d0(L)`."""
    length = reference.shape[0]
    d0 = max(0.5, 1.24 * (max(length, 16) - 15) ** (1.0 / 3.0) - 1.8)
    x = model - model.mean(axis=0)
    y = reference - reference.mean(axis=0)
    u, _, vt = np.linalg.svd(x.T @ y)
    d = np.sign(np.linalg.det(u @ vt))
    rotation = u @ np.diag([1.0, 1.0, d]) @ vt
    distance = np.linalg.norm(x @ rotation - y, axis=-1)
    return float(np.mean(1.0 / (1.0 + (distance / d0) ** 2)))


def solver_range(config: Path, pos: np.ndarray) -> dict:
    """How close the solver came to underflowing, over every saved frame.

    `edge_energy` is the rotamer-pair energy of every edge in a dense `(node, node, 6, 6)` block with zero
    where an edge or a rotamer does not exist, so the spread is taken over the rotamers each residue has.
    """
    engine = ue.Upside(str(config))
    with tb.open_file(str(config)) as t:
        pair = t.root.input.potential.cg_pair_short.pair_interaction
        identifier, residue = pair.id[:], pair.sequence_id[:]

    # the solver numbers its nodes by rotamer count, every 1-rotamer residue then every 3 then every 6,
    # each group in the order its elements appear (`node_starts` in src/rotamer.cpp)
    count_of = dict()
    for one, where in zip(identifier, residue):
        count_of[int(where)] = (int(one) >> 4) & 15      # the id packs the count and the rotamer, 4 bits each
    order = sorted(count_of, key=lambda where: (count_of[where], list(residue).index(where)))
    count = np.array([count_of[where] for where in order], dtype=int)
    n_node = int(engine.get_value_by_name((1,), "cg_pair_short", "n_node")[0])
    if count.size != n_node:
        raise RuntimeError("the config has %d residues with beads but the solver reports %d nodes"
                           % (count.size, n_node))
    rotamer = np.arange(6)
    exists = rotamer[None, :] < count[:, None]           # (n_node, 6)
    both = exists[:, None, :, None] & exists[None, :, None, :]

    worst_spread, worst_frame, nonfinite = 0.0, -1, 0
    worst_zero, worst_zero_frame, frames_with_zero = 0, -1, 0
    worst_killed, worst_killed_fraction, residues_losing_one = (0, 0, -1), 0.0, 0
    closest = np.inf
    for frame, x in enumerate(pos):
        value = float(engine.energy(np.ascontiguousarray(x, dtype="f4")))
        if not np.isfinite(value):
            nonfinite += 1
        edge = engine.get_value_by_name((n_node, n_node, 6, 6), "cg_pair_short", "edge_energy")
        present = np.any(edge, axis=(2, 3)) & ~np.eye(n_node, dtype=bool)
        real = both & present[:, :, None, None]
        # the solver stores `offset - log(probability)`, so a combination whose float32 probability has
        # underflowed to zero appears here as an infinite energy: those are the entries findings 4.24 is about
        zero = real & ~np.isfinite(edge)
        n_zero = int(zero.sum()) // 2                    # the log writes each edge in both orders
        if n_zero:
            frames_with_zero += 1
        if n_zero > worst_zero:
            worst_zero, worst_zero_frame = n_zero, frame
        finite = real & np.isfinite(edge)
        spread = (np.where(finite, edge, -np.inf).max(axis=(2, 3))
                  - np.where(finite, edge, np.inf).min(axis=(2, 3)))
        spread = np.where(finite.any(axis=(2, 3)), spread, 0.0)
        if spread.max() > worst_spread:
            worst_spread, worst_frame = float(spread.max()), frame

        # how close a residue came to losing every rotamer, which is the NaN itself rather than its
        # precondition: a partner whose whole row against one rotamer is zero kills that rotamer whatever
        # its own belief, and a residue all of whose rotamers are killed, by the same partner or by
        # different ones, has a belief of zero in every entry for the solver to normalize
        kills = (~np.isfinite(edge) | ~both).all(axis=3) & present[:, :, None] & exists[:, None, :]
        killed = (kills.any(axis=1) & exists).sum(axis=1)
        if (killed / np.maximum(count, 1)).max() > worst_killed_fraction:
            worst_killed_fraction = float((killed / np.maximum(count, 1)).max())
            node = int(np.argmax(killed / np.maximum(count, 1)))
            worst_killed = (int(killed[node]), int(count[node]), frame)
        residues_losing_one += int((killed > 0).sum())
        # the closest two beads of different residues, which is what drives the spread
        bead = engine.get_output("placement_fixed_point_vector_vector")[:, :3]
        separation = np.linalg.norm(bead[:, None] - bead[None, :], axis=-1)
        separation[residue[:, None] == residue[None, :]] = np.inf
        closest = min(closest, float(separation.min()))
    return dict(worst_spread=worst_spread, worst_frame=worst_frame, nonfinite=nonfinite,
                closest_bead_pair=closest, worst_zero=worst_zero, worst_zero_frame=worst_zero_frame,
                frames_with_zero=frames_with_zero, worst_killed=worst_killed,
                residues_losing_one=residues_losing_one, n_node=n_node)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("work")
    parser.add_argument("--protein", nargs="+", default=sorted(PROTEINS), choices=sorted(PROTEINS))
    parser.add_argument("--duration", type=float, default=200.0, help="simulation time in tu (default 200)")
    parser.add_argument("--frame-interval", type=float, default=10.0)
    parser.add_argument("--time-step", type=float, default=0.015, help="the 44-domain panel's 0.015 tu")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--force-field", default="ff_3.0")
    parser.add_argument("--device", nargs="+", default=["cpu"], choices=["cpu", "gpu"],
                        help="which engine integrates; a GPU node runs the gpu arm alone (AGENTS.md)")
    parser.add_argument("--only", default=None, choices=["cgdm", "reference"])
    args = parser.parse_args()

    work = Path(args.work)
    work.mkdir(parents=True, exist_ok=True)
    temperature = cg_dm_temperature_up(args.force_field)
    print("T = %.4f T_up (%g K, dry MARTINI's own), dt = %g tu, %g tu, seed %d\n"
          % (temperature, 303.15, args.time_step, args.duration, args.seed), flush=True)

    arms = [("cgdm", cg_dm_config), ("reference", reference_config)]
    if args.only:
        arms = [arm for arm in arms if arm[0] == args.only]

    for name in args.protein:
        inputs = prepare(PROTEINS[name], work, name)
        native = np.load(inputs["initial"])
        for arm, write in arms:
            config = work / ("%s_%s.up" % (name, arm))
            write(inputs["fasta"], config, initial_structure=inputs["initial"],
                  chain_break_from_file=inputs["chain_breaks"], force_field=args.force_field)
            for device in args.device:
                output = work / ("%s_%s_%s.run.up" % (name, arm, device))
                seconds = simulate(config, output, args.duration, args.frame_interval, temperature,
                                   args.time_step, args.seed, device == "gpu")
                read = read_trajectory(output, native)
                print("%-5s %-9s %-3s  %4d frames in %5.1f s | %s | KE/1.5kT %.3f-%.3f | "
                      "CNmax %.2f A | Rg %.1f A (native %.1f) | TM %.3f (mean %.3f) | E %.1f | "
                      "bad solves %d"
                      % (name, arm, device, read["frames"], seconds,
                         "finite" if read["finite"] else "NON-FINITE from frame %d" % read["first_nonfinite"],
                         read["ke_ratio_min"], read["ke_ratio_max"],
                         read["cn_max"], read["rg_last"], read["rg_native"], read["tm_last"],
                         read["tm_mean"], read["potential_last"], read["bad_solves"]), flush=True)
                if arm == "cgdm":
                    # the census is of the frames, so it reads whichever engine produced them
                    solver = solver_range(config, read["pos"])
                    print("%-5s %-9s      solver: largest finite within-edge spread %.1f E_up (frame %d; "
                          "normals end at %.1f, float32 reaches zero at %.1f), %d zero-probability "
                          "combinations at worst (frame %d, on %d of %d frames), closest two beads %.2f A, "
                          "non-finite frames %d"
                          % (name, arm, solver["worst_spread"], solver["worst_frame"], NORMAL_EUP, ZERO_EUP,
                             solver["worst_zero"], solver["worst_zero_frame"], solver["frames_with_zero"],
                             read["frames"], solver["closest_bead_pair"], solver["nonfinite"]), flush=True)
                    print("%-5s %-9s      margin to NaN: the worst residue lost %d of its %d rotamers "
                          "(frame %d); a residue lost at least one on %d of the %d residue-frames"
                          % (name, arm, solver["worst_killed"][0], solver["worst_killed"][1],
                             solver["worst_killed"][2], solver["residues_losing_one"],
                             solver["n_node"] * read["frames"]), flush=True)


if __name__ == "__main__":
    main()
