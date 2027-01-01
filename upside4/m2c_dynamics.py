#!/usr/bin/env python
"""M2c Check 4: short dynamics with the carbonyl O integrated, against the placed O it replaces.

Four arms of the same proteins, at both timesteps in use (`upside3.md` 7.5): ff3.0 with the O placed from
N, CA and C at every evaluation, ff3.0 with `--integrated-o`, and the same pair for CG-DM at the one
temperature its tables mean. Each run starts from the native and is measured for what the integrated O puts
at risk: how far the O wanders from the placement, whether the H-bond it feeds still reports the same count
and energy, whether the thermostat still reaches kT on the three new degrees of freedom per residue, and
whether any bond leaves its spring.

    python m2c_dynamics.py build  <work> <domain_dir> <code> [<code> ...]
    python m2c_dynamics.py run    <work> --dt 0.015 [--duration 2000] [--seed 1]
    python m2c_dynamics.py report <work>
"""

import argparse
import json
import os
import subprocess as sp
import sys
from pathlib import Path

import numpy as np
import tables as tb

UPSIDE_HOME = Path(os.environ["UPSIDE_HOME"])
sys.path.insert(0, str(UPSIDE_HOME / "py"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import run_upside as ru                                                      # noqa: E402
import upside_engine as ue                                                   # noqa: E402
from cg_dm_config import cg_dm_config, cg_dm_temperature_up, reference_config  # noqa: E402

FF = "ff_3.0"
T_PANEL = 0.8                      # the native panel's production temperature (ff3_selection/panel.py)
FRAME_INTERVAL = 5.
O_BOND_LENGTH = 1.24               # infer_H_O's C=O bond (py/upside_config.py)
TMSCORE_DIR = os.environ.get("TMSCORE_DIR", str(UPSIDE_HOME / "runs/m2c_work/scoring"))

# (arm, the config writer, the carbonyl O integrated, the temperature the arm runs at)
ARMS = [("ff30_placed",     reference_config, False, T_PANEL),
        ("ff30_integrated", reference_config, True,  T_PANEL),
        ("cgdm_placed",     cg_dm_config,     False, None),
        ("cgdm_integrated", cg_dm_config,     True,  None)]


def arm_temperature(arm):
    for name, _, _, temperature in ARMS:
        if name == arm:
            return T_PANEL if temperature is not None else cg_dm_temperature_up(FF)
    raise KeyError(arm)


def build(work, domain_dir, codes):
    work, domain_dir = Path(work), Path(domain_dir)
    (work / "configs").mkdir(parents=True, exist_ok=True)
    for code in codes:
        base = domain_dir / code
        for arm, write, integrated_o, _ in ARMS:
            out = work / "configs" / ("%s.%s.up" % (code, arm))
            write(base.with_suffix(".fasta"), out, initial_structure=base.with_suffix(".initial.npy"),
                  force_field=FF, integrated_o=integrated_o)
            print(out)


def run(work, dt, duration, seed):
    work = Path(work)
    out_dir = work / ("dt%g" % dt)
    out_dir.mkdir(parents=True, exist_ok=True)
    for config in sorted((work / "configs").glob("*.up")):
        arm = config.name[:-3].split(".")[-1]
        run_path = out_dir / config.name
        run_path.write_bytes(config.read_bytes())
        job = ru.run_upside("", [str(run_path)], duration, FRAME_INTERVAL, time_step=dt, seed=seed,
                            temperature=arm_temperature(arm), log_level="detailed")
        if job.wait():
            raise SystemExit("%s failed; see %s.output" % (run_path.name, run_path))
        with tb.open_file(str(run_path)) as t:
            if "output" not in t.root:
                raise SystemExit("%s wrote no output; see %s.output" % (run_path.name, run_path))
            print("%-40s %d frames" % (run_path.name, len(t.root.output.time)))


def placement(x):
    """infer_H_O's carbonyl O of every residue but each chain's last, from the four-atom frames."""
    n_res = x.shape[1]//4
    N, CA, C = x[:, 0::4], x[:, 1::4], x[:, 2::4]
    unit = lambda v: v/np.linalg.norm(v, axis=-1, keepdims=True)
    return C[:, :-1] - O_BOND_LENGTH*unit(unit(CA[:, :-1]-C[:, :-1]) + unit(N[:, 1:]-C[:, :-1]))


def measure(run_path, reference, t_equil):
    sys.path.insert(0, TMSCORE_DIR)
    from tmscore import tm_score

    with tb.open_file(str(run_path)) as t:
        o = t.root.output
        keep = o.time[:] >= t_equil
        x = o.pos[keep, 0]
        kinetic, temperature = o.kinetic[keep, 0], o.temperature[keep, 0]
        bad = (int(o.rotamer_bad_solves_cumulative[-1, 0])
               if "rotamer_bad_solves_cumulative" in o else -1)
        n_res = len(t.root.input.sequence[:])
        stride = t.root.input.pos.shape[0]//n_res
        site_node = ("infer_H_read_O" if "infer_H_read_O" in t.root.input.potential else "infer_H_O")
        n_donor = t.root.input.potential._f_get_child(site_node).donors.id.shape[0]

    out = {"frames": int(len(x)), "finite": bool(np.isfinite(x).all()), "bad_solves": bad,
           "ke_over_1p5kt": [float(np.min(kinetic/(1.5*temperature))),
                             float(np.mean(kinetic/(1.5*temperature))),
                             float(np.max(kinetic/(1.5*temperature)))]}
    if not out["finite"]:
        return out

    N, CA, C = x[:, 0::stride], x[:, 1::stride], x[:, 2::stride]
    cn = np.linalg.norm(N[:, 1:]-C[:, :-1], axis=-1)
    out["C-N"] = [float(cn.min()), float(cn.max())]
    if stride == 4:
        O = x[:, 3::4]
        co = np.linalg.norm(O-C, axis=-1)
        out["C=O"] = [float(co.min()), float(co.max())]
        d = O[:, :-1] - placement(x)
        along = (d*(O[:, :-1]-C[:, :-1])/np.linalg.norm(O[:, :-1]-C[:, :-1], axis=-1, keepdims=True)).sum(-1)
        out["O_spread_rms"] = float(np.sqrt((d**2).sum(-1).mean()))
        out["O_spread_along_bond_rms"] = float(np.sqrt((along**2).mean()))
        out["O_spread_across_bond_rms"] = float(np.sqrt(((d**2).sum(-1) - along**2).mean()))

    engine = ue.Upside(str(run_path))
    hb, hb_energy = [], []
    for frame in x:
        engine.energy(frame.astype("f4"))
        hb.append(engine.get_output("protein_hbond")[:n_donor, 6].sum())
        hb_energy.append(float(engine.get_output("hbond_energy")[0, 0]))
    del engine
    out["hbonds"] = float(np.mean(hb))
    out["hbond_energy"] = float(np.mean(hb_energy))

    ca = CA - CA.mean(1, keepdims=True)
    out["Rg"] = float(np.sqrt((ca**2).sum(-1).mean(1)).mean())
    out["TM"] = float(np.mean([tm_score(f, reference, step=2) for f in CA[::2]]))
    return out


def report(work, domain_dir, t_equil):
    work = Path(work)
    rows = {}
    for out_dir in sorted(work.glob("dt*")):
        for run_path in sorted(out_dir.glob("*.up")):
            code, arm = run_path.name[:-3].split(".")
            reference = np.load(Path(domain_dir) / (code + ".initial.npy")).reshape(-1, 3, 3)[:, 1]
            rows[(out_dir.name, code, arm)] = measure(run_path, reference, t_equil)
            print("%-8s %-10s %-16s %s" % (out_dir.name, code, arm, json.dumps(rows[(out_dir.name, code, arm)])))
    with open(work / "report.json", "w") as f:
        json.dump({"|".join(k): v for k, v in rows.items()}, f, indent=1)

    keys = ["TM", "Rg", "hbonds", "hbond_energy", "C-N", "C=O", "O_spread_rms",
            "O_spread_along_bond_rms", "O_spread_across_bond_rms", "ke_over_1p5kt", "bad_solves", "finite"]
    print()
    print("%-8s %-10s %-16s %s" % ("dt", "domain", "arm", "  ".join(keys)))
    for (d, code, arm), v in sorted(rows.items()):
        cells = []
        for k in keys:
            x = v.get(k)
            if x is None: cells.append("-")
            elif isinstance(x, list): cells.append("/".join("%.3f" % y for y in x))
            elif isinstance(x, bool): cells.append(str(x))
            elif isinstance(x, int): cells.append(str(x))
            else: cells.append("%.3f" % x)
        print("%-8s %-10s %-16s %s" % (d, code, arm, "  ".join(cells)))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", required=True)
    b = sub.add_parser("build");  b.add_argument("work"); b.add_argument("domain_dir"); b.add_argument("codes", nargs="+")
    r = sub.add_parser("run");    r.add_argument("work"); r.add_argument("--dt", type=float, required=True)
    r.add_argument("--duration", type=float, default=2000.); r.add_argument("--seed", type=int, default=1)
    s = sub.add_parser("report"); s.add_argument("work"); s.add_argument("domain_dir")
    s.add_argument("--t-equil", type=float, default=500.)
    a = p.parse_args()
    if a.command == "build":  build(a.work, a.domain_dir, a.codes)
    if a.command == "run":    run(a.work, a.dt, a.duration, a.seed)
    if a.command == "report": report(a.work, a.domain_dir, a.t_equil)


if __name__ == "__main__":
    main()
