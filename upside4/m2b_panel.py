#!/usr/bin/env python
"""M2b: what the CG-DM reference force field is worth at zero correction, on the ff3.0 release panels.

Upside 4's energy is `E_CG_ref(x) + dE_theta(x)`, and this evaluation sets `dE_theta = 0`, so what it
measures is the physical base alone. The panels are the two the ff3.0 release was judged on, taken
unchanged from `/project/trsosnic/yinhan/ff3_selection`: 44 CATH domains from Charron et al. (50 to 75
residues) and 89 mdCATH domains (57 to 242). Each run starts from the domain's native structure, heats
from 5% of the production temperature to it between t = 96 and t = 400 exactly as `panel.py` does, and is
scored against that same native structure, so the number is native stability, not de novo folding.

Two settings depart from ff3.0's panel. Both are deliberate and both are reported beside the result.

* The temperature is dry MARTINI's own 303.15 K, which is 0.9420 T_up on ff3.0's calibration, where the
  panel ran at 0.8 T_up. A potential of mean force is the free energy only at the temperature it was
  integrated at, so the CG-DM tables have one physically meaningful temperature and it is not the panel's.
* The trajectories are 20,000 tu where the panel ran 10,000, and the scorer takes a window, so the panel's
  own window (2,000 to 10,000) is read as ff3.0's was and the second half says whether the structures are
  still moving.

    python m2b_panel.py configs <domain_dir> <config_dir> [--domain-file f]
    python m2b_panel.py run     <config_dir> <run_dir> --seed 1 [--duration 20000] [--device gpu]
    python m2b_panel.py score   <domain_dir> <run_dir> <out.json> [--t-equil 2000] [--t-max inf]
    python m2b_panel.py report  <out.json> [<out.json> ...] [--meta <csv>]
    python m2b_panel.py compare <a.json> <b.json> [--meta <csv>]
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import shutil
import subprocess
import sys
from multiprocessing import Pool
from pathlib import Path
from time import time

import numpy as np
import tables as tb

UPSIDE_HOME = Path(os.environ["UPSIDE_HOME"])
sys.path.insert(0, str(UPSIDE_HOME / "py"))
sys.path.insert(0, str(UPSIDE_HOME))

from upside4.cg_dm_config import cg_dm_config, cg_dm_temperature_up       # noqa: E402

# ff3.0's panel protocol (ff3_selection/panel.py), which these runs keep except where the docstring says
SEEDS = (1, 2, 3, 4)
FRAME_INTERVAL = 10.
T_EQUIL = 2000.
MC_INTERVAL = 5.
ANNEAL_FACTOR = 20.
ANNEAL_START = 96.
ANNEAL_END = 400.
TIME_STEP = 0.015
SIM_TIME = 20000.
TRIM = 10          # end residues dropped from each terminus before the RMSD (panel_rmsd.py, rmsd_mdcath.py)
TM_STRIDE = 10     # frames kept for the TM-score (tm_panel.py)

# the validated TM-score of the ff3.0 benchmark, which tm_panel.py scores the released force field with
TMSCORE_DIR = os.environ.get("TMSCORE_DIR", "/beagle3/trsosnic/yinhan/ff3_benchmark/scoring")


def domains_of(domain_dir: Path) -> list:
    return sorted(os.path.basename(f)[: -len(".native.npz")]
                  for f in glob.glob(str(Path(domain_dir) / "*.native.npz")))


def read_domain_list(domain_dir, domain_file, domains):
    if domains:
        return list(domains)
    if domain_file:
        return [line.split()[0] for line in open(domain_file) if line.strip()]
    return domains_of(domain_dir)


# ---------------------------------------------------------------------------
# configs: one CG-DM config per domain, written on a CPU
# ---------------------------------------------------------------------------
def write_configs(domain_dir: Path, config_dir: Path, codes, force_field: str, pair_table,
                  bb_sc_table=None, integrated_o: bool = False) -> None:
    config_dir.mkdir(parents=True, exist_ok=True)
    apr = 4 if integrated_o else 3
    for code in codes:
        base = Path(domain_dir) / code
        cg_dm_config(base.with_suffix(".fasta"), config_dir / (code + ".up"),
                     initial_structure=base.with_suffix(".initial.npy"),
                     force_field=force_field, pair_table=pair_table,
                     bb_sc_table=bb_sc_table, integrated_o=integrated_o)
        with tb.open_file(str(config_dir / (code + ".up"))) as t:
            n_atom = t.root.input.pos.shape[0]
        print("%-10s %4d residues" % (code, n_atom // apr), flush=True)
    print("%d configs in %s" % (len(codes), config_dir), flush=True)


# ---------------------------------------------------------------------------
# run: one upside process over every domain of the batch, all at one seed
# ---------------------------------------------------------------------------
def run_batch(config_dir: Path, run_dir: Path, codes, seed: int, duration: float, time_step: float,
              temperature: float, device: str, log_level: str) -> None:
    run_dir.mkdir(parents=True, exist_ok=True)
    outputs = []
    for code in codes:
        output = run_dir / ("%s.s%d.up" % (code, seed))
        shutil.copyfile(config_dir / (code + ".up"), output)
        outputs.append(str(output))

    args = [str(UPSIDE_HOME / "obj/upside"),
            "--duration", "%f" % duration,
            "--frame-interval", "%f" % FRAME_INTERVAL,
            "--temperature", "%f" % (temperature / ANNEAL_FACTOR),
            "--anneal-factor", "%f" % ANNEAL_FACTOR,
            "--anneal-start", "%f" % ANNEAL_START,
            "--anneal-end", "%f" % ANNEAL_END,
            "--monte-carlo-interval", "%f" % MC_INTERVAL,
            "--time-step", "%f" % time_step,
            "--seed", str(seed),
            "--log-level", log_level]
    if device == "gpu":
        args.append("--gpu")
    args += outputs

    log = run_dir / ("batch.s%d.log" % seed)
    print("%d systems, seed %d, %g tu at dt %g, T %.4f T_up -> %s"
          % (len(codes), seed, duration, time_step, temperature, log), flush=True)
    start = time()
    with open(log, "w") as handle:
        done = subprocess.run(args, stdout=handle, stderr=subprocess.STDOUT)
    seconds = time() - start
    steps = duration / time_step
    print("seed %d: exit %d in %.0f s (%.0f steps, %.0f steps/s over %d systems)"
          % (seed, done.returncode, seconds, steps, steps / seconds, len(codes)), flush=True)
    if done.returncode:
        raise RuntimeError("upside failed on seed %d; see %s" % (seed, log))


# ---------------------------------------------------------------------------
# score: TM-score, CA-RMSD, radius of gyration and health, on a CPU
# ---------------------------------------------------------------------------
def kabsch_rmsd(frames: np.ndarray, reference: np.ndarray) -> np.ndarray:
    """Per-frame CA-RMSD after optimal superposition, as panel_rmsd.py computes it."""
    r = reference - reference.mean(0)
    out = []
    for x in frames:
        x = x - x.mean(0)
        u, s, vt = np.linalg.svd(x.T @ r)
        s[-1] *= np.sign(np.linalg.det(u @ vt))
        out.append(np.sqrt(max((x ** 2).sum() + (r ** 2).sum() - 2 * s.sum(), 0.) / len(r)))
    return np.array(out)


def radius_of_gyration(ca: np.ndarray) -> np.ndarray:
    centred = ca - ca.mean(axis=1, keepdims=True)
    return np.sqrt((centred ** 2).sum(axis=-1).mean(axis=-1))


def score_run(job):
    """Every observable of one finished run, over the frames of the scoring window."""
    sys.path.insert(0, TMSCORE_DIR)
    from tmscore import tm_score

    domain_dir, run_dir, code, seed, t_equil, t_max = job
    path = Path(run_dir) / ("%s.s%d.up" % (code, seed))
    reference = np.load(Path(domain_dir) / (code + ".initial.npy")).reshape(-1, 3, 3)[:, 1]
    with tb.open_file(str(path)) as h:
        out = h.root.output
        time_ = out.time[:]
        pos = out.pos[:, 0]
        potential = out.potential[:, 0]
        kinetic = out.kinetic[:, 0]
        thermostat = out.temperature[:, 0]
        bad_solves = int(out.rotamer_bad_solves_cumulative[-1, 0]) \
            if "rotamer_bad_solves_cumulative" in out else -1

    alive = np.isfinite(pos).all(axis=(1, 2)) & np.isfinite(potential)
    first_nonfinite = -1 if alive.all() else int(np.argmin(alive))
    window = (time_ >= t_equil) & (time_ <= t_max) & alive
    if not window.any():
        raise RuntimeError("%s has no finite frame in [%g, %g]" % (path, t_equil, t_max))

    apr = pos.shape[1] // len(reference)
    if apr not in (3, 4) or pos.shape[1] != apr * len(reference):
        raise RuntimeError("%s has %d atoms for %d native residues" % (path, pos.shape[1], len(reference)))
    ca = pos.reshape(len(pos), -1, apr, 3)[:, :, 1]
    keep = np.flatnonzero(window)
    tm = np.array([tm_score(x, reference, step=2) for x in ca[keep[::TM_STRIDE]]])
    rmsd = kabsch_rmsd(ca[keep][:, TRIM:-TRIM].astype(float), reference[TRIM:-TRIM])
    rg = radius_of_gyration(ca[keep])
    # the logger already divides the kinetic energy by the degrees of freedom, so equipartition is 1.5 kT
    ke = kinetic[window] / (1.5 * thermostat[window])
    c_to_n = np.linalg.norm(pos[alive][:, 2:-apr:apr] - pos[alive][:, apr::apr], axis=-1)

    return (code, seed, dict(
        n_res=int(ca.shape[1]), frames=int(len(time_)), window_frames=int(window.sum()),
        finite=bool(alive.all()), first_nonfinite=first_nonfinite, bad_solves=bad_solves,
        tm_mean=float(tm.mean()), tm_frac_gt_05=float((tm > 0.5).mean()), tm_last=float(tm[-1]),
        rmsd_mean=float(rmsd.mean()), rmsd_last=float(rmsd[-1]),
        rg_mean=float(rg.mean()), rg_native=float(radius_of_gyration(reference[None])[0]),
        ke_min=float(ke.min()), ke_max=float(ke.max()), ke_mean=float(ke.mean()),
        cn_max=float(c_to_n.max()), potential_mean=float(potential[window].mean())))


def score(domain_dir: Path, run_dir: Path, out_path: Path, codes, seeds, t_equil: float, t_max: float,
          processes: int) -> None:
    jobs = [(str(domain_dir), str(run_dir), code, seed, t_equil, t_max) for code in codes for seed in seeds]
    with Pool(processes) as pool:
        results = list(pool.imap_unordered(score_run, jobs))

    runs = {}
    for code, seed, value in results:
        runs.setdefault(code, {})[str(seed)] = value
    per_domain = {}
    for code, by_seed in runs.items():
        values = [by_seed[str(s)] for s in seeds]
        per_domain[code] = dict(
            n_res=values[0]["n_res"],
            tm_mean=float(np.mean([v["tm_mean"] for v in values])),
            tm_frac_gt_05=float(np.mean([v["tm_frac_gt_05"] for v in values])),
            rmsd_mean=float(np.mean([v["rmsd_mean"] for v in values])),
            rg_ratio=float(np.mean([v["rg_mean"] / v["rg_native"] for v in values])),
            ke_mean=float(np.mean([v["ke_mean"] for v in values])),
            ke_min=float(min(v["ke_min"] for v in values)),
            ke_max=float(max(v["ke_max"] for v in values)),
            cn_max=float(max(v["cn_max"] for v in values)),
            bad_solves=(-1 if any(v["bad_solves"] < 0 for v in values)
                        else int(sum(v["bad_solves"] for v in values))),
            finite=all(v["finite"] for v in values))
    payload = dict(run_dir=str(run_dir), domain_dir=str(domain_dir), t_equil=t_equil, t_max=t_max,
                   seeds=list(seeds), trim=TRIM, tm_stride=TM_STRIDE, per_domain=per_domain, runs=runs)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=1, sort_keys=True))
    print("%d domains x %d seeds -> %s" % (len(per_domain), len(seeds), out_path), flush=True)
    summarize(payload, None)


# ---------------------------------------------------------------------------
# report
# ---------------------------------------------------------------------------
def load_meta(path):
    import csv
    if not path:
        return {}
    return {row["domain"]: row for row in csv.DictReader(open(path))}


def stratify(codes, meta):
    """The strata the report is broken down by: fold class, length bin and composition."""
    groups = []
    if meta and all(c in meta for c in codes):
        for name in ("helix", "beta", "mixed", "other"):
            groups.append((name, [c for c in codes if meta[c].get("stratum") == name]))
        for lo, hi in ((50, 100), (101, 150), (151, 250)):
            groups.append(("%d-%d residues" % (lo, hi),
                           [c for c in codes if lo <= int(meta[c]["n_res"]) <= hi]))
        for key, label in (("charged_pct", "charged"), ("hydrophobic_pct", "hydrophobic")):
            if key in next(iter(meta.values())):
                values = {c: float(meta[c][key]) for c in codes}
                cut = float(np.median(list(values.values())))
                groups.append(("%s below %.0f%%" % (label, cut), [c for c in codes if values[c] < cut]))
                groups.append(("%s above %.0f%%" % (label, cut), [c for c in codes if values[c] >= cut]))
    return [("all", list(codes))] + [(name, sel) for name, sel in groups if len(sel) >= 3]


def compare(first, second, meta_path, label):
    """Paired per-domain difference between two scorings, as `tm_panel.py` reports one."""
    from scipy import stats

    a, b = first["per_domain"], second["per_domain"]
    codes = sorted(set(a) & set(b))
    meta = load_meta(meta_path)
    rng = np.random.default_rng(0)
    print("%s, paired over %d domains (values first/second, difference and its 95%% bootstrap interval, "
          "Wilcoxon p)" % (label, len(codes)))
    for name, selection in stratify(codes, meta):
        out = ["%-22s n %3d" % (name, len(selection))]
        for key, fmt in (("tm_mean", "%.3f"), ("rmsd_mean", "%.2f"), ("rg_ratio", "%.3f")):
            x = np.array([a[c][key] for c in selection])
            y = np.array([b[c][key] for c in selection])
            d = x - y
            boot = np.array([d[rng.integers(0, len(d), len(d))].mean() for _ in range(10000)])
            p_value = stats.wilcoxon(x, y).pvalue if np.any(d != 0) else 1.
            out.append(("%s " + fmt + "/" + fmt + " " + fmt.replace("%", "%+") + " [" + fmt.replace("%", "%+")
                        + ", " + fmt.replace("%", "%+") + "] p %.1g")
                       % (key, x.mean(), y.mean(), d.mean(),
                          np.percentile(boot, 2.5), np.percentile(boot, 97.5), p_value))
        print(" | ".join(out))


def summarize(payload, meta_path):
    per = payload["per_domain"]
    meta = load_meta(meta_path)
    codes = sorted(per)
    print("window t %g to %g, %d seeds pooled, %d end residues trimmed for the RMSD"
          % (payload["t_equil"], payload["t_max"], len(payload["seeds"]), payload["trim"]))
    for name, sel in stratify(codes, meta):
        tm = np.array([per[c]["tm_mean"] for c in sel])
        frac = np.array([per[c]["tm_frac_gt_05"] for c in sel])
        rmsd = np.array([per[c]["rmsd_mean"] for c in sel])
        rg = np.array([per[c]["rg_ratio"] for c in sel])
        print("%-22s n %3d | mean TM %.3f (median %.3f) | TM > 0.5 %.3f | RMSD median %.2f mean %.2f A "
              "| Rg/Rg_native %.3f"
              % (name, len(sel), tm.mean(), np.median(tm), frac.mean(),
                 np.median(rmsd), rmsd.mean(), rg.mean()))
    ke = np.array([per[c]["ke_mean"] for c in codes])
    print("health: %d of %d domains finite in every seed | KE/1.5kT per domain %.3f-%.3f (mean %.3f), "
          "per frame %.3f-%.3f | CNmax %.2f A | bad solves %s"
          % (sum(per[c]["finite"] for c in codes), len(codes), ke.min(), ke.max(), ke.mean(),
             min(per[c]["ke_min"] for c in codes), max(per[c]["ke_max"] for c in codes),
             max(per[c]["cn_max"] for c in codes),
             "not logged (the run is below --log-level detailed)"
             if any(per[c]["bad_solves"] < 0 for c in codes)
             else sum(per[c]["bad_solves"] for c in codes)))


# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("configs")
    p.add_argument("domain_dir")
    p.add_argument("config_dir")
    p.add_argument("--domains", nargs="+")
    p.add_argument("--domain-file")
    p.add_argument("--force-field", default="ff_3.0")
    p.add_argument("--pair-table", default=None)
    p.add_argument("--bb-sc-table", default=None)
    p.add_argument("--integrated-o", action="store_true")

    p = sub.add_parser("run")
    p.add_argument("config_dir")
    p.add_argument("run_dir")
    p.add_argument("--seed", type=int, required=True)
    p.add_argument("--domains", nargs="+")
    p.add_argument("--domain-file")
    p.add_argument("--duration", type=float, default=SIM_TIME)
    p.add_argument("--time-step", type=float, default=TIME_STEP)
    p.add_argument("--temperature", type=float, default=None,
                   help="production temperature in T_up (default dry MARTINI's own)")
    p.add_argument("--device", default="gpu", choices=["cpu", "gpu"])
    p.add_argument("--log-level", default="detailed")
    p.add_argument("--force-field", default="ff_3.0")

    p = sub.add_parser("score")
    p.add_argument("domain_dir")
    p.add_argument("run_dir")
    p.add_argument("out")
    p.add_argument("--domains", nargs="+")
    p.add_argument("--domain-file")
    p.add_argument("--seeds", type=int, nargs="+", default=list(SEEDS))
    p.add_argument("--t-equil", type=float, default=T_EQUIL)
    p.add_argument("--t-max", type=float, default=float("inf"))
    p.add_argument("--processes", type=int, default=1)

    p = sub.add_parser("report")
    p.add_argument("json", nargs="+")
    p.add_argument("--meta", default=None)

    p = sub.add_parser("compare")
    p.add_argument("first")
    p.add_argument("second")
    p.add_argument("--meta", default=None)

    args = parser.parse_args()

    if args.command == "configs":
        codes = read_domain_list(args.domain_dir, args.domain_file, args.domains)
        write_configs(Path(args.domain_dir), Path(args.config_dir), codes, args.force_field,
                      args.pair_table, bb_sc_table=args.bb_sc_table, integrated_o=args.integrated_o)
    elif args.command == "run":
        codes = args.domains or ([line.split()[0] for line in open(args.domain_file) if line.strip()]
                                 if args.domain_file
                                 else sorted(f.stem for f in Path(args.config_dir).glob("*.up")))
        temperature = args.temperature if args.temperature else cg_dm_temperature_up(args.force_field)
        run_batch(Path(args.config_dir), Path(args.run_dir), codes, args.seed, args.duration,
                  args.time_step, temperature, args.device, args.log_level)
    elif args.command == "score":
        codes = read_domain_list(args.domain_dir, args.domain_file, args.domains)
        score(Path(args.domain_dir), Path(args.run_dir), Path(args.out), codes, args.seeds,
              args.t_equil, args.t_max, args.processes)
    elif args.command == "report":
        for path in args.json:
            payload = json.loads(Path(path).read_text())
            print("== %s" % path)
            summarize(payload, args.meta)
    elif args.command == "compare":
        compare(json.loads(Path(args.first).read_text()), json.loads(Path(args.second).read_text()),
                args.meta, "%s against %s" % (args.first, args.second))


if __name__ == "__main__":
    main()
