#!/usr/bin/env python
"""Stage A training & FF-alignment diagnostic report (`upside4.md` 3 Pillar 2).

Reads a `train_stage_a.py` output directory (`history.json` + `final_tables/{sidechain_pair,bb_sc,stage_a}.h5`)
and reports:
1. Per-step learning curve (`gap`, `rmsd`, `KE/1.5kT`, `CNmax`, `bad_solves`, `||dV_pair||`, `||dV_sa||`).
2. Quantitative FF-alignment breakdown (`||dE_theta||` by group and residue-pair chemistry class:
   salt-bridge, like-charge, aromatic, hydrophobic, polar, plus top-10 residue pairs, top-5 BB-SC,
   D1 burial-pairing, D2 density-pair, and D3 per-type H-bond offsets).
3. Optional SciencePlots summary figure (`--plot-out`, run under `/Users/yinhan/.virtualenvs/matplotlib/bin/python`).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import h5py
import numpy as np

POS_CHARGED = {"ARG", "LYS"}
NEG_CHARGED = {"ASP", "GLU"}
AROMATIC = {"PHE", "TYR", "TRP", "HIS"}
HYDROPHOBIC = {"ILE", "LEU", "VAL", "MET", "CYS", "ALA"}


def classify_pair(ra: str, rb: str) -> str:
    s = {ra, rb}
    if (ra in POS_CHARGED and rb in NEG_CHARGED) or (rb in POS_CHARGED and ra in NEG_CHARGED):
        return "salt_bridge"
    if (ra in POS_CHARGED and rb in POS_CHARGED) or (ra in NEG_CHARGED and rb in NEG_CHARGED):
        return "like_charge"
    if ra in AROMATIC and rb in AROMATIC:
        return "aromatic"
    if ra in HYDROPHOBIC and rb in HYDROPHOBIC:
        return "hydrophobic"
    if s & (POS_CHARGED | NEG_CHARGED):
        return "charged_other"
    return "polar_mixed"


def analyze_correction_tables(tables_dir: Path) -> Dict[str, object]:
    """Summarize learned `/correction` and Stage A many-body amplitudes from `tables_dir`."""
    tables_dir = Path(tables_dir)
    pair_h5 = tables_dir / "sidechain_pair.h5"
    bb_h5 = tables_dir / "bb_sc.h5"
    sa_h5 = tables_dir / "stage_a.h5"

    res_pair_sq: Dict[Tuple[str, str], float] = {}
    group_stats: Dict[str, Dict[str, float]] = {}

    with h5py.File(str(pair_h5), "r") as h5:
        residues = [x.decode("ascii") for x in h5["residue_order"][:]]
        beads = [x.decode("ascii") for x in h5["bead_order"][:]]

        # Long-range residue pairs
        lp = h5["long/residue_pair"][:]
        lc = h5["long/correction"][:].astype(np.float64)
        group_stats["long"] = dict(l2=float(np.linalg.norm(lc)), max_abs=float(np.abs(lc).max()))
        for (i, j), row in zip(lp, lc):
            ra, rb = sorted((residues[int(i)], residues[int(j)]))
            res_pair_sq[(ra, rb)] = res_pair_sq.get((ra, rb), 0.0) + float(np.dot(row, row))

        # Short-range F0b and F4b bead pairs aggregated to residue pairs
        for form in ("f0b", "f4b"):
            bp = h5[f"short/{form}/bead_pair"][:]
            bc = h5[f"short/{form}/correction"][:].astype(np.float64)
            group_stats[f"short/{form}"] = dict(l2=float(np.linalg.norm(bc)), max_abs=float(np.abs(bc).max()))
            for (i, j), row in zip(bp, bc):
                ra, rb = sorted((beads[int(i)][:3], beads[int(j)][:3]))
                res_pair_sq[(ra, rb)] = res_pair_sq.get((ra, rb), 0.0) + float(np.dot(row, row))

    # Class-wise RMS and L2 across residue pairs
    by_class_vals: Dict[str, List[float]] = {}
    ranked_pairs = []
    for (ra, rb), sq in res_pair_sq.items():
        norm = float(np.sqrt(sq))
        cls = classify_pair(ra, rb)
        by_class_vals.setdefault(cls, []).append(norm)
        ranked_pairs.append((norm, f"{ra}-{rb}", cls))
    ranked_pairs.sort(reverse=True)
    class_summary = {
        cls: dict(
            count=len(vals),
            mean_l2=float(np.mean(vals)),
            max_l2=float(np.max(vals)),
            total_l2=float(np.sqrt(np.sum(np.square(vals)))),
        )
        for cls, vals in sorted(by_class_vals.items())
    }

    # BB-SC corrections
    bb_ranked = []
    if bb_h5.exists():
        with h5py.File(str(bb_h5), "r") as h5:
            bb_types = [x.decode("ascii") for x in h5["bb_type_order"][:]]
            sc_beads = [x.decode("ascii") for x in h5["bead_order"][:]]
            bc = h5["correction"][:].astype(np.float64)
            group_stats["bb_sc"] = dict(l2=float(np.linalg.norm(bc)), max_abs=float(np.abs(bc).max()))
            for bi, bname in enumerate(bb_types):
                by_res: Dict[str, float] = {}
                for si, sname in enumerate(sc_beads):
                    r = sname[:3]
                    by_res[r] = by_res.get(r, 0.0) + float(np.dot(bc[bi, si], bc[bi, si]))
                for r, sq in by_res.items():
                    bb_ranked.append((float(np.sqrt(sq)), f"{bname}-{r}"))
            bb_ranked.sort(reverse=True)

    # Stage A many-body terms
    d3_shifts = {}
    if sa_h5.exists():
        with h5py.File(str(sa_h5), "r") as h5:
            for key, path in (
                ("burial", "burial/coeff"),
                ("d1_bb", "d1_bb/coeff"),
                ("d2_density", "d2_density/correction"),
                ("d3_hbond", "d3_hbond/offsets"),
            ):
                arr = h5[path][:].astype(np.float64)
                group_stats[key] = dict(l2=float(np.linalg.norm(arr)), max_abs=float(np.abs(arr).max()))
            rt = [x.decode("ascii") for x in h5["d3_hbond/class_restype"][:]]
            off = h5["d3_hbond/offsets"][:].astype(np.float64)
            for name, row in zip(rt, off):
                if np.linalg.norm(row) > 1e-6:
                    d3_shifts[name] = [float(x) for x in row]

    return dict(
        group_stats=group_stats,
        class_summary=class_summary,
        top_res_pairs=ranked_pairs[:10],
        top_bb_sc=bb_ranked[:5],
        d3_hbond_shifts=d3_shifts,
    )


def format_report(run_dir: Path, tables_dir: Optional[Path] = None) -> str:
    run_dir = Path(run_dir)
    hist_path = run_dir / "history.json"
    tdir = Path(tables_dir) if tables_dir is not None else (run_dir / "final_tables")
    lines = [f"=== Stage A Report: {run_dir} ==="]

    if hist_path.exists():
        history = json.loads(hist_path.read_text())
        lines.append("\nStep trajectory:")
        lines.append("step |   gap   | rmsd(A) |  KE/1.5kT   | CNmax | bad | ||dV_pair|| | ||dV_sa||")
        for rec in history:
            m = rec["metrics"]
            d = rec["diag"]
            lines.append(
                f"{rec['step']:4d} | {m['mean_e_gap']:+7.2f} | {m['mean_rmsd_free']:7.2f} | "
                f"{m['ke_range'][0]:.3f}-{m['ke_range'][1]:.3f} | {m['max_cn']:5.2f} | "
                f"{m['bad_solves']:3d} | {d['pair']['l2_total']:11.4f} | {d['stage_a']['l2_total']:9.4f}"
            )

    if tdir.exists():
        rep = analyze_correction_tables(tdir)
        lines.append("\nGroup correction norms (||dE_theta||):")
        for grp, st in rep["group_stats"].items():
            lines.append(f"  {grp:12s}: L2={st['l2']:.4f}  max|c|={st['max_abs']:.4f}")
        lines.append("\nResidue-pair correction by chemistry class (FF-alignment diagnostic):")
        for cls, st in rep["class_summary"].items():
            lines.append(
                f"  {cls:14s} (n={st['count']:3d}): mean_L2={st['mean_l2']:.4f}  "
                f"max_L2={st['max_l2']:.4f}  total_L2={st['total_l2']:.4f}"
            )
        lines.append("\nTop 10 residue-pair corrections:")
        for norm, pair, cls in rep["top_res_pairs"]:
            lines.append(f"  {pair:8s} [{cls:13s}]: L2={norm:.4f}")
        if rep["top_bb_sc"]:
            lines.append("\nTop 5 BB-SC corrections:")
            for norm, pair in rep["top_bb_sc"]:
                lines.append(f"  {pair:10s}: L2={norm:.4f}")

    return "\n".join(lines)


def plot_learning_curve(run_dir: Path, plot_out: Path) -> None:
    """Plot Stage A training trajectory with SciencePlots (`science`, `no-latex`, `nature`, basic colours)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import scienceplots  # noqa: F401

    plt.style.use(["science", "no-latex", "nature"])
    history = json.loads((Path(run_dir) / "history.json").read_text())
    steps = [r["step"] for r in history]
    rmsd = [r["metrics"]["mean_rmsd_free"] for r in history]
    gap = [r["metrics"]["mean_e_gap"] for r in history]
    dv_pair = [r["diag"]["pair"]["l2_total"] for r in history]
    dv_sa = [r["diag"]["stage_a"]["l2_total"] for r in history]

    fig, axes = plt.subplots(1, 3, figsize=(9.0, 2.7))
    axes[0].plot(steps, rmsd, "-o", color="blue", markersize=3)
    axes[0].set_xlabel("Training step")
    axes[0].set_ylabel("Mean free CA-RMSD (A)")

    axes[1].plot(steps, gap, "-o", color="black", markersize=3)
    axes[1].axhline(0.0, linestyle="--", color="gray", linewidth=0.8)
    axes[1].set_xlabel("Training step")
    axes[1].set_ylabel("E_native - E_free (E_up)")

    axes[2].plot(steps, dv_pair, "-o", color="red", markersize=3, label="pair")
    axes[2].plot(steps, dv_sa, "-s", color="blue", markersize=3, label="Stage A")
    axes[2].set_xlabel("Training step")
    axes[2].set_ylabel("Correction L2 norm")
    axes[2].legend(frameon=False)

    fig.tight_layout()
    plot_out = Path(plot_out)
    plot_out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(plot_out, dpi=300)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run_dir", type=Path)
    p.add_argument("--tables-dir", type=Path, default=None)
    p.add_argument("--plot-out", type=Path, default=None)
    args = p.parse_args()
    print(format_report(args.run_dir, args.tables_dir))
    if args.plot_out is not None:
        plot_learning_curve(args.run_dir, args.plot_out)


if __name__ == "__main__":
    main()
