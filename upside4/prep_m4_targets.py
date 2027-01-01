#!/usr/bin/env python
"""M4 experimental dataset preparation with strict holdout guards (`upside4.md` 3 Pillar 3, `upside3.md` 8.2/8.4/8.6).

Converts experimental CSVs / PED IDP ensembles into the exact JSON format consumed by
`upside4/train_stage_a.py` (`--idr-targets`, `--dg-targets`, `--hdx-targets`), enforcing:
1. **`I1` (`B0` IDR holdout guard):** excludes any sequence sharing 6-mer overlap (`>= 0.15` containment)
   with the 14-sequence `B0` IDR test panel (`alpha-synuclein`, `ACTR`, `A1-LCD`, `tau`, `p27`, `Hst5`,
   `Ash1`, `PTMA`, `CoRNID`, `PNt`).
2. **`H5` (Peng + Ferrari HDX-NMR holdout guard):** refuses Peng's 6 denaturant/HDX proteins and Ferrari's
   11 HDX-NMR domains from entering any training `hdx_targets.json` unless `for_eval_only=True`.
3. **`N3` (Tsuboyama / Rocklin `dG_fold` converter):** converts `kcal/mol` to `E_up` using the force field's
   own `T_ref_K.dat` via `py/upside_units.py::energy_conversion_kj_per_eup`.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "py"))
from upside_units import energy_conversion_kj_per_eup  # noqa: E402

KCAL_TO_KJ = 4.184

# Canonical 14-sequence B0 IDR holdout panel anchors (`upside3.md` 8.4)
B0_HOLDOUT_SEQS: Dict[str, str] = {
    "alpha_synuclein": "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA",
    "ACTR": "GTQNRPLLRNSLDDLVGPPSNLEGQSDERALLDQLHTLLSNTDATGLEEIDRALGIPELVNQGQALEPKQ",
    "A1_LCD": "GSMASASSSQRGRSGSGNFGGGRGGGFGGNDNFGRGGNFSGRGGFGGSRGGGGYGGSGDGYNGFGNDGSNFGGGGSYNDFGNYNNQSSNFGPMKGGNFGGRSSGPYGGGGQYFAKPRNQGGYGGSSSSSSYGSGRRF",
    "tau_2N4R": "MAEPRQEFEVMEDHAGTYGLGDRKDQGGYTMHQDQEGDTDAGLKESPLQTPTEDGSEEPGSETSDAKSTPTAEDVTAPLVDEGAPGKQAAAQPHTEIPEGTTAEEAGIGDTPSLEDEAAGHVTQARMVSKSKDGTGSDDKKAKGADGKTKIATPRGAAPPGQKGQANATRIPAKTPPAPKTPPSSGEPPKSGDRSGYSSPGSPGTPGSRSRTPSLPTPPTREPKKVAVVRTPPKSPSSAKSRLQTAPVPMPDLKNVKSKIGSTENLKHQPGGGKVQIINKKLDLSNVQSKCGSKDNIKHVPGGGSVQIVYKPVDLSKVTSKCGSLGNIHHKPGGGQVEVKSEKLDFKDRVQSKIGSLDNITHVPGGGNKKIETHKLTFRENAKAKTDHGAEIVYKSPVVSGDTSPRHLSNVSSTGSIDMVDSPQLATLADEVSASLAKQGL",
    "p27_WT": "MSNVRVSNGSPSLERMDARQAEHPKPSACRNLFGPVDHEELTRDLEKHCRDMEEASQRKWNFDFQNHKPLEGKYEWQEVEKGSLPEFYYRPPRPPKGACKVPAQESQDVSGSRPAAPLIGAPANSEDTHLVDPKTDPSDSQTGLAEQCAGIRKRPATDDSSTQNKRANRTEENVSDGSPNAGSVEQTPKKPGLRRRQT",
    "Hst5": "DSHAKRHHGYKRKFHEKHHSHRGY",
    "Ash1": "GASASSSPSPSTPTKSGKMRSRSSSPVRPKAYTPSPRSPNYHRFALDSPPQSPRRSSNSSITKKGSRRSSGSSPTRHTTRVCV",
    "PTMA": "MSDAAVDTSSEITTKDLKEKKEVVEEAENGRDAPANGNAENEENGEQEADNEVDEEEEEGGEEEEEEEEGDGEEEDGDEDEEAESATGKRAAEDDEDDDVDTKKQKTDEDD",
    "CoRNID": "MGSDRRSRSRSRDRRRSRSRDRRRSRSRSRDRRR",
    "PNt": "MRLPLLRTVLWAAFLGSPLRGGSSLRHV",
}

# Strictly held-out HDX-NMR benchmarks (`upside4.md` 3 Pillar 3 H5)
HDX_HOLDOUT_DOMAINS: Set[str] = {
    # Peng et al. + expanded denaturant panel
    "ubq", "ehee", "heeh", "ubq_l50e", "lambda_ya", "tth_rnaseh",
    # Ferrari et al. 11 HDX-NMR holdouts
    "eehee0642", "eehee0871", "eehee0871m",
    "hhh0012", "hhh0062", "hhh0518", "hhh0518m", "hhh0557",
    "lysm0873", "lysm1380", "lysm3314",
}


def _kmer_set(seq: str, k: int = 6) -> Set[str]:
    s = seq.strip().upper()
    return {s[i : i + k] for i in range(max(0, len(s) - k + 1))}


def match_b0_holdout(seq: str, k: int = 6, threshold: float = 0.15) -> Optional[Tuple[str, float]]:
    """Return `(holdout_name, containment)` if `seq` overlaps any B0 IDR holdout above `threshold`, else None."""
    ks = _kmer_set(seq, k=k)
    if not ks:
        return None
    best_name, best_score = None, 0.0
    for name, ref in B0_HOLDOUT_SEQS.items():
        kr = _kmer_set(ref, k=k)
        if not kr:
            continue
        inter = len(ks & kr)
        score = inter / float(min(len(ks), len(kr)))
        if score > best_score:
            best_name, best_score = name, score
    if best_name is not None and best_score >= threshold:
        return best_name, best_score
    return None


def export_ped_idr_targets(
    ped_pt_path: Path,
    out_dir: Path,
    *,
    sigma_rg: float = 1.0,
    min_len: int = 30,
    max_len: int = 160,
    exclude_b0: bool = True,
) -> Dict[str, object]:
    """Export PED IDP ensembles (`.pt` dict) into `.fasta`, `.initial.npy`, and `idr_targets.json`,
    excluding any sequence matching the 14-sequence `B0` holdout panel."""
    import torch

    out_dir = Path(out_dir)
    dom_dir = out_dir / "domains"
    dom_dir.mkdir(parents=True, exist_ok=True)
    raw = torch.load(str(ped_pt_path), map_location="cpu", weights_only=False)

    kept: Dict[str, dict] = {}
    excluded: List[Dict[str, object]] = []
    for name, entry in sorted(raw.items()):
        seq = str(entry["seq"]).strip().upper()
        if not (min_len <= len(seq) <= max_len):
            excluded.append(dict(name=name, reason=f"length {len(seq)} outside [{min_len},{max_len}]"))
            continue
        if exclude_b0:
            hit = match_b0_holdout(seq)
            if hit is not None:
                excluded.append(dict(name=name, reason=f"B0 holdout match {hit[0]} ({hit[1]:.2f})"))
                continue
        coords = np.asarray(entry["coords"], dtype=np.float32)
        if coords.ndim == 4:
            ca = coords[:, :, 1, :]
            frame0 = coords[0].reshape(-1, 3)
        else:
            ca = coords[:, 1::3, :]
            frame0 = coords[0]
        centered = ca - ca.mean(axis=1, keepdims=True)
        rg_rms = float(np.sqrt(np.mean(np.sum(centered * centered, axis=-1))))
        rg_mean = float(np.mean(np.sqrt(np.mean(np.sum(centered * centered, axis=-1), axis=-1))))

        (dom_dir / f"{name}.fasta").write_text(f">{name}\n{seq}\n")
        np.save(dom_dir / f"{name}.initial.npy", frame0.astype("f4"))
        kept[name] = dict(
            rg_exp=round(rg_mean, 4),
            rg_rms=round(rg_rms, 4),
            sigma_rg=float(sigma_rg),
            length=len(seq),
            n_frames=int(len(coords)),
        )

    out_json = out_dir / "idr_targets.json"
    out_json.write_text(json.dumps(kept, indent=2))
    return dict(out_json=str(out_json), n_kept=len(kept), n_excluded=len(excluded), excluded=excluded)


def export_hdx_csv_targets(
    csv_paths: Sequence[Path],
    seq_lengths: Dict[str, int],
    out_json: Path,
    ff_dir: Path,
    *,
    sigma_kcal: float = 0.5,
    for_eval_only: bool = False,
) -> Dict[str, dict]:
    """Convert `residue,dG_kcal_mol[,source]` HDX CSVs into `train_stage_a.py` `--hdx-targets` JSON.

    Refuses any domain in `HDX_HOLDOUT_DOMAINS` unless `for_eval_only=True`.
    """
    e_conv = energy_conversion_kj_per_eup(Path(ff_dir))
    kcal_to_eup = KCAL_TO_KJ / e_conv
    out: Dict[str, dict] = {}

    for p in csv_paths:
        p = Path(p)
        dom = p.stem.replace("_experiment", "")
        if (not for_eval_only) and (dom.lower() in HDX_HOLDOUT_DOMAINS):
            raise ValueError(
                f"refusing to put held-out HDX benchmark {dom!r} into a training target file "
                f"(pass for_eval_only=True for evaluation)"
            )
        if dom not in seq_lengths:
            raise KeyError(f"missing sequence length for HDX domain {dom!r}")
        L = int(seq_lengths[dom])
        dg_arr = np.zeros(L, dtype=np.float64)
        sig_arr = np.full(L, float(sigma_kcal) * kcal_to_eup, dtype=np.float64)
        mask = np.zeros(L, dtype=bool)
        with open(p, "r", newline="") as f:
            for row in csv.DictReader(f):
                res_1based = int(row["residue"])
                idx = res_1based - 1
                if 0 <= idx < L:
                    dg_arr[idx] = float(row["dG_kcal_mol"]) * kcal_to_eup
                    mask[idx] = True
        out[dom] = dict(
            dg_op_exp=[round(float(x), 5) for x in dg_arr],
            sigma_dg=[round(float(x), 5) for x in sig_arr],
            site_mask=[bool(x) for x in mask],
            n_sites=int(mask.sum()),
            kcal_to_eup=round(kcal_to_eup, 6),
        )

    out_json = Path(out_json)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(out, indent=2))
    return out


def export_dg_csv_targets(
    csv_path: Path,
    out_json: Path,
    ff_dir: Path,
    *,
    default_sigma_kcal: float = 0.5,
    holdout_names: Iterable[str] = (),
) -> Dict[str, dict]:
    """Convert a `domain,dG_kcal_mol[,sigma_kcal_mol]` stability CSV into `--dg-targets` JSON."""
    e_conv = energy_conversion_kj_per_eup(Path(ff_dir))
    kcal_to_eup = KCAL_TO_KJ / e_conv
    holdouts = {h.strip().lower() for h in holdout_names}
    out: Dict[str, dict] = {}
    with open(csv_path, "r", newline="") as f:
        for row in csv.DictReader(f):
            dom = row["domain"].strip()
            if dom.lower() in holdouts:
                continue
            dg = float(row["dG_kcal_mol"]) * kcal_to_eup
            sig = float(row.get("sigma_kcal_mol") or default_sigma_kcal) * kcal_to_eup
            out[dom] = dict(dg_exp=round(dg, 5), sigma_dg=round(sig, 5))
    out_json = Path(out_json)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(out, indent=2))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ped-pt", type=Path, required=True)
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--sigma-rg", type=float, default=1.0)
    args = p.parse_args()
    res = export_ped_idr_targets(args.ped_pt, args.out_dir, sigma_rg=args.sigma_rg)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
