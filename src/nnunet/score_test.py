#!/usr/bin/env python3
"""Score compact test predictions (predict_compact.py outputs) of several models against the test lesion labels.

Expects   <set_dir>/test.csv, <set_dir>/labels/<ID>.nii.gz   (prepare_test.py)
          <pred_dir>/<model folder>/<ID>.nii.gz               (binary lesion masks, lesion = 1)
Per-case metrics are eval_val.score_case (Dice, 26-connected lesions, components < --min-lesion-cm3 ignored),
identical to the val scoring. Size groups come from the CSV's "largest diameter (cm)" column.

Writes into <pred_dir>:
    per_case__<model>.csv
    results.csv      one row per model: Dice (mean [95% bootstrap CI], median, by size group and cohort),
                     detection, false-positive lesions per scan, paired bootstrap of mean Dice vs --reference
Usage:
    python score_test.py --set_dir nnUNetv2/test_set/pancreas_lesion \
        --pred_dir nnUNetv2/predictions/iid_test/seed0/pancreas_lesion --reference Dataset103
"""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from eval_val import score_case  # noqa: E402

SIZES = [("<1 cm", 0, 1), ("1-2 cm", 1, 2), ("2-5 cm", 2, 5), (">=5 cm", 5, 1e9)]
INPUTS = {"1": "CT -> lesion (2-class softmax)",
          "4": "CT -> lesion (2-class softmax); real x5 + teacher pseudo-labels",
          "2": "CT -> organ+lesion; region-based sigmoid (TotalSegmentator organ label)",
          "3": "CT -> organ+lesion; 3-class softmax (TotalSegmentator organ label)",
          "5": "CT -> organ+lesion; 3-class softmax; real x5 + teacher (3x3) pseudo-labels (organ+lesion)",
          "6": "CT -> organ+lesion; 3-class softmax; real x6 + teacher (3x3) pseudo-labels on pancreas_all (1,146)",
          "7": "CT -> organ+lesion; 3-class softmax; real x7 + teacher (3x3) pseudo-labels on pancreas_all, 239 solid x2 (report-chosen)",
          "8": "CT -> organ+lesion; 3-class softmax; real x5 + teacher (3x3) pseudo-labels, lesions wiped on scans without a reported lesion",
          "9": "CT -> organ+lesion; 3-class softmax; real repeated to ~20% + teacher (3x3) pseudo-labels, only report-matched lesions kept"}
B = 10000


def boot_ci(x, rng):
    idx = rng.integers(0, len(x), (B, len(x)))
    m = x[idx].mean(1)
    return np.percentile(m, 2.5), np.percentile(m, 97.5)


def paired(x, y, rng):
    """mean(x - y) [95% CI], two-sided bootstrap p (paired over cases)."""
    diff = np.asarray(x, float) - np.asarray(y, float)
    m = diff[rng.integers(0, len(diff), (B, len(diff)))].mean(1)
    p = min(1.0, 2 * min((m <= 0).mean(), (m >= 0).mean()))
    return f"{diff.mean():+.3f} [{np.percentile(m, 2.5):+.3f}, {np.percentile(m, 97.5):+.3f}], p={p:.4f}"


def summarise(per_case, meta, ref, rng):
    """ref: {ID: per-case row} of the reference model (None for the reference itself)."""
    les = [r for r in per_case if meta[r["BDMAP ID"]]["label"] != "healthy"]
    hea = [r for r in per_case if meta[r["BDMAP ID"]]["label"] == "healthy"]
    s = {}
    if les:
        d = np.array([r["dice"] for r in les], float)
        lo, hi = boot_ci(d, rng)
        s[f"mean Dice, lesion scans (n={len(les)})"] = f"{d.mean():.3f} [{lo:.3f}, {hi:.3f}]"
        s["median Dice"] = f"{np.median(d):.3f}"
        for name, a, b in SIZES:
            g = [r["dice"] for r in les if a <= float(meta[r["BDMAP ID"]]["largest diameter (cm)"]) < b]
            s[f"mean Dice, {name} (n={len(g)})"] = f"{np.mean(g):.3f}" if g else "nan"
        for c in sorted({meta[r["BDMAP ID"]]["cohort"] for r in les}):
            g = [r["dice"] for r in les if meta[r["BDMAP ID"]]["cohort"] == c]
            s[f"mean Dice, {c} (n={len(g)})"] = f"{np.mean(g):.3f}"
        s["lesion scans detected (overlap)"] = f"{sum(r['gt_lesions_found'] > 0 for r in les)}/{len(les)}"
        s["individual lesions found"] = (f"{sum(r['gt_lesions_found'] for r in les)}/"
                                         f"{sum(r['gt_lesions'] for r in les)}")
    if hea:
        clean = np.array([r["pred_lesions"] == 0 for r in hea], float)
        lo, hi = boot_ci(clean, rng)
        s[f"healthy scans with no predicted lesion (n={len(hea)})"] = \
            f"{int(clean.sum())}/{len(hea)} = {clean.mean():.1%} [{lo:.1%}, {hi:.1%}]"
        for c in sorted({meta[r["BDMAP ID"]]["cohort"] for r in hea}):
            g = [r["pred_lesions"] == 0 for r in hea if meta[r["BDMAP ID"]]["cohort"] == c]
            s[f"healthy clean, {c}"] = f"{sum(g)}/{len(g)}"
        fp = np.array([r["false_pos_lesions"] for r in hea], float)
        lo, hi = boot_ci(fp, rng)
        s["FP lesions per healthy scan"] = f"{fp.mean():.2f} [{lo:.2f}, {hi:.2f}]"
        s["max FP lesions on one healthy scan"] = f"{int(fp.max())}"
        vol = np.array([r["pred_cm3"] for r in hea], float)
        s["predicted lesion cm3 per healthy scan, mean / median of FP scans"] = \
            f"{vol.mean():.2f} / {np.median(vol[vol > 0]) if (vol > 0).any() else 0:.2f}"
    s["false-positive lesions per scan"] = f"{np.mean([r['false_pos_lesions'] for r in per_case]):.2f}"
    if ref is not None:
        if les:
            s["mean Dice diff vs reference [95% CI], p"] = paired(
                [r["dice"] for r in les], [ref[r["BDMAP ID"]]["dice"] for r in les], rng)
        if hea:
            s["healthy-clean rate diff vs reference [95% CI], p"] = paired(
                [r["pred_lesions"] == 0 for r in hea], [ref[r["BDMAP ID"]]["pred_lesions"] == 0 for r in hea], rng)
            s["FP lesions per healthy scan diff vs reference [95% CI], p"] = paired(
                [r["false_pos_lesions"] for r in hea], [ref[r["BDMAP ID"]]["false_pos_lesions"] for r in hea], rng)
    return s


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--set_dir", type=Path, required=True)
    ap.add_argument("--pred_dir", type=Path, required=True)
    ap.add_argument("--reference", default="Dataset103", help="model folder prefix for the paired comparison")
    ap.add_argument("--reference2", help="also write results_vs<ID>.csv against this model (e.g. Dataset513)")
    ap.add_argument("--min-lesion-cm3", type=float, default=0.1)
    args = ap.parse_args()
    rows = list(csv.DictReader(open(args.set_dir / "test.csv")))
    meta = {r["BDMAP ID"]: r for r in rows}

    per = {}
    for mdir in sorted(p for p in args.pred_dir.glob("Dataset*") if p.is_dir()):
        missing = [i for i in meta if not (mdir / f"{i}.nii.gz").exists()]
        if missing:
            print(f"skip {mdir.name}: {len(missing)} predictions missing", flush=True)
            continue
        pc = [{"BDMAP ID": i, "label": meta[i]["label"], "cohort": meta[i]["cohort"],
               "largest diameter (cm)": meta[i]["largest diameter (cm)"],
               **score_case(mdir / f"{i}.nii.gz", args.set_dir / "labels" / f"{i}.nii.gz", args.min_lesion_cm3, 1)}
              for i in meta]
        with open(args.pred_dir / f"per_case__{mdir.name}.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(pc[0]))
            w.writeheader()
            w.writerows(pc)
        per[mdir.name] = pc
        print(f"scored {mdir.name}", flush=True)

    refs = [(args.reference, "results.csv")]
    if args.reference2:
        refs.append((args.reference2, f"results_vs{args.reference2[len('Dataset'):]}.csv"))
    for reference, name in refs:
        ref_name = next((m for m in per if m.startswith(reference)), None)
        ref = {r["BDMAP ID"]: r for r in per[ref_name]} if ref_name else None
        out = []
        for m, pc in per.items():
            rng = np.random.default_rng(0)
            s = summarise(pc, meta, None if m == ref_name else ref, rng)
            out.append({"model": m, "input": INPUTS.get(m[len("Dataset")], "?"), **s})
            print(m, s, flush=True)
        if out:
            keys = list(dict.fromkeys(k for o in out for k in o))
            with open(args.pred_dir / name, "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=keys, restval="")
                w.writeheader()
                w.writerows(out)
            print(f"wrote {args.pred_dir / name} (reference: {ref_name})")


if __name__ == "__main__":
    main()
