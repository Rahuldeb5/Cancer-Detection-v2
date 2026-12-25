#!/usr/bin/env python3
"""Score compact val predictions (predict_compact.py outputs) of several models against the val lesion labels.

Expects   <pred_root>/<organ>/<model folder>/<ID>.nii.gz   (binary lesion masks, lesion = 1)
          <root>/val_set/<organ>/labels/<ID>.nii.gz         (binary GT lesion, RAS canonical, same grid)
Metrics are the same as eval_val.py (score_case / summarise: Dice, detection, false positives; 26-connected
lesions, components < --min-lesion-cm3 ignored).

Writes
    <pred_root>/<organ>/per_case__<model folder>.csv
    <pred_root>/<organ>/comparison.csv
    <pred_root>/val_results_seed<seed>.csv      one row per (organ, model)

Usage:
    python score_val.py --root nnUNetv2 --csv nnUNetv2/val_set/iid_train_val.csv --seed 0
"""
import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from eval_val import score_case, summarise  # noqa: E402


INPUTS = {"1": "CT -> lesion (2-class softmax)",
          "4": "CT -> lesion (2-class softmax); real x5 + teacher pseudo-labels",
          "2": "CT -> organ+lesion; region-based sigmoid (TotalSegmentator organ label)",
          "3": "CT -> organ+lesion; 3-class softmax (TotalSegmentator organ label)",
          "5": "CT -> organ+lesion; 3-class softmax; real x5 + teacher (3x3) pseudo-labels (organ+lesion)",
          "6": "CT -> organ+lesion; 3-class softmax; real x6 + teacher (3x3) pseudo-labels on pancreas_all (1,146)",
          "7": "CT -> organ+lesion; 3-class softmax; real x7 + teacher (3x3) pseudo-labels on pancreas_all, 239 solid x2 (report-chosen)",
          "8": "CT -> organ+lesion; 3-class softmax; real x5 + teacher (3x3) pseudo-labels, lesions wiped on scans without a reported lesion",
          "9": "CT -> organ+lesion; 3-class softmax; real repeated to ~20% + teacher (3x3) pseudo-labels, only report-matched lesions kept"}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--csv", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--min-lesion-cm3", type=float, default=0.1)
    args = ap.parse_args()
    pred_root = args.root / "predictions" / args.csv.stem / f"seed{args.seed}"
    all_rows = list(csv.DictReader(open(args.csv)))
    summary = []
    for organ in ["kidney", "liver", "pancreas"]:
        rows = [r for r in all_rows if r["organ"] == organ]
        labels = args.root / "val_set" / organ / "labels"
        table = {}
        for mdir in sorted(p for p in (pred_root / organ).glob("Dataset*") if p.is_dir()):
            missing = [r["BDMAP ID"] for r in rows if not (mdir / f"{r['BDMAP ID']}.nii.gz").exists()]
            if missing:
                print(f"skip {mdir.name}: {len(missing)} predictions missing", flush=True)
                continue
            per_case = [{"BDMAP ID": r["BDMAP ID"], "label": r["label"],
                         **score_case(mdir / f"{r['BDMAP ID']}.nii.gz", labels / f"{r['BDMAP ID']}.nii.gz",
                                      args.min_lesion_cm3, 1)} for r in rows]
            with open(pred_root / organ / f"per_case__{mdir.name}.csv", "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(per_case[0]))
                w.writeheader()
                w.writerows(per_case)
            table[mdir.name] = summarise(per_case)
            summary.append({"organ": organ, "model": mdir.name,
                            "input": INPUTS.get(mdir.name[len("Dataset")], "?"),
                            **table[mdir.name]})
            print(organ, mdir.name, table[mdir.name], flush=True)
        if table:
            metrics = list(next(iter(table.values())))
            with open(pred_root / organ / "comparison.csv", "w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["metric", *table])
                w.writerows([m, *(table[t][m] for t in table)] for m in metrics)
    if summary:
        out = pred_root / f"val_results_seed{args.seed}.csv"
        with open(out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(summary[0]))
            w.writeheader()
            w.writerows(summary)
        print(f"wrote {out}")


if __name__ == "__main__":
    main()
