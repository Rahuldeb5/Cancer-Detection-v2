#!/usr/bin/env python3
"""Organ Dice of 3-class models (background / organ / lesion) against the AbdomenAtlas expert organ masks.

Prediction: <model dir>/<ID>_seg.nii.gz (predict_compact --save_seg; full 0/1/2 label map); predicted organ = label >= 1
            (organ incl. lesion, matching how the training organ label was built: organ U lesion).
Ground truth: <set_dir>/organ_labels/<ID>.nii.gz (prepare_organ_labels.py: expert organ mask U GT lesion).
Scans are grouped by whether <set_dir>/labels/<ID>.nii.gz (GT lesion) is non-empty.

Usage:
    python score_organ.py --set_dir nnUNetv2/test_set/pancreas_lesion --out results.csv \
        --model 303=<dir> --model 503=<dir> [--reference 303]
Writes --out (one row per model) and per_case__<name>.csv next to it.
"""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import nibabel as nib
import numpy as np

B = 10000


def one(args):
    pred_path, gt_path, les_path = args
    gt_img = nib.load(gt_path)
    gt = np.asanyarray(gt_img.dataobj) > 0
    pred = np.asanyarray(nib.load(pred_path).dataobj) >= 1
    assert pred.shape == gt.shape, (pred_path, pred.shape, gt.shape)
    vox = float(np.prod(gt_img.header.get_zooms()[:3])) / 1000
    inter, g, p = int((gt & pred).sum()), int(gt.sum()), int(pred.sum())
    has_les = bool(np.asanyarray(nib.load(les_path).dataobj).any())
    return {"dice": 2 * inter / (g + p) if g + p else float("nan"), "gt_cm3": round(g * vox, 2),
            "pred_cm3": round(p * vox, 2), "has_lesion": has_les}


def ci(x, rng):
    m = x[rng.integers(0, len(x), (B, len(x)))].mean(1)
    return np.percentile(m, 2.5), np.percentile(m, 97.5)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--set_dir", type=Path, required=True)
    ap.add_argument("--model", action="append", required=True, help="name=prediction dir")
    ap.add_argument("--reference", help="model name for the paired comparison")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("-j", type=int, default=4)
    args = ap.parse_args()
    ids = sorted(p.name[: -len(".nii.gz")] for p in (args.set_dir / "organ_labels").glob("*.nii.gz"))
    per = {}
    for spec in args.model:
        name, d = spec.split("=", 1)
        d = Path(d)
        jobs = [(d / f"{i}_seg.nii.gz", args.set_dir / "organ_labels" / f"{i}.nii.gz",
                 args.set_dir / "labels" / f"{i}.nii.gz") for i in ids]
        with ProcessPoolExecutor(args.j) as ex:
            rows = [{"BDMAP ID": i, **r} for i, r in zip(ids, ex.map(one, jobs))]
        per[name] = rows
        with open(args.out.parent / f"per_case__organ__{name}.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    out = []
    for name, rows in per.items():
        rng = np.random.default_rng(0)
        d = np.array([r["dice"] for r in rows], float)
        lo, hi = ci(d, rng)
        s = {"model": name, f"organ Dice, mean [95% CI] (n={len(d)})": f"{d.mean():.3f} [{lo:.3f}, {hi:.3f}]",
             "organ Dice, median": f"{np.median(d):.3f}", "organ Dice, min": f"{d.min():.3f}",
             "scans with organ Dice < 0.5": f"{int((d < 0.5).sum())}/{len(d)}"}
        for lab, flag in (("lesion scans", True), ("healthy scans", False)):
            g = [r["dice"] for r in rows if r["has_lesion"] == flag]
            s[f"organ Dice, {lab} (n={len(g)})"] = f"{np.mean(g):.3f}" if g else ""
        if args.reference and name != args.reference and args.reference in per:
            diff = d - np.array([r["dice"] for r in per[args.reference]], float)
            m = diff[rng.integers(0, len(diff), (B, len(diff)))].mean(1)
            p = min(1.0, 2 * min((m <= 0).mean(), (m >= 0).mean()))
            s[f"organ Dice diff vs {args.reference} [95% CI], p"] = (
                f"{diff.mean():+.3f} [{np.percentile(m, 2.5):+.3f}, {np.percentile(m, 97.5):+.3f}], p={p:.4f}")
        out.append(s)
        print(s, flush=True)
    keys = list(dict.fromkeys(k for o in out for k in o))
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, restval="")
        w.writeheader()
        w.writerows(out)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
