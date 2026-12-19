#!/usr/bin/env python3
"""Predict a validation CSV with trained nnU-Net models and score them.

Steps:
  1. Prepare the CSV's scans for one organ exactly like the training data (prepare_nnunet_raw.process_case)
     into <root>/val_set/<organ>/{images,labels}.
  2. nnUNetv2_predict (checkpoint_final, fold all) for each trainer, 1 preprocessing / 1 export worker.
  3. nnUNetv2_evaluate_folder (nnU-Net's own summary.json) plus detection metrics:
     per_case_<model>.csv and comparison.csv / comparison.txt.

Predictions and labels are both in RAS-canonical space, so metrics equal those in original space.
Lesions are 26-connected components; components < --min-lesion-cm3 are ignored (CONTEXT.md §2).

Region-based models (organ + lesion, Dataset2xx) write 0/1/2 predictions; the lesion value is read from
each model's dataset.json ("lesion": 1 for CT->lesion models, 2 for organ+lesion models). nnU-Net's own
evaluate_folder is skipped for all organ+lesion models (Dataset2xx/3xx/5xx; the val labels are lesion-only).

Usage (env.sh must be sourced):
    python src/nnunet/eval_val.py --organ pancreas --seed 0 \
        --trainers nnUNetTrainer_250epochs nnUNetTrainer_100epochs
    python src/nnunet/eval_val.py --organ pancreas --seed 0 \
        --models 103:nnUNetTrainer_250epochs 203:nnUNetTrainer_250epochs
"""
import argparse
import csv
import json
import subprocess
from pathlib import Path

import cc3d
import nibabel as nib
import numpy as np

from prepare_nnunet_raw import DEFAULT_ROOT, ORGANS, REPO, dataset_name, process_case


def components(mask: np.ndarray, voxel_cm3: float, min_cm3: float):
    """(labelled array, ids of components >= min_cm3)."""
    lab = cc3d.connected_components(mask, connectivity=26)
    counts = np.bincount(lab.ravel())
    return lab, [i for i in range(1, len(counts)) if counts[i] * voxel_cm3 >= min_cm3]


def score_case(pred_path: Path, gt_path: Path, min_cm3: float, lesion_value: int = 1) -> dict:
    gt_img = nib.load(gt_path)
    gt = np.asanyarray(gt_img.dataobj) > 0
    pred = np.asanyarray(nib.load(pred_path).dataobj) == lesion_value
    assert pred.shape == gt.shape, (pred_path, pred.shape, gt.shape)
    vox = float(np.prod(gt_img.header.get_zooms()[:3])) / 1000
    inter, g, p = int((gt & pred).sum()), int(gt.sum()), int(pred.sum())
    gl, gids = components(gt, vox, min_cm3)
    pl, pids = components(pred, vox, min_cm3)
    return {
        "dice": 2 * inter / (g + p) if g else float("nan"),
        "gt_cm3": round(g * vox, 3), "pred_cm3": round(p * vox, 3),
        "gt_lesions": len(gids),
        "gt_lesions_found": sum(bool(pred[gl == i].any()) for i in gids),
        "pred_lesions": len(pids),
        "false_pos_lesions": sum(not gt[pl == i].any() for i in pids),
    }


def summarise(rows: list[dict]) -> dict:
    les = [r for r in rows if r["label"] != "healthy"]
    hea = [r for r in rows if r["label"] == "healthy"]
    mid = [r for r in les if "2-8" in r["label"]]
    small = [r for r in les if "1-2" in r["label"]]
    mean = lambda xs: float(np.mean(xs)) if xs else float("nan")
    frac = lambda n, d: f"{n}/{d}"
    return {
        f"mean Dice, lesion scans (n={len(les)})": f"{mean([r['dice'] for r in les]):.3f}",
        f"median Dice, lesion scans": f"{np.median([r['dice'] for r in les]):.3f}",
        f"mean Dice, 2-8 cm (n={len(mid)})": f"{mean([r['dice'] for r in mid]):.3f}",
        f"mean Dice, 1-2 cm (n={len(small)})": f"{mean([r['dice'] for r in small]):.3f}",
        "lesion scans detected (overlap)": frac(sum(r["gt_lesions_found"] > 0 for r in les), len(les)),
        "individual lesions found": frac(sum(r["gt_lesions_found"] for r in les),
                                         sum(r["gt_lesions"] for r in les)),
        "healthy scans with no predicted lesion": frac(sum(r["pred_lesions"] == 0 for r in hea), len(hea)),
        "false-positive lesions per scan": f"{mean([r['false_pos_lesions'] for r in rows]):.2f}",
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--csv", type=Path, default=REPO / "data" / "iid_train_val.csv")
    ap.add_argument("--organ", required=True, choices=list(ORGANS))
    ap.add_argument("--seed", type=int, default=0, help="which seed's models to evaluate")
    ap.add_argument("--trainers", nargs="+", default=["nnUNetTrainer_250epochs"])
    ap.add_argument("--models", nargs="+", help="DATASET_ID:TRAINER pairs (overrides --trainers)")
    ap.add_argument("--root", type=Path, default=DEFAULT_ROOT)
    ap.add_argument("--min-lesion-cm3", type=float, default=0.1)
    args = ap.parse_args()

    # 1. prepare
    base = args.root / "val_set" / args.organ
    images, labels = base / "images", base / "labels"
    ct_dir = args.root / "ct_canonical"
    for d in (images, labels, ct_dir):
        d.mkdir(parents=True, exist_ok=True)
    rows = [r for r in csv.DictReader(open(args.csv)) if r["organ"] == args.organ]
    print(f"{len(rows)} {args.organ} scans from {args.csv.name}", flush=True)
    for r in rows:
        process_case(r["BDMAP ID"], [r], str(ct_dir), {args.organ: (str(images), str(labels))}, 300e6, 2.5)

    did0 = dataset_name(args.seed, args.organ)[len("Dataset"):].split("_")[0]
    out_root = args.root / "predictions" / args.csv.stem / f"{args.organ}_seed{args.seed}"
    if args.models:
        models = [(m.split(":")[0], m.split(":")[1], f"D{m.split(':')[0]}_{m.split(':')[1]}") for m in args.models]
    else:
        models = [(did0, t, t) for t in args.trainers]
    table = {}
    for did, trainer, name in models:
        out = out_root / name
        # 2. predict
        subprocess.run(["nnUNetv2_predict", "-i", str(images), "-o", str(out), "-d", did,
                        "-c", "3d_fullres", "-tr", trainer, "-f", "all", "-chk", "checkpoint_final.pth",
                        "-npp", "1", "-nps", "1"], check=True)
        # 3. score
        ds_labels = json.loads((out / "dataset.json").read_text())["labels"]
        lesion_value = ds_labels["lesion"] if isinstance(ds_labels["lesion"], int) else max(ds_labels["lesion"])
        if len(ds_labels) == 2:  # the val labels are lesion-only (0/1), so only CT->lesion models match them
            subprocess.run(["nnUNetv2_evaluate_folder", str(labels), str(out),
                            "-djfile", str(out / "dataset.json"), "-pfile", str(out / "plans.json"),
                            "-o", str(out / "summary.json"), "-np", "2"], check=True)
        per_case = []
        for r in rows:
            bid = r["BDMAP ID"]
            per_case.append({"BDMAP ID": bid, "label": r["label"],
                             **score_case(out / f"{bid}.nii.gz", labels / f"{bid}.nii.gz",
                                          args.min_lesion_cm3, lesion_value)})
        with open(out_root / f"per_case_{name}.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(per_case[0]))
            w.writeheader()
            w.writerows(per_case)
        table[name] = summarise(per_case)

    metrics = list(next(iter(table.values())))
    with open(out_root / "comparison.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["metric", *table])
        w.writerows([m, *(table[t][m] for t in table)] for m in metrics)
    text = "\n".join(f"{m:45s}" + "".join(f"{table[t][m]:>28s}" for t in table) for m in metrics)
    text = f"{'metric':45s}" + "".join(f"{t:>28s}" for t in table) + "\n" + text
    (out_root / "comparison.txt").write_text(text + "\n")
    print(text)
    print(f"\nresults in {out_root}")


if __name__ == "__main__":
    main()
