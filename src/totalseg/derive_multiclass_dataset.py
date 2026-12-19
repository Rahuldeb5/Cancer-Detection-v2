#!/usr/bin/env python3
"""Derive a plain multi-class (softmax) twin of a region-based organ+lesion dataset.

Dataset2{seed}{k}_Seed{seed}{Organ}Organ  (region-based: "organ": [1, 2], "lesion": 2, regions_class_order)
    -> Dataset3{seed}{k}_Seed{seed}{Organ}OrganMC  (multi-class: background 0, <organ> 1, lesion 2)

Images (symlinks to the canonical CTs) and label files are identical (labels are copied byte for byte); only
dataset.json differs, so nnU-Net trains a 3-class softmax (CE + Dice) instead of 2 independent sigmoids
(BCE + Dice on the nested regions organ U lesion, lesion).

Usage:
    python derive_multiclass_dataset.py --root <nnUNetv2 root> --seed 0 --organs pancreas
"""
import argparse
import filecmp
import json
import os
import shutil
from pathlib import Path

ORGANS = {"kidney": 1, "liver": 2, "pancreas": 3}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--organs", nargs="*", default=["pancreas"])
    args = ap.parse_args()
    raw = args.root / "nnUNet_raw"
    for organ in args.organs:
        k = ORGANS[organ]
        src = raw / f"Dataset2{args.seed}{k}_Seed{args.seed}{organ.capitalize()}Organ"
        dst = raw / f"Dataset3{args.seed}{k}_Seed{args.seed}{organ.capitalize()}OrganMC"
        sj = json.loads((src / "dataset.json").read_text())
        assert sj["labels"] == {"background": 0, "organ": [1, 2], "lesion": 2}, sj["labels"]
        (dst / "imagesTr").mkdir(parents=True, exist_ok=True)
        (dst / "labelsTr").mkdir(parents=True, exist_ok=True)
        n = 0
        for lab in sorted((src / "labelsTr").glob("*.nii.gz")):
            bid = lab.name[: -len(".nii.gz")]
            shutil.copyfile(lab, dst / "labelsTr" / lab.name)
            assert filecmp.cmp(lab, dst / "labelsTr" / lab.name, shallow=False)
            ct = (src / "imagesTr" / f"{bid}_0000.nii.gz").resolve(strict=True)
            link = dst / "imagesTr" / f"{bid}_0000.nii.gz"
            if link.is_symlink() or link.exists():
                link.unlink()
            link.symlink_to(os.path.relpath(ct, link.parent))
            n += 1
        ds = {
            "channel_names": {"0": "CT"},
            "labels": {"background": 0, organ: 1, "lesion": 2},
            "numTraining": n,
            "file_ending": ".nii.gz",
            "name": dst.name,
            "description": (sj["description"].replace("region-based", "multi-class softmax")
                            + f"; same images and label files as {src.name}"),
        }
        (dst / "dataset.json").write_text(json.dumps(ds, indent=2))
        if (src / "manifest.csv").exists():
            shutil.copyfile(src / "manifest.csv", dst / "manifest.csv")
        print(f"wrote {dst} ({n} cases), labels {ds['labels']}", flush=True)


if __name__ == "__main__":
    main()
