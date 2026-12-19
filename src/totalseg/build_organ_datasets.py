#!/usr/bin/env python3
"""Build region-based nnU-Net datasets (organ + lesion) from TotalSegmentator organ masks.

For each organ of a seed, Dataset2{seed}{k}_Seed{seed}{Organ}Organ is created from the CT-only
lesion dataset Dataset1{seed}{k}_Seed{seed}{Organ} (same canonical CTs, same lesion labels):

    label 0 = background
    label 1 = organ (not lesion)       organ region = fill_holes(TotalSegmentator organ) U GT lesion
    label 2 = lesion (ground truth)

dataset.json uses nnU-Net region-based training:
    "labels": {"background": 0, "organ": [1, 2], "lesion": 2}, "regions_class_order": [1, 2]
so predictions are written as 0/1/2 and lesion = label 2. Inputs stay CT only (no TotalSegmentator at test time).

Only organ classes from TotalSegmentator are used (liver / pancreas / kidney_left+kidney_right).
Hole filling (3D, then per axial slice, per organ structure) removes holes such as the ones the
'total' task leaves where it predicted kidney cysts, so no outside-model lesion information is kept.

Usage:
    python build_organ_datasets.py --root <nnUNetv2 root> --masks <dir of <ID>.nii.gz> --seed 0
"""
import argparse
import csv
import json
import os
from pathlib import Path
from xml.etree import ElementTree

import nibabel as nib
import numpy as np
from scipy import ndimage

ORGANS = {"kidney": (1, ["kidney_left", "kidney_right"]), "liver": (2, ["liver"]),
          "pancreas": (3, ["pancreas"])}
ALLOWED = {"liver", "pancreas", "kidney_left", "kidney_right"}


def label_map(img) -> dict:
    names = {}
    for ext in img.header.extensions:
        txt = ext.get_content().decode(errors="ignore").strip().rstrip("\x00").strip()
        if "<LabelTable>" not in txt:
            continue
        for lab in ElementTree.fromstring(txt).iter("Label"):
            names[(lab.text or "").strip()] = int(lab.get("Key"))
    if not names or set(names) - ALLOWED:
        raise ValueError(f"unexpected TotalSegmentator label map {names}")
    return names


def fill(m: np.ndarray) -> np.ndarray:
    f = ndimage.binary_fill_holes(m)
    for k in range(f.shape[2]):  # axial slices (RAS canonical: axis 2 = S/I)
        f[:, :, k] = ndimage.binary_fill_holes(f[:, :, k])
    return f


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--masks", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--organs", nargs="*", default=list(ORGANS))
    args = ap.parse_args()
    raw = args.root / "nnUNet_raw"

    for organ in args.organs:
        k, ts_names = ORGANS[organ]
        src = raw / f"Dataset1{args.seed}{k}_Seed{args.seed}{organ.capitalize()}"
        dst = raw / f"Dataset2{args.seed}{k}_Seed{args.seed}{organ.capitalize()}Organ"
        (dst / "imagesTr").mkdir(parents=True, exist_ok=True)
        (dst / "labelsTr").mkdir(parents=True, exist_ok=True)
        rows = []
        for lab_path in sorted((src / "labelsTr").glob("*.nii.gz")):
            bid = lab_path.name[: -len(".nii.gz")]
            ct = args.root / "ct_canonical" / f"{bid}_0000.nii.gz"
            les_img = nib.load(lab_path)
            les = np.asanyarray(les_img.dataobj) > 0
            ts_img = nib.load(args.masks / f"{bid}.nii.gz")
            names = label_map(ts_img)
            ts = np.asanyarray(ts_img.dataobj)
            ct_img = nib.load(ct)
            assert ts.shape == les.shape == ct_img.shape, (bid, ts.shape, les.shape, ct_img.shape)
            assert np.allclose(ts_img.affine, ct_img.affine, atol=1e-3), bid
            assert np.allclose(les_img.affine, ct_img.affine, atol=1e-3), bid

            raw_organ = np.zeros(ts.shape, bool)
            filled = np.zeros(ts.shape, bool)
            for n in ts_names:  # fill each structure separately (no bridging between kidneys)
                if n in names:
                    m = ts == names[n]
                    raw_organ |= m
                    filled |= fill(m)
            organ_region = filled | les
            out = organ_region.astype(np.uint8)
            out[les] = 2
            img = nib.Nifti1Image(out, ct_img.affine)
            img.set_data_dtype(np.uint8)
            img.header.set_xyzt_units("mm")
            nib.save(img, dst / "labelsTr" / f"{bid}.nii.gz")
            link = dst / "imagesTr" / f"{bid}_0000.nii.gz"
            if link.is_symlink() or link.exists():
                link.unlink()
            link.symlink_to(os.path.relpath(ct, link.parent))

            vox = float(np.prod(ct_img.header.get_zooms()[:3])) / 1000
            n_les = int(les.sum())
            rows.append({
                "BDMAP ID": bid,
                "ts_organ_cm3": round(raw_organ.sum() * vox, 1),
                "holes_filled_cm3": round((filled & ~raw_organ).sum() * vox, 2),
                "lesion_cm3": round(n_les * vox, 2),
                "lesion_in_ts_organ": round((les & raw_organ).sum() / n_les, 3) if n_les else "",
                "lesion_in_filled": round((les & filled).sum() / n_les, 3) if n_les else "",
                "lesion_added_cm3": round((les & ~filled).sum() * vox, 2),
                "organ_region_cm3": round(organ_region.sum() * vox, 1),
            })
            print(organ, rows[-1], flush=True)

        ds = {
            "channel_names": {"0": "CT"},
            "labels": {"background": 0, "organ": [1, 2], "lesion": 2},
            "regions_class_order": [1, 2],
            "numTraining": len(rows),
            "file_ending": ".nii.gz",
            "name": dst.name,
            "description": (f"AbdomenAtlas3.0Mini IID_train labeled seed {args.seed}, {organ}: CT only input; "
                            "labels 1 = organ (fill_holes(TotalSegmentator 2.18.0 organ) U GT lesion), "
                            "2 = GT lesion; region-based"),
        }
        (dst / "dataset.json").write_text(json.dumps(ds, indent=2))
        with open(dst / "manifest.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f"wrote {dst} ({len(rows)} cases)", flush=True)


if __name__ == "__main__":
    main()
