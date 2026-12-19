#!/usr/bin/env python3
"""Ground-truth ORGAN labels for organ Dice: AbdomenAtlas expert organ mask U organ lesion mask, prepared exactly
like the lesion labels (prepare_nnunet_raw.process_case): binarised (> 0.5), reoriented to RAS canonical with the
CT's orientation transform, z-downsampled like the CT if it was, written uint8 {0,1} with the CT's canonical affine.

For every <set_dir>/labels/<ID>.nii.gz writes <set_dir>/organ_labels/<ID>.nii.gz and asserts that it has the same
shape and affine as the lesion label (same grid as the prepared CT and the predictions).
Also writes <set_dir>/organ_labels/summary.csv: organ / lesion voxels and the fraction of the GT lesion that lies
inside the expert organ mask (how far the expert organ mask already includes the lesion).

Usage:
    python src/nnunet/prepare_organ_labels.py --organ pancreas --set_dir <root>/val_set/pancreas \
        <root>/test_set/pancreas_lesion <root>/test_set/pancreas_healthy110_s0
"""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import nibabel as nib
import numpy as np

from prepare_nnunet_raw import (DATA_ROOT, ORGANS, _make_img, _save_atomic, z_box_resample,
                                z_resample_plan)

ORGAN_MASK = {"pancreas": "pancreas", "liver": "liver", "kidney": ("kidney_left", "kidney_right")}


def one(bid: str, organ: str, set_dir: str):
    set_dir = Path(set_dir)
    les_lab = nib.load(set_dir / "labels" / f"{bid}.nii.gz")
    ct = nib.load(DATA_ROOT / "image_only" / bid / "ct.nii.gz")
    ornt = nib.orientations.io_orientation(ct.affine)
    canon_aff = ct.affine @ nib.orientations.inv_ornt_aff(ornt, ct.shape)
    spacing = np.linalg.norm(canon_aff[:3, :3], axis=0)
    canon_shape = tuple(int(ct.shape[int(a)]) for a in ornt[:, 0])
    n_out = z_resample_plan(canon_shape, spacing[2], 300e6, 2.5)
    seg_dir = DATA_ROOT / "mask_only" / bid / "segmentations"
    names = ORGAN_MASK[organ] if isinstance(ORGAN_MASK[organ], tuple) else (ORGAN_MASK[organ],)
    m = np.zeros(ct.shape[:3], bool)
    for n in names:
        img = nib.load(seg_dir / f"{n}.nii.gz")
        assert img.shape[:3] == ct.shape[:3], (bid, n, img.shape, ct.shape)
        m |= np.asanyarray(img.dataobj) > 0.5
    organ_only = int(m.sum())
    les = np.asanyarray(nib.load(seg_dir / f"{ORGANS[organ][1]}.nii.gz").dataobj) > 0.5
    n_les, les_in = int(les.sum()), int((les & m).sum())
    m |= les
    del les
    m = nib.orientations.apply_orientation(m, ornt)
    out_aff = canon_aff
    if n_out is not None:
        r = canon_shape[2] / n_out
        T = np.eye(4)
        T[2, 2], T[2, 3] = r, (r - 1) / 2
        out_aff = canon_aff @ T
        m = z_box_resample(m, n_out, is_mask=True)
    assert m.shape == les_lab.shape, (bid, m.shape, les_lab.shape)
    assert np.allclose(out_aff, les_lab.affine, atol=1e-4), (bid, out_aff, les_lab.affine)
    _save_atomic(_make_img(np.ascontiguousarray(m), out_aff, np.uint8), set_dir / "organ_labels" / f"{bid}.nii.gz")
    return {"BDMAP ID": bid, "organ_voxels": organ_only, "lesion_voxels": n_les,
            "lesion_frac_inside_organ_mask": round(les_in / n_les, 4) if n_les else ""}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--organ", required=True, choices=list(ORGAN_MASK))
    ap.add_argument("--set_dir", type=Path, nargs="+", required=True)
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    for sd in args.set_dir:
        (sd / "organ_labels").mkdir(exist_ok=True)
        ids = sorted(p.name[: -len(".nii.gz")] for p in (sd / "labels").glob("*.nii.gz"))
        with ProcessPoolExecutor(args.workers) as ex:
            rows = list(ex.map(one, ids, [args.organ] * len(ids), [str(sd)] * len(ids)))
        with open(sd / "organ_labels" / "summary.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        fr = [r["lesion_frac_inside_organ_mask"] for r in rows if r["lesion_frac_inside_organ_mask"] != ""]
        print(f"{sd}: {len(rows)} organ labels; empty organ masks: {sum(r['organ_voxels'] == 0 for r in rows)}; "
              f"lesion fraction inside expert organ mask: median {np.median(fr) if fr else float('nan'):.3f}, "
              f"min {min(fr) if fr else float('nan')}", flush=True)


if __name__ == "__main__":
    main()
