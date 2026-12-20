#!/usr/bin/env python3
"""Checks for predict_compact.py --save_seg --save_logit outputs (3-class models).

  --compare OLD NEW --ids A B   same scans predicted twice: stop if masks / label maps differ by more than --max_diff voxels
  --pred DIR --pool DIR --ids_file F   every scan has 5 outputs on its CT's grid, labels in {0,1,2}, seg==2 equals the mask;
                                writes DIR/pseudo_stats.csv (id,pancreas_cm3,lesion_cm3)
"""
import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import nibabel as nib
import numpy as np

SUFFIXES = ["", "_prob", "_logit", "_seg", "_pprob"]


def raw(p):
    return np.asanyarray(nib.load(p).dataobj)


def check(a):
    pred, pool, i = a
    ct, err = nib.load(pool / f"{i}_0000.nii.gz"), []
    for s in SUFFIXES:
        p = pred / f"{i}{s}.nii.gz"
        if not p.exists():
            return i, 0, 0, [f"missing {p.name}"]
        im = nib.load(p)
        if im.shape != ct.shape or not np.allclose(im.affine, ct.affine, atol=1e-3):
            err.append(f"{p.name}: grid differs from CT")
    seg, les = raw(pred / f"{i}_seg.nii.gz"), raw(pred / f"{i}.nii.gz")
    n = np.bincount(seg.ravel().astype(np.int64), minlength=3)
    if len(n) > 3:
        err.append("labels outside 0/1/2")
    if not np.array_equal(seg == 2, les > 0):
        err.append("label map and lesion mask differ")
    v = np.prod(ct.header.get_zooms()[:3]) / 1000
    return i, n[1] * v, n[2] * v, err


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--compare", nargs=2, type=Path)
    ap.add_argument("--ids", nargs="*")
    ap.add_argument("--max_diff", type=int, default=20)
    ap.add_argument("--pred", type=Path)
    ap.add_argument("--pool", type=Path)
    ap.add_argument("--ids_file", type=Path)
    a = ap.parse_args()
    if a.compare:
        bad = False
        for i in a.ids:
            for s in SUFFIXES:
                x, y = (raw(d / f"{i}{s}.nii.gz") for d in a.compare)
                if x.shape != y.shape:
                    sys.exit(f"{i}{s}: shape differs")
                d = np.abs(x.astype(np.float32) - y.astype(np.float32))
                print(f"{i}{s or '_mask'}: {int((d > 0).sum())} of {d.size} voxels differ, max |diff| {d.max():.4g}, nonzero {int((x != 0).sum())}")
                bad |= s in ("", "_seg") and int((d > 0).sum()) > a.max_diff
        sys.exit("COMPARE FAILED" if bad else 0)
    ids = a.ids_file.read_text().split()
    with ProcessPoolExecutor(4) as ex:
        r = list(ex.map(check, [(a.pred, a.pool, i) for i in ids]))
    errs = [f"{i}: {e}" for i, _, _, es in r for e in es]
    with open(a.pred / "pseudo_stats.csv", "w") as fh:
        fh.write("id,pancreas_cm3,lesion_cm3\n")
        fh.writelines(f"{i},{o:.4f},{l:.4f}\n" for i, o, l, _ in r)
    o, l = np.array([x[1] for x in r]), np.array([x[2] for x in r])
    print(f"{len(r)} scans, {len(errs)} errors; lesion in {(l > 0).sum()} ({(l > 0).mean():.1%}), of at least 0.005 cm3 in "
          f"{(l >= 0.005).sum()}; lesion cm3 median where present {np.median(l[l > 0]) if (l > 0).any() else 0:.2f}; "
          f"empty pancreas {(o == 0).sum()}, pancreas cm3 median {np.median(o):.1f}")
    sys.exit("\n".join(errs[:20]) if errs else 0)


if __name__ == "__main__":
    main()
