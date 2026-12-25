#!/usr/bin/env python3
"""Report-filtered versions of 303's Merlin pseudo-masks, for students 803 (neg-only) and 903 (neg+pos).

Input: 303's 0/1/2 label maps of the 997 pancreas scans (what 503 was trained on), the parsed reports, TotalSeg organ masks.
  C / D scans (no reported lesion), both datasets: every lesion voxel (2) is removed.
  A / B scans: 803 keeps 303's mask unchanged (also the empty ones). 903 keeps only the 26-connected lesion components that match
  the report; scans without a kept component are left out of training (abstained_empty / abstained_mismatch).
Match rule (Task 1's, src/audit; fixed 2026-12-22 before training, never tuned on test):
  location  any voxel within 20 mm of a reported sub-segment (largest_lesion_location, else head_body_tail_all; neck = head or body)
  size      |axial diameter - report| <= 50 % of the report; below 20 mm max(5 mm, 50 %)
  A report with only one of the two fields is checked on that field; with neither, the scan is left out.
Removed lesion voxels become 1 inside the TotalSegmentator pancreas and 0 elsewhere. All other voxels stay untouched.

With --seed 1 the same is done with 313 (teacher), 513, 813 and 913; manifest columns are named after them.

Output: <out>/neg/<id>_seg.nii.gz (997), <out>/negpos/<id>_seg.nii.gz (kept scans; unchanged masks are links to 303's files),
        <out>/pool_negpos/<id>_0000.nii.gz (links), <out>/changed_{neg,negpos}.txt, <out>/merlin_filter_manifest.csv
"""
import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import cc3d
import nibabel as nib
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "audit"))
from audit_tables import SEG, segs  # noqa: E402
from candidate_features import DILATE_MM, MIN_PANCREAS_CM3, axial_diameter, organ_points, subsegments  # noqa: E402


SEED = 0  # labelled draw, set by --seed before the workers are forked


def mid(kind):  # model ID of this draw: mid(3) = 303 (seed 0) or 313 (seed 1)
    return f"{kind}{SEED}3"


def size_tol(size):
    return max(5.0, 0.5 * size) if size < 20 else 0.5 * size


def save(arr, img, path):
    tmp = path.with_name(path.name.replace(".nii.gz", ".tmp.nii.gz"))
    nib.save(nib.Nifti1Image(arr, img.affine, img.header), tmp)
    os.replace(tmp, path)


def link(target, path):
    if path.is_symlink() or path.exists():
        path.unlink()
    path.symlink_to(os.path.relpath(target.resolve(), path.parent.resolve()))


def one(job):
    sid, group, size, loc, src, ts_path, out = job
    img = nib.load(src)
    a = np.asanyarray(img.dataobj).astype(np.uint8)
    sp = np.linalg.norm(img.affine[:3, :3], axis=0)
    les = a == 2
    n = int(les.sum())
    r = dict(study_id=sid, pool_group=group, report_size_mm=size, report_location=loc, status="", reason="",
             components_before=0, components_after=0, lesion_vox_before=n, lesion_vox_after=0,
             removed_vox_to_pancreas=0, removed_vox_to_background=0,
             **{f"pancreas_vox_{mid(3)}": int((a == 1).sum())},
             voxel_cm3=float(np.prod(sp)) / 1000, changed_neg=0, changed_negpos=0)
    pos = group[0] in "AB"
    cc = np.zeros(0)
    if n:
        ijk = np.argwhere(les)
        lo, hi = ijk.min(0), ijk.max(0) + 1
        box = tuple(slice(x, y) for x, y in zip(lo, hi))
        cc = cc3d.connected_components(les[box], connectivity=26)[tuple((ijk - lo).T)]
        r["components_before"] = int(cc.max())
        pts, oimg = organ_points(ts_path, "totalseg")
        assert oimg.shape == a.shape and np.allclose(oimg.affine, img.affine, atol=1e-2), f"{sid}: organ grid"

    def removed(drop):  # drop: bool per lesion voxel
        b = a.copy()
        b[tuple(ijk[drop].T)] = 0
        ts = np.zeros(a.shape, bool)
        ts[tuple(pts.T)] = True
        inside = ts[tuple(ijk[drop].T)]
        b[tuple(ijk[drop][inside].T)] = 1
        assert (b[~les] == a[~les]).all()
        r.update(removed_vox_to_pancreas=int(inside.sum()), removed_vox_to_background=int((~inside).sum()))
        return b

    name = f"{sid}_seg.nii.gz"
    if not pos:
        r["status"] = "kept_neg_wiped"
        if n:
            b = removed(np.ones(n, bool))
            assert not (b == 2).any()
            save(b, img, out / "neg" / name)
            r.update(changed_neg=1, changed_negpos=1)
        else:
            link(src, out / "neg" / name)
        link(out / "neg" / name, out / "negpos" / name)
        return r

    link(src, out / "neg" / name)
    if not n:
        r["status"] = "abstained_empty"
        return r
    want, has_size = [k for k, x in zip(SEG, segs(loc)) if x], size > 0
    if not want and not has_size:
        r.update(status="abstained_mismatch", reason="report has no size and no location")
        return r
    trees = {}
    if want:
        p = pts
        if len(p) * r["voxel_cm3"] < MIN_PANCREAS_CM3:  # as Task 1: TotalSeg missed the pancreas -> 303's own
            own = np.argwhere(a > 0)
            p = own if len(own) > len(p) else p
        if len(p) * r["voxel_cm3"] >= 1:
            sub, kept, _ = subsegments(p, sp)
            trees = {k: cKDTree(kept[sub == i] * sp) for i, k in enumerate(SEG) if k in want and (sub == i).any()}
    ok, any_loc, any_size = [], False, False
    for c in range(1, int(cc.max()) + 1):
        v = ijk[cc == c]
        l = not want or any(t.query(v * sp)[0].min() <= DILATE_MM for t in trees.values())
        s = not has_size or abs(axial_diameter(v, sp) - size) <= size_tol(size)
        any_loc, any_size = any_loc or l, any_size or s
        if l and s:
            ok.append(c)
    if not ok:
        r.update(status="abstained_mismatch",
                 reason="location" if not any_loc else "size" if not any_size else "no component matches both")
        return r
    keep = np.isin(cc, ok)
    r.update(status="kept_pos", components_after=len(ok), lesion_vox_after=int(keep.sum()),
             reason="+".join(x for x, y in (("location", want), ("size", has_size)) if y))
    if keep.all():
        link(src, out / "negpos" / name)
    else:
        save(removed(~keep), img, out / "negpos" / name)
        r["changed_negpos"] = 1
    return r


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, required=True, help="nnUNetv2 folder")
    ap.add_argument("--fields", type=Path, default=Path("data/merlin_pancreas_scan_fields.csv"))
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("-j", type=int, default=6)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    global SEED
    SEED = a.seed
    t3, i8, i9 = f"pancreas_vox_{mid(3)}", f"in_{mid(8)}", f"in_{mid(9)}"
    raw = a.root / f"nnUNet_raw/Dataset{mid(5)}_Seed{SEED}PancreasOrganST"
    src = a.root / f"merlin_predictions/pancreas/Dataset{mid(3)}_Seed{SEED}PancreasOrganMC__nnUNetTrainer_250epochs__seg"
    ts = a.root / "organ_masks/totalseg_2.18.0_merlin_pancreas/masks"
    ids = (raw / "pseudo_ids.txt").read_text().split()
    f = pd.read_csv(a.fields).set_index("study_id").loc[ids]
    assert f.index.is_unique and len(f) == 997
    for d in ("neg", "negpos", "pool_negpos"):
        (a.out / d).mkdir(parents=True, exist_ok=False)
    loc = f.largest_lesion_location.fillna(f.head_body_tail_all)
    jobs = [(i, f.pool_group[i], float(f.largest_axial_diameter_mm[i]), loc[i] if isinstance(loc[i], str) else "",
             src / f"{i}_seg.nii.gz", ts / f"{i}.nii.gz", a.out) for i in ids]
    with ProcessPoolExecutor(a.j) as ex:
        m = pd.DataFrame(list(ex.map(one, jobs, chunksize=4)))
    m[i8], m[i9] = 1, m.status.isin(["kept_pos", "kept_neg_wiped"]).astype(int)
    for c in ("before", "after"):
        m[f"lesion_cm3_{c}"] = (m[f"lesion_vox_{c}"] * m.voxel_cm3).round(4)
    m.to_csv(a.out / "merlin_filter_manifest.csv", index=False)
    pool = a.root / "merlin_pool/pancreas"
    for i in m.study_id[m[i9] == 1]:
        link(pool / f"{i}_0000.nii.gz", a.out / "pool_negpos" / f"{i}_0000.nii.gz")
    for k in ("neg", "negpos"):
        (a.out / f"changed_{k}.txt").write_text("\n".join(m.study_id[m[f"changed_{k}"] == 1]) + "\n")

    ab = m[m.pool_group.str[0].isin(["A", "B"])].copy()
    ab["size"] = np.where(ab.report_size_mm.isna(), "no size", np.where(ab.report_size_mm < 20, "<20 mm", ">=20 mm"))
    print(pd.crosstab(m.pool_group, m.status, margins=True), "\n")
    print(pd.crosstab(ab["size"], ab.status, margins=True), "\n")
    print("mismatch reasons:", ab[ab.status == "abstained_mismatch"].reason.value_counts().to_dict())
    k = ab[ab.status == "kept_pos"]
    neg = m[m.status == "kept_neg_wiped"]
    print(f"kept_pos: {k.components_before.sum()} -> {k.components_after.sum()} components, "
          f"{k.lesion_cm3_before.sum():.0f} -> {k.lesion_cm3_after.sum():.0f} cm3, {k.changed_negpos.sum()} masks changed")
    print(f"C/D: {neg.changed_neg.sum()} masks wiped, {neg.lesion_cm3_before.sum():.0f} cm3; voxels to pancreas "
          f"{neg.removed_vox_to_pancreas.sum()}, to background {neg.removed_vox_to_background.sum()}; "
          f"empty pancreas label: {neg.study_id[neg[t3] == 0].tolist()}")
    print(f"{mid(8)}: {m[i8].sum()} Merlin scans; {mid(9)}: {m[i9].sum()}")


if __name__ == "__main__":
    main()
