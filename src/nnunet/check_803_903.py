#!/usr/bin/env python3
"""Pre-training checks of datasets 803 and 903 against 503 and the test set (run by run_803_903_seed0.sh prep). Exits 1 on any failure."""
import argparse
import csv
import filecmp
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import blosc2
import nibabel as nib
import numpy as np

D = {"803": "Dataset803_Seed0PancreasOrganSTNeg", "903": "Dataset903_Seed0PancreasOrganSTNegPos"}
S503, T303, PL = "Dataset503_Seed0PancreasOrganST", "Dataset303_Seed0PancreasOrganMC", "nnUNetPlans_3d_fullres"


def label_check(job):
    """New label vs 503's: only lesion voxels may change. C/D must have no lesion and a pancreas."""
    new, old, row = job
    a, b = (np.asanyarray(nib.load(p).dataobj) for p in (new, old))
    les = b == 2
    e = []
    if not np.array_equal(a[~les], b[~les]):
        e.append("a non-lesion voxel changed")
    if int((a == 2).sum()) != int(row["lesion_vox_after"]):
        e.append("lesion voxels != manifest")
    if row["status"] == "kept_neg_wiped" and ((a == 2).any() or not (a == 1).any()):
        e.append("C/D scan has a lesion or no pancreas")
    return [f"{row['study_id']}: {x}" for x in e]


def pre_check(job):
    """Re-preprocessed case: CT identical to 503's; no lesion label left when the raw label has none."""
    new, old, i, lesion = job
    e = []
    if not np.array_equal(blosc2.open(str(new / f"{i}.b2nd"), mode="r")[:], blosc2.open(str(old / f"{i}.b2nd"), mode="r")[:]):
        e.append(f"{i}: preprocessed CT differs from 503's")
    if not lesion and (blosc2.open(str(new / f"{i}_seg.b2nd"), mode="r")[:] == 2).any():
        e.append(f"{i}: lesion in the preprocessed label")
    return e


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("-j", type=int, default=6)
    a = ap.parse_args()
    raw, pp = a.root / "nnUNet_raw", a.root / "nnUNet_preprocessed"
    F = a.root / "merlin_predictions/pancreas/Dataset303_report_filtered"
    man = {r["study_id"]: r for r in csv.DictReader(open(F / "merlin_filter_manifest.csv"))}
    ids = lambda d, f: (raw / d / f).read_text().split()
    test = {r["BDMAP ID"] for s in ("pancreas_lesion_all", "pancreas_healthy200") for r in csv.DictReader(open(a.root / f"test_set/{s}/test.csv"))}
    val = {r["BDMAP ID"] for r in csv.DictReader(open(a.root / "val_set/iid_train_val.csv"))}
    assert len(test) == 518
    real = ids(S503, "real_ids.txt")
    plans = {k: json.load(open(pp / d / "nnUNetPlans.json")) for k, d in {**D, "503": S503}.items()}
    for p in plans.values():
        p.pop("dataset_name")
    err, lj, pj = [], [], []
    for k, d in D.items():
        rep = 5 if k == "803" else 3
        ps, ch = ids(d, "pseudo_ids.txt"), ids(d, "changed_ids.txt")
        want = sorted(i for i, r in man.items() if r[f"in_{k}"] == "1")
        total = 50 * rep + len(ps)
        assert ids(d, "real_ids.txt") == real and len(real) == 50, "real scans differ from 503"
        assert sorted(ps) == want, "Merlin scans != manifest"
        assert plans[k] == plans["503"], "plans differ from 503"
        assert not (set(real) | set(ps)) & (test | val), "overlap with test or val"
        assert json.load(open(raw / d / "dataset.json"))["numTraining"] == total
        names = [p.name for p in (pp / d / PL).iterdir()]
        n = [sum(x.endswith("_seg.b2nd") for x in names), sum(x.endswith(".pkl") for x in names), sum(x.endswith(".b2nd") for x in names)]
        assert n == [total, total, 2 * total], f"preprocessed counts {n}, expected {total}"
        assert all((pp / d / PL / x).exists() for x in names), "broken link"
        same = lambda i: filecmp.cmp(raw / d / f"labelsTr/{i}.nii.gz", raw / S503 / f"labelsTr/{i}.nii.gz", shallow=False)
        err += [f"{k} {i}: label differs from 503 but is not listed as changed" for i in real + sorted(set(ps) - set(ch)) if not same(i)]
        own = [i for i in ch if k == "803" or i not in set(ids(d, "linked_to_803_ids.txt"))]
        lj += [(raw / d / f"labelsTr/{i}.nii.gz", raw / S503 / f"labelsTr/{i}.nii.gz", man[i]) for i in ch]
        pj += [(pp / d / PL, pp / S503 / PL, i, int(man[i]["lesion_vox_after"]) > 0) for i in own]
        pos = sum(int(man[i]["lesion_vox_after" if k == "903" or man[i]["pool_group"][0] in "CD" else "lesion_vox_before"]) > 0 for i in ps)
        print(f"{k}: 50 real x{rep} + {len(ps)} Merlin = {total} case IDs ({5000 * rep / total:.1f}% real); Merlin with a lesion label "
              f"{pos}; masks changed vs 503 {len(ch)}; overlap with the 518 test and {len(val)} val scans: 0; plans = 503's")
    cd = [r for r in man.values() if r["pool_group"][0] in "CD"]
    if len(cd) != 398 or any(r["pancreas_vox_303"] == "0" or r["lesion_vox_after"] != "0" for r in cd):
        err.append("C/D manifest rows wrong")
    with ProcessPoolExecutor(a.j) as ex:
        for r in ex.map(label_check, lj, chunksize=2):
            err += r
        for r in ex.map(pre_check, pj, chunksize=2):
            err += r
    print(f"checked {len(lj)} changed labels and {len(pj)} re-preprocessed cases")
    print("\n".join(err[:20]) if err else "ALL CHECKS PASSED")
    raise SystemExit(1 if err else 0)


if __name__ == "__main__":
    main()
