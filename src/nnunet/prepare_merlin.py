#!/usr/bin/env python3
"""Convert the Merlin CTs into the same format as the nnU-Net training CTs (unlabeled self-training pool).

For every study in data/merlin_{kidneys,liver,pancreas}_1000.csv and data/merlin_pancreas_solid_addon_fields.csv
that is NOT in data/merlin_exclude.csv:
    <root>/merlin_canonical/<study_id>_0000.nii.gz
        RAS-canonical (CT affine authoritative), int16, clipped to [-1000, 1000] HU (= AbdomenAtlas format),
        qform = sform = canonical affine (code 1), written atomically -- same as prepare_nnunet_raw.py
    <root>/merlin_canonical/manifest.csv
        study_id, organs, per-organ group, merlin_split (informational only: every Merlin scan is a
        training scan in this project), orig_orientation, spacing, shape
    <root>/merlin_pool/{kidney,liver,pancreas}/<study_id>_0000.nii.gz
        RELATIVE symlinks into merlin_canonical/ (survive rsync to the server); each folder is a
        ready nnUNetv2_predict -i input for that organ's model (the 1000-scan lists only, as used for 403 and 503)
    <root>/merlin_pool/pancreas_all/
        the same for pancreas/ + the solid add-on minus data/merlin_pancreas_exclude.csv (for the next student)

Why: nnU-Net does not reorient images, so Merlin (all LAS) must be flipped to RAS like the training CTs.
The HU clip doesn't change what nnU-Net sees (CTNormalization clips to a soft-tissue window that is
far narrower than [-1000, 1000]), but it makes Merlin byte-format-identical to AbdomenAtlas (see CONTEXT.md).

No z-downsampling: the largest Merlin scan is 250M voxels (< prepare_nnunet_raw's 300M threshold).

Re-runnable: outputs that exist with the expected shape are skipped, and pool links of scans that are no longer
selected (e.g. newly added to merlin_exclude.csv) are removed (not with --limit).
Usage:  python src/nnunet/prepare_merlin.py [--workers 6] [--limit N]
"""
import argparse
import csv
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import nibabel as nib
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from prepare_nnunet_raw import DEFAULT_ROOT, REPO, _make_img, _save_atomic  # noqa: E402

SRC = Path("/home/rahuldeb5/datasets/MerlinFiltered")
ORGANS = {"kidneys": "kidney", "liver": "liver", "pancreas": "pancreas"}  # Merlin CSV name -> pipeline name
HU_MIN, HU_MAX = -1000, 1000


def convert(sid: str, out_dir: str) -> dict:
    img = nib.load(SRC / f"{sid}.nii.gz")
    ornt = nib.orientations.io_orientation(img.affine)
    canon_aff = img.affine @ nib.orientations.inv_ornt_aff(ornt, img.shape)
    canon_shape = tuple(int(img.shape[int(a)]) for a in ornt[:, 0])
    out = Path(out_dir) / f"{sid}_0000.nii.gz"
    if not (out.exists() and tuple(nib.load(out).shape) == canon_shape):
        assert img.dataobj.slope == 1 and img.dataobj.inter == 0, f"{sid}: scaled data"
        ct = np.asanyarray(img.dataobj.get_unscaled())
        assert ct.dtype == np.int16, f"{sid}: dtype {ct.dtype}"
        np.clip(ct, HU_MIN, HU_MAX, out=ct)
        ct = np.ascontiguousarray(nib.orientations.apply_orientation(ct, ornt))
        _save_atomic(_make_img(ct, canon_aff, np.int16), out)
        del ct
    sp = np.linalg.norm(canon_aff[:3, :3], axis=0)
    return {"study_id": sid, "orig_orientation": "".join(nib.aff2axcodes(img.affine)),
            "spacing_x": round(float(sp[0]), 4), "spacing_y": round(float(sp[1]), 4),
            "spacing_z": round(float(sp[2]), 4), "shape": "x".join(map(str, canon_shape))}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, default=DEFAULT_ROOT)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--limit", type=int)
    args = ap.parse_args()

    exclude = {r["study_id"] for r in csv.DictReader(open(REPO / "data" / "merlin_exclude.csv"))}
    info = {}  # study_id -> {organs, groups, split}
    for m_org, org in ORGANS.items():
        for r in csv.DictReader(open(REPO / "data" / f"merlin_{m_org}_1000.csv")):
            if r["study_id"] in exclude:
                continue
            d = info.setdefault(r["study_id"], {"organs": [], "merlin_split": r["split"]})
            d["organs"].append(org)
            d[f"{org}_group"] = r["group"]
    addon = {}  # study_id -> pool_group (solid-lesion add-on; some of its scans are already in the kidney / liver lists)
    for r in csv.DictReader(open(REPO / "data" / "merlin_pancreas_solid_addon_fields.csv")):
        if r["study_id"] not in exclude:
            addon[r["study_id"]] = r["pool_group"]
            info.setdefault(r["study_id"], {"organs": [], "merlin_split": r["split"]})
    pools = {org: {s for s in info if org in info[s]["organs"]} for org in ORGANS.values()}
    assert not pools["pancreas"] & set(addon), "add-on scan already in the pancreas pool"
    drop = {r["study_id"] for r in csv.DictReader(open(REPO / "data" / "merlin_pancreas_exclude.csv"))}  # pancreas_all only
    assert drop <= set(addon), "merlin_pancreas_exclude.csv may only list add-on scans"
    pools["pancreas_all"] = pools["pancreas"] | (set(addon) - drop)
    for s, g in addon.items():  # manifest only; pools are already fixed
        info[s]["organs"].append("pancreas")
        info[s]["pancreas_group"] = g
    sids = sorted(info)[: args.limit]
    print(f"{len(sids)} scans ({len(exclude)} excluded)", flush=True)

    can = args.root / "merlin_canonical"
    can.mkdir(parents=True, exist_ok=True)
    rows, failures = [], []
    with ProcessPoolExecutor(args.workers) as ex:
        futs = {ex.submit(convert, s, str(can)): s for s in sids}
        for i, f in enumerate(as_completed(futs), 1):
            try:
                rows.append(f.result())
            except Exception as e:  # noqa: BLE001
                failures.append((futs[f], repr(e)))
                print(f"FAILED {futs[f]}: {e!r}", flush=True)
            if i % 100 == 0 or i == len(futs):
                print(f"  {i}/{len(futs)}", flush=True)
    if failures:
        raise SystemExit(f"{len(failures)} failed: {failures[:5]}")

    for org, members in pools.items():
        pool = args.root / "merlin_pool" / org
        pool.mkdir(parents=True, exist_ok=True)
        for s in sids:
            if s in members:
                link = pool / f"{s}_0000.nii.gz"
                if link.is_symlink() or link.exists():
                    link.unlink()
                link.symlink_to(Path("..") / ".." / "merlin_canonical" / f"{s}_0000.nii.gz")
        if args.limit is None:
            keep = {f"{s}_0000.nii.gz" for s in sids if s in members}
            stale = [p for p in pool.glob("*_0000.nii.gz") if p.is_symlink() and p.name not in keep]
            for p in stale:
                p.unlink()
            if stale:
                print(f"merlin_pool/{org}: removed {len(stale)} stale links: {sorted(p.name for p in stale)}")
        print(f"merlin_pool/{org}: {sum(s in members for s in sids)} scans")

    rows.sort(key=lambda r: r["study_id"])
    for r in rows:
        d = info[r["study_id"]]
        r.update(organs=";".join(d["organs"]), merlin_split=d["merlin_split"],
                 **{f"{o}_group": d.get(f"{o}_group", "") for o in ORGANS.values()})
    cols = ["study_id", "organs", "kidney_group", "liver_group", "pancreas_group", "merlin_split",
            "orig_orientation", "spacing_x", "spacing_y", "spacing_z", "shape"]
    with open(can / "manifest.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    print(f"done: {len(rows)} CTs in {can}")


if __name__ == "__main__":
    main()
