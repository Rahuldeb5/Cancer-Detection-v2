#!/usr/bin/env python3
"""Stage 2 of the 303 Merlin candidate audit (task 1): 3D candidates, axial diameters and head/body/tail distances.

Input: the voxel cache from cache_candidates.py and an organ mask per scan.
  --organ totalseg : TotalSegmentator multilabel masks (the project's organ definition; default)
  --organ own      : 303's own pancreas (its _seg map, labels 1 and 2). Sensitivity check only.
Output: one row per candidate (26-connected component) per margin threshold -> <out>/candidates_<organ>.csv,
        one row per scan for the organ -> <out>/organ_<organ>.csv.

Thresholds are on 303's saved margin m = min(lesion - background, lesion - pancreas logit); sigmoid(m)/2 <= P(lesion) <= sigmoid(m):
  faint  m > -6.907  every voxel with P > 0.001 (plus some 0.0005-0.001); the CONTEXT.md candidate rule
  sure   m > -6.213  only voxels with P > 0.001 for certain
  p01 / p10          m > logit(0.01) / logit(0.1)
  binary m > 0       303's own pseudo-mask
Diameter: largest in-plane distance between voxel centres over all axial slices (same as scripts/qc_train_masks.py).

Head/body/tail rule: g = 1 - d_tail / max(d_tail), d_tail = geodesic distance inside the pancreas (3 mm grid) to the tail tip
(the point of the left half farthest from the rightmost point). head g < 0.40, body 0.40-0.64, tail >= 0.64. Cuts were fitted
on 75 AbdomenAtlas scans and tested on 75 others (see notes/audit_303_merlin/README.md). Pancreas pieces >= 1 cm3 are
bridged, because TotalSeg can split a pancreas at a tumour.
"""
import argparse
import re
from multiprocessing import Pool
from pathlib import Path

import cc3d
import nibabel as nib
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, dijkstra
from scipy.spatial import ConvexHull, QhullError, cKDTree

THR = {"faint": -6907, "sure": -6213, "p01": -4595, "p10": -2197, "binary": 0}  # margin x 1000
CUTS = (0.40, 0.64)
DILATE_MM = 20.0
MIN_PANCREAS_CM3 = 5.0  # below this TotalSeg is treated as having missed the pancreas


def max_pairwise(p):
    if len(p) < 2:
        return 0.0
    if len(p) > 3:
        try:
            p = p[ConvexHull(p).vertices]
        except (QhullError, ValueError):
            pass
    return float(np.sqrt(((p[:, None] - p[None]) ** 2).sum(-1)).max())


def axial_diameter(ijk, sp):
    order = np.argsort(ijk[:, 2], kind="stable")
    s = ijk[order]
    cut = np.flatnonzero(np.diff(s[:, 2])) + 1
    return max(max_pairwise(p[:, :2] * sp[:2]) for p in np.split(s, cut))


def organ_points(path, organ):
    """Voxel indices (n, 3) of the pancreas."""
    img = nib.load(path)
    a = np.asanyarray(img.dataobj)
    if organ == "totalseg":
        txt = b"".join(bytes(e.get_content()) if isinstance(e.get_content(), (bytes, bytearray))
                       else str(e.get_content()).encode() for e in img.header.extensions).decode(errors="ignore")
        v = re.search(r'Key="(\d+)"[^>]*>\s*(?:<!\[CDATA\[)?pancreas', txt)
        assert v, "no pancreas entry in the label map"
        m = a == int(v.group(1))
    else:
        m = a > 0
    flat = np.flatnonzero(m.ravel(order="F"))
    return np.stack(np.unravel_index(flat, a.shape, order="F"), 1), img


def subsegments(vox, sp):
    """-> segment 0/1/2 (head/body/tail) per voxel of the kept pancreas pieces, kept voxels, n pieces."""
    step = np.maximum(1, np.round(3 / sp).astype(int))
    q, inv = np.unique(vox // step, axis=0, return_inverse=True)
    inv = inv.ravel()
    x = (q + 0.5) * step * sp
    pr = cKDTree(x).query_pairs(1.01 * np.linalg.norm(step * sp), output_type="ndarray")
    n = len(x)
    g = coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(n, n))
    _, lab = connected_components(g, directed=False)
    vol = np.bincount(lab, weights=np.bincount(inv)) * np.prod(sp) / 1000
    keep = [c for c in np.argsort(-vol) if vol[c] >= 1.0] or [int(np.argmax(vol))]
    e = [pr]
    joined = np.flatnonzero(lab == keep[0])
    rest = list(keep[1:])
    while rest:  # bridge pieces with their nearest pair of points
        best = min(((*_nearest(x, joined, np.flatnonzero(lab == c)), c) for c in rest), key=lambda t: t[0])
        e.append(np.array([[best[1], best[2]]]))
        joined = np.r_[joined, np.flatnonzero(lab == best[3])]
        rest.remove(best[3])
    e = np.concatenate(e)
    w = np.linalg.norm(x[e[:, 0]] - x[e[:, 1]], axis=1)
    g = coo_matrix((w, (e[:, 0], e[:, 1])), shape=(n, n)).tocsr()
    ok = np.isin(lab, keep)
    xo = np.where(ok, x[:, 0], -np.inf)
    d0 = dijkstra(g, directed=False, indices=int(np.argmax(xo)))  # RAS: +x = patient right = head side
    d0[~ok | (x[:, 0] >= np.median(x[ok, 0]))] = -1
    dt = dijkstra(g, directed=False, indices=int(np.argmax(d0)))
    f = 1 - dt / dt[ok].max()
    seg = np.digitize(f, CUTS)
    kv = ok[inv]
    return seg[inv][kv], vox[kv], len(keep)


def _nearest(x, a, b):
    d, i = cKDTree(x[a]).query(x[b])
    j = int(np.argmin(d))
    return float(d[j]), int(a[i[j]]), int(b[j])


def one(job):
    sid, cache, organ_path, organ, fallback = job
    rows, o = [], dict(study_id=sid, error="")
    try:
        z = np.load(cache)
        shape, aff = tuple(z["shape"]), z["affine"]
        sp = np.linalg.norm(aff[:3, :3], axis=0)
        vv = float(np.prod(sp)) / 1000
        pts, img = organ_points(organ_path, organ)
        assert img.shape == shape and np.allclose(img.affine, aff, atol=1e-2), "organ grid != CT grid"
        o.update(pancreas_cm3=len(pts) * vv, organ_source=organ)
        if fallback is not None and len(pts) * vv < MIN_PANCREAS_CM3:  # TotalSeg missed the pancreas
            own, oimg = organ_points(fallback, "own")
            if len(own) > len(pts):
                assert oimg.shape == shape, "fallback grid != CT grid"
                pts = own
                o.update(pancreas_cm3=len(pts) * vv, organ_source="own (fallback)", totalseg_cm3=o["pancreas_cm3"])
        trees = {}
        if len(pts) * vv >= 1:
            seg, kept, o["pieces"] = subsegments(pts, sp)
            for k, name in enumerate(("head", "body", "tail")):
                o[f"{name}_cm3"] = float((seg == k).sum() * vv)
                if (seg == k).any():
                    trees[name] = cKDTree(kept[seg == k] * sp)
        ijk = np.stack(np.unravel_index(z["idx"].astype(np.int64), shape, order="F"), 1)
        raw = z["raw"]
        if len(ijk):
            lo = ijk.min(0)
            D = {n: (trees[n].query(ijk * sp)[0] if n in trees else np.full(len(ijk), np.inf)) for n in ("head", "body", "tail")}
            vol = np.full(ijk.max(0) - lo + 1, -32768, np.int16)
            vol[tuple((ijk - lo).T)] = raw
            for tname, t in THR.items():
                lab = cc3d.connected_components(vol > t, connectivity=26)[tuple((ijk - lo).T)]
                order = np.argsort(lab, kind="stable")
                groups = np.split(order, np.flatnonzero(np.diff(lab[order])) + 1)
                for gi in groups:
                    if lab[gi[0]] == 0:
                        continue
                    c = ijk[gi]
                    r = dict(study_id=sid, threshold=tname, n_vox=len(gi), volume_cm3=len(gi) * vv,
                             axial_diameter_mm=axial_diameter(c, sp), max_margin=raw[gi].max() / 1000,
                             mean_margin=float(raw[gi].mean()) / 1000)
                    r.update(zip(("x_mm", "y_mm", "z_mm"), aff[:3, :3] @ c.mean(0) + aff[:3, 3]))
                    for n in D:
                        r[f"dist_{n}_mm"] = float(D[n][gi].min())
                        r[f"frac_in_{n}"] = float((D[n][gi] <= DILATE_MM).mean())
                    rows.append(r)
    except Exception as e:  # noqa: BLE001 - reported in organ_*.csv
        o["error"] = repr(e)
    return rows, o


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--organ", choices=["totalseg", "own"], default="totalseg")
    ap.add_argument("--organ_dir", type=Path, required=True)
    ap.add_argument("--fallback_dir", type=Path, help="303's _seg maps, used when TotalSeg finds < 5 cm3 of pancreas (flagged)")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args()
    sfx = ".nii.gz" if a.organ == "totalseg" else "_seg.nii.gz"
    jobs = [(c.stem, c, a.organ_dir / f"{c.stem}{sfx}", a.organ,
             a.fallback_dir / f"{c.stem}_seg.nii.gz" if a.fallback_dir else None) for c in sorted(a.cache.glob("*.npz")) if ".tmp" not in c.name]
    todo = [j for j in jobs if j[2].exists()]
    print(f"{len(jobs)} cached scans, {len(todo)} with an organ mask", flush=True)
    rows, orgs = [], []
    with Pool(a.workers) as p:
        for r, o in p.imap_unordered(one, todo, chunksize=4):
            rows += r
            orgs.append(o)
    a.out.mkdir(parents=True, exist_ok=True)
    c = pd.DataFrame(rows).sort_values(["study_id", "threshold", "n_vox"], ascending=[True, True, False])
    c.insert(2, "candidate", c.groupby(["study_id", "threshold"]).cumcount() + 1)
    c.to_csv(a.out / f"candidates_{a.organ}.csv", index=False, float_format="%.4g")
    g = pd.DataFrame(orgs).sort_values("study_id")
    g.to_csv(a.out / f"organ_{a.organ}.csv", index=False, float_format="%.5g")
    print("organ source", g.organ_source.value_counts().to_dict(), "| fallback:", g[g.organ_source != a.organ].study_id.tolist())
    print("errors", g[g.error != ""][["study_id", "error"]].values.tolist())
    print(c.groupby("threshold").agg(scans=("study_id", "nunique"), candidates=("study_id", "size")))
