#!/usr/bin/env python3
"""Stage 1 of the 303 Merlin candidate audit (task 1): cache every faint-candidate voxel of every pancreas scan.

Reads Dataset303's saved Merlin output (<id>_logit.nii.gz = lesion margin x 1000 as int16, <id>.nii.gz = binary mask) and
writes <out>/cache/<id>.npz: flat (Fortran-order) voxel indices and raw margins of all voxels with margin > -6.907 (CONTEXT.md candidate
rule; a superset of P(lesion) > 0.001), plus shape and the canonical CT affine. No organ mask is needed here.
Checks per scan: mask == (margin > 0), prediction grid == CT grid. Writes <out>/stage1.csv. Resumable.

    .venv/bin/python src/audit/cache_candidates.py --out nnUNetv2/audit_303_merlin --workers 6      (deep, repo root)
"""
import argparse
import gzip
from multiprocessing import Pool
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd

NN = Path("nnUNetv2")
PRED = NN / "merlin_predictions/pancreas/Dataset303_Seed0PancreasOrganMC__nnUNetTrainer_250epochs__seg"
CTS = NN / "merlin_pool/pancreas"
RAW_THR = -6907  # margin > -6.907


def stream(path, dtype, chunk_vox):
    """Yield (flat Fortran offset, voxels) slab by slab, so a worker needs tens of MB instead of > 1 GB."""
    hdr = nib.load(path)
    off, n = int(hdr.dataobj.offset), int(np.prod(hdr.shape))
    assert hdr.get_data_dtype() == dtype, (path, hdr.get_data_dtype())
    with gzip.open(path, "rb") as fh:
        fh.read(off)
        pos = 0
        while pos < n:
            k = min(chunk_vox, n - pos)
            buf = fh.read(k * dtype.itemsize)
            assert len(buf) == k * dtype.itemsize, f"truncated {path}"
            yield pos, np.frombuffer(buf, dtype)
            pos += k


def one(a):
    sid, out = a
    f = out / "cache" / f"{sid}.npz"
    try:
        if not f.exists():
            lp, mp, cp = PRED / f"{sid}_logit.nii.gz", PRED / f"{sid}.nii.gz", CTS / f"{sid}_0000.nii.gz"
            li, mi, ct = nib.load(lp), nib.load(mp), nib.load(cp)
            assert abs(float(li.dataobj.slope) - 0.001) < 1e-8 and li.dataobj.inter == 0
            grid_ok = (li.shape == ct.shape == mi.shape and np.allclose(li.affine, ct.affine, atol=1e-3)
                       and np.allclose(mi.affine, ct.affine, atol=1e-2))
            canonical = nib.aff2axcodes(ct.affine) == ("R", "A", "S")
            chunk = int(np.prod(li.shape[:2])) * 16
            idx, vals, n_mask, diff, raw_max = [], [], 0, 0, -32768
            for (pos, raw), (_, m) in zip(stream(lp, np.dtype("<i2"), chunk), stream(mp, np.dtype("u1"), chunk)):
                i = np.flatnonzero(raw > RAW_THR)
                idx.append((i + pos).astype(np.uint32))
                vals.append(raw[i])
                n_mask += int(np.count_nonzero(m))
                diff += int(((m > 0) != (raw > 0)).sum())
                raw_max = max(raw_max, int(raw.max()))
            tmp = f.with_name(f"{sid}.tmp.npz")
            np.savez(tmp, idx=np.concatenate(idx), raw=np.concatenate(vals), shape=np.array(li.shape), affine=ct.affine,
                     n_mask=n_mask, mask_diff=diff, grid_ok=grid_ok, canonical=canonical, raw_max=raw_max)
            tmp.rename(f)
        z = np.load(f)
        vox = abs(np.linalg.det(z["affine"][:3, :3])) / 1000
        return dict(study_id=sid, n_mask_vox=int(z["n_mask"]), mask_cm3=int(z["n_mask"]) * vox, n_faint_vox=len(z["idx"]),
                    faint_cm3=len(z["idx"]) * vox, mask_vs_margin_diff_vox=int(z["mask_diff"]), grid_ok=bool(z["grid_ok"]),
                    canonical=bool(z["canonical"]), max_margin=int(z["raw_max"]) / 1000, error="")
    except Exception as e:  # noqa: BLE001 - reported in stage1.csv
        return dict(study_id=sid, error=repr(e))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()
    (args.out / "cache").mkdir(parents=True, exist_ok=True)
    ids = sorted(p.name[: -len("_logit.nii.gz")] for p in PRED.glob("*_logit.nii.gz"))
    rows = []
    with Pool(args.workers, initializer=lambda: Path('/proc/self/oom_score_adj').write_text('900')) as pool:
        for i, r in enumerate(pool.imap_unordered(one, [(s, args.out) for s in ids], chunksize=2), 1):
            rows.append(r)
            if i % 100 == 0:
                print(i, "/", len(ids), flush=True)
    df = pd.DataFrame(rows).sort_values("study_id")
    df.to_csv(args.out / "stage1.csv", index=False)
    print(len(df), "scans | errors", (df.error != "").sum(), "| binary positive", (df.n_mask_vox > 0).sum(),
          "| any faint", (df.n_faint_vox > 0).sum(), "| bad grid", (~df.grid_ok.astype(bool)).sum(),
          "| not RAS", (~df.canonical.astype(bool)).sum(), "| mask/margin mismatch", (df.mask_vs_margin_diff_vox > 0).sum())
