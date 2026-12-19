#!/usr/bin/env python3
"""Build nnU-Net v2 raw datasets (CT only -> binary lesion label) for one labeled seed.

For every organ, one dataset  Dataset1{seed}{k}_Seed{seed}{Organ}  (k: 1=kidney, 2=liver, 3=pancreas)
is created under $nnUNet_raw with:
    imagesTr/<ID>_0000.nii.gz  -> symlink to <root>/ct_canonical/<ID>_0000.nii.gz
    labelsTr/<ID>.nii.gz       uint8 {0,1}
    dataset.json, manifest.csv

Format handling (see CONTEXT.md §1):
  * CTs are reoriented to RAS canonical (CT affine is authoritative), kept int16.
  * Masks are binarised with  np.asanyarray(dataobj) > 0.5  (handles int8 -128/127 + slope/inter),
    reoriented with the CT's orientation transform and written with the CT's canonical affine.
  * Scans > --max-voxels (default 300M) are z-downsampled to --target-z (2.5 mm) by slab averaging;
    only whole-body outliers hit this (BDMAP_00000281). Noted in manifest.csv.
  * Lesion rows must have a non-empty mask < 30 % of the volume; healthy rows are logged if non-empty.

Re-runnable: canonical CTs and labels that already exist are skipped (writes are atomic).

Usage:
    python src/nnunet/prepare_nnunet_raw.py --seed 0 [--organs kidney liver pancreas] [--workers 3]
"""
import argparse
import csv
import json
import os
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import nibabel as nib
import numpy as np

REPO = Path(__file__).resolve().parents[2]
DATA_ROOT = Path("/home/rahuldeb5/datasets/AbdomenAtlasFiltered")
DEFAULT_ROOT = Path("/home/rahuldeb5/models/Cancer-Detection-v2/nnUNetv2")

ORGANS = {  # organ -> (dataset digit, lesion mask file stem)
    "kidney": (1, "kidney_lesion"),
    "liver": (2, "liver_lesion"),
    "pancreas": (3, "pancreatic_lesion"),
}
MAX_FG_FRAC = 0.30


def dataset_name(seed: int, organ: str) -> str:
    k = ORGANS[organ][0]
    return f"Dataset1{seed}{k}_Seed{seed}{organ.capitalize()}"


def _save_atomic(img: nib.Nifti1Image, path: Path) -> None:
    tmp = path.with_name(path.name.replace(".nii.gz", ".tmp.nii.gz"))
    nib.save(img, tmp)
    os.replace(tmp, path)


def _make_img(arr: np.ndarray, aff: np.ndarray, dtype) -> nib.Nifti1Image:
    img = nib.Nifti1Image(arr.astype(dtype, copy=False), aff)
    img.header.set_data_dtype(dtype)
    img.header.set_xyzt_units("mm", "sec")
    img.set_qform(aff, code=1)
    img.set_sform(aff, code=1)
    return img


def _z_edges(n_in: int, n_out: int) -> np.ndarray:
    return np.round(np.linspace(0, n_in, n_out + 1)).astype(int)


def z_box_resample(arr: np.ndarray, n_out: int, is_mask: bool) -> np.ndarray:
    """Average consecutive axial slices (axis 2) into n_out thick slabs, slab by slab (low memory).

    CT: mean HU per slab (like a thick-slice reconstruction), kept int16.
    Mask: fraction of the slab that is foreground > 0.5 (nnU-Net-style linear seg resampling).
    """
    e = _z_edges(arr.shape[2], n_out)
    out = np.empty(arr.shape[:2] + (n_out,), dtype=bool if is_mask else np.int16)
    for k in range(n_out):
        slab = arr[:, :, e[k]:e[k + 1]].mean(axis=2, dtype=np.float32)
        out[:, :, k] = slab > 0.5 if is_mask else np.rint(slab)
    return out


def z_resample_plan(shape, spacing_z: float, max_voxels: float, target_z: float):
    """Return n_out (number of output slices) if this scan must be z-downsampled, else None."""
    if np.prod(shape) <= max_voxels or spacing_z >= target_z:
        return None
    return max(1, int(round(shape[2] * spacing_z / target_z)))


def process_case(bid: str, rows: list[dict], ct_dir: str, targets: dict,
                 max_voxels: float, target_z: float) -> list[dict]:
    """Canonicalise one CT (once) and write one label per (organ) row for that CT.

    targets: {organ: (images_dir, labels_dir)}; the CT is symlinked into images_dir.

    Scans with more than max_voxels voxels (only whole-body thin-slice outliers such as
    BDMAP_00000281, 583M voxels) are additionally z-downsampled to ~target_z mm, because
    nnU-Net preprocessing of them needs >20 GB RAM. target_z = nnU-Net's own target z spacing.
    """
    ct_path = DATA_ROOT / "image_only" / bid / "ct.nii.gz"
    ct_img = nib.load(ct_path)
    ornt = nib.orientations.io_orientation(ct_img.affine)
    orig_code = "".join(nib.aff2axcodes(ct_img.affine))
    canon_aff = ct_img.affine @ nib.orientations.inv_ornt_aff(ornt, ct_img.shape)
    spacing = np.linalg.norm(canon_aff[:3, :3], axis=0)
    canon_shape = tuple(int(ct_img.shape[int(a)]) for a in ornt[:, 0])

    n_out = z_resample_plan(canon_shape, spacing[2], max_voxels, target_z)
    resample_note = ""
    out_aff, out_shape, out_spacing = canon_aff, canon_shape, spacing
    if n_out is not None:
        r = canon_shape[2] / n_out
        T = np.eye(4)
        T[2, 2], T[2, 3] = r, (r - 1) / 2          # slab k centre = input index k*r + (r-1)/2
        out_aff = canon_aff @ T
        out_shape = canon_shape[:2] + (n_out,)
        out_spacing = np.linalg.norm(out_aff[:3, :3], axis=0)
        resample_note = (f"z-downsampled {canon_shape[2]}x{spacing[2]:.3g}mm -> "
                         f"{n_out}x{out_spacing[2]:.3g}mm (slab mean; >{max_voxels / 1e6:.0f}M voxels)")
        print(f"{bid}: {resample_note}")

    out_ct = Path(ct_dir) / f"{bid}_0000.nii.gz"
    if not out_ct.exists() or tuple(nib.load(out_ct).shape) != out_shape:
        ct = np.asanyarray(ct_img.dataobj.get_unscaled())
        assert ct.dtype == np.int16, f"{bid}: CT dtype {ct.dtype}"
        ct = nib.orientations.apply_orientation(ct, ornt)
        assert ct.shape == canon_shape
        if n_out is not None:
            ct = z_box_resample(ct, n_out, is_mask=False)
        _save_atomic(_make_img(np.ascontiguousarray(ct), out_aff, np.int16), out_ct)
        del ct

    out = []
    for r in rows:
        organ = r["organ"]
        images_dir, labels_dir = (Path(d) for d in targets[organ])
        lab_path = labels_dir / f"{bid}.nii.gz"
        link = images_dir / f"{bid}_0000.nii.gz"

        m_img = nib.load(DATA_ROOT / "mask_only" / bid / "segmentations" / f"{ORGANS[organ][1]}.nii.gz")
        if m_img.shape != ct_img.shape:
            raise ValueError(f"{bid}/{organ}: mask shape {m_img.shape} != CT shape {ct_img.shape}")
        m = np.asanyarray(m_img.dataobj) > 0.5
        n_fg = int(m.sum())
        frac = n_fg / m.size
        healthy = r["label"].strip().lower() == "healthy"
        note = ""
        if healthy:
            if n_fg:
                note = f"healthy row has {n_fg} lesion voxels"
                print(f"WARNING {bid}/{organ}: {note}")
        else:
            if n_fg == 0:
                raise ValueError(f"{bid}/{organ}: lesion row but empty lesion mask")
            if frac > MAX_FG_FRAC:
                raise ValueError(f"{bid}/{organ}: lesion fraction {frac:.3f} > {MAX_FG_FRAC}")

        if not lab_path.exists() or tuple(nib.load(lab_path).shape) != out_shape:
            m = nib.orientations.apply_orientation(m, ornt)
            if n_out is not None:
                m = z_box_resample(m, n_out, is_mask=True)
                if not healthy and not m.any():
                    raise ValueError(f"{bid}/{organ}: lesion vanished after z-downsampling")
            _save_atomic(_make_img(np.ascontiguousarray(m), out_aff, np.uint8), lab_path)
        del m

        if link.is_symlink() or link.exists():
            link.unlink()
        link.symlink_to(os.path.relpath(out_ct, link.parent))  # relative: survives copying to deep

        out.append({
            "organ": organ, "BDMAP ID": bid, "label": r["label"],
            "orig_orientation": orig_code,
            "spacing_x": round(float(out_spacing[0]), 4), "spacing_y": round(float(out_spacing[1]), 4),
            "spacing_z": round(float(out_spacing[2]), 4),
            "shape": "x".join(map(str, out_shape)),
            # lesion size measured on the original (full-resolution) mask
            "lesion_voxels": n_fg, "lesion_cm3": round(n_fg * float(np.prod(spacing)) / 1000, 2),
            "note": "; ".join(x for x in (note, resample_note) if x),
        })
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--organs", nargs="+", default=list(ORGANS), choices=list(ORGANS))
    ap.add_argument("--root", type=Path, default=DEFAULT_ROOT)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--max-voxels", type=float, default=300e6,
                    help="scans above this many voxels are z-downsampled (nnU-Net preprocessing OOMs on them)")
    ap.add_argument("--target-z", type=float, default=2.5,
                    help="z spacing (mm) for oversized scans; = nnU-Net 3d_fullres target z spacing")
    args = ap.parse_args()

    raw_root = Path(os.environ.get("nnUNet_raw", args.root / "nnUNet_raw"))
    ct_dir = args.root / "ct_canonical"
    ct_dir.mkdir(parents=True, exist_ok=True)

    rows = [r for r in csv.DictReader(open(REPO / "data" / f"iid_train_labeled_seed{args.seed}.csv"))
            if r["organ"] in args.organs]
    by_id = defaultdict(list)
    for r in rows:
        by_id[r["BDMAP ID"]].append(r)
    targets = {}
    for organ in args.organs:
        ds = raw_root / dataset_name(args.seed, organ)
        targets[organ] = (str(ds / "imagesTr"), str(ds / "labelsTr"))
        for d in targets[organ]:
            Path(d).mkdir(parents=True, exist_ok=True)
    print(f"seed {args.seed}: {len(rows)} rows, {len(by_id)} unique CTs, organs {args.organs}")

    results, failures = [], []
    with ProcessPoolExecutor(args.workers) as ex:
        futs = {ex.submit(process_case, bid, rs, str(ct_dir), targets,
                          args.max_voxels, args.target_z): bid
                for bid, rs in sorted(by_id.items())}
        for i, f in enumerate(as_completed(futs), 1):
            bid = futs[f]
            try:
                results.extend(f.result())
            except Exception as e:  # noqa: BLE001
                failures.append((bid, repr(e)))
                print(f"FAILED {bid}: {e!r}")
            if i % 10 == 0 or i == len(futs):
                print(f"  {i}/{len(futs)} cases done", flush=True)

    if failures:
        raise SystemExit(f"{len(failures)} cases failed: {failures}")

    for organ in args.organs:
        ds = raw_root / dataset_name(args.seed, organ)
        man = sorted((r for r in results if r["organ"] == organ), key=lambda r: r["BDMAP ID"])
        with open(ds / "manifest.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(man[0]))
            w.writeheader()
            w.writerows(man)
        dj = {
            "channel_names": {"0": "CT"},
            "labels": {"background": 0, "lesion": 1},
            "numTraining": len(man),
            "file_ending": ".nii.gz",
            "name": dataset_name(args.seed, organ),
            "description": f"AbdomenAtlas3.0Mini IID_train labeled seed {args.seed}, {organ} lesion, CT only, RAS-canonicalised",
        }
        with open(ds / "dataset.json", "w") as fh:
            json.dump(dj, fh, indent=2)
        n_les = sum(r["lesion_voxels"] > 0 for r in man)
        print(f"{ds.name}: {len(man)} cases ({n_les} with lesion voxels)")


if __name__ == "__main__":
    main()
