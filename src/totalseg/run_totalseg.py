#!/usr/bin/env python3
"""Organ masks (liver, pancreas, kidneys) with TotalSegmentator -- organ classes ONLY.

Research constraint: no lesion information from outside models may enter the pipeline. So:
  * only the 'total' task is ever run (no liver_vessels / liver_lesions / kidney_cysts / lung_nodules / ...),
  * only liver, pancreas, kidney_left, kidney_right are saved (--roi_subset),
  * every output is checked: its label map must contain only those classes. Anything else
    (e.g. kidney_cyst_*) -> write STOP_UNEXPECTED_LABELS.txt and exit with code 2.

Runs in its own venv (TotalSegmentator pins its own nnunetv2/torch). Usage stats must be disabled
in $TOTALSEG_HOME_DIR/config.json before the first run ("send_usage_stats": false).

Per input <ID>_0000.nii.gz (or <ID>.nii.gz) writes
    <output_dir>/masks/<ID>.nii.gz        multilabel (--ml), same grid as the input
    <output_dir>/reports/<ID>.json        TotalSegmentator run report (--report)
    <output_dir>/timing.csv               seconds per case
    <output_dir>/failures.log             failed cases (the run continues)
Cases whose verified output already exists are skipped, so the job can be resumed. Existing outputs that are
broken are redone; existing outputs with unexpected labels stop the run like new ones (the file is kept).

Usage:
    CUDA_VISIBLE_DEVICES=2 python run_totalseg.py --input_dir CTs/ --output_dir out/ --device gpu [--ids a b] [--limit 5]
"""
import argparse
import csv
import subprocess
import sys
import time
import traceback
from pathlib import Path

import nibabel as nib
import numpy as np
from totalsegmentator.nifti_ext_header import load_multilabel_nifti

TASK = "total"  # the only task this script will ever run
ORGANS = ["liver", "pancreas", "kidney_left", "kidney_right"]
FORBIDDEN_WORDS = ("lesion", "tumor", "tumour", "cyst", "nodule", "vessel", "cancer", "mass")


def case_id(p: Path) -> str:
    name = p.name[: -len(".nii.gz")]
    return name[: -len("_0000")] if name.endswith("_0000") else name


def verify(out_path: Path, in_path: Path) -> dict:
    """Return {label name: voxel count}; raise ValueError on unexpected labels or geometry mismatch."""
    img, label_map = load_multilabel_nifti(out_path)
    names = {int(k): v for k, v in label_map.items()}
    bad = [n for n in names.values() if n not in ORGANS or any(w in n.lower() for w in FORBIDDEN_WORDS)]
    if bad:
        raise ValueError(f"UNEXPECTED_LABELS {bad} in {out_path}")
    data = np.asanyarray(img.dataobj)
    values = set(np.unique(data).tolist()) - {0}
    if not values <= set(names):
        raise ValueError(f"UNEXPECTED_LABELS values {sorted(values - set(names))} not in label map {names}")
    ref = nib.load(in_path)
    if img.shape != ref.shape or not np.allclose(img.affine, ref.affine, atol=1e-3):
        raise ValueError(f"geometry mismatch: {img.shape} vs {ref.shape}")
    return {names[v]: int((data == v).sum()) for v in sorted(names)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input_dir", type=Path, required=True)
    ap.add_argument("--output_dir", type=Path, required=True)
    ap.add_argument("--device", default="gpu", help="gpu, gpu:X or cpu (TotalSegmentator syntax)")
    ap.add_argument("--ids", nargs="*", help="only these case IDs")
    ap.add_argument("--limit", type=int, help="stop after this many processed cases (pilot runs)")
    ap.add_argument("--totalseg_bin", default=str(Path(sys.executable).with_name("TotalSegmentator")))
    args = ap.parse_args()

    masks, reports = args.output_dir / "masks", args.output_dir / "reports"
    masks.mkdir(parents=True, exist_ok=True)
    reports.mkdir(parents=True, exist_ok=True)
    stop_file = args.output_dir / "STOP_UNEXPECTED_LABELS.txt"
    if stop_file.exists():
        sys.exit(f"{stop_file} exists -- resolve it before running again")

    inputs = sorted(args.input_dir.glob("*.nii.gz"))
    if args.ids:
        wanted = set(args.ids)
        inputs = [p for p in inputs if case_id(p) in wanted]
        missing = wanted - {case_id(p) for p in inputs}
        if missing:
            sys.exit(f"inputs not found for {sorted(missing)}")
    print(f"{len(inputs)} inputs", flush=True)

    def stop(bid, e):
        stop_file.write_text(f"{bid}: {e}\n")
        print(f"STOP {bid}: {e}", flush=True)
        sys.exit(2)

    timing_path = args.output_dir / "timing.csv"
    new_timing = not timing_path.exists()
    n_done = 0
    with open(timing_path, "a", newline="") as tf, open(args.output_dir / "failures.log", "a") as ff:
        tw = csv.writer(tf)
        if new_timing:
            tw.writerow(["BDMAP ID", "seconds", "shape", *[f"{o}_voxels" for o in ORGANS]])
        for p in inputs:
            bid = case_id(p)
            out = masks / f"{bid}.nii.gz"
            if out.exists():
                try:
                    verify(out, p)
                    continue  # already done
                except Exception as e:  # noqa: BLE001 - redo broken outputs
                    if "UNEXPECTED_LABELS" in str(e):
                        stop(bid, e)
                    out.unlink()
            if args.limit is not None and n_done >= args.limit:
                break
            tmp = masks / f"{bid}.tmp.nii.gz"
            cmd = [args.totalseg_bin, "-i", str(p), "-o", str(tmp), "-ta", TASK,
                   "-rs", *ORGANS, "--robust_crop", "--ml", "-d", args.device,
                   "--report", str(reports / f"{bid}.json")]
            t0 = time.time()
            try:
                r = subprocess.run(cmd, capture_output=True, text=True)
                if r.returncode != 0:
                    raise RuntimeError(f"exit {r.returncode}: {r.stderr[-2000:]}")
                counts = verify(tmp, p)
                tmp.rename(out)
            except ValueError as e:
                if "UNEXPECTED_LABELS" in str(e):
                    stop(bid, e)
                ff.write(f"{bid}\t{e!r}\n"); ff.flush()
                print(f"FAILED {bid}: {e}", flush=True)
                continue
            except Exception as e:  # noqa: BLE001 - log and continue
                ff.write(f"{bid}\t{e!r}\n{traceback.format_exc()}\n"); ff.flush()
                print(f"FAILED {bid}: {e}", flush=True)
                continue
            dt = time.time() - t0
            n_done += 1
            tw.writerow([bid, round(dt, 1), "x".join(map(str, nib.load(p).shape)),
                         *[counts.get(o, 0) for o in ORGANS]])
            tf.flush()
            print(f"{bid}: {dt:.1f} s  {counts}", flush=True)


if __name__ == "__main__":
    main()
