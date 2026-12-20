#!/usr/bin/env python3
"""Prepare AbdomenAtlas test scans for one organ exactly like the training / val data (prepare_nnunet_raw.process_case).

Writes  <root>/test_set/<organ>[_<subset>]/
            ct_canonical/<ID>_0000.nii.gz   RAS canonical CT, int16 (real files)
            images/<ID>_0000.nii.gz         symlinks -> ct_canonical (predict_compact input)
            labels/<ID>.nii.gz              uint8 {0,1} lesion label, written with the CT's canonical affine
            test.csv                        the selected rows of data/iid_test.csv (verbatim)
            manifest.csv                    orientation / spacing / shape / lesion voxels per case

Usage:
    python src/nnunet/prepare_test.py --organ pancreas --label lesion   # only the scans with an <organ> lesion
    python src/nnunet/prepare_test.py --organ pancreas --label healthy --sample 110 --sample_seed 0
        # -> test_set/pancreas_healthy110_s0 (random sample, same scans for every model)
    python src/nnunet/prepare_test.py --csv data/iid_test_pancreas_supplement.csv --organ pancreas --label lesion \
        --exclude data/iid_test_pancreas_supplement_exclude.csv --name pancreas_lesion_supp
        # -> test_set/pancreas_lesion_supp (IID_train scans added to the test set on 2026-12-20)
"""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from prepare_nnunet_raw import DEFAULT_ROOT, ORGANS, REPO, process_case


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--csv", type=Path, default=REPO / "data" / "iid_test.csv")
    ap.add_argument("--organ", required=True, choices=list(ORGANS))
    ap.add_argument("--label", choices=["lesion", "healthy"], help="only rows with this label (default: all)")
    ap.add_argument("--sample", type=int, help="random sample of this many rows (after filtering)")
    ap.add_argument("--sample_seed", type=int, default=0)
    ap.add_argument("--root", type=Path, default=DEFAULT_ROOT)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--name", help="output folder name under test_set/ (default: <organ>[_<label>][<sample>_s<seed>])")
    ap.add_argument("--exclude", type=Path, help="CSV with a 'BDMAP ID' column: rows to leave out (e.g. not downloadable)")
    args = ap.parse_args()

    rows = [r for r in csv.DictReader(open(args.csv)) if r["organ"] == args.organ
            and (args.label is None or r["label"] == args.label)]
    assert len({r["BDMAP ID"] for r in rows}) == len(rows), "duplicate IDs"
    if args.exclude:
        drop = {r["BDMAP ID"] for r in csv.DictReader(open(args.exclude))}
        n0 = len(rows)
        rows = [r for r in rows if r["BDMAP ID"] not in drop]
        print(f"--exclude: dropped {n0 - len(rows)} of {n0} rows", flush=True)
    name = args.organ + (f"_{args.label}" if args.label else "")
    if args.sample:
        idx = np.random.default_rng(args.sample_seed).choice(len(rows), args.sample, replace=False)
        rows = [rows[i] for i in sorted(idx)]
        name += f"{args.sample}_s{args.sample_seed}"
    name = args.name or name
    base = args.root / "test_set" / name
    ct_dir, images, labels = base / "ct_canonical", base / "images", base / "labels"
    for d in (ct_dir, images, labels):
        d.mkdir(parents=True, exist_ok=True)
    with open(base / "test.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} {args.organ} rows -> {base}", flush=True)

    out = []
    with ProcessPoolExecutor(args.workers) as ex:
        futs = {ex.submit(process_case, r["BDMAP ID"], [r], str(ct_dir), {args.organ: (str(images), str(labels))},
                          300e6, 2.5): r["BDMAP ID"] for r in rows}
        for k, f in enumerate(as_completed(futs), 1):
            out += f.result()
            if k % 10 == 0 or k == len(rows):
                print(f"[{k}/{len(rows)}]", flush=True)
    # images/ links point at absolute local paths; make them relative so the folder can be copied anywhere
    for p in images.glob("*_0000.nii.gz"):
        p.unlink()
        p.symlink_to(Path("..") / "ct_canonical" / p.name)
    out.sort(key=lambda r: r["BDMAP ID"])
    with open(base / "manifest.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    print(f"wrote {base / 'manifest.csv'}")


if __name__ == "__main__":
    main()
