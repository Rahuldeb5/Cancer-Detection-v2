#!/usr/bin/env python3
"""nnU-Net training-set preprocessing with low-memory resampling, RAM admission control and resume.

Per case it calls nnU-Net's own DefaultPreprocessor.run_case_save (exactly what nnUNetv2_preprocess runs in its
workers), but in workers where nnU-Net's separate-z resampling is replaced by lowmem_resample (exact, ~15 B/voxel
instead of ~80) and each case is admitted by memguard. With --stock the patch is NOT applied (stock nnU-Net code path,
used to verify equality).

Modes
  preprocess:  python preprocess_lowmem.py -d 403 [-np 2] [--ids_file F] [--out DIR] [--stock]
               (default out: $nnUNet_preprocessed/<dataset>/<data_identifier>; resumable via <out>/../_done_<name>.txt)
  link:        python preprocess_lowmem.py -d 403 --link_from <preprocessed dir of teacher> --ids_file real_ids.txt
               --repeat 5   -> <ID> and <ID>_r1.._r4 .b2nd/_seg.b2nd/.pkl symlinked to the teacher's files;
               also copies the teacher's dataset_fingerprint.json if the dataset has none (the trainer needs it)
  compare:     python preprocess_lowmem.py --compare DIR_A DIR_B --ids a b c   (exact: arrays and properties)
"""
import argparse
import multiprocessing
import os
import pickle
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from memguard import mem_slot, set_oom_priority  # noqa: E402

BYTES_PER_VOXEL = 20  # lowmem image (~15 B/voxel measured) + label resampling

_W = {}


def _init(stock: bool):
    set_oom_priority()
    if not stock:
        import lowmem_resample
        lowmem_resample.patch()
    import torch
    torch.set_num_threads(2)
    from nnunetv2.preprocessing.preprocessors.default_preprocessor import DefaultPreprocessor
    _W["pre"] = DefaultPreprocessor(verbose=False)


def _run(out_trunc, images, label, pm, cm, dj, stock):
    import nibabel as nib
    n_vox = float(np.prod(nib.load(images[0]).shape))
    t0 = time.time()
    if stock:
        _W["pre"].run_case_save(out_trunc, images, label, pm, cm, dj)
    else:
        with mem_slot(n_vox * BYTES_PER_VOXEL / 1e9):
            t1 = time.time()
            _W["pre"].run_case_save(out_trunc, images, label, pm, cm, dj)
            t0 = t1
    return time.time() - t0


def done_file(out: Path) -> Path:
    """Resume list kept NEXT TO the data folder: nnU-Net refuses folders with foreign file types."""
    return out.parent / f"_done_{out.name}.txt"


def load(dataset):
    from batchgenerators.utilities.file_and_folder_operations import load_json
    from nnunetv2.paths import nnUNet_preprocessed, nnUNet_raw
    from nnunetv2.utilities.file_path_utilities import maybe_convert_to_dataset_name
    name = maybe_convert_to_dataset_name(dataset)
    return name, Path(nnUNet_raw) / name, Path(nnUNet_preprocessed) / name, load_json


def preprocess(args):
    from nnunetv2.utilities.plans_handling.plans_handler import PlansManager
    from nnunetv2.utilities.utils import get_filenames_of_train_images_and_targets
    name, raw, pre, load_json = load(args.d)
    pm = PlansManager(load_json(str(pre / f"{args.plans}.json")))
    cm = pm.get_configuration(args.c)
    if not (pre / "dataset.json").exists():  # as nnUNetv2_preprocess does
        shutil.copy(raw / "dataset.json", pre / "dataset.json")
    dj = load_json(str(pre / "dataset.json"))
    if not (pre / "dataset_fingerprint.json").exists():
        print(f"WARNING: {pre}/dataset_fingerprint.json is missing; nnU-Net training will crash at the start "
              "without it (copy the teacher's, or use --link_from)", flush=True)
    out = args.out or pre / cm.data_identifier
    out.mkdir(parents=True, exist_ok=True)
    dataset = get_filenames_of_train_images_and_targets(str(raw), dj)
    ids = sorted(dataset)
    if args.ids_file:
        keep = set(args.ids_file.read_text().split())
        ids = [i for i in ids if i in keep]
    done_f = done_file(out)
    done = set(done_f.read_text().split()) if done_f.exists() else set()
    todo = [i for i in ids if i not in done]
    print(f"{name} {args.c}: {len(ids)} cases, {len(ids) - len(todo)} done, {len(todo)} to do -> {out} "
          f"({'STOCK nnU-Net resampling' if args.stock else 'lowmem resampling'}, {args.np} workers)", flush=True)
    t_start = time.time()
    ctx = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(args.np, mp_context=ctx, initializer=_init, initargs=(args.stock,)) as ex, \
            open(done_f, "a") as df:
        futs = {ex.submit(_run, str(out / i), dataset[i]["images"], dataset[i]["label"], pm, cm, dj, args.stock): i
                for i in todo}
        for n, f in enumerate(as_completed(futs), 1):
            i = futs[f]
            dt = f.result()
            df.write(i + "\n")
            df.flush()
            if n % 25 == 0 or n == len(todo) or n <= 3:
                el = time.time() - t_start
                print(f"[{n}/{len(todo)}] {i} {dt:.1f}s  elapsed {el / 60:.1f} min, "
                      f"eta {el / n * (len(todo) - n) / 60:.0f} min", flush=True)


def link(args):
    name, raw, pre, load_json = load(args.d)
    from nnunetv2.utilities.plans_handling.plans_handler import PlansManager
    cm = PlansManager(load_json(str(pre / f"{args.plans}.json"))).get_configuration(args.c)
    out = args.out or pre / cm.data_identifier
    out.mkdir(parents=True, exist_ok=True)
    src = args.link_from.resolve()
    fp = pre / "dataset_fingerprint.json"
    if not fp.exists():
        shutil.copyfile(src.parent / "dataset_fingerprint.json", fp)
        print(f"copied dataset_fingerprint.json from {src.parent}", flush=True)
    n = 0
    with open(done_file(out), "a") as df:
        for i in args.ids_file.read_text().split():
            for cid in [i] + [f"{i}_r{j}" for j in range(1, args.repeat)]:
                for suf in (".b2nd", "_seg.b2nd", ".pkl"):
                    t = src / f"{i}{suf}"
                    assert t.exists(), t
                    lnk = out / f"{cid}{suf}"
                    if lnk.is_symlink() or lnk.exists():
                        lnk.unlink()
                    lnk.symlink_to(os.path.relpath(t, out))
                df.write(cid + "\n")
                n += 1
    print(f"linked {n} case IDs in {out} -> {src}", flush=True)


def _eq(a, b, path="props"):
    if isinstance(a, dict):
        assert isinstance(b, dict) and set(a) == set(b), f"{path}: keys {set(a) ^ set(b)}"
        for k in a:
            _eq(a[k], b[k], f"{path}[{k!r}]")
    elif isinstance(a, (list, tuple)) and not (len(a) and isinstance(a[0], (int, float, np.number))):
        assert len(a) == len(b), f"{path}: len {len(a)} != {len(b)}"
        for k, (x, y) in enumerate(zip(a, b)):
            _eq(x, y, f"{path}[{k}]")
    else:
        x, y = np.asarray(a), np.asarray(b)
        assert x.shape == y.shape and np.array_equal(x, y), f"{path}: differs"


def compare(args):
    import blosc2
    a_dir, b_dir = map(Path, args.compare)
    ok = True
    for i in args.ids:
        try:
            for suf in (".b2nd", "_seg.b2nd"):
                x, y = blosc2.open(str(a_dir / f"{i}{suf}"), mode="r")[:], blosc2.open(str(b_dir / f"{i}{suf}"), mode="r")[:]
                assert x.dtype == y.dtype and x.shape == y.shape, f"{suf}: {x.dtype}{x.shape} vs {y.dtype}{y.shape}"
                nd = int((x != y).sum())
                assert nd == 0, f"{suf}: {nd} voxels differ (max |d| {np.abs(x.astype(float) - y).max()})"
                print(f"  {i}{suf}: {x.dtype} {x.shape} identical", flush=True)
            pa, pb = (pickle.load(open(d / f"{i}.pkl", "rb")) for d in (a_dir, b_dir))
            _eq(pa, pb)
            print(f"  {i}.pkl: identical ({', '.join(sorted(pa))})", flush=True)
        except AssertionError as e:
            ok = False
            print(f"  {i}: DIFFERENT - {e}", flush=True)
    print("ALL IDENTICAL" if ok else "DIFFERENCES FOUND", flush=True)
    sys.exit(0 if ok else 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-d")
    ap.add_argument("-c", default="3d_fullres")
    ap.add_argument("--plans", default="nnUNetPlans")
    ap.add_argument("-np", type=int, default=2)
    ap.add_argument("--ids_file", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--stock", action="store_true")
    ap.add_argument("--link_from", type=Path)
    ap.add_argument("--repeat", type=int, default=1)
    ap.add_argument("--compare", nargs=2)
    ap.add_argument("--ids", nargs="*")
    args = ap.parse_args()
    if args.compare:
        compare(args)
    elif args.link_from:
        link(args)
    else:
        preprocess(args)


if __name__ == "__main__":
    main()
