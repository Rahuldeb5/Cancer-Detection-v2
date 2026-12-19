#!/usr/bin/env python3
"""nnU-Net prediction with compact outputs (lesion mask + uint8 lesion probability), RAM safety and timing.

Same preprocessing, sliding window, mirroring TTA and resampling maths as nnUNetv2_predict; differences:
  * export writes <ID>.nii.gz (binary lesion mask) + <ID>_prob.nii.gz (uint8 255*P(lesion)); see compact_export.py
  * nnU-Net's separate-z resampling is replaced by an exact low-memory version (lowmem_resample.py)
  * RAM-heavy steps (preprocessing, export) run under machine-wide admission control (memguard.py), and all
    processes get a high oom_score_adj, so several GPUs can share the machine without risking an OOM.
  * Work is claimed per case (<out>/claims/<ID>, O_EXCL), so any number of processes / GPUs can work on the same
    output folder, join or leave at any time. Claims of dead processes are released at start-up.
  * Stop gracefully (finish the cases in flight, then exit): touch <out>/STOP_<tag> or <out>/STOP_all.
Resumable: cases whose <ID>.nii.gz and <ID>_prob.nii.gz exist are skipped.

Per output folder:
    timing_gpu_<tag>.csv  per case: preprocessed shape, data_wait_s (GPU idle waiting for preprocessing),
                          gpu_s (sliding window incl. TTA), queue_wait_s (GPU idle waiting for export workers)
    timing_export.csv     per case: export_s, memguard wait, worker peak RSS
    timing_preprocess.csv per case: preprocess_s, memguard wait, worker peak RSS

Usage (env.sh sourced, CUDA_VISIBLE_DEVICES set):
    python predict_compact.py -i <images dir> -o <out dir> -d 103 -tr nnUNetTrainer_250epochs --tag gpu1 [--limit N]
"""
import argparse
import csv
import multiprocessing
import os
import socket
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lowmem_resample  # noqa: E402
from compact_export import export_compact  # noqa: E402
from memguard import mem_slot, set_oom_priority  # noqa: E402

from nnunetv2.inference.predict_from_raw_data import nnUNetPredictor  # noqa: E402
from nnunetv2.utilities.file_path_utilities import get_output_folder  # noqa: E402

PREPROCESS_BYTES_PER_VOXEL = 15  # measured (lowmem): +1.0 GB at 101M, +2.3 GB at 213M input voxels, above worker baseline

# ---------------------------------------------------------------- preprocessing worker (spawned process)
_W = {}


def _worker_init(plans_manager, configuration_manager, dataset_json, timing_csv):
    set_oom_priority()
    lowmem_resample.patch()
    torch.set_num_threads(2)
    _W.update(pm=plans_manager, cm=configuration_manager, dj=dataset_json, timing=timing_csv,
              pre=configuration_manager.preprocessor_class(verbose=False))


def _preprocess(path: str):
    import resource
    import nibabel as nib
    n_vox = float(np.prod(nib.load(path).shape))
    t_wait = time.time()
    with mem_slot(n_vox * PREPROCESS_BYTES_PER_VOXEL / 1e9):
        t0 = time.time()
        data, _, props = _W["pre"].run_case([path], None, _W["pm"], _W["cm"], _W["dj"])
    dt = time.time() - t0
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576
    with open(_W["timing"], "a", newline="") as fh:
        csv.writer(fh).writerow([Path(path).name, round(dt, 2), round(t0 - t_wait, 2), round(rss, 2), os.getpid()])
    return np.ascontiguousarray(data, dtype=np.float32), props


# ---------------------------------------------------------------- claims
def _pid_alive(pid: int) -> bool:
    return os.path.exists(f"/proc/{pid}")


def release_dead_claims(claims: Path):
    host = socket.gethostname()
    for c in claims.glob("*"):
        try:
            h, pid = c.read_text().split(":")
            if h == host and not _pid_alive(int(pid)):
                c.unlink()
        except (OSError, ValueError):
            pass


def try_claim(claims: Path, cid: str) -> bool:
    try:
        fd = os.open(claims / cid, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        return False
    os.write(fd, f"{socket.gethostname()}:{os.getpid()}".encode())
    os.close(fd)
    return True


# ---------------------------------------------------------------- main loop
def check_busy(pool_workers, results, allowed_num_queued=1):
    if not all(i.is_alive() for i in pool_workers):
        raise RuntimeError("export worker died")
    return sum(not i.ready() for i in results) >= (len(pool_workers) + allowed_num_queued)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-i", required=True, type=Path)
    ap.add_argument("-o", required=True, type=Path)
    ap.add_argument("-d", required=True)
    ap.add_argument("-tr", default="nnUNetTrainer_250epochs")
    ap.add_argument("-c", default="3d_fullres")
    ap.add_argument("-chk", default="checkpoint_final.pth")
    ap.add_argument("-nps", type=int, default=1, help="export workers")
    ap.add_argument("--ids_file", type=Path, help="only these IDs (whitespace separated)")
    ap.add_argument("--exclude_ids_file", type=Path, help="skip these IDs")
    ap.add_argument("--limit", type=int)
    ap.add_argument("--disable_tta", action="store_true")
    ap.add_argument("--lesion_channel", type=int,
                    help="default: read from the model's dataset.json (1 for Dataset1xx/2xx/4xx, 2 for 3xx/5xx); "
                         "a value that disagrees with it is an error")
    ap.add_argument("--allow_stale", action="store_true",
                    help="keep existing predictions that are older than the model checkpoint")
    ap.add_argument("--tag", required=True, help="name of this process, e.g. gpu1")
    ap.add_argument("--save_logit", action="store_true",
                    help="also write <ID>_logit.nii.gz (lesion logit, int16 x 0.001 scale; single-logit models only)")
    ap.add_argument("--save_seg", action="store_true",
                    help="also write <ID>_seg.nii.gz (full 0/1/2 label map) and <ID>_pprob.nii.gz (P(organ or lesion)); "
                         "3-class softmax models with --lesion_channel 2 only")
    args = ap.parse_args()
    set_oom_priority()
    lowmem_resample.patch()

    ids = sorted(f.name[: -len("_0000.nii.gz")] for f in args.i.glob("*_0000.nii.gz"))
    if args.ids_file:
        keep = set(args.ids_file.read_text().split())
        ids = [i for i in ids if i in keep]
    if args.exclude_ids_file:
        drop = set(args.exclude_ids_file.read_text().split())
        ids = [i for i in ids if i not in drop]
    out = args.o
    claims = out / "claims"
    claims.mkdir(parents=True, exist_ok=True)
    release_dead_claims(claims)
    done = lambda i: ((out / f"{i}.nii.gz").exists() and (out / f"{i}_prob.nii.gz").exists()
                      and (not args.save_logit or (out / f"{i}_logit.nii.gz").exists())
                      and (not args.save_seg or ((out / f"{i}_seg.nii.gz").exists()
                                                 and (out / f"{i}_pprob.nii.gz").exists())))
    stop = lambda: (out / f"STOP_{args.tag}").exists() or (out / "STOP_all").exists()
    print(f"[{args.tag}] {len(ids)} cases, {sum(map(done, ids))} done", flush=True)

    model_dir = get_output_folder(args.d, args.tr, "nnUNetPlans", args.c)
    predictor = nnUNetPredictor(tile_step_size=0.5, use_gaussian=True, use_mirroring=not args.disable_tta,
                                perform_everything_on_device=True, device=torch.device("cuda"),
                                verbose=False, verbose_preprocessing=False, allow_tqdm=False)
    predictor.initialize_from_trained_model_folder(model_dir, ("all",), checkpoint_name=args.chk)
    mode = "region" if "regions_class_order" in predictor.dataset_json else "softmax"
    labels = predictor.dataset_json["labels"]
    channel = [k for k in labels if k != "background"].index("lesion") if mode == "region" else labels["lesion"]
    if args.lesion_channel not in (None, channel):
        sys.exit(f"--lesion_channel {args.lesion_channel} is wrong for this model: lesion is channel {channel} ({labels})")
    args.lesion_channel = channel
    ckpt_time = (Path(model_dir) / "fold_all" / args.chk).stat().st_mtime
    stale = [i for i in ids if done(i) and (out / f"{i}.nii.gz").stat().st_mtime < ckpt_time]
    if stale and not args.allow_stale:
        sys.exit(f"{len(stale)} predictions in {out} are older than {args.chk} (model retrained?), e.g. {stale[0]}. "
                 "Use a new output folder, or --allow_stale to keep them.")
    print(f"[{args.tag}] model {model_dir} mode={mode} lesion_channel={channel}", flush=True)

    files = {}
    for name, header in [(f"timing_gpu_{args.tag}.csv", "id,shape_preprocessed,data_wait_s,gpu_s,queue_wait_s,time"),
                         ("timing_export.csv", "id,export_s,memguard_wait_s,worker_peak_rss_gb,pid"),
                         ("timing_preprocess.csv", "file,preprocess_s,memguard_wait_s,worker_peak_rss_gb,pid")]:
        p = out / name
        if not p.exists():
            p.write_text(header + "\n")
        files[name] = str(p)

    def next_case():
        for i in ids:
            if stop():
                return None
            if not done(i) and try_claim(claims, i):
                return i
        return None

    ctx = multiprocessing.get_context("spawn")
    n = 0
    t_start = time.time()
    with ProcessPoolExecutor(1, mp_context=ctx, initializer=_worker_init,
                             initargs=(predictor.plans_manager, predictor.configuration_manager,
                                       predictor.dataset_json, files["timing_preprocess.csv"])) as pre_pool, \
            ctx.Pool(args.nps) as export_pool, open(files[f"timing_gpu_{args.tag}.csv"], "a", newline="") as tf:
        tw = csv.writer(tf)
        workers = list(export_pool._pool)
        results = []
        cur = next_case()
        fut = pre_pool.submit(_preprocess, str(args.i / f"{cur}_0000.nii.gz")) if cur else None
        while cur is not None:
            t_w = time.time()
            data, props = fut.result()
            data_wait = time.time() - t_w
            n += 1
            nxt = None if (args.limit and n >= args.limit) else next_case()
            fut = pre_pool.submit(_preprocess, str(args.i / f"{nxt}_0000.nii.gz")) if nxt else None
            t_q = time.time()
            while check_busy(workers, results):
                time.sleep(0.2)
            queue_wait = time.time() - t_q
            t_g = time.time()
            logits = predictor.predict_logits_from_preprocessed_data(torch.from_numpy(data)).cpu().numpy()
            gpu_s = time.time() - t_g
            shape = data.shape[1:]
            del data
            results.append(export_pool.apply_async(export_compact, (
                logits, props, predictor.configuration_manager, predictor.plans_manager, predictor.dataset_json,
                str(out / cur), args.lesion_channel, files["timing_export.csv"], mode, 2,
                str(args.i / f"{cur}_0000.nii.gz") if args.save_logit else None, args.save_seg)))
            del logits
            tw.writerow([cur, "x".join(map(str, shape)), round(data_wait, 2), round(gpu_s, 2),
                         round(queue_wait, 2), time.strftime("%H:%M:%S")])
            tf.flush()
            print(f"[{args.tag}] {cur}: wait_data {data_wait:.1f}s gpu {gpu_s:.1f}s wait_export {queue_wait:.1f}s",
                  flush=True)
            results = [r for r in results if not r.ready() or r.get() is None]  # .get() re-raises export errors
            cur = nxt
        for r in results:
            r.get()
    for c in claims.glob("*"):
        try:
            if c.read_text() == f"{socket.gethostname()}:{os.getpid()}" and done(c.name):
                c.unlink()
        except OSError:
            pass
    el = time.time() - t_start
    print(f"[{args.tag}] finished {n} cases in {el:.0f}s ({el / max(n, 1):.1f} s/case); "
          f"{'stopped by STOP file' if stop() else 'no more work'}", flush=True)


if __name__ == "__main__":
    main()
