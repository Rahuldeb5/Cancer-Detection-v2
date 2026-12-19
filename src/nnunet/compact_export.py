"""Compact nnU-Net export: binary lesion mask + uint8 lesion-probability map (used by predict_compact.py).

Lives in its own module so nnU-Net's spawn-based export workers can import it.

Per case writes (same grid / geometry as the input CT):
    <ofile>.nii.gz       binary lesion mask (uint8 0/1)
    <ofile>_prob.nii.gz  round(255 * P(lesion)) as uint8  (background < 1/510 rounds to 0, so it compresses well)
    <ofile>_logit.nii.gz (only with logit_ct_path) lesion logit d (single-channel modes: P = sigmoid(d)) as int16
                         with NIfTI scl_slope = 0.001 (readers return float d; resolution 0.001, |error| <= 0.0005,
                         range [LOGIT_FLOOR, 32.767]; NIfTI has no float16 type). Floored at LOGIT_FLOOR = -15
                         (P < 3.1e-7) so the background compresses. Written with nibabel using the input CT's own
                         affine (same voxel grid).
    <ofile>_seg.nii.gz   (only with save_seg; 3-class softmax models, lesion = class 2, e.g. Dataset3xx/5xx) the full
                         0/1/2 argmax label map == nnUNetv2_predict's output (background / organ / lesion)
    <ofile>_pprob.nii.gz (only with save_seg) round(255 * P(organ or lesion)) = 255 * (1 - P(background)) as uint8
With more than one lesion-vs-other channel (3-class models), the _logit file holds the lesion margin
min_j d_j (> 0 exactly where the voxel is labelled lesion); for 3 classes P(lesion) is not sigmoid(margin).
The mask is written last (tmp + rename), so its existence means the case is complete.

Instead of all logits, only lesion-vs-other logit differences d_j are resampled to the CT grid; nnU-Net's
probability resampling is linear, so resampling d_j equals nnU-Net's resample-logits-then-nonlinearity:
  * mode "softmax" (multi-class models; lesion = class k = --lesion_channel): d_j = l_k - l_j for every j != k.
    P(lesion) = softmax_k = 1 / (1 + sum_j exp(-d_j)); mask = argmax == k = all d_j > 0 (ties as np.argmax:
    the lower index wins). 2 classes (Dataset1xx): one d = l1 - l0, P = sigmoid(d). 3 classes (Dataset3xx,
    background / organ / lesion): two channels. Mask == nnUNetv2_predict's label k.
  * mode "region" (organ+lesion region models, Dataset2xx): d = logit of the lesion region; nnU-Net puts label 2
    (lesion) where sigmoid > 0.5, i.e. d > 0. The mask is the lesion only (nnU-Net's own output would be 0/1/2).
Resampling uses lowmem_resample (exact, ~1 GB instead of ~9-17 GB for a 512x512x450-800 CT).
Verified against nnUNetv2_predict --save_probabilities (identical masks, |dP| <= 1/510).
"""
import csv
import os
import sys
import time

import numpy as np
import SimpleITK as sitk
import torch
from acvl_utils.cropping_and_padding.bounding_boxes import insert_crop_into_image

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lowmem_resample  # noqa: E402
from memguard import mem_slot, set_oom_priority  # noqa: E402

lowmem_resample.patch()
EXPORT_BYTES_PER_VOXEL = 20  # measured: worker peak RSS ~21 B per output voxel (1 channel)
EXTRA_CHANNEL_BYTES_PER_VOXEL = 10  # per additional resampled channel (float32 output + input)
SEG_BYTES_PER_VOXEL = 12  # save_seg: float32 organ-probability work array + uint8 seg / pprob volumes
LOGIT_BYTES_PER_VOXEL = 6  # int16 full volume + transposed copy (+ margin)
LOGIT_FLOOR = -15.0  # sigmoid(-15) = 3.1e-7
LOGIT_SCALE = 0.001


def quantize_logit(d: np.ndarray) -> np.ndarray:
    return np.rint(np.clip(d, LOGIT_FLOOR, 32.767) / LOGIT_SCALE).astype(np.int16)


def _write_logit(q_sitk_order: np.ndarray, fname: str, ct_path: str) -> None:
    import nibabel as nib
    ct = nib.load(ct_path)
    arr = q_sitk_order.T  # SimpleITK array (z, y, x) -> nibabel (i, j, k): same voxel grid as the CT file
    assert arr.shape == ct.shape[:3] and arr.dtype == np.int16, (arr.shape, arr.dtype, ct.shape)
    img = nib.Nifti1Image(arr, ct.affine)
    img.header.set_slope_inter(LOGIT_SCALE, 0)
    img.header.set_xyzt_units("mm")
    tmp = fname[: -len(".nii.gz")] + ".tmp.nii.gz"
    nib.save(img, tmp)
    os.replace(tmp, fname)


def _write(arr: np.ndarray, fname: str, props: dict) -> None:
    img = sitk.GetImageFromArray(arr.astype(np.uint8, copy=False))
    img.SetSpacing(props["sitk_stuff"]["spacing"])
    img.SetOrigin(props["sitk_stuff"]["origin"])
    img.SetDirection(props["sitk_stuff"]["direction"])
    tmp = fname[: -len(".nii.gz")] + ".tmp.nii.gz"
    sitk.WriteImage(img, tmp, True)
    os.replace(tmp, fname)


def lesion_logit(logits: np.ndarray, mode: str, lesion_channel: int = 1):
    """-> (d, strict): d[c] = lesion-vs-other logit differences (mode softmax) or the lesion region logit;
    the voxel is lesion iff d[c] > 0 where strict[c] else d[c] >= 0."""
    if mode in ("softmax", "softmax2"):
        k = lesion_channel
        assert logits.shape[0] >= 2 and 0 < k < logits.shape[0], (logits.shape, k)
        others = [j for j in range(logits.shape[0]) if j != k]
        lk = logits[k].astype(np.float32)
        d = np.stack([lk - logits[j].astype(np.float32) for j in others])
        return d, [j < k for j in others]  # np.argmax: tie with a lower index -> that index wins
    if mode == "region":
        return logits[lesion_channel].astype(np.float32)[None], [True]
    raise ValueError(mode)


def export_compact(logits, props, configuration_manager, plans_manager, dataset_json, ofile_trunc,
                   lesion_channel: int, timing_csv: str, mode: str = "softmax2", num_threads_torch: int = 2,
                   logit_ct_path: str = None, save_seg: bool = False):
    set_oom_priority()
    torch.set_num_threads(num_threads_torch)
    d, strict = lesion_logit(logits, mode, lesion_channel)
    del logits
    n_vox = float(np.prod(props["shape_before_cropping"]))
    if logit_ct_path:
        assert all(strict), "logit margin needs strict comparisons (lesion = highest class index)"
    if save_seg:
        assert mode in ("softmax", "softmax2") and d.shape[0] == 2 and lesion_channel == 2, \
            "save_seg is for 3-class softmax models with lesion = class 2"
    need = n_vox * (EXPORT_BYTES_PER_VOXEL + EXTRA_CHANNEL_BYTES_PER_VOXEL * (d.shape[0] - 1)
                    + (LOGIT_BYTES_PER_VOXEL if logit_ct_path else 0) + (SEG_BYTES_PER_VOXEL if save_seg else 0)) / 1e9
    t_wait = time.time()
    with mem_slot(need):
        t0 = time.time()
        pm, cm = plans_manager, configuration_manager
        spacing_t = [props["spacing"][i] for i in pm.transpose_forward]
        shape = props["shape_after_cropping_and_before_resampling"]
        cur = cm.spacing if len(cm.spacing) == len(shape) else [spacing_t[0], *cm.spacing]
        d = cm.resampling_fn_probabilities(d, shape, cur, spacing_t)
        if isinstance(d, torch.Tensor):
            d = d.cpu().numpy()
        d = np.asarray(d, dtype=np.float32)

        seg = np.ones(d.shape[1:], dtype=bool)
        for c in range(d.shape[0]):
            seg &= (d[c] > 0) if strict[c] else (d[c] >= 0)
        seg = seg.astype(np.uint8)
        extra = {}
        if save_seg:
            # d0 = l2 - l0, d1 = l2 - l1  ->  l1 - l0 = d0 - d1. np.argmax ties: lower index wins.
            org = d[0] - d[1]
            label = seg * np.uint8(2)
            label[(seg == 0) & (org > 0) & (d[1] <= 0)] = 1
            extra["_seg"] = label
            with np.errstate(over="ignore"):  # P(bg) = 1 / (1 + exp(l1-l0) + exp(l2-l0))
                np.exp(org, out=org)
                org += np.exp(d[0])
                org += 1.0
                np.divide(255.0, org, out=org)
                extra["_pprob"] = (255 - np.rint(org)).astype(np.uint8)  # 255 * (1 - P(bg))
            del org
        if logit_ct_path:
            full = np.full(props["shape_before_cropping"], quantize_logit(np.float32(LOGIT_FLOOR)), dtype=np.int16)
            full = insert_crop_into_image(full, quantize_logit(d.min(0)), props["bbox_used_for_cropping"])
            _write_logit(np.ascontiguousarray(full.transpose(pm.transpose_backward)), ofile_trunc + "_logit.nii.gz",
                         logit_ct_path)
            del full
        with np.errstate(over="ignore"):  # exp overflow -> inf -> probability 0, as intended
            np.negative(d, out=d)
            np.exp(d, out=d)
            den = d.sum(0) if d.shape[0] > 1 else d[0]
            del d
            den += 1.0
            np.divide(255.0, den, out=den)
        prob = np.rint(den).astype(np.uint8)
        del den

        out = []
        for a in (prob, seg):
            full = np.zeros(props["shape_before_cropping"], dtype=np.uint8)
            full = insert_crop_into_image(full, a, props["bbox_used_for_cropping"])
            out.append(np.ascontiguousarray(full.transpose(pm.transpose_backward)))
            del full
        del prob, seg
        for suffix, a in extra.items():
            full = insert_crop_into_image(np.zeros(props["shape_before_cropping"], dtype=np.uint8), a,
                                          props["bbox_used_for_cropping"])
            _write(np.ascontiguousarray(full.transpose(pm.transpose_backward)), ofile_trunc + f"{suffix}.nii.gz", props)
            del full
        del extra
        _write(out[0], ofile_trunc + "_prob.nii.gz", props)
        _write(out[1], ofile_trunc + ".nii.gz", props)
        del out
    dt = time.time() - t0
    import resource
    rss_gb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576
    with open(timing_csv, "a", newline="") as fh:
        csv.writer(fh).writerow([os.path.basename(ofile_trunc), round(dt, 2), round(t0 - t_wait, 2),
                                 round(rss_gb, 2), os.getpid()])
    return dt
