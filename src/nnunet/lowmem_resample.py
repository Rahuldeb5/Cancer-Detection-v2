"""Low-memory, exact replacement for nnU-Net's separate-z resampling (resample_data_or_seg).

nnU-Net 2.8's resample_data_or_seg (do_separate_z, order_z=0, is_seg=False) resizes every slice in-plane into a
float64 volume and then builds full-size float64 coordinate grids (np.mgrid + map_coordinates) only to pick the
nearest slice along z (for images and, with order_z=0, also segmentations). That costs ~80 bytes per output voxel (~9 GB for a 512x512x450 CT, ~17 GB at 813 slices).

Here the z index of every output slice is computed with the same map_coordinates(order=0, mode='nearest') rule
on a 1-D index array, and each needed low-res slice is resized once (same skimage call/kwargs) and copied into the
output. Results are identical to nnU-Net's; memory is ~ the output array plus one float64 slice.
Segmentations (is_seg) use nnU-Net's resize_segmentation per slice, as nnU-Net does. All other cases
(no separate z, order_z != 0) fall back to nnU-Net's own function.

patch() swaps it into nnunetv2.preprocessing.resampling.default_resampling, which is where
resample_data_or_seg_to_shape (used by preprocessing and export) looks it up. Call it in every process.
"""
import numpy as np
from scipy.ndimage import map_coordinates
from batchgenerators.augmentations.utils import resize_segmentation
from skimage.transform import resize

import nnunetv2.preprocessing.resampling.default_resampling as dr

_ORIG = dr.resample_data_or_seg


def z_index_map(n_old: int, n_new: int) -> np.ndarray:
    if n_old == n_new:
        return np.arange(n_new)
    x = float(n_old) / n_new * (np.arange(n_new) + 0.5) - 0.5
    return map_coordinates(np.arange(n_old, dtype=float), x[None], order=0, mode="nearest").astype(np.int64)


def resample_sepz(data: np.ndarray, new_shape, axis: int, order: int, dtype_out, is_seg: bool = False) -> np.ndarray:
    new_shape = [int(i) for i in new_shape]
    shape = data.shape[1:]
    new_2d = [new_shape[i] for i in range(3) if i != axis]
    idx = z_index_map(shape[axis], new_shape[axis])
    out = np.empty((data.shape[0], *new_shape), dtype=dtype_out)
    for c in range(data.shape[0]):
        src = np.moveaxis(data[c], axis, 0)
        dst = np.moveaxis(out[c], axis, 0)  # view
        prev, r = -1, None
        for k, j in enumerate(idx):
            if j != prev:
                if is_seg:
                    r = resize_segmentation(src[j], new_2d, order)
                else:
                    r = resize(src[j].astype(float), new_2d, order, mode="edge", anti_aliasing=False)
                prev = j
            dst[k] = r
    return out


def resample_data_or_seg_lowmem(data, new_shape, is_seg: bool = False, axis=None, order: int = 3,
                                do_separate_z: bool = False, order_z: int = 0, dtype_out=None):
    shape = np.array(data[0].shape)
    if (do_separate_z and order_z == 0 and axis is not None
            and np.any(shape != np.array(new_shape))):
        return resample_sepz(data, new_shape, axis, order, data.dtype if dtype_out is None else dtype_out, is_seg)
    return _ORIG(data, new_shape, is_seg, axis, order, do_separate_z, order_z=order_z, dtype_out=dtype_out)


def patch():
    dr.resample_data_or_seg = resample_data_or_seg_lowmem
