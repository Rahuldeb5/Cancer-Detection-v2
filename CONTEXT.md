# Context for future work

Read this before writing any data-loading, preprocessing, training or evaluation code.

The data is AbdomenAtlas 3.0 Mini, extracted to `/home/rahuldeb5/datasets/AbdomenAtlasFiltered/{image_only,mask_only}/<BDMAP_ID>/`.
The QC of the original training seeds and the rebuild that replaced bad rows are documented in:
- `notes/train_mask_qc/README.md`
- `notes/train_set_rebuild/README.md`

The rebuilt seeds (`data/iid_train_labeled_seed{0,1,2}.csv`) are free of label and mask-quality problems.
The **format issues below were deliberately not fixed in the data**. The IID test set has them too, so the code has to handle them.

---

## 1. Format issues the loader must handle

### 1.1 Masks stored as int8 −128/127 with a scale factor (the fg/bg trap)

- **What:** every mask is `int8`. Most store {0, 1}. Many store **{−128, 127}** with `scl_slope = 1/255` and `scl_inter = 0.502`, so after scaling −128 → 0 and 127 → **1.00000006**.
- **How common:** 172 of the 450 seed rows have at least one such mask, and so does the test set. It affects almost all `pancreas_head/body/tail` masks, about 2/3 of `pancreatic_lesion` masks, and some `liver_lesion` and `kidney_lesion` masks.
- **Why it bites:**

  | reading | result on a scaled mask |
  |---|---|
  | raw array `!= 0` (`dataobj.get_unscaled()`, or an ITK/SimpleITK raw cast) | **all foreground** |
  | `get_fdata() == 1` | **empty** (the value is 1.00000006) |
  | `get_fdata() > 0.5`, or `np.rint(...)` | correct |

- **Hidden from header checks:** nibabel moves the scaling into `img.dataobj.slope/.inter` and sets `img.header['scl_slope']` to NaN. So "check the header" won't reveal it.
- **Do:** `mask = np.asanyarray(img.dataobj) > 0.5`, or apply the scaling and threshold at 0.5.
- **Mind the memory:** `get_fdata()` is float64, 8× the size. On the larger scans (up to ~600 M voxels) that's several GB per mask.
- **Do:** add an assertion in the loader that the binarised mask is non-empty where a lesion is expected, and that it isn't more than ~30 % of the volume.

### 1.2 Mixed orientations, including permuted axes (IPL)

- Orientations are mixed: RAS, LPS, LAS, IPL and LAI all occur. The array axis order and direction differ per scan.
- **IPL scans (34 seed rows, plus some in the test set):** array axis 0 is superior→inferior, so `ct[:, :, k]` is a **sagittal** slice, not axial. Any code that assumes "axis 2 = slices" (2D slice sampling, slice-thickness logic, axial diameters) is wrong for these.
- **Do:** reorient every CT to a canonical orientation (e.g. RAS via `nib.as_closest_canonical`, or MONAI `Orientationd`) **before** any slicing.
- **Do:** apply **the CT's** orientation transform to the mask arrays. Masks share the CT's voxel grid.
- **Don't** reorient masks using their own affine. Some mask files had headers that disagreed with the CT; those scans were removed from the seeds but exist elsewhere in the dataset (e.g. the reserve and test set). Treating the CT affine as authoritative is the safe rule.
- **Spacing:** compute it from the CT affine (column norms, mapped through the orientation). Don't use `header.get_zooms()[2]` as "slice thickness".

### 1.3 `slice thickness (mm)` column

- The original dataset CSVs (and `data/old/`, `data/iid_test.csv`, `data/iid_train_reserve.csv`) set this column to `spacing[2]`. For IPL scans that's an **in-plane** spacing (e.g. 0.87 instead of 5 mm).
- In the rebuilt seed CSVs it was recomputed from the affine. **`iid_test.csv` and the reserve CSV are still wrong for IPL scans.**
- **Do:** recompute it from the CT affine wherever it's used (stratification, filtering, resampling decisions). Don't trust it from any CSV.

### 1.4 CT intensities

- All CTs are `int16` with no scaling, and **pre-clipped to [−1000, 1000] HU**. Bone and contrast saturate at 1000.
- Choose normalisation windows with that in mind. Don't expect values above 1000 or below −1000.

### 1.5 Shapes and cropping

- The Mini CTs are cropped in-plane, and sometimes in z, compared with the `shape` column of `AbdomenAtlas3.0MiniWithMeta.csv`. Don't assume 512×512.
- Spacing ranges from 0.48 to 7.5 mm, and some scans have very thin or very many slices (up to ~2,600). Plan resampling and patching, and watch memory.

---

## 2. Other things to carry forward

- **Unlabeled pool (semi-supervised):** build it from IID_train **minus** `data/iid_train_unlabeled_exclude.csv`, using the rows with `applies_to = all` plus those for the current seed, and minus that seed's labeled scans. That file holds test-set twins (leakage) and duplicates of the seed's labeled scans.
- **Validation set:** `data/iid_train_val.csv` (60 scans, see `notes/val_set/README.md`). It is drawn from IID_train, so also remove it from every unlabeled pool, and don't reuse those reserve scans in a seed.
- **Duplicates / leakage:** the metadata-based duplicate list (`iid_train_suspected_duplicates.csv`) isn't complete. It missed a bit-identical test twin (BDMAP_00002501 ↔ test BDMAP_00003580). For any new scans, run the voxel-level check `scripts/qc_find_duplicate_cts.py`. Duplicates can be stored with flipped or permuted axes, and a few are L/R mirror copies.
- **The IID test set has its own issues.** It contains 4 internal duplicate pairs, and at least one L/R-mirrored copy (BDMAP_00002117). It was intentionally left untouched; keep this in mind when interpreting test metrics.
- **Lesion masks vs organ masks:** in the rebuilt seeds every lesion lies inside or touches its organ mask. Unchecked scans (unlabeled pool, test set) often have pancreas or kidney masks carved out around the tumour. If you crop or sample on the organ, use **organ ∪ lesion**.
- **The CSV's "largest diameter"** is the largest in-plane (axial) diameter of the largest 26-connected lesion component, measured in mm through the affine. Lesion counts ignore specks of about 0.05–0.1 cm³ or smaller. Use the same definitions if you derive size bins from masks.
- **Lung masks are unreliable.** Some label bowel or stomach gas. Don't use them for orientation checks or ROI logic.
- **Changing a seed:** use `scripts/rebuild_train_seeds.py` (same organ, label and cohort; QC-clean reserve only), then re-run the final QC described in `notes/train_set_rebuild/README.md` §8.
  - Reserve pools for liver 2–8 cm (IDs 5001+) and liver healthy (IDs 1–5000) are exhausted, and pancreas 2–8 cm (5001+) has one clean row left.
  - Tarballs are kept in `/home/rahuldeb5/datasets/AbdomenAtlas3.0Mini/`, so new scans can be extracted with `scripts/filter_abdomenatlas.py --csv ... --tag ... --keep-tarballs`.
- **Memory (15 GB machine):** load masks raw or as bool (not float64), crop to bounding boxes early, and keep CTs as `int16` until needed. `qc_train_masks.py` peaks at ~11 GB with 4 workers.

## 3. Minimal loader pattern

```python
import nibabel as nib, numpy as np

def load_case(ct_path, mask_paths):
    ct_img = nib.load(ct_path)
    ornt = nib.orientations.io_orientation(ct_img.affine)            # CT affine is authoritative
    ct = nib.orientations.apply_orientation(
        np.asanyarray(ct_img.dataobj.get_unscaled()), ornt)          # int16, already HU, clipped to [-1000, 1000]
    masks = {}
    for name, p in mask_paths.items():
        m = np.asanyarray(nib.load(p).dataobj) > 0.5                  # handles int8 -128/127 + slope/inter
        masks[name] = nib.orientations.apply_orientation(m, ornt)     # same voxel grid as the CT
    canon_aff = ct_img.affine @ nib.orientations.inv_ornt_aff(ornt, ct_img.shape)
    spacing = np.linalg.norm(canon_aff[:3, :3], axis=0)               # (x, y, z) mm in canonical order
    return ct, masks, spacing                                          # array axis 2 is now S/I
```
