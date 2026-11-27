# Training-set mask QC: AbdomenAtlas 3.0 Mini, IID train seeds 0/1/2

> **Note (rebuild):** this QC was run on the *original* seeds, now in `data/old/`. The seeds were
> rebuilt from QC-clean reserve scans; see [`../train_set_rebuild/README.md`](../train_set_rebuild/README.md).
> The scripts now default to the new `data/iid_train_labeled_seed*.csv`. To reproduce this report,
> pass `--csv data/old/...` to `qc_train_masks.py` and `--set seedK=data/old/...` to `qc_report.py`.

QC of the organ, sub-segment and lesion masks (and the CTs and headers) for every row of
`data/iid_train_labeled_seed{0,1,2}.csv`. That is 450 rows = 433 unique (scan, organ) pairs on 427
unique scans, read from `/home/rahuldeb5/datasets/AbdomenAtlasFiltered`.

Only each row's own organ was checked in depth:

| organ | organ mask(s) | sub-segments | lesion mask |
|---|---|---|---|
| kidney | `kidney_left` ∪ `kidney_right` | — | `kidney_lesion` |
| liver | `liver` | `liver_segment_1..8` | `liver_lesion` |
| pancreas | `pancreas` | `pancreas_head/body/tail` | `pancreatic_lesion` |

`liver`, `spleen`, both kidneys and both lungs were also loaded for every scan, to check
anatomical orientation in world coordinates.

**Bottom line:** 23 / 29 / 18 rows in seed 0 / 1 / 2 have at least one HIGH-severity anomaly.
The full list is in [`anomalies.csv`](anomalies.csv). The most important items:

1. **Train/test leakage and duplicate scans.** 11 training scans are the *same CT* as an
   IID-test scan under a different BDMAP ID (seed0: 4, seed1: 7, seed2: 0). Another 4 pairs of
   training IDs are duplicates of each other, two of them L/R-mirrored.
2. **Mask dtype trap.** 162/427 scans have masks stored as `int8` **−128/127** with
   `scl_slope=1/255, scl_inter=0.502`. This affects almost every pancreas sub-segment mask and
   2/3 of the `pancreatic_lesion` masks. `raw != 0` gives a 100 % foreground mask, and
   `get_fdata() == 1` gives an **empty** mask (the value is 1.00000006). Use `> 0.5`.
3. **Header / affine anomalies.**
   - In 4 scans, some masks' affine disagrees with the CT's: flipped or shifted by hundreds of mm.
   - 3 scans are L/R mirrored.
   - 36 scans have permuted axes (IPL), where the axial axis is array axis 0. For all 36,
     the CSV's `slice thickness (mm)` column is wrong.
4. **Lesion is outside the organ mask** in 33 unique rows, mostly pancreas. The organ mask is carved
   out around the lesion, leaving a "bite" where the lesion would be. In another 10 rows a
   lesion component is completely detached from the organ.
5. **Liver segments are missing** in 4 scans (4–65 % coverage of the liver).

---

## 1. How to reproduce

```bash
.venv/bin/python -I scripts/qc_train_masks.py --workers 4      # ~15 min, peak ~11 GB RAM (15 GB box)
.venv/bin/python -I scripts/qc_find_duplicate_cts.py           # all 1353 CTs, ~15 min, peak ~5 GB
.venv/bin/python -I scripts/qc_report.py                       # builds anomalies.csv etc.
.venv/bin/python -I scripts/qc_render_lesion.py notes/train_mask_qc/figures BDMAP_x:organ ...
.venv/bin/python -I scripts/qc_render_coronal.py notes/train_mask_qc/figures BDMAP_x ...
```

Memory precautions:
- Masks are read raw (`dataobj.get_unscaled()`, int8). Scaling goes through a 256-entry
  lookup table, never `get_fdata()` (float64 is 8× the size).
- Each mask is cropped to its own bounding box as soon as it's loaded.
- CTs stay `int16`; HU scaling is applied only to the extracted voxels.
- The duplicate finder builds its histogram over chunks.

Do not raise `--workers` above 4 for the QC script. The biggest scan has 2,572 slices, and 4
workers already reach ~11 GB.

## 2. Files

| file | what |
|---|---|
| `anomalies.csv` | **The issue list.** One line per (scan, organ, category), with `severity`, the `seeds` that contain the row, and a human-readable `detail`. |
| `rows_vs_csv.csv` | Every training row: CSV values next to the values measured from the masks (count, diameters, volumes, inside-organ fraction, holes, segment coverage, HU). |
| `duplicate_ct_pairs.csv` | Voxel-verified duplicate CTs among all 1,353 extracted scans (train + test). |
| `summary_counts.csv` | Anomaly counts per seed × severity × category. |
| `qc_rows.csv`, `qc_scans.csv` | Raw per-(scan, organ) and per-scan metrics from `qc_train_masks.py`. |
| `figures/` | Visual confirmation of representative anomalies (described below). |

## 3. Anomaly counts per training set

Counts of (scan, organ) rows per category. A row can appear in several categories.

| severity | category | seed0 | seed1 | seed2 |
|---|---|---:|---:|---:|
| HIGH | TRAIN_TEST_LEAK | 4 | 7 | 0 |
| HIGH | DUPLICATE_SCAN (within train) | 2 | 3 | 4 |
| HIGH | LR_MIRRORED | 1 | 0 | 2 |
| HIGH | MASK_AFFINE_MISMATCH (row's own masks) | 2 | 1 | 0 |
| HIGH | ORGAN_MASK_EXCLUDES_LESION | 12 | 10 | 13 |
| HIGH | LESION_DETACHED_FROM_ORGAN (> 0.1 cm³) | 2 | 3 | 5 |
| HIGH | LESION_IN_ORGAN_HOLE | 0 | 2 | 0 |
| HIGH | SEGMENTS_INCOMPLETE (< 80 % or empty segment) | 2 | 3 | 0 |
| HIGH | SEGMENTS_OUTSIDE_ORGAN (> 20 %) | 0 | 1 | 0 |
| MEDIUM | MASK_STORED_SCALED_INT8 | 57 | 55 | 55 |
| MEDIUM | PERMUTED_AXES (IPL) | 13 | 9 | 15 |
| MEDIUM | CSV_SLICE_THICKNESS_WRONG | 13 | 9 | 15 |
| MEDIUM | SEGMENTS_INCOMPLETE (80–95 %) | 14 | 8 | 5 |
| MEDIUM | SEGMENTS_OUTSIDE_ORGAN (5–20 %) | 2 | 2 | 3 |
| MEDIUM | CSV_DIAMETER_MISMATCH | 1 | 1 | 5 |
| MEDIUM | SIZE_BIN_CHANGES | 0 | 1 | 2 |
| MEDIUM | CSV_LESION_COUNT_MISMATCH | 2 | 1 | 0 |
| MEDIUM | MASK_AFFINE_MISMATCH (other masks only) | 0 | 1 | 0 |
| MEDIUM | ORGAN_PART_EMPTY | 0 | 1 | 0 |
| LOW | CSV_LESION_COUNT_TINY_COMPONENTS | 11 | 16 | 7 |
| LOW | ORGAN_ENCLOSED_HOLE (no lesion in it) | 10 | 7 | 7 |
| LOW | LUNG_MASK_WRONG | 3 | 3 | 2 |
| LOW | LESION_DETACHED_FROM_ORGAN (≤ 0.1 cm³) | 2 | 2 | 0 |
| LOW | CSV_HEALTHY_BUT_LESION (≤ 0.1 cm³) | 1 | 0 | 0 |

## 4. Findings in detail

### 4.1 Duplicate scans and train/test leakage (HIGH)

Every one of the 1,353 extracted CTs (train ∪ IID test) got a flip- and permutation-invariant
fingerprint: sorted shape, sorted spacing and a 10-HU histogram. Each candidate pair was then
verified voxel by voxel: both scans were reoriented to RAS, all 8 axis flips were tried, and
the pair needed Pearson r ≥ 0.99. There were 18 verified pairs and one rejected candidate
(r = 0.987, consecutive IDs, probably another phase of the same exam).

**Training scans that are also in the IID test set:**

| train ID (row) | seed | = test ID | how |
|---|---|---|---|
| BDMAP_00001766 (liver) | 0 | BDMAP_00003052 | same scan, LPS vs RAS header, re-quantised |
| BDMAP_00002655 (kidney) | 0 | BDMAP_00001268 | bit-identical after RAS reorientation |
| BDMAP_00002834 (kidney) | 0 | BDMAP_00003736 | bit-identical |
| BDMAP_00003727 (kidney) | 0 | BDMAP_00005127 | bit-identical |
| BDMAP_00002381 (liver) | 1 | BDMAP_00001343 | re-quantised |
| BDMAP_00002405 (pancreas) | 1 | BDMAP_00002709 | re-quantised (r = 0.9999) |
| BDMAP_00002959 (kidney) | 1 | BDMAP_00002492 | bit-identical |
| BDMAP_00003530 (kidney) | 1 | BDMAP_00003073 | bit-identical |
| BDMAP_00003629 (kidney) | 1 | BDMAP_00002696 | bit-identical |
| BDMAP_00004839 (liver) | 1 | BDMAP_00002117 | re-quantised **and mirrored in x**. 00004839 has normal anatomy, so the test copy 00002117 is the flipped one |
| BDMAP_00004920 (kidney) | 1 | BDMAP_00001496 | bit-identical |

**Duplicates within the training sets:**

- BDMAP_00000043 (seed2, pancreas) = BDMAP_00002992 (seed1, kidney): bit-identical.
- BDMAP_00001906 (seed1, kidney) = BDMAP_00002720 (seed2, kidney): bit-identical.
- BDMAP_00000918 (seed2, pancreas) = BDMAP_00001114 (seed0, liver): **mirrored**; 00000918 is the flipped copy.
- BDMAP_00002158 (seed0 + seed1, liver) = BDMAP_00002172 (seed2, liver): **mirrored**;
  00002172 is the flipped copy (`figures/BDMAP_00002172.png`).

The IID test set also contains 4 internal duplicate pairs; see `duplicate_ct_pairs.csv`.

**Caveat:** only the 1,353 extracted scans could be checked. Training scans may also duplicate
scans that aren't in any of the 4 CSVs. A quick check on the metadata CSV's organ volumes finds
13 exact 5-organ-volume matches across the full 9,262-scan dataset. Three of them involve
training IDs whose partner isn't in the CSVs (BDMAP_00000232 ↔ 00001093,
BDMAP_00000113 ↔ 00004745, BDMAP_00000408 ↔ 00003556).

### 4.2 Header / affine problems ("wrong reading")

- **Orientation mix.** Scans come as RAS (167), LPS (162), LAS (61), IPL (36) and LAI (1), so
  you can't consume them as raw arrays without reorienting via the affine. qform/sform code
  combinations vary too (0/2, 1/1, 1/0, 2/1, 2/2). Where both forms are set they agree
  (max diff 8e-6), and there is no shear and no pixdim/affine disagreement. Spacing matches the
  metadata CSV for every scan.
- **PERMUTED_AXES (36 scans, all kidney or pancreas rows).** Axcodes are `IPL`: array axis 0
  is superior→inferior, so `ct[:, :, k]` is a *sagittal* slice. The affine is valid, so a
  pipeline that reorients (nibabel `as_closest_canonical`, MONAI `Orientationd`) handles these
  fine. Code that assumes axis 2 is axial does not.
- **CSV_SLICE_THICKNESS_WRONG (same 36 scans).** The CSV's `slice thickness (mm)` equals
  `spacing[2]`, which for IPL scans is an *in-plane* spacing. For example BDMAP_00000159 has a
  real slice spacing of 5.0 mm, but the CSV says 0.873 mm. The CSV's diameters and volumes *are*
  orientation-correct, so only this column is affected. Don't stratify or filter by it without
  recomputing it.
- **MASK_AFFINE_MISMATCH (4 scans).** Some mask files carry a different affine from the CT.
  Voxel-wise HU and overlap with correctly-headed masks show the voxel data is aligned with the
  CT; only the header is wrong. Any world-space resample or reorient of these masks flips them
  or pushes them out of the volume. **Fix: overwrite the mask affine with the CT affine.**
  - BDMAP_00000703 (liver row) and BDMAP_00003620 (pancreas row): CT is RAS with an origin
    offset, but `liver`, `kidney_left/right`, `adrenal_gland_*`, `aorta` and `lung_*` are LPS
    with origin 0. Read through their own affine, these masks are flipped in x and y.
    Resampled to the CT through world space, the liver's mean HU drops from 69 to −39.
  - BDMAP_00002652 (kidney row): the same 8 masks have origin 0 instead of z = −1500 mm, a
    pure shift.
  - BDMAP_00003354 (liver row): `liver_lesion` and 9 other masks have a y flip and origin 0.
- **LR_MIRRORED (3 scans).** BDMAP_00004957 (seed0 kidney), BDMAP_00000918 (seed2 pancreas)
  and BDMAP_00002172 (seed2 liver). Interpreted through the CT's own affine, the liver,
  gallbladder and IVC are on the patient's *left*, and the spleen and stomach on the right.
  The masks are consistent with the image (`kidney_right` is the one next to the liver), so the
  CT and its masks are stored L/R-flipped relative to the affine. Two of the three are proven
  flipped copies of other scans (§4.1). Three cases of situs inversus in 427 scans isn't
  plausible.

### 4.3 Foreground/background dtype trap (MEDIUM, but easy to get catastrophically wrong)

All masks are `int8`. Most store {0, 1}, but in 162/427 scans some masks store **{−128, 127}**
with `scl_slope = 0.00392157` and `scl_inter = 0.501961`, so that −128 → 0 and 127 → 1.00000006.
Among the masks checked:

| mask | scans stored scaled |
|---|---|
| `pancreas_head`, `pancreas_body`, `pancreas_tail` | 145–146 of 146 pancreas rows |
| `pancreatic_lesion` | 95 of 146 |
| `liver_lesion` | 11 |
| `kidney_lesion` | 6 |

Note that nibabel moves the scaling into `img.dataobj.slope/.inter` and blanks it in
`img.header`, so checking `img.header['scl_slope']` reports NaN and misses it.

| reading | result on a scaled mask |
|---|---|
| `np.asarray(img.dataobj.get_unscaled()) != 0`, or SimpleITK/ITK raw cast | **every voxel is foreground** |
| `img.get_fdata() == 1` | **empty mask** (value is 1.00000006) |
| `img.get_fdata() > 0` | correct |
| `img.get_fdata() > 0.5` / `np.rint(...)` | correct (recommended) |

After correct scaling every mask is strictly binary: there are no partial-volume or
interpolated values and no NaNs.

### 4.4 Organ masks vs lesions: carved-out organs, holes, detached lesions (HIGH)

For each lesion I measured four things:
- the fraction of lesion voxels inside the organ mask (kidney = L ∪ R)
- whether each 26-connected lesion component touches the organ (a 1-voxel dilation of the organ)
- how much of the lesion sits in holes of the organ mask, using 3D `binary_fill_holes` and a
  slice-wise axial fill
- the organ's enclosed-hole volume

Median inside-organ fraction is 0.99 for kidney, 1.00 for liver and **0.92 for pancreas**.
For pancreas the 10th percentile is 0.11.

- **ORGAN_MASK_EXCLUDES_LESION (33 unique rows: 21 pancreas, 9 kidney, 3 liver; 35 seed-rows).** Less than 50 % of
  the lesion is inside the organ mask, but the lesion touches the organ. The organ
  segmentation stops at the tumour boundary, leaving a bite or gap exactly where the lesion is.
  This is the "hole where the lesion would go" problem, but open to the outside, so plain hole
  filling doesn't catch it.
  - Figure: `BDMAP_00005203_pancreas.png`, a 41 cm³ cystic lesion with 0.2 % inside the pancreas.
  - Figure: `BDMAP_00002834_kidney.png`, where the kidney contour wraps around the lesion.
  - 8 of these rows have ≤ 1 % of the lesion inside the organ: 00002417, 00002708, 00002834,
    00003318, 00003530, 00005203, 00005616, 00006953.
  - If you crop or condition on the organ mask (e.g. organ ROI, lesion-in-organ sampling),
    use organ ∪ lesion.
- **LESION_IN_ORGAN_HOLE (2 rows).** BDMAP_00003407 (kidney) and BDMAP_00004706 (liver, lesion
  in a gap at the hilum). 22–23 % of the lesion lies in an enclosed hole of the organ mask.
- **LESION_DETACHED_FROM_ORGAN (10 rows > 0.1 cm³, 4 more ≤ 0.1 cm³).** Whole lesion
  components lie outside the organ and don't touch it.
  - Mostly pancreas: 00000918, 00000934, 00002033 (9.2 cm³), 00002127, 00002921, 00003318,
    00004333, 00006195, 00009113.
  - One kidney: 00004342.
  - Figure: `BDMAP_00002921_pancreas.png`, where the lesion is on slices that contain no
    pancreas at all.
  - Figure: `BDMAP_00000918_pancreas.png`, where the lesion sits a few voxels from the pancreas
    head with a gap between them.
- **ORGAN_ENCLOSED_HOLE (LOW).** 24 rows have more than 1 cm³ of enclosed holes with no lesion
  in them. For kidney these are almost all the renal sinus/collecting system
  (`BDMAP_00002442_kidney.png`, 14.7 cm³), so this is expected anatomy-wise. Liver: 00000423
  (1.5 cm³) and 00001657 (1.4 cm³). Pancreas: 00001043 (1.0 cm³) and 00005040 (1.5 cm³).
- No organ or lesion had implausible HU: every organ mean was within [−30, 300] HU and under
  5 % of organ voxels were below −200 HU. So, voxel-wise, every mask sits on the right tissue.

### 4.5 Sub-segments

Measured: coverage of the organ by the segment union, the fraction of segment voxels outside
the organ, mutual overlap between segments, and empty segments.

- **Liver.** BDMAP_00003182 has 4.2 % coverage, with segments 3, 5, 6, 7 and 8 empty
  (`BDMAP_00003182_liver.png`). BDMAP_00006241 has 46 %; BDMAP_00004588 has 51 % with segment
  7 empty; BDMAP_00001967 has 65 %. A further 27 rows are at 80–95 %, usually missing a rim or
  the lesion region (`seg_union_lesion_cover` in `rows_vs_csv.csv`). Segments leak outside the
  liver by 5–19 % in 00000031, 00000631, 00003182, 00004708 and 00008891.
- **Pancreas.** Head/body/tail essentially equal the pancreas (Dice ≈ 1.0) except:
  - BDMAP_00001345: 37 % of segment voxels are outside the pancreas; the tail runs past it
    (`BDMAP_00001345_pancreas.png`).
  - BDMAP_00001483 and BDMAP_00003752: 7.6 % and 9.1 % outside.
  - BDMAP_00000934: `pancreas_head` is empty although the union still covers 100 %.
- Segments never overlap each other by more than 1 %.
- **Kidney.** The left and right masks never overlap. `kidney_left` is empty in BDMAP_00009047
  (seed1 kidney row, right kidney only, which is consistent with the CSV organ volume).

### 4.6 Agreement with the CSV columns

All lengths and volumes use the CT affine's voxel sizes (mm), and per-axis spacing is mapped
through the affine, so IPL scans are handled.

| CSV column | best-matching definition from the masks | agreement |
|---|---|---|
| `largest diameter (cm)` | **largest in-plane (axial) Feret diameter** of the largest 26-connected component | median diff −0.05 cm; 96 % within 0.3 cm. 3D Feret is +0.33 cm, equivalent-sphere −0.45 cm |
| `total lesion volume (cm^3)` | lesion voxels × voxel volume | median \|diff\| 0.06 cm³; CSV is usually 1–3 % larger |
| `organ volume (cm^3)` | organ mask voxels (kidney = L + R, *without* lesion) | median 0.4 %, max 3.8 % |
| `num lesions` | 26-connected components | 92 % exact; 98 % once components ≤ 0.1 cm³ are allowed to be dropped. No single size cutoff reproduces the CSV exactly (0.05 cm³ fits best at 94.5 %) |
| `slice thickness (mm)` | spacing along the S/I axis | 100 % except the 36 IPL scans (§4.2) |

Rows flagged:
- **CSV_DIAMETER_MISMATCH (7)**, where the difference is > max(0.5 cm, 10 %). In 6 of the 7 the
  mask's largest component is *bigger* than the CSV says. This is usually two touching lesions
  merged into one component (e.g. BDMAP_00001919 kidney: 9.4 vs 5.7 cm,
  `figures/BDMAP_00001919_kidney.png`) or a thin protrusion (BDMAP_00006534 pancreas: 8.3 vs
  6.3 cm; also 00002921, 00003462, 00005901, 00006195). BDMAP_00001657 (liver) is the reverse:
  1.97 cm from the mask vs 2.8 cm in the CSV.
- **SIZE_BIN_CHANGES (3)** are the rows among those where the mask-derived diameter falls
  outside the label bin (1–2 / 2–8 cm).
- **CSV_LESION_COUNT_MISMATCH (3)** can't be explained by small components:
  - BDMAP_00000211 liver: CSV 5, but there are 6 components all > 0.1 cm³.
  - BDMAP_00000889 kidney: CSV 3 vs 4 components > 0.1 cm³.
  - BDMAP_00003934 liver: CSV 8 vs 9 components > 0.1 cm³.
- **CSV_HEALTHY_BUT_LESION (LOW).** BDMAP_00000533 (liver, label healthy) has a 0.076 cm³
  liver_lesion component. Every other healthy row has an empty lesion mask, and every lesion
  row has a non-empty one.
- **CSV_LABEL_VS_DIAMETER.** Every label agrees with its own CSV diameter; no rows flagged.

### 4.7 CT scans

- All 427 CTs are `int16` with no scaling. **All of them are pre-clipped to [−1000, 1000] HU**
  (min −1000/−999, max 999/1000), so bone and contrast saturate at 1000. This matters when
  choosing intensity normalisation windows.
- There are no blank or constant slices, no NaNs, no implausible spacing (0.48–7.5 mm), and no
  non-mm units.
- In-plane, every CT is cropped relative to the metadata CSV's `shape`, which is expected for
  the Mini release. 11 scans are also cropped in z. This is informational only (the counts are
  in `qc_scans.csv`).
- **LUNG_MASK_WRONG (LOW, 8 scans; lungs aren't one of the 3 organs).** In some scans
  `lung_left`/`lung_right` label gas-filled colon and stomach instead of lung. Figure:
  `BDMAP_00003850.png`, where the "lungs" are the colon. Don't trust lung masks for orientation
  or ROI logic.

## 5. Suggested handling

1. Remove or replace the 11 leaked scans from seeds 0 and 1 (§4.1). Keep at most one copy of
   each within-train duplicate pair.
2. Load masks with `img.get_fdata() > 0.5` (or `np.rint`), never `== 1` or raw `!= 0`.
3. Reorient CT and masks with the **CT's** affine (e.g. `as_closest_canonical` on the CT, then
   apply the same transform to the mask arrays). Don't use each mask's own affine, because of
   the 4 mismatched-header scans. Alternatively, fix those 4 scans by copying the CT affine
   into the mask headers.
4. Drop, or deliberately keep as augmentation, the 3 L/R-mirrored scans (00004957, 00000918,
   00002172). Their affines say the anatomy is mirrored.
5. When cropping or sampling around the organ, use organ ∪ lesion, especially for pancreas,
   because of the ORGAN_MASK_EXCLUDES_LESION rows.
6. Recompute slice thickness from the affine rather than using the CSV column.
7. Review the detached-lesion rows (`LESION_DETACHED_FROM_ORGAN`, HIGH). Some may be lesion
   false positives in neighbouring tissue (e.g. BDMAP_00002921).
