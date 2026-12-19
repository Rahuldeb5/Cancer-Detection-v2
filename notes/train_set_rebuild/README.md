# Training-set rebuild: replacing anomalous rows with QC-clean reserve scans

This follows [`../train_mask_qc/README.md`](../train_mask_qc/README.md), the QC of the original
seeds. The original seed CSVs are kept unchanged in `data/old/`.

**Result:** `data/iid_train_labeled_seed{0,1,2}.csv` are rebuilt. Each still has 150 rows with
exactly the original organ × label × cohort mix. A full re-run of the same QC on the new seeds
finds:
- **no HIGH anomalies** other than cross-seed duplicate copies, which are allowed by design (§5)
- **no mask/label-quality MEDIUM anomalies**
- **no train/test leakage**

Slice thickness now matches the CT affine in 100 % of rows.

## 1. What changed

| where | change |
|---|---|
| `data/iid_train_labeled_seed{0,1,2}.csv` | 101 rows replaced (seed0: 38, seed1: 36, seed2: 27). `slice thickness (mm)` recomputed from the affine (34 rows corrected). All other values are copied verbatim from the original or reserve CSV. |
| `data/iid_train_unlabeled_exclude.csv` | **new.** 240 scans (incl. the 60 val scans, added 2026-12-19) to keep out of the unlabeled pool (§6). |
| `/home/rahuldeb5/datasets/AbdomenAtlasFiltered` | +262 reserve scans extracted (CT + all masks, sha256- and CRC-verified). −92 scans that no seed, the test set or the reserve references any more (`removed_scans.csv`). Now 1,523 scans = new seeds ∪ IID test ∪ reserve; `bdmap_ids.txt` updated. |
| `/home/rahuldeb5/datasets/AbdomenAtlas3.0Mini/{image,mask}_only/*.tar.gz` | **kept** this time, so the removed scans or more reserve scans can be re-extracted. |

Four replaced scans are still on disk because another organ row of the same scan is clean
and stays in a seed: BDMAP_00000211, 00000631, 00000835 and 00001377. For example, the
BDMAP_00000211 liver row was replaced, but its pancreas row stays in seed2.

## 2. Rules used

**A row is bad** if it has any anomaly outside two allow-listed groups:

- **Format** (identical in the IID test set, so the data loader must handle them anyway; not a
  label problem): `MASK_STORED_SCALED_INT8`, `PERMUTED_AXES`, and `CSV_SLICE_THICKNESS_WRONG`.
  The slice-thickness column was fixed in the new CSVs.
- **Benign**: `ORGAN_ENCLOSED_HOLE` (kidney renal sinus), `LUNG_MASK_WRONG` (lungs aren't one of
  the 3 organs), and `CSV_LESION_COUNT_TINY_COMPONENTS` (≤ 0.1 cm³ specks the CSV doesn't count).

Everything else disqualifies the row, including the LOW-severity tiny detached-lesion and
healthy-but-tiny-lesion cases.
- **Scan-level** problems (train/test leak, L/R-mirrored scan, mask-header affine mismatch)
  disqualify every row of that scan.
- **Row-level** problems disqualify only that (scan, organ) row.
- A duplicate scan only counts if both copies are in the **same** seed. None were.

**Reserve rows** are judged by exactly the same rule; any duplicate disqualifies a reserve row.
They went through the same pipeline as the originals:
- `qc_train_masks.py`
- a voxel-level duplicate search over all 1,615 extracted CTs
- `qc_report.py`

**Matching.** Each bad row is replaced by a clean reserve row with the **same organ, label and
cohort**, taking that row's CSV values verbatim. Candidates in each pool are drawn in a fixed
shuffled order (numpy seed 0). A reserve scan is used in only one seed unless its pool runs out,
and never twice in the same seed for the same organ. Replacements take the old row's position
in the CSV.

**Checks the script asserts on the output:**
- each seed has 150 rows
- the organ × label × cohort counts are identical to the original seed
- no duplicate (scan, organ) rows
- no scan from `iid_train_exclude_test_twins.csv`
- no pair from `iid_train_suspected_duplicates.csv` with both copies in the same seed

## 3. Why rows were replaced

A row can have several reasons, so the columns sum to more than the number of rows replaced.

| reason | seed0 | seed1 | seed2 |
|---|---:|---:|---:|
| ORGAN_MASK_EXCLUDES_LESION | 12 | 10 | 13 |
| SEGMENTS_INCOMPLETE | 16 | 11 | 5 |
| LESION_DETACHED_FROM_ORGAN | 4 | 5 | 5 |
| TRAIN_TEST_LEAK | 4 | 7 | 0 |
| SEGMENTS_OUTSIDE_ORGAN | 2 | 3 | 3 |
| CSV_DIAMETER_MISMATCH | 1 | 1 | 5 |
| MASK_AFFINE_MISMATCH | 2 | 2 | 0 |
| LR_MIRRORED | 1 | 0 | 2 |
| CSV_LESION_COUNT_MISMATCH | 2 | 1 | 0 |
| SIZE_BIN_CHANGES | 0 | 1 | 2 |
| LESION_IN_ORGAN_HOLE | 0 | 2 | 0 |
| ORGAN_PART_EMPTY | 0 | 1 | 0 |
| CSV_HEALTHY_BUT_LESION | 1 | 0 | 0 |
| **rows replaced** | **38** | **36** | **27** |

The per-row mapping (old ID → new ID, with reasons) is in [`replacements.csv`](replacements.csv).

## 4. Reserve QC

[`reserve_qc/`](reserve_qc/) holds the same outputs as `train_mask_qc/`. **204 of 270** reserve
rows are clean. Rejections, which can overlap:

| reason | rows |
|---|---:|
| ORGAN_MASK_EXCLUDES_LESION | 24 |
| SEGMENTS_INCOMPLETE | 19 |
| SEGMENTS_OUTSIDE_ORGAN | 9 |
| LESION_DETACHED_FROM_ORGAN | 8 |
| MASK_AFFINE_MISMATCH | 8 |
| LESION_IN_ORGAN_HOLE, CSV_DIAMETER_MISMATCH | 3 each |
| ORGAN_PART_EMPTY, CSV_LESION_COUNT_MISMATCH | 2 each |
| CSV_ORGAN_VOLUME_MISMATCH | 1 |
| **TRAIN_TEST_LEAK** | 1 |

**The metadata duplicate rule missed a leak.** Reserve scan **BDMAP_00002501 is bit-identical
to IID-test BDMAP_00003580** (after RAS reorientation; voxel-verified). It isn't in
`iid_train_exclude_test_twins.csv` or `iid_train_suspected_duplicates.csv`, so the metadata
rule is not a complete leak detector. It was rejected and added to the unlabeled exclude list.
No reserve scan is L/R-mirrored. The reserve's format-only issues are 101 rows with int8-scaled
masks and 19 IPL rows, at similar rates to the original seeds.

**Pool usage** (needed across the 3 seeds vs clean reserve rows):

| organ | label | cohort | needed | clean |
|---|---|---|---:|---:|
| kidney | healthy | 1–5000 / 5001+ | 1 / 1 | 5 / 9 |
| kidney | lesion (1-2 cm) | 1–5000 | 3 | 12 |
| kidney | lesion (2-8 cm) | 1–5000 | 19 | 49 |
| liver | healthy | 1–5000 | **5** | **4** |
| liver | healthy | 5001+ | 3 | 7 |
| liver | lesion (1-2 cm) | 1–5000 | 6 | 10 |
| liver | lesion (2-8 cm) | 1–5000 | 25 | 36 |
| liver | lesion (2-8 cm) | 5001+ | **5** | **5** |
| pancreas | healthy | 1–5000 | 2 | 5 |
| pancreas | lesion (1-2 cm) | 1–5000 / 5001+ | 1 / 1 | 7 / 2 |
| pancreas | lesion (2-8 cm) | 1–5000 | 18 | 29 |
| pancreas | lesion (2-8 cm) | 5001+ | **11** | **12** |

Liver / healthy / 1–5000 ran out, so **BDMAP_00003681 (liver, healthy) is used in both seed0 and
seed2**. This is the only scan reused across seeds. The original random seeds already shared
5–7 scans pairwise; the new ones share 3–7. Two other pools are now fully or almost fully used
(liver 2–8 cm 5001+ and pancreas 2–8 cm 5001+). If future fixes need more scans from those, the
reserve needs topping up. 104 clean reserve rows remain unused (`reserve_status.csv`).

## 5. Final QC of the new seeds ([`final_qc/`](final_qc/))

Counts are unique rows per seed.

| severity | category | seed0 | seed1 | seed2 |
|---|---|---:|---:|---:|
| HIGH | DUPLICATE_SCAN (cross-seed / twin of a removed copy; see below) | 2 | 3 | 2 |
| MEDIUM | MASK_STORED_SCALED_INT8 (format) | 59 | 55 | 58 |
| MEDIUM | PERMUTED_AXES (format) | 11 | 9 | 14 |
| LOW | CSV_LESION_COUNT_TINY_COMPONENTS | 10 | 13 | 8 |
| LOW | ORGAN_ENCLOSED_HOLE (kidney sinus) | 8 | 9 | 6 |
| LOW | LUNG_MASK_WRONG | 1 | 1 | 2 |

Nothing else: no leak, mirrored scan, header mismatch, carved-out or detached lesion,
lesion-in-hole, incomplete or leaking segments, CSV mismatch, or empty organ part.

Agreement with the CSV columns improved:
- diameter: 99.1 % within 0.3 cm, previously 96.2 %
- lesion count: 98.4 % exact once tiny components are allowed
- slice thickness: 100 %

The remaining DUPLICATE_SCAN rows are not within-seed duplicates:
- BDMAP_00002992 (seed1) = BDMAP_00000043 (seed2), and BDMAP_00001906 (seed1) =
  BDMAP_00002720 (seed2): the copies are in different seeds, which is harmless for any one
  training run.
- BDMAP_00001114 (seed0) and BDMAP_00002158 (seed0, seed1) are the correctly oriented copies of
  the removed mirrored scans 00000918 and 00002172. Those were replaced and deleted from disk.

In each case the other copy is on that seed's unlabeled exclude list.

## 6. Unlabeled-pool exclude list (`data/iid_train_unlabeled_exclude.csv`)

The semi-supervised unlabeled pool comes from IID_train, so it can reintroduce what the
labeled seeds removed. Columns are `BDMAP ID`, `applies_to` and `reason`.

- **`applies_to = all` (182 scans):** the 60 validation scans (added 2026-12-19), the 121 scans in `iid_train_exclude_test_twins.csv`, plus
  BDMAP_00002501 (the voxel-verified test twin the metadata rule missed). Keep these out of every
  run.
- **`applies_to = seedK` (19–22 per seed):** suspected (metadata) or voxel-verified twins of
  that seed's labeled scans. Keep them out of that seed's unlabeled pool, so the model doesn't
  see a labeled scan again as an unlabeled one.

The labeled scans of the seed itself obviously also have to be excluded from its unlabeled pool.

## 7. Things the data loader still has to do

These apply to the test set as well, so they belong in code rather than in data selection.
Details are in the QC README §4.2–4.3.

1. Binarise masks with `get_fdata() > 0.5` (or `np.rint`), never `== 1` or raw `!= 0`. 172 of
   the 450 seed rows have at least one int8 −128/127 scaled mask.
2. Reorient CT and masks with the **CT's** affine (34 rows are IPL, i.e. the axial axis is array
   axis 0). Never use a mask's own affine.
3. CT is pre-clipped to [−1000, 1000] HU.

## 8. Reproduce

```bash
# 1. extract reserve scans (tarballs kept; manifests in AbdomenAtlasFiltered/.manifests/reserve/)
.venv/bin/python -I scripts/filter_abdomenatlas.py --csv data/iid_train_reserve.csv --tag reserve --keep-tarballs
# 2. QC the reserve, then a voxel duplicate search over every extracted CT
O=notes/train_set_rebuild/reserve_qc
.venv/bin/python -I scripts/qc_train_masks.py --csv data/iid_train_reserve.csv --out $O --workers 4
.venv/bin/python -I scripts/qc_find_duplicate_cts.py --out $O/duplicate_ct_pairs.csv --split \
  seed0=data/old/iid_train_labeled_seed0.csv seed1=data/old/iid_train_labeled_seed1.csv \
  seed2=data/old/iid_train_labeled_seed2.csv reserve=data/iid_train_reserve.csv test=data/iid_test.csv
.venv/bin/python -I scripts/qc_report.py --qc-dir $O --set reserve=data/iid_train_reserve.csv
# 3. select replacements, write new seeds + exclude list (deterministic; --dry-run writes notes only)
.venv/bin/python -I scripts/rebuild_train_seeds.py
# 4. final QC of the new seeds (qc_train_masks / qc_report default to data/iid_train_labeled_seed*.csv)
O=notes/train_set_rebuild/final_qc
.venv/bin/python -I scripts/qc_train_masks.py --out $O --workers 4
.venv/bin/python -I scripts/qc_find_duplicate_cts.py --out $O/duplicate_ct_pairs.csv --split \
  train_seed0=data/iid_train_labeled_seed0.csv train_seed1=data/iid_train_labeled_seed1.csv \
  train_seed2=data/iid_train_labeled_seed2.csv reserve=data/iid_train_reserve.csv test=data/iid_test.csv
.venv/bin/python -I scripts/qc_report.py --qc-dir $O
```

Memory: `qc_train_masks.py` peaks at about 11 GB with 4 workers, and the duplicate search at
about 5 GB with 3. Run them one after the other, not in parallel.

## Files here

| file | what |
|---|---|
| `replacements.csv` | seed, row index, old ID, organ/label/cohort, reasons, new ID, reused-across-seeds flag |
| `reserve_status.csv` | every reserve row: clean or not, the rejection reasons, which seed(s) use it |
| `removed_scans.csv` | the 92 scans deleted from AbdomenAtlasFiltered and why |
| `reserve_qc/` | QC of the 270 reserve rows (same format as `train_mask_qc/`) plus a duplicate search over all 1,615 CTs |
| `final_qc/` | QC of the new seeds plus a duplicate search |
