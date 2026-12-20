# Merlin CT QC

The 182-scan solid-lesion add-on (Dec 20) has its own QC in `solid_addon/README.md`. The download CSV now lists 3,030 scans; this file covers the first 2,874.

Scope: the 2,874 CTs in `/home/rahuldeb5/datasets/MerlinFiltered/<study_id>.nii.gz`, which come from `data/merlin_unique_scans_download.csv`.
Merlin has **no masks**, so this is image-level QC only. Labels come from radiology-report text, in `data/merlin_{kidneys,liver,pancreas}_1000.csv`.

Verdict: **8 scans must be excluded**, and **7 need a decision depending on the task**. The other 2,859 scans are fine. There are no duplicates, no orientation errors, and no split or CSV inconsistencies.

## Scans to act on (`flagged_scans.csv`)

| study_id | split | organ / group | problem | action |
|---|---|---|---|---|
| AC4214d80 | test | liver A (hemangioma 10–20 mm) | spine reconstruction | **exclude** |
| AC423d938 | test | kidneys A (cyst 20–40 mm) | spine reconstruction | **exclude** |
| AC423e010 | test | liver C (normal) | spine reconstruction (thoracic: no liver at all) | **exclude** |
| AC424276b | train | liver A (mass ≥40 mm) | spine reconstruction (thoracic) | **exclude** |
| AC4243456 | train | liver A (hemangioma 10–20 mm) | spine reconstruction (thoracic: no liver at all) | **exclude** |
| AC4243b14 | train | kidneys A (10–20 mm) | spine reconstruction (lumbar) | **exclude** |
| AC4243b56 | train | kidneys A + liver C | spine reconstruction | **exclude** |
| AC4244c35 | test | pancreas A (cystic 10–20 mm) | spine reconstruction (lumbar) | **exclude** |
| AC4214836 | train | kidneys A (20–40 mm, superior pole) | z coverage 240 mm (upper abdomen only) | check that the organ is covered |
| AC423bf66 | test | kidneys C | z coverage **122 mm**, kidneys only partly covered | probably exclude |
| AC423d29a | train | liver A (<10 mm, dome) | z coverage 220 mm (liver is covered) | probably fine |
| AC423dbed | val | pancreas C | z coverage 209 mm | check that the organ is covered |
| AC42436cf | test | kidneys B | z coverage 206 mm | check that the organ is covered |
| AC4244d7a | val | kidneys C | z coverage 184 mm; kidneys cut off inferiorly | probably exclude |
| AC423ee89 | val | pancreas D | extremely noisy sharp-kernel image | probably exclude |

**Spine reconstructions.** These are narrow-FOV (60–170 mm), bone-kernel reconstructions centred on the spine. In other words, Merlin stored a spine reformat for these studies rather than the abdominal series. The target organ is cut off or absent, so the report label cannot be learnt from the image. In-plane spacing below 0.35 mm separates them cleanly. The next-smallest spacing (0.38 mm) belongs to a normal paediatric scan.

Four of the eight are in Merlin's **test** split. That should be reported if test metrics are compared with published Merlin numbers.

## What was checked (`scripts/qc_merlin_cts.py`, then `scripts/qc_merlin_report.py`)

| check | result |
|---|---|
| loads, 3D, header sane | 2,874/2,874; all `int16`, slope 1 / inter 0, no NaN |
| orientation | **all LAS**, `qform_code 0` / `sform_code 2`, no permuted axes, no obliquity, zooms = affine |
| intensities are HU | air peak at −1,000 ± 30 HU for every scan except the 59 noisy or sharp-kernel ones (−940 to −800; viewed, still HU) |
| blank, constant or repeated slices | none |
| slice continuity (adjacent-slice correlation) | 6 low values; all are the first or last slice, or the noise of spine reconstructions; no real breaks |
| direction sanity (lungs superior, spine posterior, liver right) | the heuristics flagged 118 scans; **all 118 were viewed and every one is correctly oriented** (the flags came from scoliosis, rotated patients, ascites and pelvis-heavy coverage) |
| duplicates (flip-invariant histogram fingerprint, then voxel correlation over 8 flips) | 27 candidates, best r = 0.976, **no duplicates** (the cutoff is 0.99, and padding inflates r between unrelated scans) |
| CSV | study_ids are unique; the split agrees between all organ CSVs and the download CSV; no study is in an organ CSV but missing from the download |
| report image references (`series X image N`, `(X/N)`) | 505 parsed; **none exceeds the slice count**. These refer to the original PACS series, so they don't validate the stored volume |

Every HIGH or MEDIUM scan, and every heuristic-flagged scan (128 in total), was rendered to `renders/<study_id>.png` (coronal, sagittal and axial, window −160/240) and inspected.

## Format facts for loaders (these differ from AbdomenAtlas!)

- **Not clipped.** Raw HU are stored, unlike AbdomenAtlas, which is pre-clipped to [−1000, 1000].
  - The outside-FOV padding is **−3024** in 1,719 scans, and the air floor is −1024 in the others. In padded scans about 21% of voxels are padding.
  - The maximum is 3071 in 1,610 scans. Metal implants reach +18,483 / −9,958 HU (7 scans).
  - **Clip before normalising.** Otherwise the padding dominates the statistics, and the domain shift against AbdomenAtlas is large.
- **Orientation:** all LAS, already axial (axis 2 = S/I), and not permuted. `nib.as_closest_canonical` (or the CONTEXT.md loader pattern) gives RAS with a flip of axis 0 only.
- **qform is unset (code 0).** Readers that use the qform (some ITK settings) must fall back to the sform. nibabel and SimpleITK handle this.
- **Shape and spacing:**
  - Always 512 × 512 in-plane; 66–955 slices (median 402).
  - In-plane spacing 0.23–0.98 mm (median 0.75). Slice spacing is mostly 1.25 or 1.0 mm; one scan is 5 mm (AC42440ee).
  - Z coverage 122–1,180 mm (median 463 mm).
  - Two scans include the legs (e.g. AC4241bb9, 1.18 m).
- **Memory:** at most ~0.5 GB per CT as int16 (512 × 512 × 955). The QC ran 8 workers at about 5 GB of RAM.

## Not covered

- **Patient-level leakage.** The CSVs have no patient ID, so different studies of the same patient in different splits can't be detected. The voxel duplicate check only catches identical scans.
- **Organ-level label correctness.** Labels are report-derived; nothing here checks that the reported lesion is visible.
- **Cross-dataset duplicates against AbdomenAtlas.** These weren't checked, because AbdomenAtlas CTs are clipped and cropped, so the fingerprints aren't comparable. Overlap is also unlikely, since the source institutions differ.

## Files

- `per_scan.csv` / `per_scan.jsonl`: all metrics per scan. The jsonl also holds the 10-HU histograms, and a rerun resumes from it.
- `anomalies.csv`: one row per flag. `summary_counts.csv` gives counts by category.
- `flagged_scans.csv`: the 15 HIGH or MEDIUM scans, with organ, group and the action to take.
- `duplicate_ct_pairs.csv`: all fingerprint candidates, with voxel correlation.
- `csv_crosscheck.csv`: split agreement and parsed image references per organ-CSV row.
- `renders/`: the images that were viewed.
- To rerun: `python scripts/qc_merlin_cts.py --workers 8 && python scripts/qc_merlin_report.py` (about 25 min).
