# Handoff log

## Task 1: 303 Merlin candidate audit vs. report CSV (2026-12-19)

**Source:** task 1 of the task list ("303 Merlin Candidate Audit vs. CSV, Blocker"). Status: done. All 997 study IDs match.

### Result

- **Condition (b) is not met, so candidate discovery (Check 9) stays locked.** 15 of 117 solid lesions in group A (12.8%, 95% CI 8-20) have no faint candidate at the reported sub-segment. The limit was 30-40%.
- **Condition (a) is only half met.**
  - Met: 322 of 499 sized A scans (64.5%, CI 60-69) have a location-matched faint candidate. The bar was 60%.
  - Not met: C and D scans make up 117 of 303's 435 positive scans (26.9%), not the bulk. Most positives are in A (269) and B (49).
- **Recommendation: go on to Check 4 and keep attention pooling parked, but don't filter on location alone.** Candidates from scans with no lesion (C/D) match a random A report's location 36.5% of the time. Adding size within 50% lowers that to 14.4%, against 44.9% for the scan's own report.
- **Ceiling for report filtering:** 224 of 499 A scans (44.9%) have a candidate matching location and size within 50%; 148 (29.7%) within 30%. The rest must be resized, or the method must abstain.
- Wiping C and D removes 117 false-positive scans. Another 58 A scans have a 303 mask, but none of it is at the reported location.

`[DECISION NEEDED]` Condition (a) fails as written. Going on to Check 4 is a judgement based on (b) and the 64.5%.

### Table 1. Group x 303 detection

`binary` = any voxel in 303's own mask. `binary_005` = at least 0.005 cm3 (the 427 in CONTEXT.md). `faint` = any voxel with margin > -6.907.

| group | scans | binary | binary_005 | faint | share of binary calls |
| --- | --- | --- | --- | --- | --- |
| A_localized_lesion | 499 | 269 (53.9%, CI 50-58) | 265 (53.1%, CI 49-57) | 409 (82.0%, CI 78-85) | 61.8% |
| B_partial_lesion | 100 | 49 (49.0%, CI 39-59) | 49 (49.0%, CI 39-59) | 81 (81.0%, CI 72-87) | 11.3% |
| C_clean_normal | 299 | 73 (24.4%, CI 20-30) | 69 (23.1%, CI 19-28) | 184 (61.5%, CI 56-67) | 16.8% |
| D_hard_negative | 99 | 44 (44.4%, CI 35-54) | 44 (44.4%, CI 35-54) | 71 (71.7%, CI 62-80) | 10.1% |
| all | 997 | 435 (43.6%, CI 41-47) | 427 (42.8%, CI 40-46) | 745 (74.7%, CI 72-77) | 100.0% |

After the 3 QC exclusions the groups are 499 / 100 / 299 / 99, not 500 / 100 / 300 / 100. Excluded: `AC4244c35` (A), `AC423dbed` (C), `AC423ee89` (D).

### Table 2. Group A, faint candidates (type x reported size)

Each scan is in exactly one of `no candidate`, `candidate elsewhere only` or `location`. The size columns are subsets of `location`. `zero overlap` = the first two together. Bins include their lower edge (10.0 mm is in 10-20).

| type | size_mm | n | no candidate | candidate elsewhere only | location | location+size 30% | location+size 50% | zero overlap % | zero overlap CI | location % |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| solid | <10 | 3 | 2 | 0 | 1 | 1 | 1 | 66.7 | 21-94 | 33.3 |
| solid | 10-20 | 16 | 3 | 3 | 10 | 7 | 8 | 37.5 | 18-61 | 62.5 |
| solid | 20-50 | 77 | 1 | 3 | 73 | 43 | 59 | 5.2 | 2-13 | 94.8 |
| solid | >=50 | 21 | 1 | 2 | 18 | 8 | 10 | 14.3 | 5-35 | 85.7 |
| solid | all | 117 | 7 | 8 | 102 | 59 | 78 | 12.8 | 8-20 | 87.2 |
| mixed | <10 | 1 | 0 | 1 | 0 | 0 | 0 | 100.0 | 21-100 | 0.0 |
| mixed | 10-20 | 2 | 0 | 0 | 2 | 1 | 2 | 0.0 | 0-66 | 100.0 |
| mixed | 20-50 | 13 | 0 | 0 | 13 | 8 | 10 | 0.0 | 0-23 | 100.0 |
| mixed | >=50 | 3 | 0 | 0 | 3 | 1 | 1 | 0.0 | 0-56 | 100.0 |
| mixed | all | 19 | 0 | 1 | 18 | 10 | 13 | 5.3 | 1-25 | 94.7 |
| cystic | <10 | 90 | 21 | 37 | 32 | 5 | 16 | 64.4 | 54-74 | 35.6 |
| cystic | 10-20 | 129 | 36 | 21 | 72 | 32 | 50 | 44.2 | 36-53 | 55.8 |
| cystic | 20-50 | 53 | 6 | 5 | 42 | 16 | 32 | 20.8 | 12-33 | 79.2 |
| cystic | >=50 | 4 | 1 | 0 | 3 | 1 | 2 | 25.0 | 5-70 | 75.0 |
| cystic | all | 276 | 64 | 63 | 149 | 54 | 100 | 46.0 | 40-52 | 54.0 |
| indeterminate | <10 | 24 | 8 | 9 | 7 | 1 | 2 | 70.8 | 51-85 | 29.2 |
| indeterminate | 10-20 | 43 | 10 | 3 | 30 | 16 | 21 | 30.2 | 19-45 | 69.8 |
| indeterminate | 20-50 | 18 | 1 | 3 | 14 | 8 | 10 | 22.2 | 9-45 | 77.8 |
| indeterminate | >=50 | 2 | 0 | 0 | 2 | 0 | 0 | 0.0 | 0-66 | 100.0 |
| indeterminate | all | 87 | 19 | 15 | 53 | 25 | 33 | 39.1 | 29-50 | 60.9 |
| all | <10 | 118 | 31 | 47 | 40 | 7 | 19 | 66.1 | 57-74 | 33.9 |
| all | 10-20 | 190 | 49 | 27 | 114 | 56 | 81 | 40.0 | 33-47 | 60.0 |
| all | 20-50 | 161 | 8 | 11 | 142 | 75 | 111 | 11.8 | 8-18 | 88.2 |
| all | >=50 | 30 | 2 | 2 | 26 | 10 | 13 | 13.3 | 5-30 | 86.7 |
| all | all | 499 | 90 | 87 | 322 | 148 | 224 | 35.5 | 31-40 | 64.5 |

- **Misses are mostly small cystic or indeterminate lesions.** Zero overlap is 66.1% below 10 mm and 11.8% at 20-50 mm.
- Solid lesions below 20 mm are few (19 scans), so their rates are very uncertain.

### Table 3. Same, by threshold

`faint` margin > -6.907 (every P > 0.001 voxel, plus some at 0.0005-0.001); `sure` margin > -6.213 (only voxels certain to have P > 0.001); `p01`, `p10` margin > logit(0.01), logit(0.1); `binary` 303's own mask.

| threshold | type | n | no candidate | candidate elsewhere only | location | location+size 30% | location+size 50% | zero overlap % | zero overlap CI | location % |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| faint | solid | 117 | 7 | 8 | 102 | 59 | 78 | 12.8 | 8-20 | 87.2 |
| faint | all | 499 | 90 | 87 | 322 | 148 | 224 | 35.5 | 31-40 | 64.5 |
| sure | solid | 117 | 13 | 6 | 98 | 57 | 76 | 16.2 | 11-24 | 83.8 |
| sure | all | 499 | 126 | 78 | 295 | 147 | 208 | 40.9 | 37-45 | 59.1 |
| p01 | solid | 117 | 19 | 4 | 94 | 54 | 67 | 19.7 | 13-28 | 80.3 |
| p01 | all | 499 | 161 | 76 | 262 | 130 | 181 | 47.5 | 43-52 | 52.5 |
| p10 | solid | 117 | 24 | 5 | 88 | 42 | 63 | 24.8 | 18-33 | 75.2 |
| p10 | all | 499 | 202 | 65 | 232 | 100 | 157 | 53.5 | 49-58 | 46.5 |
| binary | solid | 117 | 27 | 7 | 83 | 35 | 59 | 29.1 | 22-38 | 70.9 |
| binary | all | 499 | 230 | 58 | 211 | 93 | 141 | 57.7 | 53-62 | 42.3 |

**The 60% bar depends on the threshold.** With `sure` it is 59.1%, just below. The exact P > 0.001 result lies between 59.1% and 64.5%. The solid result passes at every threshold.

### Table 4. Chance level

The A reports matched to candidates from their own scan, another A scan, or a C/D scan (mean of 20 random draws).

| threshold | candidates_from | location % | loc+30 % | loc+50 % |
| --- | --- | --- | --- | --- |
| faint | own scan | 64.5 | 29.7 | 44.9 |
| faint | another A scan | 55.2 | 16.1 | 25.3 |
| faint | C+D scan | 36.5 | 8.4 | 14.4 |
| sure | own scan | 59.1 | 29.5 | 41.7 |
| sure | another A scan | 48.7 | 14.3 | 22.6 |
| sure | C+D scan | 29.8 | 7.8 | 12.8 |
| p01 | own scan | 52.5 | 26.1 | 36.3 |
| p01 | another A scan | 43.1 | 12.3 | 20.0 |
| p01 | C+D scan | 22.4 | 6.3 | 10.4 |
| p10 | own scan | 46.5 | 20.0 | 31.5 |
| p10 | another A scan | 37.6 | 10.4 | 17.1 |
| p10 | C+D scan | 17.6 | 4.2 | 7.1 |
| binary | own scan | 42.3 | 18.6 | 28.3 |
| binary | another A scan | 33.6 | 9.0 | 14.9 |
| binary | C+D scan | 14.1 | 2.8 | 5.2 |

### Table 6. Matches by lesion type and size, next to luck (added 2026-12-20)

`location+size` is within 50%. Luck = the same report matched to every one of the 398 C/D scans. This is exact, so the totals (36.8%, 14.8%) differ slightly from the random draws in Table 4 (36.5%, 14.4%).

| type | size_mm | reports | location | luck location | location+size | luck location+size |
| --- | --- | --- | --- | --- | --- | --- |
| solid | <10 | 3 | 1 (33.3%) | 33.7% | 1 (33.3%) | 16.4% |
| solid | 10-20 | 16 | 10 (62.5%) | 33.2% | 8 (50.0%) | 17.1% |
| solid | 20-50 | 77 | 73 (94.8%) | 40.6% | 59 (76.6%) | 10.5% |
| solid | >=50 | 21 | 18 (85.7%) | 37.2% | 10 (47.6%) | 1.8% |
| solid | all | 117 | 102 (87.2%) | 38.8% | 78 (66.7%) | 10.0% |
| mixed | <10 | 1 | 0 (0.0%) | 23.4% | 0 (0.0%) | 11.1% |
| mixed | 10-20 | 2 | 2 (100.0%) | 29.1% | 2 (100.0%) | 14.3% |
| mixed | 20-50 | 13 | 13 (100.0%) | 37.1% | 10 (76.9%) | 10.8% |
| mixed | >=50 | 3 | 3 (100.0%) | 38.9% | 1 (33.3%) | 1.4% |
| mixed | all | 19 | 18 (94.7%) | 35.9% | 13 (68.4%) | 9.7% |
| cystic | <10 | 90 | 32 (35.6%) | 34.7% | 16 (17.8%) | 14.3% |
| cystic | 10-20 | 129 | 72 (55.8%) | 37.7% | 50 (38.8%) | 20.2% |
| cystic | 20-50 | 53 | 42 (79.2%) | 38.3% | 32 (60.4%) | 13.3% |
| cystic | >=50 | 4 | 3 (75.0%) | 30.2% | 2 (50.0%) | 0.5% |
| cystic | all | 276 | 149 (54.0%) | 36.7% | 100 (36.2%) | 16.7% |
| indeterminate | <10 | 24 | 7 (29.2%) | 30.6% | 2 (8.3%) | 12.7% |
| indeterminate | 10-20 | 43 | 30 (69.8%) | 38.5% | 21 (48.8%) | 21.3% |
| indeterminate | 20-50 | 18 | 14 (77.8%) | 32.4% | 10 (55.6%) | 10.2% |
| indeterminate | >=50 | 2 | 2 (100.0%) | 27.9% | 0 (0.0%) | 1.4% |
| indeterminate | all | 87 | 53 (60.9%) | 34.8% | 33 (37.9%) | 16.2% |
| all | <10 | 118 | 40 (33.9%) | 33.8% | 19 (16.1%) | 14.0% |
| all | 10-20 | 190 | 114 (60.0%) | 37.4% | 81 (42.6%) | 20.1% |
| all | 20-50 | 161 | 142 (88.2%) | 38.6% | 111 (68.9%) | 11.4% |
| all | >=50 | 30 | 26 (86.7%) | 35.8% | 13 (43.3%) | 1.6% |
| all | all | 499 | 322 (64.5%) | 36.8% | 224 (44.9%) | 14.8% |

- **Below 10 mm, matches are no better than luck** (location 33.9% vs 33.8%; location+size 16.1% vs 14.0%).
- At 20-50 mm, location+size is far above luck for every type (68.9% vs 11.4% overall).

### Other measurements

- **Candidates are usually too small.** The best location-matched candidate has a median of 0.81x the reported diameter (solid 0.82x, lesions of 50 mm or more 0.52x). 68 of 322 are below half the reported size and 30 are above 1.5x.
- **166 of the 322 location-matched scans have more than one matching candidate,** so Check 4 needs a tie-break rule.
- **Stricter location rules** (A scans matched / solid scans matched, faint): any voxel within 20 mm 322 / 102; at least half the candidate within 20 mm 311 / 98; any voxel within 10 mm 305 / 100; touching the sub-segment 274 / 90.
- **Small specks explain some C/D positives.** With a minimum of 0.1 cm3 the binary positives are A 232, B 46, C 51, D 36; with 0.5 cm3 they are 193, 39, 31, 29.
- **Using 303's own pancreas instead of TotalSeg** gives almost the same result: 65.3% location match, 12.0% solid zero overlap.

### Anomalies

1. **No Merlin organ masks existed.** TotalSeg 2.18.0 (organs only) was run on 771 scans, including all 745 with a faint voxel. The other 226 have no candidate, so a mask cannot change their result. **They still need masks if a later step uses the pancreas on every scan.**
2. **The head/body/tail rule was undefined in CONTEXT.md.** One was defined here (see Method). Held-out voxel accuracy is 0.898 on TotalSeg pancreases (Dice head 0.94, body 0.79, tail 0.90).
3. **Pancreas almost absent in some scans.** `AC4215081` (A, cystic fibrosis) has none in either model. `AC4240827` (A) and `AC423fa9f` (D) use 303's own pancreas because TotalSeg found under 5 cm3. `AC4241513` (A, solid) has 1.0 cm3, so its zero overlap may be an organ-mask failure rather than a missed lesion.
4. **Two large solid lesions are missed:** `AC423e31e` (57 mm, tail, no faint voxel at all) and `AC424223a` (70 mm, tail, 8 candidates, none near the tail). Also check `AC4242363` (79 mm, body). **Look at these first.**
5. **Some "solid" zero-overlap cases are doubtful targets:** a lipoma (`AC42157bc`), a likely splenule (`AC424349d`) and masses "adjacent to" or "near" the head (`AC423efc4`, `AC424395b`).
6. **Report fields:** `AC423f4bb` and `AC4241b04` have no `largest_lesion_location`, so `head_body_tail_all` was used. `AC4213e26` is stored as 10.0 mm but the report says "less than 1 cm". In 34 A scans the largest lesion's type differs from `lesion_type_overall`. About 21 A reports (text search) give a three-axis or craniocaudal size, so the stored "axial" diameter may not be axial.
7. **Mask vs. saved margin:** 47 scans differ by 2-8 voxels (rounding at margin 0). No scan changes status. Grids and orientation are correct for all 997.
8. **Left/right check:** no mirrored scan. `AC4243510` was flagged by 1.6 mm, but its kidneys are on the correct sides.
9. **`merlin_pancreas_scan_fields.csv` was not in the repo.** It was copied from the PC's Downloads folder to `data/`.
10. **deep ran out of free RAM for a short time** when a first version of the caching script ran beside four TotalSeg jobs. It was stopped and rewritten, and no job was lost.

### Method

- **Candidates:** 26-connected components of 303's saved margin (`_logit.nii.gz`).
- **Diameter:** largest in-plane distance between voxel centres on any axial slice, in mm from the canonical CT affine (same as the mask QC).
- **Location match:** any candidate voxel within 20 mm of a reported sub-segment. Neck counts as head or body. "body;tail" matches either.
- **Size match:** candidate diameter within 30% or 50% of `largest_axial_diameter_mm`.
- **Head/body/tail rule:** geodesic position along the pancreas from head end (0) to tail tip (1). Head < 0.40, body 0.40-0.64, tail >= 0.64. Fitted on 75 AbdomenAtlas scans, tested on 75 others. Check on 37 Merlin scans with reference sub-segments: accuracy 0.91 on the reference pancreas, 0.90 on 303's.
- **TotalSeg on two machines:** 247 of the 771 masks were made on the PC's RTX 5070, the rest on deep (same TotalSeg version and weights; torch cu130 on the PC, cu126 on deep). On 2 scans run on both, Dice was above 0.9999 for every organ.

### Files

| file | contents |
|---|---|
| `notes/audit_303_merlin/candidates.csv` | **Input for Check 4.** One row per candidate and threshold (use `threshold == "faint"`): volume, axial diameter, margin, centre, distance to and share within 20 mm of head/body/tail |
| `notes/audit_303_merlin/per_scan.csv` | One row per scan: report fields, candidate counts, location and size matches, best candidate |
| `notes/audit_303_merlin/table1-5_*.csv` | The tables above, plus candidates per scan |
| `notes/audit_303_merlin/{organ,laterality,stage1_prediction_check}.csv` | Pancreas and sub-segment volumes, left/right check, prediction check |
| `src/audit/` | Scripts (also on deep) |
| deep: `nnUNetv2/organ_masks/totalseg_2.18.0_merlin_pancreas/masks/` | 771 TotalSeg masks |
| deep: `nnUNetv2/audit_303_merlin/cache/` | Faint voxels of all 997 scans |

### Next

1. Decide on condition (a), then start Check 4 from `candidates.csv`, using location **and** size.
2. Look at the scans in anomalies 3 and 4.
3. Update CONTEXT.md: the sub-segment rule is now defined, and 771 Merlin pancreas scans have TotalSeg masks. Not changed in this task.

---

## Merlin solid-lesion add-on (2026-12-20)

**Goal:** get 182 more solid pancreas scans ready for a larger redo of 503. Status: done. No model was run.

### Result

| step | result |
|---|---|
| Overlap | None of the 182 was in the pancreas pool. 26 were already on disk (kidney or liver lists) |
| Download | 156 scans, 18.6 GB, 0 failed, MD5-checked |
| QC | 0 excluded, 0 duplicates against all 3,030 Merlin scans |
| Conversion | 182 of 182 match their raw CT voxel for voxel (after RAS flip and HU clip) |
| Copy to deep | all 156 new files match by checksum |
| Pools | new `merlin_pool/pancreas_all/` with 1,179 scans (1,146 after the drop below); `pancreas/` still has 997 |

### Things to know

- **23 scans have neither size nor location** in the report. They are in a new group, `E_no_size_or_location`.
- **33 scans may not be useful as solid pancreatic lesions:** 12 `likely_no_solid_lesion`, 21 `outside_pancreas`. They are flagged in `review_flag` and were dropped from the pool later that day. The flags come from the report sentences; the CTs were not checked for them.
- **5 sizes are wrong or missing** (`check_size`): `AC4240a77`, `AC4214199`, `AC42403cb`, `AC423e061`, `AC4242720`. The stored values were not changed.
- `merlin_unique_scans_download.csv` now lists 3,030 scans and has a `source` column. The 26 shared scans also got their pancreas role there.

### Files

| file | contents |
|---|---|
| `data/merlin_pancreas_solid_addon_fields.csv` | the 182 scans in the format of `merlin_pancreas_scan_fields.csv`, plus review columns |
| `data/merlin_pancreas_all.csv` | all 1,182 pancreas scans; 1,146 have `excluded` empty |
| `notes/merlin_qc/solid_addon/` | QC results |
| `src/nnunet/prepare_merlin.py` | now also converts the add-on and builds `pancreas_all/` (also on deep) |

### Next (before redoing 503)

1. ~~Decide whether to drop the 33 doubtful scans.~~ Dropped on 2026-12-20 (`data/merlin_pancreas_exclude.csv`). `pancreas_all/` now has **1,146** scans (997 + 149) on both machines.
2. ~~Run 303 on the 149 new scans.~~ Done 2026-12-20 on deep GPU 1 (15:07 to 19:05). 0 errors; lesion in 130/149 (87%). Outputs in `merlin_predictions/pancreas/Dataset303_…__seg_addon/`; all 1,146 linked in `…__seg_all/`. Reproducibility checks on 4 old scans passed. Logs: `logs/deep/pipeline/run_303_addon.log`, `merlin_303_addon.log`.
3. ~~Build the student under a new dataset ID~~ Started 2026-12-20 as **603** (503's recipe on the 1,146 pool, real x6, GPU 0) and **703** (603 + 239 report-chosen solid scans x2, real x7, GPU 1), by `src/nnunet/run_603_703_seed0.sh` in tmux `p603`. Dataset, plan and preprocessing checks all passed. Trained Dec 20 20:35/20:45 to Dec 21 05:58/06:24 (about 120 s per epoch, CPU-bound with two runs). Val Dice 503 0.241, 603 0.228, 703 0.200; detected 9/16, 8/16, 8/16; healthy clean 4/4, 2/4, 3/4. No difference is significant on 16 scans. Test not run (on hold).
4. ~~Score 603 and 703 on the fixed pancreas test sets together with the other models.~~ Done 2026-12-22, see the 2026-12-22 entry. **603 and 703 are not used further; 503 is the active model.**

## 2026-12-21 — Merlin frozen layer4 (MaskCLIP) spatial probe (PC, RTX 5070)

**Result: FAIL.** Merlin's frozen CLIP encoder shows no usable spatial signal for pancreatic lesions before pooling. Inside the oracle pancreas box, Top-1 is at chance for every prompt, metric and score type.

| | value |
|---|---|
| Scans | 50 (seeds 0–2 + val + 5 reserve 1–2 cm; seed 42): 15 `<20 mm`, 35 `≥20 mm` (native 3D max diameter). FOV: all 50 inside 224×224×160 |
| Gate (`<20 mm`, short ensemble, `dot`, pos − neg, Top-1, oracle box, any overlap) | 0/15 vs exact chance 0.083, Poisson-binomial p = 1 → **FAIL** |
| All 50, same variant | 6/50 = 0.12 vs chance 0.13 |
| Oracle pancreas-size prior (box cell with most GT pancreas∪tumor) | 31/50 = 0.62; `<20 mm` 4/15 |
| Sanity checks | identical input to Merlin's own transforms; head = single `Conv3d(2048, 512, 1×1×1)`; layer4 (1, 2048, 10, 7, 7) = (z', x', y'); cell mean = global embedding (1e-6); thin-slab axis and alignment checks pass |

### Things to know

- **Cell footprint:** layer4 cell j is centred at input voxel 16j (z) and 32j (x, y), half a cell before the naive 16×32×32 blocks. The first run's block-footprint slab check failed in z. Centred footprints are primary, and blocks are reported as a sensitivity check (`rf_alignment.txt`).
- **Block footprint:** short ensemble `dot` diff hits 14/50 in the box vs 0.13 chance (p = 0.003). It's one of more than 480 exploratory variants, it's below the pancreas prior, and the gate fails there too (3/15 vs 0.10, p = 0.18).
- **Whole-volume rates** beat uniform 1/490 chance only as much as an "upper abdomen" prior would; the oracle prior does far better.
- Only 15 scans under 20 mm exist in the off-test pool (3D diameter ≥ the CSV's axial diameter), so the small stratum has low power.
- **Merlin assets on the PC:** `/home/rahuldeb5/models/Cancer-Detection-v2/merlin/` (repo pinned at e1552df, CLIP checkpoint, Longformer config and tokenizer only). monai 1.6.2, transformers 5.27.1, nltk and tabulate were added to `.venv`.

### Files

| file | contents |
|---|---|
| `outputs/merlin_maskclip_probe/probe_merlin_maskclip.py` | the probe (`--n-scans --seed --out-dir --summarize-only`) |
| `…/summary_table.{md,csv}`, `gate.json` | stratified hit rates vs exact chance, Poisson-binomial p for every variant |
| `…/per_scan_results.csv`, `per_scan_long.csv` | per-scan N, K, chance and hit flags |
| `…/overlays/` | 8 axial PNGs (`<20 mm` has only 1 hit for the overlay variant) |
| `…/rf_alignment.txt`, `rf_alignment_check.py`, `sanity_checks.json` | alignment evidence |
| `logs/pc/merlin_maskclip_probe/run_20261221_1650.log` | run log |

## 2026-12-22 — Test on the bigger test set; continuing with 503

**Decision: continue with `503`. Ignore 603 and 703** (don't build on them, compare against them or include them in new runs; files are kept). **The bigger test set is the one to use from now on:** `pancreas_lesion_all` (318 lesion scans = 109 original + 209 supplement) and `pancreas_healthy200` (200 healthy).

### Results (seed 0)

| model | lesion Dice | lesion scans detected | false lesions per lesion scan | healthy scans with no false alarm | false lesions per healthy scan | organ Dice lesion / healthy |
|---|---|---|---|---|---|---|
| 103 | 0.184 | 146/318 (46%) | 0.64 | 88/200 (44.0%) | 0.99 | n/a |
| 303 | 0.196 | 160/318 (50%) | 0.28 | 169/200 (84.5%) | 0.16 | 0.770 / 0.804 |
| **503** | **0.234** | **199/318 (63%)** | 0.51 | 123/200 (61.5%) | 0.47 | 0.768 / 0.810 |
| 603 | 0.223 | 192/318 (60%) | 0.42 | 135/200 (67.5%) | 0.35 | 0.771 / 0.810 |
| 703 | 0.233 | 185/318 (58%) | 0.44 | 137/200 (68.5%) | 0.39 | 0.771 / 0.811 |

- **Dice vs 503 (paired bootstrap):** 603 −0.011 (p = 0.02), 703 −0.001 (p = 0.85), 303 −0.039 (p < 0.001), 103 −0.050 (p < 0.001).
- **503 by lesion size** (Dice, scans detected): <1 cm 0.013, 1/15; 1–2 cm 0.155, 42/95; 2–5 cm 0.312, 134/179; ≥5 cm 0.131, 22/29. Large lesions are usually found but badly outlined, and organ Dice is also low there (0.570).

### Where things are

deep paths are under `/home/admin/ssd/Cancer-Detection-v2/nnUNetv2/`.

| what | path |
|---|---|
| 503 weights (only on deep) | `nnUNet_results/Dataset503_Seed0PancreasOrganST/nnUNetTrainer_250epochs__nnUNetPlans__3d_fullres/fold_all/checkpoint_final.pth` |
| 503 export zip (deep) | `exports/Dataset503_Seed0PancreasOrganST.zip` |
| 603 and 703 (unused) | same two folders, `Dataset603_Seed0PancreasOrganSTAll` and `Dataset703_Seed0PancreasOrganSTSolid` |
| predictions, all five models (deep) | `predictions/iid_test_fixed/seed0/<set>/Dataset<ID>_…__nnUNetTrainer_250epochs/` |
| scores (deep) | `predictions/iid_test_fixed/seed0/<set>/{results.csv,results_vs503.csv,per_case__*.csv}`, `…/organ_dice/<set>/` |
| scores (repo) | `outputs/iid_test_fixed_seed0/` |
| tables (repo) | `figures/test_comparison_103_303_503_603_703.png`, `figures/test_503_detailed_results.png` |
| logs (repo) | `logs/deep/test_fixed/` |

The `timing*.csv` files of this test run were deleted on both machines (not needed).

## Task 2: report-filtered students 503-neg-only (803) and 503-neg+pos (903) (2026-12-22)

**Status: done (scored 2026-12-23). 903 passes the gate, narrowly; 803 fails on specificity.** 503 is still the active model until someone decides otherwise.

**Question:** does filtering 303's Merlin pseudo-masks with the reports recover 303's specificity while keeping 503's sensitivity?

### Results (seed 0, 318 lesion + 200 healthy scans, image only)

| | 303 | 503 | 803 (neg-only) | 903 (neg+pos) |
|---|---|---|---|---|
| Healthy clean rate | 84.5% | 61.5% | 70.5% | 82.0% |
| FP / healthy scan | 0.160 | 0.465 | 0.385 | 0.200 |
| Lesion scans detected | 50.3% | 62.6% | 61.9% | 56.9% |
| Lesion-level sensitivity | 44.3% | 56.5% | 55.7% | 50.7% |
| Mean Dice | 0.196 | 0.234 | 0.230 | 0.215 |
| 10-20 mm: detected / Dice (n=95) | 30.5% / 0.108 | 44.2% / 0.155 | 44.2% / 0.152 | 37.9% / 0.149 |
| Detected at 303's FP/healthy | 50.3% | 47.8% | 54.1% | 53.8% |
| Same, interpolated (not in the gate) | 50.3% | 50.0% | 54.1% | 53.8% |

| gate | 803 | 903 |
|---|---|---|
| Clean >= 80% and FP/healthy <= 0.20 | **fail** | pass (exactly 0.200) |
| Detection above 303, p < 0.05 | pass (+11.6 points, p < 0.001) | pass (+6.6, p = 0.002) |
| Above 503 at matched FP (point estimate) | pass (+6.3, p = 0.27) | pass (+6.0, p = 0.083) |
| **Overall** | **FAIL** | **PASS** |

903 does not beat 803: -0.3 points at matched FP (p = 0.85), and fewer 10-20 mm lesions detected at the default threshold (-6.3 points, CI [-12.2, -1.0]).

All CIs, sizes and pairs, and how to read them: `outputs/exp503_report_filtered/iid_test_comparison.md`. Main cautions: 903's FP is on the limit, no matched-FP difference is significant, there is one training seed, and the test set had already been used to choose 503.

The interpolated row was added on 2026-12-23 after a trial on 303/503 only, before any 803/903 score was seen, because 503's probabilities saturate at 1.0. The gate rule was not changed. 303 and 503 reproduce their saved scores exactly.

### Setup (differences from 503)

| | 503 | 803 (neg-only) | 903 (neg+pos) |
|---|---|---|---|
| Real scans | 50 x5 | 50 x5 | 50 **x3** (keeps the real share at ~20%) |
| Merlin C/D (398) | 303's mask | lesions wiped (117 scans had some) | same as 803 |
| Merlin A/B (599) | 303's mask | 303's mask | 178 kept, 421 left out |
| Case IDs (real share) | 1,247 (20.0%) | 1,247 (20.0%) | 726 (20.7%) |
| Merlin scans with a lesion label | 435 | 318 | 178 |

- `fold_all`, not Fold 0 as in the task text: 503 was trained on `fold_all`.
- Removed lesion voxels become 1 inside the TotalSegmentator pancreas and 0 elsewhere (approved 2026-12-22; the task text said 0).
- The match rule is in CONTEXT.md. It was fixed before training.

### A/B scans in the filter

| reported size | empty in 303 | rejected | kept | all |
|---|---|---|---|---|
| <20 mm | 204 | 67 | 56 | 327 |
| >=20 mm | 44 | 67 | 92 | 203 |
| none given | 33 | 6 | 30 | 69 |
| all | 281 | 140 | 178 | 599 |

- Rejected because of size 72, location 62, no single component matching both 3, no size or location in the report 3.
- In group A, all 141 scans that Task 1 matched on 303's own mask are kept, plus 2 through the +-5 mm floor.
- In the kept scans, 283 components became 197. The report describes mainly the largest lesion, so some removed components in multi-lesion scans may be real.

### How to rebuild the whole chain (303 -> 503 -> 803, 903)

This is what was run for seed 0, in order. Run everything on `deep` from the repo root, in tmux, after `source src/nnunet/env.sh`. Use the scripts in `src/`: the older copies in `scripts/nnunet/` differ. `S` = seed digit, `N` = `nnUNetv2`. "Seed" means the 50-scan draw (`data/iid_train_labeled_seed{S}.csv`), not a training random seed.

| # | step | script | output | time (seed 0) |
|---|---|---|---|---|
| 1 | lesion-only dataset, on the PC (it has the CTs) | `prepare_nnunet_raw.py --seed S --organs pancreas --workers 1` | `ct_canonical/`, `nnUNet_raw/Dataset1S3_*` | |
| 2 | copy both to deep | rsync; image links are relative | | |
| 3 | TotalSegmentator pancreas of the 50 CTs | `.venv_totalseg/bin/python src/totalseg/run_totalseg.py --input_dir N/ct_canonical --output_dir N/organ_masks/totalseg_2.18.0 --ids ...`, with `TOTALSEG_HOME_DIR=$PWD/totalseg_home` | `organ_masks/totalseg_2.18.0/masks/` | |
| 4 | organ + lesion labels (2S3, dataset only) | `src/totalseg/build_organ_datasets.py --root N --masks <step 3 masks> --seed S --organs pancreas` | `Dataset2S3_*Organ` | |
| 5 | flat 3-class version (3S3) | `src/totalseg/derive_multiclass_dataset.py --root N --seed S --organs pancreas` | `Dataset3S3_*OrganMC` | |
| 6 | plan, preprocess, train 303, predict val | as in `scripts/nnunet/run_303_seed0.sh` (`nnUNetv2_plan_and_preprocess -d 303 -c 3d_fullres -np 1`, then `train_on_gpu.sh 303 1`) | 303 weights | 10 min + 5.5 h |
| 7 | 303 predicts the 997 Merlin scans | `run_503_seed0.sh` step 1 (`predict_compact.py --lesion_channel 2 --save_seg --save_logit`) | `merlin_predictions/pancreas/Dataset303_*__seg/` | 9.5 h on 2 GPUs |
| 8 | build, preprocess, train 503 | `run_503_seed0.sh` steps 2-6 | 503 weights | 1.8 h + 6.4 h |
| 9 | filter the pseudo-masks | `filter_pseudo_masks.py --root N --out N/merlin_predictions/pancreas/Dataset303_report_filtered` | `neg/`, `negpos/`, `pool_negpos/`, manifest | minutes |
| 10 | build, preprocess, check 803 and 903 | `run_803_903_seed0.sh prep` | both datasets | 40 min |
| 11 | train both, predict val and test | `run_803_903_seed0.sh train` | weights, predictions | 10 h + 6.6 h |
| 12 | 303 and 503 on the current test sets | `run_test_fixed_seed0.sh` (predicts, then `score_test.py`, `score_organ.py`) | `predictions/iid_test_fixed/` | about 3.3 h per model |
| 13 | paired comparison | `eval_report_filtered.py score --root N --out <dir> -j 8`, then `compare --out <dir>` | `iid_test_comparison.{csv,md}` | 5 min per model, then 1 s |

Shared by every draw, so not repeated: the 997 Merlin CTs (`merlin_pool/pancreas`), their TotalSegmentator masks (`organ_masks/totalseg_2.18.0_merlin_pancreas/masks`), the parsed reports (`data/merlin_pancreas_scan_fields.csv`), val and both test sets.

**Fixed in the scripts for seed 0.** Everything from step 6 on needs its own copy or arguments for another draw:
- Dataset names, IDs, `seed0` folders and log names in all `run_*_seed0.sh`, `filter_pseudo_masks.py` (503 raw folder, 303 predictions), `check_803_903.py` (`D`, `S503`, `T303`, the filter folder) and `eval_report_filtered.py` (`MODELS`, `NAMES`, `PAIRS`, `"303"` / `"503"` / `"803"` / `"903"` in `compare`, the `seed0` prediction paths and the report title).
- **The real-scan repeats of the 903 dataset (x3) depend on how many scans the filter keeps.** Repeats = Merlin scans / 200, rounded, gives about 20% real (997 -> 5, 576 -> 3). It is set in two places: `run_803_903_seed0.sh` (`--repeat 3` and `REP=3`) and `check_803_903.py` (`rep`).
- `check_803_903.py` fails if 303 left an empty pancreas on a C/D scan. With seed 0 there was none; another teacher may differ.
- `scripts/nnunet/run_303_seed0.sh` calls the old `scripts/` copies, waits for unrelated predictions, and checks 303's plans against a preprocessed 203. Without 203, skip that check: 203 is only needed as a raw dataset.
- `run_503_seed0.sh` steps 6-8 use the old test sets (`pancreas_lesion`, `pancreas_healthy110_s0`). Use `pancreas_lesion_all` and `pancreas_healthy200` instead. `run_test_fixed_seed0.sh` step 1 only links old seed-0 predictions.
- `eval_report_filtered.py` compares against `score_test.py` only where a `per_case__*.csv` exists; without one it skips that check silently. 803 and 903 were not run through `score_test.py` or `score_organ.py`, so they had no organ Dice until 2026-12-23 (`outputs/iid_test_fixed_seed0/organ_dice_803_903/`).

**Same for every draw, don't re-tune:** the match rule, the gate and the matched-FP rule (docstrings of `filter_pseudo_masks.py` and `eval_report_filtered.py`).

**Known traps:**
- `deep` has the CTs (`ct_canonical/`) and TotalSegmentator masks of the seed-0 draw and the val CTs only. CTs for other draws must be copied from the PC (steps 1-2) and segmented (step 3).
- Each student uses its own teacher's plans. The 303 plans were made from its own 50 scans, and **plans differ between draws**: patch 64x160x192 at 0.798 mm for seed 0, 80x128x192 at 0.817 mm for Dataset113. This conflicts with the "one shared plan" rule in CONTEXT.md; see the open point there.
- Train all models that are compared on the 2080 Tis (GPU 0, 1).
- Preprocessed files are links: 503 -> 303, 803 -> 303 and 503, 903 -> 303, 503 and 803. Keep all of them. Disk: about 66 GB for 503, 8 GB for 803, 4 GB for 903; 2.6 TB is free.
- `logs/train_*_driver.log` is buffered and looks stuck. Follow `nnUNet_results/.../fold_all/training_log*.txt`.
- Never edit a driver script while it runs.

### Checks passed before training

Plans identical to 503's; same 50 real scans and labels; only lesion voxels changed; C/D scans have no lesion and a non-empty pancreas; re-preprocessed CTs identical to 503's; no scan ID shared with the 518 test or 60 val scans. Merlin was never checked for duplicates against AbdomenAtlas.

### Where things are

| what | path |
|---|---|
| filtered masks, manifest (deep) | `nnUNetv2/merlin_predictions/pancreas/Dataset303_report_filtered/` |
| run log (deep) | `nnUNetv2/logs/run_803_903.log`, `train_{803,903}_driver.log`, `score_803_903.log` |
| weights (only on deep) | `nnUNetv2/nnUNet_results/Dataset{803,903}_*/nnUNetTrainer_250epochs__nnUNetPlans__3d_fullres/fold_all/checkpoint_final.pth`; zips in `exports/` |
| test predictions (deep) | `nnUNetv2/predictions/iid_test_fixed/seed0/<set>/Dataset{803,903}_*/`; per-scan scores in `.../seed0/exp503_report_filtered/` |
| repo outputs | `outputs/exp503_report_filtered/`; logs in `logs/deep/pipeline/` and `logs/deep/nnunet_training/` |

If it is interrupted, run `src/nnunet/run_803_903_seed0.sh train` again: it resumes. It trains, predicts val, then predicts the test sets (finished 2026-12-23 12:07). Scoring is separate: `src/nnunet/eval_report_filtered.py score`, then `compare`.

## Task 3: the pancreas chain on seed 1 (313, 513, 813, 913) (2026-12-23, in progress)

The seed 0 chain 303 -> 503 -> 803/903, repeated with the 50 scans of the seed 1 draw. They share no scan with seed 0, val or the test sets. **Status 2026-12-25: 313 and 513 trained and tested; 813 and 913 not trained yet.**

### Results so far (318 lesion + 200 healthy scans)

| | 303 | 503 | 313 | 513 |
|---|---|---|---|---|
| test Dice | 0.196 | 0.234 | 0.161 | 0.195 |
| lesion scans detected | 160 | 199 | 170 | 198 |
| healthy scans with no false alarm | 84.5% | 61.5% | 83.5% | 61.5% |
| false lesions per healthy scan | 0.16 | 0.47 | 0.20 | 0.49 |

513 improves on 313 as 503 did on 303: more lesions found and better Dice, but many more false alarms. Paired tests are in CONTEXT.md.

### Differences from seed 0

- **Plans:** 313 and its students use 303's plans (patch 64x160x192), not plans made from the seed 1 scans, so that the draws differ only in their scans. This includes seed 0's CT intensity statistics.
- **`AC421542f` (group D) `[DECISION NEEDED]`:** 313 finds no pancreas on it, and `check_803_903.py` stops on that. 303 marked 0.19 cm3; TotalSegmentator finds 4.5 cm3. Keep it as is (closest to seed 0) or leave it out of 813 and 913.
- **TotalSegmentator on Merlin is not fully shared between draws.** The masks only covered scans where 303 predicted a lesion. 313 predicts one on 31 other scans; those masks, and `AC421542f`, were added on 2026-12-24 (`organ_masks/run_seed1_totalseg_merlin.sh` on deep). A new teacher needs the same check before `filter_pseudo_masks.py`.
- 313 predicts a lesion in A 245/499, B 56/100, C 85/299, D 41/99 (303: 265, 49, 69, 44).

### How to run it

`src/nnunet/run_seed1.sh all` on deep, in tmux. Finished stages are skipped and training resumes, so after a stop run the same command again. The filter, check and evaluation scripts take `--seed` (default 0). `scripts/make_test_tables.py --seed 1 --models 313 513 --detail 513 --highlight 513` makes the figures, after copying the scores from deep.

### Where things are

| what | path |
|---|---|
| weights (deep) | `nnUNetv2/nnUNet_results/Dataset{313_Seed1PancreasOrganMC,513_Seed1PancreasOrganST}/nnUNetTrainer_250epochs__nnUNetPlans__3d_fullres/fold_all/checkpoint_final.pth` |
| Merlin predictions of 313 (deep) | `nnUNetv2/merlin_predictions/pancreas/Dataset313_Seed1PancreasOrganMC__nnUNetTrainer_250epochs__seg/` |
| val and test predictions (deep) | `nnUNetv2/predictions/iid_train_val/seed1/`, `nnUNetv2/predictions/iid_test_fixed/seed1/` |
| scores (repo) | `outputs/iid_test_fixed_seed1/` |
| figures | `figures/test_{313,513}_detailed_results.png`, `figures/test_comparison_313_513.png` |
| logs | deep `nnUNetv2/logs/seed1/`; copies in `logs/deep/seed1/` |
