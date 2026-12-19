# Validation set: `data/iid_train_val.csv`

60 scans (20 per organ), one fixed set shared by all three training seeds. Same columns as the seed CSVs.
Built by `scripts/make_val_set.py` from reserve scans that no training seed uses (deterministic, numpy seed 0).

## Mix (target = the seeds' label mix, cohorts scaled from the seeds)

| organ | healthy (1–5000 / 5001+) | lesion 1–2 cm | lesion 2–8 cm |
|---|---|---|---|
| kidney | 2 / 2 | 2 / 0 | 13 / 1 (as targeted) |
| liver | **0 / 4** (target 2 / 2) | 2 / 0 | **13 / 1** (target 12 / 2) |
| pancreas | 2 / 2 | 2 / 0 | **12 / 2** (target 10 / 4) |

Label counts are exact (4 / 2 / 14 per organ). The bold cells are cohort deviations: the reserve ran out.

## Overlap

No scan appears twice, in any training seed, in the IID test set, on the unlabeled exclude list, or in any
known duplicate pair (metadata-suspected or voxel-verified).

## QC (`qc/`)

Re-run on the 60 scans: no HIGH anomalies, all masks load, diameters and lesion counts agree with the CSV.
The metadata CSV is no longer on disk, so the spacing cross-check against it was skipped in this re-run
(it passed for these scans in the earlier reserve QC).

**Five scans are approved exceptions** (MEDIUM flags; organ and lesion masks passed every check):

| scan | organ | flag |
|---|---|---|
| BDMAP_00003604 | liver | sub-segments cover 95.0 % of the liver |
| BDMAP_00001759 | liver | sub-segments cover 94.4 % |
| BDMAP_00006779 | liver | sub-segments cover 85.0 % |
| BDMAP_00004829 | pancreas | liver/kidney/lung mask headers disagree with the CT affine |
| BDMAP_00005037 | pancreas | same |

Don't use these 3 liver scans' sub-segment masks, and always orient masks with the CT's affine.

The format issues in `CONTEXT.md` §1 (int8 −128/127 masks, IPL axes) apply here too.

## Keep in mind

- These 60 scans come from IID_train. **Exclude them from every unlabeled pool.** Since 2026-12-19 they are listed in
  `data/iid_train_unlabeled_exclude.csv`, and `rebuild_train_seeds.py` keeps them there.
- They are still listed in `data/iid_train_reserve.csv`. `rebuild_train_seeds.py` skips them as seed replacements.
