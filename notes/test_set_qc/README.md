# Test-set QC, pancreas supplement, label fixes and healthy set of 200 (Dec 20)

Until Dec 20, the AbdomenAtlas test set had only been through the voxel duplicate search. No mask QC had been run on it.
This folder holds the first mask QC of the existing pancreas test sets. It also covers the new pancreas supplement (`data/iid_test_pancreas_supplement.csv`) and a second check of every flag against TotalSegmentator 2.18.0 masks.
**Fixes applied (user's decision, Dec 20).** Stray pieces were erased and wrong-label scans dropped (§7). The healthy set was grown to 200 (§8). `review_list.csv` has a `status` column showing what happened to each flagged scan.

## 1. Supplement: what was added

- **Source list.** `data/iid_test_pancreas_supplement.csv` has 290 pancreas lesion rows, all from the official AbdomenAtlas `IID_train` split. None of them overlaps the seeds, val, reserve, the exclude lists or `iid_test.csv`.
- **Only 213 could be downloaded.** On 2026-12-10 the Hugging Face repo `AbdomenAtlas/AbdomenAtlas3.0Mini` was squashed to one commit (`c4f82141`).
  - The image tarballs now stop at `BDMAP_00005195`, and the old revision is gone.
  - The 77 rows above that ID are listed in `data/iid_test_pancreas_supplement_exclude.csv`.
  - Status for all 290 is in `data/iid_test_pancreas_supplement_status.csv`.
- **Leakage guard.** All 290 IDs were added to `data/iid_train_unlabeled_exclude.csv` (`applies_to=all`). `scripts/rebuild_train_seeds.py` now keeps them excluded.
- **Download and extraction.** Done on deep (`logs/deep/test_supplement/download_extract.{sh,log}`).
  - 46 tarballs passed checksum and gzip CRC.
  - 213/213 images and 213/213 masks were extracted.
  - The scans were copied to the PC and re-verified with sha256: 9,378 files, 0 mismatches (`scripts/sync_test_supplement.sh`).
- **Prepared set.** Built with `src/nnunet/prepare_test.py --csv data/iid_test_pancreas_supplement.csv --organ pancreas --label lesion --exclude data/iid_test_pancreas_supplement_exclude.csv --name pancreas_lesion_supp`, then `prepare_organ_labels.py`.
  - The steps are the same as for the original test set.
  - `BDMAP_00004076` (1,290 slices × 0.7 mm) was downsampled to 2.5 mm slices.
- **Duplicates.** A voxel duplicate search over all 1,736 PC CTs found 6 verified pairs. None involves the supplement (`duplicate_ct_pairs.csv`).

## 2. Checks run

| check | sets | output |
|---|---|---|
| AbdomenAtlas mask QC (`qc_train_masks.py` rules) | original lesion 110 + healthy 110; supplement 213 | `qc_original/`, `qc_supplement/` |
| TotalSeg 2.18.0 organs (`total`, organ ROI subset), GPUs 2 and 3 on deep | all three sets | deep: `nnUNetv2/organ_masks/totalseg_2.18.0_test/<set>/masks` |
| Flags re-checked against the TotalSeg pancreas (`scripts/qc_test_vs_totalseg.py`) | all three sets | `qc_ts_<set>.csv` |
| Location of each lesion piece relative to the TotalSeg pancreas (`scripts/locate_detached_lesions.py`) | flagged scans | `locate_detached_supplement.txt` (the original set's results are in §3) |
| AbdomenAtlas vs TotalSeg pancreas, with L/R, A/P and S/I flips | low-Dice and mirrored scans | §3 |

The TotalSeg rules are as in CONTEXT.md: organ classes only, used to judge **where** a lesion sits, never as a lesion label.

## 3. Results

**AbdomenAtlas mask QC**

- *Original sets.* 0 errors.
  - Lesion set: 13 LESION_DETACHED, 29 ORGAN_MASK_EXCLUDES_LESION and 1 MASK_AFFINE_MISMATCH (`BDMAP_00000118`).
  - Healthy set: 1 ORGAN_HU_IMPLAUSIBLE (`BDMAP_00005135`).
  - CSV_LABEL_VS_DIAMETER fires on every test row only because test labels are plain "lesion". It can be ignored.
- *Supplement.* 0 errors. 47 rows have at least one HIGH flag:
  - 22 detached lesions
  - 31 organ masks that exclude the lesion
  - 2 LR_MIRRORED (`00001969`, `00003272`)
  - 5 CSV diameter mismatches
  - 2 count mismatches
  - 8 IPL rows whose `slice thickness (mm)` value is wrong. The CSV was left unchanged; always recompute spacing from the affine.

**TotalSeg re-check**

| set | flagged | detached | organ excludes lesion | median AA–TS organ Dice | Dice < 0.5 |
|---|---|---|---|---|---|
| pancreas_lesion (110) | 46 | 12 (AA 13, 9 shared) | 40 | 0.87 | 3 |
| pancreas_lesion_supp (213) | 59 | 22 | 50 | 0.86 | 4 |
| pancreas_healthy110_s0 (110) | 1 (HU) | n/a | n/a | 0.87 | 5 |

- **"Organ excludes lesion" says little about the label.** TotalSeg also carves tumours out of the pancreas, and filling holes changes nothing. Treat that flag as a note on how the organ mask was drawn, not as a label error.
- **Far-off pieces are clear label errors.** Pieces hundreds of mm from the pancreas cannot be pancreatic lesions:
  - Original set: `00004219` (+458 mm), `00005856` (−463 mm), `00004493` (−193 mm).
  - Supplement: `00001411` (+477 mm), `00003370` (+431 mm), `00004076` (+445 mm), `00004380` (+433 mm), `00002421` (127 mm), `00000805` (~110 mm).
  - All of these pieces are small (0.5–2.7 cm³) and touch no organ.
  - Four of the supplement ones sit about 430–480 mm above the pancreas, which looks like a systematic annotation artefact.
- **Labels on the wrong organ:**
  - `00003128`: the main lesion (13.3 cm³) sits on the left kidney, and the CSV gives 2.0 cm vs 6.95 cm in the mask.
  - `00001537`: the main lesion (25.7 cm³) touches no organ.
  - `00005009`: 7 pieces, 5 of them detached.
- **Organ-mask problems:**
  - Healthy `00003864`: the AbdomenAtlas pancreas is 170 cm³, sits 248 mm above the TotalSeg pancreas and overlaps no organ.
  - Supplement `00002123`: the AbdomenAtlas pancreas overlaps no TotalSeg organ.
  - Healthy `00003757`, `00003142` and `00003374`: the AbdomenAtlas pancreas is only a partial mask (13–18 cm³ vs 47–96 cm³). This matters only for organ-restricted scoring.
- **Mirrored scans are not explained by a flip.**
  - `00001969`: TotalSeg fails too (pancreas 0.3 cm³, liver 153 cm³).
  - `00003272`: the TotalSeg pancreas is 7.9 cm³ vs 76.5 cm³ in AbdomenAtlas.
  - Both need a look at the CT.
- **Healthy `00005135`.** The low-HU flag is confirmed by TotalSeg (5.8% of voxels below −200 HU), and the Dice is 0.78. This is probably a fatty pancreas; keep it.

## 4. Review list

`review_list.csv` (set, BDMAP ID, recommendation, evidence):

| set | remove_or_clean | review |
|---|---|---|
| pancreas_lesion | 3 | 7 |
| pancreas_lesion_supp | 10 | 9 |
| pancreas_healthy110_s0 | 1 | 4 |

**What `remove_or_clean` means.** Either drop the scan, or erase the stray piece from the label and keep the scan. For the far-off pieces, erasing is safe: the main lesion is fine.

**Scores will change.** The original pancreas test set has already been scored for five models. Removing or cleaning any of its rows changes those numbers, so re-score all models together.

## 5. Not done

- No predictions or scoring on `pancreas_lesion_supp` or `pancreas_healthy200`. The test set never had nnU-Net preprocessing: `predict_compact.py` preprocesses on the fly, so running it plus `score_test.py` is all that's needed.
- The "review" rows were not looked at by eye and are all kept.
- No set has been predicted or scored since the fixes.

## 6. Reproduce

```bash
# deep, repo root
.venv_totalseg/bin/python -I scripts/qc_test_vs_totalseg.py --set_dir nnUNetv2/test_set/<set> \
    --ts_dir nnUNetv2/organ_masks/totalseg_2.18.0_test/<set>/masks --out <csv> --workers 2
.venv_totalseg/bin/python -I scripts/locate_detached_lesions.py <set> BDMAP_... [BDMAP_...]
```

TotalSeg runners: `nnUNetv2/organ_masks/totalseg_test.sh <gpu> <part>` (original sets) and `totalseg_supp.sh` (supplement).
Logs: `logs/pc/test_supplement/`, `logs/deep/test_supplement/`.

## 7. Fixes applied

The fix list is `data/test_label_fixes.csv`, applied in place on the PC by `scripts/apply_test_label_fixes.py` and then rsynced to deep. Listings on both machines were checked: identical.

**Erased a stray piece (8 scans).** In each scan, the one lesion component far from the pancreas was removed from `labels/` and from `organ_labels/`.

| set | scan | piece removed | distance from the rest |
|---|---|---|---|
| pancreas_lesion | 00005856 | 2.30 cm³ | 467 mm |
| pancreas_lesion | 00004493 | 0.95 cm³ | 214 mm |
| pancreas_lesion_supp | 00001411 | 2.65 cm³ | 466 mm |
| pancreas_lesion_supp | 00003370 | 2.43 cm³ | 415 mm |
| pancreas_lesion_supp | 00004076 | 2.27 cm³ | 430 mm |
| pancreas_lesion_supp | 00004380 | 0.48 cm³ | 421 mm |
| pancreas_lesion_supp | 00002421 | 0.70 cm³ | 129 mm |
| pancreas_lesion_supp | 00000805 | 0.79 cm³ | 126 mm |

- `test.csv` was updated for these scans: `num lesions` −1 and `total lesion volume` minus the piece.
- In `00004493` and `00004076` the erased piece was the largest component, so `largest diameter (cm)` was recomputed: 1.2 → 1.14 and 2.1 → 1.55. Scoring uses this column for size groups.
- Checks after the edit:
  - the new label is a subset of the old one;
  - exactly the same voxels left `organ_labels/`;
  - every remaining lesion voxel is still inside the organ label.

**Dropped (6 scans).**
- pancreas_lesion `00004219`: its only lesion is 458 mm from the pancreas, so the label is wrong. It was on the erase list, but erasing would have left an empty label.
- pancreas_lesion_supp `00003128`, `00001537`, `00005009`, `00002123`.
- pancreas_healthy110_s0 `00003864`.

Dropped files are in `<set>/_dropped/`. Files from before the edit (labels, organ labels, test.csv, manifest.csv, summary.csv) are in `<set>/_qc_backup/`. Each set's `qc_fixes_applied.csv` logs every change.

**Re-check.** After the fixes, TotalSeg QC on the lesion sets (`after_fixes/`) found no lesion piece more than 100 mm from the pancreas. The farthest is 77 mm (`00000467`, a review row). Detached flags: 9 of 109 and 12 of 209.

## 8. Healthy set of 200

- **Selection.** `scripts/build_healthy200.py` produced `data/iid_test_pancreas_healthy200.csv`:
  - It keeps the 109 scans left in `pancreas_healthy110_s0`.
  - It adds 91 more from the other 706 healthy pancreas rows of `iid_test.csv`, all already on disk.
  - Those come in the order of a fixed shuffle (seed 1). It skips IDs in `data/iid_test_pancreas_healthy_exclude.csv` and any scan whose voxel twin is already in a pancreas test set.
- **AbdomenAtlas mask QC on the 91 new scans** (`qc_healthy200_new/`). 0 errors.
  - `BDMAP_00006938` has an empty pancreas mask. It was excluded, and the next scan in the shuffle, `BDMAP_00007191`, replaced it (`qc_healthy200_replacement1/`, clean).
  - `BDMAP_00002636` is L/R mirrored. It was kept, as for earlier mirrored test scans.
  - `00000162` and `00000667` have voxel twins elsewhere in `iid_test.csv` (`00003645`, `00002675`). Neither twin is in any pancreas test set.
  - The remaining flags concern sub-segments or encoding and don't matter here.
- **Preparation.** Same steps as before (`prepare_test.py` + `prepare_organ_labels.py`), then assembled by `scripts/assemble_healthy200.py` into `test_set/pancreas_healthy200`. Files are hard-linked from `pancreas_healthy110_s0`, which stays as the old (superseded) set.
- **TotalSeg.** TotalSeg 2.18.0 ran on the 91 new scans (deep, GPUs 2 and 3, no failures). The 109 old masks are hard links. Output: `organ_masks/totalseg_2.18.0_test/pancreas_healthy200/masks` (200).
- **TotalSeg check** (`qc_ts_pancreas_healthy200.csv`). The only flag is the known `00005135` (fatty pancreas, kept). Median AbdomenAtlas–TotalSeg Dice is 0.88.
  - Five new scans have Dice below 0.5 or very little pancreas. In all five, the AbdomenAtlas pancreas lies inside the TotalSeg pancreas. Either the AbdomenAtlas mask is partial (`00001960`, `00004019`, `00002915`), or the scan shows little pancreas (`00002142`, `00003844`).
  - None is misplaced like `00003864`. All five were kept as review rows (`healthy200_lowdice_check.txt`, from `scripts/compare_organ_flips.py`).

## 9. Scoring on the fixed sets (Dec 22)

- `pancreas_lesion_all` (318) is a hard-linked pool of `pancreas_lesion` (109) and `pancreas_lesion_supp` (209), built with `scripts/assemble_healthy200.py --list/--name/--from`. Lesion scores are reported on it, and per set.
- 103, 303, 503, 603 and 703 were predicted and scored on all four sets (`src/nnunet/run_test_fixed_seed0.sh`). Results: the pancreas results table in `CONTEXT.md`; CSVs in `outputs/iid_test_fixed_seed0/`; logs in `logs/deep/test_fixed/`.
