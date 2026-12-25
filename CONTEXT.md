# CONTEXT.md — Report-Guided Pancreatic Lesion Segmentation

Read this before writing any data-loading, training or evaluation code. Facts were checked against the repo and the `deep` server on 2026-12-19; the Merlin scan facts, the 303 add-on outputs and 603/703 on 2026-12-20 and 21; 803/903 on 2026-12-23; seed 1 (313, 513) on 2026-12-25.

- `[OPEN]` = a decision or task still to do. `[UNVERIFIED]` = not supported by anything in the repo or on deep.
- Task history: `notes/project_summary/tasks.csv`. Raw logs: `logs/README.md`. Training code: `src/README.md`.
- Older files cite this document as "§1" (format traps) and "§2" (leakage, reserve, diameter). Both are now under "Dataset, Splits & Key Risks".

---

## Project Goal & Modality Constraints

- **Objective:** Improve 3D CT tumor segmentation (primary: pancreas; secondary: liver, kidney) in the low-mask regime ($N \in \{10, 25, 50\}$ masks) by using real free-text radiology reports (Merlin) to filter/size pseudo-masks for an image-only 3D nnU-Net student.
- **Core claim to test:** Explicit, report-checked pseudo-labelling beats implicit report losses (R-Super) when masks are scarce.
- **No-report-at-test rule:** Every final model is evaluated **image-only** on AbdomenAtlas 3.0 Mini `IID_test` (926 scans). AbdomenAtlas reports are mask-derived (per RadGPT), so they are never used at test time and, if used in training, must have volume and HU stripped.
- **Organ representation:** Organs enter as an auxiliary training label (background, organ, lesion; Dataset `2xx`, `3xx`, `5xx`), not as an input channel. Any crop-based model must use TotalSegmentator masks at both train and test time (never GT organ masks at test) with a **2 cm dilation**.
- **No crop has been used so far.** Every trained model and every Merlin, val and test prediction runs on the full CT. The 2 cm rule applies only if a crop-based model is built.
- **TotalSegmentator use (decided Nov 30):**
  - Organ outputs only: `total` task, `--roi_subset liver pancreas kidney_left kidney_right`, `--robust_crop`, default resolution, usage stats off. Pinned to **2.18.0** in its own venv on deep (`.venv_totalseg`).
  - Never run or use lesion-producing tasks or classes (`liver_vessels`, `liver_lesions`, `kidney_cysts`, `lung_nodules`, `kidney_cyst_*` in `total`). They add outside tumor supervision (breaks the $N$ axis), are an outside-pretraining confound, and may have seen test tumors. `src/totalseg/run_totalseg.py` stops if an unexpected class appears.
  - Organ masks decide **where to look**, never **what is there**: no mask holes, shape or contour as candidate or selection features (TotalSeg carves tumors and cysts out of organs).
  - Training organ label = `fill_holes(TotalSeg organ) ∪ GT lesion`.
  - Same masks and version for every method and set. AbdomenAtlas organ masks are only a reference check.
  - `[OPEN]` Segmented so far: the 150 seed-0 CTs and all four pancreas test sets (`nnUNetv2/organ_masks/totalseg_2.18.0_test/<set>/masks`, Dec 20, used for QC only). Seeds 1 and 2, val, liver/kidney test and the full Merlin set are not.
- **Sub-segments:** TotalSeg gives whole pancreas only. Head/body/tail for report matching come from one geometric rule applied to the TotalSeg pancreas on every set, validated against AbdomenAtlas head/body/tail masks. `[OPEN: rule not defined]`

### Compute

| machine | hardware | use |
|---|---|---|
| Home PC (WSL) | RTX 5070 12 GB, Ryzen 7 9700X, 32 GB RAM, of which WSL gets 20 GB + 8 GB swap | prototyping, data prep |
| `deep` (Prof. Tian's server) | 2× RTX 2080 Ti (GPU 0, 1), 2× GTX 1080 Ti (GPU 2, 3), 12 threads, 31 GB RAM | training |

- Use the 1080 Tis only for unpaired work (TotalSeg, Merlin inference, VoxTell zero-shot, full-data ceiling). They were about 3× slower per Merlin scan (about 200 s vs 70 s).
- **PC out-of-memory kills the whole VM.** Use 1 worker for nnU-Net preprocessing and prediction. `qc_train_masks.py` peaks at about 11 GB with 4 workers.
- deep root: `/home/admin/ssd/Cancer-Detection-v2/`. PC models: `/home/rahuldeb5/models/Cancer-Detection-v2/nnUNetv2/`.

---

## Current State (Dec 25, 2026)

> **Active pancreas model: `503`** (decided Dec 22). Continue with `Dataset503_Seed0PancreasOrganST`. **Ignore 603 and 703**: don't build on them, compare against them or include them in new runs. Their files are kept.
>
> **Test set to use (decided Dec 22):** `pancreas_lesion_all` (318 lesion scans) + `pancreas_healthy200` (200 healthy).

**Where 503 is** (deep, under `/home/admin/ssd/Cancer-Detection-v2/nnUNetv2/`):

| what | path |
|---|---|
| weights | `nnUNet_results/Dataset503_Seed0PancreasOrganST/nnUNetTrainer_250epochs__nnUNetPlans__3d_fullres/fold_all/checkpoint_final.pth` (**only on deep**, no copy on the PC) |
| export zip | `exports/Dataset503_Seed0PancreasOrganST.zip` (232 MB; final weights + plans) |
| test predictions | `predictions/iid_test_fixed/seed0/{pancreas_lesion_all,pancreas_healthy200}/Dataset503_Seed0PancreasOrganST__nnUNetTrainer_250epochs/` |
| test scores | `predictions/iid_test_fixed/seed0/<set>/{results.csv,results_vs503.csv,per_case__Dataset503_*.csv}`, organ Dice in `organ_dice/<set>/`; all CSVs also in the repo, `outputs/iid_test_fixed_seed0/` |
| val predictions and scores | `predictions/iid_train_val/seed0/pancreas/` |
| result tables (PC repo) | `figures/test_503_detailed_results.png`, `figures/test_comparison_103_303_503_603_703.png` (made by `scripts/make_test_tables.py`) |

**Rebuilding 303 → 503 → 803/903 from scratch** (order, scripts, times, hard-coded values, traps): `docs/handoff_log.md`, Task 2, "How to rebuild the whole chain".

803 and 903 sit in the same folders under `Dataset803_Seed0PancreasOrganSTNeg` and `Dataset903_Seed0PancreasOrganSTNegPos` (weights only on deep; scores in `outputs/exp503_report_filtered/`). 603 and 703 sit there too, under `Dataset603_Seed0PancreasOrganSTAll` and `Dataset703_Seed0PancreasOrganSTSolid`.

**Seed 1 rerun (started Dec 23; 313 and 513 done, 813 and 913 in progress):** the same chain on the seed 1 draw (50 other scans), as 313, 513, 813 and 913. Results: "Pancreas test results, seed 1" below. Method, files and open points: `docs/handoff_log.md`, Task 3.

**Dataset IDs:** `Dataset{type}{seed}{organ}`, with organ 1 = kidney, 2 = liver, 3 = pancreas. Everything so far is $N$ = 50 per organ.

| type | model | trained |
|---|---|---|
| 1xx | lesion only, 2-class softmax | 101, 102, 103, 111. 112 and 113 stopped near epoch 40 |
| 2xx | organ + lesion, **region-based** (nested) | 201, 202, 203 |
| 3xx | organ + lesion, **flat 3-class softmax** | 303, 313 |
| 4xx | student of 1xx | 403 (teacher 103) |
| 5xx | student of 3xx | **503** (teacher 303), **the active model**; 513 (teacher 313) |
| 6xx | student of 3xx on `pancreas_all/` (1,146 Merlin) | 603 (teacher 303), Dec 21. **Not used further** |
| 7xx | as 6xx, solid-lesion scans repeated (report-chosen) | 703 (teacher 303), Dec 21. **Not used further** |
| 8xx | as 5xx, lesions wiped on Merlin C/D scans ("503-neg-only") | 803 (teacher 303), Dec 23. Fails the task 2 gate |
| 9xx | as 8xx, and A/B lesions filtered by report location + size ("503-neg+pos") | 903 (teacher 303), Dec 23. Passes the task 2 gate, narrowly |

**Keep dataset IDs at three digits.** nnU-Net finds datasets by folder prefix (ID 111 would also match `Dataset1113_…`), and its name-to-ID function reads only three digits. Free: last digits 4–9 of every type.

**Pancreas test results, seed 0, fixed test sets (Dec 21–22)** (lesion = `pancreas_lesion_all`, 318 = 109 original + 209 supplement; healthy = `pancreas_healthy200`). Same scorers as before (`score_test.py`, `score_organ.py`); TTA on, `checkpoint_final.pth`.

| model | val Dice | test Dice (318) | Dice 109 / 209 | lesion scans detected | FP lesions per lesion scan | healthy scans with no false alarm (200) | FP lesions per healthy scan | organ Dice lesion / healthy |
|---|---|---|---|---|---|---|---|---|
| 103 | 0.258 | 0.184 | 0.158 / 0.198 | 146/318 (46%) | 0.64 | 44.0% | 0.99 | n/a (no organ class) |
| 303 | 0.156 | 0.196 | 0.212 / 0.187 | 160/318 (50%) | 0.28 | **84.5%** | **0.16** | 0.770 / 0.804 |
| 503 | 0.241 | **0.234** | 0.236 / 0.233 | **199/318 (63%)** | 0.51 | 61.5% | 0.47 | 0.768 / 0.810 |
| 603 | 0.228 | 0.223 | 0.220 / 0.225 | 192/318 (60%) | 0.42 | 67.5% | 0.35 | 0.771 / 0.810 |
| 703 | 0.200 | 0.233 | 0.232 / 0.234 | 185/318 (58%) | 0.44 | 68.5% | 0.39 | 0.771 / 0.811 |
| 803 (Dec 23) | 0.216 | 0.230 | — | 197/318 (62%) | 0.41 | 70.5% | 0.39 | 0.766 / 0.810 |
| 903 (Dec 23) | 0.185 | 0.215 | — | 181/318 (57%) | 0.29 | 82.0% | 0.20 | 0.772 / 0.811 |

- **Paired vs 503 (bootstrap, fixed sets):** 603 Dice −0.011 [−0.020, −0.002] p = 0.02; 703 Dice −0.001 [−0.011, +0.009] p = 0.85. Healthy no-false-alarm rate: 603 +6.0 points (p = 0.07), 703 +7.0 points [+1.0, +13.0] (p = 0.03). FP per healthy scan: 603 −0.11 (p = 0.007), 703 −0.08 (p = 0.05). 303 vs 503: Dice −0.039 (p < 0.001), healthy +23 points (p < 0.001).
- **Reading:** 703 ties 503 on Dice and trades about 14 fewer detected lesion scans for about 14 more clean healthy scans; 603 is slightly worse than 503 on Dice. Organ Dice is the same for 303/503/603/703. On the 209 supplement, 103 beats 303 on Dice (0.198 vs 0.187, n.s.), unlike on the original 109.
- Where: deep `nnUNetv2/predictions/iid_test_fixed/seed0/<set>/{results.csv (vs 103), results_vs503.csv, per_case__*.csv}` and `organ_dice/<set>/`; repo copies in `outputs/iid_test_fixed_seed0/`; logs in `logs/deep/test_fixed/` (driver `src/nnunet/run_test_fixed_seed0.sh`). 103/303/503 predictions on the 109 old lesion and 109 old healthy scans were reused by hard link (unchanged scans); everything else was predicted fresh on deep GPUs 0+1.
- 203 and 403 were not re-run; their test numbers below are on the old sets only. The `input` column of `results.csv` shows "?" for 603/703 (no description in `score_test.py`), cosmetic.

- **803 and 903 organ Dice (scored Dec 23):** in `outputs/iid_test_fixed_seed0/organ_dice_803_903/`. Against 303, only 903 on healthy scans differs (+0.008, p = 0.005).

**Pancreas test results, seed 1** (same test sets and scorers; 313 and 513 scored Dec 24 and 25):

| model | val Dice | test Dice (318) | Dice 109 / 209 | lesion scans detected | FP lesions per lesion scan | healthy scans with no false alarm (200) | FP lesions per healthy scan | organ Dice lesion / healthy |
|---|---|---|---|---|---|---|---|---|
| 313 | 0.239 | 0.161 | 0.133 / 0.175 | 170/318 (53%) | 0.28 | 83.5% | 0.20 | 0.775 / 0.802 |
| 513 | 0.237 | 0.195 | 0.171 / 0.208 | 198/318 (62%) | 0.39 | 61.5% | 0.49 | 0.774 / 0.812 |

- **The self-training effect repeats.** 513 vs 313: Dice +0.035 [+0.021, +0.048], detection +28 scans (p < 0.001), healthy no-false-alarm −22 points (p < 0.001). Seed 0 (503 vs 303): +0.039, +39 scans, −23 points.
- **Seed 1 outlines lesions less well.** 513 vs 503: Dice −0.039 [−0.064, −0.014]; detection (198 vs 199) and clean healthy scans (123 vs 123) are the same. 313 vs 303: Dice −0.035 [−0.062, −0.008], but rank test p = 0.07.
- Where: `outputs/iid_test_fixed_seed1/`, `figures/test_{313,513}_detailed_results.png`, `figures/test_comparison_313_513.png`; deep `predictions/iid_test_fixed/seed1/`.

**Earlier results on the pre-fix sets** (val = 16 lesion + 4 healthy; test = 110 lesion + 110 healthy, before the Dec 20 fixes; superseded by the table above):

| model | val Dice | test Dice | test lesion scans detected | test healthy scans with no false alarm |
|---|---|---|---|---|
| 103 | 0.258 | 0.156 | 46/110 | 42.7% |
| 203 | 0.170 | 0.201 | 57/110 | 83.6% |
| 303 | 0.156 | 0.210 | 55/110 | 83.6% |
| 403 | 0.080 | 0.058 | 30/110 | 0.9% |
| 503 | 0.241 | **0.234** | **73/110** | 61.8% |
| 603 | 0.228 | — | — | — |
| 703 | 0.200 | — | — | — |

- **503 vs its teacher 303 (paired, old test sets):** detection +16 points (p < 0.001), but healthy scans with no false alarm −22 points (p < 0.001). The Dice gain is not significant (+0.023, 95% CI −0.001 to +0.049).
- **603 and 703 on val (Dec 21):** val lesion scans detected 503 9/16, 603 8/16, 703 8/16; healthy val scans with no false alarm 4/4, 2/4, 3/4. Per-scan Dice differences are not significant (paired Wilcoxon on the 16: 503 vs 603 p = 0.59, 503 vs 703 p = 0.26, 603 vs 703 p = 0.16). Val cannot tell them apart.
- **Val and test rank the models differently.** With 16 lesion scans, val is too small to choose between models.
- **Test has now been scored three times** (pre-fix sets, the fixed sets on Dec 22, then 803/903 on Dec 23), and 503 was kept over 603/703 after seeing those scores. Don't tune on it. Fix choices on val or a new held-out set first.
- **Kidney and liver (val only, n = 16 lesion scans each):** Dice 101 = 0.453, 201 = 0.614; 102 = 0.531, 202 = 0.519.
- **Organ Dice:** 303, 503, 603 and 703 are the same (about 0.77 on lesion scans, 0.80–0.81 on healthy scans).

**Not done:**
- our report-guided method, the R-Super baseline, and $N$ = 10 and 25
- seed 1 813 and 913 (in progress), seed 1 liver, and all of seed 2
- kidney and liver test evaluation and self-training

---

## Dataset, Splits & Key Risks

### AbdomenAtlas 3.0 Mini (Labelled Masks & Test Set)

- **Paths:** `/home/rahuldeb5/datasets/AbdomenAtlasFiltered/{image_only,mask_only}/<BDMAP_ID>/` (1,736 scans = seeds ∪ test ∪ reserve ∪ val ∪ pancreas test supplement).
- **Tarballs:** not on the PC (only `AbdomenAtlas3.0Mini/AbdomenAtlas3.0MiniWithMeta.csv` was restored, Dec 20). The 46 supplement tarballs are kept on deep in `/home/admin/ssd/datasets/AbdomenAtlas3.0Mini` (297 GB). Download new scans on deep, then extract with `scripts/filter_abdomenatlas.py --keep-tarballs`.
- **Hugging Face repo truncated (2026-12-10):** squashed to one commit (`c4f82141`). The old revision is gone, and image tarballs now stop at `BDMAP_00005195` (masks still go to 09262). Scans with higher IDs that are not already on disk can no longer be downloaded.
- **Seeds:** `data/iid_train_labeled_seed{0,1,2}.csv`, QC-clean. Each has 50 rows per organ: 10 healthy, 5 lesions of 1–2 cm, 35 of 2–8 cm. QC docs: `notes/train_mask_qc/README.md`, `notes/train_set_rebuild/README.md`.
- **Validation:** `data/iid_train_val.csv`, 60 scans = 20 per organ (16 lesion, 4 healthy), shared by all seeds. See `notes/val_set/README.md`.
- **Test:** `data/iid_test.csv`, 926 scans with one row per organ. Pancreas: 110 lesion, 816 healthy. Liver: 131 lesion. Kidney: 218 lesion.
- **Pancreas test sets (prepared, under `nnUNetv2/test_set/`, identical on PC and deep; current as of Dec 22; **use `pancreas_lesion_all` + `pancreas_healthy200`**):**

  | set | scans | what |
  |---|---|---|
  | `pancreas_lesion` | 109 | all `iid_test.csv` pancreas lesion rows minus 1 dropped |
  | `pancreas_lesion_supp` | 209 | supplement (below) minus 4 dropped |
  | `pancreas_healthy200` | 200 | **the healthy set to use from now on**: 109 kept from `pancreas_healthy110_s0` + 91 new (`data/iid_test_pancreas_healthy200.csv`, built by `scripts/build_healthy200.py`) |
  | `pancreas_lesion_all` | 318 | hard-linked pool of `pancreas_lesion` + `pancreas_lesion_supp`; the lesion set scores are reported on |
  | `pancreas_healthy110_s0` | 109 | the old healthy set (seed-0 sample) minus 1 dropped; superseded, kept because past scores used it |

- **Pancreas test supplement (Dec 20):** `data/iid_test_pancreas_supplement.csv`, 290 extra pancreas lesion rows taken from `IID_train` (so they are also in the unlabeled exclude list). 213 were downloaded; the 77 no longer on Hugging Face are in `data/iid_test_pancreas_supplement_exclude.csv`.
- **Test-set label fixes (Dec 20), listed in `data/test_label_fixes.csv` and applied in place by `scripts/apply_test_label_fixes.py`:**
  - Erased a far-off stray lesion piece (126–467 mm from the rest, touching no organ) in 8 scans. `test.csv` lesion count, volume and diameter were updated where needed.
  - Dropped 6 scans with wrong labels: 1 lesion, 4 supplement, 1 healthy.
  - Originals are in `<set>/_qc_backup/` and `<set>/_dropped/`; each set's `qc_fixes_applied.csv` logs what changed.
  - Healthy `BDMAP_00006938` (empty pancreas mask) was never drawn into the 200; `data/iid_test_pancreas_healthy_exclude.csv`.
  - Details and the remaining review-only flags: `notes/test_set_qc/README.md`, `review_list.csv`.
- **Scored (Dec 22):** 103, 303, 503, 603 and 703 on all four current sets; results in the pancreas results table above.
- **Test preparation:** `src/nnunet/prepare_test.py` + `prepare_organ_labels.py`, then `predict_compact.py` + `score_test.py`. No nnU-Net preprocessing step exists for the test set.
- **Leakage check (Dec 19):** seeds, val and test share no scan, and no known duplicate pair crosses them.
- **AbdomenAtlas unlabeled pool (not planned; rules if ever needed):** `IID_train` minus `data/iid_train_unlabeled_exclude.csv` (530 scans, including the 290 test-supplement IDs; `applies_to = all` + current seed), minus `iid_train_val.csv`, minus that seed's labeled scans. The full IID_train list is not in the repo, and most of its scans are not on disk.
- **Duplicates:** metadata checks miss twins (e.g. `BDMAP_00002501 ↔ test BDMAP_00003580`). Run `scripts/qc_find_duplicate_cts.py` on any new scans; copies can be flipped, permuted or L/R mirrored. `IID_test` has 4 internal duplicate pairs and at least one L/R mirror (`BDMAP_00002117`), left as is.
- **Reserve is nearly used up.** After the seeds and val, no clean row is left for liver 2–8 cm, liver healthy or pancreas 2–8 cm. Clean 1–2 cm rows left: pancreas 5, liver 2, kidney 7. Kidney 2–8 cm has 16.
- **Changing a seed:** use `scripts/rebuild_train_seeds.py`, then re-run the final QC (`notes/train_set_rebuild/README.md` §8). It skips the 60 val scans and adds them to the unlabeled exclude list.

**Mask & CT format traps** (in the seeds AND `IID_test`; NOT fixed on disk):

1. **Scaled `int8` masks (172 of 450 seed rows):** Stored as `{-128, 127}` with `scl_slope = 1/255`, `scl_inter = 0.502` (127 scales to `1.00000006`; nibabel hides this from `header['scl_slope']`). Raw `!= 0` gives all foreground; `get_fdata() == 1` gives empty. Always use `np.asanyarray(img.dataobj) > 0.5`, and assert that lesion masks are non-empty and `<30%` of the volume. Avoid `get_fdata()` (float64, several GB on ~600 M-voxel scans).
2. **Mixed orientations (`RAS, LPS, LAS, IPL, LAI`; 34 IPL seed rows):** In IPL scans axis 0 is S/I, so `ct[:, :, k]` is sagittal. Reorient the CT to canonical RAS first and apply the **CT's** transform to the masks (the CT affine is authoritative; some mask headers disagree).
3. **`slice thickness (mm)` column:** `iid_test.csv` and `iid_train_reserve.csv` still use `spacing[2]` (wrong for IPL). It is correct in the seeds and val. Always recompute spacing from the CT affine.
4. **Intensities & shapes:** CTs are `int16`, pre-clipped to `[-1000, 1000]` HU, no scaling. Cropped in-plane and sometimes in z (don't assume `512×512`). Spacing 0.48–7.5 mm, up to ~2,600 slices. `BDMAP_00000281` (583 M voxels) is downsampled to 2.5 mm slices during preparation.
5. **Organ masks:** Lung masks are unreliable (they label bowel or stomach gas). Unchecked organ masks are often carved out around tumors, so use `organ ∪ lesion` when cropping labeled scans.
6. **Diameter definition:** CSV "largest diameter" = largest axial diameter (mm via affine) of the largest 26-connected component. Counts ignore specks `≤0.05–0.1 cm³`.

```python
# Minimal safe loader
import nibabel as nib, numpy as np

def load_case(ct_path, mask_paths):
    ct_img = nib.load(ct_path)
    ornt = nib.orientations.io_orientation(ct_img.affine)        # CT affine is authoritative
    ct = nib.orientations.apply_orientation(
        np.asanyarray(ct_img.dataobj.get_unscaled()), ornt)      # int16, HU clipped [-1000, 1000]
    masks = {}
    for name, p in mask_paths.items():
        m = np.asanyarray(nib.load(p).dataobj) > 0.5              # handles int8 -128/127 scaling
        masks[name] = nib.orientations.apply_orientation(m, ornt) # same voxel grid as CT
    canon_aff = ct_img.affine @ nib.orientations.inv_ornt_aff(ornt, ct_img.shape)
    spacing = np.linalg.norm(canon_aff[:3, :3], axis=0)           # (x, y, z) mm in canonical order
    return ct, masks, spacing                                     # axis 2 is now S/I
```

### Merlin (Unlabeled CTs + Real Reports)

- **Scans:** 3,030 downloaded, 15 dropped (`data/merlin_exclude.csv`: 8 spine reconstructions, 6 with short z coverage, 1 very noisy), **3,015 used**. QC: `notes/merlin_qc/README.md`.
  - First download (Nov 30): 2,874 scans, 2,859 used: kidney 993, liver 994, pancreas 997.
  - **Solid-lesion add-on (Dec 20):** 182 more pancreas scans (174 solid, 8 mixed). 156 were new downloads; 26 were already in the kidney or liver lists. None was dropped in QC (`notes/merlin_qc/solid_addon/README.md`).
- **All Merlin scans are training data.** The `split` column is Merlin's own and is not used.
- **Report data:** `data/merlin_{kidneys,liver,pancreas}_1000.csv` hold the report sentences plus extracted size, location, certainty and condition. No masks. No patient ID, so one patient may appear more than once.
- **Use the converted copies:** `merlin_canonical/<study_id>_0000.nii.gz`, with per-organ links in `merlin_pool/`, on both machines. They match the training format (RAS, `int16`, clipped to `[-1000, 1000]`), and predictions come out on the same grid.
- **Never feed the raw downloads to nnU-Net** (`/home/rahuldeb5/datasets/MerlinFiltered/`). They are LAS and unclipped (padding −3024), and nnU-Net doesn't reorient, so they would be left–right mirrored.

**Two pancreas pools:**

| folder in `merlin_pool/` | scans | use |
|---|---|---|
| `pancreas/` | 997 | what 403, 503 and the 303 audit used. Keep it unchanged |
| `pancreas_all/` | 1,146 | the 997 + 149 add-on scans, for the next student |

- **`data/merlin_pancreas_all.csv`** lists all 1,182 pancreas scans in the format of `merlin_pancreas_scan_fields.csv`, plus `source`, `excluded` and the review columns. The add-on alone: `data/merlin_pancreas_solid_addon_fields.csv`. Use the 1,146 rows with `excluded` empty.
- **33 doubtful add-on scans were dropped** (decided Dec 20) from `pancreas_all/` only: 12 `likely_no_solid_lesion` and 21 `outside_pancreas`, listed in `data/merlin_pancreas_exclude.csv`. Judged from the report sentences, not the CTs. Their converted CTs are still in `merlin_canonical/`. They are not in `merlin_exclude.csv`, because that file applies to every organ and some are also kidney or liver scans.
- **Groups of the 149 kept:** A 71, B 64, and a new group `E_no_size_or_location` 14. The add-on's A needs a size and a location anywhere in the report, not in the same sentence as in the first 1,000.
- **The add-on has only lesion scans.** Solid scans in the pool go from 159 to 301; the 398 C and D scans don't change.
- Five add-on scans have a wrong or missing size (`check_size` in `review_flag`); the stored values were not changed.

**The pancreas pool is mixed, not all report-positive.** Scans where each teacher predicted a lesion (first 997 only):

| report group | scans | `103` | `303` |
|---|---|---|---|
| A: localized lesion | 499 | 391 (78%) | 265 (53%) |
| B: partial lesion information | 100 | 85 (85%) | 49 (49%) |
| C: clean normal | 299 | 223 (75%) | 69 (23%) |
| D: hard negative (abnormal, no lesion) | 99 | 70 (71%) | 44 (44%) |

(`303` counts lesions of at least about 0.005 cm³. With no minimum it has 435 in total instead of 427.)

- **`103` barely separates report-positive from report-normal scans** (79% vs 75%), so most of its pseudo-labels on normal scans are false. This is the likely reason 403 failed, and direct motivation for report checking.

---

## Training Protocol (decided Nov 28 to Dec 1)

- **Run grid:** "Seeds" = the 3 seeded subset draws per $N$; no extra training seeds on top. Pancreas first: 3 $N$ × 3 draws = 9 weak models. Kidney and liver later. `[OPEN: the N = 10 and N = 25 subsets don't exist yet]`
- **Schedule:** nnU-Net cost is fixed by iterations (epochs × 250 batches), not dataset size. One schedule for every $N$ and every student: **`nnUNetTrainer_250epochs`**. Varying epochs with $N$ would add a second variable to the main masks-vs-performance curve.
- **100 vs 250 epochs:** run once on `103` (Nov 28–29, both on the PC). Val Dice 0.163 vs 0.258, lesion scans detected 8/16 vs 9/16, false positives per scan 3.20 vs 0.50. 250 was kept. `[OPEN: the planned criteria, candidate recall and sensitivity by size bin, were not computed]` `[UNVERIFIED: the ~0.017 retrain-noise figure]`
- **Splits:** One preprocessing/plan shared by all subsets of an organ (per-subset planning makes patch size and spacing a hidden variable). **Not what was done so far:** each 1xx/3xx model was planned on its own 50 scans, and the plans differ between draws (seed 0 pancreas: patch 64×160×192 at 0.798 mm; Dataset113: 80×128×192 at 0.817 mm). Students always use their teacher's plans. `[OPEN: share seed 0's plans across draws, or plan each draw itself and report it]` Train on all $N$ cases (`fold_all`, or a custom `splits_final.json` with one entry per (N, draw)); never 5-fold or fold 0 (at $N$ = 10 that drops 2 of 10 masks). Always use `checkpoint_final`.
- **`fold_all` pseudo-Dice is measured on training cases.** Never report it.
- **Hardware pairing:** Every method compared on a given draw (weak model, every student, R-Super fine-tune) must run on the same GPU type.
- **The rule is currently broken for 103.** 101, 102 and 103 were trained on the PC's RTX 5070; 201–203, 303, 403, 503, 803 and 903 on the 2080 Tis. So 503 vs 303 is paired, but nothing vs 103 is. `[OPEN: retrain 103 on a 2080 Ti before any paper comparison]`
- **Intensity normalisation differs too.** nnU-Net takes its statistics from labelled voxels, so 1xx/4xx (lesion only: mean 56.6, std 42.7) and 2xx/3xx/5xx (organ + lesion: mean 66.6, std 50.0) scale the CT differently. The rest of the 3d_fullres plan is identical (103 vs 303). `[OPEN: share one set of statistics, or report it]`
- **Organ label setup:** `203` is region-based, `303` is a flat 3-label map. They score about the same on test (Dice 0.201 vs 0.210, same false-alarm rate). `[OPEN: region-based was the recommendation, but the only organ-aware student (503) uses the flat version, and build_st_dataset.py rejects region-based teachers]` Organ as input channel vs as label is the later GLeVE control, not a seed-0 experiment.
- **Multi-class (liver + kidney + pancreas in one model):** Not adopted. Test: one multi-class model on the same draw/card/schedule as the pancreas-only $N$ = 50 model; switch only if pancreas candidate recall and sensitivity by size bin stay within retrain noise. If adopted: $N$ is per organ (drawn per organ); every scan annotated for all three tumor types, or ignore label used; ignore label for organs a Merlin report doesn't mention. `[OPEN]`

---

## Self-Training & Pseudo-Labelling Protocol

- **Offline, in rounds (teacher → student), not online.** The teacher runs once over the whole pool; outputs are saved; each method turns the same saved outputs into pseudo-masks; a student is trained. Round 2 (student becomes teacher) is an optional ablation. Reasons: report checking needs saved candidates, pseudo-mask quality must be measurable, and baselines must share one teacher output.
- **Merlin inference:** `src/nnunet/predict_compact.py` on `merlin_pool/<organ>/` (nnU-Net naming, full CT, no manual resampling). Its masks match `nnUNetv2_predict` except for a few borderline voxels.
- **Saved teacher outputs** (pancreas, 997 scans each unless noted, on deep under `nnUNetv2/merlin_predictions/pancreas/`):

  | folder | contents |
  |---|---|
  | `Dataset103_…__nnUNetTrainer_250epochs/` | mask, uint8 probability |
  | `Dataset103_…__nnUNetTrainer_250epochs__logit/` | the same, plus lesion logit |
  | `Dataset303_…__nnUNetTrainer_250epochs__seg/` | mask, full 0/1/2 map, uint8 lesion and pancreas probabilities, lesion margin |
| `Dataset303_…__nnUNetTrainer_250epochs__seg_addon/` | the same 5 outputs for the 149 add-on scans (Dec 20, GPU 1, same settings) |
| `Dataset303_…__nnUNetTrainer_250epochs__seg_all/` | relative links to all 1,146 `pancreas_all/` scans (997 from `__seg/`, 149 from `__seg_addon/`); point the next student here |

- **Low-threshold candidates: use the logit files.** The uint8 probabilities lose everything below about 0.002, and our candidate threshold is 0.001.
  - `103`: fixed on Dec 2. `_logit.nii.gz` is `int16` × 0.001, floored at −15 (P ≈ 3e-7), so P = sigmoid(logit). P > 0.001 means logit > −6.907.
  - `303`: the file holds the margin min(lesion − background, lesion − pancreas), **not** a log-odds. P(lesion) is at most sigmoid(margin) and at least about half of it. **Candidate rule (decided Dec 19): margin > −6.907**, read from `_logit.nii.gz`. It keeps every voxel with P > 0.001, plus some between 0.0005 and 0.001. Don't re-run 303 for this.
- **Pseudo-mask rules per method:** Self-training = the teacher's own argmax mask (0.5 for 2-class), unfiltered, no report use (not even to drop scans). Ours = low-threshold candidates (303 margin > −6.907); the report selects, sizes, or abstains; normal-pancreas reports give all-background negatives; ignore label for organs the report does not address.
- **Student recipe (identical for every pseudo-mask method):** Trained **from scratch** (random init), stock `nnUNetTrainer_250epochs`, default lr 1e-2, on the $N$ real masks plus pseudo-masks, using the teacher's plans (moved with `nnUNetv2_move_plans_between_datasets`, never re-fingerprinted on Merlin). Not a fine-tune of the weak model: fine-tuning on its own labels starts near zero loss and reinforces its errors, and makes the comparison with the weak model muddy.
- **Real-mask weighting:** Each real case repeated 5× as extra case IDs (symlinks), so real cases are ~20% of samples (250 of 1,247 for seed-0 pancreas). Fixed before results, same ratio for every student, reported in the paper. At $N$ = 10 or 25 the repeat count must rise to keep 20% (about 25× and 10× with the 997-scan pool). Optional ablation: ratio 1 vs 5.
- **Completed students:** `Dataset403_Seed0PancreasST` (teacher 103) and `Dataset503_Seed0PancreasOrganST` (teacher 303), both 50 real × 5 + 997 pseudo on the identical pool. Real-case repeats are set per student to keep about 20% (6× for 603, 7× for 703, 5× for 803, 3× for 903).
- **[Not used further since Dec 22; kept for reference] Redoing 503 with `pancreas_all/` (done Dec 21 as 603 and 703, `src/nnunet/run_603_703_seed0.sh`; trained Dec 20 20:35 to Dec 21 06:24, about 120 s per epoch with both running, CPU-bound):**
  - ~~303 must first predict the 149 new scans~~ Done Dec 20 (`__seg_addon/`, linked with the 997 in `__seg_all/`). Re-predicting 4 old scans (2 with lesions) on the same GPU gave identical lesion masks; margins differ by at most 0.64, and only far below the candidate threshold. `__seg/` was left untouched (file-listing md5 checked before and after).
  - 303 finds a lesion in 130 of the 149 (87%): A 59/71, B 57/64, E 14/14. Median lesion 5.9 cm³. Empty pancreas in 1 (AC4243402). The 19 with no lesion are listed in `logs/deep/pipeline/merlin_303_addon_pseudo_stats.csv` (lesion_cm3 = 0); keep them in self-training like the other misses.
  - **`Dataset603_Seed0PancreasOrganSTAll`** = 503's recipe on the bigger pool: 50 real × **6** + 1,146 pseudo = 1,446 case IDs (20.7% real; 5× would give 17.9%). No report use. GPU 0.
  - **`Dataset703_Seed0PancreasOrganSTSolid`** = 603 plus the 239 solid scans repeated once more (2× each): 50 real × **7** + 1,146 + 239 = 1,735 case IDs (20.2% real). Solid scans with a 303 lesion go from 16.5% of samples to 27.6%. GPU 1.
    - The 239 = report `lesion_type_overall == solid` (301 in the pool) **and** 303 predicted a lesion. The 62 solid scans where 303 found nothing are not repeated, since repeating them would double "no lesion" labels on lesion scans. Lists: `data/merlin_pancreas_solid_oversample_ids.txt` and `…_oversample.csv` (`scripts/build_solid_oversample_list.py`).
    - **703 uses reports** (to choose what to repeat), so it is not a report-free self-training baseline. Treat it as a simple report-guided variant. 303 finds a lesion in 239/301 solid scans but only 126/311 cystic ones.
  - Same teacher outputs (`__seg_all/`), plans moved from 303, stock `nnUNetTrainer_250epochs`, fold all, random init, both on 2080 Tis (paired with 303 and 503).
  - **Preprocessed files are mostly links:** 603 links the real cases to 303's files and the 997 old Merlin scans to **503's preprocessed folder (do not delete it)**, and preprocessed only the 149 new scans. 703 links everything to 603's folder.
  - Evaluation: val (20 scans), then the fixed AbdomenAtlas test sets (Dec 22).
  - Where things are (deep, `nnUNetv2/`): `nnUNet_raw/Dataset{603,703}_…/` (with `real_ids.txt`, `pseudo_ids.txt`, 603's `old_ids.txt`/`new_ids.txt`, 703's `oversample_ids.txt`), `nnUNet_preprocessed/…`, `nnUNet_results/…/nnUNetTrainer_250epochs__nnUNetPlans__3d_fullres/fold_all/`, `exports/`, val predictions in `predictions/iid_train_val/seed0/pancreas/Dataset{603,703}_…__nnUNetTrainer_250epochs/`. Log: `logs/run_603_703.log`. Repo copies: `logs/deep/pipeline/` (run, val and dataset READMEs) and `logs/deep/nnunet_training/Dataset{603,703}_…/`.
  - Test (Dec 22, fixed sets): Dice 0.223 (603) and 0.233 (703) vs 0.234 for 503; see the pancreas results table.
  - The add-on changes the mix of scans (lesion scans only, mostly solid), so compare every method on the same pool. A new student on `pancreas_all/` is not directly comparable with 503.
- **Report-filtered students 803 and 903 (task 2, built Dec 22, scored Dec 23):** 503's recipe and 303's plans; only the Merlin pseudo-masks differ.
  - **`Dataset803_Seed0PancreasOrganSTNeg`**: 50 real × 5 + 997 Merlin (20.0% real). All lesion voxels removed on the 398 C/D scans (117 had some); A/B as in 503. GPU 0.
  - **`Dataset903_Seed0PancreasOrganSTNegPos`**: 50 real × **3** + 576 Merlin (20.7% real) = the 398 wiped C/D + 178 A/B scans with a report-matched component. 281 empty and 140 mismatched A/B scans are left out. GPU 1.
  - **Match rule (fixed before training):** any voxel within 20 mm of the reported sub-segment, and axial diameter within ±50% (max of ±5 mm and ±50% below 20 mm). One missing field: check the other. Both missing: leave out.
  - Removed lesion voxels become 1 inside the TotalSeg pancreas, else 0. Label 1 elsewhere is 303's own pancreas, not TotalSeg's.
  - **803 links to 503's preprocessed files, 903 to 503's and 803's: don't delete those folders.**
  - **Result:** 903 passes the gate, 803 fails on specificity. 903 recovers 303's specificity (82.0% vs 84.5% clean, p = 0.47) but keeps only about half of 503's detection gain (+6.6 of +12.3 points; 5.7 below 503, p < 0.001).
  - **Read 903's pass with care:** FP/healthy is exactly at the 0.20 limit (40/200), and at matched FP it is not significantly better than 503 (+6.0, p = 0.08) or 303 (+3.5, p = 0.20). One seed. 903 is not better than 803 at matched FP (−0.3).
  - 503's P(lesion) saturates at 1.0: its highest threshold gives 0.125 FP/healthy, so exact matching at 0.16 is impossible. The report has interpolated rows as well.
  - Scripts: `src/nnunet/{filter_pseudo_masks,check_803_903,eval_report_filtered}.py`, `run_803_903_seed0.sh`. Outputs: `outputs/exp503_report_filtered/`.
- **Scans where the teacher found nothing:** `103` is empty on 228. Of these, **123 are report-positive** (A or B), so they are misses, and 105 have no reported lesion (76 clean normal, 29 hard negative). Keep all of them in the self-training baseline (it must not use reports), but don't describe them as negatives.
- **Teacher for our report-guided method: `303`** (decided Dec 19). Its baseline is therefore 503, which starts from the same teacher output. Beating only 403 would show little.

---

## Merlin Frozen-Encoder Spatial Probe (Dec 21, PC)

- **Question:** does Merlin's CLIP image encoder keep a usable spatial lesion signal before global pooling? This is MaskCLIP-style: the frozen `contrastive_head` is applied to each of the 10×7×7 `layer4` cells and scored against text prompts. No training.
- **Answer: no.** The gate failed. Inside the oracle pancreas box, Top-1 hit rates are at chance for every prompt, metric and score type. For `<20 mm`, the primary variant (short-prompt ensemble, `dot`, pos − neg) hit 0/15 vs chance 0.083. A trivial pancreas-size prior (the box cell with the most GT pancreas∪tumor voxels) hits 0.62 on all 50 scans vs at most 0.16–0.28 for any Merlin variant. Don't build pseudo-labels or candidate selection on Merlin cell maps.
- **Details:** `outputs/merlin_maskclip_probe/summary_table.md`, `per_scan_results.csv`, `overlays/`. Log: `logs/pc/merlin_maskclip_probe/`.
- **Scans:** 50 from the pancreas lesion rows of seeds 0–2 + val + the 5 clean unused reserve 1–2 cm rows (138 in the pool). Only **15 are `<20 mm`** by native 3D max diameter (largest component), so the `<20 mm` stratum has 15, not 25. All 50 tumors stayed inside Merlin's 224×224×160 crop.
- **Merlin assets on the PC** (`/home/rahuldeb5/models/Cancer-Detection-v2/merlin/`):
  - `Merlin/`: repo pinned at `e1552df`.
  - `weights/`: only the 1.08 GB CLIP checkpoint.
  - `clinical_longformer/`: config and tokenizer only. The Longformer weights come from the Merlin checkpoint; strict load passes.
  - **Packages:** `monai`, `transformers`, `nltk` and `tabulate` are installed in the project `.venv`.
  - **Load it** with `load_merlin()` in the probe script. It bypasses `merlin/__init__` (which needs `peft`) and the ImageNet download.
- **Facts checked by the probe (reuse them):**
  - Our safe-loader + MetaTensor pipeline gives exactly the CT input that Merlin's own `ImageTransforms` gives (max difference 0).
  - `contrastive_head` is a single `Conv3d(2048, 512, 1×1×1)`, and `avgpool` is `AdaptiveAvgPool3d(1)`. So the mean of the projected cells equals Merlin's global embedding (max difference 1e-6).
  - `layer4` is `(1, 2048, 10, 7, 7)` = (z', x', y'). Merlin permutes its `(B, 1, X, Y, Z)` input to put z first.
  - **Cell j is centred at input voxel 16j (z) and 32j (x, y),** not at the centre of block `[s·j, s·(j+1))`. It sits half a cell (24 mm) earlier, because of the stride-2, pad-1 convolutions. Primary footprint: `[s·j − s/2, s·j + s/2)`; naive blocks are a sensitivity analysis.
  - The in-plane alignment is soft: the 7-wide grid has large receptive fields, and the cell that responds most to a region moves by ±8 voxels with image content. See `rf_alignment.txt`.
  - With block footprints, the short ensemble scores 14/50 in the box vs 0.13 chance (p = 0.003, one of 480+ exploratory variants). That is still far below the pancreas prior. The gate fails either way.
- **Run:** PC RTX 5070, about 1.4 min for 50 scans. GPU peak 1.7 GB; at least 12.6 GB of RAM free throughout.

---

## Code & Workflow

- **`src/`** holds the reviewed training code (order of use in `src/README.md`). `scripts/` holds the originals plus one-off data and QC scripts, and is git-ignored.
- **`src/` is on deep since Dec 19.** Use it there from the repo root, not the older `scripts/` copies. It is a plain copy: sync it again after changing `src/`.
- **Open pancreas checks and parked liver issues:** `NOTES.md`.
- **`results/`** (git-ignored) holds the scores: `val_seed0/`, `test_seed0/`, `organ_dice_seed0/`.
