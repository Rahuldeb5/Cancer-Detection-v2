# CONTEXT.md — Report-Guided Pancreatic Lesion Segmentation

Read this before writing any data-loading, training or evaluation code. Facts were checked against the repo and the `deep` server on 2026-12-19; the Merlin scan facts on 2026-12-20.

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
  - `[OPEN]` Only the 150 seed-0 CTs are segmented so far. Seeds 1 and 2, val, test and Merlin are not.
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

## Current State (Dec 19, 2026)

**Dataset IDs:** `Dataset{type}{seed}{organ}`, with organ 1 = kidney, 2 = liver, 3 = pancreas. Everything so far is $N$ = 50 per organ.

| type | model | trained |
|---|---|---|
| 1xx | lesion only, 2-class softmax | 101, 102, 103, 111. 112 and 113 stopped near epoch 40 |
| 2xx | organ + lesion, **region-based** (nested) | 201, 202, 203 |
| 3xx | organ + lesion, **flat 3-class softmax** | 303 |
| 4xx | student of 1xx | 403 (teacher 103) |
| 5xx | student of 3xx | 503 (teacher 303) |

**Pancreas results, seed 0** (val = 16 lesion + 4 healthy; test = 110 lesion + 110 healthy):

| model | val Dice | test Dice | test lesion scans detected | test healthy scans with no false alarm |
|---|---|---|---|---|
| 103 | 0.258 | 0.156 | 46/110 | 42.7% |
| 203 | 0.170 | 0.201 | 57/110 | 83.6% |
| 303 | 0.156 | 0.210 | 55/110 | 83.6% |
| 403 | 0.080 | 0.058 | 30/110 | 0.9% |
| 503 | 0.241 | **0.234** | **73/110** | 61.8% |

- **503 vs its teacher 303 (paired, test):** detection +16 points (p < 0.001), but healthy scans with no false alarm −22 points (p < 0.001). The Dice gain is not significant (+0.023, 95% CI −0.001 to +0.049).
- **Val and test rank the models differently.** With 16 lesion scans, val is too small to choose between models.
- **Test has already been scored for all five models.** Don't tune on it. Fix choices on val or a new held-out set first.
- **Kidney and liver (val only, n = 16 lesion scans each):** Dice 101 = 0.453, 201 = 0.614; 102 = 0.531, 202 = 0.519.
- **Organ Dice:** 303 and 503 are the same (0.770 on lesion scans, about 0.80 on healthy scans).

**Not done:**
- our report-guided method, the R-Super baseline, and $N$ = 10 and 25
- seed 1 liver and pancreas, and all of seed 2
- kidney and liver test evaluation and self-training

---

## Dataset, Splits & Key Risks

### AbdomenAtlas 3.0 Mini (Labelled Masks & Test Set)

- **Paths:** `/home/rahuldeb5/datasets/AbdomenAtlasFiltered/{image_only,mask_only}/<BDMAP_ID>/` (1,523 scans = seeds ∪ test ∪ reserve).
- **The tarballs and the metadata CSV are no longer on the PC** (`AbdomenAtlas3.0Mini/` is gone). Any scan outside those 1,523 must be downloaded again, then extracted with `scripts/filter_abdomenatlas.py --keep-tarballs`.
- **Seeds:** `data/iid_train_labeled_seed{0,1,2}.csv`, QC-clean. Each has 50 rows per organ: 10 healthy, 5 lesions of 1–2 cm, 35 of 2–8 cm. QC docs: `notes/train_mask_qc/README.md`, `notes/train_set_rebuild/README.md`.
- **Validation:** `data/iid_train_val.csv`, 60 scans = 20 per organ (16 lesion, 4 healthy), shared by all seeds. See `notes/val_set/README.md`.
- **Test:** `data/iid_test.csv`, 926 scans with one row per organ. Pancreas: 110 lesion, 816 healthy; the evaluation uses all 110 lesion scans and 110 healthy ones sampled with seed 0. Liver: 131 lesion. Kidney: 218 lesion.
- **Leakage check (Dec 19):** seeds, val and test share no scan, and no known duplicate pair crosses them.
- **AbdomenAtlas unlabeled pool (not planned; rules if ever needed):** `IID_train` minus `data/iid_train_unlabeled_exclude.csv` (`applies_to = all` + current seed), minus `iid_train_val.csv`, minus that seed's labeled scans. The full IID_train list is not in the repo, and most of its scans are not on disk.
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
- **Splits:** One preprocessing/plan shared by all subsets of an organ (per-subset planning makes patch size and spacing a hidden variable). Train on all $N$ cases (`fold_all`, or a custom `splits_final.json` with one entry per (N, draw)); never 5-fold or fold 0 (at $N$ = 10 that drops 2 of 10 masks). Always use `checkpoint_final`.
- **`fold_all` pseudo-Dice is measured on training cases.** Never report it.
- **Hardware pairing:** Every method compared on a given draw (weak model, every student, R-Super fine-tune) must run on the same GPU type.
- **The rule is currently broken for 103.** 101, 102 and 103 were trained on the PC's RTX 5070; 201–203, 303, 403 and 503 on the 2080 Tis. So 503 vs 303 is paired, but nothing vs 103 is. `[OPEN: retrain 103 on a 2080 Ti before any paper comparison]`
- **Intensity normalisation differs too.** nnU-Net takes its statistics from labelled voxels, so 1xx/4xx (lesion only: mean 56.6, std 42.7) and 2xx/3xx/5xx (organ + lesion: mean 66.6, std 50.0) scale the CT differently. The rest of the 3d_fullres plan is identical (103 vs 303). `[OPEN: share one set of statistics, or report it]`
- **Organ label setup:** `203` is region-based, `303` is a flat 3-label map. They score about the same on test (Dice 0.201 vs 0.210, same false-alarm rate). `[OPEN: region-based was the recommendation, but the only organ-aware student (503) uses the flat version, and build_st_dataset.py rejects region-based teachers]` Organ as input channel vs as label is the later GLeVE control, not a seed-0 experiment.
- **Multi-class (liver + kidney + pancreas in one model):** Not adopted. Test: one multi-class model on the same draw/card/schedule as the pancreas-only $N$ = 50 model; switch only if pancreas candidate recall and sensitivity by size bin stay within retrain noise. If adopted: $N$ is per organ (drawn per organ); every scan annotated for all three tumor types, or ignore label used; ignore label for organs a Merlin report doesn't mention. `[OPEN]`

---

## Self-Training & Pseudo-Labelling Protocol

- **Offline, in rounds (teacher → student), not online.** The teacher runs once over the whole pool; outputs are saved; each method turns the same saved outputs into pseudo-masks; a student is trained. Round 2 (student becomes teacher) is an optional ablation. Reasons: report checking needs saved candidates, pseudo-mask quality must be measurable, and baselines must share one teacher output.
- **Merlin inference:** `src/nnunet/predict_compact.py` on `merlin_pool/<organ>/` (nnU-Net naming, full CT, no manual resampling). Its masks match `nnUNetv2_predict` except for a few borderline voxels.
- **Saved teacher outputs** (pancreas, 997 scans each, on deep under `nnUNetv2/merlin_predictions/pancreas/`):

  | folder | contents |
  |---|---|
  | `Dataset103_…__nnUNetTrainer_250epochs/` | mask, uint8 probability |
  | `Dataset103_…__nnUNetTrainer_250epochs__logit/` | the same, plus lesion logit |
  | `Dataset303_…__nnUNetTrainer_250epochs__seg/` | mask, full 0/1/2 map, uint8 lesion and pancreas probabilities, lesion margin |

- **Low-threshold candidates: use the logit files.** The uint8 probabilities lose everything below about 0.002, and our candidate threshold is 0.001.
  - `103`: fixed on Dec 2. `_logit.nii.gz` is `int16` × 0.001, floored at −15 (P ≈ 3e-7), so P = sigmoid(logit). P > 0.001 means logit > −6.907.
  - `303`: the file holds the margin min(lesion − background, lesion − pancreas), **not** a log-odds. P(lesion) is at most sigmoid(margin) and at least about half of it. **Candidate rule (decided Dec 19): margin > −6.907**, read from `_logit.nii.gz`. It keeps every voxel with P > 0.001, plus some between 0.0005 and 0.001. Don't re-run 303 for this.
- **Pseudo-mask rules per method:** Self-training = the teacher's own argmax mask (0.5 for 2-class), unfiltered, no report use (not even to drop scans). Ours = low-threshold candidates (303 margin > −6.907); the report selects, sizes, or abstains; normal-pancreas reports give all-background negatives; ignore label for organs the report does not address.
- **Student recipe (identical for every pseudo-mask method):** Trained **from scratch** (random init), stock `nnUNetTrainer_250epochs`, default lr 1e-2, on the $N$ real masks plus pseudo-masks, using the teacher's plans (moved with `nnUNetv2_move_plans_between_datasets`, never re-fingerprinted on Merlin). Not a fine-tune of the weak model: fine-tuning on its own labels starts near zero loss and reinforces its errors, and makes the comparison with the weak model muddy.
- **Real-mask weighting:** Each real case repeated 5× as extra case IDs (symlinks), so real cases are ~20% of samples (250 of 1,247 for seed-0 pancreas). Fixed before results, same ratio for every student, reported in the paper. At $N$ = 10 or 25 the repeat count must rise to keep 20% (about 25× and 10× with the 997-scan pool). Optional ablation: ratio 1 vs 5.
- **Completed students:** `Dataset403_Seed0PancreasST` (teacher 103) and `Dataset503_Seed0PancreasOrganST` (teacher 303), both 50 real × 5 + 997 pseudo on the identical pool.
- **Redoing 503 with `pancreas_all/` (not started):**
  - 303 must first predict the 149 new scans (same `predict_compact.py` settings as the 997).
  - Repeat real cases **6×** instead of 5×: 300 of 1,446 samples = 20.7%. With 5× it would be 17.9%.
  - Use a new dataset ID and a copy of `run_503_seed0.sh`: that script hard-codes 503, the 997-scan pool and 1,247 cases.
  - The add-on changes the mix of scans (lesion scans only, mostly solid), so compare every method on the same pool. A new student on `pancreas_all/` is not directly comparable with 503.
- **Scans where the teacher found nothing:** `103` is empty on 228. Of these, **123 are report-positive** (A or B), so they are misses, and 105 have no reported lesion (76 clean normal, 29 hard negative). Keep all of them in the self-training baseline (it must not use reports), but don't describe them as negatives.
- **Teacher for our report-guided method: `303`** (decided Dec 19). Its baseline is therefore 503, which starts from the same teacher output. Beating only 403 would show little.

---

## Code & Workflow

- **`src/`** holds the reviewed training code (order of use in `src/README.md`). `scripts/` holds the originals plus one-off data and QC scripts, and is git-ignored.
- **`src/` is on deep since Dec 19.** Use it there from the repo root, not the older `scripts/` copies. It is a plain copy: sync it again after changing `src/`.
- **Open pancreas checks and parked liver issues:** `NOTES.md`.
- **`results/`** (git-ignored) holds the scores: `val_seed0/`, `test_seed0/`, `organ_dice_seed0/`.
