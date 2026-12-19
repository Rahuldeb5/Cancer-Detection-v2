# Notes: open and parked issues

## Pancreas (open, to check)

### 1. Choose the detection rule

- A lesion currently counts as detected if **any** predicted voxel overlaps it (`src/nnunet/eval_val.py`, `score_case`), even a speck under 0.1 cm³.
- On the 110 test lesion scans, some detections come from scans where the model predicted only such specks:

| model | detected now | without speck-only scans |
|---|---|---|
| 103 | 46 | 45 |
| 203 | 57 | 55 |
| 303 | 55 | 54 |
| 403 | 30 | 30 |
| 503 | 73 | 69 |

- The last column is an upper limit: a scan with a speck on the lesion and a larger false positive elsewhere still counts.
- **Suggestion:** keep the current rule as the main metric and also report a stricter one with a minimum overlap. Set the threshold before scoring new models.

### 2. Look at these test scans

| scan | test set | why |
|---|---|---|
| `BDMAP_00000467` | lesion | **Check first.** The lesion label is about 9 cm from the pancreas mask (centre to centre), which is only 2.2 cm³. Counts in lesion Dice. |
| `BDMAP_00006169` | lesion | Organ Dice 0.04 (303) and 0.11 (503). Cause unknown. |
| `BDMAP_00001971` | lesion | Organ Dice 0.13 (503). Large lesion (94 cm³). Cause unknown. |
| `BDMAP_00003864` | healthy | The reference pancreas mask is wrong: it sits about 19 cm above the liver's centre. Affects organ Dice only. |
| `BDMAP_00003757` | healthy | Organ Dice 0.09 (303) and 0.01 (503). The reference mask is only 13 cm³. Cause unknown. |

If a label turns out to be wrong, apply the same fix or exclusion to every model and report it.

### 3. Seed 1 pancreas model (Dataset113) is unfinished

- Stopped in epoch 39 of 250 on `deep` (RTX 2080 Ti). There is no PC run. The last checkpoint resumes from epoch 30, so about 4.7 h are left (220 epochs at about 76 s).
- Resume from the repo root on `deep`, inside tmux: `src/nnunet/train_on_gpu.sh 113 0 --c`

## Liver (parked 2026-12-19; current work is pancreas only)

### 1. Seed 1 liver model (Dataset112) is unfinished

Two separate partial runs exist. Neither has a `checkpoint_final.pth`.

| machine | GPU | stopped in | resumes from | time left |
|---|---|---|---|---|
| PC | RTX 5070 | epoch 202 of 250 | epoch 200 | about 1 h (50 epochs at 72 s) |
| `deep` | RTX 2080 Ti | epoch 40 of 250 | epoch 40 | about 4.7 h (210 epochs at 80 s) |

- `deep` started again from epoch 0. It did not continue the PC run.
- **Recommendation: finish it on `deep`.** The protocol in `CONTEXT.md` requires every method on one draw to use the same GPU type, and the students and other baselines train on the 2080 Tis.
- Resume on `deep` from the repo root, inside tmux: `src/nnunet/train_on_gpu.sh 112 0 --c`. **Don't leave out `--c`**: the older copy in `scripts/` on `deep` would start over and overwrite the checkpoint.
- Don't copy the PC checkpoint over the one on `deep`: that would mix GPU types within one model.
- `deep` has no `nnUNet_raw/Dataset112_Seed1Liver`, only the preprocessed data.

### 2. Two liver test scans are the same CT with opposite labels

| scan | liver label in `data/iid_test.csv` |
|---|---|
| `BDMAP_00000162` | healthy |
| `BDMAP_00003645` | lesion (2 lesions, largest 1.9 cm) |

- The CTs are voxel-identical (`notes/train_mask_qc/duplicate_ct_pairs.csv`), so any model is scored against a wrong label on one of them.
- **Before any liver test scoring:** look at the CT and correct the label, or drop both scans. Decide before seeing model results, and report it.
- Pancreas results are not affected: neither scan is in the two pancreas test sets.

### 3. Mirrored liver test scan

`BDMAP_00002117` (liver lesion, 6.6 cm) is left-right mirrored in the test set (`notes/train_mask_qc/README.md`). Decide whether to keep, flip or drop it at the same time as item 2.
