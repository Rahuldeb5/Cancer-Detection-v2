# Notes: parked issues

## Liver (parked 2026-12-19; current work is pancreas only)

### 1. Seed 1 liver model (Dataset112) is unfinished

Two separate partial runs exist. Neither has a `checkpoint_final.pth`.

| machine | GPU | stopped in | resumes from | time left |
|---|---|---|---|---|
| PC | RTX 5070 | epoch 202 of 250 | epoch 200 | about 1 h (50 epochs at 72 s) |
| `deep` | RTX 2080 Ti | epoch 40 of 250 | about epoch 40 | about 4.7 h (210 epochs at 80 s) |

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
