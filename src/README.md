# Training code

Reviewed copies of the scripts needed to keep training. One-off data building and QC scripts stay in `scripts/`.
Run everything from the repo root, after `source src/nnunet/env.sh` (it detects the PC or deep).

| step | script (in `nnunet/` unless noted) |
|---|---|
| 1. Lesion-only dataset (1xx) | `prepare_nnunet_raw.py` |
| 2. Organ masks, in their own venv | `totalseg/run_totalseg.py` |
| 3. Organ + lesion datasets (2xx, then 3xx) | `totalseg/build_organ_datasets.py`, `totalseg/derive_multiclass_dataset.py` |
| 4. Train | `train_seed.sh` (PC), `train_on_gpu.sh` (deep) |
| 5. Merlin CTs and pseudo-labels | `prepare_merlin.py`, `predict_compact.py` |
| 6. Self-training student (4xx, 5xx) | `build_st_dataset.py`, `preprocess_lowmem.py` |
| 7. Evaluate | `prepare_test.py`, `prepare_organ_labels.py`, `eval_val.py`, `score_val.py`, `score_test.py`, `score_organ.py` |

- `run_503_seed0.sh` runs steps 5-7 for the best pancreas model. It is hard-coded to seed 0 pancreas: copy and edit it for another seed or organ.
- `run_603_703_seed0.sh` builds and trains 603 (503's recipe on `merlin_pool/pancreas_all`, real ×6) and 703 (603 + 239 report-chosen solid scans ×2, real ×7) in parallel on GPU 0 and 1, then predicts val only. `run_303_addon.sh` made the 303 outputs it uses.
- `filter_pseudo_masks.py` filters 303's Merlin pseudo-masks with the reports. `run_803_903_seed0.sh prep`, then `train`, builds, checks (`check_803_903.py`), trains and predicts 803 and 903. `eval_report_filtered.py score`, then `compare`, makes the paired 303/503/803/903 comparison.
- `run_seed1.sh all` runs the whole pancreas chain on seed 1 (313, 513, 813, 913) in resumable stages. The filter, check and `eval_report_filtered.py` scripts take `--seed` (default 0).
- `train_no_final_val.py`, `compact_export.py`, `lowmem_resample.py` and `memguard.py` are used by the scripts above.

## Changes from `scripts/`

- `prepare_nnunet_raw.py`: image links are relative, so datasets still work after copying to deep.
- `predict_compact.py`: reads the lesion channel from the model, and stops if saved predictions are older than the checkpoint.
- `eval_val.py`: skips nnU-Net's own summary for organ + lesion models, where it compared the wrong classes.
- `train_no_final_val.py`: also works with the default `nnUNetTrainer`.
- `train_seed.sh`: resumes an interrupted run. `train_on_gpu.sh`: refuses to overwrite an existing model without `--c`.
- `run_503_seed0.sh`: failed checks and early training failures stop the run, and GPU1 no longer waits for training to finish.
- `env.sh`: one file for both machines.
- `memguard.py`: two jobs can no longer be admitted on the same free RAM. Stops if a step can never fit in RAM, and reports long waits.
- `preprocess_lowmem.py`: `--link_from` also copies the teacher's `dataset_fingerprint.json`, which training needs.
- `run_totalseg.py`: an existing mask with unexpected labels stops the run instead of being deleted.
- `prepare_merlin.py`: removes links to scans that were excluded later.
- `build_st_dataset.py`: `--oversample_ids/--oversample` repeat chosen Merlin scans (`<study>_r{j}`); `--oversample_note` (required with them) says how they were chosen, in the README.
- `build_st_dataset.py`: `--filter_note` states in the README how the pseudo-masks were filtered.
- `score_val.py`: describes 6xx to 9xx models.
- `score_test.py`: `--reference2` adds a second comparison file; describes 6xx to 9xx models.
