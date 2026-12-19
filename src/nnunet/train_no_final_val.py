#!/usr/bin/env python3
"""nnUNetv2_train, but without the automatic final validation.

On fold 'all' the "validation" set is the training set, so it is meaningless, and predicting
large scans at full resolution OOM-killed the WSL VM (16-20 GB RAM). Same CLI as nnUNetv2_train.
"""
import functools
import json
import os

from nnunetv2.run.run_training import run_training_entry
from nnunetv2.training.nnUNetTrainer.nnUNetTrainer import nnUNetTrainer


PLACEHOLDER = {"note": "final validation skipped by src/nnunet/train_no_final_val.py "
                       "(fold 'all': validation set == training set). Placeholder so that "
                       "nnUNetv2_export_model_to_zip works."}


def write_placeholder_summary(fold_dir: str) -> None:
    os.makedirs(os.path.join(fold_dir, "validation"), exist_ok=True)
    with open(os.path.join(fold_dir, "validation", "summary.json"), "w") as fh:
        json.dump(PLACEHOLDER, fh, indent=2)


def _skip_validation(self, *args, **kwargs):
    self.print_to_log_file("Final validation skipped (train_no_final_val.py)")
    if self.local_rank == 0:
        write_placeholder_summary(self.output_folder)


nnUNetTrainer.perform_actual_validation = _skip_validation  # inherited by all trainer variants

# Save checkpoint_latest.pth more often than nnU-Net's default (every 50 epochs), so a run can be
# stopped and resumed (--c) losing at most nnUNet_save_every epochs. Override via env var.
_orig_init = nnUNetTrainer.__init__


@functools.wraps(_orig_init)  # nnU-Net reads the signature of __init__
def _init(self, *args, **kwargs):
    _orig_init(self, *args, **kwargs)
    self.save_every = int(os.environ.get("nnUNet_save_every", 10))


nnUNetTrainer.__init__ = _init

if __name__ == "__main__":
    run_training_entry()
