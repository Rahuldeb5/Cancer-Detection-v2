# Merlin solid-lesion add-on: QC (2026-12-20)

182 scans from `data/merlin_pancreas_solid_addon.csv`, checked with the same rules as the first 2,874 (see `../README.md`).
156 are new downloads; 26 were already on disk through the kidney or liver lists.

- **No scan is excluded.** There are no HIGH or MEDIUM flags: no spine reconstructions, no short z coverage, no repeated or blank slices.
- All are LAS, `int16`, 512 x 512. Slices 291-797, z coverage 364-591 mm, in-plane spacing 0.54-0.98 mm.
- **Duplicates:** every pair with an add-on scan was compared against all 3,030 Merlin scans. 5 candidates, best r = 0.978 (cutoff 0.99), so none.
- 6 scans have low-level flags (noise, scoliosis, rotated patients). All 6 were viewed and are correctly oriented.
- **Not covered:** whether the reported lesion is visible, and repeat scans of one patient (no patient IDs). Near-identical report text
  suggests some repeats, e.g. `AC4240821`/`AC4240a9f`, `AC42417a1`/`AC424541c`, `AC4243a49`/`AC4241133`.

Scripts (git-ignored): `scripts/qc_merlin_addon.py`, `scripts/verify_merlin_addon.py`.
