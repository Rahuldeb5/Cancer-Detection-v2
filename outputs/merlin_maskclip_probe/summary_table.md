# Merlin frozen layer4 (MaskCLIP) spatial probe — pointing game

Scans: 50 selected, 50 evaluable ({'>=20mm': 35, '<20mm': 15}); FOV after Merlin's 224×224×160 crop: {'full': 50} (`none` = tumor fully cropped out, excluded).

Cells: layer4 grid 10×7×7 (z', x', y') = 490 cells, stride 16×32×32 voxels (48 mm). Primary footprint is receptive-field-centred (cell j owns [s·j − s/2, s·j + s/2); measured RF centres at 16j / 32j, see `rf_alignment.txt`); the naive 32×32×16 block footprint (half a cell off) is the last section. Hit (any-overlap) = cell footprint holds ≥1 GT tumor voxel. Each entry: **hit rate (exact mean chance)**. `dot` = v·t̂ (additive decomposition of Merlin's global score), `cos` = per-cell cosine; `diff` = pos − neg ensemble. The box is an **oracle** (GT pancreas ∪ tumor bounding box, post hoc); `pancreas_prior(oracle)` picks the box cell(s) with the most GT pancreas∪tumor voxels.

**Gate (<20mm, short_ens dot diff, Top-1, oracle box, any-overlap):** hit 0/15 = 0.000 vs exact chance 0.083 (margin -0.083; one-sided Poisson-binomial p = 1). Pass needs margin ≥ 0.15 and p < 0.05 → **FAIL**.

## Top-1 (any-overlap)

|                                                               | <20mm       | >=20mm      | All         |
|:--------------------------------------------------------------|:------------|:------------|:------------|
| ('oracle box (pancreas∪tumor)', 'pancreas_prior(oracle) - -') | 0.27 (0.08) | 0.77 (0.15) | 0.62 (0.13) |
| ('oracle box (pancreas∪tumor)', 'report_ens cos diff')        | 0.00 (0.08) | 0.17 (0.15) | 0.12 (0.13) |
| ('oracle box (pancreas∪tumor)', 'report_ens cos raw')         | 0.00 (0.08) | 0.11 (0.15) | 0.08 (0.13) |
| ('oracle box (pancreas∪tumor)', 'report_ens dot diff')        | 0.07 (0.08) | 0.20 (0.15) | 0.16 (0.13) |
| ('oracle box (pancreas∪tumor)', 'report_ens dot raw')         | 0.00 (0.08) | 0.14 (0.15) | 0.10 (0.13) |
| ('oracle box (pancreas∪tumor)', 'short_ens cos diff')         | 0.07 (0.08) | 0.14 (0.15) | 0.12 (0.13) |
| ('oracle box (pancreas∪tumor)', 'short_ens cos raw')          | 0.07 (0.08) | 0.14 (0.15) | 0.12 (0.13) |
| ('oracle box (pancreas∪tumor)', 'short_ens dot diff')         | 0.00 (0.08) | 0.17 (0.15) | 0.12 (0.13) |
| ('oracle box (pancreas∪tumor)', 'short_ens dot raw')          | 0.00 (0.08) | 0.14 (0.15) | 0.10 (0.13) |
| ('oracle box +20 mm', 'pancreas_prior(oracle) - -')           | 0.27 (0.04) | 0.77 (0.06) | 0.62 (0.05) |
| ('oracle box +20 mm', 'report_ens cos diff')                  | 0.00 (0.04) | 0.14 (0.06) | 0.10 (0.05) |
| ('oracle box +20 mm', 'report_ens cos raw')                   | 0.00 (0.04) | 0.06 (0.06) | 0.04 (0.05) |
| ('oracle box +20 mm', 'report_ens dot diff')                  | 0.07 (0.04) | 0.14 (0.06) | 0.12 (0.05) |
| ('oracle box +20 mm', 'report_ens dot raw')                   | 0.00 (0.04) | 0.09 (0.06) | 0.06 (0.05) |
| ('oracle box +20 mm', 'short_ens cos diff')                   | 0.07 (0.04) | 0.11 (0.06) | 0.10 (0.05) |
| ('oracle box +20 mm', 'short_ens cos raw')                    | 0.07 (0.04) | 0.03 (0.06) | 0.04 (0.05) |
| ('oracle box +20 mm', 'short_ens dot diff')                   | 0.00 (0.04) | 0.11 (0.06) | 0.08 (0.05) |
| ('oracle box +20 mm', 'short_ens dot raw')                    | 0.00 (0.04) | 0.09 (0.06) | 0.06 (0.05) |
| ('whole-volume', 'pancreas_prior(oracle) - -')                | 0.27 (0.00) | 0.77 (0.01) | 0.62 (0.01) |
| ('whole-volume', 'report_ens cos diff')                       | 0.00 (0.00) | 0.11 (0.01) | 0.08 (0.01) |
| ('whole-volume', 'report_ens cos raw')                        | 0.00 (0.00) | 0.03 (0.01) | 0.02 (0.01) |
| ('whole-volume', 'report_ens dot diff')                       | 0.07 (0.00) | 0.11 (0.01) | 0.10 (0.01) |
| ('whole-volume', 'report_ens dot raw')                        | 0.00 (0.00) | 0.09 (0.01) | 0.06 (0.01) |
| ('whole-volume', 'short_ens cos diff')                        | 0.07 (0.00) | 0.06 (0.01) | 0.06 (0.01) |
| ('whole-volume', 'short_ens cos raw')                         | 0.07 (0.00) | 0.03 (0.01) | 0.04 (0.01) |
| ('whole-volume', 'short_ens dot diff')                        | 0.00 (0.00) | 0.11 (0.01) | 0.08 (0.01) |
| ('whole-volume', 'short_ens dot raw')                         | 0.00 (0.00) | 0.09 (0.01) | 0.06 (0.01) |

## Top-3 (any-overlap)

|                                                               | <20mm       | >=20mm      | All         |
|:--------------------------------------------------------------|:------------|:------------|:------------|
| ('oracle box (pancreas∪tumor)', 'pancreas_prior(oracle) - -') | 0.87 (0.24) | 1.00 (0.37) | 0.96 (0.33) |
| ('oracle box (pancreas∪tumor)', 'report_ens cos diff')        | 0.13 (0.24) | 0.31 (0.37) | 0.26 (0.33) |
| ('oracle box (pancreas∪tumor)', 'report_ens cos raw')         | 0.20 (0.24) | 0.26 (0.37) | 0.24 (0.33) |
| ('oracle box (pancreas∪tumor)', 'report_ens dot diff')        | 0.20 (0.24) | 0.40 (0.37) | 0.34 (0.33) |
| ('oracle box (pancreas∪tumor)', 'report_ens dot raw')         | 0.20 (0.24) | 0.34 (0.37) | 0.30 (0.33) |
| ('oracle box (pancreas∪tumor)', 'short_ens cos diff')         | 0.13 (0.24) | 0.40 (0.37) | 0.32 (0.33) |
| ('oracle box (pancreas∪tumor)', 'short_ens cos raw')          | 0.27 (0.24) | 0.40 (0.37) | 0.36 (0.33) |
| ('oracle box (pancreas∪tumor)', 'short_ens dot diff')         | 0.20 (0.24) | 0.51 (0.37) | 0.42 (0.33) |
| ('oracle box (pancreas∪tumor)', 'short_ens dot raw')          | 0.13 (0.24) | 0.51 (0.37) | 0.40 (0.33) |
| ('oracle box +20 mm', 'pancreas_prior(oracle) - -')           | 0.87 (0.11) | 1.00 (0.17) | 0.96 (0.15) |
| ('oracle box +20 mm', 'report_ens cos diff')                  | 0.13 (0.11) | 0.23 (0.17) | 0.20 (0.15) |
| ('oracle box +20 mm', 'report_ens cos raw')                   | 0.20 (0.11) | 0.14 (0.17) | 0.16 (0.15) |
| ('oracle box +20 mm', 'report_ens dot diff')                  | 0.20 (0.11) | 0.31 (0.17) | 0.28 (0.15) |
| ('oracle box +20 mm', 'report_ens dot raw')                   | 0.07 (0.11) | 0.20 (0.17) | 0.16 (0.15) |
| ('oracle box +20 mm', 'short_ens cos diff')                   | 0.13 (0.11) | 0.31 (0.17) | 0.26 (0.15) |
| ('oracle box +20 mm', 'short_ens cos raw')                    | 0.20 (0.11) | 0.23 (0.17) | 0.22 (0.15) |
| ('oracle box +20 mm', 'short_ens dot diff')                   | 0.20 (0.11) | 0.40 (0.17) | 0.34 (0.15) |
| ('oracle box +20 mm', 'short_ens dot raw')                    | 0.07 (0.11) | 0.37 (0.17) | 0.28 (0.15) |
| ('whole-volume', 'pancreas_prior(oracle) - -')                | 0.87 (0.01) | 1.00 (0.02) | 0.96 (0.02) |
| ('whole-volume', 'report_ens cos diff')                       | 0.07 (0.01) | 0.20 (0.02) | 0.16 (0.02) |
| ('whole-volume', 'report_ens cos raw')                        | 0.07 (0.01) | 0.06 (0.02) | 0.06 (0.02) |
| ('whole-volume', 'report_ens dot diff')                       | 0.13 (0.01) | 0.26 (0.02) | 0.22 (0.02) |
| ('whole-volume', 'report_ens dot raw')                        | 0.07 (0.01) | 0.14 (0.02) | 0.12 (0.02) |
| ('whole-volume', 'short_ens cos diff')                        | 0.13 (0.01) | 0.23 (0.02) | 0.20 (0.02) |
| ('whole-volume', 'short_ens cos raw')                         | 0.13 (0.01) | 0.14 (0.02) | 0.14 (0.02) |
| ('whole-volume', 'short_ens dot diff')                        | 0.13 (0.01) | 0.34 (0.02) | 0.28 (0.02) |
| ('whole-volume', 'short_ens dot raw')                         | 0.07 (0.01) | 0.29 (0.02) | 0.22 (0.02) |

## Top-1, individual short prompts (any-overlap)

|                                                      | <20mm       | >=20mm      | All         |
|:-----------------------------------------------------|:------------|:------------|:------------|
| ('oracle box (pancreas∪tumor)', 'short_p0 cos diff') | 0.13 (0.08) | 0.20 (0.15) | 0.18 (0.13) |
| ('oracle box (pancreas∪tumor)', 'short_p0 cos raw')  | 0.07 (0.08) | 0.17 (0.15) | 0.14 (0.13) |
| ('oracle box (pancreas∪tumor)', 'short_p0 dot diff') | 0.13 (0.08) | 0.26 (0.15) | 0.22 (0.13) |
| ('oracle box (pancreas∪tumor)', 'short_p0 dot raw')  | 0.07 (0.08) | 0.20 (0.15) | 0.16 (0.13) |
| ('oracle box (pancreas∪tumor)', 'short_p1 cos diff') | 0.00 (0.08) | 0.11 (0.15) | 0.08 (0.13) |
| ('oracle box (pancreas∪tumor)', 'short_p1 cos raw')  | 0.07 (0.08) | 0.11 (0.15) | 0.10 (0.13) |
| ('oracle box (pancreas∪tumor)', 'short_p1 dot diff') | 0.00 (0.08) | 0.14 (0.15) | 0.10 (0.13) |
| ('oracle box (pancreas∪tumor)', 'short_p1 dot raw')  | 0.00 (0.08) | 0.23 (0.15) | 0.16 (0.13) |
| ('oracle box (pancreas∪tumor)', 'short_p2 cos diff') | 0.00 (0.08) | 0.03 (0.15) | 0.02 (0.13) |
| ('oracle box (pancreas∪tumor)', 'short_p2 cos raw')  | 0.07 (0.08) | 0.09 (0.15) | 0.08 (0.13) |
| ('oracle box (pancreas∪tumor)', 'short_p2 dot diff') | 0.00 (0.08) | 0.11 (0.15) | 0.08 (0.13) |
| ('oracle box (pancreas∪tumor)', 'short_p2 dot raw')  | 0.00 (0.08) | 0.20 (0.15) | 0.14 (0.13) |
| ('oracle box +20 mm', 'short_p0 cos diff')           | 0.13 (0.04) | 0.14 (0.06) | 0.14 (0.05) |
| ('oracle box +20 mm', 'short_p0 cos raw')            | 0.07 (0.04) | 0.06 (0.06) | 0.06 (0.05) |
| ('oracle box +20 mm', 'short_p0 dot diff')           | 0.13 (0.04) | 0.17 (0.06) | 0.16 (0.05) |
| ('oracle box +20 mm', 'short_p0 dot raw')            | 0.07 (0.04) | 0.14 (0.06) | 0.12 (0.05) |
| ('oracle box +20 mm', 'short_p1 cos diff')           | 0.00 (0.04) | 0.11 (0.06) | 0.08 (0.05) |
| ('oracle box +20 mm', 'short_p1 cos raw')            | 0.07 (0.04) | 0.06 (0.06) | 0.06 (0.05) |
| ('oracle box +20 mm', 'short_p1 dot diff')           | 0.00 (0.04) | 0.09 (0.06) | 0.06 (0.05) |
| ('oracle box +20 mm', 'short_p1 dot raw')            | 0.00 (0.04) | 0.11 (0.06) | 0.08 (0.05) |
| ('oracle box +20 mm', 'short_p2 cos diff')           | 0.00 (0.04) | 0.03 (0.06) | 0.02 (0.05) |
| ('oracle box +20 mm', 'short_p2 cos raw')            | 0.00 (0.04) | 0.06 (0.06) | 0.04 (0.05) |
| ('oracle box +20 mm', 'short_p2 dot diff')           | 0.00 (0.04) | 0.11 (0.06) | 0.08 (0.05) |
| ('oracle box +20 mm', 'short_p2 dot raw')            | 0.00 (0.04) | 0.14 (0.06) | 0.10 (0.05) |
| ('whole-volume', 'short_p0 cos diff')                | 0.07 (0.00) | 0.11 (0.01) | 0.10 (0.01) |
| ('whole-volume', 'short_p0 cos raw')                 | 0.07 (0.00) | 0.06 (0.01) | 0.06 (0.01) |
| ('whole-volume', 'short_p0 dot diff')                | 0.13 (0.00) | 0.17 (0.01) | 0.16 (0.01) |
| ('whole-volume', 'short_p0 dot raw')                 | 0.07 (0.00) | 0.11 (0.01) | 0.10 (0.01) |
| ('whole-volume', 'short_p1 cos diff')                | 0.00 (0.00) | 0.09 (0.01) | 0.06 (0.01) |
| ('whole-volume', 'short_p1 cos raw')                 | 0.07 (0.00) | 0.03 (0.01) | 0.04 (0.01) |
| ('whole-volume', 'short_p1 dot diff')                | 0.00 (0.00) | 0.06 (0.01) | 0.04 (0.01) |
| ('whole-volume', 'short_p1 dot raw')                 | 0.00 (0.00) | 0.11 (0.01) | 0.08 (0.01) |
| ('whole-volume', 'short_p2 cos diff')                | 0.00 (0.00) | 0.03 (0.01) | 0.02 (0.01) |
| ('whole-volume', 'short_p2 cos raw')                 | 0.00 (0.00) | 0.00 (0.01) | 0.00 (0.01) |
| ('whole-volume', 'short_p2 dot diff')                | 0.00 (0.00) | 0.09 (0.01) | 0.06 (0.01) |
| ('whole-volume', 'short_p2 dot raw')                 | 0.00 (0.00) | 0.06 (0.01) | 0.04 (0.01) |

## Top-1 / Top-3, majority-tumor hit (scans with a ≥50%-tumor cell only)

|                                                               | <20mm       | >=20mm      | All         |
|:--------------------------------------------------------------|:------------|:------------|:------------|
| ('oracle box (pancreas∪tumor)', 'pancreas_prior(oracle) - -') | 0.20 (0.04) | 0.55 (0.05) | 0.43 (0.05) |
| ('oracle box (pancreas∪tumor)', 'report_ens cos diff')        | 0.00 (0.04) | 0.10 (0.05) | 0.07 (0.05) |
| ('oracle box (pancreas∪tumor)', 'report_ens cos raw')         | 0.00 (0.04) | 0.07 (0.05) | 0.05 (0.05) |
| ('oracle box (pancreas∪tumor)', 'report_ens dot diff')        | 0.00 (0.04) | 0.14 (0.05) | 0.09 (0.05) |
| ('oracle box (pancreas∪tumor)', 'report_ens dot raw')         | 0.00 (0.04) | 0.10 (0.05) | 0.07 (0.05) |
| ('oracle box (pancreas∪tumor)', 'short_ens cos diff')         | 0.07 (0.04) | 0.07 (0.05) | 0.07 (0.05) |
| ('oracle box (pancreas∪tumor)', 'short_ens cos raw')          | 0.00 (0.04) | 0.07 (0.05) | 0.05 (0.05) |
| ('oracle box (pancreas∪tumor)', 'short_ens dot diff')         | 0.00 (0.04) | 0.10 (0.05) | 0.07 (0.05) |
| ('oracle box (pancreas∪tumor)', 'short_ens dot raw')          | 0.00 (0.04) | 0.07 (0.05) | 0.05 (0.05) |
| ('oracle box +20 mm', 'pancreas_prior(oracle) - -')           | 0.20 (0.02) | 0.55 (0.02) | 0.43 (0.02) |
| ('oracle box +20 mm', 'report_ens cos diff')                  | 0.00 (0.02) | 0.07 (0.02) | 0.05 (0.02) |
| ('oracle box +20 mm', 'report_ens cos raw')                   | 0.00 (0.02) | 0.03 (0.02) | 0.02 (0.02) |
| ('oracle box +20 mm', 'report_ens dot diff')                  | 0.00 (0.02) | 0.07 (0.02) | 0.05 (0.02) |
| ('oracle box +20 mm', 'report_ens dot raw')                   | 0.00 (0.02) | 0.07 (0.02) | 0.05 (0.02) |
| ('oracle box +20 mm', 'short_ens cos diff')                   | 0.07 (0.02) | 0.03 (0.02) | 0.05 (0.02) |
| ('oracle box +20 mm', 'short_ens cos raw')                    | 0.00 (0.02) | 0.00 (0.02) | 0.00 (0.02) |
| ('oracle box +20 mm', 'short_ens dot diff')                   | 0.00 (0.02) | 0.03 (0.02) | 0.02 (0.02) |
| ('oracle box +20 mm', 'short_ens dot raw')                    | 0.00 (0.02) | 0.03 (0.02) | 0.02 (0.02) |
| ('whole-volume', 'pancreas_prior(oracle) - -')                | 0.20 (0.00) | 0.55 (0.00) | 0.43 (0.00) |
| ('whole-volume', 'report_ens cos diff')                       | 0.00 (0.00) | 0.03 (0.00) | 0.02 (0.00) |
| ('whole-volume', 'report_ens cos raw')                        | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) |
| ('whole-volume', 'report_ens dot diff')                       | 0.00 (0.00) | 0.07 (0.00) | 0.05 (0.00) |
| ('whole-volume', 'report_ens dot raw')                        | 0.00 (0.00) | 0.07 (0.00) | 0.05 (0.00) |
| ('whole-volume', 'short_ens cos diff')                        | 0.07 (0.00) | 0.03 (0.00) | 0.05 (0.00) |
| ('whole-volume', 'short_ens cos raw')                         | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) |
| ('whole-volume', 'short_ens dot diff')                        | 0.00 (0.00) | 0.03 (0.00) | 0.02 (0.00) |
| ('whole-volume', 'short_ens dot raw')                         | 0.00 (0.00) | 0.03 (0.00) | 0.02 (0.00) |

|                                                               | <20mm       | >=20mm      | All         |
|:--------------------------------------------------------------|:------------|:------------|:------------|
| ('oracle box (pancreas∪tumor)', 'pancreas_prior(oracle) - -') | 0.60 (0.13) | 0.93 (0.15) | 0.82 (0.15) |
| ('oracle box (pancreas∪tumor)', 'report_ens cos diff')        | 0.07 (0.13) | 0.21 (0.15) | 0.16 (0.15) |
| ('oracle box (pancreas∪tumor)', 'report_ens cos raw')         | 0.00 (0.13) | 0.17 (0.15) | 0.11 (0.15) |
| ('oracle box (pancreas∪tumor)', 'report_ens dot diff')        | 0.13 (0.13) | 0.31 (0.15) | 0.25 (0.15) |
| ('oracle box (pancreas∪tumor)', 'report_ens dot raw')         | 0.00 (0.13) | 0.21 (0.15) | 0.14 (0.15) |
| ('oracle box (pancreas∪tumor)', 'short_ens cos diff')         | 0.07 (0.13) | 0.17 (0.15) | 0.14 (0.15) |
| ('oracle box (pancreas∪tumor)', 'short_ens cos raw')          | 0.07 (0.13) | 0.28 (0.15) | 0.20 (0.15) |
| ('oracle box (pancreas∪tumor)', 'short_ens dot diff')         | 0.07 (0.13) | 0.28 (0.15) | 0.20 (0.15) |
| ('oracle box (pancreas∪tumor)', 'short_ens dot raw')          | 0.00 (0.13) | 0.34 (0.15) | 0.23 (0.15) |
| ('oracle box +20 mm', 'pancreas_prior(oracle) - -')           | 0.60 (0.06) | 0.93 (0.06) | 0.82 (0.06) |
| ('oracle box +20 mm', 'report_ens cos diff')                  | 0.07 (0.06) | 0.10 (0.06) | 0.09 (0.06) |
| ('oracle box +20 mm', 'report_ens cos raw')                   | 0.00 (0.06) | 0.07 (0.06) | 0.05 (0.06) |
| ('oracle box +20 mm', 'report_ens dot diff')                  | 0.13 (0.06) | 0.24 (0.06) | 0.20 (0.06) |
| ('oracle box +20 mm', 'report_ens dot raw')                   | 0.00 (0.06) | 0.07 (0.06) | 0.05 (0.06) |
| ('oracle box +20 mm', 'short_ens cos diff')                   | 0.07 (0.06) | 0.14 (0.06) | 0.11 (0.06) |
| ('oracle box +20 mm', 'short_ens cos raw')                    | 0.00 (0.06) | 0.14 (0.06) | 0.09 (0.06) |
| ('oracle box +20 mm', 'short_ens dot diff')                   | 0.07 (0.06) | 0.21 (0.06) | 0.16 (0.06) |
| ('oracle box +20 mm', 'short_ens dot raw')                    | 0.00 (0.06) | 0.21 (0.06) | 0.14 (0.06) |
| ('whole-volume', 'pancreas_prior(oracle) - -')                | 0.60 (0.01) | 0.93 (0.01) | 0.82 (0.01) |
| ('whole-volume', 'report_ens cos diff')                       | 0.00 (0.01) | 0.10 (0.01) | 0.07 (0.01) |
| ('whole-volume', 'report_ens cos raw')                        | 0.00 (0.01) | 0.03 (0.01) | 0.02 (0.01) |
| ('whole-volume', 'report_ens dot diff')                       | 0.07 (0.01) | 0.21 (0.01) | 0.16 (0.01) |
| ('whole-volume', 'report_ens dot raw')                        | 0.00 (0.01) | 0.07 (0.01) | 0.05 (0.01) |
| ('whole-volume', 'short_ens cos diff')                        | 0.07 (0.01) | 0.10 (0.01) | 0.09 (0.01) |
| ('whole-volume', 'short_ens cos raw')                         | 0.00 (0.01) | 0.10 (0.01) | 0.07 (0.01) |
| ('whole-volume', 'short_ens dot diff')                        | 0.07 (0.01) | 0.21 (0.01) | 0.16 (0.01) |
| ('whole-volume', 'short_ens dot raw')                         | 0.00 (0.01) | 0.17 (0.01) | 0.11 (0.01) |

## Sensitivity: naive block footprint [s·j, s·(j+1)), Top-1 / Top-3 (any-overlap)

|                                                               | <20mm       | >=20mm      | All         |
|:--------------------------------------------------------------|:------------|:------------|:------------|
| ('oracle box (pancreas∪tumor)', 'pancreas_prior(oracle) - -') | 0.53 (0.10) | 0.66 (0.15) | 0.62 (0.13) |
| ('oracle box (pancreas∪tumor)', 'report_ens cos diff')        | 0.07 (0.10) | 0.26 (0.15) | 0.20 (0.13) |
| ('oracle box (pancreas∪tumor)', 'report_ens cos raw')         | 0.13 (0.10) | 0.11 (0.15) | 0.12 (0.13) |
| ('oracle box (pancreas∪tumor)', 'report_ens dot diff')        | 0.13 (0.10) | 0.20 (0.15) | 0.18 (0.13) |
| ('oracle box (pancreas∪tumor)', 'report_ens dot raw')         | 0.13 (0.10) | 0.14 (0.15) | 0.14 (0.13) |
| ('oracle box (pancreas∪tumor)', 'short_ens cos diff')         | 0.07 (0.10) | 0.23 (0.15) | 0.18 (0.13) |
| ('oracle box (pancreas∪tumor)', 'short_ens cos raw')          | 0.20 (0.10) | 0.23 (0.15) | 0.22 (0.13) |
| ('oracle box (pancreas∪tumor)', 'short_ens dot diff')         | 0.20 (0.10) | 0.31 (0.15) | 0.28 (0.13) |
| ('oracle box (pancreas∪tumor)', 'short_ens dot raw')          | 0.13 (0.10) | 0.20 (0.15) | 0.18 (0.13) |
| ('oracle box +20 mm', 'pancreas_prior(oracle) - -')           | 0.53 (0.04) | 0.66 (0.07) | 0.62 (0.06) |
| ('oracle box +20 mm', 'report_ens cos diff')                  | 0.07 (0.04) | 0.23 (0.07) | 0.18 (0.06) |
| ('oracle box +20 mm', 'report_ens cos raw')                   | 0.00 (0.04) | 0.11 (0.07) | 0.08 (0.06) |
| ('oracle box +20 mm', 'report_ens dot diff')                  | 0.13 (0.04) | 0.20 (0.07) | 0.18 (0.06) |
| ('oracle box +20 mm', 'report_ens dot raw')                   | 0.07 (0.04) | 0.06 (0.07) | 0.06 (0.06) |
| ('oracle box +20 mm', 'short_ens cos diff')                   | 0.00 (0.04) | 0.20 (0.07) | 0.14 (0.06) |
| ('oracle box +20 mm', 'short_ens cos raw')                    | 0.13 (0.04) | 0.11 (0.07) | 0.12 (0.06) |
| ('oracle box +20 mm', 'short_ens dot diff')                   | 0.07 (0.04) | 0.20 (0.07) | 0.16 (0.06) |
| ('oracle box +20 mm', 'short_ens dot raw')                    | 0.07 (0.04) | 0.17 (0.07) | 0.14 (0.06) |
| ('whole-volume', 'pancreas_prior(oracle) - -')                | 0.53 (0.00) | 0.66 (0.01) | 0.62 (0.01) |
| ('whole-volume', 'report_ens cos diff')                       | 0.07 (0.00) | 0.17 (0.01) | 0.14 (0.01) |
| ('whole-volume', 'report_ens cos raw')                        | 0.00 (0.00) | 0.06 (0.01) | 0.04 (0.01) |
| ('whole-volume', 'report_ens dot diff')                       | 0.13 (0.00) | 0.14 (0.01) | 0.14 (0.01) |
| ('whole-volume', 'report_ens dot raw')                        | 0.07 (0.00) | 0.03 (0.01) | 0.04 (0.01) |
| ('whole-volume', 'short_ens cos diff')                        | 0.00 (0.00) | 0.11 (0.01) | 0.08 (0.01) |
| ('whole-volume', 'short_ens cos raw')                         | 0.13 (0.00) | 0.03 (0.01) | 0.06 (0.01) |
| ('whole-volume', 'short_ens dot diff')                        | 0.07 (0.00) | 0.20 (0.01) | 0.16 (0.01) |
| ('whole-volume', 'short_ens dot raw')                         | 0.00 (0.00) | 0.11 (0.01) | 0.08 (0.01) |

|                                                               | <20mm       | >=20mm      | All         |
|:--------------------------------------------------------------|:------------|:------------|:------------|
| ('oracle box (pancreas∪tumor)', 'pancreas_prior(oracle) - -') | 0.87 (0.27) | 0.94 (0.37) | 0.92 (0.34) |
| ('oracle box (pancreas∪tumor)', 'report_ens cos diff')        | 0.33 (0.27) | 0.43 (0.37) | 0.40 (0.34) |
| ('oracle box (pancreas∪tumor)', 'report_ens cos raw')         | 0.27 (0.27) | 0.43 (0.37) | 0.38 (0.34) |
| ('oracle box (pancreas∪tumor)', 'report_ens dot diff')        | 0.40 (0.27) | 0.54 (0.37) | 0.50 (0.34) |
| ('oracle box (pancreas∪tumor)', 'report_ens dot raw')         | 0.27 (0.27) | 0.46 (0.37) | 0.40 (0.34) |
| ('oracle box (pancreas∪tumor)', 'short_ens cos diff')         | 0.27 (0.27) | 0.43 (0.37) | 0.38 (0.34) |
| ('oracle box (pancreas∪tumor)', 'short_ens cos raw')          | 0.27 (0.27) | 0.46 (0.37) | 0.40 (0.34) |
| ('oracle box (pancreas∪tumor)', 'short_ens dot diff')         | 0.33 (0.27) | 0.43 (0.37) | 0.40 (0.34) |
| ('oracle box (pancreas∪tumor)', 'short_ens dot raw')          | 0.13 (0.27) | 0.40 (0.37) | 0.32 (0.34) |
| ('oracle box +20 mm', 'pancreas_prior(oracle) - -')           | 0.87 (0.12) | 0.94 (0.20) | 0.92 (0.17) |
| ('oracle box +20 mm', 'report_ens cos diff')                  | 0.20 (0.12) | 0.40 (0.20) | 0.34 (0.17) |
| ('oracle box +20 mm', 'report_ens cos raw')                   | 0.13 (0.12) | 0.14 (0.20) | 0.14 (0.17) |
| ('oracle box +20 mm', 'report_ens dot diff')                  | 0.20 (0.12) | 0.46 (0.20) | 0.38 (0.17) |
| ('oracle box +20 mm', 'report_ens dot raw')                   | 0.13 (0.12) | 0.20 (0.20) | 0.18 (0.17) |
| ('oracle box +20 mm', 'short_ens cos diff')                   | 0.13 (0.12) | 0.34 (0.20) | 0.28 (0.17) |
| ('oracle box +20 mm', 'short_ens cos raw')                    | 0.13 (0.12) | 0.34 (0.20) | 0.28 (0.17) |
| ('oracle box +20 mm', 'short_ens dot diff')                   | 0.13 (0.12) | 0.31 (0.20) | 0.26 (0.17) |
| ('oracle box +20 mm', 'short_ens dot raw')                    | 0.07 (0.12) | 0.31 (0.20) | 0.24 (0.17) |
| ('whole-volume', 'pancreas_prior(oracle) - -')                | 0.87 (0.01) | 0.94 (0.02) | 0.92 (0.02) |
| ('whole-volume', 'report_ens cos diff')                       | 0.13 (0.01) | 0.26 (0.02) | 0.22 (0.02) |
| ('whole-volume', 'report_ens cos raw')                        | 0.07 (0.01) | 0.06 (0.02) | 0.06 (0.02) |
| ('whole-volume', 'report_ens dot diff')                       | 0.20 (0.01) | 0.34 (0.02) | 0.30 (0.02) |
| ('whole-volume', 'report_ens dot raw')                        | 0.07 (0.01) | 0.14 (0.02) | 0.12 (0.02) |
| ('whole-volume', 'short_ens cos diff')                        | 0.07 (0.01) | 0.31 (0.02) | 0.24 (0.02) |
| ('whole-volume', 'short_ens cos raw')                         | 0.13 (0.01) | 0.23 (0.02) | 0.20 (0.02) |
| ('whole-volume', 'short_ens dot diff')                        | 0.13 (0.01) | 0.29 (0.02) | 0.24 (0.02) |
| ('whole-volume', 'short_ens dot raw')                         | 0.07 (0.01) | 0.26 (0.02) | 0.20 (0.02) |

Full table with n, hits, margin and Poisson-binomial p for every variant: `summary_table.csv`.
