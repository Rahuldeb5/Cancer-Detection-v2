# 303 vs 503 vs report-filtered students (seed 0)

Image-only, 318 lesion scans (`pancreas_lesion_all`) and 200 healthy scans (`pancreas_healthy200`). 95% CIs and p-values: 10,000 paired bootstrap resamples, seed 42, not corrected for multiple comparisons.

## Gate

```
503-neg-only (803): FAIL
  specificity: clean 70.5%, FP/healthy 0.385 -> FAIL
  detection vs 303: +11.6 points, p=0.0000 -> pass
  detection vs 503 at matched FP: +6.3 points, p=0.2728 -> pass
503-neg+pos (903): PASS
  specificity: clean 82.0%, FP/healthy 0.200 -> pass
  detection vs 303: +6.6 points, p=0.0024 -> pass
  detection vs 503 at matched FP: +6.0 points, p=0.0826 -> pass
903 vs 803: matched-FP detection -0.3 points, p=0.8510; 10-20 mm regression: ['detection rate, 10-20 mm (n=95)'] -> 903 is not better
supplementary, matched-FP detection interpolated (not in the gate): 503 - 303 -0.3, p=0.9334; 803 - 303 +3.8, p=0.2616; 803 - 503 +4.1, p=0.1100; 903 - 303 +3.5, p=0.1788; 903 - 503 +3.8, p=0.0810; 903 - 803 -0.3, p=0.8674
```

## Reading

- **903 passes the gate, 803 fails it** (clean rate 70.5%, FP/healthy 0.385).
- **903's pass is narrow.** FP/healthy is 40/200 = 0.200, exactly the limit: one more false positive would fail it. The CI is [0.140, 0.265].
- **The matched-FP criterion is met by the point estimate only.** 903 - 503 is +6.0 points, p = 0.083 (+3.8, p = 0.081 when interpolated, because 503's highest threshold lands at 0.125 FP/healthy, not 0.160).
- **903 does not keep all of 503's sensitivity.** It has about half of the gain over 303 (+6.6 of +12.3 points) and detects 5.7 points fewer lesion scans than 503 (p < 0.001).
- **Not shown to beat 303 at equal FP:** +3.5 points, p = 0.20. Part of the gain at the default threshold may be a shifted operating point.
- **903 is not better than 803:** equal at matched FP (-0.3 points), and at the default threshold it detects fewer 10-20 mm lesions (-6.3 points, CI [-12.2, -1.0]); Dice there is unchanged.
- **Limits:** one training seed (the CIs do not cover training variation); the test set was already used to choose 503; p-values are uncorrected; 903 also differs from 803 in pool size (576 vs 997 Merlin scans) and real repeats (x3 vs x5), so 903 vs 803 is not the A/B filter alone; Merlin was never checked for duplicates against AbdomenAtlas.

## Metrics

| metric | 303 | 503 | 503-neg-only (803) | 503-neg+pos (903) |
| --- | --- | --- | --- | --- |
| healthy clean rate | 84.5% [79.5%, 89.5%] | 61.5% [54.5%, 68.0%] | 70.5% [64.0%, 77.0%] | 82.0% [76.5%, 87.0%] |
| FP / healthy scan | 0.160 [0.110, 0.215] | 0.465 [0.375, 0.560] | 0.385 [0.290, 0.485] | 0.200 [0.140, 0.265] |
| FP / lesion scan | 0.280 [0.220, 0.343] | 0.513 [0.434, 0.594] | 0.412 [0.340, 0.487] | 0.292 [0.233, 0.355] |
| lesion-scan detection rate | 50.3% [45.0%, 55.7%] | 62.6% [57.2%, 67.9%] | 61.9% [56.6%, 67.3%] | 56.9% [51.6%, 62.6%] |
| lesion-level sensitivity | 44.3% [39.2%, 49.5%] | 56.5% [51.5%, 61.8%] | 55.7% [50.6%, 61.1%] | 50.7% [45.4%, 56.3%] |
| mean Dice | 0.196 [0.166, 0.227] | 0.234 [0.204, 0.265] | 0.230 [0.200, 0.260] | 0.215 [0.186, 0.246] |
| detection rate, <10 mm (n=15) | 13.3% [0.0%, 33.3%] | 6.7% [0.0%, 22.2%] | 13.3% [0.0%, 33.3%] | 13.3% [0.0%, 33.3%] |
| mean Dice, <10 mm (n=15) | 0.011 [0.000, 0.029] | 0.013 [0.000, 0.045] | 0.022 [0.000, 0.066] | 0.008 [0.000, 0.025] |
| detection rate, 10-20 mm (n=95) | 30.5% [21.5%, 39.8%] | 44.2% [34.1%, 54.5%] | 44.2% [34.3%, 54.4%] | 37.9% [28.2%, 48.1%] |
| mean Dice, 10-20 mm (n=95) | 0.108 [0.067, 0.155] | 0.155 [0.108, 0.205] | 0.152 [0.107, 0.201] | 0.149 [0.103, 0.201] |
| detection rate, 20-40 mm (n=160) | 60.0% [52.5%, 67.7%] | 73.1% [66.0%, 79.9%] | 72.5% [65.4%, 79.5%] | 68.1% [60.7%, 75.2%] |
| mean Dice, 20-40 mm (n=160) | 0.267 [0.221, 0.315] | 0.304 [0.258, 0.351] | 0.307 [0.263, 0.352] | 0.276 [0.232, 0.323] |
| detection rate, >=40 mm (n=48) | 68.8% [55.6%, 81.6%] | 81.2% [69.6%, 91.7%] | 77.1% [64.8%, 88.1%] | 70.8% [57.8%, 83.3%] |
| mean Dice, >=40 mm (n=48) | 0.188 [0.119, 0.263] | 0.227 [0.158, 0.300] | 0.190 [0.127, 0.257] | 0.208 [0.140, 0.280] |
| detection rate at 303's FP/healthy | 50.3% [45.0%, 55.7%] | 47.8% [42.5%, 56.3%] | 54.1% [44.0%, 60.4%] | 53.8% [46.9%, 61.0%] |
| lesion-level sensitivity at 303's FP/healthy | 44.3% [39.2%, 49.5%] | 42.1% [37.3%, 50.3%] | 47.7% [38.4%, 54.0%] | 47.5% [40.6%, 54.8%] |
| detection rate at 303's FP/healthy, interpolated | 50.3% [45.0%, 55.7%] | 50.0% [41.1%, 56.8%] | 54.1% [45.4%, 60.7%] | 53.8% [47.2%, 61.0%] |
| lesion-level sensitivity at 303's FP/healthy, interpolated | 44.3% [39.2%, 49.5%] | 44.2% [36.0%, 50.9%] | 47.7% [39.6%, 54.2%] | 47.5% [41.0%, 54.9%] |

Thresholds for matched FP: 303 argmax; 503 P >= 1.000, FP/healthy 0.125; 503-neg-only (803) P >= 0.988, FP/healthy 0.160; 503-neg+pos (903) P >= 0.878, FP/healthy 0.160

## Paired differences

Rates in percentage points.

| metric | 503 - 303 | 803 - 303 | 803 - 503 | 903 - 303 | 903 - 503 | 903 - 803 |
| --- | --- | --- | --- | --- | --- | --- |
| healthy clean rate | -23.0 [-30.0, -16.0], p<0.001 | -14.0 [-20.0, -8.0], p<0.001 | +9.0 [+3.0, +15.0], p=0.003 | -2.5 [-8.5, +3.5], p=0.466 | +20.5 [+14.5, +26.5], p<0.001 | +11.5 [+6.0, +17.0], p<0.001 |
| FP / healthy scan | +0.305 [+0.220, +0.395], p<0.001 | +0.225 [+0.140, +0.315], p<0.001 | -0.080 [-0.160, -0.005], p=0.047 | +0.040 [-0.030, +0.110], p=0.285 | -0.265 [-0.345, -0.190], p<0.001 | -0.185 [-0.270, -0.105], p<0.001 |
| FP / lesion scan | +0.233 [+0.160, +0.311], p<0.001 | +0.132 [+0.066, +0.198], p<0.001 | -0.101 [-0.167, -0.035], p=0.003 | +0.013 [-0.050, +0.075], p=0.745 | -0.220 [-0.289, -0.154], p<0.001 | -0.119 [-0.173, -0.066], p<0.001 |
| lesion-scan detection rate | +12.3 [+8.2, +16.7], p<0.001 | +11.6 [+7.2, +16.0], p<0.001 | -0.6 [-4.1, +2.8], p=0.781 | +6.6 [+2.5, +10.7], p=0.002 | -5.7 [-8.8, -2.5], p<0.001 | -5.0 [-8.2, -1.9], p=0.001 |
| lesion-level sensitivity | +12.3 [+8.5, +16.2], p<0.001 | +11.5 [+7.6, +15.4], p<0.001 | -0.8 [-3.9, +2.2], p=0.656 | +6.4 [+2.6, +10.3], p=0.001 | -5.9 [-8.9, -3.0], p<0.001 | -5.1 [-8.2, -2.1], p=0.001 |
| mean Dice | +0.039 [+0.023, +0.055], p<0.001 | +0.034 [+0.019, +0.050], p<0.001 | -0.005 [-0.015, +0.006], p=0.410 | +0.020 [+0.005, +0.036], p=0.010 | -0.019 [-0.030, -0.007], p=0.002 | -0.014 [-0.025, -0.003], p=0.010 |
| detection rate, <10 mm (n=15) | -6.7 [-22.2, +0.0], p=0.743 | +0.0 [+0.0, +0.0], p=1.000 | +6.7 [+0.0, +22.2], p=0.743 | +0.0 [+0.0, +0.0], p=1.000 | +6.7 [+0.0, +22.2], p=0.743 | +0.0 [+0.0, +0.0], p=1.000 |
| mean Dice, <10 mm (n=15) | +0.002 [-0.017, +0.024], p=0.939 | +0.011 [-0.007, +0.042], p=0.718 | +0.009 [+0.000, +0.022], p=0.265 | -0.003 [-0.016, +0.005], p=0.804 | -0.005 [-0.020, +0.003], p=0.718 | -0.014 [-0.041, +0.000], p=0.265 |
| detection rate, 10-20 mm (n=95) | +13.7 [+6.5, +21.6], p<0.001 | +13.7 [+5.2, +22.6], p=0.002 | +0.0 [-6.7, +6.5], p=1.000 | +7.4 [+0.0, +14.9], p=0.054 | -6.3 [-12.4, -1.0], p=0.033 | -6.3 [-12.2, -1.0], p=0.038 |
| mean Dice, 10-20 mm (n=95) | +0.046 [+0.013, +0.083], p=0.006 | +0.043 [+0.013, +0.076], p=0.002 | -0.003 [-0.027, +0.020], p=0.804 | +0.041 [+0.009, +0.076], p=0.012 | -0.005 [-0.032, +0.023], p=0.699 | -0.002 [-0.024, +0.017], p=0.851 |
| detection rate, 20-40 mm (n=160) | +13.1 [+6.8, +19.7], p<0.001 | +12.5 [+6.5, +18.7], p<0.001 | -0.6 [-5.4, +4.1], p=0.878 | +8.1 [+1.3, +15.0], p=0.018 | -5.0 [-9.4, -1.2], p=0.020 | -4.4 [-9.2, +0.0], p=0.086 |
| mean Dice, 20-40 mm (n=160) | +0.037 [+0.016, +0.060], p<0.001 | +0.040 [+0.018, +0.064], p<0.001 | +0.003 [-0.011, +0.017], p=0.673 | +0.009 [-0.012, +0.031], p=0.386 | -0.028 [-0.043, -0.013], p<0.001 | -0.031 [-0.046, -0.016], p<0.001 |
| detection rate, >=40 mm (n=48) | +12.5 [+4.1, +22.7], p=0.005 | +8.3 [+0.0, +18.6], p=0.129 | -4.2 [-14.5, +5.6], p=0.534 | +2.1 [-7.1, +11.5], p=0.831 | -10.4 [-20.0, -2.4], p=0.011 | -6.2 [-14.3, +0.0], p=0.100 |
| mean Dice, >=40 mm (n=48) | +0.039 [+0.010, +0.071], p=0.006 | +0.002 [-0.024, +0.028], p=0.884 | -0.037 [-0.062, -0.019], p<0.001 | +0.020 [-0.010, +0.054], p=0.223 | -0.019 [-0.039, -0.001], p=0.040 | +0.018 [-0.009, +0.050], p=0.220 |
| detection rate at 303's FP/healthy | -2.5 [-6.3, +4.7], p=0.597 | +3.8 [-5.3, +9.1], p=0.402 | +6.3 [-2.5, +9.7], p=0.273 | +3.5 [-2.5, +9.7], p=0.204 | +6.0 [-0.6, +10.4], p=0.083 | -0.3 [-4.1, +7.5], p=0.851 |
| lesion-level sensitivity at 303's FP/healthy | -2.1 [-5.3, +4.7], p=0.659 | +3.5 [-4.9, +8.3], p=0.400 | +5.6 [-2.6, +8.9], p=0.295 | +3.2 [-2.4, +9.3], p=0.237 | +5.3 [-1.0, +9.7], p=0.097 | -0.3 [-3.9, +6.7], p=0.822 |
| detection rate at 303's FP/healthy, interpolated | -0.3 [-8.8, +5.1], p=0.933 | +3.8 [-3.9, +9.1], p=0.262 | +4.1 [-1.0, +9.3], p=0.110 | +3.5 [-2.2, +9.7], p=0.179 | +3.8 [-0.5, +10.5], p=0.081 | -0.3 [-4.2, +5.9], p=0.867 |
| lesion-level sensitivity at 303's FP/healthy, interpolated | -0.1 [-7.7, +5.1], p=0.998 | +3.5 [-3.6, +8.4], p=0.247 | +3.6 [-1.2, +8.4], p=0.134 | +3.2 [-2.1, +9.4], p=0.187 | +3.3 [-0.8, +9.3], p=0.096 | -0.3 [-3.8, +5.3], p=0.832 |

The test set has no solid/cystic label, so that split is not reported.
