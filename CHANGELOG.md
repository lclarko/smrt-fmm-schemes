# Changelog

## Unreleased

- Added [22 shorter flip-graph paths](paths/RESULTS.md) across 13 formats and an [offline replay tool](paths/). These paths are counted separately from the schedule catalogue.
- Added [47 ternary schedules](RESULTS.md#batch-14) at the [ZT ranks in `dcb01b2`](https://github.com/dronperminov/FastMatrixMultiplication/blob/dcb01b29ebd4f0c7bbf77005dd2ff9579f5f124f/docs/ranks.md). Of these, 25 save 80 additions in total and 22 supply counts missing from the table.
- Reached **1,462 additions at 336 products** for [8×8×8](schemes/1.4/8x8x8_m336_cr1462_cn8686_ZT_reduced.json) and 10,072 at 2,352 products for [16×16×16](schemes/1.4/16x16x16_m2352_cr10072_cn126948_ZT_reduced.json).
- Extended the offline verifier, [reconstruction recipes](recipes-1.4.json) and same-rank comparisons. All earlier schedules and recipes are unchanged.
- Reduced [8×8×8](schemes/1.3/8x8x8_m343_cr1256_cn7258_ZT_reduced.json) from 1,272 to 1,256 additions at 343 products (323 + 327 + 606). The [recipe](recipes-1.3.json) rebuilds it from the 4×4×4 schedule in 1.2.0. The [previous 8×8×8 file](schemes/1.1/8x8x8_m343_cr1272_cn7230_ZT_reduced.json) remains available.
- Added a [worked six-term graft](examples/4x4x4-six-term-graft/) with a 156-addition schedule for 4×4×4, deterministic reconstruction and a rational inequivalence test. The [examples](examples/) are excluded from the release totals.
- Added a [proof and checker](certificates/4x4x4_m49_cr155_cn458_ZT/) showing that 155 additions are optimal for the three fixed maps of the 49-product 4×4×4 schedule.

## 1.2.0

- Added [45 schedules](RESULTS.md#version-120) at unchanged product counts. The 13 new formats save 15 additions and the 32 improvements on version 1.1.0 save 129.
- Included a 49-product [4×4×4 schedule](schemes/1.2/4x4x4_m49_cr155_cn458_ZT_reduced.json) with 155 additions, split 40 + 41 + 74.
- Added [deterministic recipes](recipes-1.2.json) and extended verification, reconstruction and comparison. Preserved every earlier schedule, recipe and the separate supplement byte for byte.

## 1.1.0

- Added [75 schedules for 68 catalogue formats](RESULTS.md), including 47 additional formats and 21 further reductions on version 1.0.0. The total saving against the strongest checked prior prices is 430 additions.
- Added a [separate 3×3×14 construction](supplement.json) by repeating Joshua Stapleton’s 3×3×7 schedule.
- Extended the offline checker, deterministic builder and comparison tool to cover both batches and the supplement. Preserved the original 28 JSON files and [recipes](recipes.json) byte for byte.

## 1.0.0

- Added [28 ternary schedules for 27 formats](RESULTS.md), including two 86-product decompositions for 2×6×9 at 280 additions each.
- Included source identities and recipes that reconstruct the exact JSON files from 30 catalogue inputs.
- Added independent checks of the arithmetic and cost, plus comparisons of the ordered factors under the [specified rational transformations](METHODS.md#compare-the-decompositions).
