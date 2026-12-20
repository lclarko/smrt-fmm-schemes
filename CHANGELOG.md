# Changelog

## 1.1.0

- Added [75 schedules for 68 catalogue formats](RESULTS.md), including 47 additional formats and 21 further reductions on version 1.0.0. The total saving against the strongest checked prior prices is 430 additions.
- Added a [separate 3×3×14 construction](supplement.json) by repeating Joshua Stapleton’s 3×3×7 schedule.
- Extended the offline checker, deterministic builder and comparison tool to cover both batches and the supplement. Preserved the original 28 JSON files and [recipes](recipes.json) byte for byte.

## 1.0.0

- Added [28 ternary schedules for 27 formats](RESULTS.md), including two 86-product decompositions for 2×6×9 at 280 additions each.
- Included source identities and recipes that reconstruct the exact JSON files from 30 catalogue inputs.
- Added independent checks of the arithmetic and cost, plus comparisons of the ordered factors under the [specified rational transformations](METHODS.md#compare-the-decompositions).
