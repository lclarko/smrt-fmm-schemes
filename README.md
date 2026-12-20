# SMRT fast matrix multiplication schemes

I use the Scheme Morphology Research Toolkit (SMRT) to construct and improve fast matrix multiplication schemes. Version 1.1.0 adds **75 schedules for 68 formats** at unchanged product counts. Compared with the best prior circuits I checked, these save **430 additions**. The 47 formats absent from [my first submission](https://github.com/dronperminov/FastMatrixMultiplication/issues/33) save 253, and 21 further reductions on that submission save 177.

**[Browse the results](RESULTS.md)** · [New JSON files](schemes/1.1/) · [Construction and comparison](METHODS.md) · [Sources and credits](SOURCES.md)

## Selected results

For m×k×n, multiply an m×k matrix by a k×n matrix. Each column after Products counts additions and subtractions. The Table column gives [Andrew Perminov’s catalogue at `b764e5c`](https://github.com/dronperminov/FastMatrixMultiplication/blob/b764e5cabd3f215af00368b3f06a16319b82cae9/docs/additions.md). Prior includes my earlier schedules and the outside benchmarks in [Results](RESULTS.md).

| Format | Products | Table | Prior | New | Saved |
| --- | ---: | ---: | ---: | ---: | ---: |
| [7×8×8](schemes/1.1/7x8x8_m310_cr1213_cn4465_ZT_reduced.json) | 310 | 1,259 | 1,257 | **1,213** | 44 |
| [8×8×8](schemes/1.1/8x8x8_m343_cr1272_cn7230_ZT_reduced.json) | 343 | 1,304 | 1,304 | **1,272** | 32 |
| [7×7×8](schemes/1.1/7x7x8_m278_cr1048_cn3828_ZT_reduced.json) | 278 | 1,090 | 1,079 | **1,048** | 31 |
| [6×6×9](schemes/1.1/6x6x9_m225_cr828_cn5171_ZT_reduced.json) | 225 | 852 | 852 | **828** | 24 |
| [2×5×9](schemes/1.1/2x5x9_m71_cr272_cn739_ZT_reduced.json) | 71 | 290 | 277 | **272** | 5 |
| [2×8×8](schemes/1.1/2x8x8_m100_cr409_cn628_ZT_reduced.json) | 100 | 413 | 410 | **409** | 1 |
| [4×4×8](schemes/1.1/4x4x8_m96_cr322_cn876_ZT_reduced.json) | 96 | 330 | 323 | **322** | 1 |
| [4×5×5](schemes/1.1/4x5x5_m76_cr250_cn693_ZT_reduced.json) | 76 | 256 | 251 | **250** | 1 |
| [3×3×9](schemes/1.1/3x3x9_m63_cr203_cn481_ZT_reduced.json) | 63 | 209 | 206 | **203** | 3 |
| [3×3×10](schemes/1.1/3x3x10_m69_cr255_cn672_ZT_reduced.json) | 69 | 259 | 256 | **255** | 1 |
| [4×7×7](schemes/1.1/4x7x7_m144_cr538_cn1697_ZT_reduced.json) | 144 | 545 | 545 | **538** | 7 |

All final factors have coefficients in {−1, 0, 1} over the integers. Signs, copies and reuse are free. Each binary sum or difference costs one. Each format counts once, regardless of alternatives. These are circuit comparisons. They establish neither optimality nor a runtime advantage.

The [first batch](RESULTS.md#version-100) remains available byte for byte. Together the catalogue batches contain 103 schedules across 74 formats. A [separate 3×3×14 example](RESULTS.md#separate-3x3x14-comparison) costs 280 additions at 98 products. It sits outside the catalogue additions table and the savings above.

## Verify the files

Run from the root with Python 3.15. The tools use the standard library. Verification works offline without SMRT or the catalogue.

```sh
shasum -a 256 -c SHA256SUMS
python3.15 -B verify.py
```

The verifier executes every circuit on all pairs of elementary inputs and recounts the additions. It checks 3,801,164 integer coefficients across the catalogue batches and 15,876 for the separate example. To inspect a single file, run

```sh
python3.15 -B check.py schemes/1.1/3x3x10_m69_cr255_cn672_ZT_reduced.json
```

[Rebuild the exact files](METHODS.md#reproduce-the-files) from 98 distinct pinned catalogue inputs, or [compare the decompositions](METHODS.md#compare-the-decompositions). [SHA256SUMS](SHA256SUMS) covers every other file in this version.

## Background

I developed SMRT while studying rank-23 algorithms for general 3×3 matrix multiplication. My first objective was to reach 55 additions. I then investigated whether 54 might be possible. I remain sceptical that a 54-addition scheme exists in ordinary coordinates.

That work led me to study scheme equivalence, tensor symmetries, flip graphs, partial tensor replacement, changes of basis, circuit optimization and additive lower bounds. I extended the toolkit to rectangular formats to see which ideas would carry over. SMRT remains a private research toolkit for analysing, transforming, comparing and verifying schemes. [Methods](METHODS.md) describes its role and the earlier work behind these results.

## Citation and licence

Please cite [Lane Clark, *SMRT fast matrix multiplication schemes*, version 1.1.0](CITATION.cff) and credit the authors of the [source schedules](SOURCES.md) you use. See the [MIT licence](LICENSE) and [third-party notices](THIRD_PARTY_NOTICES.md).
