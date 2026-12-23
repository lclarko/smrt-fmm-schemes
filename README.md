# SMRT fast matrix multiplication schemes

I use the Scheme Morphology Research Toolkit (SMRT) to construct and improve fast matrix multiplication schemes. The new [8×8×8 schedule](schemes/1.3/8x8x8_m343_cr1256_cn7258_ZT_reduced.json) uses **1,256 additions at 343 products**, down from 1,272. I combined a rank-seven 2×2×2 scheme with the [155-addition 4×4×4 schedule](schemes/1.2/4x4x4_m49_cr155_cn458_ZT_reduced.json) and optimized the sums across both levels.

**[Browse the results](RESULTS.md)** · [New JSON file](schemes/1.3/) · [Construction and comparison](METHODS.md) · [Sources and credits](SOURCES.md)

## Selected results

For m×k×n, multiply an m×k matrix by a k×n matrix. Table gives [Andrew Perminov’s catalogue at `b764e5c`](https://github.com/dronperminov/FastMatrixMultiplication/blob/b764e5cabd3f215af00368b3f06a16319b82cae9/docs/additions.md). Prior includes the best earlier schedule in this collection where available. For 8×8×8, the prior is the schedule from version 1.1.0.

| Format | Products | Table | Prior | New | Saved |
| --- | ---: | ---: | ---: | ---: | ---: |
| [4×4×4](schemes/1.2/4x4x4_m49_cr155_cn458_ZT_reduced.json) | 49 | 156 | 156 | **155** | 1 |
| [2×7×7](schemes/1.2/2x7x7_m76_cr314_cn1115_ZT_reduced.json) | 76 | 316 | 316 | **314** | 2 |
| [3×8×8](schemes/1.2/3x8x8_m146_cr487_cn1862_ZT_reduced.json) | 146 | 489 | 489 | **487** | 2 |
| [5×6×7](schemes/1.2/5x6x7_m150_cr534_cn1933_ZT_reduced.json) | 150 | 535 | 535 | **534** | 1 |
| [6×7×7](schemes/1.2/6x7x7_m212_cr766_cn2623_ZT_reduced.json) | 212 | 792 | 778 | **766** | 12 |
| [4×7×7](schemes/1.2/4x7x7_m144_cr528_cn1687_ZT_reduced.json) | 144 | 545 | 538 | **528** | 10 |
| [6×7×8](schemes/1.2/6x7x8_m238_cr902_cn2991_ZT_reduced.json) | 238 | 918 | 912 | **902** | 10 |
| [7×8×8](schemes/1.2/7x8x8_m310_cr1203_cn4857_ZT_reduced.json) | 310 | 1,259 | 1,213 | **1,203** | 10 |
| [8×8×8](schemes/1.3/8x8x8_m343_cr1256_cn7258_ZT_reduced.json) | 343 | 1,304 | 1,272 | **1,256** | 16 |

All final factors have coefficients in {−1, 0, 1} over the integers. Each binary sum or difference costs one. Signs, copies and reuse are free. The comparisons establish neither optimality nor a runtime advantage.

Including the [unreleased update](RESULTS.md#unreleased), the collection contains **149 schedules for 87 catalogue formats**. All schedules from [1.0.0](RESULTS.md#version-100), [1.1.0](RESULTS.md#version-110) and [1.2.0](RESULTS.md#version-120) remain available byte for byte. A [separate 3×3×14 example](RESULTS.md#separate-3x3x14-comparison) costs 280 additions at 98 products and is excluded from the catalogue totals.

## Optimality certificates

For the [49-product 4×4×4 schedule](schemes/1.2/4x4x4_m49_cr155_cn458_ZT_reduced.json), **155 additions are necessary and sufficient** for its three fixed integer linear maps in ordinary coordinates. The two input maps require 40 and 41 additions and the output map requires 74. Whether a different decomposition can use fewer additions remains open.

The [proof and executable checker](certificates/4x4x4_m49_cr155_cn458_ZT/) use elementary linear algebra and finite checks. Run the certificate separately from the repository root with

```sh
python3.15 -I -S -B certificates/4x4x4_m49_cr155_cn458_ZT/verify.py
```

## Selected research examples

The [six-term graft example](examples/4x4x4-six-term-graft/) reaches 156 additions at 49 products with a decomposition inequivalent to two published 156-addition references. It includes a reproducible construction and a test you can run on your own schedule. [Research examples](examples/) are separate from the release totals.

## Verify the files

Run from the root with Python 3.15. The tools use the standard library. Verification works offline without SMRT or the catalogue.

```sh
shasum -a 256 -c SHA256SUMS
python3.15 -B verify.py
```

The release verifier executes the catalogue batches and the 3×3×14 supplement on all pairs of elementary inputs and recounts the additions. It checks 5,866,832 integer coefficients across the batches and 15,876 for the supplement. Each research example has its own verification command. To inspect a single file, run

```sh
python3.15 -B check.py schemes/1.3/8x8x8_m343_cr1256_cn7258_ZT_reduced.json
```

[Rebuild the exact files](METHODS.md#reproduce-the-files) from 111 distinct pinned catalogue inputs, or [compare the decompositions](METHODS.md#compare-the-decompositions). [SHA256SUMS](SHA256SUMS) covers every other file in this version.

## Background

I developed SMRT while studying rank-23 algorithms for general 3×3 matrix multiplication. My first objective was to reach 55 additions. I then investigated whether 54 might be possible. I remain sceptical that a 54-addition scheme exists in ordinary coordinates.

That work led me to study scheme equivalence, tensor symmetries, flip graphs, partial tensor replacement, changes of basis, circuit optimization and additive lower bounds. I extended the toolkit to rectangular formats to see which ideas would carry over. SMRT remains a private research toolkit for analysing, transforming, comparing and verifying schemes. [Methods](METHODS.md) describes its role and the earlier work behind these results.

## Citation and licence

For released schedules, please cite [Lane Clark, *SMRT fast matrix multiplication schemes*, version 1.2.0](CITATION.cff). For unreleased schedules, include the commit you used. Please credit the authors of the [source schedules](SOURCES.md) you use. See the [MIT licence](LICENSE) and [third-party notices](THIRD_PARTY_NOTICES.md).
