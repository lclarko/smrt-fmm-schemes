# SMRT fast matrix multiplication schemes

I use the Scheme Morphology Research Toolkit (SMRT) to construct and improve fast matrix multiplication schemes. My new [8×8×8](schemes/1.4/8x8x8_m336_cr1462_cn8686_ZT_reduced.json) schedule uses **1,462 additions at 336 products**. The [343-product schedule](schemes/1.3/8x8x8_m343_cr1256_cn7258_ZT_reduced.json) uses 1,256 additions. The new schedule trades seven fewer products for 206 more additions.

**[Browse the results](RESULTS.md)** · [47 new schedules](schemes/1.4/) · [Construction and comparison](METHODS.md) · [Sources and credits](SOURCES.md) · [Flip-graph paths](paths/)

## Selected results

For m×k×n, multiply an m×k matrix by a k×n matrix. The latest batch improves 25 counts in [Andrew Perminov’s additions table at `dcb01b2`](https://github.com/dronperminov/FastMatrixMultiplication/blob/dcb01b29ebd4f0c7bbf77005dd2ff9579f5f124f/docs/additions.md) by 80 additions in total. It supplies another 22 schedules at [listed ZT ranks](https://github.com/dronperminov/FastMatrixMultiplication/blob/dcb01b29ebd4f0c7bbf77005dd2ff9579f5f124f/docs/ranks.md) with no corresponding addition count. A dash marks an absent same-rank comparison.

| Format | Products | Table | New | Saved | U + V + W |
| --- | ---: | ---: | ---: | ---: | --- |
| [2×5×6](schemes/1.4/2x5x6_m47_cr171_cn401_ZT_reduced.json) | 47 | 172 | **171** | 1 | 38 + 60 + 73 |
| [2×6×8](schemes/1.4/2x6x8_m75_cr295_cn978_ZT_reduced.json) | 75 | 307 | **295** | 12 | 56 + 118 + 121 |
| [2×6×9](schemes/1.4/2x6x9_m86_cr272_cn633_ZT_reduced.json) | 86 | 276 | **272** | 4 | 38 + 101 + 133 |
| [3×3×10](schemes/1.4/3x3x10_m69_cr248_cn812_ZT_reduced.json) | 69 | 250 | **248** | 2 | 44 + 77 + 127 |
| [4×7×7](schemes/1.4/4x7x7_m144_cr527_cn1723_ZT_reduced.json) | 144 | 528 | **527** | 1 | 124 + 157 + 246 |
| [4×8×8](schemes/1.4/4x8x8_m180_cr691_cn3080_ZT_reduced.json) | 180 | 701 | **691** | 10 | 164 + 213 + 314 |
| [7×8×8](schemes/1.4/7x8x8_m310_cr1196_cn4913_ZT_reduced.json) | 310 | 1,203 | **1,196** | 7 | 299 + 354 + 543 |
| [8×8×8](schemes/1.4/8x8x8_m336_cr1462_cn8686_ZT_reduced.json) | 336 | — | **1,462** | — | 386 + 388 + 688 |
| [16×16×16](schemes/1.4/16x16x16_m2352_cr10072_cn126948_ZT_reduced.json) | 2,352 | — | **10,072** | — | 2,616 + 2,624 + 4,832 |

All final factors have coefficients in {−1, 0, 1} over the integers. Each binary sum or difference costs one. Signs, copies and reuse are free. The comparisons establish neither optimality nor a runtime advantage.

Including the [unreleased update](RESULTS.md#unreleased), the collection contains **196 schedules for 105 formats**. All schedules from [1.0.0](RESULTS.md#version-100), [1.1.0](RESULTS.md#version-110), [1.2.0](RESULTS.md#version-120) and the [1.3 batch](schemes/1.3/) remain available byte for byte. A [separate 3×3×14 example](RESULTS.md#separate-3x3x14-comparison) costs 280 additions at 98 products and is excluded from the catalogue totals.

## Flip-graph paths

I found [22 shorter paths across 13 formats](paths/RESULTS.md) at the same product counts and rings as [Andrew Perminov’s table at `667b2b6a`](https://github.com/dronperminov/flip-graph-paths/tree/667b2b6a5a15bf64a3bb2ff55ef517b84e5b1c38). For 2×5×5, reaching 40 products takes **71 moves instead of 84** in both ZT and Z2. A move is a flip or a two-product reduction. These counts are separate from the addition totals above.

[How I found and verified the paths](paths/README.md) · [Sources and credits](paths/SOURCES.md)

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

The release verifier executes the catalogue batches and the 3×3×14 supplement on all pairs of elementary inputs and recounts the additions. It checks 36,744,818 integer coefficients across the batches and 15,876 for the supplement. Each research example has its own verification command. To inspect a single file, run

```sh
python3.15 -B check.py schemes/1.4/8x8x8_m336_cr1462_cn8686_ZT_reduced.json
```

[Rebuild the exact files](METHODS.md#reproduce-the-files) from 115 distinct pinned catalogue inputs, or [compare the decompositions](METHODS.md#compare-the-decompositions). [SHA256SUMS](SHA256SUMS) covers every other file in this version.

## Background

I developed SMRT while studying rank-23 algorithms for general 3×3 matrix multiplication. My [preprint on the 55-addition minimum](https://doi.org/10.5281/zenodo.25727730) describes that problem and the circuit reversal used here.

That work led me to study scheme equivalence, tensor symmetries, flip graphs, partial tensor replacement, changes of basis, circuit optimization and additive lower bounds. I extended the toolkit to rectangular formats to see which ideas would carry over. SMRT remains a private research toolkit for analysing, transforming, comparing and verifying schemes. [Methods](METHODS.md) describes its role and the earlier work behind these results.

## Citation and licence

For released schedules, please cite [Lane Clark, *SMRT fast matrix multiplication schemes*, version 1.2.0](CITATION.cff). For unreleased schedules, include the commit you used. Please credit the authors of the [source schedules](SOURCES.md) you use. See the [MIT licence](LICENSE) and [third-party notices](THIRD_PARTY_NOTICES.md).
