# SMRT fast matrix multiplication schemes

I use the Scheme Morphology Research Toolkit (SMRT) to construct and improve fast matrix multiplication schemes. This collection contains **28 executable schedules for 27 formats**. Each uses fewer additions than the corresponding entry in [Andrew Perminov’s catalogue at `b764e5c`](https://github.com/dronperminov/FastMatrixMultiplication/blob/b764e5cabd3f215af00368b3f06a16319b82cae9/docs/additions.md) with the same number of bilinear products.

**[Browse all results](RESULTS.md)** · [Downloadable JSON files](schemes/) · [Construction and comparison](METHODS.md) · [Sources and credits](SOURCES.md)

## Selected results

The format `m × k × n` means multiplying an `m × k` matrix by a `k × n` matrix. The last three columns count additions and subtractions.

| Format | Products | Catalogue | Here | Saved |
| --- | ---: | ---: | ---: | ---: |
| [2×5×9](schemes/2x5x9_m71_cr277_cn778_ZT_reduced.json) | 71 | 290 | **277** | 13 |
| [7×7×8](schemes/7x7x8_m278_cr1079_cn3706_ZT_reduced.json) | 278 | 1,090 | **1,079** | 11 |
| [2×4×10](schemes/2x4x10_m64_cr201_cn525_ZT_reduced.json) | 64 | 207 | **201** | 6 |
| [5×8×8](schemes/5x8x8_m230_cr909_cn2871_ZT_reduced.json) | 230 | 913 | **909** | 4 |
| [3×3×10](schemes/3x3x10_m69_cr256_cn623_ZT_reduced.json) | 69 | 259 | **256** | 3 |
| [3×3×9](schemes/3x3x9_m63_cr206_cn389_ZT_reduced.json) | 63 | 209 | **206** | 3 |
| [2×6×9](schemes/2x6x9_m86_cr280_cn714_ZT_reduced.json) | 86 | 281 | **280** | 1 |

Counting each format once gives 14,129 additions against 14,208 in the catalogue, a saving of **79**. For 2×6×9 there is also a [second 280-addition schedule](schemes/2x6x9_m86_cr280_cn715_ZT_reduced.json) with a distinct decomposition. These comparisons concern the specified circuits. They establish neither optimality nor a runtime advantage.

## Verify the files

Run from this directory with Python 3.15. The tools use only the standard library. Verification works offline without SMRT or a copy of the catalogue.

```sh
python3.15 -B verify.py
```

The verifier executes every schedule on all pairs of elementary input matrices, checks **1,391,905 integer coefficients** and recounts every addition. To inspect one file, run

```sh
python3.15 -B check.py schemes/3x3x10_m69_cr256_cn623_ZT_reduced.json
```

[Rebuild all 28 schedules](METHODS.md#reproduce-the-files) byte for byte from 30 pinned inputs, or [compare the decompositions](METHODS.md#compare-the-decompositions). [SHA256SUMS](SHA256SUMS) covers every other file in this version.

## Background

I developed SMRT while studying rank-23 algorithms for general 3×3 matrix multiplication. My first objective was to reach 55 additions. I then investigated whether 54 might be possible. I remain sceptical that a 54-addition scheme exists in ordinary coordinates.

That work led me to study scheme equivalence, tensor symmetries, flip graphs, partial tensor replacement, changes of basis, circuit optimization and additive lower bounds. I extended the toolkit to rectangular formats to see which ideas would carry over. SMRT remains a private research toolkit for analysing, transforming, comparing and verifying schemes. [Methods](METHODS.md) describes its role and the earlier work behind these results.

## Citation and licence

Please cite [Lane Clark, *SMRT fast matrix multiplication schemes*, version 1.0.0](CITATION.cff) and credit the authors of the [source schedules](SOURCES.md) you use. See the [MIT licence](LICENSE) and [third-party notices](THIRD_PARTY_NOTICES.md).
