# Shorter flip-graph paths

For **2×5×5**, start with the 50 schoolbook products. Seven flips and one reduction save the first product. Each of the next nine savings takes six flips and one reduction. Both the [integer path](improvements/2x5x5/2x5x5_m40_ZT_nearest.json) and the [binary path](improvements/2x5x5/2x5x5_m40_Z2_nearest.json) reach **40 products in 71 moves**, down from 84 in [Andrew Perminov’s collection](https://github.com/dronperminov/flip-graph-paths/tree/667b2b6a5a15bf64a3bb2ff55ef517b84e5b1c38).

**[All 22 comparisons](RESULTS.md)** · [Path files](improvements/) · [CSV](results.csv) · [Sources and upstream replay](SOURCES.md)

| Arithmetic | Paths | Reference moves | New moves | Saved |
| --- | ---: | ---: | ---: | ---: |
| Integer (ZT) | 13 | 2,020 | 1,874 | 146 |
| Modulo two (Z2) | 9 | 1,288 | 1,234 | 54 |

The 22 files cover 13 formats. Each comparison fixes the dimensions, arithmetic and final product count. The final decomposition can change. Each flip and each two-product reduction counts as one move. The table measures path length. It says nothing about the time to find or evaluate a scheme.

## How I found the paths

I worked backwards from the two equalities needed to combine a pair of products. Each earlier flip requires one shared factor and changes two other factors. Over Z2, substituting those changes into the later equalities gives XOR conditions on the starting products. I looked for distinct live slots satisfying the conditions, then replayed the proposed moves to check that every factor stayed nonzero and no state repeated.

For example, the first eight moves of [2×4×6 in Z2](improvements/2x4x6/2x4x6_m39_Z2_nearest.json) come from moves 9–16 of [4×5×5 in Z2](https://github.com/dronperminov/flip-graph-paths/blob/667b2b6a5a15bf64a3bb2ff55ef517b84e5b1c38/data/paths/4x5x5/4x5x5_m76_Z2_nearest.json). Exchange factor roles 1 and 2 and replace each source slot by the one below it. Moves start at one and slots at zero.

| Live slot | a | b | c | d | e | f | g | h |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4×5×5 after move 8 | 1 | 3 | 6 | 8 | 51 | 53 | 56 | 58 |
| 2×4×6 at schoolbook | 32 | 8 | 24 | 0 | 33 | 9 | 25 | 1 |

The first flip on slots 56 and 58 becomes a flip on 25 and 1. The eighth move combines 0 and 1, leaving 47 products. The complete path reaches 39 in 64 moves, down from 80.

For longer paths I also replaced short intervals. I kept track of the equalities needed by the rest of the path and replayed the entire continuation after each change. For integer paths I chose signs so overlapping coefficients would cancel where necessary. For **4×5×6 at 90 products**, the shorter binary path takes 259 moves. One extra flip allowed a ternary integer path of 260 moves, down from 305.

I used OpenAI Codex to help develop and run the search, check the results and prepare the replay tool.

## Verify locally

Run from the repository root with Python 3.15 and the standard library.

```sh
(cd paths && shasum -a 256 -c SHA256SUMS)
python3.15 -B paths/verify.py
```

The [verifier](verify.py) replays **22 paths and 3,108 moves** offline. It checks the file hashes, legal operations, exact tensor preservation, nonzero factors, ternary coefficients on the integer paths, repeated states and final product counts. It compares the measured lengths with the reference values in the CSV. To reproduce those reference values from the original files and check the eight-move example, use [the pinned checkout](SOURCES.md#compare-with-the-originals).
