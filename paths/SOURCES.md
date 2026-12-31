# Sources and replay

These paths use and adapt Andrew Perminov’s [flip-graph-paths](https://github.com/dronperminov/flip-graph-paths/tree/667b2b6a5a15bf64a3bb2ff55ef517b84e5b1c38) at commit `667b2b6a5a15bf64a3bb2ff55ef517b84e5b1c38`. See the [upstream MIT notice](UPSTREAM-LICENSE.txt) and [repository licence](../LICENSE).

[Each comparison](RESULTS.md) links to the original and replacement JSON. The [input hashes](upstream.sha256) identify the 51 ZT and Z2 paths titled `nearest` that I used as sources. The pool included the target formats. I took intervals of up to ten moves ending in a reduction, projected integer paths modulo two and removed unnecessary moves. I used seven such blocks for 2×4×5 and nine for 2×4×6, then reordered moves and checked the resulting binary paths.

The [scheme implementation](https://github.com/dronperminov/flip-graph-paths/blob/667b2b6a5a15bf64a3bb2ff55ef517b84e5b1c38/src/scheme.py) defines the slot order and updates. For m×k×n the factors use row-major m×k, k×n and n×m coordinates. The third factor uses trace order. A reduction deletes the second operand and shifts every later slot down by one. The replay tool checks for repeated multisets of signed factor triples, including multiplicities and both endpoints.

## Compare with the originals

From the root of this repository, use a new temporary directory and keep the same shell for both steps.

```sh
work=$(mktemp -d)
git clone https://github.com/dronperminov/flip-graph-paths.git "$work/original"
git -C "$work/original" checkout --detach 667b2b6a5a15bf64a3bb2ff55ef517b84e5b1c38
python3.15 -B paths/verify.py --upstream "$work/original"
```

This hashes and replays all 51 inputs, compares the 22 replacements at the same dimensions, arithmetic and product count, and checks the [eight-move transfer](README.md#how-i-found-the-paths) instruction by instruction.

## Run Perminov’s validator

The [upstream script](https://github.com/dronperminov/flip-graph-paths/blob/667b2b6a5a15bf64a3bb2ff55ef517b84e5b1c38/update_status.py) rewrites `data/status.json`. Use a disposable copy and leave Python assertions enabled.

```sh
mkdir "$work/comparison"
git -C "$work/original" archive HEAD | tar -xf - -C "$work/comparison"
cp -R paths/improvements/. "$work/comparison/data/paths/"
(cd "$work/comparison" && python3.15 -EB update_status.py)
```

The resulting table has 68 entries. The 22 replacements each reduce both the total moves and the longest run of flips before a reduction. The other 46 entries are unchanged.
