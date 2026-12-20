# Construction and verification

[Results](RESULTS.md) · [Source schedules](SOURCES.md) · [Recipes](recipes.json)

## Reproduce the files

Run the commands from the root of this collection. The Python scripts use the standard library and were tested with CPython 3.15.1. The first two checks work offline.

```sh
shasum -a 256 -c SHA256SUMS
python3.15 -B verify.py
```

For reconstruction, use a separate checkout of [FastMatrixMultiplication](https://github.com/dronperminov/FastMatrixMultiplication/tree/b764e5cabd3f215af00368b3f06a16319b82cae9). If you already have the pinned files, set `catalogue` to that directory and skip the clone and checkout.

```sh
catalogue=../FastMatrixMultiplication
git clone https://github.com/dronperminov/FastMatrixMultiplication.git "$catalogue"
git -C "$catalogue" checkout --detach b764e5cabd3f215af00368b3f06a16319b82cae9
python3.15 -B rebuild.py --catalogue "$catalogue" --emit ../rebuilt-schemes
diff -qr schemes ../rebuilt-schemes
python3.15 -B compare.py --catalogue "$catalogue"
```

The output directory must be new. Omit `--emit ../rebuilt-schemes` to check the rebuilt bytes in memory. A successful `diff` prints nothing. [rebuild.py](rebuild.py) reads 30 input files, checks their Git blob IDs and SHA-256 digests, executes their schedules and reconstructs all 28 outputs without reading `schemes/`. The recipes preserve the selected transformations and intermediate sums. Reproduction requires no search.

## What counts as an addition

For each of the `r` products, U and V supply linear forms in the entries of the two inputs. W combines the products into the output. The expanded factors have coefficients in {−1, 0, 1}. All indexing starts at zero. The JSON stores output `C[i,j]` at position `j*m+i`. The checker converts this order to ordinary row order.

Each binary addition or subtraction costs one, including doubling. A sum of `s` signed operands costs `s−1`. Copies, signs and reuse are free. Products are counted separately. The reported circuits take ordinary matrix entries as inputs and return ordinary output entries. Any changes of basis are incorporated into the charged gates.

[check.py](check.py) expands each map and independently executes the saved gates on all elementary input pairs. It checks every output, including zeros. Bilinearity makes these `(mkn)²` integer comparisons sufficient for format `m×k×n`. [verify.py](verify.py) also checks the roster, file identities, factor hashes, dimensions, product counts and costs. In these outputs each new wire has two operands, each output tap has one signed reference and every gate is used.

## How I obtained the schedules

SMRT already supported exact projection, circuit refitting, signed replay, transposition and counting distinct linear forms up to sign. For this investigation I added a rectangular schedule reader and search routines that try changes to the factors and the intermediate sums. I used OpenAI Codex to help develop and run the search, check the results and prepare the verification tools.

For a product indexed by `i`, write `Uᵢ` and `Vᵢ` for its input factors and `Tᵢ` for its contribution to the output. The rows of T are the columns of ordinary W. The following operations describe the paths recorded in [recipes.json](recipes.json).

- **Flip.** If two factors in one role agree up to sign ε, with row i equal to ε times row j, let B and C be the next two roles cyclically in (U,V,T). Replace Bᵢ by Bᵢ + sBⱼ and Cⱼ by Cⱼ − sεCᵢ for s = ±1. The extra terms cancel.
- **Shear.** The three dimensions have incident roles (U,T), (U,V) and (V,T). Add s times slice j to slice i on the first role. Subtract s times slice i from slice j on the second. The two transformations are inverse transposes.
- **Circuit construction.** I retained useful intermediate sums and tried replacements while checking whether the required forms remained reachable. I also reversed and regrouped circuits with the factors fixed. For replay the recipe lists the selected intermediate vectors. The builder finds signed binary sums among these, the inputs and the targets in deterministic order. It transposes the trimmed T circuit to obtain W. The direct output cost includes the offset `r−mn`.

For **2×4×15**, one flip on terms 14 and 3 produced two input forms already available up to sign. SMRT’s existing refitter removed one U gate and reached 289 additions. For **2×8×8, 3×7×8, 5×8×8 and 6×7×8**, only the cost of V decreased. All three ordered factor arrays stayed identical to the source.

### Constructions from other formats

**2×6×9.** I used SMRT’s projection routine on the 94-product 2×6×10 schedule. Deleting column 3 removes six products. For the remaining terms let Dᵢ = Uᵢ ⊗ Tᵢ, retaining the original indices. The identities D₄ = D₆ + D₄₀ and D₁ + D₁₅ + D₃₇ = 0 allow elimination of term 6 and either term 1 or term 15 by updating the V rows. Both choices leave 86 products. Two flips on shared output factors complete each construction.

**4×7×9.** I followed Mizar-107’s 3+6 split and reoriented Joshua Stapleton’s 3×4×7 and 4×6×7 schedules into 4×7×3 and 4×7×6 blocks. SMRT’s counts of shared U directions guided the choice of signed coordinate permutations. I priced 40 alignments. The selected one shares ten non-input U directions across the blocks.

For the search settings, `stages` records the selected path, including the seeds, budgets and move lists where applicable. The `walk` variants search flips and shears. The `dual` variants keep the maps fixed. The first discovery and the final deterministic reconstruction can differ in gate order.

## Compare the decompositions

[compare.py](compare.py) compares each schedule with the catalogue file for the **same format**, even when the construction starts from another format. Counting each format once, four retain the ordered factors, seven admit an explicit change of basis and sixteen are inequivalent under the action below.

Reshape the factors into matrices of sizes m×k, k×n and m×n. For invertible rational matrices A, B and D of sizes m, k and n, apply

```text
Uᵢ  ↦  A Uᵢ Bᵀ
Vᵢ  ↦  B⁻ᵀ Vᵢ Dᵀ
Tᵢ  ↦  A⁻ᵀ Tᵢ D⁻¹
```

Allow a common permutation of product terms and nonzero rational rescalings of the three factors of each term whose product is one. The three roles stay fixed. Comparisons do not cover exchanges of roles or arbitrary tensor symmetries.

The checker first compares the ordered arrays. For the seven basis changes it then applies just the recorded shears and checks every resulting entry. This also works for 4×4×6, whose two intervening flips have no net effect on the final arrays.

To separate decompositions it reports a differing invariant. Each invertible transformation preserves the matrix ranks of a term’s three factors and the multiplicities of their directions up to nonzero scalar. The checker compares the multisets of these triples. It also counts the indices j for which UᵢVⱼ is zero, including j = i. The middle matrices cancel in this product, and the outer matrices and rescalings preserve vanishing. A term permutation only reorders the counts.

For **4×8×8** the totals agree, but six catalogue rows and four new rows have exactly 69 zero products. For **2×6×9** the totals alone separate all three decompositions, with 3,652 for the catalogue, 3,676 for `cn714` and 3,640 for `cn715` out of 7,396 ordered pairs. Agreement of the invariants alone would leave equivalence unresolved. The comparisons establish no priority claim.
