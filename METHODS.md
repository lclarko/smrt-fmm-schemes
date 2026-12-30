# Construction and verification

[Results](RESULTS.md) · [Source schedules](SOURCES.md) · [First recipes](recipes.json) · [1.1 recipes](recipes-1.1.json) · [1.2 recipes](recipes-1.2.json) · [1.3 recipe](recipes-1.3.json) · [1.4 recipes](recipes-1.4.json) · [Supplement](supplement.json)

## Reproduce the files

Run the commands from the root of this collection. The Python scripts use the standard library and were tested with CPython 3.15.1. The first two checks work offline. The checksum command checks each file against the distributed inventory, including the full recipes and reported comparison prices. The verifier replays the schedules and checks summary counts. Run the rebuild below to validate the construction steps.

```sh
shasum -a 256 -c SHA256SUMS
python3.15 -B verify.py
```

For reconstruction, use a separate checkout of [FastMatrixMultiplication](https://github.com/dronperminov/FastMatrixMultiplication/tree/dcb01b29ebd4f0c7bbf77005dd2ff9579f5f124f). If you already have the pinned files, set `catalogue` to that directory and skip the clone and checkout.

```sh
catalogue=../FastMatrixMultiplication
git clone https://github.com/dronperminov/FastMatrixMultiplication.git "$catalogue"
git -C "$catalogue" checkout --detach dcb01b29ebd4f0c7bbf77005dd2ff9579f5f124f
python3.15 -B rebuild.py --catalogue "$catalogue" --emit ../rebuilt-schemes
diff -qr schemes ../rebuilt-schemes
python3.15 -B compare.py --catalogue "$catalogue"
```

The output directory must be new. Omit `--emit ../rebuilt-schemes` to check the rebuilt bytes in memory. A successful `diff` prints nothing. [rebuild.py](rebuild.py) checks the Git blob identity and SHA-256 of each input. It reconstructs the original 28 files from 30 sources, then the 75 files in version 1.1.0 using 92 catalogue inputs and earlier reconstructions. It uses 32 of the rebuilt 1.1 files and 13 further catalogue inputs for version 1.2.0. The 1.3 recipe uses the rebuilt 4×4×4 file from 1.2.0 and requires no additional catalogue input. The builder also recreates the supplement. The newer checkout retains all 111 distinct earlier inputs byte for byte. Batch 1.4 adds four expanded inputs for a total of 115. Allow several minutes for the full replay, most of it for 16×16×16. Reconstruction does not read `schemes/` or rerun an optimizer.

### Optional outside comparisons

To check the published programs that set the stronger baselines for 4×4×8 and 4×5×5, download [the 323 JSON](https://zenodo.org/records/24739269/files/WR_wave2_4x4x8_m96_cr323_ZT.json) and [the 251 Lean file](https://zenodo.org/records/24766114/files/FmmWave2_4x5x5_cr251.lean). For the separate 3×3×14 comparison use [Numaro’s records.json](https://github.com/numaro-tech/numaro-results/blob/18629f19e605792b3cdd92a04b97040e150b8054/matrix-multiplication-additive-complexity/records.json). With the three files in `../comparisons`, run

```sh
python3.15 -B compare.py --catalogue "$catalogue" \
  --outside-448 ../comparisons/WR_wave2_4x4x8_m96_cr323_ZT.json \
  --outside-455 ../comparisons/FmmWave2_4x5x5_cr251.lean \
  --outside-3314 ../comparisons/records.json
```

Each option works independently. The comparison tool authenticates the files, parses the six lists in the Lean file as data, and checks the circuits over the integers. Numaro’s `Wt` program takes products as inputs and returns the direct output in trace order. The comparison checks it against the published coefficient arrays. The offline verifier uses pinned comparison prices and checks the distributed circuits.

## What counts as an addition

For each of the `r` products, U and V supply linear forms in the entries of the two inputs. W combines the products into the output. The expanded factors have coefficients in {−1, 0, 1}. Schedule indices start at zero. The JSON stores output `C[i,j]` at position `j*m+i`. The checker converts this order to ordinary row order.

Each binary addition or subtraction costs one, including doubling. A sum of `s` signed operands costs `s−1`. Copies, signs and reuse are free. Products are counted separately. The reported circuits take ordinary matrix entries as inputs and return ordinary output entries. Any changes of basis are incorporated into the charged gates.

[check.py](check.py) expands each map and independently executes the saved gates on all elementary input pairs. It checks every output, including zeros. Bilinearity makes these `(mkn)²` integer comparisons sufficient for format `m×k×n`. [verify.py](verify.py) also checks the roster, file identities, factor hashes, dimensions, product counts and costs. In these outputs each new wire has two operands, each output tap has one signed reference and every gate is used.

A reused wire may have an internal coefficient of magnitude greater than one. It is built from charged binary operations. The ternary restriction applies to the expanded product factors. In a trimmed circuit with every input active, transposing T to W costs `cost(T) + r − mn`. If T has g binary gates and r taps, its reverse distributes 2g + r contributions among g + mn active vertices. Summing one less than the number at each vertex gives the offset. The verifier counts the direct gates independently.

## How I obtained the schedules

SMRT already supported exact projection, circuit refitting, signed replay, transposition and counting distinct linear forms up to sign. For this investigation I added a rectangular schedule reader and search routines that try changes to the factors and the intermediate sums. I used OpenAI Codex to help develop and run the search, check the results and prepare the verification tools.

For a product indexed by `i`, write `Uᵢ` and `Vᵢ` for its input factors and `Tᵢ` for its contribution to the output. The rows of T are the columns of ordinary W. I used the following operations across the collection.

- **Flip.** If two factors in one role agree up to sign ε, with row i equal to ε times row j, let B and C be the next two roles cyclically in (U,V,T). Replace Bᵢ by Bᵢ + sBⱼ and Cⱼ by Cⱼ − sεCᵢ for s = ±1. The extra terms cancel.
- **Shear.** The three dimensions have incident roles (U,T), (U,V) and (V,T). Add s times slice j to slice i on the first role. Subtract s times slice i from slice j on the second. The two transformations are inverse transposes.
- **Circuit construction.** I retained useful intermediate sums and tried replacements while checking whether the required forms remained reachable. I also reversed and regrouped circuits with the factors fixed. For stages reconstructed from helper vectors, the builder finds signed binary sums among the helpers, inputs and targets in deterministic order. In this case it transposes the trimmed T circuit to obtain W, with the offset `r−mn`. Version 1.2.0 also supports the explicit gate order described below.

### Unreleased

#### Batch 1.4

For [8×8×8](schemes/1.4/8x8x8_m336_cr1462_cn8686_ZT_reduced.json) I started with [DzialoC’s 336 products](https://github.com/dronperminov/FastMatrixMultiplication/issues/39). They fall into 48 groups of seven. Each group computes an embedded 2×2 product. I tried paired changes of coordinates and different seven-product formulas in each group, looking for sums that other groups could reuse. I chose the left input, right input and output factors of each local formula together. The final schedule costs 386 + 388 + 688.

I used the circuit reversal described in [*The minimum is 55 additions*](https://doi.org/10.5281/zenodo.25727730) to work on the output as a map from 64 inputs to 336 targets. The last rewrite reduced that map from 417 to 416 additions. Reversing it adds 336 − 64 = 272, so the direct output cost fell from 689 to 688. The optimality result in the paper concerns rank 23 for 3×3 multiplication.

At [2×5×6](schemes/1.4/2x5x6_m47_cr171_cn401_ZT_reduced.json) I searched for a cheaper right-input circuit modulo two, solved sign constraints across all three factors and checked the resulting integer circuit. Its 60 right-input additions gave a total of 171. Two copies sharing a left input give [2×5×12](schemes/1.4/2x5x12_m94_cr304_cn802_ZT_reduced.json) at 304. Exchanging the last two axes first gives [2×6×10](schemes/1.4/2x6x10_m94_cr308_cn806_ZT_reduced.json) at 308. At [3×3×10](schemes/1.4/3x3x10_m69_cr248_cn812_ZT_reduced.json) a saving of four right-input additions paid for two extra output additions and reduced the total from 250 to 248.

The [recipes](recipes-1.4.json) rebuild the batch in numeric dimension order. They record the selected constructions, and the verifier executes the saved circuits independently.

- **26 factor edits.** The templates are 22 earlier schedules and four expanded catalogue formulas. Entries and signed one-based operands use the [1.2 convention](#version-120). The builder recovers taps from the required signed forms.
- **12 column doubles.** Repeat the left taps, place the other two forward circuits on disjoint columns and reverse T for the output. With `swap`, exchange U and T and transpose the right input before doubling.
- **Nine rank-seven products.** For each leg, apply a one-addition basis change to every 2×2 block. Run the parent circuit on the four coordinates, then expand each group of four values to seven with three additions. The builder checks the resulting 2×2 multiplication identity. This uses the [alternative-basis approach](https://arxiv.org/abs/2506.19405). The total before merging repeated directions is `4A + 12r + mk + kn + mn` for a parent with A additions and r products. For [16×16×16](schemes/1.4/16x16x16_m2352_cr10072_cn126948_ZT_reduced.json) that gives 4 × 1,462 + 12 × 336 + 192 = **10,072**. For the other eight lifts I reused identical forms up to sign, saving three additions per repeated direction.

#### Batch 1.3

For [8×8×8](schemes/1.3/8x8x8_m343_cr1256_cn7258_ZT_reduced.json) I used a Kronecker product. The [recipe](recipes-1.3.json) gives the seven outer rows for each of U, V and T in row-major order. Pair each outer product with all 49 products of the [4×4×4 schedule](schemes/1.2/4x4x4_m49_cr155_cn458_ZT_reduced.json) in their original order. In each role the coefficient at position `(4i + a, 4j + b)` is the outer coefficient at `(i, j)` times the inner coefficient at `(a, b)`. This gives 343 products in ordinary coordinates.

The first circuit for these factors cost 1,260 additions. I found a useful intermediate sum for T by examining alternative seven-product blocks, then saved another addition in V by rebuilding sums that could be formed in several ways. Starting at 1,258, I used a beam of width three to try temporary changes of basis and rewire the circuits. I kept the cheaper U and V circuits from separate runs after checking that both computed the original ordered maps.

The three maps require 313, 313 and 316 distinct non-input directions up to sign. The recipe supplies 10, 14 and 11 additional intermediate forms. Deterministic assembly gives 323, 327 and 327 gates. Reversing T adds 343 − 64 = 279 gates, giving 606 for W and **1,256** in total.

### Version 1.2.0

For these 45 schedules I changed the product factors and the intermediate sums used to compute them. For example, the 4×4×4 circuit uses a two-level construction based on seven products for 2×2 multiplication. For 2×5×7 and 2×7×7 I exchanged a rank-one product in a basis and recomputed the sums shared across the altered factors. The [source table](SOURCES.md#version-120) distinguishes the formulas I used from the files that anchor reconstruction.

The [recipes](recipes-1.2.json) describe how to reconstruct the selected results. For a new format, start with its pinned catalogue schedule. For an improved format, start with the named schedule from version 1.1.0. Expand the factors in product order. The three edit lists correspond to U, V and the transposed output map T. Each string has one character per coefficient in row-major order. A dot keeps the coefficient. The characters `+`, `-` and `0` set it to 1, −1 or 0.

For 38 schedules, the edited factors and listed helper forms suffice to reproduce every gate using the existing deterministic assembly order. Seven schedules record a different gate order on one or more stages. Each pair in `ordered` specifies the signed operands of one binary gate. Within these pairs alone, the absolute value is the wire index **plus one**, so both signs of wire zero are available. Inputs come first, followed by earlier gate outputs. For an ordered W stage the inputs are products and the pairs describe the direct output circuit. The builder derives each final tap by matching its required linear form up to sign. It checks the resulting bytes, integer coefficients and costs.

### Version 1.1.0

I tried table leaders, other files at the same product count, raw factor arrays, and earlier schedules including [issue #33](https://github.com/dronperminov/FastMatrixMultiplication/issues/33). I retained some ties and more expensive intermediate programs. A different set of sums can make the next operation cheaper. For example, I reached 255 for 3×3×10 after building another schedule from my earlier 256, taking five factor moves and then changing the circuit again. At 3×3×9 a simultaneous change of coordinates on the shared dimension lowered 206 to 203.

The [recipe file](recipes-1.1.json) identifies the comparison in `baseline` and the actual starting object in `source`. A complete earlier filename refers to the reconstructed version 1.0.0 file. Other identifiers refer to entries in `sources`. The builder executes `operations` in order and uses the final `helpers` for U, V and T to construct binary gates. All slots, coordinates and axes are zero-based. These are deterministic reconstruction instructions. Intermediate prices and search settings document the search path. Only the terminal gate lists are reconstructed and priced as submissions.

- **Basis changes.** A `basis` step uses two disjoint signed coordinate vectors a and b. Applying I + abᵀ to one incident role and I − baᵀ to the other preserves the contracted dimension because bᵀa = 0. A step can change three coordinates at once.
- **Restrictions and products.** `select` keeps the listed coordinates, discards products with a zero factor and reorders the axes. In `eliminate`, the builder verifies each signed dependence between pairs of complementary factors. It uses the relation to absorb the dropped product into the remaining rows of the third role. For the two new 2×6×9 schedules I reoriented and doubled a 2×5×6 formula. From the resulting 2×6×10 I dropped column 4 for the file with expanded count 660 and column 9 for the one with expanded count 667. Each path then uses product elimination and flips.
- **Blocks.** `columns` forms a horizontal concatenation of restrictions. For instance, the 2×3×7 recipe takes columns 0, 1, 2 and then 3, 4, 7, 8 from viftode4’s 2×3×10 schedule. The 2×4×16 file shares 22 left-input additions across two 2×4×8 blocks. Its cost is 22 + 2(59 + 74) = 288. A `join` builds a second recipe, orients both blocks and aligns the shared input by signed permutations. Each permutation sends an original coordinate to its destination. The sign is indexed by that destination.
- **Integer sources.** The 3×3×8 parent is a general integer formula with coefficients of magnitude up to three. The nine steps in its `conversion` change the formula into ternary factors. The builder verifies both tensors and then constructs the submitted circuit. These are changes made when deriving the formula. The submitted gates operate directly on ordinary inputs.
- **Changing signs.** A `signs` operation records which nonzero factor entries to negate. I solved for signs on factor entries and on operands of intermediate sums, then looked for reusable directions and removable gates. If h terms cover a coefficient with desired value d, exactly (h−d)/2 terms must be negative. The parity of this number gives a linear constraint on the sign bits. I also checked the full integer condition.
- **Binary proposals.** A `signed-support` operation first applies flips and shears modulo two and then assigns the recorded negative entries. I used the next binary digit of a signed sum modulo four to constrain signs, including possible even intermediate entries. In some cases I kept two stages and constructed the third separately. The builder compares the entire integer tensor before and after the signed lift. Only the final signed circuit counts. For instance, on 2×5×9 a binary proposal cost 272. The initial signed reconstruction cost 275. Further signed operations reached 272.
- **Four-term replacements.** On 4×7×7 I replaced the products at slots 109, 131, 13, 104, then made other moves before replacing slots 110, 131, 57, 63. Each `replace-four` lists the complete four new triples in slot order. The checker sums the four old and four new integer tensors separately and requires exact equality. It checks the ternary factors and absence of a repeated binary triple. The two substitutions together with the other recorded moves and regrouping give 130 + 160 + 248 = 538. The original cost was 545.

For **7×8×8**, I revisited a 1,215-addition circuit with the factors fixed. I removed groups of intermediate sums and looked for short signed derivations of the missing targets. I charged a shared sum once in each candidate circuit, then pruned any unused sums. Replacing six intermediate directions by five reduced U from 302 to 301. Replacing three by two reduced V from 366 to 365. Direct W still costs 547. The recipe records these as two circuit changes without factor moves. The final helper lists reconstruct the result without repeating the search.

For **2×8×8**, 64 inputs and 48 required V forms can be obtained before computing the remaining 20 forms. Their input coordinates split into 26 independent groups for this first set of forms. I computed short expressions within each group and tested common sums for pairs of remaining outputs. With the new signing, the separate expressions cost 106 additions. Sharing between five disjoint pairs saves seven, including a benefit of one at slots 16 and 84. The V circuit therefore costs 48 + 106 − 7 = 147. Earlier sharing at those two slots gave no net saving against the separate expressions. Regrouping W for reconstruction keeps all maps and stage costs unchanged.

The search settings on individual operations record the seeds and applicable limits, including CPU budgets, pass limits, search depth and width, sampled moves, allowed excess cost and stopping prices. A zero sample cap on the ordinary walks allows all legal moves in that step. The numeric mode selects a combination of move types and circuit operations. The explicit lists of operations, signed factors and retained sums suffice for reconstruction without the search engine or any random choices.

### Version 1.0.0

For **2×4×15**, one flip on terms 14 and 3 produced two input forms already available up to sign. SMRT’s existing refitter removed one U gate and reached 289 additions. For **2×8×8, 3×7×8, 5×8×8 and 6×7×8**, only the cost of V decreased. All three ordered factor arrays stayed identical to the source.

### Constructions from other formats

**2×6×9.** I used SMRT’s projection routine on the 94-product 2×6×10 schedule. Deleting column 3 removes six products. For the remaining terms let Dᵢ = Uᵢ ⊗ Tᵢ, retaining the original indices. The identities D₄ = D₆ + D₄₀ and D₁ + D₁₅ + D₃₇ = 0 allow elimination of term 6 and either term 1 or term 15 by updating the V rows. Both choices leave 86 products. Two flips on shared output factors complete each construction.

**4×7×9.** I followed Mizar-107’s 3+6 split and reoriented Joshua Stapleton’s 3×4×7 and 4×6×7 schedules into 4×7×3 and 4×7×6 blocks. SMRT’s counts of shared U directions guided the choice of signed coordinate permutations. I priced 40 alignments. The selected one shares ten non-input U directions across the blocks.

For the search settings, `stages` records the selected path, including the seeds, budgets and move lists where applicable. The `walk` variants search flips and shears. The `dual` variants keep the maps fixed. The first discovery and the final deterministic reconstruction can differ in gate order.

## Compare the decompositions

[compare.py](compare.py) compares the 25 revised schedules in batch 1.4 to the previous files at the same product counts. It also compares four new-rank schedules with their expanded source formulas. The tests separate 22 of the 29 pairs under the action below. The other seven remain unresolved. There is no corresponding comparison for the other 18 transfers.

For 8×8×8 at 343 products, the program checks the pinned catalogue formula and the previous 1,272-addition schedule. The 1,256 schedule’s V factors of matrix rank one have 27 distinct column lines, compared with 33 in the pinned catalogue. The comparison with the 1,272-addition schedule remains unresolved under these tests. For version 1.2.0 it also compares each revised format with the specific version 1.1.0 schedule used to rebuild it. Version 1.1.0 includes comparisons with earlier schedules, alternatives and the outside programs when supplied. A starting formula and a comparison formula can be different.

Reshape the factors into matrices of sizes m×k, k×n and m×n. For invertible rational matrices A, B and D of sizes m, k and n, apply

```text
Uᵢ  ↦  A Uᵢ Bᵀ
Vᵢ  ↦  B⁻ᵀ Vᵢ Dᵀ
Tᵢ  ↦  A⁻ᵀ Tᵢ D⁻¹
```

Allow a common permutation of product terms and nonzero rational rescalings of the three factors of each term whose product is one. The three roles stay fixed. Comparisons do not cover exchanges of roles or arbitrary tensor symmetries.

The program reports identical arrays directly. A reported basis change is backed by an explicit transformation. For example, the 2×6×9 file with expanded count 660 includes nine shears in `to_catalogue`. The checker applies them to the new arrays and verifies agreement with the catalogue up to a term permutation and consistent signs.

To separate two formulas, the checker compares invariant data. Invertible transformations preserve the ranks of each term’s three matrices and the multiplicities of their directions. They preserve vanishing of UᵢVⱼ, VᵢTⱼᵀ and TᵢᵀUⱼ because the middle transformations cancel. Product permutations only reorder the counts. For rank-one factors the row and column spaces are lines, so the number of distinct lines and linear dependence of any three are preserved under the corresponding common change of coordinates. One difference suffices under this action. Matching tests alone leave the question unresolved.

For 6×6×9, take one nonzero column from each rank-one U matrix and identify proportional columns. Each formula gives 18 distinct lines in six dimensions. Of the 816 unordered triples of lines, 15 are linearly dependent in the catalogue formula and 18 in the version 1.1.0 formula. The checker computes these counts by integer elimination. It tests triples on sets of up to 30 lines. The difference separates the two formulas even though their term ranks and pairwise zero counts agree.

For 4×7×8, there are 12,390 ordered pairs with UᵢVⱼ = 0 in the table and 12,514 in both versions 1.1.0 and 1.2.0. The rank-one U factors span 26 distinct row lines in the table, 25 in the 599-addition schedule from version 1.1.0 and 26 in the 598-addition schedule from version 1.2.0.

### First-batch comparisons

Counting each format in the original batch once, four retain the ordered factors, seven admit a change of basis and sixteen are inequivalent under the action above.

The checker first compares the ordered arrays. For the seven basis changes it then applies just the recorded shears and checks every resulting entry. This also works for 4×4×6, whose two intervening flips have no net effect on the final arrays.

To separate decompositions it reports a differing invariant. Each invertible transformation preserves the matrix ranks of a term’s three factors and the multiplicities of their directions up to nonzero scalar. The checker compares the multisets of these triples. It also counts the indices j for which UᵢVⱼ is zero, including j = i. The middle matrices cancel in this product, and the outer matrices and rescalings preserve vanishing. A term permutation only reorders the counts.

For **4×8×8** the totals agree, but six catalogue rows and four new rows have exactly 69 zero products. For **2×6×9** the totals alone separate all three decompositions, with 3,652 for the catalogue, 3,676 for `cn714` and 3,640 for `cn715` out of 7,396 ordered pairs. Agreement of the invariants alone would leave equivalence unresolved. The comparisons establish no priority claim.
