# A six-term graft for 4×4 matrix multiplication

Three schedules use 49 products, 41 additions on each input and 74 on the output. Even their expanded costs agree at 474. Can a change of basis turn one decomposition into another?

For [this schedule](4x4x4_m49_cr156_cn474_ZT_reduced.json) and either reference, the answer is **no**. Counting linearly dependent triples of factors gives a short proof over the rationals.

| Schedule | Products | Additions | Dependent triples in U | In V | In T |
| --- | ---: | ---: | ---: | ---: | ---: |
| Six-term graft and sign refit | 49 | 156 | **36** | **33** | **31** |
| [Perminov catalogue](https://github.com/dronperminov/FastMatrixMultiplication/blob/8e63d7055ba069f383fd67d16b3e4ac46bfc4828/schemes/results/addition_reduced_ZT/4x4x4_m49_cr156_cn474_ZT_reduced.json) | 49 | 156 | 42 | 42 | 42 |
| [PLinOpt](https://github.com/jgdumas/plinopt/blob/71b73568df83a52956e5050e9cc8a4f69c2da9d1/data/4x4x4_49_156_L.slp) | 49 | 156 | 42 | 42 | 42 |

The [155-addition schedule](../../schemes/1.2/4x4x4_m49_cr155_cn458_ZT_reduced.json) remains cheaper. This example illustrates a construction technique and a way to distinguish decompositions. It makes no claim of priority or optimality.

## Run it

From the repository root, with Python 3.15 and the standard library, run

```sh
example=examples/4x4x4-six-term-graft
python3.15 -I -S -B "$example/verify.py"
```

The offline check reconstructs the local replacement, replays the moves, solves for signs and rebuilds the JSON byte for byte. It runs the gates on all 256 pairs of elementary input matrices and checks all 4,096 output coefficients over the integers. It compares the three counts with compact descriptions of the reference directions. [Check those descriptions against the original programs](#check-the-public-sources) separately.

To try another 49-product schedule in the same reduced JSON format, substitute its filename in

```sh
python3.15 -I -S -B "$example/verify.py" --compare schemes/1.2/4x4x4_m49_cr155_cn458_ZT_reduced.json
```

To regenerate the example independently of the saved schedule, run

```sh
python3.15 -I -S -B "$example/construct.py" > rebuilt.json
cmp rebuilt.json "$example/4x4x4_m49_cr156_cn474_ZT_reduced.json"
```

## Why the counts work

Using the entrywise inner product, write product $s$ as $\langle U_s,A\rangle \langle V_s,B\rangle$ and add it to the output with coefficient matrix $T_s$. Thus $T_s$ is column $s$ of the direct output map $W$, reshaped as a 4×4 matrix in row-major order. There are 49 vectors of length 16 in each of the three lists.

For example, in the final schedule the left factors of products 7, 8 and 9 give

$$
(A_{11}-A_{12}-A_{22}) + A_{22} = A_{11}-A_{12}.
$$

This contributes one to the U count. For each of the $\binom{49}{3}=18{,}424$ unordered index triples in a list, [the comparison routine](../../compare.py) tests whether its three rows have rank less than three by exact integer elimination.

Invertible linear maps on each factor space preserve dependence. Permuting products or rescaling individual factors by nonzero rationals also preserves each count. Permuting the three roles only reorders the counts. Different multisets therefore prove inequivalence even with these freedoms. Equal counts leave the question open, including for the two references.

## How to reproduce the construction

[construction.json](construction.json) records the data. [construct.py](construct.py) implements the steps. One term means one triple $(U,V,T)$ and hence one bilinear product. Factor coordinates, product slots and gate operands in the recipe are **one-based**. A negative index negates the entry. The exported schedule uses zero-based wires and trace-ordered output taps. Matrix subscripts in the worked examples start at one.

### 1. Start at 56 products

I started at move 64 of Andrew Perminov’s [nearest path](https://github.com/dronperminov/flip-graph-paths/blob/8e8c5f9be66633fca53b2bfa7b2ff5735c4dad74/data/paths/4x4x4/4x4x4_m49_ZT_nearest.json). The same state can be built directly. Split the row, contracted and column indices into high and low bits. Use the seven products in `seed` for the high bits and the eight schoolbook products for the low bits. Pair the corresponding factors by Kronecker product.

For zero-based seed index $h$ and low bits $i,j,k$ in row, output column and contracted order, slot $1+8h+4i+2j+k$ uses the low product $A_{ik} B_{kj}$ contributing to $C_{ij}$. There are seven groups of eight slots.

### 2. Find a replacement that crosses groups

A **graft** replaces several terms simultaneously by others with the same tensor sum. Here the six slots are **1, 9, 13, 17, 29 and 53**. For example, the new slot 1 multiplies $(A_{21}+A_{41})(B_{11}-B_{31})$ and contributes with signs $+,-,+$ to $C_{11},C_{31},C_{41}$. Equality is checked on the sum of all six terms.

Why use a graft? Within a seed group each factor belongs to a fixed high direction tensored with an arbitrary low vector. In each role, the seven such subspaces intersect pairwise only at zero modulo two. An ordinary flip needs a shared nonzero factor, so it can only combine terms within one group. Its sums and differences stay in the same subspaces. The six replacements all leave this grouping. The checker verifies these statements on the actual factors.

Here is the small search in `replacements`. All arithmetic in this step is over $\mathbb{F}_2$.

1. Slice the six-term sum along U. At each of 16 coordinates, add the outer products $V_s T_s^{\top}$ whose U bit is set, treating V and T as vectors. The slices span a space $M$ of dimension five.
2. Form rank-one matrices from nonzero vectors in the original V and T spans. Group them by coset modulo $M$.
3. Six independent matrices spanning all slices must span a six-dimensional extension of $M$. Such an extension contains $M$ and exactly one other coset. Try six-element bases in each such union.
4. Express the slices in the chosen basis. Reading down the coordinates recovers the six U factors.

For this choice of slots the search gives the original set, two alternatives changing two terms and three changing all six. The recorded graft selects one of the latter. The checker recovers its signs and verifies the six-term equality over the integers.

### 3. Reach 49 products

I looked for disjoint groups of eight products that admitted the seven-flip pattern from the nearest path. Six groups worked. Four used one grafted product apiece. At 50 products I held 38 fixed and searched the other twelve by breadth-first search modulo two, identifying states up to product order. The twelve slots are 1, 9–17, 29 and 53. Two of them, 13 and 53, still contain their original grafted terms. A pair sharing two factors gives a possible reduction. I then searched the sign choices and checked the moves over the integers.

Each entry of `steps` ends in a reduction. The first six use seven flips each. The last uses thirteen, for **55 flips and seven reductions**. These are construction moves. Only the gates of the final program count toward 156.

A flip `[a,b,i,j,s]` shares role $i$, with $s$ equal to $+1$ or $-1$. Write $x,y$ for the factors at stable slots $a,b$, with $x_i=\epsilon y_i$. For the remaining role $k$, update

$$
x_j \leftarrow x_j+s y_j, \qquad y_k \leftarrow y_k-s\epsilon x_k.
$$

The cross terms cancel. A reduction `[a,b,i,s]` combines two terms agreeing up to sign on the other roles. Replace $x_i$ by $x_i+s y_i$ and retire slot $b$. The sign is the product of the two alignment signs. Surviving slots keep their labels.

### 4. Change binary coordinates and solve the signs again

The path supplies a **binary support** for the final search. I screened triples of bases by lower bounds on the number of additions, then tried lifting promising supports to signed integer formulas. The recipe records one successful choice. The integer signs along the path need not survive the basis change. Sort the product triples by their three support masks, with the first row-major entry in bit zero. Each list in `bases` gives four row masks of a binary basis, denoted $P,Q,R$. Write $P^*=P^{-\top}$ for its dual. Transform the three coefficient matrices by

$$
U' = P^* U (Q^*)^{\top}, \qquad
V' = Q V (R^*)^{\top}, \qquad
T' = P T R^{\top}.
$$

For each nonzero coefficient introduce a sign bit. Fix the first sign of U and V in each product positive by moving signs into T. If $m$ contributions must sum to $h$ in one tensor cell, exactly $(m-h)/2$ must be negative. Taking the parity gives a linear equation on the sign bits. This works for both the graft and the final lift. Gaussian elimination with the remaining free bits set to zero succeeds here. **Always check the integer sum** since the parity equations alone only ensure agreement modulo four.

The `gates` lists record signed pairs of earlier wires. For example, the first U pair `[-1, 2]` creates wire 17 as $A_{12}-A_{11}$. Each pair appends one new wire. U and V start with the 16 entries of their respective inputs. W starts with the 49 products. [The builder](../../rebuild.py) locates the required taps in these wires and exports the program in ordinary input coordinates, with all 74 output gates included.

## Check the public sources

The offline comparison uses a small fact about the two reference programs. For each factor list, the 49 directions up to sign are all pairwise Kronecker products of seven 2×2 directions with themselves. [verify.py](verify.py) gives these generators. They describe the individual lists, without specifying how the factors are paired into products.

The optional check verifies the SHA-256 of each original file, replays the first 64 moves of the path, expands both reference programs and compares all six direction multisets. It also checks the reference tensors over the integers. The script never downloads or executes third-party code.

Use a fresh directory for the sources. The catalogue file has the **same filename** as this example and different contents.

```sh
refs=$(mktemp -d)
raw=https://raw.githubusercontent.com
curl -fLsS "$raw/dronperminov/flip-graph-paths/8e8c5f9be66633fca53b2bfa7b2ff5735c4dad74/data/paths/4x4x4/4x4x4_m49_ZT_nearest.json" -o "$refs/4x4x4_m49_ZT_nearest.json"
curl -fLsS "$raw/dronperminov/FastMatrixMultiplication/8e63d7055ba069f383fd67d16b3e4ac46bfc4828/schemes/results/addition_reduced_ZT/4x4x4_m49_cr156_cn474_ZT_reduced.json" -o "$refs/4x4x4_m49_cr156_cn474_ZT_reduced.json"
for leg in L R P
do
    file="4x4x4_49_156_${leg}.slp"
    curl -fLsS "$raw/jgdumas/plinopt/71b73568df83a52956e5050e9cc8a4f69c2da9d1/data/$file" -o "$refs/$file"
done
python3.15 -I -S -B "$example/verify.py" --sources "$refs"
```

The construction uses Andrew Perminov’s [flip-graph path](https://github.com/dronperminov/flip-graph-paths/blob/8e8c5f9be66633fca53b2bfa7b2ff5735c4dad74/data/paths/4x4x4/4x4x4_m49_ZT_nearest.json). The comparisons use his [catalogue schedule](https://github.com/dronperminov/FastMatrixMultiplication/blob/8e63d7055ba069f383fd67d16b3e4ac46bfc4828/schemes/results/addition_reduced_ZT/4x4x4_m49_cr156_cn474_ZT_reduced.json) and the PLinOpt [left](https://github.com/jgdumas/plinopt/blob/71b73568df83a52956e5050e9cc8a4f69c2da9d1/data/4x4x4_49_156_L.slp), [right](https://github.com/jgdumas/plinopt/blob/71b73568df83a52956e5050e9cc8a4f69c2da9d1/data/4x4x4_49_156_R.slp) and [output](https://github.com/jgdumas/plinopt/blob/71b73568df83a52956e5050e9cc8a4f69c2da9d1/data/4x4x4_49_156_P.slp) programs. I used SMRT and OpenAI Codex to explore the construction and prepare these checks.
