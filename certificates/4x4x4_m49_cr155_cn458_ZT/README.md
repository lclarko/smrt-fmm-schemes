# Why 155 additions are necessary for these 49 products

The [published 4×4 schedule](https://github.com/lclarko/smrt-fmm-schemes/blob/167cfc3779a6d51172296ec54519af9b2c642bd242cf74d76fb0ca4c54b50d34/schemes/1.2/4x4x4_m49_cr155_cn458_ZT_reduced.json) attains **40 + 41 + 74 = 155** additions and subtractions. This is the exact minimum for its three fixed integer linear maps in ordinary coordinates. Any rewiring of those maps, including different intermediate sums, costs at least as much. Other decompositions of 4×4 multiplication remain open.

## Run the check

The [checker](verify.py) reads the schedule from `schemes/1.2/`. From the repository root run

```sh
python3.15 -I -S -B certificates/4x4x4_m49_cr155_cn458_ZT/verify.py
```

The checker uses only the Python standard library. It checks the schedule's SHA-256, expands the signed expressions, counts the operations and verifies all 4,096 coefficients of matrix multiplication over the integers. It then checks five small sets of forms used in the proof below. No optimizer, solver or network access is needed.

## What is fixed

The left and right maps U and V each take 16 entries to the 49 operands in the file's product order. The output map W takes the 49 formal products to 16 ordinary output entries. The file stores output entry Cᵢⱼ at position 4j+i with zero-based indices. The checker restores ordinary order once.

Each map has its own circuit. A gate adds or subtracts two signed values, including repeated operands, at cost one. Signs, copies and reuse are free. Intermediate integer coefficients are unrestricted. Every listed sum of k terms costs k−1. The 49 products are counted separately.

## A lower bound from the first gate

Reduce any integer circuit modulo two. Each gate becomes XOR. A 16-bit mask now specifies a linear form. Each of the 16 input masks has a single bit set. Call the union of the input masks and the required output masks C. Every distinct required mask outside the inputs needs its own gate. Call a nonzero mask outside C a *helper*.

Choose a group S of required masks containing no input. The checker tests that **no two masks in C outside S have an XOR in S**. Consider the first gate that produces any member of S. Its operands cannot already be in S. A zero operand would require the other operand to be in S. Therefore at least one operand must be a helper.

If the whole circuit uses only one distinct helper h, both operands cannot be h, since their XOR would be zero. Thus h must belong to the following set for **every** group tested on that stage.

    D(S) = {s XOR x  |  s belongs to S and x belongs to C outside S}

Three groups suffice to show why the right stage needs two helpers. The groups below use **one-based product numbers**, in the order of the published file. For the output stage use the 49 rows of the transpose of W.

| Stage | Product numbers specifying S | Size of D(S) |
|---|---|---:|
| U | 9, 12, 13, 14, 23, 26, 27, 28, 37, 40, 41, 42, 44, 47, 48, 49 | 516 |
| V | 3, 4, 5, 6, 17, 18, 20, 21 | 340 |
| V | 8, 9, 12, 13, 22, 26, 27, 28 | 331 |
| V | 29, 31, 33, 35, 43, 44, 47, 48 | 326 |
| Wᵀ | 10, 11 | 104 |

The three sets D(S) for V have **empty intersection**. One helper cannot serve all three. The U and Wᵀ groups each force at least one helper. All five checks allow every possible gate order.

| Forward map | Distinct non-input targets | Helpers required, at least | Lower bound |
|---|---:|---:|---:|
| U | 39 | 1 | 40 |
| V | 39 | 2 | 41 |
| Wᵀ | 40 | 1 | 41 |

## Why direct output costs at least 74

Delete dead gates from a circuit for W and let c be the number left. Reverse the circuit to compute Wᵀ. Start one variable at each of the 16 output taps. Moving backwards, sum the contributions arriving at each wire and pass the result to its operands with the original signs. This gives the coefficient of each input in the weighted sum of the outputs, exactly Wᵀ.

There are 2c operand occurrences and 16 output taps. Every column of W is nonzero, so every circuit for this fixed map must use all 49 inputs. Each input and each live gate therefore receives at least one contribution. Summing k contributions costs k−1, so the reverse circuit needs at most

    (2c + 16) − (c + 49) = c − 33

gates. Since Wᵀ requires at least 41, direct W requires at least 74.

The three lower bounds add to 155. The signed schedule attains each bound, proving the claim.
