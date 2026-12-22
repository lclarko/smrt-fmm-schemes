"""Verify the published 4x4 schedule and its fixed-map minimum. Standard library only."""
from hashlib import sha256
from itertools import product
from json import loads
from pathlib import Path

SCHEDULE = "4x4x4_m49_cr155_cn458_ZT_reduced.json"
SHA256 = "ad957c094f8e02bc5c04c1c21e4de88dddad92d8444b6405113127ffed8cfbe0"

# One-based product numbers in the published order. See the first-gate argument.
LEFT = [[9, 12, 13, 14, 23, 26, 27, 28, 37, 40, 41, 42, 44, 47, 48, 49]]
RIGHT = [
    [3, 4, 5, 6, 17, 18, 20, 21],
    [8, 9, 12, 13, 22, 26, 27, 28],
    [29, 31, 33, 35, 43, 44, 47, 48],
]
OUTPUT_TRANSPOSE = [[10, 11]]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def expand(data, key, inputs, outputs):
    """Replay signed expressions exactly, charging every operand after the first."""
    wires = [[int(i == j) for j in range(inputs)] for i in range(inputs)]
    cost = 0

    def evaluate(row):
        nonlocal cost
        require(len(row) > 0, "empty expression")
        cost += len(row) - 1
        result = [0] * inputs
        for term in row:
            index, sign = term["index"], term["value"]
            require(type(index) is int and 0 <= index < len(wires), "invalid reference")
            require(type(sign) is int and sign in (-1, 1), "invalid sign")
            for j, value in enumerate(wires[index]):
                result[j] += sign * value
        return result

    for row in data[key + "_fresh"]:
        wires.append(evaluate(row))
    require(len(data[key]) == outputs, "wrong output count")
    return [evaluate(row) for row in data[key]], cost


def check_product(u, v, w):
    """Coefficient of A[a] times B[b] in C[c], with all indices row-major."""
    for a, b, c in product(range(16), repeat=3):
        expected = int(a % 4 == b // 4 and c == 4 * (a // 4) + b % 4)
        actual = sum(u[p][a] * v[p][b] * w[c][p] for p in range(49))
        require(actual == expected, f"wrong coefficient at {a}, {b}, {c}")


def xor_set(a, b):
    return {x ^ y for x in a for y in b}


def lower_bound(name, rows, groups):
    """Check the finite facts in the proof. Each row encodes one required form."""
    for row in rows:
        require(len(row) == 16 and any(row) and set(row) <= {-1, 0, 1}, "bad factor")
    masks = [sum((x % 2) << j for j, x in enumerate(row)) for row in rows]
    targets = set(masks)
    require(len(masks) == len(targets) == 49, "expected 49 distinct forms")
    units = {1 << j for j in range(16)}
    core = units | targets
    mandatory = len(targets - units)
    candidates = []
    for group in groups:
        require(all(1 <= p <= 49 for p in group), "bad product number")
        inside = {masks[p - 1] for p in group}
        require(inside and not inside & units, "group needs non-input forms")
        outside = core - inside
        require(not inside & xor_set(outside, outside), "group can be entered directly")
        candidates.append(xor_set(inside, outside))

    # Each group forces a helper. A sole helper would have to work for all groups.
    common = set.intersection(*candidates)
    helpers = 1 if common else 2
    sizes = ", ".join(str(len(s)) for s in candidates)
    print(f"{name:<13} {mandatory:>8} {helpers:>8} {sizes:>16} {len(common):>12}")
    return mandatory + helpers


def main():
    root = Path(__file__).resolve().parents[2]
    raw = (root / "schemes" / "1.2" / SCHEDULE).read_bytes()
    require(sha256(raw).hexdigest() == SHA256, "schedule differs from the published file")
    data = loads(raw)
    require(data["n"] == [4, 4, 4] and data["m"] == 49 and data["z2"] is False, "format")
    u, left = expand(data, "u", 16, 49)
    v, right = expand(data, "v", 16, 49)
    trace, output = expand(data, "w", 49, 16)
    w = [trace[4*j + i] for i in range(4) for j in range(4)]
    check_product(u, v, w)
    print("All 4096 integer coefficients agree, including the 4032 required zeros.")
    print("Stage         Required  Helpers       Set sizes       Common")

    lower_u = lower_bound("U", u, LEFT)
    lower_v = lower_bound("V", v, RIGHT)
    lower_t = lower_bound("W transpose", list(zip(*w)), OUTPUT_TRANSPOSE)
    lower = (lower_u, lower_v, lower_t + 49 - 16)
    require(lower == (left, right, output), "the lower and upper bounds differ")
    require(data["complexity"]["reduced"] == sum(lower), "incorrect stated cost")
    print(f"Direct W needs at least {lower_t} + (49 - 16) = {lower[2]} gates.")
    print(f"PASS  49 active products. Fixed-map minimum = {left} + {right} + {output} = {sum(lower)}.")


if __name__ == "__main__":
    main()
