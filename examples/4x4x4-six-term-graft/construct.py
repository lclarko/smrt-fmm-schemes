"""A complete 4x4x4 construction, from a seven-term seed to a reduced schedule.

Internally a product is (U, V, T), each a flat row-major vector. T is a
column of the ordinary output map. Only encode_schedule writes trace order.
"""
from collections import defaultdict
from functools import reduce
from itertools import combinations, product
from operator import xor
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import rebuild
from check import require

HERE = Path(__file__).resolve().parent
SHAPE = (4, 4, 4)
COSTS = (41, 41, 74)
FILENAME = "4x4x4_m49_cr156_cn474_ZT_reduced.json"


def sparse(entries, width):
    """Signed one-based coordinates of a nonzero ternary vector."""
    v = [0] * width
    for x in entries:
        require(type(x) is int and 1 <= abs(x) <= width, "invalid coordinate")
        require(v[abs(x)-1] == 0, "repeated coordinate")
        v[abs(x)-1] = 1 if x > 0 else -1
    require(any(v), "empty factor")
    return v


def schoolbook(n):
    e = [sparse([i+1], n*n) for i in range(n*n)]
    return [(e[n*i+k], e[n*k+j], e[n*i+j]) for i, j, k in product(range(n), repeat=3)]


def kron(a, b):
    """Kronecker product of two flattened 2 by 2 coefficient matrices."""
    return [a[2*(i//2)+j//2] * b[2*(i%2)+j%2] for i, j in product(range(4), repeat=2)]


def mask(v):
    return sum((x % 2) << i for i, x in enumerate(v))


def support(t):
    return tuple(map(mask, t))


def check_state(terms, size):
    rows = list(zip(*terms, strict=True))
    rebuild.validate_maps(rows, SHAPE, size)
    require(len(set(map(support, terms))) == size, "repeated binary product")


def seed_terms(recipe):
    return [[sparse(v, 4) for v in t] for t in recipe["seed"]]


def start(recipe):
    seed = seed_terms(recipe)
    require(len(seed) == 7 and all(len(t) == 3 for t in seed), "bad seed dimensions")
    require(rebuild.tensor(seed) == rebuild.tensor(schoolbook(2)), "invalid seed")
    terms = [[kron(a, b) for a, b in zip(s, t)] for s in seed for t in schoolbook(2)]
    check_state(terms, 56)
    return dict(enumerate(terms, 1))


def combinations_by_sum(vectors):
    """XOR sum -> a bit mask selecting one subset giving that sum."""
    result = {0: 0}
    for i, v in enumerate(vectors):
        result.update({x ^ v: bits | (1 << i) for x, bits in result.items()})
    return result


def replacements(block):
    """Generate six-term binary replacements for this five-dimensional slice case.

    Keep V and T in their original spans and use independent opposite pairs.
    Each 16 by 16 outer product is packed in one 256-bit integer.
    """
    def pair(v, t):
        return sum(t << (16*i) for i in range(16) if v >> i & 1)

    binary = list(map(support, block))
    _, vs, ts = zip(*binary, strict=True)
    slices = [reduce(xor, (pair(v, t) for u, v, t in binary if u >> i & 1), 0)
              for i in range(16)]
    space = combinations_by_sum(slices).keys()
    require(len(binary) == 6 and len(space) == 32, "expected six products and slice rank five")

    # A six-dimensional extension of the slice span adds just one nonzero
    # coset. Group rank-one matrices by their least representative.
    groups = defaultdict(list)
    for v, t in product(combinations_by_sum(vs), combinations_by_sum(ts)):
        if v and t:
            p = pair(v, t)
            groups[min(p ^ x for x in space)].append((p, v, t))
    inside = groups.pop(0, [])
    for outside in groups.values():
        for basis in combinations(inside + outside, 6):
            coords = combinations_by_sum(p for p, v, t in basis)
            if len(coords) != 64:
                continue
            # The slices' coordinates in this basis give the missing U factors.
            rows = [coords[x] for x in slices]
            terms = []
            for j, (_, v, t) in enumerate(basis):
                u = sum(1 << i for i, row in enumerate(rows) if row >> j & 1)
                terms.append((u, v, t))
            if all(u for u, v, t in terms):
                yield sorted(terms)


def graft(state, recipe):
    changes = recipe["graft"]
    slots = [entry["slot"] for entry in changes]
    require(len(slots) == len(set(slots)) == 6 and
            all(type(i) is int and i in state for i in slots), "bad graft slots")
    old = [state[i] for i in slots]
    new = [[sparse(v, 16) for v in entry["factors"]] for entry in changes]
    check_state(new, 6)
    require(rebuild.tensor(old) == rebuild.tensor(new), "graft changes the tensor")
    chosen = list(map(support, new))
    options = list(replacements(old))
    original = set(map(support, old))
    require(sorted(len(set(t) - original) for t in options) == [0, 2, 2, 6, 6, 6],
            "unexpected binary replacement counts")
    require(chosen in options, "binary graft was not recovered")
    require(lift(chosen, rebuild.tensor(old)) == new, "signed graft was not recovered")

    # In each leg, the seven seed directions generate disjoint low-factor
    # subspaces modulo two. Check that every replacement leaves these groups.
    seed = seed_terms(recipe)
    low = [[(m >> j) & 1 for j in range(4)] for m in range(1, 16)]
    groups = [[{mask(kron(a, v)) for v in low} for a in s] for s in seed]
    for leg in zip(*groups):
        require(len(set.union(*leg)) == 7*15, "overlapping seed subspaces")
    for term in chosen:
        require(not any(all(x in space for x, space in zip(term, group)) for group in groups),
                "graft stayed in a seed group")
    state.update(zip(slots, new, strict=True))
    check_state(state.values(), 56)


def add(x, y, sign):
    return [a + sign*b for a, b in zip(x, y, strict=True)]


def alignment(x, y):
    if x == y:
        return 1
    require(x == [-a for a in y], "shared factors disagree")
    return -1


def move(state, step, *, reduce):
    a, b, role, *rest = step
    require(type(a) is type(b) is int and a != b and a in state and b in state,
            "invalid or retired slot")
    sign = rest[-1]
    require(type(sign) is int and sign in (-1, 1), "invalid sign")
    require(role in ("U", "V", "T"), "invalid role")
    i = "UVT".index(role)
    x, y = state[a], state[b]
    before = rebuild.tensor([x, y])
    if reduce:
        require(len(rest) == 1, "invalid reduction")
        j, k = (i+1) % 3, (i+2) % 3
        require(sign == alignment(x[j], y[j])*alignment(x[k], y[k]), "reduction sign")
        x[i] = add(x[i], y[i], sign)
        del state[b]
    else:
        require(len(rest) == 2 and rest[0] in ("U", "V", "T"), "invalid flip")
        j = "UVT".index(rest[0])
        require(i != j, "cannot change the shared factor")
        k = 3-i-j
        epsilon = alignment(x[i], y[i])
        x[j] = add(x[j], y[j], sign)
        y[k] = add(y[k], x[k], -epsilon*sign)
    require(before == rebuild.tensor([x] if reduce else [x, y]), "move changes the tensor")
    check_state(state.values(), len(state))


def follow(recipe):
    state = start(recipe)
    graft(state, recipe)
    require([len(s["flips"]) for s in recipe["steps"]] == [7]*6 + [13], "path lengths")
    for step in recipe["steps"]:
        for flip in step["flips"]:
            move(state, flip, reduce=False)
        move(state, step["reduce"], reduce=True)
    require(len(state) == 49 and rebuild.tensor(state.values()) == rebuild.tensor(schoolbook(4)),
            "wrong path endpoint")
    return sorted(map(support, state.values()))


def dual(basis):
    """Return the dual basis in F_2^4, in the given order."""
    require(len(basis) == 4 and all(type(x) is int and 0 < x < 16 for x in basis),
            "invalid basis vectors")
    lookup = {sum(((v & x).bit_count() % 2) << i for i, x in enumerate(basis)): v
              for v in range(16)}
    require(len(lookup) == 16, "singular basis")
    return [lookup[1 << i] for i in range(4)]


def transform(w, left, right):
    """Compute left * w * right^T modulo two, on row masks."""
    def bit(a, b):
        return sum(((w >> (4*i)) & b).bit_count() for i in range(4) if a >> i & 1) % 2
    return sum(bit(a, b) << (4*i+j) for i, a in enumerate(left) for j, b in enumerate(right))


def change_basis(terms, bases):
    a, b, c = bases
    da, db, dc = map(dual, bases)
    return [(transform(u, da, db), transform(v, b, dc), transform(t, a, c))
            for u, v, t in terms]


def lift(terms, goal):
    """Find signs modulo four, then require exact equality over the integers."""
    # A variable is one bit of an integer bitset. Fix the first sign of
    # each U and V to positive, absorbing both signs into T.
    variables = []
    count = 0
    cells = {}
    for term in terms:
        factors = []
        for role, bits in enumerate(term):
            flags = {}
            for j in range(16):
                if bits >> j & 1:
                    if role < 2 and not flags:
                        flags[j] = 0
                    else:
                        flags[j] = 1 << count
                        count += 1
            require(flags, "zero factor in transformed support")
            factors.append(flags)
        variables.append(factors)
        u, v, t = factors
        for i, j, k in product(u, v, t):
            cells.setdefault((i, j, k), []).append(u[i] ^ v[j] ^ t[k])

    # m signed contributions to coefficient h require (m-h)/2 negative ones.
    # Their parity gives one linear equation over F_2.
    pivots = {}
    for cell, summands in cells.items():
        diff = len(summands) - goal.get(cell, 0)
        require(diff % 2 == 0, "wrong binary support")
        rhs, row = (diff // 2) % 2, 0
        for flags in summands:
            row ^= flags
        while row:
            col = row.bit_length()-1
            if col not in pivots:
                pivots[col] = row, rhs
                break
            other, bit = pivots[col]
            row ^= other
            rhs ^= bit
        else:
            require(rhs == 0, "inconsistent sign constraints")

    # For this example the all-zero free assignment works. In general a
    # solution modulo four can fail the integer check below.
    negative = 0
    for col, (row, rhs) in sorted(pivots.items()):
        if (negative & row).bit_count() % 2 != rhs:
            negative |= 1 << col
    signed = [[[0 if i not in f else (-1 if f[i] & negative else 1) for i in range(16)]
               for f in factors] for factors in variables]
    check_state(signed, len(terms))
    require(rebuild.tensor(signed) == goal, "signs fail over the integers")
    return signed


def construct():
    recipe = rebuild.parse((HERE / "construction.json").read_bytes())
    terms = change_basis(follow(recipe), recipe["bases"])
    u, v, t = zip(*lift(terms, rebuild.tensor(schoolbook(4))), strict=True)
    gates = recipe["gates"]
    programs = [rebuild.ordered_stage(rows, gates[key])
                for rows, key in zip((u, v, list(zip(*t))), "uvw")]
    spec = {"shape": SHAPE, "rank": 49, "costs": COSTS}
    return rebuild.encode_schedule(spec, (u, v, t), programs)


if __name__ == "__main__":
    sys.stdout.buffer.write(construct())
