"""Compare ordered decompositions over Q. See METHODS.md for the action tested."""
import argparse
from collections import Counter
from pathlib import Path

import check
import rebuild
import verify


def rank(row, width):
    """Exact row rank of a flattened matrix by integer elimination."""
    pivots = {}
    for start in range(0, len(row), width):
        v = row[start:start + width]
        for i in range(width):
            if v[i]:
                if i not in pivots:
                    pivots[i] = v
                    break
                p = pivots[i]
                v = [p[i]*x - v[i]*y for x, y in zip(v, p, strict=True)]
    return len(pivots)


def ranks(maps, shape):
    _, k, n = shape
    return Counter((rank(u, k), rank(v, n), rank(t, n))
                   for u, v, t in zip(*maps, strict=True))


def multiplicities(maps):
    # For nonzero ternary factors the only proportional copies differ by sign.
    counts = []
    for leg in maps:
        rows = [min(tuple(row), tuple(-x for x in row)) for row in leg]
        sizes = Counter(rows)
        counts.append([sizes[row] for row in rows])
    return Counter(zip(*counts, strict=True))


def zero_counts(maps, shape):
    """For each U_i, count V_j with U_i V_j = 0, including j = i."""
    m, k, n = shape
    us, vs, _ = maps
    return [sum(all(sum(u[i*k+h] * v[h*n+j] for h in range(k)) == 0
                    for i in range(m) for j in range(n)) for v in vs)
            for u in us]


def shear_witness(original, candidate, spec):
    """Try only the recipe's invertible basis changes, omitting every flip."""
    if spec["origin"]["kind"] != "direct":
        return False
    rows = [[r[:] for r in leg] for leg in original]
    for move, axis, i, j, sign in spec["moves"]:
        if move == "shear":
            check.require(all(type(x) is int for x in (axis, i, j, sign))
                          and 0 <= axis < 3 and i != j and abs(sign) == 1
                          and 0 <= min(i, j) <= max(i, j) < spec["shape"][axis],
                          "invalid shear")
            rebuild.shear(rows, spec["shape"], axis, i, j, sign)
    return rows == candidate


def classify(old, new, spec):
    if old == new:
        return "unchanged", "same ordered factors"
    if shear_witness(old, new, spec):
        return "basis", "shears alone reproduce all factors"
    shape = spec["shape"]
    a, b = ranks(old, shape), ranks(new, shape)
    if a != b:
        triple = min((a-b).keys())
        return "inequivalent", f"rank triple {triple}: {a[triple]} vs {b[triple]}"
    a, b = multiplicities(old), multiplicities(new)
    if a != b:
        triple = min((a-b).keys())
        return "inequivalent", f"multiplicity triple {triple}: {a[triple]} vs {b[triple]}"
    x, y = zero_counts(old, shape), zero_counts(new, shape)
    if sum(x) != sum(y):
        return "inequivalent", f"zero products: {sum(x)} vs {sum(y)}"
    a, b = Counter(x), Counter(y)
    if a != b:
        count = min((a-b).keys())
        return "inequivalent", f"U rows with {count} zero products: {a[count]} vs {b[count]}"
    raise ValueError("no witness for " + spec["file"])


def compare(catalogue):
    data = verify.read_manifest()
    outcomes = {}
    zeros = {}
    for spec in data["results"]:
        key = spec["baseline"]
        source = data["sources"][key]
        path = (catalogue/source["path"]).resolve()
        verify.require(path.is_relative_to(catalogue.resolve()), "source outside catalogue")
        raw = path.read_bytes()
        verify.require(verify.sha(raw) == source["sha256"], "source hash mismatch")
        verify.require(source["rank"] == spec["rank"], "product count changed")
        check.verify_bytes(raw, spec["shape"], source["rank"], source["costs"])
        name = spec["file"]
        verify.require(Path(name).name == name, "unsafe name")
        result = (verify.ROOT/"schemes"/name).read_bytes()
        verify.check_one(result, spec)
        old, new = rebuild.source_maps(raw), rebuild.source_maps(result)
        category, reason = classify(old, new, spec)
        print(f"{name}  {category}  {reason}")
        verify.require(outcomes.setdefault(key, category) == category, "mixed outcomes for " + key)
        if key == "2x6x9":
            zeros["catalogue"] = sum(zero_counts(old, spec["shape"]))
            zeros[name] = sum(zero_counts(new, spec["shape"]))
    verify.require(len(zeros) == len(set(zeros.values())) == 3, "2x6x9 separation failed")
    for name, count in zeros.items():
        print(f"2x6x9  {name}  {count} zero products")
    totals = Counter(outcomes.values())
    print(f"{len(outcomes)} formats: {totals['unchanged']} unchanged, "
          f"{totals['basis']} basis-equivalent, {totals['inequivalent']} inequivalent.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalogue", type=Path, required=True)
    compare(parser.parse_args().catalogue)
