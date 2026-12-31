"""Replay the 22 shorter paths over the integers or modulo two."""
import argparse
import csv
from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RING = {0: "ZT", 2: "Z2"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique(pairs):
    result = dict(pairs)
    require(len(result) == len(pairs), "duplicate JSON field")
    return result


def reject(value):
    raise ValueError(f"unexpected number {value}")


def decode(raw):
    return json.loads(raw, object_pairs_hook=unique, parse_float=reject, parse_constant=reject)


def read(path):
    return decode(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def schoolbook(shape):
    m, k, n = shape
    def units(size):
        return [tuple(int(t == s) for t in range(size)) for s in range(size)]

    u, v, w = units(m*k), units(k*n), units(n*m)
    return [(u[i*k+h], v[h*n+j], w[j*m+i])
            for i in range(m) for j in range(n) for h in range(k)]


def tensor(terms, mod):
    """Sparse coefficients of the sum, with all absent coefficients zero."""
    coefficients = Counter()
    for term in terms:
        supports = [[(p, x) for p, x in enumerate(factor) if x] for factor in term]
        for (i, a), (j, b), (k, c) in product(*supports):
            coefficients[i, j, k] += a*b*c
    return {t: (x % mod if mod else x) for t, x in coefficients.items()
            if (x % mod if mod else x)}


def apply(terms, move, mod, ternary):
    """Change the two indicated live slots, compacting only after a reduction."""
    op = move["op"]
    base = {"op", "i", "j", "k", "index1", "index2"}
    scales = {"flip": {"scale"}, "reduce": {"scale1", "scale2"}}
    require(op in scales and base <= move.keys() <= base | scales[op], "operation fields")
    require(all(type(move[key]) is int for key in move if key != "op"), "integer fields")
    require(all(move.get(key, 1) in ((1,) if mod else (-1, 1)) for key in scales[op]), "scale")
    i, j, k = move["i"], move["j"], move["k"]
    p, q = move["index1"], move["index2"]
    require({i, j, k} == {0, 1, 2}, "role permutation")
    require(p != q and 0 <= p < len(terms) and 0 <= q < len(terms), "live indices")
    left, right = terms[p], terms[q]
    a, b = list(left), list(right)

    def add(x, scale, y):
        values = tuple(s + scale*t for s, t in zip(x, y, strict=True))
        return tuple(v % mod for v in values) if mod else values

    def equal(r, sign):
        return not any(add(a[r], -sign, b[r]))

    if op == "flip":
        scale = move.get("scale", 1)
        require(equal(i, scale), "unshared flip factor")
        a[j] = add(a[j], 1, b[j])
        b[k] = add(b[k], -scale, a[k])
        changed = [tuple(a), tuple(b)]
    else:
        s, t = move.get("scale1", 1), move.get("scale2", 1)
        require(any(equal(i, h*s) and equal(j, h*t) for h in (1, -1)), "reduction ratios")
        a[k] = add(a[k], s*t, b[k])
        changed = [tuple(a)]

    for term in changed:
        for factor in term:
            require(any(factor), "inactive factor")
            if ternary:
                require(all(-1 <= x <= 1 for x in factor), "coefficient outside {-1,0,1}")
    require(tensor([left, right], mod) == tensor(changed, mod), "local tensor changed")
    terms[p] = changed[0]
    if op == "flip":
        terms[q] = changed[1]
    else:
        del terms[q]


def replay(data, *, ternary=True):
    """Check each move and the endpoint. Loop keys ignore slot order only."""
    fields = {"dimension", "title", "path", "rank"}
    require(fields <= data.keys() <= fields | {"mod"}, "path fields")
    shape, mod = data["dimension"], data.get("mod", 0)
    require(len(shape) == 3 and all(type(d) is int and d > 0 for d in shape), "dimensions")
    require(type(mod) is int and mod in RING, "modulus")
    require(type(data["rank"]) is int and type(data["path"]) is list, "path and product count")
    terms = schoolbook(shape)
    m, k, n = shape
    target = {(u, v, (v % n)*m + u//k): 1 for u in range(m*k)
              for v in range(k*n) if u % k == v//n}
    require(tensor(terms, mod) == target, "schoolbook tensor")
    seen = {tuple(sorted(terms))}
    for step, move in enumerate(data["path"], 1):
        try:
            apply(terms, move, mod, ternary)
            key = tuple(sorted(terms))
            require(key not in seen, "repeated unordered state")
            seen.add(key)
        except ValueError as error:
            raise ValueError(f"{shape} {RING[mod]} step {step}: {error}") from error
    require(len(terms) == data["rank"], "final product count")
    require(tensor(terms, mod) == target, "final tensor")


def statistics(moves):
    drops = [index for index, move in enumerate(moves, 1) if move["op"] == "reduce"]
    require(drops, "no reductions")
    gap = max(b-a-1 for a, b in zip([0] + drops, drops))
    return len(moves), len(moves)-len(drops), len(drops), gap, len(moves)-drops[-1]


def upstream_inputs(folder):
    inputs = {}
    for line in (ROOT / "upstream.sha256").read_text().splitlines():
        code, name = line.split("  ")
        path = Path(name)
        require(path.parts[:2] == ("data", "paths") and ".." not in path.parts, name)
        require(name not in inputs and digest(folder/path) == code, f"upstream bytes {name}")
        data = read(folder/path)
        require(data["title"] == "nearest", name)
        replay(data, ternary=False)
        inputs[name] = data
    require(len(inputs) == 51, "source count")
    return inputs


def check_transfer(sources):
    """Map moves 9–16 of the binary 4×5×5 path to the 2×4×6 opening."""
    source = sources["data/paths/4x5x5/4x5x5_m76_Z2_nearest.json"]
    target = read(ROOT / "improvements/2x4x6/2x4x6_m39_Z2_nearest.json")
    slots = {1: 32, 3: 8, 6: 24, 8: 0, 51: 33, 53: 9, 56: 25, 58: 1}
    roles = (0, 2, 1)
    for index, move in enumerate(source["path"][8:16]):
        mapped = move.copy()
        for key in ("index1", "index2"):
            mapped[key] = slots[move[key]]
        for key in ("i", "j", "k"):
            mapped[key] = roles[move[key]]
        require(mapped == target["path"][index], f"transfer at move {index + 1}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--upstream", type=Path, help="optional unmodified flip-graph-paths checkout")
    args = parser.parse_args()
    sources = upstream_inputs(args.upstream) if args.upstream else {}
    if sources:
        print("Verified 51 source files against upstream.sha256 and replayed all 51.")
    counts, saved, shapes, paths = Counter(), Counter(), set(), set()
    steps = old = 0
    with (ROOT / "results.csv").open(encoding="utf-8", newline="") as file:
        for row in csv.DictReader(file):
            name = row["name"]
            shape = tuple(map(int, row["shape"].split("×")))
            key = "x".join(map(str, shape))
            rank, ring = int(row["rank"]), row["ring"]
            require(ring in RING.values(), "unknown ring")
            expected = f"{key}/{key}_m{rank}_{ring}_nearest.json"
            path = ROOT / "improvements" / expected
            require(name == "data/paths/" + expected and path not in paths, name)
            require(digest(path) == row["sha256"], name)
            data = read(path)
            replay(data)
            require(data["title"] == "nearest" and tuple(data["dimension"]) == shape, name)
            require(RING[data.get("mod", 0)] == ring and data["rank"] == rank, name)
            metrics = statistics(data["path"])
            require(metrics == tuple(int(row[k]) for k in ("steps", "flips", "red", "gap", "trailing")), name)
            prior = int(row["old"])
            require(prior > metrics[0] and prior - metrics[0] == int(row["saved"]), name)
            require(int(row["old_gap"]) > metrics[3], name)
            require(int(row["peak"]) == 1, name)
            if sources:
                before = sources[name]
                require(before["dimension"] == data["dimension"] and before["rank"] == rank, name)
                require(before.get("mod", 0) == data.get("mod", 0), name)
                stats = statistics(before["path"])
                require((stats[0], stats[3]) == (prior, int(row["old_gap"])), name)
            counts[ring] += 1
            saved[ring] += prior - metrics[0]
            steps += metrics[0]
            old += prior
            paths.add(path)
            shapes.add(shape)

    require(paths == set((ROOT / "improvements").rglob("*.json")), "path inventory")
    require(len(shapes) == 13 and counts == {"ZT": 13, "Z2": 9}, "format totals")
    require(saved == {"ZT": 146, "Z2": 54} and (old, steps) == (3308, 3108), "step totals")
    if sources:
        check_transfer(sources)
        print("Verified the eight-move transfer from 4×5×5 to 2×4×6 in Z2.")
    print(f"Verified {len(paths)} paths in {len(shapes)} formats. {steps} moves vs {old} in the table.")
    for ring in ("ZT", "Z2"):
        print(f"{ring}: {counts[ring]} paths, {saved[ring]} moves saved.")


if __name__ == "__main__":
    main()
