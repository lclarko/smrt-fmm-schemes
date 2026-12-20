"""Reconstruct the ordered factors and binary gates from a pinned catalogue and hints.

Requires only the Python standard library and the accompanying check.py.
Each wire is represented by a pair (zero-based index, sign).
The three matrices used internally have one row per multiplication.
The last has one coordinate per ordinary output, ordered i*n+j.
"""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path

import check
import verify

AXES = ((0, 1), (1, 2), (0, 2))


def require(test, detail):
    if not test:
        raise ValueError(detail)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def parse(data):
    return json.loads(data, object_pairs_hook=check.object_pairs, parse_constant=check.bad_constant)


def source_maps(raw):
    d = parse(raw)
    m, k, n = d["n"]
    r = d["m"]
    u, v, trace = (
        check.expand(check.parse_stage(d, key, width, rows))
        for key, width, rows in (("u", m*k, r), ("v", k*n, r), ("w", r, n*m))
    )
    w = [[trace[j*m+i][p] for i in range(m) for j in range(n)] for p in range(r)]
    return [u, v, w]


def plus(x, y, s):
    return [a+s*b for a, b in zip(x, y, strict=True)]


def flip(rows, role, i, j, sign):
    shared, first, second = (rows[(role+d) % 3] for d in range(3))
    polarity = 1 if shared[i] == shared[j] else -1
    require(shared[i] == [polarity*x for x in shared[j]], "unequal shared factors")
    first[i] = plus(first[i], first[j], sign)
    second[j] = plus(second[j], second[i], -sign*polarity)
    for row in [first[i], second[j]]:
        require(max(map(abs, row)) == 1, "invalid flip result")


def shear(rows, shape, axis, i, j, sign):
    # Apply L on the first incident leg and L^{-T} on the second.
    for leg in ((0, 2), (0, 1), (1, 2))[axis]:
        row_axis, col_axis = AXES[leg]
        height, width = shape[row_axis], shape[col_axis]
        for row in rows[leg]:
            for t in range(width if axis == row_axis else height):
                a, b = ((v*width+t if axis == row_axis else t*width+v) for v in (i, j))
                row[a] += sign * row[b]
                require(abs(row[a]) <= 1, "nonternary shear")
        i, j, sign = j, i, -sign


def project(rows, drop):
    """Delete column 3 of the 2x6x10 parent, eliminate two dependencies."""
    u, v, w = rows
    v, w = ([[x for j, x in enumerate(t) if j % 10 != 3] for t in leg] for leg in (v, w))
    require([i for i, row in enumerate(v) if not any(row)] == [19, 31], "V deletions")
    require([i for i, row in enumerate(w) if not any(row)] == [27, 29, 36, 41], "W deletions")
    require(drop in ([1, 6], [6, 15]), "unsupported elimination")
    for p in range(12):
        for q in range(18):
            def entry(slot):
                return u[slot][p]*w[slot][q]
            require(entry(4) == entry(6)+entry(40), "first dependence")
            require(entry(1)+entry(15)+entry(37) == 0, "second dependence")
    v[4], v[40] = plus(v[4], v[6], 1), plus(v[40], v[6], -1)
    other = next(i for i in drop if i != 6)
    for i in (1, 15, 37):
        if i != other:
            v[i] = plus(v[i], v[other], -1)
    removed = {19, 27, 29, 31, 36, 41, *drop}
    return [[row for i, row in enumerate(leg) if i not in removed] for leg in (u, v, w)]


def glue(block, parents, shape):
    """Embed each term with signed relabelling on the common dimensions."""
    rows = [[], [], []]
    cut = block["axis"]
    for part, src in enumerate(block["parts"]):
        matrices = parents[src["source"]]
        perm = src["orientation"]  # old axis number for each destination axis
        old = list(map(int, src["source"].split("x")))
        require(sorted(perm) == [0, 1, 2], "orientation")
        for role, (a, b) in enumerate(AXES):
            pair = tuple(sorted((perm[a], perm[b])))
            leg = AXES.index(pair)
            for term in matrices[leg]:
                out = [0]*(shape[a]*shape[b])
                for z, value in enumerate(term):
                    ij = divmod(z, old[pair[1]])
                    dest = [0, 0, 0]
                    for axis, pos in zip(pair, ij, strict=True):
                        dest[perm.index(axis)] = pos
                    if part == 0:
                        for axis in (a, b):
                            if axis != cut:
                                dest[axis] = block["permutations"][str(axis)][dest[axis]]
                                value *= block["signs"][str(axis)][dest[axis]]
                    else:
                        dest[cut] += block["split"]
                    out[dest[a]*shape[b]+dest[b]] = value
                rows[role].append(out)
    return rows


def factors(spec, parents):
    origin = spec["origin"]
    t = origin["kind"]
    if t == "blocks":
        rows = glue(origin, parents, spec["shape"])
    elif t == "delete":
        rows = project(parents[origin["source"]], origin["drop"])
    else:
        require(t == "direct", "unknown origin")
        rows = parents[origin["source"]]
    for typ, axis, i, j, s in spec["moves"]:
        require(all(type(v) is int for v in (axis, i, j, s)), "noninteger move")
        require(0 <= axis < 3 and abs(s) == 1 and i != j, "invalid move")
        end = spec["rank"] if typ == "flip" else spec["shape"][axis]
        require(0 <= i < end and 0 <= j < end, "move index")
        if typ == "flip":
            flip(rows, axis, i, j, s)
        else:
            require(typ == "shear", "unknown move")
            shear(rows, spec["shape"], axis, i, j, s)
    for role, (a, b) in enumerate(AXES):
        require(len(rows[role]) == spec["rank"], "rank")
        for row in rows[role]:
            require(len(row) == spec["shape"][a]*spec["shape"][b], "wrong width")
            require(max(map(abs, row)) == 1, "invalid factor")
    return rows


def key(row):
    # Balanced base 4096. For x + y = z, every difference digit is
    # at most 3*512 in magnitude. No nonzero such digit can vanish by carry.
    require(all(type(x) is int and abs(x) <= 512 for x in row), "coefficient range")
    return sum(x << (12*i) for i, x in enumerate(row))


def stage(rows, helpers):
    n = len(rows[0])
    inputs = [1 << (12*i) for i in range(n)]
    outputs = list(map(key, rows))
    allowed = set(inputs) | {abs(v) for v in outputs}
    for sparse in helpers:
        h = [0]*n
        for i, v in sparse:
            require(type(i) is int and 0 <= i < n and h[i] == 0 and v != 0, "helper index")
            h[i] = v
        x = abs(key(h))
        require(x and x not in allowed, "empty or redundant helper")
        allowed.add(x)
    graph = defaultdict(list)
    vals = sorted(allowed)
    for i, a in enumerate(vals):
        for b in vals[i:]:
            c = a+b
            if c in allowed:
                graph[a].append((b, c))
                graph[b].append((a, c))
                graph[c].append((a, b))
    todo = list(inputs)
    slots = {x: i for i, x in enumerate(inputs)}
    gates = []
    for x in todo:
        for y, z in graph[x]:
            if y not in slots:
                y, z = z, y
            if y not in slots or z in slots:
                continue
            ls = 1 if x+y == z or x-y == z else -1
            rs = 1 if x+y == z or y-x == z else -1
            require(ls*x+rs*y == z, "gate sign")
            gates.append([(slots[x], ls), (slots[y], rs)])
            slots[z] = len(slots)
            todo.append(z)
    require(len(slots) == len(allowed), "incomplete helper closure")
    return n, gates, [(slots[abs(t)], 1 if t > 0 else -1) for t in outputs]


def reverse(circuit):
    width, gates, taps = circuit
    r = len(taps)
    fresh = []
    uses = [[] for _ in range(width + len(gates))]
    for i, (v, s) in enumerate(taps):
        uses[v].append((i, s))

    def fold(terms):
        require(terms, "inactive wire during reversal")
        first = terms[0]
        for second in terms[1:]:
            fresh.append([first, second])
            first = (r+len(fresh)-1, 1)
        return first

    for j in reversed(range(len(gates))):
        v, s = fold(uses[width+j])
        for p, sign in gates[j]:
            uses[p].append((v, s*sign))
    outputs = [fold(terms) for terms in uses[:width]]
    require(len(fresh) == len(gates)+r-width, "output offset")
    return r, fresh, outputs


def build(spec, parents):
    maps = factors(spec, parents)
    u, v, wt = (stage(rows, extra) for rows, extra in zip(maps, spec["helpers"], strict=True))
    m, _, n = spec["shape"]
    r = spec["rank"]
    naive = sum(sum(map(abs, row)) for leg in maps for row in leg)-2*r-m*n
    doc = dict(n=spec["shape"], m=r, z2=False, complexity=dict(naive=naive, reduced=sum(spec["costs"])))
    for name, (_, gates, taps), charged in zip("uvw", (u, v, reverse(wt)), spec["costs"], strict=True):
        require(len(gates) == charged, "wrong gate count")
        if name == "w":
            taps = [taps[i*n+j] for j in range(n) for i in range(m)]

        def encode(terms):
            return [dict(index=k, value=s) for k, s in terms]

        doc[name+"_fresh"] = [encode(gate) for gate in gates]
        doc[name] = [encode([tap]) for tap in taps]
    return (json.dumps(doc, ensure_ascii=True, indent=2, sort_keys=True) + "\n").encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalogue", type=Path, required=True, help="pinned catalogue checkout")
    parser.add_argument("--emit", type=Path, help="optional new directory for the rebuilt files")
    args = parser.parse_args()
    manifest = verify.read_manifest()
    require(len(manifest["results"]) == manifest["count"] > 0, "empty or truncated recipes")
    if args.emit:
        args.emit.mkdir(exist_ok=False)
    inputs = {}
    for name, s in manifest["sources"].items():
        path = args.catalogue/s["path"]
        require(path.resolve().is_relative_to(args.catalogue.resolve()), "source outside catalogue")
        raw = path.read_bytes()
        require(digest(raw) == s["sha256"], "source hash mismatch "+name)
        header = f"blob {len(raw)}".encode("ascii") + bytes([0])
        require(hashlib.sha1(header + raw).hexdigest() == s["blob"], "Git blob mismatch "+name)
        result = check.verify_bytes(raw, list(map(int, name.split("x"))), s["rank"], s["costs"])
        require(result["naive"] == s["naive"], "source expanded price")
        inputs[name] = raw
    names = set()
    for spec in manifest["results"]:
        name = spec["file"]
        require(name not in names and Path(name).name == name and name.endswith("_reduced.json"), "name")
        names.add(name)
        origin = spec["origin"]
        parents = ([item["source"] for item in origin["parts"]] if origin["kind"] == "blocks"
                   else [origin["source"]])
        require(spec["parents"] == parents, "parent list")
        if origin["kind"] == "direct":
            require(parents == [spec["baseline"]], "direct source and baseline differ")
        if origin["kind"] == "delete":
            require(parents == ["2x6x10"] and spec["baseline"] == "2x6x9", "projection dimensions")
        data = build(spec, {s: source_maps(inputs[s]) for s in spec["parents"]})
        require(digest(data) == spec["sha256"], "rebuild mismatch "+name)
        verify.check_one(data, spec)
        base = manifest["sources"][spec["baseline"]]
        require(sum(spec["costs"]) < sum(base["costs"]) and spec["rank"] == base["rank"], "comparison")
        require([move for step in spec["stages"] for move in step["steps"]] == spec["moves"],
                "inconsistent move list")
        require(spec["stages"][-1]["costs"] == spec["costs"], "inconsistent price")
        if args.emit:
            with (args.emit/name).open("xb") as f:
                f.write(data)
        print("PASS", name, digest(data))
    print("Rebuilt", len(names), "files from", len(inputs), "pinned inputs.")


if __name__ == "__main__":
    main()
