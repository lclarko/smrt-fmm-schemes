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


def flip(rows, role, i, j, sign, *, bound=1):
    shared, first, second = (rows[(role+d) % 3] for d in range(3))
    polarity = 1 if shared[i] == shared[j] else -1
    require(shared[i] == [polarity*x for x in shared[j]], "unequal shared factors")
    first[i] = plus(first[i], first[j], sign)
    second[j] = plus(second[j], second[i], -sign*polarity)
    for row in [first[i], second[j]]:
        require(0 < max(map(abs, row)) <= bound, "invalid flip result")


def shear(rows, shape, axis, i, j, sign, *, bound=1):
    # Apply L on the first incident leg and L^{-T} on the second.
    for leg in ((0, 2), (0, 1), (1, 2))[axis]:
        row_axis, col_axis = AXES[leg]
        height, width = shape[row_axis], shape[col_axis]
        for row in rows[leg]:
            for t in range(width if axis == row_axis else height):
                a, b = ((v*width+t if axis == row_axis else t*width+v) for v in (i, j))
                row[a] += sign * row[b]
                require(abs(row[a]) <= bound, "shear exceeds coefficient bound")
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


def glue(block, parents, shape, parent_shapes=None):
    """Embed each term with signed relabelling on the common dimensions."""
    rows = [[], [], []]
    cut = block["axis"]
    for part, src in enumerate(block["parts"]):
        matrices = parents[src["source"]]
        perm = src["orientation"]  # old axis number for each destination axis
        old = (parent_shapes[part] if parent_shapes is not None
               else list(map(int, src["source"].split("x"))))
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
    return assemble(spec, factors(spec, parents))


def assemble(spec, maps):
    u, v, wt = (stage(rows, extra) for rows, extra in zip(maps, spec["helpers"], strict=True))
    return encode_schedule(spec, maps, (u, v, reverse(wt)))


def encode_schedule(spec, maps, programs):
    m, _, n = spec["shape"]
    r = spec["rank"]
    naive = sum(sum(map(abs, row)) for leg in maps for row in leg)-2*r-m*n
    doc = dict(n=spec["shape"], m=r, z2=False, complexity=dict(naive=naive, reduced=sum(spec["costs"])))
    for name, (_, gates, taps), charged in zip("uvw", programs, spec["costs"], strict=True):
        require(len(gates) == charged, "wrong gate count")
        if name == "w":
            taps = [taps[i*n+j] for j in range(n) for i in range(m)]

        def encode(terms):
            return [dict(index=k, value=s) for k, s in terms]

        doc[name+"_fresh"] = [encode(gate) for gate in gates]
        doc[name] = [encode([tap]) for tap in taps]
    return (json.dumps(doc, ensure_ascii=True, indent=2, sort_keys=True) + "\n").encode("ascii")


def tensor(terms):
    """Sparse integer tensor, including cancellation of zero coefficients."""
    values = defaultdict(int)
    for u, v, t in terms:
        for a, x in enumerate(u):
            if x:
                for b, y in enumerate(v):
                    if y:
                        for c, z in enumerate(t):
                            if z:
                                values[a, b, c] += x*y*z
    return {index: v for index, v in values.items() if v}


def validate_maps(rows, shape, r):
    require(len(rows) == 3, "three factors")
    for leg, (a, b) in zip(rows, AXES, strict=True):
        require(len(leg) == r, "wrong term count")
        for row in leg:
            require(type(row) is list and len(row) == shape[a]*shape[b], "wrong term dimensions")
            require(all(type(v) is int and v in (-1, 0, 1) for v in row) and any(row),
                    "zero or nonternary factor")


def dense(raw, source):
    """Read one expanded U,V,W triple per product, with W in trace order."""
    doc = parse(raw)
    m, k, n = shape = source["shape"]
    r = source["rank"]
    if source["kind"] == "ternary":
        require(type(doc["nnz"]) is int and doc["nnz"] == source["naive"]+2*r+m*n, "ternary support")
        require("z2" not in doc and "m" not in doc and "n" not in doc, "ambiguous ternary header")
        doc = dict(doc, n=doc["dimension"], m=doc["rank"], z2=False)
    require(doc["z2"] is False and type(doc["m"]) is int and doc["m"] == r, "dense source rank")
    require(doc["n"] == shape and all(type(x) is int for x in doc["n"]), "dense dimensions")
    rows = [doc[leg] for leg in "uvw"]
    validate_maps(rows, shape, r)
    rows[2] = [[t[j*m+i] for i in range(m) for j in range(n)] for t in rows[2]]
    count = sum(sum(map(abs, v)) for leg in rows for v in leg)-2*r-m*n
    require(count == source["naive"], "dense expanded count")
    if "complexity" in doc:
        require(type(doc["complexity"]) is int and doc["complexity"] == count, "dense declaration")
    expected = {(i*k+l, l*n+j, i*n+j): 1 for i in range(m) for j in range(n) for l in range(k)}
    require(tensor(zip(*rows, strict=True)) == expected, "invalid dense product tensor")
    return rows


def integer_source(raw, source):
    """Authenticate an integral factorization and replay its conversion to ternary."""
    doc = parse(raw)
    m, k, n = shape = source["shape"]
    rank = source["rank"]
    require(doc["z2"] is False and type(doc["m"]) is int and doc["m"] == rank,
            "integer source rank")
    require(doc["n"] == shape and all(type(x) is int for x in doc["n"]), "integer dimensions")
    rows = [doc[leg] for leg in "uvw"]
    for leg, width in zip(rows, (m*k, k*n, n*m), strict=True):
        require(type(leg) is list and len(leg) == rank, "integer term count")
        for row in leg:
            require(type(row) is list and len(row) == width and any(row)
                    and all(type(x) is int for x in row), "integer factor")
    rows[2] = [[t[j*m+i] for i in range(m) for j in range(n)] for t in rows[2]]
    values = [abs(x) for leg in rows for row in leg for x in row if x]
    require(len(values) == source["support"] and max(values) == source["maximum"] <= 48,
            "integer support or magnitude")
    # This field in the source counts nonzeros, with no charge for magnitudes.
    require(type(doc["complexity"]) is int and doc["complexity"] == len(values)-2*rank-m*n,
            "integer source declaration")
    expected = {(i*k+h, h*n+j, i*n+j): 1 for i in range(m) for h in range(k) for j in range(n)}
    require(tensor(zip(*rows, strict=True)) == expected, "integer source tensor")
    apply_moves(rows, shape, source["conversion"], bound=48)
    validate_maps(rows, shape, rank)
    require(tensor(zip(*rows, strict=True)) == expected, "converted tensor")
    return rows


def assign_signs(rows, changes):
    """Negate specified nonzero factor entries. Verify the entire signed identity."""
    original = tensor(zip(*rows, strict=True))
    negate_entries(rows, changes)
    require(tensor(zip(*rows, strict=True)) == original, "sign changes broke tensor")


def negate_entries(rows, changes):
    require(type(changes) is list and len(changes) == 3 and any(changes), "sign changes")
    for leg, updates in zip(rows, changes, strict=True):
        require(type(updates) is list, "sign update list")
        previous = -1
        for slot, indices in updates:
            require(type(slot) is int and previous < slot < len(leg), "sign slot")
            require(type(indices) is list and indices and indices == sorted(set(indices)),
                    "sign coordinates")
            previous = slot
            for i in indices:
                require(type(i) is int and 0 <= i < len(leg[slot]) and abs(leg[slot][i]) == 1,
                        "sign update outside support")
                leg[slot][i] *= -1


def signed_support(rows, shape, op):
    """Check the binary path, then the signed factors over the integers."""
    original = tensor(zip(*rows, strict=True))
    for leg in rows:
        for row in leg:
            row[:] = [abs(v) for v in row]
    for kind, axis, i, j in op["steps"]:
        require(kind in ("flip", "shear") and all(type(k) is int for k in (axis, i, j))
                and 0 <= axis < 3 and i != j, "invalid binary move")
        bound = len(rows[0]) if kind == "flip" else shape[axis]
        require(min(i, j) >= 0 and max(i, j) < bound, "binary move index")
        if kind == "flip":
            require(rows[axis][i] == rows[axis][j], "unequal binary factors")
            for role, dest, src in [((axis+1) % 3, i, j), ((axis+2) % 3, j, i)]:
                first, second = rows[role][dest], rows[role][src]
                first[:] = [x ^ y for x, y in zip(first, second, strict=True)]
                require(any(first), "zero binary factor")
        else:
            for role in ((0, 2), (0, 1), (1, 2))[axis]:
                x, y = AXES[role]
                width = shape[y]
                for row in rows[role]:
                    if x == axis:
                        for t in range(width):
                            row[i*width+t] ^= row[j*width+t]
                    else:
                        for t in range(shape[x]):
                            row[t*width+i] ^= row[t*width+j]
                i, j = j, i
    negate_entries(rows, op["negative"])
    require(tensor(zip(*rows, strict=True)) == original, "invalid signed lift")


def load_sources(catalogue, manifest):
    sources = {}
    for key, src in manifest["sources"].items():
        path = (catalogue/src["path"]).resolve()
        require(path.is_relative_to(catalogue.resolve()), "source outside catalogue")
        raw = path.read_bytes()
        header = f"blob {len(raw)}".encode("ascii") + bytes([0])
        require(digest(raw) == src["sha256"] and hashlib.sha1(header + raw).hexdigest() == src["blob"],
                "source identity mismatch " + key)
        if src["kind"] in ("dense", "ternary"):
            rows = dense(raw, src)
        elif src["kind"] == "integer":
            rows = integer_source(raw, src)
        else:
            report = check.verify_bytes(raw, src["shape"], src["rank"], src["costs"])
            require(report["naive"] == src["naive"], "expanded price " + key)
            rows = source_maps(raw)
        sources[key] = src["shape"], rows
    return sources


def select(rows, shape, keep, axes):
    """Restrict each axis, drop zero products in order and reorient the result."""
    require(len(keep) == 3 and all(type(v) is int for v in axes) and sorted(axes) == [0, 1, 2],
            "axis order")
    for d, cols in zip(shape, keep, strict=True):
        require(type(cols) is list and cols and len(cols) == len(set(cols)), "empty or repeated index")
        require(all(type(x) is int and 0 <= x < d for x in cols), "selection out of range")
    projected = []
    for a, b in AXES:
        i, j = axes[a], axes[b]
        old = tuple(sorted((i, j)))
        width = shape[old[1]]
        positions = [u*width+v if i < j else v*width+u for u in keep[i] for v in keep[j]]
        projected.append([[row[p] for p in positions] for row in rows[AXES.index(old)]])
    live = [i for i, t in enumerate(zip(*projected, strict=True)) if all(map(any, t))]
    require(live, "empty restriction")
    return [len(keep[i]) for i in axes], [[leg[i] for i in live] for leg in projected]


def columns(rows, shape, parts):
    """Place selected column blocks side by side, with a common left input."""
    m, k, _ = shape
    n = sum(map(len, parts))
    out = [[], [], []]
    offset = 0
    for cols in parts:
        keep = [list(range(m)), list(range(k)), cols]
        _, block = select(rows, shape, keep, [0, 1, 2])
        out[0].extend(block[0])
        for role, height in [(1, k), (2, m)]:
            for row in block[role]:
                aligned = [0]*(height*n)
                for i in range(height):
                    aligned[i*n+offset:i*n+offset+len(cols)] = row[i*len(cols):(i+1)*len(cols)]
                out[role].append(aligned)
        offset += len(cols)
    return [m, k, n], out


def replace_four(rows, shape, op):
    slots, inserted = op["slots"], op["terms"]
    require(len(slots) == len(set(slots)) == len(inserted) == 4, "four distinct slots")
    require(all(type(t) is int and 0 <= t < len(rows[0]) for t in slots), "replacement index")
    validate_maps(list(zip(*inserted, strict=True)), shape, 4)
    removed = [[leg[t] for leg in rows] for t in slots]
    require(tensor(removed) == tensor(inserted), "unequal four-term sums")
    for t, term in zip(slots, inserted, strict=True):
        for leg, v in zip(rows, term, strict=True):
            leg[t] = v[:]
    supports = {tuple(tuple(map(abs, v)) for v in term) for term in zip(*rows, strict=True)}
    require(len(supports) == len(rows[0]), "binary collision after replacement")


def basis(rows, shape, axis, a, b):
    """Apply I + a b^t and its inverse transpose I - b a^t on incident legs."""
    require(type(axis) is int and 0 <= axis < 3, "basis axis")
    for vector in (a, b):
        require(vector and len({i for i, _ in vector}) == len(vector), "basis support")
        require(all(type(i) is int and 0 <= i < shape[axis] and
                    type(s) is int and abs(s) == 1 for i, s in vector), "basis entries")
    require({i for i, _ in a}.isdisjoint(i for i, _ in b), "overlapping basis supports")
    for leg in ((0, 2), (0, 1), (1, 2))[axis]:
        first, second = AXES[leg]
        height, width = shape[first], shape[second]
        step, stride, count = (width, 1, width) if axis == first else (1, width, height)
        for row in rows[leg]:
            for i in range(count):
                base = stride*i
                delta = sum(sign*row[base + step*j] for j, sign in b)
                for j, sign in a:
                    row[base + step*j] += sign*delta
            require(max(map(abs, row)) == 1, "invalid basis result")
        a, b = [(j, -sign) for j, sign in b], a


def apply_moves(rows, shape, steps, *, bound=1):
    for step in steps:
        if step[0] == "basis":
            require(bound == 1, "unsupported integer operation")
            _, axis, a, b = step
            basis(rows, shape, axis, a, b)
            continue
        kind, axis, i, j, sign = step
        require(all(type(x) is int for x in (axis, i, j, sign)), "noninteger move")
        require(0 <= axis < 3 and abs(sign) == 1 and i != j, "invalid move")
        size = len(rows[0]) if kind == "flip" else shape[axis]
        require(0 <= i < size and 0 <= j < size, "move index")
        if kind == "flip":
            flip(rows, axis, i, j, sign, bound=bound)
        else:
            require(kind == "shear", "unknown move")
            shear(rows, shape, axis, i, j, sign, bound=bound)


def eliminate(rows, op):
    """Drop products using checked signed relations on the complementary pair."""
    role, drop = op["role"], op["drop"]
    require(type(role) is int and 0 <= role < 3, "invalid role")
    size = len(rows[0])
    require(drop and len(set(drop)) == len(drop) < size, "invalid drop list")
    require(all(type(i) is int and 0 <= i < size for i in drop), "drop index")
    other = [leg for j, leg in enumerate(rows) if j != role]
    changed = [v[:] for v in rows[role]]
    for t, sparse in zip(drop, op["relations"], strict=True):
        rel = {}
        for i, value in sparse:
            require(type(i) is int and 0 <= i < size and i not in rel, "relation index")
            require(type(value) is int and abs(value) == 1, "relation coefficient")
            rel[i] = value
        require(rel.get(t) == 1 and set(rel).intersection(drop) == {t}, "relation pivot")
        left, right = other
        for x in range(len(left[0])):
            for y in range(len(right[0])):
                require(sum(w*left[i][x]*right[i][y] for i, w in rel.items()) == 0,
                        "pair dependence failed")
        for i, w in rel.items():
            if i != t:
                changed[i] = plus(changed[i], rows[role][t], -w)
    rows[role] = changed
    return [[row for i, row in enumerate(leg) if i not in drop] for leg in rows]


def join(shape, rows, op, sources):
    """Join two verified blocks along the final axis with destination-indexed signs."""
    right_shape, right = evaluate(op["right"], sources)
    shapes = [shape, right_shape]
    axes = op["orientations"]
    require(len(axes) == 2 and all(sorted(p) == [0, 1, 2] and all(type(i) is int for i in p)
                                   for p in axes), "block orientations")
    left_dims, right_dims = [[s[i] for i in p] for s, p in zip(shapes, axes, strict=True)]
    require(left_dims[:2] == right_dims[:2], "incompatible blocks")
    m, k, split = left_dims
    final = [m, k, split + right_dims[2]]
    perm, signs = op["permutations"], op["signs"]
    require(set(perm) == set(signs) == {"0", "1"}, "block axes")
    for i, n in [("0", m), ("1", k)]:
        require(sorted(perm[i]) == list(range(n)) and all(type(x) is int for x in perm[i]),
                "block permutation")
        require(len(signs[i]) == n and all(type(x) is int and abs(x) == 1 for x in signs[i]),
                "block signs")
    parts = [{"source": j, "orientation": p} for j, p in enumerate(axes)]
    block = dict(axis=2, parts=parts, split=split, permutations=perm, signs=signs)
    return final, glue(block, [rows, right], final, shapes)


def evaluate(recipe, sources):
    shape, start = sources[recipe["source"]]
    rows = [[v[:] for v in leg] for leg in start]
    for op in recipe["operations"]:
        match op["op"]:
            case "moves":
                apply_moves(rows, shape, op["steps"])
            case "signed-support":
                signed_support(rows, shape, op)
            case "signs":
                assign_signs(rows, op["negate"])
            case "select":
                shape, rows = select(rows, shape, op["keep"], op["axes"])
            case "columns":
                shape, rows = columns(rows, shape, op["parts"])
            case "join":
                shape, rows = join(shape, rows, op, sources)
            case "eliminate":
                rows = eliminate(rows, op)
            case "replace-four":
                replace_four(rows, shape, op)
            case _:
                raise ValueError("unknown operation")
        validate_maps(rows, shape, len(rows[0]))
    return shape, rows


def build_update(spec, sources):
    verify.check_operations(spec, spec["costs"])
    shape, rows = evaluate(spec, sources)
    require(shape == spec["shape"], "wrong final orientation")
    validate_maps(rows, shape, spec["rank"])
    return assemble(spec, rows)


def rebuild_update(catalogue, manifest, previous, earlier, emit):
    sources = load_sources(catalogue, manifest)
    for spec in previous["results"]:
        name = spec["file"]
        sources[name] = spec["shape"], source_maps(earlier[name])
    if emit:
        emit.mkdir(exist_ok=False)
    rebuilt = {}
    for spec in manifest["results"]:
        name = spec["file"]
        require(name not in rebuilt and Path(name).name == name, "duplicate or unsafe name")
        data = build_update(spec, sources)
        verify.check_one(data, spec, update=True)
        require(sum(spec["costs"]) < verify.old_cost(spec, manifest, previous), "comparison")
        if emit:
            with (emit/name).open("xb") as f:
                f.write(data)
        rebuilt[name] = data
        print("PASS", name, digest(data))
    require(len(rebuilt) == manifest["count"], "update count")
    print("Rebuilt", len(rebuilt), "files for 1.1 from", len(manifest["sources"]), "catalogue inputs.")
    return rebuilt


def ordered_stage(rows, pairs):
    """Replay signed one-based operands and recover the taps from the required rows."""
    width = len(rows[0])
    wires = [tuple(int(i == j) for j in range(width)) for i in range(width)]
    gates = []
    for pair in pairs:
        require(len(pair) == 2 and all(type(v) is int and 1 <= abs(v) <= len(wires) for v in pair),
                "invalid ordered operands")
        gate = [(abs(v)-1, 1 if v > 0 else -1) for v in pair]
        (a, x), (b, y) = gate
        wires.append(tuple(x*u + y*v for u, v in zip(wires[a], wires[b], strict=True)))
        gates.append(gate)
    index = {tuple(sign*x for x in vec): (i, sign)
             for i, vec in enumerate(wires) for sign in (1, -1)}
    require(len(index) == 2*len(wires), "zero or repeated wire direction")
    require(all(tuple(row) in index for row in rows), "missing tap in ordered stage")
    return width, gates, [index[tuple(row)] for row in rows]


def build_latest(spec, initial):
    """Apply a factor edit in product order, then synthesize the three circuit stages."""
    rows = [[row[:] for row in leg] for leg in initial]
    edit, = spec["operations"]
    require(edit["op"] == "entries", "expected factor edit")
    for leg, changes in zip(rows, edit["changes"], strict=True):
        for row, patch in zip(leg, changes, strict=True):
            require(len(row) == len(patch), "wrong edit width")
            for j, symbol in enumerate(patch):
                if symbol != ".":
                    value = {"+": 1, "-": -1, "0": 0}[symbol]
                    require(row[j] != value, "redundant edit")
                    row[j] = value
    validate_maps(rows, spec["shape"], spec["rank"])
    programs = []
    ordered = spec.get("ordered", {})
    for role, leg, extra in zip("uvw", rows, spec["helpers"], strict=True):
        if role in ordered:
            require(not extra, "extra helpers on an ordered stage")
            targets = list(zip(*leg, strict=True)) if role == "w" else leg
            circuit = ordered_stage(targets, ordered[role])
        else:
            circuit = stage(leg, extra)
            if role == "w":
                circuit = reverse(circuit)
        programs.append(circuit)
    return encode_schedule(spec, rows, programs)


def rebuild_latest(catalogue, first, second, rebuilt, emit):
    latest, _ = verify.read_latest(first, second)
    sources = load_sources(catalogue, latest)
    if emit:
        emit.mkdir(exist_ok=False)
    outputs = {}
    for spec in latest["results"]:
        key = spec["source"]
        initial = sources[key][1] if key in sources else source_maps(rebuilt[key])
        data = build_latest(spec, initial)
        outputs[spec["file"]] = data
        verify.check_one(data, spec, update=True)
        if emit:
            with (emit/spec["file"]).open("xb") as f:
                f.write(data)
        print("PASS", spec["file"], digest(data))
    print("Rebuilt", latest["count"], "files for 1.2 from 1.1 schedules and",
          len(sources), "catalogue inputs.")
    return latest, outputs


def build_cube(spec, parent):
    """Tensor each outer row with all 49 inner rows in product order."""
    outer = spec["operations"][0]["outer"]
    expected = {(2*i+j, 2*j+k, 2*i+k): 1 for i in range(2) for j in range(2) for k in range(2)}
    require(tensor(zip(*outer, strict=True)) == expected, "outer tensor mismatch")
    maps = []
    for small, inner in zip(outer, source_maps(parent), strict=True):
        maps.append([[a[2*(i//4)+j//4] * b[4*(i%4)+j%4] for i in range(8) for j in range(8)]
                     for a in small for b in inner])
    validate_maps(maps, spec["shape"], spec["rank"])
    return assemble(spec, maps)


def rebuild_cube(second, third, outputs, emit):
    cube, _ = verify.read_cube(second, third)
    spec, = cube["results"]
    data = build_cube(spec, outputs[spec["source"]])
    verify.check_one(data, spec, update=True)
    if emit:
        folder = emit/"1.3"
        folder.mkdir(exist_ok=False)
        with (folder/spec["file"]).open("xb") as f:
            f.write(data)
    print("Rebuilt 1.3", spec["file"], digest(data))


def forward_stages(raw):
    """Recover U, V and the reversed decoder T in ordinary output order."""
    doc = parse(raw)
    m, k, n = doc["n"]
    r = doc["m"]
    stages = []
    for role, width, count in (("u", m*k, r), ("v", k*n, r), ("w", r, m*n)):
        _, gates, outputs = check.parse_stage(doc, role, width, count)
        taps = [tap for (tap,) in outputs]
        if role == "w":
            taps = [taps[j*m+i] for i in range(m) for j in range(n)]
            stages.append(reverse((r, gates, taps)))
        else:
            stages.append((width, gates, taps))
    return stages


def forward_rows(stage):
    width, gates, taps = stage
    return check.expand((width, gates, [[tap] for tap in taps]))


def append_stage(stage, ports, width, gates):
    """Append one signed circuit on specified inputs to a larger circuit."""
    n, sums, taps = stage
    require(len(ports) == n, "stage input count")
    wires = list(ports)

    def use(term):
        i, sign = term
        index, polarity = wires[i]
        return index, sign*polarity

    for pair in sums:
        gate = [use(term) for term in pair]
        wires.append((width+len(gates), 1))
        gates.append(gate)
    return [use(tap) for tap in taps]


def double_columns(stages, shape, swap):
    """Share the left input and give each copy its own block of columns."""
    def twice(stage, h, w, transpose=False):
        width = 2*h*w
        gates, taps = [], []
        for part in range(2):
            ports = [((2*j+part)*h+i if transpose else (2*i+part)*w+j, 1)
                     for i in range(h) for j in range(w)]
            taps.extend(append_stage(stage, ports, width, gates))
        return width, gates, taps

    u, v, t = stages
    m, k, n = shape
    if swap:
        u, t = t, u
    return [(u[0], u[1], u[2]*2), twice(v, k, n, swap), twice(t, m, k if swap else n)]


def small_stages(pairs):
    """Check the seven-product formula and its one-gate and three-gate pieces."""
    def decode(program, cost, size):
        def term(v, limit):
            require(type(v) is int and 1 <= abs(v) <= limit, "small operand")
            return abs(v)-1, 1 if v > 0 else -1

        gates = []
        for i, (x, y) in enumerate(program["gates"]):
            gates.append([term(x, 4+i), term(y, 4+i)])
        taps = [term(v, 4+len(gates)) for v in program["taps"]]
        require(len(gates) == cost and len(taps) == size, "small gate or output count")
        return 4, gates, taps

    stages, rows = [], []
    for first, second in pairs:
        left, right = decode(first, 1, 4), decode(second, 3, 7)
        gates = list(left[1])
        taps = append_stage(right, left[2], 4, gates)
        rows.append(forward_rows((4, gates, taps)))
        stages.append((left, right))
    validate_maps(rows, [2, 2, 2], 7)
    expected = {(2*i+j, 2*j+k, 2*i+k): 1 for i in range(2) for j in range(2) for k in range(2)}
    require(tensor(zip(*rows, strict=True)) == expected, "invalid rank-seven formula")
    return stages


def tensor_stage(stage, columns, pair):
    """Change each 2 by 2 block once, then expand each parent product to seven."""
    first, second = pair
    width = 4*stage[0]
    gates, blocks = [], []
    for x in range(stage[0]):
        i, j = divmod(x, columns)
        ports = [((2*i+a)*2*columns+2*j+b, 1) for a in range(2) for b in range(2)]
        blocks.append(append_stage(first, ports, width, gates))
    middle = [append_stage(stage, inputs, width, gates) for inputs in zip(*blocks, strict=True)]
    taps = []
    for row in zip(*middle, strict=True):
        taps.extend(append_stage(second, row, width, gates))
    return width, gates, taps


def reuse_directions(stage):
    """Keep the first copy of each linear form, up to an overall sign."""
    width, sums, taps = stage
    values = [tuple(int(i == j) for j in range(width)) for i in range(width)]
    known = {v: i for i, v in enumerate(values)}
    wires = [(i, 1) for i in range(width)]
    gates = []
    for (a, s), (b, t) in sums:
        row = tuple(s*x+t*y for x, y in zip(values[a], values[b], strict=True))
        values.append(row)
        sign = 1 if next(x for x in row if x) > 0 else -1
        key = row if sign > 0 else tuple(-x for x in row)
        if key not in known:
            known[key] = width+len(gates)
            i, p = wires[a]
            j, q = wires[b]
            gates.append([(i, sign*p*s), (j, sign*q*t)])
        wires.append((known[key], sign))
    return width, gates, [(wires[i][0], s*wires[i][1]) for i, s in taps]


def build_transfer(spec, parent, small):
    op, = spec["operations"]
    shape = parse(parent)["n"]
    stages = forward_stages(parent)
    if op["op"] == "double":
        stages = double_columns(stages, shape, op["swap"])
    else:
        require(op["op"] == "tensor", "unknown transfer")
        repeats = []
        for stage in stages:
            rows = forward_rows(stage)
            repeats.append(len(rows) - len({abs(key(row)) for row in rows}))
        require(repeats == op["duplicates"], "wrong parent multiplicities")
        stages = [tensor_stage(stage, shape[j], pair)
                  for stage, (_, j), pair in zip(stages, AXES, small, strict=True)]
        if any(repeats):
            # The sharing pass starts from the ordinary serialized decoder.
            stages[2] = reverse(reverse(stages[2]))
            stages = [reuse_directions(stage) for stage in stages]
    maps = [forward_rows(stage) for stage in stages]
    validate_maps(maps, spec["shape"], spec["rank"])
    u, v, t = stages
    return encode_schedule(spec, maps, (u, v, reverse(t)))


def rebuild_transfers(catalogue, second, third, prior, emit):
    data = verify.read_transfers(second, third)
    sources = load_sources(catalogue, data)
    small = small_stages(data["rank_seven"])
    if emit:
        folder = emit/"1.4"
        folder.mkdir(exist_ok=False)
    outputs = {}
    for spec in data["results"]:
        key, name = spec["baseline"], spec["file"]
        source = spec["source"]
        if spec["operations"][0]["op"] == "entries":
            initial = sources[key][1] if key in sources else source_maps(prior[source])
            raw = build_latest(spec, initial)
        else:
            raw = build_transfer(spec, outputs[source], small)
        verify.check_one(raw, spec, update=True)
        outputs[key] = raw
        if emit:
            with (folder/name).open("xb") as f:
                f.write(raw)
        print("PASS", name, digest(raw))
    print("Rebuilt", len(outputs), "files for 1.4 from earlier schedules and", len(sources),
          "catalogue inputs.")



def rebuild_supplement(catalogue, emit):
    extra = verify.read_supplement()
    spec = extra["result"]
    data = build_update(spec, load_sources(catalogue, extra))
    verify.check_one(data, spec, update=True)
    if emit:
        folder = emit/"supplement"
        folder.mkdir(exist_ok=False)
        with (folder/spec["file"]).open("xb") as f:
            f.write(data)
    print("Rebuilt supplement", spec["file"], digest(data))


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
    earlier = {}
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
        earlier[name] = data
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
    update = verify.read_update(manifest)
    rebuilt = rebuild_update(args.catalogue, update, manifest, earlier, args.emit/"1.1" if args.emit else None)
    third, outputs = rebuild_latest(args.catalogue, manifest, update, rebuilt,
                                    args.emit/"1.2" if args.emit else None)
    rebuild_cube(update, third, outputs, args.emit)
    rebuild_transfers(args.catalogue, update, third, rebuilt | outputs, args.emit)
    rebuild_supplement(args.catalogue, args.emit)


if __name__ == "__main__":
    main()
