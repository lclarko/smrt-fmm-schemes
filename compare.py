"""Compare ordered decompositions over Q. See METHODS.md for the action tested."""
import argparse
import json
import re
from collections import Counter
from itertools import combinations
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


def column_lines(leg, width):
    """Distinct projective column lines of rank-one ternary matrices."""
    lines = set()
    for v in leg:
        if rank(v, width) == 1:
            col = next(v[j::width] for j in range(width) if any(v[j::width]))
            lines.add(min(tuple(col), tuple(-x for x in col)))
    return sorted(lines)


def dependent_triples(lines):
    return sum(rank(a+b+c, len(a)) < 3 for a, b, c in combinations(lines, 3))


def signed_terms(rows):
    """Ignore term order and balanced sign changes while preserving multiplicities."""
    def term(u, v, t):
        a = next(x for x in u if x)
        b = next(x for x in v if x)
        return (tuple(a*x for x in u), tuple(b*x for x in v), tuple(a*b*x for x in t))
    return Counter(term(*triple) for triple in zip(*rows, strict=True))


def update_relation(old, new, spec):
    shape = spec["shape"]
    if old == new:
        return "unchanged", "same ordered factors"
    if all(op["op"] == "moves" for op in spec["operations"]):
        # A recipe can start from a different formula. Only actual equality
        # after applying the shears to this comparison file proves the claim.
        trial = [[row[:] for row in leg] for leg in old]
        transforms = [step for op in spec["operations"] for step in op["steps"]
                      if step[0] in ("shear", "basis")]
        try:
            rebuild.apply_moves(trial, shape, transforms)
        except ValueError:
            pass  # Skipping flips can break the intermediate ternary condition.
        else:
            if trial == new:
                return "basis", "recorded basis changes reproduce the ordered factors"
            if signed_terms(trial) == signed_terms(new):
                return "basis", "recorded basis changes, term permutation and balanced signs"
    for label, f in (("rank", lambda x: ranks(x, shape)), ("multiplicity", multiplicities)):
        a, b = f(old), f(new)
        if a != b:
            entry = min((a-b).keys())
            return "inequivalent", f"{label} triple {entry}: {a[entry]} vs {b[entry]}"
    for (x, y), label, left, right in zip(rebuild.AXES, "UVT", old, new, strict=True):
        # Dependence of three projective lines is invariant in every dimension.
        a, b = (column_lines(leg, shape[y]) for leg in (left, right))
        if len(a) != len(b):
            return "inequivalent", f"{label} rank-one column lines: {len(a)} vs {len(b)}"
        if len(a) <= 30:
            u, v = dependent_triples(a), dependent_triples(b)
            if u != v:
                return "inequivalent", f"{label} dependent line triples: {u} vs {v}"
    m, k, n = shape
    for i, label in enumerate(("UV", "VT^t", "T^t U")):
        def products(rows):
            u, v, t = rows
            tt = [[r[x*n+y] for y in range(n) for x in range(m)] for r in t]
            cycle = [u, v, tt]
            return zero_counts(cycle[i:]+cycle[:i], shape[i:]+shape[:i])
        a, b = products(old), products(new)
        if sum(a) != sum(b):
            return "inequivalent", f"{label} zero pairs: {sum(a)} vs {sum(b)}"
        x, y = Counter(a), Counter(b)
        if x != y:
            t = min((x-y).keys())
            return "inequivalent", f"{label} rows with {t} zeros: {x[t]} vs {y[t]}"
    for (x, y), label, left, right in zip(rebuild.AXES, "UVT", old, new, strict=True):
        # The row span is the column span of the transpose. Rank one
        # makes it a single projective direction under the right action.
        h, w = shape[x], shape[y]
        def row_lines(leg):
            transposed = [[v[i*w+j] for j in range(w) for i in range(h)] for v in leg]
            return column_lines(transposed, h)
        a, b = row_lines(left), row_lines(right)
        if len(a) != len(b):
            return "inequivalent", f"{label} rank-one row lines: {len(a)} vs {len(b)}"
    return "unresolved", "no separating invariant or explicit map found"


def convert_455(raw):
    """Read six literal lists in the authenticated Lean source as data only."""
    text = raw.decode("utf-8")
    doc = dict(n=[4, 5, 5], m=76, z2=False, complexity=dict(naive=677, reduced=251))

    def entries(tag):
        prefix = "^def s4x5x5_cr251_" + tag
        matches = re.findall(prefix + r" : [^=\n]*= (\[[\[\]\s\d:,()Int-]+\])$", text, re.M)
        check.require(len(matches) == 1, "expected one list for " + tag)
        literal = matches[0].replace("(-1 : Int)", "-1").replace("(", "[").replace(")", "]")
        return json.loads(literal)

    for label in "uvw":
        gates = entries(label+"f")
        doc[label+"_fresh"] = [[dict(index=i, value=x), dict(index=j, value=y)]
                               for i, x, j, y in gates]
        taps = entries(label+"o")
        if label == "w":
            # The deposited output is row-major. Convert to catalogue trace order.
            check.require(len(taps) == 20, "expected 20 outputs")
            taps = [taps[5*i+j] for j in range(5) for i in range(4)]
        doc[label] = [[dict(index=i, value=x) for i, x in row] for row in taps]
    return json.dumps(doc, separators=(",", ":")).encode("ascii")


def compare_update(catalogue, outside_448=None, outside_455=None):
    first = verify.read_manifest()
    second = verify.read_update(first)
    known = rebuild.load_sources(catalogue, second)
    references = {}
    earlier = {entry["file"]: entry for entry in first["results"]}
    for spec in first["results"]:
        name = spec["file"]
        raw = (verify.ROOT/"schemes"/name).read_bytes()
        verify.check_one(raw, spec)
        references.setdefault(spec["baseline"], []).append((name, rebuild.source_maps(raw)))
    seen = {}
    for spec in second["results"]:
        name = spec["file"]
        check.require(Path(name).name == name, "unsafe name")
        raw = (verify.ROOT/"schemes"/"1.1"/name).read_bytes()
        verify.check_one(raw, spec, update=True)
        new = rebuild.source_maps(raw)
        key = spec["baseline"]
        sources = [("catalogue", known[key][1]), *references.get(key, []), *seen.get(key, [])]
        outside = {"4x4x8": outside_448, "4x5x5": outside_455}.get(key)
        if outside is not None:
            raw = outside.read_bytes()
            ref = spec["outside"]
            verify.require(verify.sha(raw) == ref["sha256"], "outside comparison hash")
            if key == "4x5x5":
                raw = convert_455(raw)
            check.verify_bytes(raw, spec["shape"], ref["rank"], ref["costs"])
            sources.append((f"M. Drake Stapleton {sum(ref['costs'])}", rebuild.source_maps(raw)))
        for other, old in sources:
            trial = spec
            parent = earlier.get(spec["source"])
            if (other == "catalogue" and parent and parent["baseline"] == key
                    and parent["origin"] == {"kind": "direct", "source": key}
                    and first["sources"][key]["sha256"] == second["sources"][key]["sha256"]):
                operations = [{"op": "moves", "steps": parent["moves"]}, *spec["operations"]]
                trial = dict(spec, operations=operations)
            if other == "catalogue" and "to_catalogue" in spec:
                # This certificate runs from the new file to the comparison file.
                moves = spec["to_catalogue"]
                check.require(type(moves) is list and moves and
                              all(step[0] == "shear" for step in moves), "expected only shears")
                transformed = [[row[:] for row in leg] for leg in new]
                rebuild.apply_moves(transformed, spec["shape"], moves)
                check.require(signed_terms(transformed) == signed_terms(old),
                              "explicit comparison failed")
                relation = "basis"
                reason = "to_catalogue shears, term permutation and balanced signs"
            else:
                relation, reason = update_relation(old, new, trial)
            print(f"{name} vs {other}  {relation}  {reason}")
        seen.setdefault(key, []).append((name, new))
    check.require(sum(map(len, seen.values())) == second["count"], "incomplete update")
    print(f"Compared {second['count']} additional schedules for {len(seen)} formats.")


def compare_latest(catalogue):
    """Compare the 1.2 and 1.3 files to the table and previous schedules."""
    first = verify.read_manifest()
    second = verify.read_update(first)
    latest, references = verify.read_latest(first, second)
    table = {**second["sources"], **latest["sources"]}
    subset = {s["baseline"]: table[s["baseline"]] for s in latest["results"]}
    known = rebuild.load_sources(catalogue, {"sources": subset})
    for spec in latest["results"]:
        name, key, parent = spec["file"], spec["baseline"], spec["source"]
        raw = (verify.ROOT/"schemes"/"1.2"/name).read_bytes()
        verify.check_one(raw, spec, update=True)
        new = rebuild.source_maps(raw)
        print(f"{name} vs catalogue ", *update_relation(known[key][1], new, spec))
        if parent != key:
            data = (verify.ROOT/"schemes"/"1.1"/parent).read_bytes()
            verify.check_one(data, references[key], update=True)
            print(f"{name} vs {parent} ", *update_relation(rebuild.source_maps(data), new, spec))
    print(f"Compared {len(latest['results'])} schedules for 1.2.")

    cube, references = verify.read_cube(second, latest)
    spec, = cube["results"]
    name, key = spec["file"], spec["baseline"]
    raw = (verify.ROOT/"schemes"/"1.3"/name).read_bytes()
    verify.check_one(raw, spec, update=True)
    new = rebuild.source_maps(raw)
    prior = references[key]
    old = (verify.ROOT/"schemes"/"1.1"/prior["file"]).read_bytes()
    verify.check_one(old, prior, update=True)
    original = rebuild.load_sources(catalogue, {"sources": {key: table[key]}})
    print(f"{name} vs catalogue ", *update_relation(original[key][1], new, spec))
    print(f"{name} vs {prior['file']} ", *update_relation(rebuild.source_maps(old), new, spec))


def compare_transfers(catalogue):
    """Compare 25 previous schedules and four expanded sources at the same ranks."""
    first = verify.read_manifest()
    second = verify.read_update(first)
    third, _ = verify.read_latest(first, second)
    data = verify.read_transfers(second, third)
    sources = rebuild.load_sources(catalogue, data)
    previous = {spec["file"]: (folder, spec) for folder, batch in (("1.1", second), ("1.2", third))
                for spec in batch["results"]}
    counts = Counter()
    for spec in data["results"]:
        name, key = spec["file"], spec["baseline"]
        if "prior" in spec:
            label = spec["prior"]
            folder, prior = previous[label]
            raw = (verify.ROOT/"schemes"/folder/label).read_bytes()
            verify.check_one(raw, prior, update=True)
            old = rebuild.source_maps(raw)
        elif key in sources:
            label = "expanded source"
            old = sources[key][1]
        else:
            continue
        raw = (verify.ROOT/"schemes"/"1.4"/name).read_bytes()
        verify.check_one(raw, spec, update=True)
        category, reason = update_relation(old, rebuild.source_maps(raw), spec)
        counts[category] += 1
        print(f"{name} vs {label}  {category}  {reason}")
    verify.require(sum(counts.values()) == 29, "incomplete 1.4 comparisons")
    print("Compared 29 schedules for 1.4.", dict(counts))



def compare_supplement(path):
    """Replay the deposited straight-line programs and check their supplied matrices."""
    extra = verify.read_supplement()
    spec, ref = extra["result"], extra["comparison"]
    raw = path.read_bytes()
    check.require(verify.sha(raw) == ref["sha256"], "outside comparison hash")
    records = rebuild.parse(raw)["records"]
    matches = [r for r in records if r["format"] == "3x3x14"]
    check.require(len(matches) == 1, "expected one 3x3x14 record")
    source = matches[0]
    check.require(source["dims"] == spec["shape"] and source["rank"] == spec["rank"],
                  "outside dimensions")
    doc = dict(n=source["dims"], m=source["rank"], z2=False,
               complexity=dict(reduced=source["new_additions"], naive=ref["naive"]))
    for index, (tag, width) in enumerate(zip(("U", "V", "Wt"), (9, 42, 98), strict=True)):
        # The program named Wt consumes 98 products and emits trace-ordered outputs.
        key = tag[0].lower()
        program = source["slp"][tag]
        check.require(program["n"] == width and len(program["gates"]) == source["parts"][tag]
                      == ref["costs"][index], "outside stage dimensions or price")
        doc[key+"_fresh"] = [[dict(index=a, value=1), dict(index=b, value=s)]
                             for a, b, s in program["gates"]]
        doc[key] = [[dict(index=i, value=s)] for i, s in program["tgts"]]
        rows = check.expand(check.parse_stage(doc, key, width, 42 if key == "w" else 98))
        if key == "w":
            rows = zip(*rows, strict=True)
        check.require(list(map(list, rows)) == source[tag[0]], "outside matrix disagreement")
    data = json.dumps(doc, separators=(",", ":")).encode("ascii")
    result = check.verify_bytes(data, spec["shape"], spec["rank"], ref["costs"])
    check.require(all(t["binary_fresh_singleton_taps"] and not t["dead_fresh_indices"]
                      for t in result["stages"].values()), "outside gate activity")
    verify.check_supplement()
    candidate = (verify.ROOT/"schemes"/"supplement"/spec["file"]).read_bytes()
    outcome = update_relation(rebuild.source_maps(data), rebuild.source_maps(candidate), spec)
    print("3x3x14 vs Numaro 319", *outcome)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalogue", type=Path, required=True)
    parser.add_argument("--outside-448", type=Path,
                        help="also replay and compare the Zenodo 24739269 JSON at 323")
    parser.add_argument("--outside-455", type=Path,
                        help="also replay the six Lean data lists in Zenodo 24766114 at 251")
    parser.add_argument("--outside-3314", type=Path,
                        help="also replay the Numaro 3x3x14 comparison in records.json")
    args = parser.parse_args()
    compare(args.catalogue)
    compare_update(args.catalogue, args.outside_448, args.outside_455)
    compare_latest(args.catalogue)
    compare_transfers(args.catalogue)
    if args.outside_3314:
        compare_supplement(args.outside_3314)
