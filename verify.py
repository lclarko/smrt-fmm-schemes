"""Check every saved reduced JSON directly. No catalogue or search code required."""
from collections import Counter
import hashlib
import json
from pathlib import Path

import check

ROOT = Path(__file__).resolve().parent
REPO = "dronperminov/FastMatrixMultiplication"
PIN = "b764e5cabd3f215af00368b3f06a16319b82cae9"


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_manifest():
    data = json.loads((ROOT/"recipes.json").read_bytes(), object_pairs_hook=check.object_pairs,
                      parse_constant=check.bad_constant)
    require(data["catalogue"] == REPO and data["revision"] == PIN, "catalogue identity")
    require(type(data["count"]) is int and len(data["results"]) == data["count"] > 0,
            "empty or incomplete set")
    names = {spec["file"] for spec in data["results"]}
    require(len(names) == data["count"], "duplicate file")
    used = set()
    for spec in data["results"]:
        require("variant" not in spec, "variant outside the second batch")
        used.update(spec["parents"])
        used.add(spec["baseline"])
    require(used == set(data["sources"]), "incorrect source list")
    for key, src in data["sources"].items():
        path = Path(src["path"])
        require(not path.is_absolute() and ".." not in path.parts and path.parts[0] == "schemes",
                "invalid catalogue path")
        require(path.name.startswith(key+"_m") and path.name.endswith("_ZT_reduced.json"), "source name")
        require(src["url"] == f"https://github.com/{REPO}/blob/{PIN}/{path.as_posix()}", "source URL")
        check.integer(src["rank"], "source rank", 1)
        check.integer(src["naive"], "expanded price")
        require(len(src["costs"]) == 3, "stage count")
        for cost in src["costs"]:
            check.integer(cost, "catalogue cost")
    return data


def check_operations(recipe, terminal=None):
    """Prices are search metadata except for the reconstructed terminal circuit."""
    operations = recipe["operations"]
    require(type(operations) is list, "missing operations")
    for op in operations:
        if "costs" in op:
            costs = op["costs"]
            require(type(costs) is list and len(costs) == 3, "operation stage count")
            for value in costs:
                check.integer(value, "operation cost")
        if op["op"] == "join":
            check_operations(op["right"])
    if terminal is not None:
        require(operations and operations[-1].get("costs") == terminal, "terminal operation cost")


def roots(recipe):
    yield recipe["source"]
    for op in recipe["operations"]:
        if op["op"] == "join":
            yield from roots(op["right"])


def read_update(original):
    """Read the second batch, whose parents can differ from its comparison rows."""
    data = json.loads((ROOT/"recipes-1.1.json").read_bytes(), object_pairs_hook=check.object_pairs,
                      parse_constant=check.bad_constant)
    require(data["catalogue"] == REPO and data["revision"] == PIN, "update catalogue identity")
    specs = data["results"]
    require(type(data["count"]) is int and len(specs) == data["count"] > 0, "incomplete update")
    previous = {s["file"]: s for s in original["results"]}
    sources = data["sources"]
    used = set()
    for spec in specs:
        key = spec["baseline"]
        require(key == "x".join(map(str, spec["shape"])), "wrong comparison dimensions")
        require(sources[key]["shape"] == spec["shape"] and sources[key]["kind"] == "schedule",
                "expected scheduled comparison")
        used.add(key)
        check_operations(spec, spec["costs"])
        for parent in roots(spec):
            if parent in previous:
                require(parent not in sources, "ambiguous starting file")
            else:
                used.add(parent)
        require(spec["file"] not in previous, "overwrites earlier file")
        require(spec["rank"] == sources[key]["rank"], "catalogue product count")
        require(old_cost(spec, data, original) > sum(spec["costs"]), "no strict improvement")
        require(len(spec["helpers"]) == 3 and type(spec["operations"]) is list, "missing recipe")
    names = {s["file"] for s in specs}
    require(len(names) == len(specs), "duplicate update file")
    for spec in specs:
        if "variant" in spec:
            require(spec["variant"] == "alt" and "_alt_cn" in spec["file"]
                    and spec["file"].replace("_alt_cn", "_cn") in names,
                    "missing primary schedule")
    require(used == set(sources), "incorrect update source list")
    paths = set()
    for key, src in sources.items():
        shape = src["shape"]
        require(len(shape) == 3 and all(type(d) is int and d > 0 for d in shape), "source shape")
        fmt = "x".join(map(str, shape))
        check.integer(src["rank"], "source rank", 1)
        if src["kind"] == "integer":
            check.integer(src["support"], "nonzero entries", 1)
            check.integer(src["maximum"], "largest absolute coefficient", 2)
            require("costs" not in src and "naive" not in src, "integer source has no ZT cost")
            require(type(src["conversion"]) is list and src["conversion"], "missing conversion")
        else:
            check.integer(src["naive"], "source expanded cost")
        path = Path(src["path"])
        require(not path.is_absolute() and ".." not in path.parts and path.parts[0] == "schemes",
                "invalid catalogue path")
        require(path.as_posix() == src["path"] and path not in paths, "duplicate or unnormalized path")
        paths.add(path)
        require(key in (fmt, path.stem), "invalid source label")
        require(src["url"] == f"https://github.com/{REPO}/blob/{PIN}/{path.as_posix()}", "source URL")
        require(path.name.startswith(f"{fmt}_m{src['rank']}_"), "source filename")
        if src["kind"] == "schedule":
            require(path.name.endswith("_ZT_reduced.json"), "scheduled source name")
            require(len(src["costs"]) == 3, "stage count")
            for cost in src["costs"]:
                check.integer(cost, "source cost")
        elif src["kind"] == "integer":
            require(path.name.endswith("_Z.json") and key == path.stem, "integer source name")
        else:
            require(src["kind"] == "dense" and path.name.endswith("_ZT.json"), "dense source name")
            require("costs" not in src, "an expanded formula has no scheduled cost")
        for field, size in (("blob", 40), ("sha256", 64)):
            value = src[field]
            require(len(value) == size and all(c in "0123456789abcdef" for c in value), field)
    return data


def read_latest(first, second):
    """Bind each 1.2 recipe to its cheapest 1.1 file or a new catalogue row."""
    data = json.loads((ROOT/"recipes-1.2.json").read_bytes(), object_pairs_hook=check.object_pairs,
                      parse_constant=check.bad_constant)
    require(data["catalogue"] == REPO and data["revision"] == PIN, "1.2 catalogue identity")
    specs, sources = data["results"], data["sources"]
    require(type(specs) is list and data["count"] == len(specs) == 45, "1.2 schedule count")
    require(type(data["count"]) is int and len(sources) == 13, "1.2 catalogue source count")
    previous = {s["file"]: s for s in second["results"]}
    earlier = {s["baseline"] for batch in (first, second) for s in batch["results"]}
    names = {s["file"] for batch in (first, second) for s in batch["results"]}
    require(not (earlier & sources.keys()), "catalogue row already covered")
    for label, ref in sources.items():
        dims = ref["shape"]
        require(len(dims) == 3 and all(type(d) is int and d > 0 for d in dims)
                and label == "x".join(map(str, dims)), "1.2 source dimensions")
        check.integer(ref["rank"], "source rank", 1)
        check.integer(ref["naive"], "expanded price")
        require(ref["kind"] == "schedule" and len(ref["costs"]) == 3, "scheduled source")
        for cost in ref["costs"]:
            check.integer(cost, "source cost")
        path = Path(ref["path"])
        require(not path.is_absolute() and ".." not in path.parts and path.parts[0] == "schemes"
                and path.as_posix() == ref["path"], "1.2 source path")
        require(path.name.startswith(f"{label}_m{ref['rank']}_")
                and path.name.endswith("_ZT_reduced.json"), "1.2 source filename")
        require(ref["url"] == f"https://github.com/{REPO}/blob/{PIN}/{path.as_posix()}", "source URL")
        for field, length in (("blob", 40), ("sha256", 64)):
            value = ref[field]
            require(len(value) == length and all(c in "0123456789abcdef" for c in value), field)

    references = {}
    savings = Counter()
    for spec in specs:
        key, parent = spec["baseline"], spec["source"]
        require(key not in references and key == "x".join(map(str, spec["shape"])), "duplicate or wrong format")
        name = spec["file"]
        require(name not in names and Path(name).name == name and "variant" not in spec, "1.2 filename")
        names.add(name)
        if key in sources:
            require(parent == key, "wrong catalogue parent")
            ref = sources[key]
            group = "new"
        else:
            require(parent in previous and previous[parent]["baseline"] == key, "wrong 1.1 parent")
            ref = previous[parent]
            prices = [sum(s["costs"]) for s in previous.values() if s["baseline"] == key]
            require(sum(ref["costs"]) == min(prices), "cheaper 1.1 schedule available")
            group = "revised"
        require(ref["rank"] == spec["rank"] and ref["shape"] == spec["shape"], "format or rank changed")
        difference = sum(ref["costs"]) - sum(spec["costs"])
        require(difference > 0, "no strict improvement " + key)
        savings[group] += difference
        references[key] = ref
        check_operations(spec, spec["costs"])
        ops = spec["operations"]
        require(len(ops) == 1 and ops[0]["op"] == "entries", "expected one factor edit")
        m, k, n = spec["shape"]
        changes, helpers, ordered = ops[0]["changes"], spec["helpers"], spec.get("ordered", {})
        require(type(ordered) is dict and ordered.keys() <= set("uvw"), "unknown ordered stage")
        require(len(changes) == len(helpers) == 3, "three edited factors required")
        for i, (role, width) in enumerate(zip("uvw", (m*k, k*n, m*n), strict=True)):
            edits = changes[i]
            require(type(edits) is list and len(edits) == spec["rank"] and
                    all(type(line) is str and len(line) == width and set(line) <= set(".0+-")
                        for line in edits), "invalid factor edit")
            require(type(helpers[i]) is list, "invalid helpers")
            if role in ordered:
                pairs = ordered[role]
                require(not helpers[i] and type(pairs) is list and len(pairs) == spec["costs"][i],
                        "ambiguous ordered stage")
                start = spec["rank"] if role == "w" else width
                for j, pair in enumerate(pairs):
                    require(type(pair) is list and len(pair) == 2 and
                            all(type(v) is int and 1 <= abs(v) <= start+j for v in pair),
                            "invalid signed operand")
    require(sources.keys() <= references.keys(), "unused 1.2 source")
    require(savings == {"new": 15, "revised": 129}, "1.2 savings")
    return data, references


def read_cube(second, third):
    """Use the 1.2 construction parent and the 1.1 price comparison for 8x8x8."""
    data = json.loads((ROOT/"recipes-1.3.json").read_bytes(), object_pairs_hook=check.object_pairs,
                      parse_constant=check.bad_constant)
    require(data["catalogue"] == REPO and data["revision"] == PIN, "1.3 catalogue identity")
    require(type(data["count"]) is int and data["count"] == len(data["results"]) == 1,
            "1.3 schedule count")
    spec, = data["results"]
    require(spec["baseline"] == "8x8x8" and spec["shape"] == [8, 8, 8] and spec["rank"] == 343,
            "1.3 format")
    require(spec["costs"] == [323, 327, 606] and spec["naive"] == 7258, "1.3 price")
    parent, = (s for s in third["results"] if s["baseline"] == "4x4x4")
    require(spec["source"] == parent["file"] and parent["rank"] == 49
            and parent["costs"] == [40, 41, 74], "1.3 construction parent")
    prior, = (s for s in second["results"] if s["baseline"] == spec["baseline"])
    require(prior["rank"] == spec["rank"] and sum(prior["costs"]) == 1272, "1.3 prior")
    check_operations(spec, spec["costs"])
    op, = spec["operations"]
    require(op["op"] == "kronecker" and len(op["outer"]) == 3, "expected three outer maps")
    for leg in op["outer"]:
        require(len(leg) == 7 and all(len(row) == 4 and any(row) and
                all(type(x) is int and x in (-1, 0, 1) for x in row) for row in leg),
                "invalid rank-seven outer map")
    require(list(map(len, spec["helpers"])) == [10, 14, 11], "1.3 helper counts")
    return data, {spec["baseline"]: prior}


def old_cost(spec, data, original):
    key = spec["baseline"]
    prior = [s for s in original["results"] if s["baseline"] == key]
    require(all(s["rank"] == spec["rank"] for s in prior), "earlier product count")
    costs = [sum(data["sources"][key]["costs"])] + [sum(s["costs"]) for s in prior]
    if key == "4x5x5":
        outside = spec["outside"]
        require(outside["rank"] == spec["rank"] == 76 and outside["costs"] == [62, 72, 117],
                "outside comparison")
        require(outside["url"] == "https://zenodo.org/records/24766114/files/"
                "FmmWave2_4x5x5_cr251.lean", "outside source")
        require(outside["sha256"] ==
                "35407e9d40412c68e3ea8747c605e2c01dc5bb05ebd0ea6c8f451d9fcd70c2e4",
                "outside digest")
        costs.append(sum(outside["costs"]))
    elif key == "4x4x8":
        outside = spec["outside"]
        require(outside["rank"] == spec["rank"] == 96 and outside["costs"] == [74, 93, 156],
                "outside comparison")
        require(outside["url"] == "https://zenodo.org/records/24739269/files/"
                "WR_wave2_4x4x8_m96_cr323_ZT.json", "outside source")
        require(outside["sha256"] ==
                "fd3fc1fb1fb83f1e5f5e459016eb95e56fc70eca99ea01dcfd81bd355820fe27",
                "outside digest")
        costs.append(sum(outside["costs"]))
    else:
        require("outside" not in spec, "unrecognized comparison")
    return min(costs)


def check_one(raw, spec, *, update=False):
    name = spec["file"]
    require(sha(raw) == spec["sha256"], "file digest mismatch "+name)
    row = check.verify_bytes(raw, spec["shape"], spec["rank"], spec["costs"])
    require("x".join(map(str, row["shape"])) == spec["baseline"], "format mismatch")
    require(type(spec["rank"]) is int and all(type(x) is int for x in spec["shape"] + spec["costs"]),
            "noninteger dimensions or prices")
    require(type(spec["naive"]) is int and row["naive"] == spec["naive"], "expanded cost "+name)
    require(row["identities_checked"] > 0, "empty check")
    require([row["map_sha256"][role] for role in "UVW"] == spec["map_sha256"], "maps "+name)
    require(all(t["binary_fresh_singleton_taps"] and not t["dead_fresh_indices"]
                for t in row["stages"].values()), "gate activity or arity "+name)
    if update:
        check_operations(spec, spec["costs"])
    marker = ""
    if "variant" in spec:
        require(update and spec["variant"] == "alt", "unknown alternative label")
        marker = "_alt"
    expected = (f"{spec['baseline']}_m{row['rank']}_cr{row['cost']['total']}"
                f"{marker}_cn{row['naive']}_ZT_reduced.json")
    require(name == expected, "filename disagrees with replay")
    return row


def check_set(manifest, folder, verbose=True, original=None, references=None):
    specs = manifest["results"]
    require(type(manifest["count"]) is int and len(specs) == manifest["count"] > 0, "empty or incomplete set")
    files = {s["file"] for s in specs}
    require(len(files) == len(specs), "duplicate filenames")
    require(files == {p.name for p in folder.iterdir() if p.name.endswith(".json")}, "unexpected JSON roster")
    totals = Counter()
    equations = 0
    for spec in specs:
        name = spec["file"]
        require(Path(name).name == name, "unsafe name")
        row = check_one((folder/name).read_bytes(), spec, update=original is not None)
        key = spec["baseline"]
        ref = (references if references is not None else manifest["sources"])[key]
        require(ref["rank"] == row["rank"], "rank differs from catalogue")
        old = (old_cost(spec, manifest, original) if original and references is None
               else sum(ref["costs"]))
        new = row["cost"]["total"]
        require(new < old, "no price improvement")
        totals[key] += 1
        equations += row["identities_checked"]
        if verbose:
            print(f"PASS  {key:9}  rank {row['rank']:3}   {old:4} -> {new:4}   "
                  f"U/V/W {'/'.join(map(str, spec['costs'])):12}   expanded {row['naive']}")
    if verbose:
        file_label = "file" if len(files) == 1 else "files"
        format_label = "format" if len(totals) == 1 else "formats"
        print(f"{len(files)} {file_label}, {len(totals)} {format_label}, {equations:,} integer coefficients checked")

    return len(files), len(totals), equations


def read_transfers(second, latest):
    """Check the 1.4 source, price and parent bindings at the newer catalogue pin."""
    data = json.loads((ROOT/"recipes-1.4.json").read_bytes(), object_pairs_hook=check.object_pairs,
                      parse_constant=check.bad_constant)
    pin = "dcb01b29ebd4f0c7bbf77005dd2ff9579f5f124f"
    require(data["catalogue"] == REPO and data["revision"] == pin, "1.4 catalogue identity")
    specs, sources = data["results"], data["sources"]
    require(type(data["count"]) is int and data["count"] == len(specs) == 47, "1.4 count")
    require(sources.keys() == {"2x5x11", "2x7x8", "2x8x8", "8x8x8"}, "1.4 source roster")
    for key, src in sources.items():
        shape = src["shape"]
        require(shape == list(map(int, key.split("x"))) and all(type(i) is int for i in shape),
                "1.4 input size")
        check.integer(src["rank"], "input rank", 1)
        check.integer(src["naive"], "input expanded price", 1)
        path = Path(src["path"])
        require(not path.is_absolute() and ".." not in path.parts and path.parts[:2] == ("schemes", "known")
                and path.as_posix() == src["path"] and path.name == f"{key}_m{src['rank']}_ZT.json",
                "1.4 input path")
        require(src["url"] == f"https://github.com/{REPO}/blob/{pin}/{path.as_posix()}"
                and src["kind"] in ("dense", "ternary"), "1.4 input description")
        for field, size in (("blob", 40), ("sha256", 64)):
            value = src[field]
            require(len(value) == size and all(c in "0123456789abcdef" for c in value), field)

    previous = {s["file"]: s for batch in (second, latest) for s in batch["results"]}
    seen = {}
    savings = 0
    kinds, reports = Counter(), Counter()
    for spec in specs:
        key, shape, name = spec["baseline"], spec["shape"], spec["file"]
        require(len(shape) == 3 and all(type(d) is int and d > 0 for d in shape)
                and key == "x".join(map(str, shape)) and key not in seen, "1.4 format")
        require(Path(name).name == name and name.startswith(key+"_m") and name not in previous,
                "1.4 filename")
        rank = check.integer(spec["rank"], "1.4 product count", 1)
        costs = spec["costs"]
        require(len(costs) == 3, "1.4 stage count")
        for c in costs:
            check.integer(c, "1.4 cost")
        check_operations(spec, costs)
        op, = spec["operations"]
        kind = op["op"]
        kinds[kind] += 1
        if "prior" in spec:
            prior = previous[spec["prior"]]
            require(shape == prior["shape"] and rank == prior["rank"], "1.4 comparison dimensions")
            saved = sum(prior["costs"]) - sum(costs)
            require(saved > 0, "1.4 must improve a listed price")
            savings += saved
            report = check.integer(spec["issue37"], "reported price", 1)
            reports[(sum(costs) > report) - (sum(costs) < report)] += 1
        else:
            require("issue37" not in spec, "no comparison at this rank")
        source = spec["source"]
        if kind == "entries":
            if key in sources:
                require(source == key and rank == sources[key]["rank"] and "prior" not in spec,
                        "1.4 new input")
            else:
                require(source == spec["prior"], "1.4 edit template")
            require(set(spec["ordered"]) == set("uvw") and spec["helpers"] == [[], [], []],
                    "1.4 ordered stages")
            m, k, n = shape
            for rows, width in zip(op["changes"], (m*k, k*n, m*n), strict=True):
                require(len(rows) == rank and all(type(line) is str and len(line) == width
                        and set(line) <= set(".0+-") for line in rows), "1.4 edit matrix")
            for role, width, count in zip("uvw", (m*k, k*n, rank), costs, strict=True):
                gates = spec["ordered"][role]
                require(len(gates) == count and all(len(pair) == 2 and all(
                    type(v) is int and 1 <= abs(v) <= width+i for v in pair)
                    for i, pair in enumerate(gates)), "1.4 ordered operand")
        else:
            require(source in seen and key not in sources, "1.4 construction order")
            parent = seen[source]
            a, b, c = parent["shape"]
            r = parent["rank"]
            u, v, w = parent["costs"]
            t = w-r+a*c
            if kind == "double":
                require(type(op["swap"]) is bool, "1.4 orientation")
                if op["swap"]:
                    b, c, u, t = c, b, t, u
                require(shape == [a, b, 2*c] and rank == 2*r
                        and costs == [u, 2*v, 2*t+2*r-2*a*c], "1.4 double")
            else:
                require(kind == "tensor" and shape == [2*a, 2*b, 2*c] and rank == 7*r,
                        "1.4 tensor")
                repeats = op["duplicates"]
                require(len(repeats) == 3 and all(type(x) is int and 0 <= x < r for x in repeats),
                        "1.4 repeated directions")
                forward = [size + 4*price + 3*(r-extra) for size, price, extra in
                           zip((a*b, b*c, a*c), (u, v, t), repeats, strict=True)]
                forward[2] += rank - 4*a*c
                require(forward == costs, "1.4 tensor costs")
        seen[key] = spec
    require(kinds == {"entries": 26, "double": 12, "tensor": 9}
            and savings == 80 and reports == {-1: 9, 0: 13, 1: 3}, "1.4 comparison totals")
    return data


def check_transfers(data):
    folder = ROOT/"schemes"/"1.4"
    specs = data["results"]
    require({s["file"] for s in specs} == {p.name for p in folder.glob("*.json")}, "1.4 roster")
    equations = 0
    for spec in specs:
        row = check_one((folder/spec["file"]).read_bytes(), spec, update=True)
        equations += row["identities_checked"]
        print(f"PASS  {spec['baseline']:9}  rank {row['rank']:4}  {row['cost']['total']:5} additions"
              f"   U/V/W {'/'.join(map(str, spec['costs'])):14}   expanded {row['naive']}")
    require(equations == 30_877_986, "1.4 coefficient count")
    print(f"{len(specs)} files, {len(specs)} formats, {equations:,} integer coefficients checked")
    return len(specs), len(specs), equations



def read_supplement():
    """A separate published comparator, outside the catalogue additions table."""
    data = json.loads((ROOT/"supplement.json").read_bytes(), object_pairs_hook=check.object_pairs,
                      parse_constant=check.bad_constant)
    require(data["catalogue"] == REPO and data["revision"] == PIN, "supplement catalogue identity")
    require(set(data["sources"]) == {"3x3x7"}, "supplement source list")
    src = data["sources"]["3x3x7"]
    path = "schemes/known/stapleton/additions_reduced_ZT/3x3x7_m49_cr157_cn316_ZT_reduced.json"
    require(src["path"] == path and src["url"] == f"https://github.com/{REPO}/blob/{PIN}/{path}",
            "supplement source path")
    require(src["shape"] == [3, 3, 7] and src["kind"] == "schedule" and src["rank"] == 49
            and src["costs"] == [34, 49, 74] and src["naive"] == 316, "supplement parent")
    spec, outside = data["result"], data["comparison"]
    require(spec["shape"] == [3, 3, 14] and spec["baseline"] == outside["format"] == "3x3x14"
            and spec["rank"] == outside["rank"] == 98 and spec["source"] == "3x3x7",
            "supplement format")
    require(spec["costs"] == [34, 98, 148] and spec["naive"] == 632 and "variant" not in spec,
            "supplement price")
    require(spec["operations"] == [dict(op="columns", parts=[list(range(7))]*2, costs=spec["costs"])],
            "expected two copies")
    require(outside["costs"] == [33, 115, 171] and outside["naive"] == 808
            and outside["sha256"] ==
            "f42d6985e3cf40fc681e0314db5928770d6a66699592ad8ec5c93e6b166a9b32"
            and outside["blob"] == "0d917d1083bedfdaf9bfebf8318ec8e77fe7799f"
            and outside["url"] == "https://github.com/numaro-tech/numaro-results/blob/"
            "18629f19e605792b3cdd92a04b97040e150b8054/matrix-multiplication-additive-complexity/"
            "records.json", "supplement comparison")
    return data


def check_supplement():
    data = read_supplement()
    spec = data["result"]
    folder = ROOT/"schemes"/"supplement"
    require({p.name for p in folder.iterdir()} == {spec["file"]}, "supplement roster")
    row = check_one((folder/spec["file"]).read_bytes(), spec, update=True)
    require(row["cost"]["total"] < sum(data["comparison"]["costs"]), "supplement price")
    print(f"Supplement 3x3x14: 98 products, 280 additions, {row['identities_checked']:,} coefficients.")
    return row


if __name__ == "__main__":
    first = read_manifest()
    second = read_update(first)
    first_count = check_set(first, ROOT/"schemes")
    second_count = check_set(second, ROOT/"schemes"/"1.1", original=first)
    latest, references = read_latest(first, second)
    third_count = check_set(latest, ROOT/"schemes"/"1.2", original=second, references=references)
    cube, references = read_cube(second, latest)
    cube_count = check_set(cube, ROOT/"schemes"/"1.3", original=latest, references=references)
    transfers = read_transfers(second, latest)
    transfer_count = check_transfers(transfers)
    counts = (first_count, second_count, third_count, cube_count, transfer_count)
    formats = {s["baseline"] for batch in (first, second, latest, cube, transfers) for s in batch["results"]}
    print(f"Catalogue batches: {sum(c[0] for c in counts)} schedules for {len(formats)} formats, "
          f"{sum(c[2] for c in counts):,} integer coefficients.")
    check_supplement()
    print("Comparisons use pinned prices. See METHODS.md for source replay.")
