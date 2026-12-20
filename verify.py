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


def check_one(raw, spec):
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
    expected = (f"{spec['baseline']}_m{row['rank']}_cr{row['cost']['total']}"
                f"_cn{row['naive']}_ZT_reduced.json")
    require(name == expected, "filename disagrees with replay")
    return row


def check_set(manifest, folder, verbose=True):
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
        row = check_one((folder/name).read_bytes(), spec)
        key = spec["baseline"]
        ref = manifest["sources"][key]
        require(ref["rank"] == row["rank"], "rank differs from catalogue")
        old, new = sum(ref["costs"]), row["cost"]["total"]
        require(new < old, "no price improvement")
        totals[key] += 1
        equations += row["identities_checked"]
        if verbose:
            print(f"PASS  {key:9}  rank {row['rank']:3}   {old:4} -> {new:4}   "
                  f"U/V/W {'/'.join(map(str, spec['costs'])):12}   expanded {row['naive']}")
    if verbose:
        print(f"{len(files)} files, {len(totals)} formats, {equations:,} integer coefficients checked")
        print("Catalogue comparison uses the pinned prices in recipes.json. Run rebuild.py to check the source bytes.")
    return len(files), len(totals), equations


if __name__ == "__main__":
    check_set(read_manifest(), ROOT/"schemes")
