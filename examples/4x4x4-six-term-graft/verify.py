"""Rebuild the example, check the circuit and compare rational dependencies."""
import argparse
from collections import Counter
from hashlib import sha256
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import construct
import check
import compare
import rebuild
from check import require

# In each reference, each leg's 49 directions form a 7 by 7 grid of
# Kronecker products. These are generators for the individual sets of
# directions, not the alignment of the three legs into products.
PERMINOV = (
    [[4], [3, 4], [2], [1], [1, 3], [1, 3, 4], [1, 2, 3, 4]],
    [[4], [3], [2], [1, -2, -3], [1, -2, -3, 4], [1, -2], [1, -3]],
    [[4], [2], [3, 4], [1, -3, -4], [1, -3], [1, 2, -3, -4], [1]],
)
PL_INPUT = [[4], [3], [2], [1, -2], [1, -2, 3, -4], [1, -2, 3], [1, 3]]
PLINOPT = (PL_INPUT, PL_INPUT,
           [[4], [2], [3], [1, -3], [1, 2, -3, -4], [1, -3, 2], [1, 2]])

DIGESTS = {
    "4x4x4_m49_ZT_nearest.json": "247f532096ff9d8ea9bbf57a4c37fa3650665dd74f8ce3c33abca2a9e79cb0c3",
    construct.FILENAME: "57925070dc5409e53fcdcec7ff7ae0f5bfb9785f850a0baf4c6ed1830fac02cd",
    "4x4x4_49_156_L.slp": "76a58c9d0764021ff22e64ab1cca4a984218aea03388c04cc67265dd36fcd047",
    "4x4x4_49_156_R.slp": "f88bb7d14cbe2a5b226aad5e868583a5f3d0d8771514b37568561b1de066bc29",
    "4x4x4_49_156_P.slp": "b866be718b65771d0812109476b583067db7a77d28d0021d7d18fc0d74c841e4",
}


def grid(generators):
    maps = []
    for leg in generators:
        rows = [construct.sparse(a, 4) for a in leg]
        maps.append([construct.kron(a, b) for a in rows for b in rows])
    return maps


def directions(rows):
    # Nonzero ternary vectors are proportional over Q exactly up to sign.
    return Counter(max(tuple(x), tuple(-v for v in x)) for x in rows)


def counts(maps):
    """Count index triples, with multiplicity, in each leg over Q."""
    return tuple(compare.dependent_triples(rows) for rows in maps)


def checked(raw, costs=None):
    receipt = check.verify_bytes(raw, construct.SHAPE, 49, costs)
    print(f"  {receipt['identities_checked']} integer coefficients, "
          f"{receipt['cost']['total']} additions, expanded cost {receipt['naive']}")
    return rebuild.source_maps(raw)


def nearest(raw):
    # Original path indices refer to a shrinking zero-based list. Our
    # checker uses stable labels. Transposing every T commutes with the moves.
    state = dict(enumerate(map(list, construct.schoolbook(4))))
    for step in rebuild.parse(raw)["path"][:64]:
        labels = list(state)
        a, b = labels[step["index1"]], labels[step["index2"]]
        i, j, k = ["UVT"[step[q]] for q in "ijk"]
        if step["op"] == "flip":
            construct.move(state, [a, b, i, j, 1], reduce=False)
        else:
            require(step["op"] == "reduce", "unknown step")
            construct.move(state, [a, b, k, 1], reduce=True)
    recipe = rebuild.parse((HERE / "construction.json").read_bytes())
    require(sorted(state.values()) == sorted(construct.start(recipe).values()),
            "seed differs from step 64")


def parse_slp(raw, width, size, cost):
    """Expand the limited signed-sum grammar of the three pinned PLinOpt files."""
    wires = {f"i{i}": construct.sparse([i+1], width) for i in range(width)}
    charge = 0
    for line in raw.decode("ascii").splitlines():
        out, expr = line.removesuffix(";").split(":=")
        require(re.fullmatch(r"[oz]\d+", out) and out not in wires, "invalid assignment")
        terms = re.findall(r"([+-]?)([izo]\d+)", expr)
        require(terms and "".join(s+x for s, x in terms) == expr and
                all(s for s, x in terms[1:]), "invalid expression")
        wires[out] = [sum((-1 if s == "-" else 1)*wires[x][j] for s, x in terms)
                      for j in range(width)]
        charge += len(terms) - 1
    require(charge == cost, "unexpected PLinOpt cost")
    return [wires[f"o{j}"] for j in range(size)]


def sources(folder):
    files = {}
    for name, digest in DIGESTS.items():
        raw = (folder / name).read_bytes()
        require(sha256(raw).hexdigest() == digest, f"wrong source bytes for {name}")
        files[name] = raw
    nearest(files["4x4x4_m49_ZT_nearest.json"])
    catalogue = checked(files[construct.FILENAME], construct.COSTS)
    u, v, w = [parse_slp(files[f"4x4x4_49_156_{s}.slp"], a, b, cost)
               for s, a, b, cost in (("L", 16, 49, 41), ("R", 16, 49, 41), ("P", 49, 16, 74))]
    plinopt = [u, v, list(map(list, zip(*w)))]
    rebuild.validate_maps(plinopt, construct.SHAPE, 49)
    require(rebuild.tensor(zip(*plinopt)) == rebuild.tensor(construct.schoolbook(4)),
            "PLinOpt tensor mismatch")
    for actual, model in ((catalogue, PERMINOV), (plinopt, PLINOPT)):
        require(list(map(directions, actual)) == list(map(directions, grid(model))),
                "reference directions differ")
    print("Source hashes, step 64, both reference programs and all six grids verified.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, help="directory with the five pinned public files")
    parser.add_argument("--compare", type=Path, help="another reduced 4x4x4 JSON at 49 products")
    args = parser.parse_args()
    raw = (HERE / construct.FILENAME).read_bytes()
    require(construct.construct() == raw, "reconstructed bytes differ")
    print("Rebuilt the schedule from 56 products, one six-term graft, 55 flips and 7 reductions.")
    example = checked(raw, construct.COSTS)
    result = counts(example)
    require(result == (36, 33, 31), "unexpected example counts")
    print(f"Example dependent triples (U, V, T) = {result}")
    for name, model in (("Perminov", PERMINOV), ("PLinOpt", PLINOPT)):
        maps = grid(model)
        require(all(len(directions(leg)) == 49 for leg in maps), "degenerate grid")
        ref = counts(maps)
        require(ref == (42, 42, 42) and sorted(ref) != sorted(result), "comparison failed")
        print(f"{name} reference grids = {ref}, inequivalent over Q")
    if args.sources:
        sources(args.sources)
    if args.compare:
        other = counts(checked(args.compare.read_bytes()))
        print(f"Comparison schedule = {other}")
        if sorted(other) != sorted(result):
            print("Different counts prove inequivalence over Q to the example.")
        else:
            print("Matching counts are inconclusive.")


if __name__ == "__main__":
    main()
