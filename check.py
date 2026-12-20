#!/usr/bin/env python3
"""Independent integer replay of saved Perminov reduced JSON.

No SMRT imports, shared parser, optimizer, or numerical arithmetic. U and V
are rank-by-input; returned W is ordinary (row-major output)-by-rank. Stored
W outputs are trace ordered (column-major ordinary outputs), converted once.
Every nonempty sparse expression is evaluated left to right; n operands cost
n-1 binary signed additions, including repeated operands (doubling). Unary
signs/copies are free. All listed expressions are charged, including dead ones.
Map hashes cover json.dumps(matrix, separators=(',', ':'), ensure_ascii=True)
encoded as ASCII with NO final newline. The file digest covers original bytes.
"""

import argparse
import hashlib
import json
from pathlib import Path
import sys


class Invalid(ValueError):
    pass


def require(condition, message):
    if not condition:
        raise Invalid(message)


def integer(value, label, minimum=0):
    require(type(value) is int and value >= minimum, f"{label}: invalid integer")
    return value


def object_pairs(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, f"duplicate JSON key: {key}")
        result[key] = value
    return result


def bad_constant(value):
    raise Invalid(f"nonfinite JSON constant: {value}")


def parse_row(row, available, label):
    require(type(row) is list and len(row) > 0, f"{label}: empty/non-list expression")
    parsed = []
    for number, term in enumerate(row):
        name = f"{label}[{number}]"
        require(type(term) is dict and set(term) == {'index', 'value'}, f"{name}: malformed term")
        index = integer(term['index'], name + '.index')
        require(index < available, f"{name}: forward/out-of-range reference {index}")
        sign = term['value']
        require(type(sign) is int and sign in (-1, 1), f"{name}: coefficient must be +/-1")
        parsed.append((index, sign))
    return tuple(parsed)


def parse_stage(data, key, width, count):
    fresh = data[key + '_fresh']
    outputs = data[key]
    require(type(fresh) is list, f"{key}_fresh: expected list")
    require(type(outputs) is list and len(outputs) == count, f"{key}: wrong output cardinality")
    gates = [parse_row(row, width + i, f"{key}_fresh[{i}]") for i, row in enumerate(fresh)]
    taps = [parse_row(row, width + len(gates), f"{key}[{i}]") for i, row in enumerate(outputs)]
    return width, gates, taps


def expression(row, wires):
    # Explicit signed scalar additions; no expanded-map multiplication here.
    index, sign = row[0]
    result = wires[index] if sign == 1 else -wires[index]
    for index, sign in row[1:]:
        result = result + wires[index] if sign == 1 else result - wires[index]
    return result


def replay(stage, inputs):
    width, gates, taps = stage
    require(len(inputs) == width, 'internal input cardinality')
    wires = list(inputs)
    for row in gates:
        wires.append(expression(row, wires))
    return [expression(row, wires) for row in taps]


def expand(stage):
    width, _, taps = stage
    matrix = [[0] * width for _ in taps]
    for coordinate in range(width):
        unit = [0] * width
        unit[coordinate] = 1
        for row, coefficient in zip(matrix, replay(stage, unit), strict=True):
            row[coordinate] = coefficient
    return matrix


def stage_details(stage):
    width, gates, taps = stage
    needed = {i for row in taps for i, _ in row}
    active = set()
    for g in range(len(gates) - 1, -1, -1):
        if width + g in needed:
            active.add(g)
            needed.update(i for i, _ in gates[g])
    fresh_cost = sum(len(row) - 1 for row in gates)
    output_cost = sum(len(row) - 1 for row in taps)
    return {
        'fresh_expressions': len(gates),
        'fresh_cost': fresh_cost,
        'output_expressions': len(taps),
        'output_cost': output_cost,
        'total': fresh_cost + output_cost,
        'dead_fresh_indices': [width + i for i in range(len(gates)) if i not in active],
        'binary_fresh_singleton_taps': all(len(row) == 2 for row in gates) and all(len(row) == 1 for row in taps),
    }


def matrix_hash(matrix):
    return hashlib.sha256(json.dumps(matrix, separators=(',', ':'), ensure_ascii=True).encode('ascii')).hexdigest()


def verify_bytes(raw, expected_shape=None, expected_rank=None, expected_cost=None):
    digest = hashlib.sha256(raw).hexdigest()
    require(bool(raw.strip()), 'empty input')
    data = json.loads(raw, object_pairs_hook=object_pairs, parse_constant=bad_constant)
    keys = {'n', 'm', 'z2', 'complexity', 'u_fresh', 'u', 'v_fresh', 'v', 'w_fresh', 'w'}
    require(type(data) is dict and set(data) == keys, 'wrong top-level fields')
    shape = data['n']
    require(type(shape) is list and len(shape) == 3, 'n: expected three dimensions')
    m, k, n = [integer(x, 'dimension', 1) for x in shape]
    rank = integer(data['m'], 'm (rank)', 1)
    require(data['z2'] is False, 'integer verification requires z2=false')
    if expected_shape is not None:
        require(list(expected_shape) == shape, 'shape does not match expectation')
    if expected_rank is not None:
        require(expected_rank == rank, 'rank does not match expectation')
    declared = data['complexity']
    require(type(declared) is dict and set(declared) == {'naive', 'reduced'}, 'malformed complexity')
    for key in declared:
        integer(declared[key], 'complexity.' + key)
    stages = [parse_stage(data, 'u', m * k, rank), parse_stage(data, 'v', k * n, rank), parse_stage(data, 'w', rank, m * n)]
    u, v, trace_w = [expand(stage) for stage in stages]
    # Trace C^T coordinate j*m+i becomes ordinary C coordinate i*n+j.
    w = [trace_w[j * m + i] for i in range(m) for j in range(n)]
    for name, matrix in zip(('U', 'V', 'W'), (u, v, w), strict=True):
        require(all(x in (-1, 0, 1) for row in matrix for x in row), f'{name}: expanded coefficients not ternary')
        require(all(any(row) for row in matrix), f'{name}: zero expanded row')
    require(all(any(row[t] for row in w) for t in range(rank)), 'W: inactive product column')
    details = dict(zip(('U', 'V', 'W'), [stage_details(s) for s in stages], strict=True))
    costs = {name: info['total'] for name, info in details.items()}
    if expected_cost is not None:
        require(list(costs.values()) == list(expected_cost), 'cost breakdown does not match expectation')
    total = sum(costs.values())
    naive = sum(sum(x != 0 for x in row) - 1 for matrix in (u, v, w) for row in matrix)
    require(declared['reduced'] == total, f'declared reduced cost {declared["reduced"]} != actual {total}')
    require(declared['naive'] == naive, f'declared naive cost {declared["naive"]} != actual {naive}')
    checked = 0
    for a in range(m * k):
        for b in range(k * n):
            left = [0] * (m * k)
            right = [0] * (k * n)
            left[a] = right[b] = 1
            # Replay input stages for EVERY elementary input basis pair.
            left_factors = replay(stages[0], left)
            right_factors = replay(stages[1], right)
            products = [x * y for x, y in zip(left_factors, right_factors, strict=True)]
            trace_outputs = replay(stages[2], products)
            for i in range(m):
                for j in range(n):
                    actual = trace_outputs[j * m + i]
                    expected = int(a // k == i and a % k == b // n and b % n == j)
                    require(actual == expected, f'tensor mismatch A[{a}] B[{b}] C[{i},{j}]: {actual} != {expected}')
                    checked += 1
    require(checked == (m * k * n) ** 2, 'incomplete tensor check')
    return {
        'ok': True, 'sha256': digest, 'shape': shape, 'rank': rank,
        'cost': costs | {'total': total}, 'naive': naive,
        'identities_checked': checked,
        'map_sha256': {name: matrix_hash(matrix) for name, matrix in zip(('U', 'V', 'W'), (u, v, w), strict=True)},
        'map_dimensions': {'U': [rank, m * k], 'V': [rank, k * n], 'W': [m * n, rank]},
        'stages': details,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('file', type=Path)
    parser.add_argument('--shape', type=int, nargs=3, metavar=('M', 'K', 'N'))
    parser.add_argument('--rank', type=int)
    parser.add_argument('--cost', type=int, nargs=3, metavar=('U', 'V', 'W'))
    args = parser.parse_args()
    raw = None
    try:
        raw = args.file.read_bytes()
        report = verify_bytes(raw, args.shape, args.rank, args.cost)
    except (OSError, ValueError, TypeError, KeyError, RecursionError, OverflowError) as error:
        report = {'ok': False, 'error': str(error)}
        if raw is not None:
            report['sha256'] = hashlib.sha256(raw).hexdigest()
        print(json.dumps(report, sort_keys=True, ensure_ascii=True))
        return 1
    print(json.dumps(report, sort_keys=True, ensure_ascii=True))
    return 0


if __name__ == '__main__':
    sys.exit(main())
