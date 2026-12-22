"""Independent OW-22 audit. Python standard library only. Never imports the producer."""

import argparse
import ast
import json
import struct
import zipfile
from collections import Counter, deque
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def compressed_floor(edges, sites, pins):
    """Compress actual two-site minus projectors to a pinned pair, in sixths."""
    # Three normalized source words, each with amplitude 1/sqrt(3).
    # A single isolated pin uses a second, off-graph home in the source word.
    positions = sorted(pins[0])
    free = [j for j in range(sites) if j not in positions]
    accepted = {tuple(pin[j] for j in positions) for pin in pins}
    matrix = {}
    for interior in product(range(6), repeat=len(free)):
        column = Counter()
        for pin in pins:
            word = [0] * sites
            for j, level in zip(free, interior):
                word[j] = level
            for j, level in pin.items():
                word[j] = level
            for a, b in edges:
                column[interior] += 1
                word[a], word[b] = word[b], word[a]
                if tuple(word[j] for j in positions) in accepted:
                    column[tuple(word[j] for j in free)] -= 1
                word[a], word[b] = word[b], word[a]
        matrix[interior] = column
    floor = None
    for word, column in matrix.items():
        radius = 0
        for other, entry in column.items():
            require(entry == matrix[other][word], 'compressed cost is not symmetric')
            if word != other:
                radius += abs(entry)
        bound = column[word] - radius
        floor = bound if floor is None else min(floor, bound)
    # Gershgorin gives a lower bound on the complete interior Hilbert space,
    # including entangled rays and mixtures. Check an actual saturating ray.
    host = (3,) * len(free)
    require(matrix[host][host] == floor and all(
        j == host or value == 0 for j, value in matrix[host].items()
    ), 'the claimed minimum is not attained by the uniform marked host')
    return Fraction(floor, 6)


def trace_or_cyclic(left, right, shift):
    return [{left: 3 + i, right: 3 + (i + shift) % 3} for i in range(3)]


def tensor_examples():
    output = {}
    for separation in range(1, 5):
        sites = separation + 1
        edges = [(j, j + 1) for j in range(separation)]
        connected = []
        homes = [compressed_floor(edges, sites + 1, trace_or_cyclic(j, sites, 0))
                 for j in (0, separation)]
        for shift in (0, 1):
            pair = compressed_floor(edges, sites, trace_or_cyclic(0, separation, shift))
            connected.append(str(pair - sum(homes)))
        require(connected == (['-2/3', '-1/6'] if separation == 1 else ['0', '0']),
                'wrong connected cost on the directly compressed path')
        output[str(separation)] = connected
    # With only tracial, individually observed pins, the cat state on all sites
    # is symmetric on every edge. This directly challenges the pure-pair premise.
    ghz = {(k,) * 4 for k in (3, 4, 5)}
    for a, b in combinations(range(4), 2):
        changed = set()
        for word in ghz:
            w = list(word)
            w[a], w[b] = w[b], w[a]
            changed.add(tuple(w))
        require(ghz == changed and len({w[a] for w in ghz}) == 3,
                'the marginal-only counterexample failed')
    return output


def planted_flux():
    """Minimize an independently added, unit-cost parity flux on a graph with cycles."""
    edges = [(0, 1), (1, 2), (2, 3), (0, 4), (4, 1), (4, 2)]
    minimum = {}
    for occupied in product((0, 1), repeat=len(edges)):
        boundary = set()
        for bit, edge in zip(occupied, edges):
            if bit:
                boundary.symmetric_difference_update(edge)
        if len(boundary) == 2:
            ends = tuple(sorted(boundary))
            minimum[ends] = min(minimum.get(ends, len(edges)), sum(occupied))
    read = [minimum[0, j] for j in (1, 2, 3)]
    require(read == [1, 2, 3], 'failed to detect planted separation work')
    return read


def distances_from(start, neighbours):
    dist = [-1] * len(neighbours)
    dist[start] = 0
    todo = deque([start])
    while todo:
        a = todo.popleft()
        for b in neighbours[a]:
            if dist[b] < 0:
                dist[b] = dist[a] + 1
                todo.append(b)
    return dist


def source_edges(path):
    """Read the registered one-cell literal or a federation's unmodified edges.npy."""
    if path.suffix == '.py':
        module = ast.parse(path.read_text())
        for stmt in module.body:
            if isinstance(stmt, ast.Assign) and isinstance(stmt.targets[0], ast.Name):
                if stmt.targets[0].id == 'CELL_SEAMS':
                    return list(ast.literal_eval(stmt.value))
        raise ValueError('registered cell seam list is missing')
    with zipfile.ZipFile(path) as archive, archive.open('edges.npy') as data:
        require(data.read(8) == b'\x93NUMPY\x01\x00', 'unexpected array header')
        size = struct.unpack('<H', data.read(2))[0]
        header = ast.literal_eval(data.read(size).decode('ascii'))
        require(header['descr'] == '<i8' and not header['fortran_order'], 'unexpected edge type')
        edges = list(struct.iter_unpack('<qq', data.read()))
    require(header['shape'] == (len(edges), 2), 'unexpected edge shape')
    return edges


def carrier_read(path, all_pairs, submitted):
    edges = source_edges(path)
    neighbours = [[] for _ in range(max(max(e) for e in edges) + 1)]
    for a, b in edges:
        require(a < b and b not in neighbours[a], 'self-loop or repeated edge')
        neighbours[a].append(b)
        neighbours[b].append(a)
    n = len(neighbours)
    if submitted:
        declared = set(map(tuple, submitted['external'][str(n // 12)]))
        for k in range(n // 12):
            declared.update((a + 12*k, b + 12*k) for a, b in submitted['internal'])
        require(declared == set(edges), 'submitted port-labelled edge set differs from its law source')
    dist = distances_from(0, neighbours)
    require(min(dist) == 0 and all(len(row) in (5, 6) for row in neighbours), 'carrier mismatch')
    result = {'ports': n, 'adjacent_pairs': len(edges), 'noncontacts': n*(n-1)//2-len(edges),
              'greatest_distance_from_port_0': max(dist)}
    if all_pairs:
        shells = Counter()
        for a in range(n):
            shells.update(distances_from(a, neighbours)[a + 1:])
        require(shells[1] == len(edges) and sum(shells.values()) == n*(n-1)//2,
                'independent pair census omitted endpoints')
        result['diameter'] = max(shells)
        result['pairs_at_diameter'] = shells[max(shells)]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--carriers', type=Path, help='model/executable_model/carriers directory')
    parser.add_argument('--input', type=Path, help='also compare every registered edge with a submitted INPUT.json')
    parser.add_argument('--all-pairs', action='store_true', help='check every pair on all supplied carriers')
    parser.add_argument('--require-unit-tail', action='store_true',
                        help='hostile check: require one unit per additional noncontact hop')
    args = parser.parse_args()
    minima = tensor_examples()
    result = {'connected_costs_trace_then_cyclic': minima, 'added_flux_work': planted_flux(),
              'marginal_only_symmetric_cat_clicks': 0}
    if args.carriers:
        paths = [args.carriers.parent / 'carrier.py', *(args.carriers / f'FEDERATION_LEVEL{n}.npz' for n in range(3))]
        submitted = json.loads(args.input.read_text()) if args.input else None
        boards = [carrier_read(path, args.all_pairs, submitted) for path in paths]
        require([b['greatest_distance_from_port_0'] for b in boards] == [3, 14, 32, 64],
                'distance calibration has changed')
        result['independently_read_carriers'] = boards
        if args.all_pairs:
            require([b['diameter'] for b in boards] == [3, 16, 35, 67], 'carrier diameter has changed')
    elif args.all_pairs or args.input:
        parser.error('--all-pairs and --input require --carriers')
    if args.require_unit_tail:
        require(Fraction(minima['3'][0]) - Fraction(minima['2'][0]) == 1,
                'one unit of measured work per noncontact hop rejected by the tensor census')
    print(json.dumps(result, sort_keys=True))


if __name__ == '__main__':
    main()
