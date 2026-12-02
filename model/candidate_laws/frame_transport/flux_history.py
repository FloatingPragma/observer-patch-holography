"""Memory required for the face readings of the localized boundary correction.

A scheduled blank-memory seam pulse moves a single excess unit against a
background of ones. One stationary hole on its starting cell makes that
cell's initial total twelve. The moving unit returns every port to the same
load after each closed circuit. Face comparisons measure its signed exports.
"""
from functools import lru_cache
from numbers import Integral

import networkx as nx
import numpy as np
from scipy.linalg import expm

from model.executable_model import carrier
from . import flux_completion, law


def _check(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-10, equal_nan=False)


@lru_cache(maxsize=None)
def _local_path(a, b, forbidden):
    graph = nx.Graph()
    graph.add_edges_from(law.CELL_SEAMS)
    if forbidden is not None:
        graph.remove_node(forbidden)
    return min(nx.all_shortest_paths(graph, a, b))


def _route_in_cell(start, end, hole):
    cell, a = divmod(start, law.PORTS)
    if end // law.PORTS != cell:
        raise ValueError('an internal route must stay on the same cell')
    omit = hole % law.PORTS if hole is not None and hole // law.PORTS == cell else None
    return [cell * law.PORTS + p for p in _local_path(a, end % law.PORTS, omit)]


def _port_walk(cell_walk, ends, start, hole=None):
    walk = [start]
    for u, v in zip(cell_walk, cell_walk[1:]):
        leave, arrive = ends[u, v]
        walk.extend(_route_in_cell(walk[-1], leave, hole)[1:])
        walk.append(arrive)
    walk.extend(_route_in_cell(walk[-1], start, hole)[1:])
    return walk


def _execute(walk, hole, size, native_seams):
    """Apply the certified (2,1) pulse to each sharp input; record net exports per mouth."""
    if (len(walk) < 2 or walk[0] != walk[-1] or hole in walk or not 0 <= hole < size
            or hole // law.PORTS != walk[0] // law.PORTS):
        raise ValueError('expected a closed circuit and a separate compensating hole on its starting cell')
    initial = np.ones(size, dtype=int)
    initial[hole], initial[walk[0]] = 0, 2
    loads, exports = initial.copy(), np.zeros_like(initial)
    for giver, receiver in zip(walk, walk[1:]):
        if (min(giver, receiver), max(giver, receiver)) not in native_seams:
            raise ArithmeticError('the scheduled pulse has no carrier seam')
        if (loads[giver], loads[receiver]) != (2, 1):
            raise ArithmeticError('the route left the certified seam sector')
        loads[giver], loads[receiver] = 1, 2
        if giver // law.PORTS != receiver // law.PORTS:
            exports[giver] += 1
            exports[receiver] -= 1
    if not np.array_equal(loads, initial):
        raise ArithmeticError('the circuit did not restore the registered preparation')
    return initial, exports


def _read_face(cost, face):
    """Two reference quadratures after controlled transfers around an oriented triangle."""
    amplitude = 1 + 0j
    for a, b in zip(face, face[1:] + face[:1]):
        # -2 H[b,a] is the exchange amplitude. At exposure pi the isolated
        # one-load seam is this swap (the common agreement phase is one).
        amplitude *= -2 * cost[b, a]
    _check(abs(amplitude), 1)
    return np.array([abs(1 + ref * amplitude) ** 2 / 4 for ref in (1, -1, -1j, 1j)])


def _sixty_readings(car, graph, ends, start, native_seams):
    u, v = next(iter(ends))
    opened = graph.copy()
    opened.remove_edge(u, v)
    cell_walk = [u] + min(nx.all_shortest_paths(opened, v, u))
    walk = _port_walk(cell_walk, ends, start)
    hole = next(q for q in range(u * 12, (u + 1) * 12) if q not in walk)
    initial, exports = _execute(walk, hole, car.n, native_seams)
    here = slice(12 * u, 12 * (u + 1))
    face = next(f for f in law.faces() if start % 12 in f and sum(exports[here][list(f)]) == 1)
    signed = []
    for species in law.FRAMED:
        stateless = _read_face(flux_completion.uniform_cost(species, initial[here]), face)
        distributions = []
        for winding in range(61):
            cost = flux_completion.completed_cost(species, initial[here], winding * exports[here])
            probabilities = _read_face(cost, face)
            _check(probabilities.reshape(2, 2).sum(axis=1), 1)
            distributions.append(probabilities)
        p = np.array(distributions)
        _check(p[0], stateless)
        period = 60 // abs(species.load)
        _check(p[:-period], p[period:])
        if len(np.unique(p[:period].round(9), axis=0)) != period:
            raise ArithmeticError('the single-charge interference lost a distinct winding')
        quadrature = (p[:, 0] - p[:, 1]) + 1j * (p[:, 2] - p[:, 3])
        _check(quadrature, quadrature[0] * np.exp(2j * np.pi * species.load * np.arange(61) / 60))
        signed.append(p)
    table = np.column_stack(signed)
    distinct = len(np.unique(table[:60].round(9), axis=0))
    _check(table[0], table[60])
    if distinct != 60:
        raise ArithmeticError('the complete face menu failed to distinguish the windings')
    return {'port_walk': walk, 'hole': hole, 'face': list(face), 'pulses_per_circuit': len(walk) - 1,
            'different_two_charge_readings': distinct, 'first_quadrature_repeat': 60}


def recover_edges(tree, root, divergences, chord_values):
    """Reconstruct oriented exports modulo sixty, given the net outflow of each cell."""
    def integer(value):
        return isinstance(value, Integral) and not isinstance(value, (bool, np.bool_))

    balances = list(divergences)
    if (tree.is_directed() or tree.is_multigraph() or not len(tree) or not nx.is_tree(tree)
            or not integer(root) or root not in tree or any(not integer(v) for v in tree)
            or set(tree) != set(range(len(balances))) or any(not integer(v) for v in balances)):
        raise ValueError('expected a spanning tree on numbered cells and one integer divergence per cell')
    balances = list(map(int, balances))
    result = {}
    for edge, amount in chord_values.items():
        if not isinstance(edge, tuple) or len(edge) != 2 or any(not integer(v) or v not in tree for v in edge):
            raise ValueError('a chord must join numbered cells in the tree')
        u, v = edge
        if u >= v or tree.has_edge(u, v) or not integer(amount):
            raise ValueError('expected an oriented non-tree chord with integer export')
        amount = int(amount) % 60
        result[edge] = amount
        balances[u] -= amount
        balances[v] += amount
    for parent, child in reversed(list(nx.bfs_edges(tree, root))):
        edge = tuple(sorted((child, parent)))
        result[edge] = (balances[child] if child < parent else -balances[child]) % 60
        balances[parent] += balances[child]
    if balances[root] % 60:
        raise ValueError('total cell divergence must vanish modulo sixty')
    return result


def _graph_audit(level):
    car = carrier.federation(level)
    native_seams = {tuple(sorted(edge)) for edge in car.seams}
    external = sorted((int(p), int(q)) for p, q in car.external)
    edges = [(p // 12, q // 12) for p, q in external]
    graph = nx.Graph()
    graph.add_edges_from(edges)
    if not nx.is_connected(graph) or graph.number_of_edges() != len(edges):
        raise ArithmeticError('the gateway graph must be simple and connected')
    ends = dict(zip(edges, external, strict=True))
    ends.update({(v, u): (q, p) for (u, v), (p, q) in zip(edges, external, strict=True)})
    start = external[0][0]
    root = start // 12
    for u in graph:
        mouths = {ends[u, v][0] % 12 for v in graph[u]}
        if len(mouths) != 3 or any(not any(mouths.intersection(f) == {m} for f in law.faces()) for m in mouths):
            raise ArithmeticError('a mouth lacks its own face probe')
    hole = next(q for q in range(root * 12, (root + 1) * 12) if q not in {ends[root, v][0] for v in graph[root]})
    tree = nx.bfs_tree(graph, root, sort_neighbors=sorted).to_undirected()
    paths = nx.single_source_shortest_path(tree, root)
    chords = [(u, v) for u, v in edges if not tree.has_edge(u, v)]
    chord_ports = [ends[u, v][0] for u, v in chords]
    # Each fundamental circuit writes only its own chord. Tree exports are
    # then unique by leaf elimination, even over the non-field Z/60.
    for i, (u, v) in enumerate(chords):
        walk = _port_walk(paths[u] + paths[v][::-1], ends, start, hole)
        _, exports = _execute(walk, hole, car.n, native_seams)
        expected = np.zeros(len(chords), dtype=int)
        expected[i] = 1
        if not np.array_equal(exports[chord_ports], expected) or np.any(exports.reshape(-1, 12).sum(axis=1)):
            raise ArithmeticError('a fundamental circuit changed another chord or the source totals')
        recovered = recover_edges(tree, root, np.zeros(len(graph), dtype=int), dict(zip(chords, expected, strict=True)))
        if any(recovered[e] != exports[ends[e][0]] % 60 for e in edges):
            raise ArithmeticError('the stored chords do not reconstruct this circuit')
    return ({'cells': len(graph), 'external_seams': len(edges), 'independent_chords': len(chords),
             'minimum_joint_bits_for_face_history': (60 ** len(chords) - 1).bit_length()},
            _sixty_readings(car, graph, ends, start, native_seams) if level == 0 else None)


def run():
    # This is an addressed registered seam alone, with the other contact and
    # degree terms held off. Check the full output including written collars.
    seam = law.seam(law.REGISTERED, 0, 1)
    pulse = expm(-1j * np.pi * seam.h) @ seam.J
    for state in ((2, 1), (1, 2)):
        _check(pulse[:, seam.loads.index(state)], seam.J[:, seam.loads.index(state[::-1])])
    boards = []
    for level in (0, 1, 2):
        board, example = _graph_audit(level)
        boards.append(board)
        if level == 0:
            witness = example
    return {'federations': boards, 'repeated_circuit': witness}
