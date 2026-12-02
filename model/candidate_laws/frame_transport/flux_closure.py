"""Registered seam writes on the domain of the two framed species.

With a fresh blank pointer on each selected seam, a specified sequence of k
coins has probability 2**(-k) on a sharp registered placement. Its final
loads and retained contrasts determine all earlier loads by reversing the
schedule: at each write the sum is conserved and the old difference is read
from the pointer. Thus distinct placements cannot cancel on a failing branch,
also with a reference attached. The safe span for every selectable schedule
is the span of the placements with no witness. The schedule witnessing a
failure may depend on the placement.
"""
from collections import Counter, deque

import networkx as nx
import numpy as np

from model.executable_model import carrier
from . import law


def crossing_fixture():
    """First external seam of the 20-cell carrier, with 12 registered units on each side."""
    a, b = carrier.federation(0).external[0]
    board = carrier.cell()
    left = np.ones(law.PORTS, dtype=int)
    right = left.copy()
    p, q = a % law.PORTS, b % law.PORTS
    left[p], left[min(board.neighbours[p])] = 2, 0
    right[q], right[min(board.neighbours[q])] = 0, 2
    return (a, b), (left, right)


def _check(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def _face_closure():
    """Product of the twenty prescribed oriented face holonomies, in twelfths of a turn."""
    faces = law.faces()
    oriented = Counter((a, b) for face in faces for a, b in zip(face, face[1:] + face[:1]))
    seams = set(carrier.CELL_SEAMS)
    _check(set(oriented) == seams | {(b, a) for a, b in seams}
           and set(oriented.values()) == {1}, 'face boundaries do not cancel on every seam')
    _check(Counter(p for face in faces for p in face) == {p: 5 for p in range(law.PORTS)},
           'registered port flux is not counted five times')
    # A spanning tree in the connected dual graph solves prescribed integer
    # curls modulo 60: eliminate a leaf using its shared edge and pass its
    # residual to its parent. The root equation is exactly the total-flux test.
    seen = {0}
    todo = [0]
    while todo:
        here = set(faces[todo.pop()])
        for i, face in enumerate(faces):
            if i not in seen and len(here.intersection(face)) == 2:
                seen.add(i)
                todo.append(i)
    _check(len(seen) == len(faces) == 20, 'disconnected dual or missing faces')
    allowed = {}
    for species in law.FRAMED:
        good = []
        for total in range(2 * law.PORTS + 1):
            # One representative per total; the incidence count above proves
            # the result for every placement. Include the native odd-charge sign.
            loads = np.clip(total - 2 * np.arange(law.PORTS), 0, 2)
            flux = 0
            for face in faces:
                odd = sum(int(law.UNIT_LINKS[a, b]) for a, b in zip(face, face[1:] + face[:1])) % 2
                flux += species.load * (sum(int(loads[p]) for p in face) + 30 * odd)
            _check(flux % 60 == (5 * species.load * total) % 60, 'wrong whole-cell phase')
            if flux % 60 == 0:
                good.append(total)
        allowed[species.name] = good
    return allowed


def _registered_branches(a, b):
    """Read both coin-and-contrast labels and both loads from the actual blank-memory echo."""
    seam = law.seam(law.REGISTERED, a, b)
    n = len(seam.loads)
    blank, written = np.split(seam.U @ seam.J, [n])
    _check(np.allclose(blank, 0, atol=1e-12, rtol=0), 'blank survived a registered write')
    table = np.empty((3, 3, 2, 2), dtype=int)
    for col, (x, y) in enumerate(seam.loads):
        expected = np.zeros_like(written[:, col])
        for coin in (0, 1):
            first = (x + y) // 2 + coin * ((x + y) % 2)
            label = seam.labels.index((coin, x - y))
            entry = label * n + seam.loads.index((first, x + y - first))
            expected[entry] = 1 / np.sqrt(2)
            # Read back the live port outcome and the memory label.
            block = written[label * n:(label + 1) * n, col]
            table[x, y, coin] = seam.loads[int(np.argmax(abs(block)))]
        _check(np.allclose(written[:, col], expected, atol=1e-12, rtol=0),
               'registered echo disagrees with a labelled native balance branch')
    return table


def _safe_support(grid, incoming_port, table):
    """Classify every admissible cell by its gateway value and distance to a differing site.

    Follow a shortest path from the closest defect to the gateway. Every
    intervening site has the gateway value. Verify on the registered coin
    branches that the defect can advance past each of these sites, then
    through an external seam whose other port also has the gateway value.
    None of these writes reuses a memory.
    """
    board = carrier.cell()
    parent = {incoming_port: None}
    todo = deque([incoming_port])
    while todo:
        p = todo.popleft()
        for q in board.neighbours[p]:
            if q not in parent:
                parent[q] = p
                todo.append(q)
    order = list(parent)
    base = grid[:, incoming_port]
    first = np.argmax(grid[:, order] != base[:, None], axis=1)
    profile = Counter()
    for i, site in enumerate(order):
        rows = np.flatnonzero(first == i)
        value = base[rows]
        current = grid[rows, site]
        distance = 0
        # i=0 is the all-equal case (argmax of an all-false row).
        if i == 0:
            _check(np.all(grid[rows] == value[:, None]), 'unresolved differing site')
        while parent[site] is not None:
            site = parent[site]
            _check(np.all(grid[rows, site] == value), 'shortest path met another defect')
            destinations = table[current, value, :, 1]
            moves = destinations != value[:, None]
            _check(np.all(moves.any(axis=1)), 'no coin carries the defect along the route')
            current = destinations[np.arange(len(rows)), np.argmax(moves, axis=1)]
            distance += 1
        if distance:
            _check(np.all(np.any(table[current, value, :, 0] != current[:, None], axis=1)),
                   'defect cannot cross the gateway')
        for v in range(3):
            count = np.count_nonzero(value == v)
            if count:
                profile[(v, distance)] += int(count)
    return profile


def _federation_support(grid, table, reference_profile):
    """Intersect the necessary and sufficient two-cell conditions on the connected boards."""
    for port in range(law.PORTS):
        _check(_safe_support(grid, port, table) == reference_profile,
               'the patch classification depends on the gateway mouth')
    counts = {}
    for level in (0, 1, 2):
        board = carrier.federation(level)
        cells = board.n // law.PORTS
        graph = nx.Graph()
        graph.add_nodes_from(range(cells))
        graph.add_edges_from((p // law.PORTS, q // law.PORTS) for p, q in board.external)
        _check(cells > 1 and nx.is_connected(graph) and not nx.number_of_selfloops(graph),
               'the carrier must connect distinct cells')
        # A nonuniform pair anywhere has its local witness with the other
        # gateways held. All local pairs safe forces one common ternary value.
        counts[str(cells)] = len({v for v in range(3) if (table[v, v] == v).all()})
        _check(counts[str(cells)] == 3, 'a uniform load can escape')
    return counts


def run():
    (a, b), backgrounds = crossing_fixture()
    common = _face_closure()
    allowed = sorted(set.intersection(*(set(values) for values in common.values())))
    _check(allowed == [0, law.PORTS, 2 * law.PORTS], 'unexpected joint frame domain')
    for total in range(2 * law.PORTS + 1):
        state = np.clip(total - 2 * np.arange(law.PORTS), 0, 2)
        for species in law.FRAMED:
            try:
                cost = law.framed_cell_cost(species, state)
            except ValueError as exc:
                if total in allowed or 'multiple of twelve' not in str(exc):
                    raise
            else:
                _check(total in allowed and np.allclose(cost, cost.conj().T),
                       'native frame does not implement its common domain')
    table = _registered_branches(a, b)
    seam = law.seam(law.REGISTERED, a, b)
    for cell_offset in ((a // law.PORTS) * law.PORTS, (b // law.PORTS) * law.PORTS):
        for u, v in carrier.CELL_SEAMS:
            local = law.seam(law.REGISTERED, cell_offset + u, cell_offset + v)
            _check(np.array_equal(local.W, seam.W), 'internal registered write differs from the event table')
    _check(np.all(table.sum(axis=3) == np.add.outer(range(3), range(3))[:, :, None]),
           'internal write changes the total of its own cell')
    # Initial register alphabet 0,1,2. Compress Cartesian products by the
    # endpoint and nearest defect; no uniform distribution on inputs is assumed.
    grid = (np.arange(3 ** law.PORTS, dtype=np.int32)[:, None] // (3 ** np.arange(law.PORTS, dtype=np.int32))) % 3
    grid = grid[np.isin(grid.sum(axis=1), allowed)].astype(np.int8)
    profiles = [_safe_support(grid, p % law.PORTS, table) for p in (a, b)]
    escaping_coins = Counter()
    escape_depth = Counter()
    for (x, dx), nx in profiles[0].items():
        for (y, dy), ny in profiles[1].items():
            coins = int(np.count_nonzero(table[x, y, :, 0] != x))
            escaping_coins[coins] += nx * ny
            # Unequal ports admit an immediate crossing. For equal ports,
            # use the nearer of the two defects. Two uniform cells agree
            # everywhere if their gateway ports agree.
            if x != y:
                depth = 1
            elif dx or dy:
                depth = 1 + min(d for d in (dx, dy) if d)
            else:
                depth = 0
            escape_depth[depth] += nx * ny
    _check(sum(escape_depth.values()) == len(grid) ** 2 and escape_depth[0] == 3,
           'two-cell escape classification incomplete')
    # The isolated blank-memory generator exposes a different exit from the
    # very same registered preparation. In the full sum this offdiagonal
    # entry can only come from the gateway swapping these two endpoints.
    exchange = np.eye(len(seam.loads))[:, [seam.loads.index((y, x)) for x, y in seam.loads]]
    contrast = np.diag([(x - y) ** 2 for x, y in seam.loads])
    generator = (np.eye(len(seam.loads)) - exchange) / 2 + law.REGISTERED.kappa * contrast
    _check(np.allclose(seam.h @ seam.J, seam.J @ generator, atol=1e-12, rtol=0),
           'blank seam generator lost its registered exchange')
    energies, vectors = np.linalg.eigh(seam.reduced())
    pulse = (vectors * np.exp(-1j * np.pi * energies)) @ vectors.conj().T
    _check(np.allclose(pulse, exchange, atol=1e-12, rtol=0), 'isolated pi pulse does not exchange the loads')
    incoming = tuple(int(s[p % law.PORTS]) for s, p in zip(backgrounds, (a, b)))
    balanced = table[incoming][0]
    _check(np.array_equal(balanced, table[incoming][1]), 'fixture crossing depends on the coin')
    post = []
    for state, p, new in zip(backgrounds, (a % law.PORTS, b % law.PORTS), balanced):
        after = state.copy()
        after[p] = new
        post.append(after)
        for species in law.FRAMED:
            before = law.framed_cell_cost(species, state)
            _check(np.allclose(before, before.conj().T), 'inadmissible prepared framed cell')
            try:
                law.framed_cell_cost(species, after)
            except ValueError as exc:
                if 'multiple of twelve' not in str(exc):
                    raise
            else:
                raise ArithmeticError('native frame accepted the escaped preparation')
    after_totals = [int(s.sum()) for s in post]
    swapped = seam.loads[int(np.argmax(abs(pulse[:, seam.loads.index(incoming)])))]
    swap_totals = [int(s.sum()) - x + y for s, x, y in zip(backgrounds, incoming, swapped)]
    # With no framed probe the two registered observers can keep reading:
    # take the freshly balanced donor mouth and its zero-load internal neighbour.
    p = a % law.PORTS
    neighbour = min(carrier.cell().neighbours[p])
    next_input = int(post[0][p]), int(post[0][neighbour])
    next_table = _registered_branches(a, a - p + neighbour)
    return {'allowed_totals_by_charge': common, 'allowed_common_totals': allowed,
            'universally_safe_registered_span_dimension_by_federation': _federation_support(grid, table, profiles[0]),
            'two_cell_registered_placements': int(len(grid)) ** 2,
            'placements_by_number_of_escaping_coins': dict(sorted((str(k), v) for k, v in escaping_coins.items())),
            'placements_by_witness_writes_zero_if_safe': dict(sorted((str(k), v) for k, v in escape_depth.items())),
            'crossing': {'ports': [a, b], 'signed_contrast': incoming[0] - incoming[1], 'coins': [0, 1],
                         'registered_continuation_outputs_by_coin': next_table[next_input].tolist(),
                         'registered_totals_after_write': after_totals,
                         'whole_cell_residues_in_twelfths': {
                             s.name: [(s.load * t) % law.PORTS for t in after_totals] for s in law.FRAMED},
                         'registered_totals_after_isolated_swap': swap_totals}}
