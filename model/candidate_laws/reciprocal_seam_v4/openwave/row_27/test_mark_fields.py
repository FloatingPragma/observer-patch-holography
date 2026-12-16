"""Independent flux replay and honeycomb area checks for the paired comparisons."""

from collections import Counter
from fractions import Fraction as Q
import json

import numpy as np
from scipy.sparse import coo_matrix

from . import mark_fields as m


def test_registration_and_ranks():
    receipt = json.loads(m.OUT.read_text())
    assert m.report() == receipt
    ports, areas = m.chart()
    ranks = m.rank_table()
    assert Counter(ranks.values()) == {0: 51, 1: 370, 2: 756}
    for n, r in ranks.items():
        rows = ports[n]
        # Local oriented incidence rank on bounded faces alone.
        active = sorted(m.known(rows, areas))
        if active:
            v = np.array(
                [[row.get(i, 0) if row else 0 for i in active] for row in rows]
            )
            assert not np.any(v.sum(axis=0))
            assert np.linalg.matrix_rank(v) == r
        else:
            assert not r
    # Two inner-face senders resolve the two axes at the exceptional mark.
    w = 1597149568
    assert receipt["exterior_marks"] == [w]
    for sender, response in ((w, [2, -1, -1]), (1597170242, [1, 0, -1])):
        u = ports[sender][0]
        assert all(areas[i] > 0 for i in u)
        assert [
            sum(x * v.get(i, 0) for i, x in u.items()) for v in ports[w]
        ] == response
    for n in (2388, 2383, 2372, 3673):
        assert all(ranks[w] == 2 for w in receipt["witnesses"][str(n)])


def test_hexagon_counts():
    # Flood across omitted seams on the dual triangular lattice.
    ports, areas = m.chart()
    names, links, parity = m.screen_patch.read()
    steps = [(1, 0), (0, 1), (-1, -1)]
    start = next(i for i in np.where(parity == 0)[0] if names[i] in ports)
    coords = {start: (0, 0)}
    todo = [start]
    while todo:
        i = todo.pop()
        x, y = coords[i]
        sign = 1 - 2 * int(parity[i])
        for j, (dx, dy) in zip(links[i], steps, strict=True):
            if j >= 0 and j not in coords:
                coords[j] = (x + sign * dx, y + sign * dy)
                todo.append(j)
    blocked = set()
    seeds = {}
    for i, (x, y) in coords.items():
        if parity[i]:
            continue
        for k, row in enumerate(ports[names[i]]):
            if row is None:
                continue
            u, v = steps[(k + 1) % 3]
            a, b = steps[(k + 2) % 3]
            left, right = (x - u, y - v), (x - a, y - b)
            blocked.update(((left, right), (right, left)))
            for j, c in row.items():
                if areas[j] > 0:
                    seeds.setdefault(j, left if c > 0 else right)
    moves = [(x - u, y - v) for x, y in steps for u, v in steps if (x, y) != (u, v)]
    seen = set()
    for j, start in seeds.items():
        sites = {start}
        stack = [start]
        while stack:
            p = stack.pop()
            for dx, dy in moves:
                q = p[0] + dx, p[1] + dy
                if (p, q) not in blocked and q not in sites:
                    stack.append(q)
                    sites.add(q)
                    assert len(sites) <= areas[j]
        assert len(sites) == areas[j] and not (sites & seen)
        seen.update(sites)
    assert len(seeds) == len(areas) - 1 and len(seen) == 7900


def test_direct_signed_mirrors():
    ports, areas = m.chart()
    names, _, parity = m.screen_patch.read()
    index = {}
    lines = []
    for n in names[parity == 0]:
        for k, row in enumerate(ports.get(n, [])):
            if row:
                index[n, k] = len(index)
                lines.extend((index[n, k], j, v) for j, v in row.items())
    x, y, z = zip(*lines, strict=True)
    c = coo_matrix((z, (x, y)), shape=(len(index), len(areas))).tocsr()
    receipt = json.loads(m.OUT.read_text())
    index_by_report = receipt["witnesses"]
    panels = []
    for panel in receipt["timing"]:
        for side, leg in enumerate(panel["legs"]):

            def site(key):
                return index_by_report[str(panel[key])][side]

            i, j = leg["slots"]
            panels.append((index[site("home"), i], index[site("target"), j], leg))
    home, mirror, expected = zip(*panels, strict=True)
    a = np.array(areas, float)
    outer = a < 0
    a[outer] = np.nan
    free = c[list(home)].T.toarray().astype(float)
    reply = c[list(mirror)].T.toarray().astype(float)
    received = []
    for sign in (-1, 1):
        flux = free.copy()
        electric = np.zeros((len(index), len(home)))
        traces = []
        for _ in range(4):
            flux -= (c.T @ electric) / 3
            assert not np.any(flux[outer])
            electric += c[:, ~outer] @ (flux[~outer] / (3 * a[~outer, None]))
            traces.append(electric[home, range(len(home))])
            flux += sign * reply * electric[mirror, range(len(home))]
        received.append(np.array(traces))
    mixed = (received[1] - received[0]) / 2
    for i, record in enumerate(expected):
        t = record["home_write"] - 1
        assert np.max(abs(mixed[:t, i])) < 1e-13
        assert abs(mixed[t, i] - float(Q(record["return_coefficient"]))) < 1e-13
