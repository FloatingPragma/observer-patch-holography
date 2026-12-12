"""Read 878 local response coefficients with 439 single-link transfers."""

from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import networkx as nx

from ...action_area import measure as act
from ...moving_surface import read as mv

HERE = Path(__file__).resolve().parent
PAIRS = HERE / "pairs.json"
HOME = mv.r.survey.START


def geometry(root=None):
    src, cols, n, depth, _, _, _, gram = mv.geometry(root)
    rows = dict(json.loads(mv.r.PORTS.read_bytes()))
    graph = nx.Graph(
        (u, v) for u in rows for v, _, s in rows[u] if v in rows and s != 3
    )
    assert len(rows) == 3768 and nx.is_connected(graph) and len(graph) == 3759
    parts = defaultdict(dict)
    for i, col in enumerate(cols):
        seen = mv.r.corners(rows, col)
        assert len(seen) == n[i]
        for u, s in seen:
            assert s not in parts[u]
            parts[u][s] = i
    covered = {u for u, r in parts.items() if len(r) == 3}
    assert all(len(set(parts[u].values())) == 1 for u in covered - set(graph))
    sites = sorted(covered & set(graph))
    assert len(sites) == 3269
    return src, cols, n, depth, gram, rows, graph, parts, sites


def book(graph, e):
    # Only the nearest three spectators are needed. A graph ball of radius
    # three includes every shortest path to candidates at those distances.
    for path in [list(e), list(e[::-1])]:
        local = nx.ego_graph(graph, path[0], radius=3)
        if len(act.gate.support(local, path[0], path[1:])) < 3:
            continue
        held, d, read = act.gate.reference(local, path, 1)
        assert read.phase == Q(-1, 108) and d == {e: (1 if path[0] > path[1] else -1)}
        return path, held, d
    raise ValueError(e)


def signs(cols):
    sides = defaultdict(dict)
    for i, c in enumerate(cols):
        for e, w in c.items():
            sides[e][i] = w
    return sides


def infer(pair, e, impulse, means, sides, cols):
    assert sides[e].keys() == set(pair) and abs(impulse) == 1
    readings = []
    for i in pair:
        j = min(a for a in cols[i] if not (sides[a].keys() & (set(pair) - {i})))
        assert j != e and 1 <= len(sides[j]) <= 2
        k = -means[j] * impulse * sides[e][i] * sides[j][i]
        assert k > 0
        readings.append((i, j, k))
    return readings


def predict(cols, k, x):
    y = defaultdict(Q, x)
    for i, w in k.items():
        r = sum(b * x.get(j, 0) for j, b in cols[i].items())
        if r:
            for j, b in cols[i].items():
                y[j] -= w * b * r
    return {e: v for e, v in y.items() if v}


def direct(cols, n, x, last):
    """Advance the two free variables, starting from a unit transfer difference."""
    x = x.copy()
    b = defaultdict(Q)
    for _ in range(last):
        for i, col in enumerate(cols):
            s = sum(w * x.get(e, 0) for e, w in col.items())
            if s:
                b[i] -= Q(2, n[i]) * s
        for i, z in b.items():
            if z:
                for e, w in cols[i].items():
                    x[e] = x.get(e, 0) + w * z / 3
        yield {e: v for e, v in x.items() if v}


def follow(graph, cols, n, depth, sides, k, pilots):
    # Hold out the first unused outward link at home. Every influencing
    # column is calibrated before a step, including the last one.
    e = min(a for a in sides if HOME in a and a not in pilots and len(sides[a]) == 2)
    path, held, d = book(graph, e)
    x = old = wrong = wold = d
    rows = []
    last = max(depth) - max(depth[i] for i in sides[e])
    assert last == 11
    for t, observed in enumerate(direct(cols, n, d, last), 1):
        assert all(len(sides[a]) == 2 and sides[a].keys() <= k.keys() for a in x)

        def advance(current, prev, coeff):
            p = predict(cols, coeff, current)
            return {
                a: r
                for a in current.keys() | prev.keys() | p.keys()
                if (r := current.get(a, 0) - prev.get(a, 0) + p.get(a, 0))
            }

        old, x = x, advance(x, old, k)
        wold, wrong = wrong, advance(wrong, wold, dict.fromkeys(k, Q(1, 9)))
        assert observed == x
        rows.append(
            [
                t,
                len(x),
                str(observed.get(e, 0)),
                str(wrong.get(e, 0)),
                sum(x.get(a, 0) != wrong.get(a, 0) for a in x.keys() | wrong.keys()),
            ]
        )
    assert any(t[2] != t[3] for t in rows)
    return dict(path=path, balances=held, read_edge=list(e), impulse=d[e], trace=rows)


def observe(data):
    _, cols, n, depth, _, _, graph, _, _ = data
    pairs = json.loads(PAIRS.read_bytes())
    sides = signs(cols)
    interior = [i for i, x in enumerate(depth) if x < 12]
    assert sorted(i for pair in pairs for i in pair) == interior and len(pairs) == 439
    measured = []
    pilots = set()
    k = {}
    other = 0
    for pair in pairs:
        i, j = pair
        e = min(cols[i].keys() & cols[j].keys())
        path, held, d = book(graph, e)
        pilots.add(e)
        # Native early-minus-late mean. Keep the direct write separate.
        change = act.first(cols, n, d)
        a, b = infer(pair, e, d[e], change, sides, cols)
        k[i] = a[2]
        k[j] = b[2]
        all_next = predict(cols, {i: k[i], j: k[j]}, d)
        assert all_next == next(direct(cols, n, d, 1))
        other += len(cols[i].keys() | cols[j].keys()) - 2
        measured.append(
            [*path, *held, *a[1], str(change[a[1]]), *b[1], str(change[b[1]])]
        )
    hold = follow(graph, cols, n, depth, sides, k, pilots)
    temporal = {w * Q(n[i], 6) for i, w in k.items()}
    assert len(temporal) == 1
    (h2,) = temporal
    return k, dict(
        home=HOME,
        matched=len(pilots),
        pairs_sha256=sha256(PAIRS.read_bytes()).hexdigest(),
        trials_sha256=sha256(
            json.dumps(measured, separators=(",", ":")).encode()
        ).hexdigest(),
        samples=measured[:3],
        other_comparisons=other,
        step_squared=str(h2),
        held=hold,
    )
