"""Infer a cut price from two terminal settings on an isolated enrolled bridge."""

from collections import Counter
from functools import lru_cache
from itertools import pairwise
import networkx as nx
import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector, RATE
from ...source import check_chart
from ..free_records.box import cli
from ..occupied_exchange.nine import support, MIRROR
from ..tie_code.study import Q, patterns, source

ORIGIN = (0, 0)
EDGE = (16, 12)


def turn(x, t):
    return x[0] + int(Q[t]), x[1] + int(Q[MIRROR[t]])


def key(x):
    return max(x, (-x[0], -x[1]))


def samples():
    pairs = {}
    for w in support():
        for order in [w, tuple(map(int, MIRROR[list(w)]))]:
            f = ORIGIN
            for t in order:
                h = turn(f, t)
                if t != 0:
                    a, b = sorted((key(f), key(h)))
                    pairs.setdefault((a, b), (f, t))
                f = h
    return dict(sorted(pairs.items()))


def price(x, law):
    a, b = x
    if law == "electric":
        return a * a / 108
    if law == "mean":
        return (a * a + b * b) / 216
    if law == "residue":
        j = 3 * (a + b) % 5
        return min(j, 5 - j) ** 2 / 108
    if law == "fourth":
        return (a * a + a**4 / 36) / 108
    raise ValueError(law)


@lru_cache(None)
def terminal(x, t, law="electric", offset=0.0):
    """Left vacancy, right occupied. Hold the external readings fixed."""
    y = turn(x, t)
    s = Sector((EDGE,), {16: 0, 12: t}, (x[0],))
    assert s.fluxes == ((x[0],), (y[0],))
    if law == "electric" and offset == 0:
        v = s.evolve(1)
    else:
        h = RATE * np.array([[1, -1], [-1, 1]]) + np.diag(
            [price(x, law) + offset, price(y, law) + offset]
        )
        v = expm(-1j * h)[:, 0]
    p = float(abs(v[1]) ** 2)
    odd = float(abs(v[0] - v[1]) ** 2 / 2)
    return p, odd


def decode(p, odd):
    if p <= 0:
        raise ValueError("No transfer")
    return RATE * (1 - 2 * odd) / p


def predict(delta):
    w = np.hypot(RATE, delta / 2)
    p = (RATE * np.sin(w) / w) ** 2
    return p, (1 - p * delta / RATE) / 2


def subtotal(table, p, omit=False):
    totals = 0
    for order, amp in patterns(p).items():
        x = ORIGIN
        for t in order[:-1] if omit else order:
            x = turn(x, t)
            totals += amp**2 * table[key(x)]
    return totals / 162


def reconstruct(law):
    contacts = samples()
    graph = nx.Graph()
    graph.add_edges_from(contacts)
    # Choose the tree from labels only, before consulting the price function.
    table = {ORIGIN: 0.0}
    selected = []
    for a, b in nx.bfs_edges(graph, ORIGIN, sort_neighbors=sorted):
        x, t = contacts[tuple(sorted((a, b)))]
        p, odd = terminal(x, t, law)
        delta = decode(p, odd)
        table[b] = table[a] + (delta if key(x) == a else -delta)
        selected.append(dict(start=list(x), stock=t, transfer=p, odd=odd))
    assert len(table) == len(graph) == 24 and len(contacts) == 55
    errors = []
    for x, t in contacts.values():
        y = turn(x, t)
        p, odd = terminal(x, t, law)
        a, b = predict(table[key(y)] - table[key(x)])
        errors.extend([abs(a - p), abs(b - odd)])
        # Reverse the physical edge, exchanging the direction and the flux.
        reverse = tuple(-z for z in y)
        np.testing.assert_allclose(
            terminal(reverse, t, law), [p, 1 - odd], atol=1e-13, rtol=0
        )
        np.testing.assert_allclose(
            terminal(x, t, law, 0.25), [p, odd], atol=1e-13, rtol=0
        )
    assert max(errors) < 1e-12
    for x, d in table.items():
        assert abs(d - price(x, law)) < 1e-12
    path = nx.single_source_shortest_path_length(graph, ORIGIN)
    return dict(
        contacts=selected,
        additional_checks=len(contacts) - len(selected),
        max_error=float(max(errors)),
        max_path=max(path.values()),
        table=[[*x, d] for x, d in sorted(table.items())],
        total_difference=subtotal(table, True) - subtotal(table, False),
        without_return_link=subtotal(table, True, True) - subtotal(table, False, True),
    )


def scan(law):
    rows = []
    for j in range(-3, 4):
        p, odd = terminal((j, j), 1, law)
        rows.append([j, p, odd, decode(p, odd)])
    return dict(
        probes=rows, curvature=[54 * (b[-1] - a[-1]) for a, b in pairwise(rows)]
    )


def orientation():
    counts = Counter()
    for p in (False, True):
        for order, amp in patterns(p).items():
            x = ORIGIN
            for t in order:
                x = turn(x, t)
                counts[key(x)] += (1 if p else -1) * amp**2
    rows = []
    for (a, b), k in sorted(counts.items()):
        if k <= 0:
            continue
        assert k == -counts[key((b, a))] and abs(a) > abs(b)
        rows.append([a, b, k])
    assert (
        sum(counts.values()) == 0
        and sum(k * (a * a - b * b) for a, b, k in rows) == 22 * 162
    )
    return rows


def two_weak(law):
    # Infer the asymmetry without using the price table.
    d = decode(*terminal(ORIGIN, 5, law)) - decode(*terminal(ORIGIN, 4, law))
    # Independently test the two strict arms of the original write.
    energies = [price((3, 0), law), price((0, 3), law)]
    h = np.diag(energies) + RATE * np.array([[1, -1], [-1, 1]])
    z = expm(-1j * h) @ np.array([1, -1]) / np.sqrt(2)
    lost = float(abs(z[0] + z[1]) ** 2 / 2)
    w = np.hypot(RATE, d / 2)
    assert abs(lost - (d * np.sin(w) / (2 * w)) ** 2) < 1e-13
    return dict(weak_difference=d, even=lost, quadratic_prediction=22 * d / 9)


def read(mounted=False):
    c = check_chart(mounted)
    assert tuple(c["contacts"][0]["edge"]) == EDGE
    other, _ = source(mounted)
    return dict(
        source=c,
        weight_differences=orientation(),
        weak={k: two_weak(k) for k in ("electric", "mean", "residue", "fourth")},
        rim_manifest_sha256=other["manifest_sha256"],
        prices={k: reconstruct(k) for k in ("electric", "mean", "residue")},
        unit_probe={k: scan(k) for k in ("electric", "mean", "residue", "fourth")},
    )


if __name__ == "__main__":
    cli(read, __file__)
