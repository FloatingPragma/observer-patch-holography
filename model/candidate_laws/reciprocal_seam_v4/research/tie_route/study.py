"""Route-dependent charged exchange. Use one more path on a fresh Level 1 copy."""

import argparse
from collections import defaultdict
from functools import cache
from itertools import pairwise
import json
from pathlib import Path

import networkx as nx

from ..tie_sphere.charged import ARMS
from ..tie_sphere.study import chart, PATH, PINS, SEED
from ..work.rule import exchange, repair

BYPASS = (1, 18, 28, 66)
CYCLE = (1, 18, 28, 66, 25, 1)
CHORD = (18, 28)
CAP = 225
METER = 324
OUT = Path(__file__).with_name("result.json")


def oriented(path):
    """Unit flow in a fixed orientation on every link of path."""
    return {tuple(sorted((i, j))): (1 if i < j else -1) for i, j in pairwise(path)}


def setup(mounted=False):
    g, order = chart(mounted)
    edges = set(oriented(PATH))
    bypass = set(oriented(BYPASS))
    assert nx.is_path(g, BYPASS)
    # No alternate path between launch vertices through one outside vertex.
    assert all(len(set(g[v]) & set(PATH)) <= 1 for v in g if v not in PATH)
    assert {tuple(sorted(e)) for e in g.subgraph(PATH).edges} == edges
    names = ("path", "branches", "loop")
    choices = (edges, (edges | bypass) - {CHORD}, edges | bypass)
    schedules = {
        name: [(k, i, j) for k, i, j in order if (i, j) in choice]
        for name, choice in zip(names, choices, strict=True)
    }
    assert list(map(len, schedules.values())) == [7, 9, 10]
    assert all(nx.is_path(g, arm) for arm in ARMS)
    return schedules


def graph(missing):
    g = nx.Graph()
    g.add_edges_from(oriented(PATH))
    g.add_edges_from(oriented(BYPASS))
    if missing is not None:
        g.remove_edge(*missing)
    return g


TREE = graph(CHORD)
READERS = dict(original=TREE, shortest=graph(None), via_18=graph((28, 66)))
BASE = defaultdict(int)
for arm in ARMS:
    for e, f in oriented(arm).items():
        BASE[e] += f
RIM = oriented(CYCLE)


@cache
def links(c, m):
    f = dict(BASE)
    for e, x in oriented(nx.shortest_path(TREE, 0, c)).items():
        f[e] = f.get(e, 0) + 3 * x
    for e, x in RIM.items():
        f[e] = f.get(e, 0) + 3 * m * x
    assert f[CHORD] == 3 * m - 1
    return f


def opening(parity):
    # The collar coin is independent of which end received the lower.
    x = BASE[(0, 3)]
    arms = repair(6, 0, x, CAP - x * x)
    assert len(arms) == 4
    for a in arms:
        c = 0 if a.term.left == 5 else 3
        assert a.admitted and a.term.flux == links(c, 0)[0, 3]
        assert a.term.amplitude * 2 == (-1 if c == 0 else 1)
    # Omit a common factor 1/sqrt(2). Use the even input as a control.
    return {(0, 3, 0): 1, (3, 0, 0): parity}


def visit(v, i, j, reverse=False):
    result = defaultdict(complex)
    move = (1 + (-1j if reverse else 1j)) / 2
    for (c, u, m), a in v.items():
        if (c in (i, j)) == (u in (i, j)):
            result[c, u, m] += a
            continue
        if c in (i, j):
            z = j if c == i else i
            n = m + ((1 if c == i else -1) if (i, j) == CHORD else 0)
            key = (z, u, n)
        else:
            key = (c, j if u == i else i, m)
        x, y = links(c, m), links(key[0], key[2])
        f = x.get((i, j), 0)
        p, q = (
            5 if c == i else 4 if u == i else 0,
            5 if c == j else 4 if u == j else 0,
        )
        term = exchange(p, q, f, CAP - f * f)
        assert term.admitted and term.term.flux == y.get((i, j), 0)
        assert term.reserve + term.term.flux**2 == CAP
        assert all(
            e == (i, j) or x.get(e, 0) == y.get(e, 0) for e in x.keys() | y.keys()
        )
        result[c, u, m] += (1 - move) * a
        result[key] += move * a
    return {key: a for key, a in result.items() if a}


@cache
def swap(c, u, m, reader):
    route = nx.shortest_path(READERS[reader], c, u)
    update = oriented(route)
    n = m + update.get(CHORD, 0)
    x, y = links(c, m), links(u, n)
    for e in x.keys() | y.keys() | update.keys():
        f = x.get(e, 0)
        if e in update:
            other = 4 if u in e else 0
            p, q = (5, other) if update[e] == 1 else (other, 5)
            a = exchange(p, q, f, METER - f * f)
            assert a.admitted and a.reserve + a.term.flux**2 == METER
            f = a.term.flux
        assert f == y.get(e, 0)
    return u, c, n


def probability(a):
    return (a.real**2 + a.imag**2) / 2


def read(v):
    weights = defaultdict(float)
    for (_, _, m), a in v.items():
        weights[m] += probability(a)
    assert abs(sum(weights.values()) - 1) < 1e-12
    signs = {}
    for reader in READERS:
        live = copied = 0
        for key, a in v.items():
            target = swap(*key, reader)
            assert swap(*target, reader) == key
            contrast = (v.get(target, 0).conjugate() * a).real / 2
            live += contrast
            if target[2] == key[2]:
                copied += contrast
        signs[reader] = [(1 - live) / 2, (1 - copied) / 2]
    return dict(circulation={str(k): v for k, v in sorted(weights.items())}, odd=signs)


def flight(schedule, parity):
    v = opening(parity)
    rows = [read(v)]
    for _ in range(4):
        for _, i, j in schedule:
            v = visit(v, i, j)
        rows.append(read(v))
    return rows


def later(offers):
    """Later offers depending on this pass's 28–66 comparison."""
    reach = set()
    future = []
    for k, i, j in offers:
        if (i, j) == (28, 66):
            reach.update((i, j))
        elif reach.intersection((i, j)):
            future.append((i, j))
            reach.update((i, j))
    return tuple(future)


def correction(v, future, forward=False):
    for i, j in reversed(future):
        v = visit(v, i, j, reverse=True)
    v = visit(v, 28, 66, reverse=not forward)
    for i, j in future:
        v = visit(v, i, j)
    return v


def corrected_reading(v, future, copy=False, forward=False):
    """Copy m first, on request. Add results for all pointer readings."""
    sectors = defaultdict(dict)
    for key, a in v.items():
        sectors[key[2] if copy else None][key] = a
    contrast = 0
    for group in sectors.values():
        dest = correction(group, future, forward)
        for key, a in dest.items():
            contrast += (dest.get(swap(*key, "via_18"), 0).conjugate() * a).real / 2
    return (1 - contrast) / 2


def run(mounted=False):
    schedules = setup(mounted)
    inputs = {"strict": -1, "even_control": 1}
    flights = {
        name: {label: flight(offers, p) for label, p in inputs.items()}
        for name, offers in schedules.items()
    }
    offers = schedules["loop"]
    future = later(offers)
    controls = {}
    for label, p in inputs.items():
        v = opening(p)
        for _, i, j in offers * 4:
            v = visit(v, i, j)
        controls[label] = {
            name: [
                corrected_reading(v, future, copy, forward) for copy in (False, True)
            ]
            for name, forward in (("undo", False), ("extra_forward", True))
        }
    return dict(
        level=1,
        seed=SEED,
        manifest_sha256=PINS[1][0],
        archive_sha256=PINS[1][1],
        path=list(PATH),
        bypass=list(BYPASS),
        arms=list(map(list, ARMS)),
        totals=dict(release=CAP, exchange_meter=METER),
        offers={k: list(map(list, y)) for k, y in schedules.items()},
        columns=["coherent", "unread_m_copy"],
        passes=list(range(5)),
        records=flights,
        downstream=list(map(list, future)),
        corrected_odd_pass_4=controls,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = run(args.mounted)
    if args.write:
        OUT.write_text(json.dumps(data, indent=2) + "\n")
    if json.loads(OUT.read_bytes()) != data:
        raise ArithmeticError("Replay differs from the deposited result")
    print(data["records"]["loop"]["strict"][3])
    print(data["corrected_odd_pass_4"])
