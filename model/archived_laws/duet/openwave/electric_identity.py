"""Infer an unknown signed transfer from terminal phase and test movement."""

from collections import deque
from copy import deepcopy
from fractions import Fraction
from itertools import permutations
import json
from math import asin, prod, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event
from ..receipts import same
from . import loop, return_calibration
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
ROUTES = (
    (0, 1, 2, 9, 18, 13),
    (0, 1, 5, 19, 14, 13),
    (0, 4, 3, 8, 18, 13),
    (0, 4, 7, 17, 12, 13),
    (0, 6, 15, 10, 14, 13),
    (0, 6, 16, 11, 12, 13),
    (0, 1, 2, 3, 8, 18, 13),
    (0, 1, 2, 9, 19, 14, 13),
    (0, 1, 5, 15, 10, 14, 13),
    (0, 4, 3, 8, 17, 12, 13),
    (0, 4, 7, 16, 11, 12, 13),
    (0, 6, 15, 10, 11, 12, 13),
)
SHORT = (1, 2, 3, 4)
CASES = {
    "blank": (),
    "short": (SHORT,),
    "detour": ((1, 5, 19, 9, 18, 8, 3, 4),),
    "reverse": (SHORT[::-1],),
    "pair_A": ((2, 1), (9, 19)),
    "pair_B": ((3, 2), (18, 9)),
}


def adjacent(mesh):
    sites = [[] for _ in range(20)]
    for i, j in mesh.pair.tolist():
        sites[i].append(j)
        sites[j].append(i)
    return [sorted(s) for s in sites]


def path(adj, source, target, blocked):
    todo = deque([(source,)])
    seen = {source, *blocked}
    while todo:
        w = todo.popleft()
        if w[-1] == target:
            return w
        for j in adj[w[-1]]:
            if j not in seen:
                todo.append((*w, j))
                seen.add(j)
    raise AssertionError("Gate unreachable")


def panel(graph):
    mesh, D, _ = graph
    paths = np.zeros((12, 30), int)
    for row, route in zip(paths, ROUTES, strict=True):
        assert len(route) == len(set(route)) and len(route) <= 7
        for i, j in zip(route, route[1:]):
            row[mesh.pair.tolist().index(sorted((i, j)))] = 1 if i < j else -1
    loops = paths[1:] - paths[0]
    assert not (D @ loops.T).any()
    matrix = np.vstack((loops, D[:-1]))
    # Approximate inversion only proposes this integer certificate.
    N = np.rint(60 * np.linalg.inv(matrix)).astype(np.int64)
    np.testing.assert_array_equal(matrix @ N, 60 * np.eye(30, dtype=int))
    assert abs(N).max() <= 38
    labels = {}
    for pair in [(), *permutations(range(20), 2)]:
        b = np.zeros(20, int)
        if pair:
            b[list(pair)] = [-1, 1]
        key = tuple((N[:, 11:] @ b[:-1]) % 60)
        assert key not in labels
        labels[key] = pair
    return paths, N, labels


def recover(N, labels, x):
    # x is the vector of signed path readings p·e.
    z = N[:, :11] @ (x[1:] - x[0])
    pair = labels.get(tuple(-z % 60))
    if pair is None:
        return None, None
    b = np.zeros(20, int)
    if pair:
        b[list(pair)] = [-1, 1]
    numerator = z + N[:, 11:] @ b[:-1]
    assert not (numerator % 60).any()
    return pair, numerator // 60


def prepare(graph, writers, *, probe=1, axis=None, floor=False, native=True):
    loads = np.ones(20, int)
    loads[0] += probe
    loads[13] -= probe
    for w in writers:
        loads[w[0]] += 1
        loads[w[-1]] -= 1
    cls = law.ExponentialRepair if native else law.LocalRepair
    s = cls(loads, *graph)
    if native:
        s.hands[:] = np.eye(5)[4]
        if axis is not None:
            s.hands[0] = law.basis(axis)[:, 0]
    if floor:
        s.reserve2[0] = 6
        s.energy2 = s.total()
    mass = 1.0
    for w in writers:
        for i, j in zip(w, w[1:]):
            op = loop.move(s, i, j, 1)
            strict = j == w[-1]
            if native:
                key = (0, 0, 2, 2, 4, 4) if strict else (0, 0, 2, 4)
                row, replies = s.compare(op, Branch(key))
                mass *= prod(
                    r["probabilities"][k] for r, k in zip(replies, key, strict=True)
                )
            else:
                row = s.apply(op)
            assert row["outcome"] == ("strict" if strict else "odd")
    op = law.Opportunity("face", 0, 2)
    assert s.actors(op) == (0, 1, 2, 3, 4)
    if native:
        row, replies = s.compare(op, Branch((0,) * 5))
        mass *= prod(r["probabilities"][0] for r in replies)
    else:
        row = s.apply(op)
    assert max(abs(s.electric)) <= 1 and mass > 0
    s.check()
    return s, mass


def direct(sim, route):
    """Condition on ready contacts and read the terminal tag at 13."""
    s = deepcopy(sim)
    mass = 1.0
    for i, j in zip(route, route[1:]):
        op = loop.move(s, i, j, 1)
        if j != 13:
            row, replies = s.compare(op, Branch((0, 0)))
            assert row["outcome"] == "odd"
            # The displaced single will not be touched on this simple path.
            mass *= prod(r["probabilities"][0] for r in replies[:2])
    assert s.actors(op)[-1] == 13 or s.actors(op)[0] == 13
    # 13 entered in D. The strict sign acts locally and the outgoing pair
    # factors. Sum all three work replies at 13, any partner reply suffices.
    ans = np.zeros(5)
    h = s.actors(op).index(13)
    for k in range(3):
        key = [0, 0, 0, 0]
        key[2 + h] = k
        row, replies = deepcopy(s).compare(op, Branch(key))
        assert row["outcome"] == "strict"
        assert replies[2 + h]["home"] == replies[4 + h]["home"] == 13
        ans += replies[2 + h]["probabilities"][k] * np.array(
            replies[4 + h]["probabilities"]
        )
    mass *= prod(r["probabilities"][0] for r in replies[:2])
    assert abs(ans.sum() - 1) < 1e-12
    return ans, mass


def quadratures(graph, writers):
    answers = []
    probabilities = []
    for axis in (0, 1):
        sim, mass = prepare(graph, writers, axis=axis)
        phases, chances = zip(*(direct(sim, r) for r in ROUTES))
        answers.append(np.array(phases))
        probabilities.extend(mass * p for p in chances)
    assert min(probabilities) > 0
    x, y = answers
    return (
        x[:, 0] - x[:, 3] - 1j * (y[:, 0] - y[:, 3]),
        np.array(answers),
        min(probabilities),
    )


def locations(graph, paths, N, labels):
    """Replay classical moves at completion for every eligible ordered pair."""
    adj = adjacent(graph[0])
    count = 0
    for i, j in permutations(set(range(20)) - {0, 13}, 2):
        w = path(adj, i, j, (0, 13))
        s, _ = prepare(graph, (w,), native=False)
        assert len(w) <= 6
        x = paths @ s.electric
        pair, e = recover(N, labels, x)
        assert pair == (i, j)
        np.testing.assert_array_equal(e, s.electric)
        count += 1
    return count


def gates(graph, writers):
    """Compare movements at every edge, using the price floor as apparatus."""
    mesh = graph[0]
    adj = adjacent(mesh)
    starts = {t: prepare(graph, writers, probe=t, native=False)[0] for t in (-1, 1)}
    fields = np.zeros(30, int)
    for k, (a, b) in enumerate(mesh.pair.tolist()):
        start = 13 if 13 in (a, b) else 0
        i, j = (b, a) if b == start else (a, b)
        route = path(adj, start, i, (13 - start, j))
        assert len(route) <= 6
        for t in (1, -1):
            s = deepcopy(starts[t if start == 0 else -t])
            for u, v in zip(route, route[1:]):
                assert s.apply(loop.move(s, u, v, t))["outcome"] == "odd"
            assert s.load[i] == 1 + t and s.load[j] == 1
            # Repeat the same prescribed drainage, irrespective of its receipts.
            other = next(h for h in adj[i] if h != j)
            drain = event(s, sorted((i, other)), int(i > other), "reserve")
            while s.apply(drain)["outcome"] == "transferred":
                pass
            assert s.reserve2[i] == 6
            row = s.apply(loop.move(s, i, j, t))
            hit = s.load[i] == 1
            assert hit == (row["outcome"] == "odd")
            fields[k] += t * (1 if i < j else -1) * int(hit)
    return fields


def free(graph, writers, t):
    """From the prepared face, give the first question to the ordinary lottery."""
    s, _ = prepare(graph, writers, probe=t, floor=True)
    op = loop.move(s, 0, 1, t)
    weight = Fraction(13, 1200) / touch(s, {0, 1})
    assert weight == Fraction(13, 250)
    row, replies = s.compare(op, Branch((0, 0)))
    hit = any(r["kind"] == "work" and r["home"] == 0 for r in replies)
    assert hit == (row["outcome"] == "odd")
    return float(weight) * int(hit) * prod(r["probabilities"][0] for r in replies[:2])


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    paths, N, labels = panel(graph)
    theta = return_calibration.verify()["angle"]
    assert abs(theta - 5 / 18) < 1e-12
    assert 2 * asin(sqrt(2) * 0.01 / 0.31) < theta / 2
    cases = {}
    for name, writers in CASES.items():
        z, raw, minimum = quadratures(graph, writers)
        if name == "blank":
            baseline = z
        else:
            np.testing.assert_allclose(abs(z), abs(baseline), atol=1e-12, rtol=0)
        assert min(abs(z)) > 0.31
        x = np.rint(-np.angle(z / baseline) / theta).astype(int)
        np.testing.assert_allclose(
            z / baseline, np.exp(-1j * theta * x), atol=1e-12, rtol=0
        )
        pair, e = recover(N, labels, x)
        if len(writers) <= 1:
            assert pair == ((writers[0][0], writers[0][-1]) if writers else ())
            np.testing.assert_array_equal(paths @ e, x)
        else:
            assert pair is None
        # The decoder above never sees a seam, load, gate or price.
        observed = gates(graph, writers)
        if e is not None:
            np.testing.assert_array_equal(observed, e)
        np.testing.assert_array_equal(paths @ observed, x)
        p = [free(graph, writers, t) for t in (1, -1)]
        assert (np.array(p) > 0).tolist() == [observed[1] == 1, observed[1] == -1]
        cases[name] = dict(
            quadratures=np.column_stack((z.real, -z.imag)).tolist(),
            minimum_match=float(minimum),
            path_sums=x.tolist(),
            recovered=None if pair is None else list(pair),
            gate_signs=observed.tolist(),
            first_move=p,
        )
        if name == "pair_A":
            raw_a = raw
        if name == "pair_B":
            np.testing.assert_allclose(raw_a, raw, atol=1e-12, rtol=0)
            delta = np.array(cases["pair_A"]["gate_signs"]) - observed
            np.testing.assert_array_equal(delta, -graph[1][[2, 9]].sum(axis=0))
    assert cases["short"]["first_move"][0] > 0.018 and cases["detour"][
        "first_move"
    ] == [0.0, 0.0]
    return dict(
        theta=theta,
        signal_floor=float(min(abs(baseline))),
        routes=list(map(list, ROUTES)),
        labels=len(labels),
        writer_pairs=locations(graph, paths, N, labels),
        cases=cases,
    )


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Signed phase and movement comparison changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
