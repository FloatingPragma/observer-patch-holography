"""Free activation and refund of a sign at 13 by a pair at the floor."""

from itertools import combinations, combinations_with_replacement, pairwise, product
import json
from math import log, pi, sqrt

import numpy as np
from flint import arb, ctx

from ... import candidate as law
from ..outgoing import ask

PROBE = 13
PEERS = (12, 14, 18)
QUESTIONS = 165  # per 1200 proposals
ROUTES = {12: (0, 4, 7, 17, 12), 14: (0, 6, 15, 10, 14), 18: (0, 4, 3, 8, 18)}


def opening(graph, source, probe):
    loads = np.ones(20, int)
    loads[0] += source
    loads[1] -= source
    loads[PROBE] += probe
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2[:] = 6
    sim.energy2 = sim.total()
    sim.hands[:] = np.eye(5)[4]
    sim.check()
    return sim


def enabled(sim):
    moves = []
    for i, (a, b) in enumerate(sim.mesh.pair):
        if sim.load[a] == sim.load[b]:
            continue
        if min(w for s in (0, 1) for w in sim.load_branch(i, s)[3:]) >= 6:
            moves.append((int(a), int(b)))
    return moves


def native(graph):
    """Supported records. The hitting calculation does not condition on these lists."""
    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.10)
    assert law.MINIMUM2 == 6 and law.BETA == 1 / 16
    assert law.HAND_ENERGIES == ((0, 0), (1, 0), (1, 0), (0, 1), (0, 1))
    assert law.GAMMA == (3 + sqrt(5)) / 2
    sim = opening(graph, 0, 1)
    assert not enabled(sim)
    for i in range(20):
        sim.reserve2[i] += 1
        assert not enabled(sim)
        sim.reserve2[i] -= 1
    assert (len(sim.mesh.pair), len(sim.face_homes)) == (30, 12)
    assert sum(PROBE in f for f in sim.face_homes) == 3
    assert 3 * (26 + 4) + 3 * 25 == QUESTIONS
    distance = np.where(graph[1] @ graph[1].T < 0, 1, 20)
    np.fill_diagonal(distance, 0)
    for k in range(20):
        distance = np.minimum(distance, distance[:, k, None] + distance[k, None, :])
    for j in PEERS:
        assert min(distance[s, PROBE] + distance[1 - s, j] for s in (0, 1)) == 8
    for port in set(sim.mesh.port):
        assert np.max(abs(law.pulse(int(port), pi / 6)[:3, 3:])) < 1e-12

    # Each record has only two questions at 13 through departure. All
    # earlier actions avoid it. Check both source and probe signs.
    count = 0
    for s, t, bit, j in product((-1, 1), (-1, 1), (0, 1), PEERS):
        sim = opening(graph, s, t)
        assert enabled(sim) == [(0, 1)]
        row, replies = ask(sim, 0, 1, "load", bit, 3, 3, 4, 4)
        assert row["outcome"] == "strict" and row["after"]["reserve2"] == [7, 7]
        assert sim.electric @ sim.electric == 1
        for answer in replies[-2:]:
            np.testing.assert_allclose(
                answer["probabilities"][4], (2 + sqrt(3)) / 4, atol=1e-13, rtol=0
            )
        for path in ((1, 2, 9, 18, 13), ROUTES[j]):
            for a, b in pairwise(path):
                transfer, _ = ask(sim, a, b, "reserve", a > b)
                assert transfer["outcome"] == "transferred"
        edge = tuple(sorted((PROBE, j)))
        assert enabled(sim) == [edge]
        setting = int((PROBE < j) != (t > 0))
        for direction in (setting, 1 - setting):
            row, replies = ask(sim, PROBE, j, "load", direction, 3, 4)
            assert row["outcome"] == "odd"
            outward = direction == setting
            other = replies[int(j > PROBE)]
            expected = np.exp((law.GAMMA - (3.5 if outward else 3)) / 16)
            assert abs(other["probabilities"][0] - expected) < 1e-12
            assert row["before"]["reserve2"] == ([7, 7] if outward else [6, 6])
            assert row["after"]["reserve2"] == ([6, 6] if outward else [7, 7])
            assert sim.load[j] == (1 + t if outward else 1)
            assert sim.electric @ sim.electric == (2 if outward else 1)
            assert max(abs(sim.cycles.T @ sim.electric)) <= 2
            assert enabled(sim) == [edge]
            sim.check()
        count += 1
    return count


def ledger(graph, cap):
    adjacent = graph[1] @ graph[1].T < 0
    assert tuple(np.flatnonzero(adjacent[PROBE])) == PEERS
    build = combinations if cap else combinations_with_replacement
    pairs = list(build(range(20), 2))
    index = {pair: i for i, pair in enumerate(pairs)}
    # One additional row before cancellation. The fourth component counts
    # the total number of halves across the two paying endpoints.
    arcs = []
    terminal = np.zeros((len(pairs) + 1, 3), int)
    for x, pair in enumerate(pairs):
        for u in set(pair):
            for v in map(int, np.flatnonzero(adjacent[u])):
                if cap and v in pair:
                    continue
                y = index[tuple(sorted((sum(pair) - u, v)))]
                arcs.append((x, y, (u, v), pair.count(u) + pair.count(v)))
        if PROBE in pair and sum(pair) - PROBE in PEERS:
            terminal[x, PEERS.index(sum(pair) - PROBE)] = 1
    assert all(terminal.sum(0) == 1)
    return arcs, terminal, index[(0, 1)]


def rates(data, triplet):
    arcs, terminal, start = data
    gamma = (3 + arb(5).sqrt()) / 2
    price = ((gamma - 3) / 16).exp()
    hit = 13 * ((2 * gamma - 7) / 16).exp()
    strict = 26 * price**2
    cache = {}
    edges = [(len(terminal) - 1, start, strict, strict, False)]
    for x, y, ends, count in arcs:
        t = sum(h in triplet for h in ends)
        if (t, count) not in cache:
            score = (2 - t) * gamma
            cost = 6 + arb(count) / 2
            cache[t, count] = tuple(2 * ((score + w - cost) / 16).exp() for w in (0, t))
        lo, hi = cache[t, count]
        edges.append((x, y, lo, hi, PROBE in ends))
    return edges, terminal, hit


def profile(edges, terminal, hit):
    """First exit by the nth question at 13 when both output sectors are upper."""
    q = QUESTIONS * np.eye(len(terminal))
    before = q.copy()
    marked = q.copy()
    for i, j, lo, hi, seen in edges:
        assert float(lo) == float(hi)
        target = marked if seen else before
        target[i, j] += float(lo) if seen else -float(lo)
        target[i, i] += -float(lo) if seen else float(lo)
    stop = terminal * float(hit)
    marked -= np.diag(stop.sum(1))
    matrix = np.linalg.solve(before, np.column_stack([marked, stop]))
    kernel, fire = matrix[:, :-3], matrix[:, -3:]
    assert matrix.min() > -1e-13
    np.testing.assert_allclose(matrix.sum(1), 1, atol=1e-13, rtol=0)
    final = np.linalg.solve(
        np.eye(len(kernel)) - kernel, np.column_stack([fire, np.ones(len(kernel))])
    )
    eventual = final[-1, :3]
    assert abs(sum(eventual) - 1) < 1e-10
    cdf = {}
    for n in (128, 512, 1024, 2048, 4096):
        cdf[str(n)] = float(1 - np.linalg.matrix_power(kernel, n)[-1].sum())
    return dict(cdf=cdf, mean=float(final[-1, 3]), directions=eventual.tolist())


def extremum(edges, terminal, hit, upper, time):
    """Float policy iteration, then an independent interval check of every row."""
    n = len(terminal)
    low = np.zeros((n, n))
    high = low.copy()
    for x, y, lo, hi, _ in edges:
        assert low[x, y] == 0
        low[x, y], high[x, y] = float(lo), float(hi)
    cost = QUESTIONS if time else 0
    target = terminal[:, 0] * (0 if time else 1)
    stopping = terminal.sum(1)
    value = np.zeros(n)
    for _ in range(32):
        a = np.where((value[None, :] > value[:, None]) == upper, high, low)
        b = np.diag(a.sum(1) + float(hit) * stopping) - a
        next_value = np.linalg.solve(b, cost + float(hit) * target)
        error = np.max(abs(next_value - value))
        value = next_value
        if error < 1e-9:
            break
    v = [arb(float(z)) for z in value]
    residual = [
        cost + hit * (int(y) - int(s) * z)
        for y, s, z in zip(target, stopping, v, strict=True)
    ]
    for x, y, lo, hi, _ in edges:
        diff = v[y] - v[x]
        residual[x] += (hi if (diff > 0) == upper else lo) * diff
    eps = arb("1e-8" if time else "1e-11")
    assert all(abs(z) < eps for z in residual)
    # One-step errors accumulate until exit. 4000 bounds the mean
    # number of questions for each source-sector pattern from the opening.
    if time:
        assert v[-1] > 0 and v[-1] / (1 - eps / QUESTIONS) < 4000
        return v[-1] / (1 + (-eps if upper else eps) / QUESTIONS)
    slack = eps * 4000 / QUESTIONS
    return v[-1] + (slack if upper else -slack)


def bounds(graph, cap):
    data = ledger(graph, cap)
    tau = (2 - arb(3).sqrt()) / 8
    mean = [arb(0), arb(0)]
    direction = [arb(0), arb(0)]
    for triplet in ((), (0,), (1,), (0, 1)):
        weight = tau ** len(triplet) * (1 - tau) ** (2 - len(triplet))
        table = rates(data, triplet)
        if not triplet:
            dd = profile(*table)
        for side in range(2):
            high = bool(side)
            v = extremum(*table, high, True)
            p = extremum(*table, high, False)
            if not triplet:
                assert abs(float(v) - dd["mean"]) < 1e-6
                assert abs(float(p) - dd["directions"][0]) < 1e-9
            mean[side] += v * weight
            direction[side] += p * weight
    assert mean[0] < mean[1] and direction[0] < direction[1]
    return mean, direction, dd


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    graph = law.graph()
    examples = native(graph)
    with ctx.workprec(128):
        mean, direction, dd = bounds(graph, False)
        cap_mean, cap_direction, cap_dd = bounds(graph, True)
        assert 3228 < mean[0] and mean[1] < 3233
        assert 3306 < cap_mean[0] and cap_mean[1] < 3311
        assert arb(".33109") < direction[0] and direction[1] < arb(".33138")
        assert arb(".33185") < cap_direction[0] and cap_direction[1] < arb(".33211")
        gamma = (3 + arb(5).sqrt()) / 2
        out = float(((gamma - arb(7) / 2) / 16).exp() / 2)
        refund = float(((gamma - 3) / 16).exp() / 2)
    work = log(refund / out) / law.BETA
    assert abs(work - 0.5) < 1e-12
    return dict(
        native_examples=examples,
        mean=list(map(float, mean)),
        toward12=list(map(float, direction)),
        dd=dd,
        cap_mean=list(map(float, cap_mean)),
        cap_toward12=list(map(float, cap_direction)),
        cap_dd=cap_dd,
        out_hazard=out,
        refund_hazard=refund,
        work=work,
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
