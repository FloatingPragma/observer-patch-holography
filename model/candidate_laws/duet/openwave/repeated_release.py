"""Certified bounds between consecutive releases on face 0 with freely moving signs."""

from fractions import Fraction as F
from itertools import combinations_with_replacement
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import bicgstab

from .. import candidate as law
from . import remaining_pair, second_meeting as sm
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")


def ledgers(graph):
    cycles = graph[2]
    adj, faces = remaining_pair.layout(graph)
    todo = sorted(remaining_pair.component(graph, 3, 10))
    moves, releases = {}, {}
    for x in todo:
        moves[x] = []
        for y in sm.successors(adj, faces, x, 1):
            assert len(y[0]) == 1
            if x[:2] == y[:2]:
                q = np.array(x[2]) @ cycles
                assert abs(q[0]) == 3 and max(abs(q[1:])) < 3
                assert x[-1] == 3 and y[-1] == 2
                assert int(np.sign(q[0])) not in releases
                releases[int(np.sign(q[0]))] = x, y
            else:
                k = int(x[0] == y[0])
                i, j = x[k][0], y[k][0]
                assert j in adj[i]
                moves[x].append((i, j, y))
            assert y in todo
    assert len(todo) == 34 and set(releases) == {-1, 1}
    # The vacancy alone can cross the five edges between consecutive payments.
    assert all(x[1][0] not in range(5) for x in todo)
    for sign, (_, start) in releases.items():
        distance = {start: 0}
        queue = [start]
        for x in queue:
            for _, _, y in moves[x]:
                if y not in distance:
                    distance[y] = distance[x] + 1
                    queue.append(y)
        for other, (goal, _) in releases.items():
            flow = np.asarray(goal[2]) - start[2]
            expected = sign * cycles[:, 0].copy()
            if other != sign:
                expected[:] = 0
                expected[adj[0][4][0]] = sign
            assert np.array_equal(flow, expected)
            assert distance[goal] == sum(abs(flow))
    return adj, moves, releases


def system(graph):
    adj, moves, releases = ledgers(graph)
    index = {}
    for x in moves:
        for coins in combinations_with_replacement(range(20), 2 * (3 - x[-1])):
            index[x, coins] = len(index)
    assert len(index) == 10351
    ids, targets, prices, attempt = [], [], [], []
    for (x, coins), i in index.items():
        n = [coins.count(h) for h in range(20)]
        for a in set(coins):
            for b in adj[a]:
                out = list(coins)
                out.remove(a)
                out.append(b)
                ids.append(i)
                targets.append(index[x, tuple(sorted(out))])
                prices.append((n[a] + n[b]) / 2 + 6)
                attempt.append(1)
        for a, b, y in moves[x]:
            debit = y[-1] - x[-1]
            assert abs(debit) == 1
            if min(n[a], n[b]) < debit:
                continue
            out = n.copy()
            out[a], out[b] = n[b] - debit, n[a] - debit
            ids.append(i)
            targets.append(index[y, tuple(np.repeat(np.arange(20), out))])
            prices.append((n[a] + n[b]) / 2 + 6)
            attempt.append(6.5)
    ids = np.asarray(ids)
    targets = np.asarray(targets)
    assert set(zip(ids, targets)) == set(zip(targets, ids))
    count = len(index)
    rates = np.array(attempt) * np.exp(-np.array(prices) / 16)
    for sign in (-1, 1):
        x = releases[sign][0]
        ids = np.append(ids, index[x, ()])
    # Last two rows hit the negative or positive boundary, respectively.
    low = np.r_[rates, np.full(2, 12.5 * np.exp(-15 / 16))]
    high = low * np.exp(np.r_[np.full(len(rates), 2), 5, 5] * law.GAMMA / 16)
    assert np.all(np.bincount(ids, weights=high) < 600)
    starts = [[index[releases[s][1], (h, h)] for h in range(5)] for s in (-1, 1)]
    attempts = [(int(2 * a), int(2 * q), 2) for a, q in zip(attempt, prices, strict=True)]
    attempts.extend([(25, 30, 5)] * 2)
    return count, ids, targets, low, high, starts, attempts


def solve(data, maximize, probability=False):
    n, src, dst, lo, hi, _, _ = data
    boundary = np.array([0.0, float(probability)])
    cost = 0.0 if probability else 12.5
    r = (lo + hi) / 2
    values = np.zeros(n)
    for _ in range(40):
        rhs = np.full(n, cost)
        rhs[src[-1]] += r[-1] * boundary[-1]
        diag = np.bincount(src, weights=r)
        mat = csr_matrix((-r[:-2], (src[:-2], dst)), shape=(n, n))
        mat.setdiag(diag)
        values, status = bicgstab(mat, rhs, x0=values, atol=1e-10, rtol=1e-12, maxiter=2000)
        if status != 0:
            raise ValueError(status)
        change = np.r_[values[dst], boundary] - values[src]
        r = np.where((change > 0) == maximize, hi, lo)
        residual = cost + np.bincount(src, weights=r * change)
        if max(abs(residual)) < (3e-10 if probability else 1e-5):
            return values
    raise ValueError("No certificate")


SCALE = 10**12


def enclose(rate2, price2, hands):
    """Outward bounds for the sum of all-ready branches in 600 draws."""
    upper_root = F(223606797749979, 10**14)
    assert upper_root**2 > 5
    gamma = (3 + upper_root) / 2

    def series(x, n):
        assert 0 < x <= 1
        out = F(1)
        for i in range(n, 0, -1):
            out = 1 - out * x / i
        return out * rate2 * SCALE / 2

    lo = series(F(price2, 32), 19)
    hi = series((price2 - 2 * gamma * hands) / 32, 20)
    return lo // 1, -(-hi // 1)


def certify(data, rates, high, prob, time_bound):
    # The numerical solver only suggests potentials. Check every inequality
    # with integer arithmetic for all hands, including unknown correlations.
    n, src, dst, _, _, starts, _ = data
    v = solve(data, high, prob)
    direction = 1 if high else -1
    unit = 10**14 if prob else 10**4
    if prob:
        v += direction * 1e-10 * time_bound
    else:
        v *= 1 + direction * 0.01
    w = [round(unit * float(a)) for a in v]
    total = [(0 if prob else 25 * unit * SCALE // 2)] * n
    for i, j, (lo, hi) in zip(src.tolist(), [*dst.tolist(), n, n + 1], rates, strict=True):
        change = (w[j] if j < n else (j - n) * unit * int(prob)) - w[i]
        total[i] += change * (hi if direction * change > 0 else lo)
    worst = max(direction * x for x in total)
    assert worst <= 0, (prob, high, worst / (SCALE * unit))
    bounds = ([9995, 9000] if high else [200, 5]) if prob else (
        [3300000, 3000000] if high else [2200, 480]
    )
    for row, bound in zip(starts, bounds, strict=True):
        for i in row:
            assert direction * (w[i] * (10000 if prob else 1) - unit * bound) < 0
    if not prob:
        assert min(w) > 0 and max(w) < 3300000 * unit
    return np.array(w, dtype=float) / unit, bounds


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    sim = law.ExponentialRepair(np.ones(20, int), *graph)
    assert sim.face_homes[0] == (0, 1, 2, 3, 4)
    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.1) and law.BETA == 1 / 16
    assert float(touch(sim, {0})) == 11 / 80
    data = system(graph)
    intervals = {k: enclose(*k) for k in set(data[-1])}
    rates = [intervals[k] for k in data[-1]]
    upper = None
    out = {}
    for prob in (False, True):
        for high in (True, False):
            v, bounds = certify(data, rates, high, prob, upper)
            if high and not prob:
                upper = v
            key = ("positive_per_10000" if prob else "face_questions") + ("_high" if high else "_low")
            out[key] = bounds
    return dict(nodes=data[0], transitions=len(rates), previous=[-1, 1], **out)


def verify():
    data = collect()
    if data != json.loads(RECEIPT.read_text()):
        raise ValueError("Release spacing changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
