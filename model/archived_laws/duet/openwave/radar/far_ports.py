"""Recover three hidden sector labels from a single home's own reserve log."""

from itertools import combinations, product
import json
import numpy as np
from flint import arb, ctx

from . import timed_pair, far_face

SCALE = 10**15
TRIALS = 10**14
SITES = (12, 13)


def interval_rate(x):
    middle = int(float(x) * SCALE)
    lo, hi = middle - 2, middle + 2
    assert arb(lo) < x * SCALE < arb(hi)
    return lo, hi


def network(home, active):
    """Joint rate corners conditional on the position, before the next draw."""
    positions = sorted(set(range(20)) - {home})
    graph = [tuple(map(int, e)) for e in timed_pair.GRAPH.mesh.pair]
    ports = sorted(sum(e) - home for e in graph if home in e)
    assert len(ports) == 3 and set(ports).isdisjoint(far_face.HIDDEN)
    assert (
        sum(
            w
            for op, w in timed_pair.SLOTS.items()
            if op.kind == "reserve" and timed_pair.GRAPH.actors(op)[op.choice] == home
        )
        == 6
    )
    graph.sort()
    ends = {i: sorted(sum(e) - i for e in graph if i in e) for i in positions}
    with ctx.workprec(160):
        d = ((arb(5).sqrt() + 3) / 2 - 3) / 16
        price = [d.exp()] * 20
        z = (-arb(1) / 32).exp()
        price[home] *= z**3
        return_weight = interval_rate(2 * (2 * d).exp() * z**4)
        choices = []
        for scores in product((0, 1), repeat=len(active)):
            for i, t in zip(active, scores, strict=True):
                price[i] = ((arb(t) - 3) / 16).exp()
            rates = {}
            for i in positions:
                rates[i] = [interval_rate(2 * z * price[i] * price[j]) for j in ends[i]]
                if home in ends[i]:
                    assert rates[i][ends[i].index(home)] == return_weight
            choices.append(rates)
    return positions, ends, ports, choices


def bound(model, port, upper):
    positions, ends, ports, corners = model
    A = np.tile(6.0 * np.eye(19), (len(corners), 1, 1))
    rhs = np.zeros(19)
    for k, rates in enumerate(corners):
        for i, x in enumerate(positions):
            for j, y in enumerate(ends[x]):
                w = sum(rates[x][j]) / (2 * SCALE)
                A[k, i, i] += w
                if y in positions:
                    A[k, i, positions.index(y)] -= w
                elif x == port:
                    rhs[i] = w
    u = np.zeros(19)
    for _ in range(24):
        residual = A @ u - rhs
        chosen = np.argmin(residual if upper else -residual, axis=0)
        new = np.linalg.solve(A[chosen, np.arange(19)], rhs)
        if np.max(abs(new - u)) < 1e-14:
            break
        u = new
    else:
        raise AssertionError("Policy iteration did not settle")
    # Verify the required one-sided inequality on every row and every corner
    # with Python integers. The rounded solution only proposes a bound.
    v = {x: round(float(a) * SCALE) for x, a in zip(positions, new, strict=True)}
    margin = SCALE // 10**12
    for x in positions:
        assert 0 <= v[x] <= SCALE
        for rates in corners:
            terms = -6 * v[x] * SCALE
            for y, (lo, hi) in zip(ends[x], rates[x], strict=True):
                change = v.get(y, SCALE * int(x == port)) - v[x]
                terms += change * (hi if (change > 0) == upper else lo)
            assert (terms if upper else -terms) < 6 * margin * SCALE
    return v[port] + (margin if upper else -margin)


def boxes(home):
    results = {}
    for k in range(4):
        for active in combinations(far_face.HIDDEN, k):
            model = network(home, active)
            v = np.array(
                [[bound(model, j, m) for j in model[2]] for m in (False, True)],
                dtype=np.int64,
            )
            assert np.all(v[0] <= v[1])
            results["".join(map(str, active)) or "none"] = v
    return results


def audit(home):
    table = boxes(home)
    pairs = list(combinations(table, 2))

    def gap(a, b):
        return int(
            np.maximum(table[a][0] - table[b][1], table[b][0] - table[a][1]).max()
        )

    smallest = min(gap(a, b) for a, b in pairs)
    assert smallest > 49 * SCALE // 10**8
    # Pooling port names conceals a reflection between 3 and 4.
    if home == 12:
        check_reflection()
        assert np.max(abs(table["3"] - table["4"][:, [1, 0, 2]])) < 10
    return dict(
        gap=smallest / SCALE,
        baseline=float(table["none"][0, 0] / SCALE),
        intervals={k: (v / SCALE).tolist() for k, v in table.items()},
    )


def check_reflection():
    p = [2, 1, 0, 4, 3, 5, 9, 8, 7, 6, 14, 13, 12, 11, 10, 19, 18, 17, 16, 15]
    graph = timed_pair.GRAPH
    assert p[12] == 12 and p[11] == 13 and p[17] == 17 and p[3] == 4
    for group in (graph.mesh.pair, graph.face_homes):
        assert {tuple(sorted(p[x] for x in row)) for row in group} == set(
            map(tuple, group)
        )
    ports = {tuple(e): a for e, a in zip(graph.mesh.pair, graph.mesh.port, strict=True)}
    assert all(
        ports[tuple(sorted(p[x] for x in e))] == a for e, a in ports.items() if 3 in e
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    far_face.slots()
    arms = {str(home): audit(home) for home in SITES}
    with ctx.workprec(128):
        error = 6 * (-2 * arb(TRIALS) * arb("0.00000024") ** 2).exp()
        assert error < 1 / arb(4096)
    return dict(receivers=arms, per_port=TRIALS, error=float(error))


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
