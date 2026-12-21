"""What can one listener recover without seeing any prices or contacts?"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
import json
from math import comb, exp, pi
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import event
from ..receipts import same
from . import final_work, second_meeting
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")


def check(a, b):
    np.testing.assert_allclose(a, b, atol=1e-13, rtol=1e-13)


def census(graph):
    """Intersect the two independent necessary conditions with the free threshold."""
    dist = second_meeting.distances(final_work.adjacent(graph))
    counts = Counter()
    for c, d in permutations(range(2, 20), 2):
        minimum = second_meeting.threshold(dist, c, d)
        rho = min(dist[c][d], dist[c][1] - 1 + dist[0][d])
        bills = {int(x @ x) for x in final_work.stable(graph, c, d, 4)}
        if minimum <= 1:
            assert bills == {1 + rho}
            counts[2 * (4 - rho)] += 1
        else:
            assert not bills
            counts[0] += 1  # separate category, not a prediction of zero reserve
    assert counts == {0: 48, 2: 98, 4: 106, 6: 54}
    return counts


def filters(sim):
    """A local stationarity certificate at every price through six extra halves."""
    assert sim.mesh.n == 20 and law.MINIMUM2 == 6 and law.BETA == 1 / 16
    assert all(touch(sim, {h}) == Fraction(11, 80) for h in range(20))
    b = np.exp(-law.BETA * law.SCORES)
    ready = []
    for n in range(7):
        sim.reserve2.fill(6)
        sim.reserve2[11] += n
        sim.energy2 = sim.total()
        sim.check()
        p, (r, w) = sim.readiness_amplitudes(sim.store_levels(11))
        a = exp(-law.BETA * (3 + n / 2))
        check(abs(r) ** 2 * b, a)
        check(abs(w) ** 2 * b, b - a)
        assert np.all(abs(w) > 0) and abs(r[0] / w[0]) < abs(r[1] / w[1])
        for port in set(sim.mesh.port):
            u = law.pulse(port, pi / 6)
            check(u @ np.diag(abs(r) ** 2 * b) @ u.conj().T, a * np.eye(5))
            check(u[:3, 3:], 0)
        ready.append([float(p[s] @ b[s] / sum(b[s])) for s in (slice(3), slice(3, 5))])
    # Reverse payments have equal marked weight even when the donor becomes empty.
    for i, j in ((11, 12), (12, 11)):
        for x, y in product(range(1, 7), range(6)):
            if x + y > 6:
                continue
            sim.reserve2.fill(6)
            sim.reserve2[[i, j]] += [x, y]
            sim.energy2 = sim.total()
            old = sim.reserve2.copy()
            op = event(sim, (11, 12), int(i == 12), "reserve")
            back = event(sim, (11, 12), int(i == 11), "reserve")
            assert sim.apply(op)["outcome"] == "transferred"
            assert list(sim.reserve2[[i, j]]) == [5 + x, 7 + y]
            check(np.outer(ready[x], ready[y]), np.outer(ready[x - 1], ready[y + 1]))
            assert sim.apply(back)["outcome"] == "transferred"
            assert np.array_equal(old, sim.reserve2)
    return np.array(ready)


def reading(h, ready, placements):
    weights = np.array([comb(h - i + 18, 18) for i in range(h + 1)])
    assert weights.sum() == comb(h + 19, 19)
    q = weights / weights.sum()
    r = q @ ready[: h + 1]
    ticks = q[:, None] * ready[: h + 1] / r
    check(ticks[:, 0], ticks[:, 1])
    check(q @ np.arange(h + 1), h / 20)
    check(1 - q[0], h / (19 + h))
    return dict(
        halves=h,
        openings=placements,
        counts=weights.tolist(),
        questions_above=float(1 - q[0]),
        ticks_above=float(1 - ticks[0, 0]),
        triplet=float(r[0]),
        doublet=float(r[1]),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    counts = census(graph)
    ready = filters(law.ExponentialRepair(np.ones(20, int), *graph))
    rows = [reading(h, ready, counts[h]) for h in (2, 4, 6)]
    rates = [row[key] for row in rows for key in ("triplet", "doublet")]
    gap = min(abs(a - b) for a, b in combinations(rates, 2))
    assert gap > 0.002
    return dict(unfinished=counts[0], rows=rows, closest_gap=gap)


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Free receiver frequencies changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
