"""Same earliest echo, different minimum separating work for specified endpoints."""

from itertools import pairwise
import json

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from .. import separation_work as sep
from ..release import touch
from . import cone, front

# Paid route of the sign, then a shortest outbound reserve route to home 6.
ROUTES = (
    ((0, 1, 2), (2, 1, 0, 6)),
    ((0, 4, 7, 17, 12), (12, 11, 16, 6)),
    ((0, 1, 2, 9, 18), (18, 9, 2, 1, 0, 6)),
)


def transfer(sim, a, b):
    op = event(sim, sorted((a, b)), int(a > b), "reserve")
    row, p = sep.branch(sim, op, (0, 0))
    assert row["outcome"] == "transferred"
    return p


def allocate(graph, route, sign):
    """Begin with the entire supply at 0. Consecutive offers share an actor."""
    k = len(route) - 1
    loads = np.ones(20, int)
    loads[[0, 6]] += (sign, -sign)
    sim = law.ExponentialRepair(loads, *graph)
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2[:] = law.MINIMUM2
    sim.reserve2[0] += 2 * k + 1
    sim.energy2 = sim.total()
    weight = 1.0
    offer = (2 / 1200) / float(touch(sim, set(route)))
    for i, (a, b) in enumerate(pairwise(route)):
        for _ in range(k + 1 - i):
            weight *= offer * transfer(sim, a, b)
    for a, b in pairwise(reversed(route)):
        weight *= offer * transfer(sim, a, b)
    expected = np.full(20, law.MINIMUM2)
    expected[0] += k + 1
    expected[list(route[1:])] += 1
    np.testing.assert_array_equal(sim.reserve2, expected)
    assert np.min(abs(sim.hands[:, 4])) > 1 - 1e-12 and weight > 0
    return sim, weight


def trial(graph, distance, moves, marks, route, probe, sign):
    sim, allocation = allocate(graph, route, sign)
    funded = sim.reserve2.copy()
    c = route[-1]
    launch = 1.0
    for i, (a, b) in enumerate(pairwise(route)):
        offer = (13 / 1200) / float(touch(sim, set(route[i:])))
        launch *= offer * sep.charged_move(sim, a, b, 1)
        assert max(abs(sim.cycles.T @ sim.electric)) <= 2
    assert sim.reserve2[c] == 7 and sim.reserve2.sum() == 121
    assert sim.load[c] == 1 + sign and sim.load[6] == 1 - sign
    stops = sep.movement_settings(sim, c, 1)
    assert set(sim.mesh.pair[stops[0][0]]) == {c, route[-2]}
    step = front.kernel(sim, c, stops, moves, marks)
    ticks, live, _ = front.first_hit(step, c)
    assert ticks == 2 * distance[c, 6] == 2 * (len(probe) - 1)

    # Any field with this initial and final pair has the same projection.
    potential = sign * distance[0]
    gradient = potential @ sim.divergence
    assert max(abs(gradient)) == 1
    assert np.array_equal(sim.divergence @ sim.electric, sim.load - sim.initial)
    work = int((funded.sum() - sim.reserve2.sum()) // 2)
    assert (
        gradient @ sim.electric == distance[0, c] == sim.electric @ sim.electric == work
    )

    # An explicit first-count success, full refund, then strict cancellation.
    assert probe[0] == c and probe[-1] == 6
    for a, b in pairwise(probe + probe[-2::-1]):
        front.close(transfer(sim, a, b), front.P * front.Q)
    for a, b in pairwise(reversed(route)):
        sep.charged_move(sim, a, b, -1)
    np.testing.assert_array_equal(sim.reserve2, funded)
    assert not sim.electric.any()
    row, _ = sim.compare(event(sim, [0, 6], 0), Branch((0, 0)))
    assert row["outcome"] == "strict" and np.all(sim.load == 1)
    assert max(abs(sim.cycles.T @ sim.electric)) <= 2
    return dict(
        home=c,
        ticks=ticks,
        minimum_work=work,
        live=live,
        launch=launch,
        preallocation=allocation,
        per_opening=allocation * launch * live,
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    reference = front.verify()["rows"]
    calibration = [[r["ticks"], r["work"]] for r in reference[:2]]
    assert calibration == [[2, 0], [4, 1]]
    graph = law.graph()
    adj, moves, marks = front.payment_weights(graph)
    distance = cone.distances(adj)
    rows = []
    for route, probe in ROUTES:
        a, b = [
            trial(graph, distance, moves, marks, route, probe, sign) for sign in (1, -1)
        ]
        for key in a:
            front.close(a[key], b[key])
        a["predicted_work"] = (a["ticks"] - 2) // 2
        rows.append(a)
    for r, i in ((rows[0], 2), (rows[2], 4)):
        for key in ("ticks", "launch", "live"):
            front.close(r[key], reference[i][key])
    front.close(rows[1]["preallocation"], rows[2]["preallocation"])
    assert [r["predicted_work"] for r in rows] == [2, 2, 4]
    assert [r["minimum_work"] for r in rows] == [2, 4, 4]
    return dict(calibration=calibration, rows=rows)


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
