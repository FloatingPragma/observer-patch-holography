"""A travelling clock predicts the phase of a final detection."""

from copy import deepcopy
import json
from math import exp
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event
from ..receipts import same
from . import electric_identity as panel, loop, return_calibration

RECEIPT = Path(__file__).with_suffix(".json")


def opening(graph, name, axis):
    if name in panel.CASES:
        return panel.prepare(graph, panel.CASES[name], axis=axis)[0]
    # Move the vacancy onto 13 from a neighbour to change the very last link.
    start = int(name.split("_")[1])
    load = np.ones(20, int)
    load[0], load[start] = 2, 0
    sim = law.ExponentialRepair(load, *graph)
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = law.basis(axis)[:, 0]
    row, _ = sim.compare(loop.move(sim, start, 13, -1), Branch((0, 0, 2, 4)))
    assert row["outcome"] == "odd"
    row, _ = sim.compare(law.Opportunity("face", 0, 2), Branch((0,) * 5))
    assert row["outcome"] == "stable"
    return sim


def on_route(seed, route, beta):
    """Read the holder's next mark at each prefix, before testing any later mark."""
    sim = deepcopy(seed)
    clocks = []
    for i, j in zip(route, route[1:]):
        op = loop.move(sim, i, j, 1)
        if j == 13:
            break
        row, replies = sim.compare(op, Branch((0, 0)))
        assert row["outcome"] == "odd"
        clocks.append(replies[sim.actors(op).index(i)]["probabilities"][0])
    h = sim.actors(op).index(13)
    # Sum work and tag at 13. The other output factors for an upper partner.
    row, replies = deepcopy(sim).compare(op, Branch((0, 0)))
    assert row["outcome"] == "strict"
    clocks.append(replies[1 - h]["probabilities"][0])
    readings = np.zeros(5)
    final = 0.0
    gain = (abs(law.basis(13)) ** 2).T @ np.exp(beta * law.SCORES)
    # Conceal the sign within the terminal interference pair from the clock.
    assert gain[0] == gain[3]
    for work in range(3):
        key = [0, 0, 0, 0]
        key[2 + h] = work
        _, answers = deepcopy(sim).compare(op, Branch(key))
        probs = (
            np.array(answers[4 + h]["probabilities"])
            * answers[2 + h]["probabilities"][work]
        )
        readings += probs
        for t, weight in enumerate(probs):
            if not weight:
                continue
            trial = deepcopy(sim)
            branch = key + [0, 0]
            branch[4 + h] = t
            _, actual = trial.compare(op, Branch(branch))
            assert actual[4 + h]["home"] == 13 and actual[4 + h]["answer"] == t
            next_op = event(trial, (12, 13), 1, "reserve")
            _, last = trial.compare(next_op, Branch((0, 0)))
            assert last[1]["home"] == 13
            final += weight * last[1]["probabilities"][0] / gain[0 if t == 3 else t]
    assert abs(readings.sum() - 1) < 1e-12
    return np.array([*clocks, final]), readings[0] - readings[3]


def decode(rows, routes, edges, beta):
    """Recover an oriented vector without reading prices, loads or the writer."""
    signs = {}
    for clock, route in zip(rows, routes, strict=True):
        assert abs(clock[0] - 1) < 1e-12
        changes = -np.diff(np.log(clock)) / beta
        for i, j, value in zip(route[:-1], route[1:], changes, strict=True):
            key = tuple(sorted((i, j)))
            x = int(round(value)) * (1 if i < j else -1)
            assert abs(round(value) - value) < 1e-10 and signs.setdefault(key, x) == x
    return [signs[tuple(edge)] for edge in edges]


def after_wait(graph, ratio):
    """Insert a recorded wait at 2 before the same outgoing comparison."""

    def readings(name):
        sim = opening(graph, name, 0)
        for i, j in ((0, 1), (1, 2)):
            row, _ = sim.compare(loop.move(sim, i, j, 1), Branch((0, 0)))
            assert row["outcome"] == "odd"
        op = loop.move(sim, 2, 9, 1)
        row, before = sim.compare(op, Branch((1, 0)))
        assert row["outcome"] == "waiting"
        _, after = sim.compare(op, Branch((0, 0)))
        assert before[0]["home"] == after[0]["home"] == 2
        return before[0]["probabilities"][0], after[0]["probabilities"][0]

    m, w = readings("pair_B")
    p, q = readings("pair_A")
    second = m - (1 - m) * w
    prediction = (ratio * m - ratio**2 * second) / (1 - ratio * m)
    assert abs(p - ratio * m) < 1e-12 and abs(q - prediction) < 1e-12
    assert abs(q - ratio * w) > 1e-7
    return dict(
        first_B=m,
        retry_B=w,
        first_A=p,
        retry_A=q,
        prediction=prediction,
        reset=p,
        unchanged_ratio=ratio * w,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    settings = return_calibration.verify()
    theta, beta = settings["angle"], settings["inverse_price"]
    assert abs(theta / beta - 40 / 9) < 1e-10
    routes = panel.ROUTES
    edges = graph[0].pair.tolist()
    cases = {}
    for name in (*panel.CASES, "last_12", "last_14", "last_18"):
        a, b = (opening(graph, name, k) for k in (0, 1))
        clocks, z = [], []
        for route in routes:
            c, x = on_route(a, route, beta)
            d, y = on_route(b, route, beta)
            np.testing.assert_allclose(c, d, atol=1e-13, rtol=0)
            clocks.append(c)
            z.append(x - 1j * y)
        if name == "blank":
            ref, z0 = clocks, np.array(z)
            assert min(abs(z0)) > 0.31
        ratios = [c / d for c, d in zip(clocks, ref, strict=True)]
        e = decode(ratios, routes, edges, beta)
        # Independent check only after decoding.
        if name in panel.CASES:
            assert e == panel.gates(graph, panel.CASES[name]).tolist()
        else:
            assert sum(abs(i) for i in e) == 1
            k = int(name.split("_")[1])
            assert e[edges.index(sorted((k, 13)))] == (1 if k < 13 else -1)
        prediction = (theta / beta) * np.log([r[-1] for r in ratios])
        np.testing.assert_allclose(
            np.exp(1j * prediction), np.array(z) / z0, rtol=0, atol=1e-11
        )
        cases[name] = dict(
            ratios=[r.tolist() for r in ratios],
            inferred=e,
            predicted=prediction.tolist(),
            terminal=np.angle(np.array(z) / z0).tolist(),
        )
    a, b = cases["pair_A"], cases["pair_B"]
    gap = a["ratios"][0][2] / b["ratios"][0][2]
    assert abs(gap - exp(-beta)) < 1e-12
    np.testing.assert_allclose(a["terminal"], b["terminal"], rtol=0, atol=1e-12)
    return dict(
        clocks_at_two=float(gap),
        wait=after_wait(graph, float(gap)),
        slope=theta / beta,
        edges=len(edges),
        cases=cases,
    )


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Clock-to-phase comparison changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
