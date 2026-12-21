"""Compare a probe's signed work, cancellation clock and terminal interference."""

from copy import deepcopy
from itertools import product
import json
from math import acos, log, prod, sqrt
from pathlib import Path
import sys

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from ...receipts import same
from . import bill, erasure, power, relative

OUT = Path(__file__).with_suffix(".json")


def equal(x, y, eps=3e-12):
    assert abs(x - y) < eps, (x, y)


def launch(g):
    if g == 0:
        return law.basis(11)[:, 0]
    if g == 1:
        z = law.FRAME.conj().T @ np.eye(5)[2]
        assert abs(np.linalg.norm(z[1:3]) - 1) < 1e-13
        return (z + 1j * np.eye(5)[3]) / sqrt(2)
    assert g == 3
    return np.eye(5)[3]


def end(prep, k, g):
    state = erasure.release(prep, k, launch(g))
    _, ans = bill.contact(state, 5, 19, True)
    p = prod(r["probabilities"][0] for r in ans[:2])
    # Use the setting that also moves the probe into a single in the ordinary arm.
    op = event(state, (9, 19), int(state.load[19] > 1))
    return state, op, p


def contrast(prep, k, g):
    state, op, p = end(prep, k, g)
    terms = []
    for a, b in product(range(3), repeat=2):
        clone = deepcopy(state)
        rec, ans = clone.compare(op, Branch([0, 0, a, b]))
        assert rec["outcome"] == "strict" and ans[4]["home"] == 9
        weights = ans[2]["probabilities"][a] * ans[3]["probabilities"][b]
        phase = ans[4]["probabilities"]
        terms.append(weights * (phase[0] - phase[3]))
    matched = (
        p
        * prod(r["probabilities"][0] for r in ans[:2])
        * relative.address(5, 19, 9)
        * relative.address(19, 9)
    )
    return float(sum(terms)), float(matched)


def next_rates(prep, g):
    state, op, _ = end(prep, 0, g)
    total = ready = 0.0
    for seq, _, prob, x in power.replies(state, op):
        if seq[:2] == (0, 0):
            total += prob
            ready += prob * erasure.rate(x, 19)
    return ready / total


def wedge(x, i, j):
    return x[i][0] * x[j][1] - x[i][1] * x[j][0]


def angle(x, i):
    def f(a, b):
        return wedge(x, i + a, i + b)

    cos2 = f(0, 2) * f(1, 3) / (4 * f(0, 1) * f(2, 3))
    assert f(0, 2) / f(0, 1) > 0 and 0 < cos2 < 1
    return acos(sqrt(cos2))


def source(graph, t, s, n, partner=True):
    return bill.sources(graph, (1, s), t, (3, n), extra4=16, partner=partner)


def panel(graph, t, g):
    openings = [source(graph, t, s, n) for n in (1, 2) for s in (1, -1)]
    readings = [[contrast(x, k, g) for x in openings] for k in range(5)]
    x = [[v[0] for v in row[:2]] for row in readings]
    y = [[v[0] for v in row[2:]] for row in readings]
    phi = angle(x, 0)
    equal(phi, angle(x, 1), 1e-10)
    equal(phi, angle(y, 0), 1e-10)
    # Predict the direction of the fifth pair without its amplitude.
    R = wedge(x, 0, 2) * wedge(x, 1, 3) / (wedge(x, 0, 1) * wedge(x, 2, 3))
    prediction = wedge(x, 1, 3) * np.array(x[2]) - R * wedge(x, 1, 2) * np.array(x[3])
    held = float(prediction[0] / prediction[1])
    equal(held, x[4][0] / x[4][1], 1e-9)
    assert wedge(x, 0, 1) > 0
    a = acos((y[0][0] - y[0][1]) / (2 * (x[0][0] - x[0][1])))
    factor = wedge(y, 0, 1) / wedge(x, 0, 1)
    equal(factor, 2 * np.cos(2 * a), 1e-11)
    for j in range(5):
        equal(y[j][0] - y[j][1], 2 * np.cos(a) * (x[j][0] - x[j][1]))
        equal(sum(y[j]), np.cos(2 * a) * sum(x[j]) / np.cos(a))
    return dict(
        probe=t,
        level=g,
        phase=phi,
        field=a,
        det=wedge(x, 0, 1),
        held=held,
        one=x,
        two=y,
        minimum=min(p for r in readings for _, p in r),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    graph = law.graph()
    cases = []
    for t in (1, -1):
        ground, excited = [panel(graph, t, g) for g in (0, 1)]
        # Same first movement, setting and initial 9 hand. Change only the load at 9.
        receipts = []
        for s in (1, -1):
            arms = [source(graph, t, s, 1, partner) for partner in (False, True)]
            first, strict = arms
            a = erasure.neutral(strict)["A"]
            assert np.array_equal(first.reserve2, strict.reserve2)
            assert np.array_equal(first.electric, strict.electric)
            for g in (0, 1, 3):
                o = next_rates(first, g)
                p = next_rates(strict, g)
                equal(log(o / p), a)
                receipts.append(
                    dict(writer=s, level=g, ordinary=float(o), strict=float(p))
                )
            upper, _ = contrast(strict, 0, 3)
            equal(upper, 0)
        # Difference of independently read prelaunch beats and log gain at 19.
        gain = log(receipts[0]["ordinary"] / receipts[0]["strict"])
        equal(ground["phase"] - excited["phase"], gain, 1e-10)
        equal(ground["field"], excited["field"])
        cases.append(dict(sign=t, panels=[ground, excited], gain=gain, checks=receipts))
    # Reverse just the writer response in the vacancy panels. This interchanges columns.
    for a, b in zip(cases[0]["panels"], cases[1]["panels"], strict=True):
        equal(a["field"], b["field"])
        assert a["det"] * b["det"] > 0
        changed = [row[::-1] for row in b["one"]]
        assert a["det"] * wedge(changed, 0, 1) < 0
    return cases


def verify():
    data = collect()
    if not same(data, json.loads(OUT.read_text())):
        raise ValueError("Changed terminal contrast")
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print([r["gain"] for r in verify()])
