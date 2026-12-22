"""Can a fixed charge distinguish two levels of the returning upper hand?"""

from itertools import combinations
import json
from math import exp, sqrt

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event, pair_branches
from ..frames import forecast, survey


def port(neighbour):
    return forecast.PORT[forecast.PAIRS.index([0, neighbour])]


def predict(cal, sign, route, compensate):
    x, y, turns = cal
    for j in route:
        for _ in range(2):  # The two exchanges turn the same way on the sign.
            if compensate:
                x = turns[port(j), sign] @ x
            x = turns[port(j), -sign] @ x
    return float((1 + y @ turns[port(1), -1] @ x) / 2)


def bound(cal):
    """Use the measured turn maps in the three detector coordinates."""
    axes = []
    for j in survey.CONTACTS[0]:
        axis, cosine = survey.generator(cal[2][port(j), 1])
        assert abs(cosine - sqrt(3) / 2) < 1e-11
        axes.append(axis)
    c = 1 / sqrt(5)
    for a, b in combinations(axes, 2):
        assert abs(survey.cosine(a, b) + c) < 1e-11
    # A bisector attains the bound from the two equal-sign projections.
    n = (axes[0] + axes[1]) / sqrt(2 - 2 * c)
    assert abs(survey.cosine(n, n) - 1) < 1e-11
    worst = max(1 - survey.cosine(n, axis) ** 2 for axis in axes)
    assert abs(worst - (1 + c) / 2) < 1e-11
    return (1 + c) / 8, (1 + c) / 2


def on_side(axis, a):
    return np.kron(a, np.eye(5)) if axis == 0 else np.kron(np.eye(5), a)


def approved(x, op):
    # A direct replay with all three retry masks. The proof sums arbitrary retries.
    for mask in ([0, 1], [1, 1], [1, 0]):
        rec, _ = x.compare(op, Branch(mask))
        assert rec["outcome"] == "waiting"
    return x.compare(op, Branch([0, 0]))


def leg(x, h, j, hold=False):
    """Check the conditional signed ray on all input directions of the other hand."""
    sign = int(x.load[h]) - 1
    assert abs(sign) == 1 and x.load[j] == 1
    move = int((h > j) == (sign > 0))
    op = event(x, sorted((h, j)), 1 - move if hold else move)
    here = int(h > j)
    before = x.hands[h].copy()
    branches, _ = pair_branches(x, op)
    rec, _ = approved(x, op)
    assert rec["outcome"] == "odd"
    dest = h if hold else j
    assert x.load[dest] == 1 + sign
    after = x.hands[dest]
    assert np.linalg.norm(after[:3]) < 1e-12
    span = on_side(here, before[:, None])
    for key, k in branches.items():
        moved = not hold and key[:2] == (0, 0)
        ray = after if key[:2] == (0, 0) else before
        outside = np.eye(5) - np.outer(ray, ray.conj())
        remainder = on_side(here ^ int(moved), outside) @ k @ span
        assert np.linalg.norm(remainder) < 1e-11
    return (sum(rec["before"]["reserve2"]) - sum(rec["after"]["reserve2"])) / 2


def replay(sign, route, compensate):
    load = np.ones(20, dtype=int)
    load[0] += sign
    load[2] -= sign
    x = law.ExponentialRepair(load, *survey.GRAPH)
    x.reserve2[:] = 7
    x.energy2 = x.total()
    x.hands[:] = np.eye(5)[4]
    x.check()
    for j in route:
        for a, b, cost in ((0, j, 1), (j, 0, -1)):
            if compensate:
                assert leg(x, a, b, True) == 0
            assert leg(x, a, b) == cost
        assert np.all(x.load == load) and np.all(x.reserve2 == 7)
        assert not x.electric.any()
    assert leg(x, 2, 1) == 1
    op = event(x, (0, 1), 0)
    branches, _ = pair_branches(x, op)
    psi = np.kron(x.hands[0], x.hands[1])
    probs = {key: float(np.linalg.norm(k @ psi) ** 2) for key, k in branches.items()}
    assert abs(sum(probs.values()) - 1) < 1e-11
    active = {key: p for key, p in probs.items() if key[:2] == (0, 0)}
    assert len(active) == 225
    p4 = sum(p for key, p in active.items() if key[-1] == 4) / sum(active.values())
    rec, answers = approved(x, op)
    assert rec["outcome"] == "strict" and answers[-1]["home"] == 1
    assert abs(answers[-1]["probabilities"][4] - p4) < 1e-11
    return p4


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cal = forecast.calibration(json.loads(survey.OUT.read_text())["1"]["records"])
    one, three = bound(cal)
    panels = []
    for sign in (1, -1):
        for repeat, compensate in ((2, False), (1, False), (2, True)):
            routes = [[a] * repeat + [b] * repeat for a, b in ((6, 1), (1, 6))]
            predictions = [predict(cal, sign, r, compensate) for r in routes]
            observed = [replay(sign, r, compensate) for r in routes]
            np.testing.assert_allclose(predictions, observed, rtol=0, atol=1e-11)
            diff = observed[0] - observed[1]
            if compensate:
                assert abs(diff) < 1e-11
            else:
                assert sign * diff > (0.50 if repeat == 2 else 0.16)
            panels.append(
                dict(
                    sign=sign,
                    routes=routes,
                    holds=compensate,
                    forecast=predictions,
                    native=observed,
                    difference=diff,
                )
            )
    assert abs(panels[0]["difference"] + panels[3]["difference"]) < 1e-11
    return dict(
        double=panels[0]["native"],
        vacancy=panels[3]["native"],
        contrast=panels[0]["difference"],
        short_contrast=panels[1]["difference"],
        compensated_contrast=panels[2]["difference"],
        worst_axis_one=one,
        worst_axis_three=three,
        approval_lower=exp(-7 / 16),
        panels=panels,
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
