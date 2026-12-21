"""Read the signed work and a transported single's two quadratures on the same crossing."""

from cmath import exp, phase
from copy import deepcopy
from itertools import pairwise
import json
from math import acos, cos, cosh, log, log10, prod, sin
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..quantum.instrument import Branch, event
from ..receipts import same
from .dipole import ORIENTED
from .pair_energy import neutral
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
ROUTES = {
    0: (0, 4, 3, 8, 18, 13),
    1: (0, 1, 2, 9, 18, 13),
    2: (0, 1, 2, 9, 18, 8, 3, 2, 9, 18, 13),
}
PROBE = (12, 11, 10, 14, 19, 9, 18)


def prepare(graph, passes, s, t, tag):
    loads = np.ones(20, int)
    loads[[0, 13, 12]] += [s, -s, t]
    law = duet.ExponentialRepair(loads, *graph)
    law.hands[:] = np.eye(5)[4]
    offers = []
    weight = 1.0
    ticks = np.zeros(20, int)

    def ask(i, j, key):
        nonlocal weight
        pair = sorted((i, j))
        bit = int(law.load[pair[0]] < law.load[pair[1]]) if key[0] == 0 else 0
        row, reports = law.compare(event(law, pair, bit), Branch(key))
        weight *= prod(r["probabilities"][k] for r, k in zip(reports, key, strict=True))
        offers.append(pair)
        ticks[pair] += np.array(key[:2]) == 0
        if key[0] == 0:
            assert (
                row["outcome"] == ("strict" if j == 13 else "odd") and law.load[i] == 1
            )
        else:
            assert row["outcome"] == "waiting"

    for i, j in pairwise(ROUTES[passes]):
        ask(i, j, (0, 0, 2, 2, 4, tag) if j == 13 else (0, 0, 2, 4))
    ask(13, 12, (1, 1))
    for i, j in pairwise(PROBE[:-1]):
        ask(i, j, (0, 0, 2, 4))
    assert law.load[9] == 1 + t and law.load[18] == 1 and law.reserve2[18] == 39
    return law, offers, weight, ticks


def crossing(prep, k, beta):
    law, offers, weight, ticks = deepcopy(prep)
    pair = [9, 18]
    for _ in range(k):
        _, reports = law.compare(event(law, pair, 0), Branch((1, 0)))
        weight *= reports[0]["probabilities"][1] * reports[1]["probabilities"][0]
        ticks[18] += 1
        offers.append(pair)
    offers.append(pair)
    ticks[pair] += 1
    assert all(set(a) & set(b) for a, b in pairwise(offers))
    active = set()
    for homes in reversed(offers):
        active.update(homes)
        weight *= float(ORIENTED / touch(law, active))

    # Sum all fine outcomes; do not condition on the terminal work or phase labels.
    op = event(law, pair, int(law.load[9] < 1))
    joint = []
    for index in range(3):
        trial = deepcopy(law)
        row, r = trial.compare(op, Branch((0, 0, index)))
        assert row["outcome"] == "odd" and r[3]["home"] == 9
        joint.append(r[2]["probabilities"][index] * np.array(r[3]["probabilities"]))
    weight *= r[0]["probabilities"][0] * r[1]["probabilities"][0]
    paid = (sum(row["before"]["reserve2"]) - sum(row["after"]["reserve2"])) / 2
    _, next_read = trial.compare(event(trial, pair, 0, "reserve"), Branch((0, 0)))
    inferred = (
        2 * log(next_read[1]["probabilities"][0] / r[0]["probabilities"][0]) / beta
    )
    assert paid.is_integer() and abs(inferred - paid) < 1e-11 and weight > 0
    fine = np.array(joint)
    assert abs(fine.sum() - 1) < 1e-12
    merged = fine[:, [0, 1, 2, 4]].copy()
    merged[:, 0] += fine[:, 3]
    return dict(
        paid=int(paid),
        inferred=inferred,
        tick_9_18=ticks[pair].tolist(),
        log10_probability=log10(weight),
        contrast=float(sum(fine[:, 0] - fine[:, 3])),
    ), merged


def arm(graph, passes, s, t, tag, beta, slope, delta):
    prep = prepare(graph, passes, s, t, tag)
    data, pooled = zip(*(crossing(prep, k, beta) for k in (0, 1)), strict=True)
    e = (1 - data[0]["paid"]) // (2 * t)
    assert e == -s * passes
    assert all(a["paid"] == 1 - 2 * t * e for a in data)
    x, b = [a["contrast"] * cosh((k + 1) * slope / 2) for k, a in enumerate(data)]
    z = complex(x, (b - x * cos(delta)) / sin(delta))
    return (
        dict(
            passes=passes,
            source=s,
            probe=t,
            tag=tag,
            field_from_work=e,
            records=list(data),
            quadratures=[z.real, z.imag],
        ),
        z,
        np.array(pooled),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = duet.graph()
    low, high = (neutral(graph, j) for j in (0, 4))
    beta = low["log_ready_ratio"]
    slope = log(high["ready_0_6_both"][0][0] / low["ready_0_6_both"][0][0])
    prep = prepare(graph, 0, 1, 1, 0)
    clock = [crossing(prep, k, beta)[0] for k in range(3)]
    x, y, z2 = [a["contrast"] * cosh((k + 1) * slope / 2) for k, a in enumerate(clock)]
    delta = acos((x + z2) / (2 * y))
    assert abs(delta - slope) < 1e-12
    rows = []
    reference = {}
    coarse_error = 0.0
    for t in (1, -1):
        for passes, s in [(0, 1), (1, -1), (1, 1), (2, -1), (2, 1)]:
            row, z, pooled = arm(graph, passes, s, t, 0, beta, slope, delta)
            e = row["field_from_work"]
            if not passes:
                reference[t] = z, pooled
            blank, merged = reference[t]
            coarse_error = max(coarse_error, float(np.max(abs(merged - pooled))))
            assert abs(blank) > 0.1
            ratio = z / blank
            if t == 1 and passes == 1 and s == -1:
                assert e == 1
                step = ratio
            if passes:
                assert abs(ratio - step**e) < 1e-11
                prediction = blank * step**e
                for k, a in enumerate(row["records"]):
                    predicted = (prediction * exp(-1j * k * delta)).real / cosh(
                        (k + 1) * slope / 2
                    )
                    assert abs(predicted - a["contrast"]) < 1e-11
                    a["predicted"] = predicted
            row["relative_angle"] = phase(ratio)
            rows.append(row)
    assert coarse_error < 1e-12 and abs(step - exp(5j / 18)) < 1e-11
    controls = []
    for tag in (3, 4):
        control, z, _ = arm(graph, 1, 1, 1, tag, beta, slope, delta)
        assert control["field_from_work"] == rows[2]["field_from_work"]
        expected = -complex(*rows[2]["quadratures"]) if tag == 3 else 0
        assert abs(z - expected) < 1e-11
        controls.append(control)
    return dict(
        clock=clock,
        log_ready_ratio=slope,
        delta=delta,
        unit_angle=phase(step),
        merged_error=coarse_error,
        readings=rows,
        controls=controls,
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Work and phase comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
