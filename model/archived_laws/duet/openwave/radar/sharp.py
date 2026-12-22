"""A sharp sign's first hold and the clock at its eventual cancellation."""

from copy import deepcopy
from itertools import pairwise
from math import acos, comb, cos, log, prod, sin, sqrt
import json
from cmath import phase, exp

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from . import bill, erasure, generate, polarity

PATH = (11, 16, 6, 0, 1, 5, 19)
AGES = (0, 1, 2, 3, 25, 50, 75, 100)
F = law.Opportunity("face", 2, 0)


def prefix(x, outcome):
    i = x.face_homes[2].index(11)
    seq = [0] * 5
    seq[i] = outcome
    rec, a = x.compare(F, Branch(seq))
    assert rec["outcome"] == ("stable" if not outcome else "waiting")
    assert a[i]["home"] == 11
    # Other participants are sharp upper, unaffected up to a common phase.
    return a[i]["probabilities"][outcome]


def detector(x):
    # Every newly single home is retired from the list. Its outcome can be pooled.
    w = 1.0
    for h, j in pairwise(PATH):
        _, a = bill.contact(x, h, j, True)
        w *= prod(r["probabilities"][0] for r in a[:2])
    op = event(x, (9, 19), int(x.load[19] > 1))
    ground = 0.0
    for i in range(3):
        y = deepcopy(x)
        rec, a = y.compare(op, Branch([0, 0, i, 0, 0, 0]))
        assert rec["outcome"] == "strict" and a[2]["home"] == a[4]["home"] == 9
        # The incoming triplet and upper partner factor through the strict sign.
        assert abs(a[4]["probabilities"][4]) < 1e-13
        ground += a[2]["probabilities"][i] * sum(
            a[4]["probabilities"][j] for j in (0, 3)
        )
    return w * prod(r["probabilities"][0] for r in a[:2]) * np.array([1.0, ground])


def panel(prep, j):
    x = deepcopy(prep)
    x.hands[11] = np.eye(5)[0]
    p = erasure.rate(x, 11)
    x.hands[11] = np.eye(5)[1]
    q = erasure.rate(x, 11)
    x.hands[11] = np.eye(5)[0]
    _, ans = bill.contact(x, 11, j, False)
    mass = prod(r["probabilities"][0] for r in ans[:2])
    start = deepcopy(x)
    assert all(
        np.linalg.norm(x.hands[h, 3:]) > 1 - 1e-12 for h in x.face_homes[2] if h != 11
    )
    assert x.reserve2[11] == 23
    # Sequential ready probability at 11, conditional on the address word.
    r = 1.0
    raw = {}
    for k in range(max(AGES) + 2):
        if k in AGES or k - 1 in AGES:
            raw[k] = [r * detector(deepcopy(x))]
            if k in AGES:
                y = deepcopy(x)
                raw[k].append(r * prefix(y, 1) * detector(y))
        r *= prefix(x, 0)
    base = raw[0][0][0]
    unreported = []
    for m in range(4):
        total = np.zeros(2)
        # Native sum with multiplicities, since the two diagonal filters commute.
        for n in range(m + 1):
            y = deepcopy(start)
            weight = comb(m, n) * prod(prefix(y, i) for i in [0] * n + [1] * (m - n))
            total += weight * detector(y)
        unreported.append(total)
    z = {
        k: (raw[k][1] + raw[k + 1][0] - raw[k][0]) / (base * sqrt(p * q) ** k)
        for k in AGES
    }
    return mass, p, q, raw, np.array(unreported), z


def wave(z0, z1, d, k):
    return z0 * cos(k * d) + (z1 - z0 * cos(d)) * sin(k * d) / sin(d)


def experiment(graph, t, price):
    prep = polarity.source(graph, t, 1, 1)
    panels = [panel(prep, j) for j in (10, 12, 16)]
    assert max(abs(v).max() for v in panels[1][-1].values()) < 1e-12
    assert all(abs(r[-1][0][1]) > 0.003 for r in [panels[0], panels[2]])
    # Same union of pending homes, each of the three settings has weight 13.
    entries, actors, _, _ = generate.table()
    homes = set(PATH) | {9, 10, 12} | set(prep.face_homes[2])
    for j in (10, 12, 16):
        bit = int((11 > j) != (t < 0))
        op = event(prep, sorted((11, j)), 1 - bit)
        assert entries.count(op) == 13
    w = np.array([r[0] for r in panels])
    chance = 13 * sum(w) / int(np.isin(actors, list(homes)).any(axis=1).sum())
    w /= w.sum()
    p, q = panels[0][1:3]
    assert all((p, q) == r[1:3] for r in panels)
    a = sqrt(p * q)
    b = sqrt((1 - p) * (1 - q))
    m = b + a * exp(1j * price)

    def joint(k, slot=0):
        return sum(x * r[3][k][slot] for x, r in zip(w, panels, strict=True))

    base = joint(0)[0]
    z = {k: (joint(k + 1) + joint(k, 1) - joint(k)) / (base * a**k) for k in AGES}
    pooled = sum(x * r[4] for x, r in zip(w, panels, strict=True))
    diff = np.diff(pooled, axis=0) / base
    inferred = acos((z[2][1] + z[0][1]) / (2 * z[1][1]))
    assert abs(inferred - price) < 2e-10
    assert abs(z[50][1] - z[0][1]) > 0.004
    # A zero-frequency recurrence continued linearly from the same two initial scores.
    assert abs(100 * z[1][1] - 99 * z[0][1] - z[100][1]) > 0.010
    for k in AGES:
        np.testing.assert_allclose(z[k], wave(z[0], z[1], price, k), rtol=0, atol=1e-11)
    # Remove all selection on intermediate answers and count questions.
    for k in range(3):
        pred = sum(comb(k, i) * b ** (k - i) * a**i * z[i] for i in range(k + 1))
        np.testing.assert_allclose(diff[k], pred, rtol=0, atol=1e-12)
    np.testing.assert_allclose(
        diff[2], 2 * m.real * diff[1] - abs(m) ** 2 * diff[0], rtol=0, atol=1e-12
    )
    forecast = {
        k: float(abs(m) ** k * wave(diff[0][1], diff[1][1] / abs(m), phase(m), k))
        for k in [0, 50, 100, 150, 200]
    }
    assert forecast[100] * forecast[0] < 0
    return dict(
        sign=t,
        frequency=inferred,
        ground_rate=p,
        excited_rate=q,
        weights=w.tolist(),
        chance=float(chance),
        hold=[r[-1][0][1] for r in panels],
        age={k: x.tolist() for k, x in z.items()},
        approval=float(base),
        late=float(joint(100)[0]),
        question=phase(m),
        attenuation=abs(m),
        complete=pooled.tolist(),
        predicted=forecast,
    )


def verify(panels=None):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    g = law.graph()
    rates = []
    for i, t in enumerate((1, -1)):
        if panels is None:
            ordinary, strict = [
                polarity.next_rates(polarity.source(g, t, 1, 1, partner), 3)
                for partner in (False, True)
            ]
            rate = log(ordinary / strict)
        else:
            r = panels[i]["checks"][2]
            assert r["level"] == 3 and r["writer"] == 1 and panels[i]["sign"] == t
            rate = log(r["ordinary"] / r["strict"])
        rates.append(experiment(g, t, rate))
    return rates


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
