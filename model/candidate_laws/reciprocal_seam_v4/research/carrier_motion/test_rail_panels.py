"""Check the two-panel inversion against independently applied currents and active controls."""

import json
from collections import defaultdict
from fractions import Fraction as F

import sympy as sy

from . import rail_panels as p
from .rail_live import decode, qr


def test_apparatus():
    data = json.loads(json.dumps(p.make()))
    assert data == p.read("rail_panels")
    for arm in data["panels"]:
        h = arm["unprobed"]
        assert [r["new"] for r in h["prefixes"]] == [2, 4, 4, 3, 2, 4]
        assert F(h["gain"]) < 4092
        assert F(arm["echo"]["per_mean_strict_error"]) > F(25, 10**8)
    assert min(map(F, data["loss_floor"])) > F(402, 10**6)


def test_continuing_release():
    # Run the face recurrence directly. These formal unit combinations
    # stress the inverse and need not describe a possible material path.
    c, g, _, _, _, _, _ = p.inputs()
    E = defaultdict(F)
    z = [F()] * len(g.area)
    currents = []
    outputs = [[], []]
    for j, cols in enumerate(p.MATCHES):
        late = []
        for k in cols:
            a = F(3 * k + 7, 17 + j) * (-1) ** j
            b = F(2 * j + 3, 32 + k) * (-1) ** k
            currents.extend([a, b])
            late.append((c.edges[k], a - b))
            qr.fb.add(E, c.edges[k], b)
        E, z = qr.fb.step(g, (E, z))
        for d, v in late:
            qr.fb.add(E, d, v)
        for r, taps in enumerate(p.ARMS):
            if j:
                outputs[r].extend(E[d] for d in taps)
            else:
                assert not any(E[d] for d in taps)
    for panel, values in zip(p.read("rail_panels")["panels"], outputs, strict=True):
        assert decode(panel["unprobed"]["inverse"]) * sy.Matrix(values) == sy.Matrix(
            currents[:16]
        )


def test_blind_sign_controls():
    d = p.read("rail_panels")
    low = list(map(F, d["loss_floor"]))
    rows = p.read("rail_live")["unprobed"]
    for arm in d["panels"]:
        q = arm["echo"]
        Q, U = decode(q["forward"]), decode(q["inverse"])
        for j in range(6):
            # Each instant plus a blank, with a worst-case error aligned with one row.
            x = sy.Matrix(
                [
                    low[k] * rows[t]["sign"] * int(rows[t]["write"] == j)
                    for k, t in enumerate(d["order"])
                ]
            )
            y = Q * x / 54
            for r in range(8):
                noise = U.row(r).T.applyfunc(sy.sign) / 5000000
                for a in (1, -1):
                    z = 54 * U * (y + a * noise)
                    assert [sy.sign(xi) for xi in x] == [
                        sy.sign(zi) if abs(zi) > lo / 2 else 0
                        for zi, lo in zip(z, low, strict=True)
                    ]
        assert all(Q[i : i + 4, :].nullspace() for i in (0, 4))
    # Interchanging CD and the initially empty BC leaves the pilot columns identical.
    _, _, _, K, _, _, _ = p.inputs()
    assert all(M[:, 2] == M[:, 3] for M in K)


def test_prediction_on_outlying_conditional_prices():
    """Stress test on two-point distributions. The support of the theorem is unbounded."""
    from math import pi, sin, sqrt

    g = pi / 4
    d = g * sqrt(15)
    f = 1 / (2 * (15 / 32 - 1 / pi))

    def integrated(x):
        w = sqrt(g * g + x * x)
        return (g / w) ** 2 * (0.5 - sin(2 * w) / (4 * w))

    def net(x):
        w = sqrt(g * g + x * x)
        return (g * sin(w) / w) ** 2

    def error(x):
        return f * (integrated(x) - (integrated(x + d) + integrated(x - d)) / 2) - net(
            x
        )

    assert abs(error(0)) < 1e-15
    q = p.read("rail_panels")["prediction"]
    assert F(q["maximum_discrepancy"]) < F(263, 100000)
    assert F(q["held_out_error"]) < F(82, 100000)
    for i, k in enumerate(p.CONTACTS):
        row = p.read("rail_live")["unprobed"][p.TAGS[k]]
        M = float(F(row["detuning_second_moment_upper"]))
        a = float(F(row["entry_moving_probability"][0]))
        for x in (0.03, 0.25, 1, 2, 3.5, 11, 3000):
            prob = min(a, M / x**2)
            discrepancy = abs(prob * error(x) + (a - prob) * error(0))
            assert discrepancy <= 0.275 * M
            assert discrepancy + f * 108 * 12e-7 < float(
                F(q["echo_prediction_radii"][i])
            )
