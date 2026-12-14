"""Charge the disturbance of both first reports to the same ordered colour score."""

from fractions import Fraction as R
import json
from math import sqrt
from pathlib import Path

import numpy as np
from . import material_clock as c

OUT = Path(__file__).with_suffix(".json")
RATES = (R(1, 9), R(1))
ERASE = R(1, 14)


def transient(x, edges, h):
    for j in edges:
        block = x.copy()
        block[j] = 0
        block[:, j] = 0
        block[j, j] = x[j, j]
        x = x + float(h) * (block - x)
    return x


def budget():
    u = c.visit(7)
    # After the seven visits B is next. Delta D from a random pulse is
    # (1-cos(theta)) times the positive mirror coherence on that site.
    table = []
    for j in (0, 1):
        x = np.zeros((6, 6))
        x[j, 5 - j] = x[5 - j, j] = 1
        y = u @ x @ u.conj().T
        row = []
        for mask in [(0,), (1,), (0, 1)]:
            delta = transient(y, mask, 1) - y
            value = 128 * c.s.scores(delta, 0)[0].sum()
            assert value == round(value)
            row.append(int(value))
        table.append(row)
    return table


def comparison(rates=RATES, h=ERASE):
    u = c.visit(7)
    delta = -c.J / 6
    # Pool the first two random signs, both blank choices and all replies.
    v = delta.copy()
    for j, r in enumerate(rates):
        v = transient(v, [j], float(r) * (1 - sqrt(3) / 2))
    after = transient(u @ v @ u.conj().T, [0, 1], h)
    return after


def read():
    table = budget()
    a, b = RATES
    h = ERASE
    x, y = [(1 - h) * (left + right) + h * both for left, right, both in table]
    assert x * a + y * b == 0
    gain = sqrt(float(h * (2 - h)))
    unbalanced = comparison((1, 1), R(2, 65))
    after = comparison()
    data = []
    for gap in c.GAPS:
        w = c.visit(gap) @ c.visit(7).conj().T
        rho = w @ after @ w.conj().T
        profile = c.s.scores(rho, 1)[0]
        tag = c.nearest(rho)[7]
        assert tag.max() < -0.022 and abs(profile.sum() - 1 / 3) < 1e-11
        data.append(
            dict(gap=gap, second=c.packed(tag * c.STEP), site_slopes=c.packed(profile))
        )
    near = c.s.scores(after, 0)[0][4]
    assert abs(near - (1 - sqrt(3) / 2) * (16 / 9 + 42) / 768) < 1e-14
    return dict(
        site_483_seven_slope=round(near * c.SCALE),
        chart=c.s.chart(),
        pulse_rates=list(map(str, RATES)),
        dephasing=str(h),
        response_768=table,
        scale=c.SCALE,
        first=c.packed(-3 / 64 * gain * c.STEP * np.array(RATES, dtype=float)),
        original_total_slope=c.packed(np.array(c.s.scores(unbalanced, 0)[0].sum())),
        balanced_total_slope="1/3",
        cases=data,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
