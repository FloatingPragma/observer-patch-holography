"""Unfold an active exchange from two prices on the same pair."""

import json
from math import asin, hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np

from . import transfer_range as t

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12
EPS = 1e-8


def h(r, d):
    return hypot(1, r * d / 2)


def measure(g, x, companion, lottery, times):
    mask, sweep = t.s.c.sweep(g, companion)
    w = np.repeat(g.data[0], 5, axis=0)[mask]
    cuts = np.repeat(g.data[-1], 5, axis=0)[mask]
    v = [(g.gates[8][0] @ x)[mask]]
    for _ in range(47):
        v.append(sweep @ v[-1])
    mix = np.asarray(t.WEIGHTS[lottery][0], float)
    bank = np.column_stack(v) * np.sqrt(mix / mix.sum())
    bank = g.layer(t.s.LAYER[0])[mask][:, mask] @ bank
    swap = g.gates[7][0][mask][:, mask]
    upper = w[:, 7:9] == 4
    orient = upper[:, 0].astype(int) - upper[:, 1]
    q = np.where(np.where(upper[:, 0], w[:, 8], w[:, 7]) == 1, 1, -3)
    d = q * (2 * cuts[:, 6] + q)
    rows = {}
    for k in sorted(set(d[orient != 0])):
        event = (d == k) & (orient != 0)
        rate = np.sum(abs(bank[event]) ** 2)
        rows[str(k)] = [round(UNIT * rate)]
    for time in times:
        # First order measurement, retain both signs. Pulse phases now cancel.
        layer = g.layer(t.s.LAYER[1], t=time)[mask][:, mask]
        totals = {k: np.zeros(2) for k in rows}
        for s in (1, -1):
            out = layer @ (bank * (orient == s)[:, None])
            change = np.sum(abs(out) ** 2, axis=1) * (orient == -s)
            sign = s * np.sum((out.conj() * (swap @ out)).real, axis=1)
            for k in rows:
                event = (d == int(k)) & (orient != 0)
                totals[k] += (change[event].sum(), sign[event].sum())
        for k in rows:
            rows[k].extend(np.rint(UNIT * totals[k]).astype(int).tolist())
    return rows


def infer(rows, e=EPS):
    _, p, x = np.asarray(rows["-3"][:3]) / UNIT
    r = ((-x - e) / (3 * (p + e)), (-x + e) / (3 * (p - e)))
    assert 0 < r[0] < r[1]

    def angles(d):
        m, p = np.asarray(rows[str(d)][:2]) / UNIT
        return (
            asin(h(r[0], d) * sqrt((p - e) / (m + e))),
            asin(h(r[1], d) * sqrt((p + e) / (m - e))),
        )

    a, b = angles(-3), angles(5)
    diff = [h(v, 5) - h(v, 3) for v in r]
    limit = 1700 * pi
    assert b[0] > a[1]
    assert limit * diff[1] < min(a[0] + b[0], pi - a[1] - b[1])
    coarse = ((b[0] - a[1]) / diff[1], (b[1] - a[0]) / diff[0])
    assert coarse[1] * h(r[1], 3) < pi / 2
    g = (a[0] / h(r[1], 3), a[1] / h(r[0], 3))
    chi = (r[0] * g[0], r[1] * g[1])
    low, high = [h(v, 27) for v in r]
    assert high * g[1] < pi / 2
    pred = ((sin(g[0] * low) / high) ** 2, (sin(g[1] * high) / low) ** 2)
    return dict(ratio=r, fold3=a, fold5=b, coarse=coarse, g=g, chi=chi, held=pred)


def read():
    g = t.s.c.h.s.Guide()
    chart, x = t.launches(g)
    # The second visit duration is a changed coefficient control on layer B.
    alias = 1 + pi / hypot(pi / 4, 3 / 216)
    rows = {}
    for i, k in enumerate((5, 1)):
        rows.update(measure(g, x, k, i, (1, alias)))
    return dict(
        **chart,
        unit=UNIT,
        columns=[
            "event",
            "flip",
            "signed exchange",
            "alias flip",
            "alias signed exchange",
        ],
        rows=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
