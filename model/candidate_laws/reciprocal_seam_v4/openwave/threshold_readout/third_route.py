"""Calibrate the earliest colour-mediated charge transfer on the signed ten."""

from hashlib import sha256
import json
from math import cos, hypot, pi, sin
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from . import first_open as first

m = first.m
OUT = Path(__file__).with_suffix(".json")
UNIT = 10**11


def price(chi, jump):
    g = pi / 4
    h = hypot(g, chi * jump / 2)
    return (g * sin(h) / h) ** 2


def predict(direct):
    chi = brentq(lambda t: price(t, 9) - direct, 0, 0.1, xtol=1e-15)
    return chi, price(chi, 1) * price(chi, 3) * price(chi, 8)


def norm(x):
    return (abs(x) ** 2).sum(axis=0)


def signs(g, x, q, sweep):
    """Use a selected held-sector line as a coherent preparation reference."""
    mask, w = m.c.sweep(g, 1)
    s = g.gates[8][0]
    y = np.zeros(x.shape[0], complex)
    y[mask], _ = m.c.line(w, q - 0.00132991629)
    a, b = np.repeat(g.data[0][:, 8:10], 5, axis=0).T
    flux = np.repeat(g.data[-1][:, 8], 5)
    rows = []
    for j, end in enumerate((4, 5, 5)):
        keep = (a == 1) & (b == end)
        ref = x[:, j]
        t = y * np.exp(-1j * np.angle(np.vdot(s @ ref, y)))
        stops = []
        for tick, bias in [(0, 0), (4, 0), (4, -0.0001)]:
            rates = []
            for phase in (1, -1j):
                r = (ref + phase * t) / np.sqrt(2)
                if tick:
                    r = sweep(r) * np.exp(1j * bias * flux / 3)
                rates.append([norm((r + sign * (s @ r))[keep]) / 2 for sign in (1, -1)])
            stops.append(rates)
        rows.append(stops)
    return np.rint(10**9 * np.asarray(rows)).astype(int).tolist()


def read():
    raw = first.OUT.read_bytes()
    data = json.loads(raw)
    path = Path(m.__file__).with_suffix(".json").read_bytes()
    assert data["matched_return_sha256"] == sha256(path).hexdigest()
    control = json.loads(path)
    chart, q, angles = m.c.inputs(False)
    assert all(data[k] == v for k, v in chart.items())
    a, b, _ = control["reports"]["first"]
    chi, gain = predict(b / a)

    g = m.s.Guide()
    n, u = m.c.sweep(g, 4)
    p, v = m.c.sweep(g, 5)
    x = np.zeros((len(n), 3), complex)
    x[n, 0], ref = m.c.line(u, q)
    for j, t in enumerate(angles):
        x[p, j + 1], _ = m.c.line(v / ref, t - q)

    sweep, (_, native, _) = m.visits(g)
    line = signs(g, x, q, sweep)
    site7, site8, site9 = np.repeat(g.data[0][:, 7:10], 5, axis=0).T
    colour = (site9 == 1)[:, None]
    sought = np.array([5, 4, 4])
    target = site9[:, None] == sought
    a2, _, _, d2 = map(g.layer, m.s.LAYERS)
    ready = (site8 == 1)[:, None] & (site7[:, None] == sought)
    available = norm(ready * (a2 @ sweep(x)))
    y = sweep(x, native)
    yes, no = colour * y, (~colour) * y
    one = target * sweep(yes, native)
    other = target * sweep(no, native)
    # Perturb only the electric term on link 7 at the second B.
    g.d[:, 7] *= 3
    g.y = np.repeat(g.d.sum(1), 5)
    extra = g.layer(m.s.LAYERS[1])
    changed = target * (d2 @ (native @ (extra @ (a2 @ yes))))
    phase = [
        norm(other + h * one) for h in (1, -1, 1j, -1j, cos(pi / 3) + 1j * sin(pi / 3))
    ]
    reports = [
        available,
        norm(yes),
        norm(target * yes),
        norm(one),
        norm(other),
        norm(changed),
        *phase,
    ]
    return dict(
        **chart,
        first_open_sha256=sha256(raw).hexdigest(),
        calibration=dict(direct=b / a, chi=chi, three_exchanges=gain),
        sign_rates_1e9=line,
        columns=data["columns"],
        unit=UNIT,
        rows=[
            "available",
            "colour",
            "immediate_other",
            "via_colour",
            "via_rest",
            "changed",
            "plus",
            "minus",
            "i",
            "minus_i",
            "pi_over_3",
        ],
        reports=np.rint(UNIT * np.array(reports)).astype(int).tolist(),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
