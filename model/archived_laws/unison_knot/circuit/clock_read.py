"""Read two angles from four probability brackets without a route or work input."""

from math import atan2, cos, pi, sqrt, sin
import json

import numpy as np
from ...unison_reply import packet, front
from . import clocks, compare, returning

ALPHA = 1 / sqrt(1 + ((1 + sqrt(5)) / 2) ** 2)
BETA = sqrt(1 - ALPHA**2)
R = (3 + sqrt(5)) / 2
UNIT = pi / 6


def angle(pair, v, eps):
    # Normalize the two probabilities to a rectangle containing cos and sin.
    x, y = (2 / (ALPHA * v)) * (np.asarray(pair) + [-eps, eps] - (ALPHA**2 + v * v) / 4)
    if y[0] <= 0 or x[1] < x[0] or y[1] < y[0]:
        raise ValueError("outside upper half circle")
    closest = min(abs(x)) if x[0] * x[1] > 0 else 0.0
    if closest**2 + y[0] ** 2 > 1 + 1e-10 or max(abs(x)) ** 2 + y[1] ** 2 < 1 - 1e-10:
        raise ValueError("wrong quadrature radius")
    phases = [atan2(b, a) for a in x for b in y]
    return [min(phases), max(phases)]


def decode(readings, eps):
    if np.shape(readings) != (4, 2) or not np.isfinite(readings).all():
        raise ValueError("four bracketed readings")
    theta = angle(readings[:2], BETA, eps)
    phi = angle(readings[2:], 1.0, eps)
    if theta[1] > pi / 2 or phi[0] < theta[1]:
        raise ValueError("unresolved branch")
    f = [(x - R * t) * 18 / 5 for x, t in zip(phi, theta[::-1], strict=True)]

    # All three cosine arguments lie between zero and pi.
    def p(t, x, y):
        a, b = ALPHA**2, BETA**2
        return (
            a * a + b * b + 1 + 2 * a * b * cos(t) + 2 * a * cos(x) + 2 * b * cos(y)
        ) / 4

    even = [
        p(t, x, x - u) for t, x, u in zip(theta[::-1], phi[::-1], theta, strict=True)
    ]

    # The detector at odd homes uses i times the doublet coordinate.
    def sine_range(lo, hi):
        return [
            min(sin(lo), sin(hi)),
            1.0 if lo <= pi / 2 <= hi else max(sin(lo), sin(hi)),
        ]

    c = sine_range(*phi)
    d = sine_range(phi[0] - theta[1], phi[1] - theta[0])
    a, b = ALPHA**2, BETA**2
    odd = [
        (a * a + b * b + 1 + 2 * a * b * cos(theta[i]) - 2 * a * c[i] - 2 * b * d[i])
        / 4
        for i in (1, 0)
    ]
    return dict(
        theta=theta,
        phi=phi,
        ticks=[x / UNIT for x in theta],
        level=f,
        even=even,
        odd=odd,
    )


def check_paths(arm, ref, setting):
    i, t, h = arm
    j, u, y = ref
    if i != j or set(t) != set(u):
        raise ValueError("load path")
    for key in t:
        if key != "view":
            compare.equal(t[key], u[key])
    compare.equal(h[0], y[0])
    compare.equal(np.flatnonzero(h[1]), [6, 12, 13, 17])
    expected = u["view"].copy()
    n = np.array([ALPHA, BETA, 0.0, 0.0, 0.0])
    b = np.array([BETA, -ALPHA, 0.0, 0.0, 0.0])
    v = b if setting < 2 else np.eye(5)[3]
    expected[1, [6, 13]] = (n + (1 if setting % 2 == 0 else -1j) * v) / sqrt(2)
    compare.equal(t["view"], expected)
    # The hand from 12 stays there, then crosses to 13 before any
    # second-write exposure. The hand from 0 has just been reset.
    w = front._words(i)
    compare.equal(w[0, 12], [30, 40, 50])
    compare.equal(w[1, 13], [68, 40, 40])
    compare.equal(t["lab"][1, 13, 0], 12)
    compare.equal(t["lab"][1, 12, 0], 13)
    compare.equal(t["lab"][1, 0, 0], 6)
    compare.equal(t["lab"][1, 6, 0], 0)
    compare.equal(w[1, 6], [12, 30, 40])


def brackets():
    archive = json.loads(clocks.BOOK.read_bytes())["cases"]
    ref = {
        key.split("-")[0]: arm for key, arm in returning.load() if key.endswith("-128")
    }
    data = {name: np.tile([0.0, 1.0], (2, 4, 1)) for name in ref}
    for key, arm in clocks.load():
        route, j, _ = key.split("-")
        check_paths(arm, ref[route], int(j))
        band = data[route][:, int(j)]
        mid = band.mean(axis=1)
        if not np.array_equal(archive[key]["probe"], mid):
            raise ValueError("bisection")
        band[[0, 1], (arm[2][1, [6, 13]] < 0).astype(int)] = mid
    for values in data.values():
        compare.equal(values[:, :, 1] - values[:, :, 0], 2**-18)
    return data


def contrast(long, short):
    return [long[0] - short[1], long[1] - short[0]]


def compare_reference(raw, eps, controls):
    readings = {route: [decode(b, eps) for b in x] for route, x in raw.items()}
    for route, (out, ref) in readings.items():
        # Only here introduce measured probabilities and prepared levels.
        route6 = controls[route]
        out["work"] = [1 / 12 - y / 6 for y in out["level"][::-1]]
        model = route6["from_earlier_meters"]
        lo, hi = out["work"]
        err = 3 * model["work_se"]
        out["work_overlap"] = bool(
            hi >= model["work"] - err and lo <= model["work"] + err
        )
        out["native_overlap"] = bool(
            out["even"][1] + eps >= route6["threshold"][0]
            and out["even"][0] - eps <= route6["threshold"][1]
        )
        for sensor, ticks, f in [(out, 1, int(route == "long")), (ref, 2, 0)]:
            sensor["timing_agrees"] = sensor["ticks"][0] <= ticks <= sensor["ticks"][1]
            sensor["field_agrees"] = sensor["level"][0] <= f <= sensor["level"][1]
    diff = {
        str(site): contrast(b["ticks"], a["ticks"])
        for site, a, b in zip((6, 13), readings["short"], readings["long"], strict=True)
    }
    return dict(routes=readings, extra_ticks=diff)


def report():
    raw = brackets()
    control = json.loads((returning.HERE / "return_read.json").read_text())
    if control["receipt"] != packet.digest(returning.BOOK):
        raise ValueError("reference receipts")
    return dict(
        receipt=packet.digest(clocks.BOOK),
        reference=control["receipt"],
        settlements=len(clocks.ARMS),
        order=[6, 13],
        brackets={name: x.tolist() for name, x in raw.items()},
        calibrated=compare_reference(raw, 0, control["routes"]),
        allowance=compare_reference(raw, 0.001, control["routes"]),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
