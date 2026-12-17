"""Three distinct rims in one prepared geometry, with no assumed lapse in the decoder."""

import json
from math import ceil, exp, sqrt
from pathlib import Path

import numpy as np
from mpmath.ctx_iv import MPIntervalContext

from ..sky import sky
from ..skysource import boosted
from . import held
from . import views as v

HERE = Path(__file__).parent
RIMS = (47 / 64, 48 / 64, 49 / 64)
DEPTHS = (5 / 8, 3 / 4, 7 / 8)
N = 1 << 36
GAIN = 1 << 34
Q = 0.5
SEED = 202612171307
IV = MPIntervalContext()
IV.dps = 26
W = 4 / 7
assert list(map(float, held.F.normal))[1:] == [W, W, 0.0]


def shutter(r, rng):
    # The clock controller receives only the three odd counts.
    u = r * np.eye(3)[2]
    mu = float(boosted.reciprocal(held.F))
    total = ceil(GAIN / (Q * mu))
    counts = []
    for pilot in (u, -u, 0 * u):
        p = boosted.observe(held.F, Q, u, pilot)[1]
        counts.append(int(rng.binomial(total, p[1] + p[2])))
    return {"odd": counts, "offered_each": total, "gain": mu}


def settings(counts):
    same, opposite, fair = counts["odd"]
    gap = (opposite - same) / 2
    return sqrt(gap / same), sqrt(gap / fair)


def measure(r, rng):
    control = shutter(r, rng)
    clocks = []
    signs = []
    for j, slope in enumerate(settings(control)):
        setup = v.banks(held.F, held.DEEP, r, clock_slope=slope)
        outputs = []
        for i in range(3):
            for sign in (1, -1):
                u, p, h = v.expose(setup, i, sign)
                if j == 0:
                    signs.append(
                        {
                            "positive": rng.binomial(N, (1 + u) / 2).tolist(),
                            "failed": rng.negative_binomial(N, p, 3).tolist(),
                        }
                    )
                assert min(h) > exp(-12) and max(h) < 1
                outputs.append([v.arrival(t, rng, N) for t in h])
        clocks.append(outputs)
    return {"pilot": control, "signs": signs, "returns": clocks}


def box(v, tol):
    return IV.mpf([v - tol - 1e-13, v + tol + 1e-13])


def parameters(raw, j, err):
    # Equatorial projection Z measures R. The tilt uses X and Y.
    # The normal is the exact ratio from the native ideal filter.
    z = [
        box(2 * p["positive"][2] / N - 1, err * sqrt(48 / N)) for p in raw["signs"][4:]
    ]
    x = ((z[0] - z[1]) / 2) ** 2
    t = []
    for pos, neg in raw["returns"][j][:4]:
        delta = (neg[0] - pos[0]) / (2 * N)
        t.append(box(float(np.tanh(delta)), err * 0.000093))
    s = (t[0] + t[2] - t[1] - t[3]) / (4 * W)
    d = x / s**2
    return x, d


def triple(z):
    return [float(z.a) - 1e-11, float(z.mid), float(z.b) + 1e-11]


def recover(raw, j):
    data = [parameters(entry, j, 1) for entry in raw]
    x1, x2, x3 = [x for x, _ in data]
    coeff = (x2 - x1) / (x3 - x1)
    out = []
    for y in DEPTHS:
        # Each depth lies strictly inside all three sampled angular intervals.
        for x, d in data:
            assert x.b < y < (x * (1 + 2 * W * W)).a and (x + d).a > y

        # Each quotient decreases in both x and d for x < y < x+d.
        # Evaluate the endpoints only, with positive interpolation weights.
        def span(x, d, level=y):
            low = d.b / (x.b + d.b - level) ** 2
            high = d.a / (x.a + d.a - level) ** 2
            return IV.mpf([low.a, high.b])

        a, b, c = [span(x, d) for x, d in data]
        # Preserve that the two weights sum to exactly one.
        anchor = a.mid
        diff = (1 - coeff) * (a - anchor) + coeff * (c - anchor) - (b - anchor)
        # The midpoint of an enclosure need not be the central estimate.
        p = [parameters(entry, j, 0) for entry in raw]
        l, m, r = [x for x, _ in p]
        a0, b0, c0 = [d / (x + d - y) ** 2 for x, d in p]
        point = (a0 - b0) + (m - l) / (r - l) * (c0 - a0)
        lo, _, hi = triple(diff)
        out.append([lo, float(point.mid), hi])
    return {
        "x": [triple(x) for x, _ in data],
        "t": [triple(x + d) for x, d in data],
        "outer_prediction_minus_middle": out,
    }


def run():
    reg = sky.registration()
    rng = np.random.default_rng(SEED)
    raw = [measure(r, rng) for r in RIMS]
    return {
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "n": N,
        "seed": SEED,
        "q": Q,
        "y": DEPTHS,
        "exchange_baseline": recover(raw, 0),
        "fair_baseline": recover(raw, 1),
        "counts": raw,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
