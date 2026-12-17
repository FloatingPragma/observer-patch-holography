"""BD flip counts predict held XY-equator measurements on independent copies."""

import json
from math import asin, ceil, exp, log, sqrt

import numpy as np
from mpmath.ctx_iv import MPIntervalContext
from scipy.optimize import brentq
from scipy.stats import entropy

from ..sky import balls, sky
from ..skyboost import filters
from ..skysource import boosted
from . import views as v

SEED = 202612171303
ARMS = 1 << 30
SIGNS = 1 << 29
PAIR = 1 << 28
R = 0.75
STEP = 1 / 64
VOLUME = balls.volume(0.5, asin(R))
IV = MPIntervalContext()
IV.dps = 26
F = list(filters.survey(True))[7]
# One XY shutter cannot reach the required contrast at the larger aperture.
BROAD = list(filters.survey(False))[7]
DEEP = filters.Filter(BROAD.code * 2, 6, (4, 4, 0), BROAD.denominator**2)
assert F.b == (1, 1, 0)


def radius(q):
    return float(np.sin(brentq(lambda c: balls.volume(q, c) - VOLUME, 0.7, 1.0)))


def expected(q):
    return q * radius(q) ** 2


def prediction(hits):
    q = 1 - 2 * hits / ARMS
    e = 2 * sqrt(24 / (2 * ARMS))
    # qR² increases with q at fixed calibrated volume.
    return [expected(q - e) - 1e-10, expected(q), expected(q + e) + 1e-10]


def pair(q, r, rng):
    u = np.array([0.0, 0.0, r])
    mu = float(boosted.reciprocal(F))
    n = ceil(PAIR / mu)
    exposed = []
    for sign in (1, -1):
        p = boosted.observe(F, q, u, sign * u)[1]
        assert p[1] / mu < 0.5
        exposed.append(rng.multinomial(n, np.r_[p, 1 - p.sum()]).tolist())
    data = rng.multinomial(n, boosted.receiver(F, q, u))
    b = (exposed[1][1] - exposed[0][1]) / (n * mu)
    e = 2 * (sqrt(24 / (n * mu)) + 16 / (n * mu))
    return {
        "offered_each": n,
        "gain": mu,
        "two_orders_and_losses": exposed,
        "receiver": data.tolist(),
        "report_entropy": float(entropy(data[1:])),
        "minus_W": [b - e, b, b + e],
    }


def take(q, r, rng):
    setup = v.banks(F, DEEP, r)
    result = []
    for i in range(3):
        for sign in (1, -1):
            u, p, h = v.expose(setup, i, sign)
            prob = h * q / v.b.Q
            assert min(prob) > exp(-12) and max(prob) < 1
            result.append(
                {
                    "positive": rng.binomial(SIGNS, (1 + u) / 2).tolist(),
                    "losses": rng.negative_binomial(SIGNS, p * q / v.b.Q, 3).tolist(),
                    "returns": [v.arrival(t, rng, SIGNS) for t in prob],
                }
            )
    return {"ac": int(rng.binomial(ARMS, q)), "banks": result}


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def equator(counts, uncertain):
    # No radius, programmed incidence or source counts enter this survey.
    def box(value, err):
        tol = err + 1e-12 if uncertain else 0
        return IV.mpf([value - tol, value + tol])

    q = box(counts["ac"] / ARMS, sqrt(24 / (2 * ARMS)))
    spatial = []
    clock = []
    for row in counts["banks"]:
        spatial.append(
            [box(2 * k / SIGNS - 1, sqrt(48 / SIGNS)) for k in row["positive"]]
        )
        a, b = row["returns"]
        # Each log rate is <= 12. tanh is 1-Lipschitz.
        clock.append(box(float(np.tanh((b[0] - a[0]) / (2 * SIGNS))), 0.00105))
    x, y, z = [
        [(a - b) / 2 for a, b in zip(spatial[i], spatial[i + 1], strict=True)]
        for i in (0, 2, 4)
    ]
    tx, ty, tz = [(clock[i] - clock[i + 1]) / 2 for i in (0, 2, 4)]
    n = 1 - dot(z, z)
    assert n.a > 0

    def g(a, b, t, s):
        return dot(a, b) + dot(z, a) * dot(z, b) / n - n * t * s / (1 - tz**2) ** 2

    return q * IV.sqrt(g(x, x, tx, tx) * g(y, y, ty, ty) - g(x, y, tx, ty) ** 2)


def extract(counts):
    estimate = float(equator(counts, False).mid)
    region = equator(counts, True)
    return [float(region.a) - 1e-10, estimate, float(region.b) + 1e-10]


def run():
    reg = sky.registration()
    rng = np.random.default_rng(SEED)
    rows = []
    for sign in (-1, 1):
        p = 0.5 + sign * STEP
        active = int(rng.binomial(ARMS, p))
        hits = int(rng.binomial(active, 0.5))
        forecast = prediction(hits)
        q = 1 - p
        r = radius(q)
        direct = take(q, r, rng)
        source = pair(q, r, rng)
        control = take(q, R, rng)
        rows.append(
            {
                "p": p,
                "controller_R": r,
                "bd": active,
                "changed": hits,
                "predicted": forecast,
                "survey": extract(direct),
                "exchange": source["minus_W"],
                "at_fixed_R": extract(control),
                "signs": direct,
                "control": control,
                "pair": source,
            }
        )
    differences = {}
    for key in ("predicted", "survey", "exchange", "at_fixed_R"):
        hi = rows[1][key]
        lo = rows[0][key]
        differences[key] = [
            (x - y) / (2 * STEP) for x, y in zip(hi, lo[::-1], strict=True)
        ]
    differences["entropy_over_ln2"] = (
        rows[1]["pair"]["report_entropy"] - rows[0]["pair"]["report_entropy"]
    ) / (2 * STEP * log(2))
    return {
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "seed": SEED,
        "arms": ARMS,
        "signs": SIGNS,
        "infinitesimal": -balls.weight(asin(R)),
        "finite_slopes": differences,
        "settings": rows,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
