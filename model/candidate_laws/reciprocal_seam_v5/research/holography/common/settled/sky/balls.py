"""Equal-volume measurements. Geometry uses angular probes, the comparison
uses polarization returns. The receiver first sees the arm, then two bits
only on the resolved arm. The selection of reference bank stays private."""

import json
from math import asin, cos, log, pi, sin, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import entropy

from . import sky

LN = log(2)
SEED = 202612171212
N = 1 << 25
REF = 0.75
WORDS = ("0101001", "01", "0001011")


def cap(c):
    return c - sin(c) * cos(c)


def volume(q, c):
    return 2 * pi * q**1.5 * cap(c)


def weight(c):
    return sin(c) ** 2 - 1.5 * cos(c) / sin(c) * cap(c)


def matched(r):
    return 0.5 * (cap(asin(REF)) / cap(asin(r))) ** (2 / 3)


def angular(q, r, axis):
    # Directly sample the native four-rail analyzer from two complementary
    # transverse launches and polar illumination of contrast r.
    det = sky.effects(True, axis)
    source = np.zeros((3, 3))
    for k, (setting, plus) in enumerate((("Z", (1 + r) / 2), (axis, 1), (axis, 0))):
        for sign, w in ((1, plus), (-1, 1 - plus)):
            u = sky.prepare(setting, sign)[2:4]
            source[k, :2] += q * w * np.array([np.vdot(u, m @ u).real for m in det])
        source[k, 2] = 1 - q
    assert abs(source.sum(axis=1) - 1).max() < 1e-12
    return np.maximum(source, 0) / source.sum(axis=1)[:, None]


def info(counts):
    mid, plus, minus = counts / counts.sum(axis=1)[:, None]
    return sum((plus - minus) ** 2 / (4 * mid))


def echo(word):
    # Direct pulse evolution on the same World sector. Near link B-A,
    # then D-B. Mirror on C-728, then 728-776.
    u = sky.product(tuple(1 - int(ch) for ch in word))
    # Exchange sign test by the symmetric/antisymmetric detector at B,A
    state = u[:, 2]
    setting, plus, minus = sky.analysis(1, "X")
    observed = abs(sky.product(setting) @ state) ** 2
    r = observed[0] + sum(observed[plus]) - sum(observed[minus])
    # Both mirror paths in the return experiment.
    pair = tuple(e for ch in word for e in (1 - int(ch), 3 + int(ch)))
    back = tuple(e for k in reversed(pair) for e in (k,) * 3)
    route = sky.product(sky.ROUTE)
    first = sky.product(pair)
    second = route @ sky.product((1, 1, 3, 3) + back)
    answers = abs((second @ first)[:2, 2:4]) ** 2
    marked = (abs(second) ** 2 @ abs(first) ** 2)[:2, 2:4]
    assert abs(answers - r**2 * sky.EYE).max() < 2e-12
    # On a BD primary use ROUTE alone, bypassing the echo on the earlier flag.
    assert abs(route[:2, :2]).max() < 1e-12
    return float(r), float(answers[0, 0]), float(marked[0, 0])


def polar(q, word, rng):
    r, hit, marked = echo(word)
    assert 0 < q < 1
    data = {}
    for axis in sky.AXES:
        p = angular(q, r, axis)
        draws = rng.multinomial(N, p)
        assert abs(draws / N - p).max() < 0.0008
        data[axis] = {"counts": draws.tolist(), "information": float(info(draws))}
    plus, minus, _ = data["Z"]["counts"][0]
    contrast = (plus - minus) / (plus + minus)
    factor = sqrt(data["X"]["information"] * data["Y"]["information"])
    coeff = contrast**2 * factor
    # For each fresh experiment use the primary and the frozen reference.
    # Endpoints in either group are fair, conditionally on the group.
    success = q * hit
    a0 = 0.5 * REF**2
    tag = (1 + success - a0) / 2
    counts = rng.binomial(N, success)
    outside = rng.binomial(N, tag)
    letters = rng.multinomial(N - outside, np.ones(4) / 4)
    local = [outside, *map(int, letters)]
    assert abs(counts / N - success) < 0.0008 and abs(outside / N - tag) < 0.0008
    assert abs(coeff - counts / N) < 0.003
    c = asin(r)
    return {
        "word": word,
        "radius": r,
        "q": q,
        "volume": volume(q, c),
        "area": 4 * pi * q * r**2,
        "observed_area": 4 * pi * coeff,
        "observed_volume": volume(factor, asin(contrast)),
        "angular": data,
        "echo_per_exterior": hit,
        "marked": marked,
        "return_count": counts,
        "return_forecast": coeff,
        "balanced_records": local,
        "outside_rate": tag,
        "S_observed": entropy(local),
        "S": entropy([tag, 1 - tag]) + (1 - tag) * 2 * LN,
        "C": tag * 2 * LN,
        "sum_deficit": LN - entropy([tag, 1 - tag]),
    }


def slope(r):
    c = asin(r)
    q = 0.5
    a = sqrt(q)
    V = volume(q, c)

    def area(t):
        cc = brentq(lambda x: volume(q - t, x) - V, 0, pi / 2, xtol=2e-15)
        return 4 * pi * (q - t) * sin(cc) ** 2

    step = 0.00001
    slope = (area(step) - area(-step)) / (2 * step)
    expected = -4 * pi * weight(c)
    assert abs(slope - expected) < 1e-8
    kernel = quad(
        lambda y: 4 * pi * a**4 * (cos(y) - cos(c)) / sin(c) * sin(y) ** 2, 0, c
    )[0]
    assert abs(kernel - 4 * pi * a**4 * weight(c) / 3) < 2e-14
    x0 = q * r * r
    # A fixed unbalanced exterior flag, and the same detector with the
    # private bank exposed. Both retain the selector entropy where visible.
    raw = log((1 - x0) / x0)
    return {
        "r": r,
        "area_slope": slope,
        "entropy_slope": LN * weight(c),
        "W_integral": kernel,
        "single_flag_residual": -raw * weight(c),
        "bank_exposed_residual": -raw * weight(c) / 2,
    }


def run():
    rng = np.random.default_rng(SEED)
    radii = [echo(w)[0] for w in WORDS]
    assert np.allclose(radii, [19 / 32, 3 / 4, 7 / 8])
    rows = [polar(matched(r), word, rng) for r, word in zip(radii, WORDS, strict=True)]
    assert np.ptp([d["volume"] for d in rows]) < 1e-12
    assert np.all(np.diff([d["area"] for d in rows]) < 0)
    return {
        "source": sky.registration()["manifest"],
        "trials": N,
        "seed": SEED,
        "trials_by_radius": rows,
        "fair_tangents": [slope(r) for r in radii],
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
