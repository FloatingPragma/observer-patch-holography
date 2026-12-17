"""Crossed and local causal diamonds. No conversion from clock marks to proper time."""

import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations
from math import factorial, isqrt

import numpy as np

from .count import CAP, HERE, NAME, PAIRS, assess, stream

SHA = "06a537fe8c2ed05a92c90417b8cdbc5e5e9365b9aefab6f642763349b3cf2a76"
Q = (1, 8, 128, 6400)
PIVOT = F(7, 10**11)
E = F(1, 20)
S = 10**10
OUTPUT = HERE / "predictions.json"


def roots(x):
    """Outward-rounded square root endpoints."""
    x = F(x)
    n = isqrt(x.numerator * S**2 // x.denominator)
    return F(n, S), F(n + 1, S)


def volume_bounds(x, l):
    """Envelopes on W and U in the README for every 0 <= c <= PIVOT."""
    xm, xp = x * (1 - E), x * (1 + E)
    lm, lp = l * (1 - E), l * (1 + E)
    fx, fl = (roots(2 * PIVOT * z)[1] for z in (xp, lp))
    assert fx < 1 and fl < 1
    wlo = (roots(xm)[0] - roots(lp)[1] / (1 - fl)) * (1 - fl) / (1 + fl)
    whi = roots(xp)[1] / (1 - fx) - roots(lm)[0]
    ulo = roots(roots(lm)[0])[0] * (1 - fl) / (1 + fl)
    uhi = roots(roots(lp)[1])[1] / (1 - fl)
    assert 0 < wlo < whi and 0 < ulo < uhi
    return wlo, whi, ulo, uhi


def Kbounds(x, l):
    """Direct bounds on the unscaled K from the pair proxy."""
    low = roots(x * (1 - E))[0] - roots(l * (1 + E))[1]
    high = roots(x * (1 + E))[1] - roots(l * (1 - E))[0]
    assert high > low > 0
    return low / roots(roots(l * (1 + E))[1])[1], high / roots(roots(l * (1 - E))[0])[0]


def first_three(points):
    """Reject the small branch, then bound X(6400)-L(6400) on the large branch."""
    a, b, r = [volume_bounds(x, l) for x, l in points]
    assert a[3] < b[2] and b[3] < r[2]
    slope_min = (b[0] - a[1]) / (b[3] - a[2])
    slope_max = r[1] / r[2]
    assert slope_min > slope_max
    # Without the first mark, the middle two give a positive-curvature fit.
    assert b[0] / b[3] > slope_max
    x, l = points[2]
    assert x - l > points[1][0]
    # exp(11) > 1/(2 c L128), checked without transcendental arithmetic.
    e11 = sum(F(11**k, factorial(k)) for k in range(26))
    assert e11 * 2 * PIVOT * l * (1 - E) > 1
    max_extra = x * (1 + E) + F(15, 4) / PIVOT
    return slope_min, slope_max, max_extra


def populations():
    with np.load(NAME, allow_pickle=False) as f:
        h = f["totals"]
    assert sha256(h.astype("<i8").tobytes()).hexdigest() == SHA
    assert h.shape == (len(PAIRS), CAP + 1) and h.min() >= 0
    # Bound all integer sums even on a hypothetical all-zero lag matrix.
    assert 152773440 * (CAP + 1) ** 2 < 2**63
    p = h.cumsum(axis=1).cumsum(axis=1)
    return h, p, p.cumsum(axis=1) - p


def forecast():
    assert __debug__
    _, d, info = stream.inputs()
    h, p, s = populations()
    rows = []
    for i, j in permutations(range(7), 2):
        if (i < 4) == (j < 4):
            continue
        a, b = stream.PANEL[i], stream.PANEL[j]
        x, y = PAIRS.index(tuple(sorted((i, j)))), PAIRS.index((i, i))
        delay = int(d[i, j])
        assert delay == np.flatnonzero(h[x])[0]
        assert delay + Q[-1] <= min(CAP, info[a]["productive_ticks"])
        points = [(int(p[x, delay + q]), int(p[y, q])) for q in Q]
        pairs = [(int(s[x, delay + q]), int(s[y, q])) for q in Q]
        lo, hi, extra = first_three(points[:3])
        # The unused crossed count is only opened after applying the local reference.
        held_upper = (1 + E) * points[3][1] + extra
        held_lower = (1 - E) * points[3][0]
        assert held_lower > held_upper
        pair_upper = Kbounds(*pairs[1])[1]
        pair_lower = Kbounds(*pairs[2])[0]
        assert pair_upper < pair_lower
        rows.append(
            {
                "receiver": int(a),
                "remote": int(b),
                "first_delivery": delay,
                "point_cross_local": points,
                "pair_cross_local": pairs,
                "small_c_slope_lower_milli": int(lo * 1000),
                "small_c_slope_upper_milli": int(hi * 1000) + 1,
                "held_cross_max_ceiling": int(held_upper) + 1,
                "observed_cross_min_floor": int(held_lower),
                "pairs_K8_max_ceiling": int(pair_upper) + 1,
                "pairs_K128_min_floor": int(pair_lower),
            }
        )
    assert len(rows) == 24
    return {
        "release": "20261216-recorded-seam-v5",
        "job": "20261216-v5-r13952-02",
        "manifest_sha256": stream.PIN,
        "joined_sha256": assess.HASH,
        "delay_totals_matrix_sha256": SHA,
        "post_delivery_local_indices": list(Q),
        "relative_volume_error": str(E),
        "curvature_gain_split": str(PIVOT),
        "scope": "Dependency diamonds. Four-volume comparison and inertial receiver are hypotheses. Durations free.",
        "directions": rows,
    }


if __name__ == "__main__":
    out = json.dumps(forecast(), indent=2) + "\n"
    assert out == OUTPUT.read_text()
    print("All 24 forecasts checked")
