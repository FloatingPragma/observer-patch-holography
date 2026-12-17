"""Predict a gain-independent four-write comparison on two optical clocks."""

import itertools
import json
from hashlib import sha256
from math import exp, pi, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def ratio(t):
    a, b, c, d = t
    return (c - a) * (d - b) / ((b - a) * (d - c))


def ends(times, k):
    # A projective coordinate on the optical circle. The cross ratio is
    # increasing in marks 0 and 2 and decreasing in marks 1 and 3.
    if any(v[1] >= w[0] for v, w in itertools.pairwise(times)):
        raise ValueError("Four disjoint ordered dates are needed")
    vals = []
    for parity in (0, 1):
        t = [pair[(j + parity) % 2] for j, pair in enumerate(times)]
        vals.append(ratio([exp(k * s) for s in t] if k else t))
    return vals


def projective(d):
    """Recover a [0,1] chart from the first and last rows of positive chords."""
    n = len(d)
    if (
        n < 3
        or any(
            d[i][j] <= 0 or d[i][j] != d[j][i]
            for i in range(n)
            for j in range(i + 1, n)
        )
        or any(d[i][i] != 0 for i in range(n))
    ):
        raise ValueError("The chord list is degenerate")
    scale = [x + y for x, y in zip(d[0], d[-1], strict=True)]
    u = [x / l for x, l in zip(d[0], scale, strict=True)]
    if any(x >= y for x, y in itertools.pairwise(u)):
        raise ValueError("The proposed order fails")
    factors = [x / sqrt(d[0][-1]) for x in scale]
    error = max(
        abs(d[i][j] - factors[i] * factors[j] * (u[j] - u[i]))
        for i in range(n)
        for j in range(i + 1, n)
    )
    return u, factors, error


def test_return(a):
    """Test the independent terminal intensity as a squared current magnitude."""
    p = [a["probabilities"][n][0] for n in (3, 6, 9)]
    e = a["eps"]
    if min(p) <= e:
        raise ValueError("Unresolved return magnitude")
    A, B, C = p
    cross = [sqrt((A - e) / (B + e)), sqrt((A + e) / (B - e))]
    other = [((A - e) / (C + e)) ** 0.25, ((A + e) / (C - e)) ** 0.25]
    # Equality requires D = 1 + other. This lower bound holds even
    # if the common p3 can take a different allowed value in each factor.
    failure = (1 + other[0]) / cross[1]
    assert failure > 1.15 / 0.85
    return {
        "return_intensities": p,
        "intensity_error": e,
        "cross_ratio": cross,
        "other_chord_ratio": other,
        "ptolemy_factor_lower": failure,
        "minimum_relative_covariance_change": (failure - 1) / (failure + 1),
    }


def make():
    raw = (HERE / "rail_clock.json").read_bytes()
    d = json.loads(raw)
    control = (HERE / "rail_motion.json").read_bytes()
    ref = json.loads(control)
    assert ref["inputs"]["rail_clock.json"] == sha256(raw).hexdigest()
    visits = [0, 3, 6, 9]
    out = {}
    for name, panel in d["panels"].items():
        times = [panel["times"][i] for i in visits]
        cayley = ends(times, 0)
        modular = ends(times, 2 * pi)
        assert cayley[1] < modular[0]
        # The cross ratio itself and the four input covariances have different allowances.
        radius = (modular[0] - cayley[1]) / (modular[0] + cayley[1])
        out[name] = {
            "circle": cayley,
            "G_control": test_return(ref["panels"][name]),
            "interval": modular,
            "ratio_error_limit": radius,
            "covariance_error_limit": (sqrt(modular[0]) - sqrt(cayley[1]))
            / (sqrt(modular[0]) + sqrt(cayley[1])),
        }
    return {
        "source": d["source"],
        "return_sha256": sha256(control).hexdigest(),
        "return_risk_upper": ref["failure_upper"],
        "reference_sha256": sha256(raw).hexdigest(),
        "scope": "2a. Predictions for independent optical readings on G appointments. No optical cross ratio measured.",
        "visits": visits,
        "panels": out,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
