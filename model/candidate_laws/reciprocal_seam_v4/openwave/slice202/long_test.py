"""Independent fixed-point propagation with enclosed coefficients and exact moments."""

from itertools import permutations, product
import json

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from model.candidate_laws.reciprocal_seam_v4.openwave.slice202 import long
from model.candidate_laws.reciprocal_seam_v4.runner import check

iv = MPIntervalContext()
iv.dps = 40
K = 2**60
WORDS = list(permutations((0, 4, 5)))


def integer(x):
    n = int((K * x + (0.5 if x > 0 else -0.5)).mid)
    assert abs(n - K * x) < 1
    return n


def propagate(c, write, first, reference, horizon):
    init = (5, 4, 0) if c else (4, 5, 0)

    def price(w):
        f = write + 3 * ((w[1] == 5) - (init[1] == 5))
        e = reference + 3 * (w[2] == 5)
        return iv.mpf(f * f + e * e) / 108

    turns = []
    for j in (1, 2) if first else (2, 1):
        rows = []
        for w in WORDS:
            z = list(w)
            z[0], z[j] = z[j], z[0]
            q = tuple(z)
            g = iv.pi / 4
            d = (price(q) - price(w)) / 2
            freq = iv.sqrt(g * g + d * d)
            t = iv.sin(freq) / freq
            phi = g + (price(q) + price(w)) / 2
            a = iv.mpc(iv.cos(phi), -iv.sin(phi))
            b = a * iv.mpc(iv.cos(freq), d * t)
            e = a * iv.mpc(0, g * t)
            rows.append(
                (
                    WORDS.index(q),
                    integer(b.real),
                    integer(b.imag),
                    integer(e.real),
                    integer(e.imag),
                )
            )
        turns.append(rows)
    v = [(K * int(w == init), 0) for w in WORDS]
    lower = [i for i, w in enumerate(WORDS) if w[2] == 5]
    series = []
    for n in range(horizon):
        out = []
        for (x, y), (i, a, b, e, f) in zip(v, turns[n % 2], strict=True):
            z, h = v[i]
            out.append(
                (
                    (a * x - b * y + e * z - f * h) // K,
                    (a * y + b * x + e * h + f * z) // K,
                )
            )
        v = out
        if n % 2:
            series.append(sum(v[i][0] ** 2 + v[i][1] ** 2 for i in lower))
    return series


def covariance(v, lag):
    m = len(v) - lag
    x, y = v[:-lag], v[lag:]
    return (m * sum(a * b for a, b in zip(x, y, strict=True)) - sum(x) * sum(y)) / (
        m * m * K**4
    )


def test_all_openings():
    assert 32 * long.ENDS[-1] / K < 4e-13
    for c, initial, first, ref in product((-3, 0), (-3, 0), (True, False), (0, -1)):
        args = (c, c - initial, first, ref)
        exact = propagate(*args, long.ENDS[-1])
        series = long.history(*args)
        np.testing.assert_allclose(
            series[2::2, 2], [p / K**2 for p in exact], rtol=0, atol=2e-11
        )
        for bank in long.ranges(series):
            p = exact[bank["first"] // 2 - 1 : bank["last"] // 2]
            d, e = covariance(p, 1), covariance(p, 4)
            assert d < -0.0051 if c else d > 0.0113
            assert e < -0.012
            assert abs(bank["marked_lag2"][2]) < 0.000024
            assert abs(bank["marked_lag8"][2]) < 0.000001
            assert long.classification(d, e) == -c
            assert long.classification(0, 0) is None


def test_archive():
    data = long.read(long.HERE / "follow_arrival.json")
    check(data, json.loads((long.HERE / "long.json").read_bytes()))
    assert len(data["examples"]) == 19
    assert len(data["panels"]) == 12
