"""Continuous lapse bounds for the lower on the repeated Level 4 interior."""

import json
from pathlib import Path

import numpy as np
from mpmath import mp
from mpmath.ctx_iv import MPIntervalContext

from . import timelike_probe as probe

iv = MPIntervalContext()
iv.dps = 30
Q = iv.mpf
SQ = iv.sqrt
RAW = json.loads((Path(__file__).parent.parent / "row_30/waves.json").read_bytes())
EPS = Q("1e-9") * Q([-1, 1])


def setup(row, speed2_inv=4):
    # At n=2 the three terminal returns give cos²(2δ).
    two = sum(Q(str(v)) + EPS for v in row["records"][0]["returns"][1])
    d = 1 - SQ((1 + SQ((5 * two - 1) / 2)) / 2)
    p = Q(str(row["transfer"])) + EPS
    ell = 2 * speed2_inv * p**2 - 2 * p * (1 - d)
    discr = ell**2 - 4 * (speed2_inv - 1) * p**2 * d * (2 - d)
    assert ell > 0 and discr > 0
    q0 = 2 * d * (2 - d) / (ell + SQ(discr))
    return d, p, q0, (ell + SQ(discr)) / (2 * p * (2 - d))


def arc(q):
    # asin(sqrt(q/2))/sqrt(q/2). Series coefficients decrease.
    x = q / 2
    assert 0 < x < Q(".01")
    return 1 + x / 6 + 3 * x**2 / 40 + 5 * x**3 / 112 + Q([0, 1]) * x**4 / (1 - x)


def sinc(t):
    # sinc(sqrt(t)), alternating remainder
    assert 0 < t < Q(".03")
    return 1 - t / 6 + t**2 / 120 - t**3 / 5040 + Q([0, 1]) * t**4 / 362880


def band(n, d, p, q0, ratio0, scale=1):
    w = 2 * (d + p * q0) * arc(d + p * q0) ** 2
    h = 1 + scale * (1 - n**2)
    x = w / n**2
    factor = (1 + ratio0) * arc(d + p * q0) ** 2
    u = factor * (sinc(x / 4) ** 2 - sinc(w / 4) ** 2)
    r = 1 + ((n**2 - 1) * (scale - ratio0) + u) / h
    q = r * h * q0 / n**2
    ratio = arc(q) / arc(q0)
    e = (SQ(r) * ratio) ** 3 - 1
    t = SQ(r) * sinc(x) / sinc(w) * SQ((2 - q0) / (2 - q)) * ratio**2 - 1
    # Logarithmic derivatives of the angular and time weights.
    phase = arc(q) / SQ(1 - q / 2)
    h0 = factor * sinc(x) / (r * h * arc(q) * SQ(1 - q / 2))
    j = (1 - x * sinc(x / 4) ** 2 / 2) / sinc(x)
    u = (1 - q) * phase
    dh = h0 * (-1 - j + h0 * (1 + u))
    du = h0 * (phase**2 - u)
    dj = 1 / sinc(x) ** 2 - j
    m = 3 * (1 - h0)
    y = 2 * (1 - h0) + h0 * u - j
    second = 3 * ((h0 - 1) * (h0 - 2) + h0 * (j - 1) + h0**2 * (1 - u))
    m2 = h * SQ(h) * (1 + e) * second / n**2
    y2 = SQ(h) * (1 + t) * (y * y - y + (u - 2) * dh + h0 * du - dj) / n**2
    return e, t, m, y, m2, y2


C = (SQ(Q(2)) - 2, SQ(Q(2)) - 1)
# Order is angle and time in ppm, then coefficients of (mean time − 1).
LIMITS = [
    ((-22, 69), (-15, 43), ("-1.24252524", "-4.24127431")),
    ((-192, 617), (-129, 387), ("-1.24160333", "-4.23034136")),
]


def coefficients(params):
    _, _, m, y, *_ = band(Q(1), *params)
    assert y < 0
    return [(3 - c * m) / y for c in C]


def angular_bound(residual):
    # Twice the integral Taylor remainder divided by (N-1)².
    total, low = Q(0), Q(100)
    for i in range(128):
        low = min(low, residual[127 - i].a, residual[128 + i].a)
        total += (255 - 2 * i) * low
    return total / 128**2


def test_whole_band():
    assert [r["f"] for r in RAW["charged"]] == [-1, 0]
    assert RAW["probability_sensitivity"] == 1e-9
    assert (
        RAW["manifest_sha256"]
        == "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6"
    )
    for row, (angle, time, slopes) in zip(RAW["charged"], LIMITS, strict=True):
        params = setup(row)
        beta = coefficients(params)
        ref_slope = ("-2.99959718", "-2.99636324")[row["f"] + 1]
        assert abs(band(Q(1), *params)[2] - Q(ref_slope)) < Q("1e-7")
        for b, ref in zip(beta, slopes, strict=True):
            assert abs(b - Q(ref)) < Q("4e-7")
        faster = (*setup(row, 3), Q(".5"))
        slope = band(Q(1), *params)[2]
        gamma, ratio = 3 / slope, band(Q(1), *faster)[2] / slope
        ref_ratio = (".49980979", ".49826608")[row["f"] + 1]
        assert abs(ratio - Q(ref_ratio)) < Q("4e-8")
        lower, upper = [], []
        for i in range(256):
            n = (Q([i, i + 1]) + 1152) / 1280
            e, t, m, _, m2, y2 = band(n, *params)
            assert -5 < m < 0
            assert angle[0] < 10**6 * e < angle[1]
            assert time[0] < 10**6 * t < time[1]
            assert C[0] * m2 + beta[0] * y2 - 6 * n < Q("-2.8")
            assert C[1] * m2 + beta[1] * y2 - 6 * n > Q(".44")
            _, _, fast_m, _, s2, _ = band(n, *faster)
            assert -5 < fast_m < 0
            lower.append(6 * n - (gamma + Q("7.5") * ratio) * m2 + Q("7.5") * s2)
            upper.append((gamma + 9 * ratio) * m2 - 9 * s2 - 6 * n)
        assert angular_bound(lower) > Q(".04")
        assert angular_bound(upper) > Q(".16")


def test_third_launch():
    # Direct only on the guide. Derive the setting from the count-four returns.
    links = probe.waves.wiring(False)
    for row in RAW["charged"]:
        s, ix, _ = probe.waves.short.alternating(links, row["f"], probe.waves.PATH)
        c2 = np.sqrt((5 * sum(row["records"][0]["returns"][1]) - 1) / 2)
        d = 1 - np.sqrt((1 + c2) / 2)
        p = row["transfer"]
        roots = np.roots([2 * p**2, 2 * p * (1 - d) - 6 * p**2, d * (2 - d)])
        k = np.arccos(1 - min(roots))
        for sign in (-1, 1):
            trial = probe.trial(s, ix, sign * k)
            x, y = np.array(trial["fringe"]) * 5 - 1
            assert abs(np.arctan2(y, x) - sign * k) < 1e-12
            a, b = trial["hits"]
            assert abs(5 * (b[1] - a[1]) - sign / np.sqrt(3)) < 1e-11


def test_gap_and_offset():
    # Independent evaluation on the positive branch with a new local gap or a
    # constant offset inside N(ω+b). Calibration at the rim stays fixed.
    for row in RAW["charged"]:
        params = setup(row)
        d, p, q0, _ = params
        w0 = SQ(2 * (d + p * q0)) * arc(d + p * q0)
        delta = SQ(2 * d) * arc(d)
        k0 = SQ(2 * q0) * arc(q0)
        for n, drift, offset, shift in [
            (Q(1), Q(".001"), 0, 0),
            (Q(".99"), 0, Q(".01"), 0),
            (Q("1.1"), 0, 0, iv.pi),
        ]:
            w = (w0 + offset * delta) / n - offset * delta
            q = (iv.cos((1 + drift) * delta) - iv.cos(w)) / p
            f = n * (SQ(2 * q) * arc(q) + shift) / (k0 + shift)
            g = f**2 * iv.sin(w) / (2 * p * SQ(q * (2 - q)))
            lo, hi = [
                1 + b * (g - 1) + c * (f**3 - 1)
                for b, c in zip(coefficients(params), C, strict=True)
            ]
            if drift:
                assert lo - n**3 > Q(".0028")
            elif offset:
                assert hi - n**3 < Q("-.0004")
            else:
                assert hi - n**3 < Q("-1.65")
    low, high = map(setup, RAW["charged"])
    assert low[0] + low[1] * low[2] < high[0]


def test_against_direct_inverse():
    # Independent numerical checks of both curvatures without the series.
    z = mp.clone()
    z.dps = 45
    for row in RAW["charged"]:
        d, p, q0, _ = params = setup(row)
        d, p, q0 = [z.mpf(float(v.mid)) for v in (d, p, q0)]
        w0 = z.acos(1 - d - p * q0)
        k0 = z.acos(1 - q0)

        def raw(n):
            w = w0 / n
            k = z.acos(1 - (1 - d - z.cos(w)) / p)
            f = n * k / k0
            return f**3, f**2 * z.sin(w) / (2 * p * z.sin(k))

        for s in (".9", "1", "1.1"):
            n = z.mpf(s)
            m2, y2 = band(Q(s), *params)[-2:]
            for i, enclosure in enumerate((m2, y2)):
                numeric = z.diff(lambda r: raw(r)[i], n, 2)
                assert abs(float(numeric) - float(enclosure.mid)) < 1e-7
        # Uncorrected geodesic upper envelope fails pointwise.
        n = Q(".99945") if row["f"] == -1 else Q(".99464")
        e, t, *_ = band(n, *params)
        h = SQ(2 - n**2)
        a, b = h * (1 + t), h**3 * (1 + e)
        assert 4 - 3 * a + C[1] * (b - 3 * a + 2) < n**3


def test_synthetic_volume():
    # Numerical illustration only, with direct inversion of cos ω(k).
    x, weight = np.polynomial.legendre.leggauss(64)
    x = (1 + x) / 2
    weight *= 3 * x**2 / 2
    n = 1 + 0.4 * x**2 * (1 - x**2)
    assert abs(weight @ n**3 - 1.222815) < 5e-7
    endpoints = [(1.212672, 1.231949), (1.212556, 1.231591)]
    for row, target in zip(RAW["charged"], endpoints, strict=True):
        params = setup(row)
        d, p, q0, _ = [float(v.mid) for v in params]
        k0 = np.arccos(1 - q0)
        w = np.arccos(1 - d - p * q0) / n
        k = np.arccos(1 - (1 - d - np.cos(w)) / p)
        f = n * k / k0
        a = weight @ (f**2 * np.sin(w) / (2 * p * np.sin(k)))
        b = weight @ f**3
        for beta, c, result in zip(coefficients(params), C, target, strict=True):
            bound = 1 + float(beta.mid) * (a - 1) + float(c.mid) * (b - 1)
            assert abs(result - bound) < 5e-7
        faster = (*setup(row, 3), Q(".5"))
        q1 = float(faster[2].mid)
        w1 = np.arccos(1 - d - p * q1) / n
        k1 = np.arccos(1 - (1 - d - np.cos(w1)) / p)
        fast = weight @ (n * k1 / np.arccos(1 - q1)) ** 3
        slope = float(band(Q(1), *params)[2].mid)
        ratio = float(band(Q(1), *faster)[2].mid) / slope
        gap = ratio * (b - 1) - (fast - 1)
        results = 1 + 3 * (b - 1) / slope + np.array([7.5, 9]) * gap
        expected = [(1.222442, 1.225993), (1.222123, 1.225618)][row["f"] + 1]
        np.testing.assert_allclose(results, expected, rtol=0, atol=5e-7)
