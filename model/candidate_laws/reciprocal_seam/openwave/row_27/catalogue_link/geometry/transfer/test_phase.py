"""Independent spectral calculation, exchange interference and held comparisons."""

from fractions import Fraction as Q
import json

import numpy as np
from numpy.polynomial.hermite import hermgauss

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.transfer import (
    read as p,
)


def receipt():
    return json.loads((p.HERE / "readings.json").read_text())


def test_receipt():
    assert p.run() == receipt()


def test_gate_probabilities_with_noise_and_all_exits():
    # Rebuild count zero for the receiver on face 1 using the two exchange
    # paths, direct Gaussian integration and both stationary preparations.
    _, start, edges, _, D, C = p.src.fixture()
    j = edges.index((665, 998))
    A = np.array(C, dtype=float)
    k, U = np.linalg.eigh(A.T @ A)
    sigma = np.sqrt(9 * ((A[j] @ U) ** 2 / np.sqrt(k * (1 - k / 36))).sum())
    t, w = hermgauss(16)
    _, rows = p.src.static(start, edges, D)
    raw = p.src.lead.m.t.Q
    g0 = np.linalg.lstsq(
        np.array(D, float), [raw[start[i]] for i in sorted(start)], rcond=None
    )[0][j]
    for arm, mode in (("A", 4), ("B", 7)):
        shifts = [
            (float(abs(wt)), float(g[j])) for wt, g in rows if (wt > 0) == (mode == 4)
        ]
        shifts.append((float(1 - Q(27, 40) - p.src.LIVE[mode]), g0))
        shifts.extend(
            (float(wt) / 2, g0 + sign * float(v[j]))
            for wt, v in p.src.pulse(C, mode)[2]
            for sign in (1, -1)
        )
        bank = next(z[3] for z in receipt()["probabilities"][arm] if z[:3] == [0, 1, 0])
        for i in range(4):
            prob = 0
            for weight, m in shifts:
                field = m + sigma * np.sqrt(2) * t
                a = np.exp(-1j * field**2 / 108)
                b = (1j**i) * np.exp(-1j * (field + 1) ** 2 / 108)
                hit, miss = abs(a - b) ** 2 / 4, abs(a + b) ** 2 / 4
                assert np.max(abs(hit + miss - 1)) < 1e-14
                prob += weight * hit @ w / np.sqrt(np.pi)
            assert abs(bank[i] / p.SCALE - prob) < 5.1e-11


def exact(k, other):
    def series(x):
        f = [Q(1), 1 - x / Q(9)]
        for _ in p.COUNTS[2:]:
            f.append((2 - x / Q(9)) * f[-1] - f[-2])
        return f

    w, y = series(k), series(other)
    h = {}
    for i in p.LAUNCH:
        for j in range(3):
            # Arbitrary separate launch and detection filters.
            for n in p.COUNTS:
                h[i, j, n] = sum(
                    ((w[n - a - b] + (2 if i == j else -1) * y[n - a - b]) / 3) * s * t
                    for a, s in enumerate([i + 1, 2 - i, -1])
                    for b, t in enumerate([j - 4, 3, j + 1])
                    if n >= a + b
                )
    return h


def test_altered_rates_and_held_direction_with_filters():
    for pair in ((4, 7), (Q(9, 2), 7), (7, 4), (5, 8)):
        h = exact(*pair)
        assert p.identify(h) == pair
        blind = {k: x for k, x in h.items() if k[:2] != (2, 0)}
        prediction = p.predict(blind, *p.identify(blind))
        assert all(prediction[n] == h[2, 0, n] for n in p.COUNTS[1:])
        h[2, 0, 3] += Q(1, 1000)
        assert p.identify(h) == pair
        assert h[2, 0, 3] - prediction[3] == Q(1, 1000)


def test_unfiltered_predictions():
    for arm, data in receipt()["probabilities"].items():
        h = {(i, j, n): p.read_pair([a, b])[0] for i, j, n, a, b in data}
        x = np.arange(8)

        # Closed-form impulse including the half-step time origin.
        def modes(k):
            u = np.arccos(1 - k / 18)
            return np.cos((x + 0.5) * u) / np.cos(u / 2)

        for (i, j, n), v in h.items():
            assert (
                abs(v - (modes(4)[n] + (2 if i == j else -1) * modes(7)[n]) / 3) < 1e-8
            )
        assert (
            max(
                abs(a - b)
                for n, a, b in receipt()["held_20_count_forecast_reading"][arm]
            )
            < 1e-6
        )


def test_precision_and_degenerate_response():
    e = Q(1, 10**8)
    upper = (1 + 9 * e) ** 2 / ((1 - 9 * e) * (1 - e))
    lower = (1 - 9 * e) ** 2 / ((1 + 9 * e) * (1 + e))
    assert max(upper - 1, 1 - lower) / 9 < 4 * e
    assert 3 * (1 + Q(16, 9)) / (Q(1, 9) - e) + (1 + Q(1, 3)) / (1 - e) < 77
    h = exact(4, 4)
    assert all(h[0, 2, i] == 0 for i in p.COUNTS)


def test_common_time_stretch():
    from mpmath import iv

    def first(k, alpha):
        theta = 2 * iv.atan2(iv.sqrt(k), iv.sqrt(36 - k))
        return (
            iv.cos((alpha + 0.5) * theta) / iv.cos(theta / 2),
            -theta * iv.sin((alpha + 0.5) * theta) / iv.cos(theta / 2),
        )

    alpha = iv.mpf(["0.9", "1.1"])
    slope = (first(4, alpha)[1] - first(7, alpha)[1]) / 3
    assert slope > iv.mpf("0.1")
    x = iv.mpf(1025) / 1024
    shift = (first(4, x)[0] - first(7, x)[0]) / 3 - iv.mpf(1) / 9
    assert iv.mpf("0.00012468") < shift < iv.mpf("0.00012469")
    g = receipt()["leading_ratio"]
    assert abs(g["A"] - g["B"]) < 1e-10
    # Allow a measurement error in addition to the printed rounding error.
    e = Q(1, 10**8)
    upper = (1 + 18 * e) ** 2 / ((1 - 18 * e) * (1 - 2 * e))
    lower = (1 - 18 * e) ** 2 / ((1 + 18 * e) * (1 + 2 * e))
    assert max(upper - 1, 1 - lower) / 9 < 8 * e
