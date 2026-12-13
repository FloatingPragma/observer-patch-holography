"""Direct sums over relative configurations and independent envelope checks."""

from fractions import Fraction as F
from itertools import product
from math import prod, sqrt, pi, sin

import numpy as np
import pytest
from scipy.integrate import quad

from ..strings.study import amplitude
from . import study

S = (1 + sqrt(82)) / 2


@pytest.mark.parametrize("t", [0.5, 3, 5.1, 5.6])
def test_relative_overlap(t):
    # Direct amplitudes from the gate calculation. Each parity pattern leaves
    # eight independent geometric sums for additional pairs of empty sites.
    def factor(t, j):
        h = -4.5 + 1j * t
        return (h + j) * (h + j - 1j) / ((h + 9) * (h + 9 - 1j))

    ratios = [factor(S, j).conjugate() * factor(t, j) for j in range(1, 9)]
    gram = 0j
    for p, *gaps in product(range(2), repeat=9):
        xs = np.cumsum([p] + [1 + k for k in gaps]).tolist()
        gram += amplitude(xs, S).conjugate() * amplitude(xs, t)
    gram /= prod(1 - x for x in ratios)
    d = (S - t) ** 2
    expected = (1 - d / sum(study.ab(t))) * prod(
        j * j / (j * j + d) for j in range(1, 9)
    )
    assert abs(abs(gram) ** 2 - expected) < 1e-12
    assert 1 - expected <= 36 * study.peak_distance2(t)


def test_gap_scan_against_peak_recurrence():
    p0, p1 = map(float, study.ab(S))
    x, y = [np.array(study.spans(S, p, 80), float) for p in (0, 1)]
    np.testing.assert_allclose(
        (p0 * x + p1 * y) / (p0 + p1),
        [float(v) for v in study.path.span(80)],
        rtol=0,
        atol=1e-13,
    )


def test_envelope():
    idx = np.arange(1, 101)
    w = np.sqrt(2 / 101) * np.sin(idx * pi / 101)

    def density(k):
        return abs(np.exp(1j * k * idx) @ w) ** 2 / (2 * pi)

    mass = quad(density, -0.052, 0.052, epsabs=1e-12)[0]
    assert 0 < mass - float(study.near_peak()) < 1e-6
    for b in study.BINS:
        k0 = 2 * np.arcsin(sqrt(study.peak_distance2(b)))
        tail = quad(density, k0, pi, epsabs=1e-12, limit=200)[0]
        assert tail < float(study.spectral_tail(b))
    assert (1 - w[:-1] @ w[1:]) / 2 == pytest.approx(sin(pi / 202) ** 2)


def test_exact_bounds():
    minima, control, branch, protected = study.retention()
    for k, v in zip(
        study.WIDTHS,
        ("0.80596", "0.89190", "0.95455", "0.97639", "0.98446", "0.98904"),
        strict=True,
    ):
        assert minima[k] > F(v)
    assert control < F("0.001736")
    assert branch > F("0.99011") and protected > F("0.95270")
