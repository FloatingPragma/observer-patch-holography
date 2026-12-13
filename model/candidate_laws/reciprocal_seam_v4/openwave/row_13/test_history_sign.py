"""Integer certificates for a comparison against a uniformly chosen clean guide."""

from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import history_sign as h
from ...runner import check

DATA = json.loads(Path(h.__file__).with_suffix(".json").read_bytes())


def matrix(bank):
    """Twice the reconstructed form in billionths, real and imaginary parts."""
    assert len(bank) == 36 and all(type(v) is int and 0 <= v <= h.UNIT for v in bank)
    a = np.diag(np.array(bank[:6], dtype=object) * 2)
    b = np.zeros_like(a)
    for t, (i, j) in enumerate(combinations(range(6), 2)):
        s = bank[i] + bank[j]
        a[i, j] = a[j, i] = 2 * bank[6 + 2 * t] - s
        b[i, j] = s - 2 * bank[7 + 2 * t]
        b[j, i] = -b[i, j]
    return a, b


def above(bank, bound):
    """Fraction-free positive pivot test on the real representation."""
    a, b = matrix(bank)
    m = np.block([[a, -b], [b, a]]) - (2 * bound) * np.eye(12, dtype=object)
    prev = 1
    while m.size:
        pivot = m[0, 0]
        assert type(pivot) is int and pivot > 0
        z = pivot * m[1:, 1:] - m[1:, :1] * m[:1, 1:]
        assert not (z % prev).any()
        m = z // prev
        prev = pivot


def below(bank, bound):
    above([h.UNIT - v for v in bank], h.UNIT - bound)


def test_windows():
    rows = DATA["from_zero"]
    assert len(rows) == 77 and DATA["unit"] == h.UNIT == 10**9
    for t, row in enumerate(rows):
        above(row["determinants"], 278300000)
        below(row["determinants"], 558500000)
        below(row["electric"], 544500000)
        below(row["high"], 163500000)
        if t >= 16:
            above(row["electric"], 313800000)
            below(row["electric"], 491500000)
            above(row["high"], 14500000)
            below(row["high"], 129700000)
    above(rows[36]["high"], 17300000)
    below(rows[36]["high"], 50600000)
    below(DATA["count_40"]["selected"], 61000)
    # Binary probability error 1e-5 on the time series, 1e-7 on selected.
    assert 558500000 + 16 * 10000 < 559000000
    assert 61000 + 16 * 100 < 8000**2 // 1000
    assert 0.5 + (1 + 7 * 0.559) / 96 < 0.5512


def test_coherent_neutral_question():
    # Four neutral ranks, two uppers. Integer matrices encode six times
    # each projector in the sharp-order basis.
    seats = range(4)
    orders = list(combinations(seats, 2))
    eye = np.eye(6, dtype=int)
    uniform = np.ones((6, 6), dtype=int)
    passing = 6 * eye - uniform
    complement = eye[::-1]
    odd = 3 * (eye - complement)
    zero = passing - odd
    total = np.zeros_like(eye)
    for i, j in orders:
        perm = list(seats)
        perm[i], perm[j] = perm[j], perm[i]
        swap = eye[[orders.index(tuple(sorted((perm[a], perm[b])))) for a, b in orders]]
        np.testing.assert_array_equal(swap @ passing, passing @ swap)
        total += swap
    for proj, k6, weight6 in [(uniform, 6, 1), (odd, 2, 3), (zero, 0, 2)]:
        np.testing.assert_array_equal(total @ proj, k6 * proj)
        np.testing.assert_array_equal(proj @ proj, 6 * proj)
        assert (np.diag(proj) == weight6).all()

    # Direct exchange trace with the uniformly chosen reference at launch.
    # Both guides can be pulled back to launch since the filters commute.
    slot = orders.index((1, 2))
    ref = passing[:, slot]
    p = Fraction(int(ref @ ref), 36)
    y = p * p

    def even(*branches):
        overlap = sum(int(ref @ b[:, slot]) ** 2 for b in branches)
        return y / 2 + Fraction(overlap, 12 * 36**2)

    assert p == Fraction(5, 6) and y == Fraction(25, 36)
    assert even(passing) == Fraction(175, 432)
    assert even(zero, odd) == Fraction(163, 432)

    # Use the same 77 calibrated upper bounds as test_windows. The rival
    # need only be separable before the terminal projection is pulled back.
    assert Fraction(".559") / p < Fraction(".671")
    alpha = Fraction(".671") + Fraction(".329") * Fraction(3, 5)
    score = 12 * even(passing) - (6 + alpha) * y
    assert alpha == Fraction(".8684")
    assert p * alpha / 12 < Fraction(".0604") < Fraction(".0913") < score
    assert 2 * (18 + alpha) * Fraction(".0005") < score - p * alpha / 12


def test_controls():
    controls = DATA["count_40"]
    for name in ["clean", "common_phase"]:
        assert controls[name] == [round(h.UNIT * 7 / 12)] * 36
    for name in ["high_record", "high_then_layout"]:
        above(controls[name], 575300000)
        below(controls[name], 580500000)
    below(controls["phase"], 577600000)
    # Colour branch copied into a record is the equal mixture of identity
    # and the sign reversal. Here each frequency is rounded separately.
    for a, b, c in zip(
        controls["clean"], controls["phase"], controls["high_record"], strict=True
    ):
        assert abs(a + b - 2 * c) <= 2
    # Analytic swap-port prediction from just the earlier split calibration.
    a, b = matrix(DATA["from_zero"][36]["high"])
    g = (a.astype(float) + 1j * b.astype(float)) / (2 * h.UNIT)
    predicted = np.eye(6) * (7 / 12) - (g - g @ g) / 6
    a, b = matrix(controls["high_record"])
    obs = (a.astype(float) + 1j * b.astype(float)) / (2 * h.UNIT)
    np.testing.assert_allclose(predicted, obs, atol=3e-9, rtol=0)


def test_replay():
    check(h.read(), DATA)
