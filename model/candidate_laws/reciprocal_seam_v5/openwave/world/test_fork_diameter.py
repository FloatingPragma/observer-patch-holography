"""Check the two independent stopping rates and the held diagnostic by full evolution."""

from fractions import Fraction
from itertools import combinations

import numpy as np
import pytest
from flint import arb, ctx
from scipy.sparse.linalg import expm_multiply

from . import fork as f


@pytest.mark.parametrize("label", [5, 1])
def test_reference_clock_predicts_both_arm_changes(label):
    # Derive the four entry words, including both distinct last positions on each side.
    cohort = f.law.primary((0, 0, 0, 0, 6), f.EDGES, (0,) * 4)
    starts = {}
    for (w, fields, tape), amp in cohort.items():
        if fields[0]:
            continue
        x = w.index(4)
        launch = (*w[:4], label)
        side = tape[2][2]  # B's incoming load
        assert side == int(x in (f.B, f.D))
        starts[launch, side] = starts.get((launch, side), 0) + abs(amp) ** 2
    assert len(starts) == 4
    sec = f.law.Sector(f.EDGES, dict(enumerate(next(iter(starts))[0])), [0] * 4)
    launch = np.zeros((len(sec.words), 4), complex)
    joint = np.zeros((4, 2))
    for (w, side), mass in starts.items():
        x = w.index(4)
        launch[sec.words.index(w), x] = 1
        joint[x, side] = mass
    joint /= joint.sum()
    after = launch
    electric = np.asarray(sec.fluxes)
    for layer in sec.layers[:2]:
        after = expm_multiply(-1j * sec._generator(layer), after)
    # Independent clock trials stop at AB. Successful events are mutually exclusive.
    home = electric[:, 0] == 0
    through = electric[:, 1] != 0
    assert not (home & through).any()
    reports = abs(after) ** 2
    at_e = reports[home].sum(0)
    across = reports[through].sum(0)
    assert np.ptp(at_e) < 1e-13 and np.ptp(across) < 1e-13
    p = 1 - at_e.mean()
    assert abs(across.mean() - p**2) < 1e-13
    clocks = at_e @ joint
    clocks[0] += across @ joint.sum(1)
    assert sec.layers[2] == (2, 3) and 1 not in sec.layers[2]
    # Independent copies finish the last layer and report any occupation on each arm.
    final = expm_multiply(-1j * sec._generator(sec.layers[2]), after)
    occupied = np.array(
        [[bool(w[i] or w[j]) for w in sec.words] for i, j in ((f.A, f.C), (f.B, f.D))]
    )
    left, right = occupied @ abs(final) ** 2
    np.testing.assert_allclose(
        [left[2] - left[0], right[0] - right[2]], clocks, rtol=0, atol=1e-13
    )
    score = left / clocks[0] + right / clocks[1]
    beta = 2 * p * (1 + 2 * p * p) / (1 - p + 2 * p * p)
    np.testing.assert_allclose(score - score[0], [0, beta, 0, beta], rtol=0, atol=1e-13)
    # Omitting bridge crossings gives both arms the same duration.
    blind = (left + right) / clocks[1]
    assert blind[2] - blind[0] > 0.99


def test_all_integer_cuts_on_eleven_contact_positions():
    ratios = {}
    for i, j in combinations(range(11), 2):
        a, b, d = [Fraction(max(0, (x - i) * (j - x)), j - i) for x in (5, 6, 7)]
        if a * d:
            ratios[i, j] = d / a
            assert 2 * b == a + d + Fraction(2, j - i)
            assert 23 * b >= 12 * (a + d)
        if not b and a:
            assert j == 6 and a >= Fraction(1, 2)
        if not b and d:
            assert i == 6 and d <= Fraction(3, 4)

    assert len(ratios) == 15 and max(ratios.values()) == Fraction(9, 5)
    assert ratios[4, 10] == Fraction(9, 5) and ratios[1, 8] == Fraction(1, 2)
    with ctx.workprec(128):
        for q, gap, opposite in (
            (-3, "0.198189915", "0.001810085"),
            (1, "0.199977630", "0.000022370"),
        ):
            g = arb.pi() / 4
            w = (g * g + (arb(q * q) / 216) ** 2).sqrt()
            p = (g * w.sin() / w) ** 2
            r = 1 + 2 * p * p / (1 - p)
            assert abs(r - arb(9) / 5 - arb(gap)) < 5e-10
            assert abs(2 - r - arb(opposite)) < 5e-10
            for edge, ratio in ratios.items():
                k = arb(ratio.numerator) / ratio.denominator
                if edge != (4, 10):
                    assert abs(k - r) > r - arb(9) / 5
                if edge != (1, 8):
                    assert abs(1 / k - r) > 2 - r
