"""Test a common vacuum retiming against the displacement, using saved probabilities."""

import json
from math import pi
import numpy as np
import pytest

from . import clock_rectangle as c

m, p = c.m, c.p


@pytest.mark.parametrize("width", p.WIDTHS)
def test_quadrature_and_independent_aperture(width):
    y = c.words(width)
    high = c.words(width, order=216)
    np.testing.assert_allclose(y, high, rtol=0, atol=2e-10)
    central = p.modal(0.25, width, density=c.DENSITY, high=96)["slope"]
    assert c.count(0.25, 0.75, width, high=96) * 2 * pi == pytest.approx(
        central, abs=1e-9
    )
    record = json.loads(c.OUT.read_bytes())
    assert record["bands"] == 7679
    arm = next(row for row in record["arms"] if row["width"] == width)
    a = arm["finite_count"]
    np.testing.assert_allclose(a["scores_over_2pi"], y, atol=2e-10, rtol=0)
    trial = y.copy()
    trial[1, 1] = np.nan
    found, mid = m.infer(trial)
    np.testing.assert_allclose(found, a["moments"], atol=2e-8, rtol=0)
    assert abs(mid - y[1, 1]) < 0.000033
    assert abs(found[1] - p.energy(width)[0] / 2) < 0.0055
    assert -24 * pi * c.rectangle(y) == pytest.approx(arm["counts_log_cross"], abs=1e-7)
    between, bound = c.guide_endpoints(width)
    assert np.max(abs(between)) < 1e-10
    assert arm["between_pairs_log_cross"] == pytest.approx(
        c.rectangle(between), abs=1e-10
    )
    assert arm["within_pair_cross_bound"] < 9e-6
    assert sum(bound[np.ix_([0, 2], [0, 2])].ravel()) == pytest.approx(
        arm["within_pair_cross_bound"], abs=1e-11
    )
    assert arm["absolute_energy_leak_bound"] == pytest.approx(
        abs(m.MATRIX[1]) @ bound.ravel() / (24 * pi)
    )
    assert arm["absolute_energy_leak_bound"] < 7e-6


@pytest.mark.parametrize("width", p.WIDTHS)
def test_vacuum_impostor_matches_all_intervals_and_fails_four_correlations(width):
    clock = c.retimed(width)
    truth = np.array(
        [[p.clock((b - a) / 2, width, (b + a) / 2 - 0.5) for b in m.B] for a in m.A]
    )
    np.testing.assert_allclose(clock / 6, truth, atol=5e-11, rtol=0)
    arm = next(
        row for row in json.loads(c.OUT.read_bytes())["arms"] if row["width"] == width
    )
    assert c.rectangle(truth) == pytest.approx(arm["limiting_entropy_cross"], abs=2e-10)
    log = -2 * clock
    assert c.rectangle(log) == pytest.approx(arm["retimed_log_cross"], abs=2e-9)
    assert c.rectangle(log) / 4 == pytest.approx(arm["min_discrepancy_at_one_pair"])
    assert c.rectangle(log) > 133
    np.testing.assert_allclose(
        c.corrected(truth / (2 * pi), log), 0, atol=1e-11, rtol=0
    )


def test_remove_arbitrary_common_clock_plus_independent_local_gains():
    # Construct a finite reparametrization and differentiate its cross ratio.
    a, b = m.A[:, None], m.B[None, :]

    def v(x):
        return np.sin(5 * x) + x * x

    def d(x):
        return 5 * np.cos(5 * x) + 2 * x

    def kernel(t):
        return (1 + t * d(a)) * (1 + t * d(b)) / (b + t * v(b) - a - t * v(a)) ** 2

    eps = 1e-6
    log = (np.log(kernel(eps)) - np.log(kernel(-eps))) / (2 * eps)
    r = c.clock(a, b, v, d)
    np.testing.assert_allclose(log, -2 * r, atol=1e-9, rtol=0)
    truth = m.from_launch(960, p.WIDTHS[0], 1 / 32)
    charge = 2.5
    skewed = truth + charge * r / (12 * pi) + a**3 + np.exp(b)
    shift = log + 5 * a + np.sin(b) ** 2
    answer = c.corrected(skewed, shift, charge)
    assert abs(m.infer(skewed)[0][1] - m.infer(truth)[0][1]) > 0.001
    np.testing.assert_allclose(m.infer(answer)[0], m.infer(truth)[0], atol=4e-9, rtol=0)
    assert c.rectangle(answer) == pytest.approx(c.rectangle(truth), abs=1e-10)


@pytest.mark.parametrize("width", p.WIDTHS)
def test_four_marks_enclose_central_energy(width):
    re = next(
        row for row in json.loads(c.OUT.read_bytes())["arms"] if row["width"] == width
    )
    lo, hi = re["limiting_central_energy_interval"]
    mass, second = p.energy(width)
    assert lo == pytest.approx(mass / 2 - 32 * second / 3, abs=1e-11)
    assert lo < mass / 2 < hi
    assert 1 - lo / hi == pytest.approx(64 * width**2 / 3, abs=1e-13)
    assert abs(re["finite_word_estimate"] - lo) < 0.0015
    # Sharp bounds on every symmetric positive measure, including point masses.
    for span in (0, width * 0.01, width / 2, width):
        x = np.array([0.5 - span, 0.5 + span])
        y = np.array([[m.interval(a, b, x, np.ones(2)) for b in m.B] for a in m.A])
        left, right = c.bracket(width, y)
        assert left <= 1 + 1e-14 and right >= 1 - 1e-14
        if span == 0:
            assert left == pytest.approx(1)
        if span == width:
            assert right == pytest.approx(1)
