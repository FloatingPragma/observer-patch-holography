"""Word-level replays against single-port calculations and changed laws."""

from math import pi

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import Sector
from ...openwave.calibration import locality
from . import compare, meter
from .arms import Arms, central, ports, rotate


def test_native_charge_writes_and_single_transfer():
    s = Arms()
    for j, (left, right, both) in enumerate(s.pairs):
        delta = s.links[right]-s.links[left]
        assert np.all(delta[:, j].sum(axis=1) == 3)
        assert np.all((delta == 0) | (delta == 3))
        assert np.all(delta.sum(axis=(1, 2)) == 3)
        assert len(both) == 56
        # The changed slot uses the same cost and orientation as one v4 link.
        f = -2 if j % 2 == 0 else -1
        bare = Sector([(0, 1)], {0: 5, 1: 0}, [f])
        assert bare.fluxes == ((f,), (f+3,))
        expected = bare.hamiltonian - bare.electric[0]*np.eye(2)
        exposed = s.gain*np.array([[1., -1.], [-1., 1.]])
        for a, b in zip(left, right, strict=True):
            actual = exposed + np.diag([0, s.electric[b]-s.electric[a]])
            np.testing.assert_allclose(actual, expected, atol=1e-14, rtol=0)
    # Rightward transfers preserve charge minus outward flux at every holder.
    differences = np.diff(s.links.sum(axis=2), axis=1, prepend=0, append=0)
    exterior = -3*s.filled - differences
    assert np.all(exterior == exterior[0])


def test_sine_ports_and_linear_optics_on_every_word():
    s = Arms()
    for arm in (0, 1):
        block = np.array([a for k in range(3) for a in ports(s.n, k, arm)])
        np.testing.assert_allclose(block @ block.T, np.eye(5), atol=1e-14)
    # A complex unitary with nontrivial occupied determinants.
    rng = np.random.default_rng(8149)
    u, _ = np.linalg.qr(rng.normal(size=(10, 10)) + 1j*rng.normal(size=(10, 10)))
    expected = np.linalg.det(u[:, 1::2][s.words])
    actual = s.prepare(s.launch(), u)
    np.testing.assert_allclose(actual, expected, atol=1e-13)
    for k in range(10):
        assert abs(s.rate(actual, u[:, k]) - k%2) < 1e-12


def test_separated_gap_predictions():
    s = Arms()
    fit = meter.infer(compare.moving(s))
    lo, hi = fit["pair"]
    assert .02777774 < lo < 1/36 < hi < .02777782
    assert fit["slope"][0] < pi/4 < fit["slope"][1]
    assert fit["inertia"][0] < 2/(9*pi*pi) < fit["inertia"][1]
    settings = meter.angles(fit)
    state = compare.fill(s, settings)
    a, b = central(5)
    promoted = s.prepare(state, rotate(a, b, pi/2))
    for k, v in enumerate((state, promoted)):
        assert abs(abs(np.vdot(v, s.wait(v, 57)))**2 - 1) < 1e-11
        assert np.linalg.norm(s.h@v - (s.cost[0]+k/36)*v) < 1e-11
        fields, pairs, ends = s.work(v)
        assert abs(fields.sum() + pairs.sum() + ends - s.cost[k]) < 1e-11
    # Extra and missing lowers have opposite calibrated charge.
    change = s.filled.T @ (abs(promoted)**2 - abs(state)**2)
    np.testing.assert_allclose(change, a*a-b*b, atol=1e-12)
    for arm in (0, 1):
        rates = np.array([compare.recoil(s, settings, k, arm, (0, 1, 7, 23)) for k in (1, 2)])
        x, y = meter.recoil_gap(rates[:, :2])
        assert lo < x < 1/36 < y < hi
        for line, row in enumerate(rates, 1):
            contrast = row[:, 0]-row[:, 1]
            w = np.sqrt((1/72)**2+(pi/2*np.sin(line*pi/6))**2)-1/72
            expected = np.cos(w*np.array([0, 1, 7, 23]))
            np.testing.assert_allclose(contrast/contrast[0], expected, atol=1e-11, rtol=0)


@pytest.mark.parametrize("centre", (-3, -2, -1, 0))
def test_spurious_junction_price(centre):
    s = Arms(centre=centre)
    lo, hi = meter.infer(compare.moving(s))["pair"]
    for line in (1, 2):
        v = compare.together(s, line)
        for t in (1, 57, 113):
            raw, reference, corrected = meter.phase(compare.clock(s, v, t, line))
            assert abs(raw - np.exp(-1j*t*(2*centre+3)/36)) < 1e-11
            assert abs(corrected - np.exp(1j*t/36)) < 1e-11
            if t == 57 and centre == -1:
                assert raw.imag < -.9999 and corrected.imag > .9999
        fields, contacts, ends = compare.subtract_work(s, line)
        assert abs(fields[s.n-1]) < 1e-12
        assert lo < fields.sum()+contacts.sum()+ends < hi


def test_opposite_and_common_biases():
    larger = meter.infer(compare.moving(Arms(fields=(-3, 0))))
    assert larger["pair"][0] < 1/12 < larger["pair"][1]
    # The moving probabilities alone cannot fix the sign of the central line.
    reversed_law = Arms(fields=(-1, -2))
    np.testing.assert_allclose(compare.moving(reversed_law), compare.moving(Arms()),
                               atol=1e-12)
    q = meter.phase(compare.clock(reversed_law, compare.together(reversed_law), 57))[2]
    assert q.imag < -.9999


@pytest.mark.parametrize("settings, ceiling", [
    (dict(shared=True), .124), (dict(graded=False), .212), (dict(ends=False), .656),
])
def test_changed_terms(settings, ceiling):
    s = Arms(**settings)
    angles = meter.angles(meter.infer(compare.moving(Arms())))
    filled = compare.fill(s, angles)
    assert abs(np.vdot(filled, s.wait(filled, 3)))**2 < ceiling
    with pytest.raises(ValueError):
        meter.infer(compare.moving(s))
    with pytest.raises(ValueError, match="interference"):
        meter.phase(compare.clock(s, compare.together(s), 57))


def test_guard_dark_records():
    with pytest.raises(ValueError):
        meter.infer(np.zeros((2, 2)))
    with pytest.raises(ValueError):
        meter.phase(np.full((3, 4), .5))
    with pytest.raises(ValueError):
        meter.recoil_gap(np.full((2, 2, 2), .5))
    with pytest.raises(ValueError):
        Arms(4)


def test_finite_report_counts_and_alias_control():
    s = Arms(centre=-1)
    state = compare.together(s)
    rng = np.random.default_rng(311)
    counts = {t: rng.binomial(100000, compare.clock(s, state, t))
              for t in (1, 4, 16, 64, 256)}
    lo, hi = meter.sampled_clock(counts, 100000)
    assert .02754 < lo < 1/36 < hi < .028
    with pytest.raises(ValueError, match="ambiguous"):
        meter.sampled_clock({256: counts[256]}, 100000)
    with pytest.raises(ValueError, match="Insufficient"):
        meter.sampled_clock(counts, 10)


def test_a_universal_grade_would_change_a_registered_record():
    # Keep every v4 electric term and layer. Change only the 55 contact sign.
    s, _ = locality.sector(False)
    original = s.launch()
    altered = s.launch()
    for stop in range(4):
        links = s.layers[stop % 2]
        h = s._generator(links)
        original = expm(-1j*h) @ original
        for k in links:
            i, j = (s.owners.index(a) for a in s.edges[k])
            h += pi/2*np.diag([w[i] == w[j] == 5 for w in s.words])
        altered = expm(-1j*h) @ altered
    assert .19540 < abs(original[0])**2 < .19542
    assert .09407 < abs(altered[0])**2 < .09409
