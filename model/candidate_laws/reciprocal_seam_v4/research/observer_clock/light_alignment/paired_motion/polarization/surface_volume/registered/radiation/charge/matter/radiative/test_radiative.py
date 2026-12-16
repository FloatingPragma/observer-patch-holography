"""Tests of the release, moment bounds and the low-group comparison."""

import numpy as np
import pytest
from flint import arb

from .... import read
from .. import plane
from ..flight import binary
from . import bands, compare, enclose, two, visibility


def test_free_winding_and_pulse():
    for stop in (2, 5, 9):
        error, changed = compare.winding(stop=stop)
        assert error < 1e-12
        assert abs(changed) > 1e-4
        assert abs(compare.winding(0, stop)[1]) < 1e-14


def test_wave_resolution_and_orientation():
    k = np.array([[0, 0, 0], [0, 0, 2.], [1., 0, .3], [0, 1.1, .2], [1, -2, 0]])
    phase, paths = bands.axes(k)
    x, y, z = k.T
    divergence = np.zeros((len(k), 2, 5), complex)
    divergence[:, 0, :3] = 1
    divergence[:, 1, 0] = -1
    divergence[:, 1, 1] = -np.exp(-1j*x)
    divergence[:, 1, 2] = -np.exp(-1j*y)
    divergence[:, :, 3:] = (1-np.exp(-1j*z))[:, None, None]*np.eye(2)
    emitted = divergence.conj() @ paths.swapaxes(1, 2)
    assert np.max(abs(emitted[:, 1])) < 1e-13
    assert np.allclose(emitted[:, 0], 1-np.exp(1j*phase))
    p = sum(proj for _, proj, _, _ in bands.projectors(k))
    assert np.max(abs(divergence @ p)) < 1e-12
    assert np.max(abs(p @ p-p)) < 1e-13
    assert np.allclose(np.trace(p, axis1=1, axis2=2), [3, 3, 3, 3, 3])
    zero = sum(proj*weight[:, None, None] for _, proj, weight, _ in bands.projectors(k))
    assert zero[0, 3, 3].real == pytest.approx(1/np.sqrt(12))


@pytest.mark.parametrize("shape", [(1, 1, 2), (1, 1, 3), (2, 1, 2), (2, 2, 2), (3,)*3, (4,)*3])
def test_three_dimensional_splitting(shape):
    result = bands.leading(shape)
    assert result["static"] == pytest.approx(plane.bulk(shape))
    assert result["work"] > result["vacuum"] > result["static"]
    assert result["product"] > 2/3
    assert result["pair"] == pytest.approx(1/(2*np.pi*np.sqrt(3)*np.prod(shape)))


def test_second_order_work_predicts_both_signs():
    theory = bands.leading((1, 1, 2))
    for scale in (16, 32):
        measured = compare.compare(2, scale)
        assert abs(theory["work"]-measured["slope"]) < .02/scale
        assert abs(theory["product"]-measured["product"]) < .009/scale
    blank = compare.compare(1, active=(False, False))
    longitudinal = binary.predict((1, 1, 2))
    for a, b in (("work", "rest"), ("product", "product")):
        assert abs(blank[a]-float(longitudinal[b])) < 1e-10
    for setting, low, high in (((True, False), .042, .043), ((False, True), .018, .019),
                               ((True, True), .053, .054)):
        result = compare.compare(2, active=setting)
        assert low < result["work"] < high
        assert result["first"] > .48 and result["other"] < 1e-15


def test_uncompressed_second_moment():
    op = two.operator(1, 1)
    h = op.matrix().toarray()
    leakage = op.square()-h @ h
    assert np.linalg.eigvalsh(leakage)[0] > -1e-12
    # Compare against a larger explicit set of final occupations.
    large = two.operator(1, 4)
    indices = [two.numbers(4).tolist().index(row) for row in two.numbers(1).tolist()]
    columns = large.matrix()[:, (56*np.array(indices)[:, None]+np.arange(56)).ravel()]
    missed = op.square()-(columns.conj().T @ columns).toarray()
    assert np.linalg.eigvalsh(missed)[0] > -1e-12
    assert np.linalg.norm(missed) < .001


def test_all_oscillators_and_both_phases():
    rest, driven, lower = enclose.comparison()
    assert rest["low"] > arb(".05229") and rest["high"] < arb(".05402")
    assert driven["low"] > arb(".07025") and driven["high"] < arb(".07205")
    for record in (rest, driven):
        assert record["accept"] > arb(".22") and record["background"] < arb(".001")
    assert lower > arb(".787")


def test_two_reporters_and_displacement_reversal():
    for (_, sign), p in compare.pulses().items():
        assert sign*p["angle"] < 0 and p["work"][0] > .04298
        assert p["prediction"][0]-p["error"] < p["angle"] < p["prediction"][1]+p["error"]
    data = compare.records()
    for (home, q, route), r in data.items():
        low, high = r["price"]
        assert plane.KAPPA-4e-6 < low < plane.KAPPA < high < plane.KAPPA+4e-6
        assert np.max(abs(r["probability"]-r["predicted"])) < read.ERROR/2
        assert r["predicted"][0] == pytest.approx(data[home, q, -route]["predicted"][0])
        if route:
            assert r["probability"][2] > 0
            assert r["probability"][0] < data[home, q, 0]["probability"][0]-.001


def test_visibility_of_the_complete_low_group():
    slope = sum(visibility.loss((1, 1, 2)).values())
    for scale in (64, 128):
        assert np.max(abs(visibility.missing(scale, 2)-slope)) < .00086/scale
        assert np.max(abs(visibility.missing(scale, active=(False, False)))) < .00075/scale
    values = [sum(visibility.loss((length,)*3).values()) for length in (4, 8, 16)]
    change = np.diff(values)/np.log(2)
    assert 0 < change[0] < change[1] < visibility.LOG_SLOPE < change[1]+.002
