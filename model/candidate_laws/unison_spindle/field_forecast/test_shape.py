"""Cross-check the nuisance-direction bound and the sign of the measured shift."""

import numpy as np
import pytest

from . import score, shape, signs


def test_waveform_lower_bound_for_every_direction():
    rng = np.random.default_rng(116)
    a = rng.standard_normal((2, 91))
    b = rng.standard_normal((2, 91))
    a[0] += 1
    b[1] += 1
    result = shape.waveform(a, b)
    assert result['bound'] < shape.SHAPE_ALPHA
    theta = np.linspace(0, np.pi, 721)
    u = np.column_stack((np.cos(theta), np.sin(theta)))

    def statistic(v):
        x = u@v
        return x.sum(axis=1)**2/(x*x).sum(axis=1)
    assert (np.maximum(statistic(a), statistic(b)) >= result['lower']-1.e-10).all()
    # Arbitrary amplitudes of one shape added to balanced backgrounds.
    a[1] -= a[1].mean()
    b[1] -= b[1].mean()
    assert shape.waveform(a, b)['bound'] == pytest.approx(1.)
    assert shape.waveform(a*0, b*0) is None


def test_blind_shift_convention():
    x = np.random.default_rng(29).normal(size=11)*100
    y = np.roll(x, 2)*.7
    for a, b, expected in [(x, y, 2), (y, x, -2), (x, -x, 0)]:
        results = shape.shifts(a, b)
        assert [int(k) for k, v in results.items() if v['bound'] > shape.SHIFT_ALPHA] == [expected]
    assert shape.shifts(None, x) is None


def test_pooled_profiles_are_raw_detector_products():
    rng = np.random.default_rng(640)
    h = rng.normal(size=(6, 8))
    k = rng.normal(size=(6, 7))
    layout = signs.Design(1, np.arange(6), np.arange(8), np.arange(7)+8, h, k)
    samples = ([], [])
    sums = np.zeros(11)
    energy = 0.
    for _ in range(4):
        tape = {field: rng.normal(size=(12, 15)) for field in ('lo', 'hi', 'close')}
        tape['rate'] = rng.normal(size=(12, 6, 4))
        z = rng.normal(size=15)
        even = rng.integers(2, size=15).astype(bool)
        for group in samples:
            group.append(shape.measure(layout, z, even, tape))
        p = k.T@h@(np.sin(z[:8])*even[:8])
        y = (.5*tape['close'][:11]+.25*(tape['lo'][1:]+tape['hi'][1:]))[:, 8:]
        sums += y@p
        energy += p@p
    result = shape.report(samples)
    np.testing.assert_allclose(result['electric']['inner'], sums/np.sqrt(1.5*energy))
    assert 0 in result['common']


def test_combined_allowance():
    assert (166*score.ALPHA+12*signs.ALPHA+4*shape.INNER_ALPHA
            + 2*shape.SHAPE_ALPHA+18*shape.SHIFT_ALPHA) == pytest.approx(.049)
