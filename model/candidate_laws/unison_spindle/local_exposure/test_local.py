"""Controls for the station reader, independent of the Collider archive."""

import json
from math import erf, fsum, log, prod, sqrt

import numpy as np
import pytest

from .. import clock
from . import hands, panel, ratio, stations


def test_plan_and_disjoint_stations():
    panel.verify_plan()
    assert len(set(panel.KEYS)) == 128
    assert panel.KEYS[0] == 'L2-18300093' and panel.KEYS[-1] == 'L2-18427093'
    # Sharing a single corner suffices for exclusion.
    stations_list = stations.stations([(1, 2, 3), (3, 4, 5), (4, 5, 6), (7, 8, 2)])
    np.testing.assert_array_equal(stations_list, [0, 2])
    with pytest.raises(ValueError):
        stations.stations([(1, 1, 3)])


@pytest.mark.parametrize('lengths', stations.DESIGNS.values())
@pytest.mark.parametrize('order', stations.ORDERS)
def test_four_distinct_boundaries(lengths, order):
    pairs = stations.intervals(*lengths, order)
    (a, b), (c, d) = sorted(pairs)
    assert a == 0 and b+1 == c and d == sum(lengths)+1
    assert (b-a == d-c) == (order == 'equal')
    if order != 'equal':
        assert [j-i for i, j in pairs] == list(reversed(lengths))
    frames = [set(range(i+1, j+1)) for i, j in pairs]
    assert frames[0].isdisjoint(frames[1])


def test_boundary_index_and_missing_repeat():
    f = np.arange(10*2*3).reshape(10, 2, 3)
    o, c, y = f**2, 4-f, 2*f-1
    got = stations.boundary(f, o, c, y, 2, 5)
    net = f[3]+f[4]+f[5]
    np.testing.assert_array_equal(got[:, 0], net+o[3]-o[6])
    np.testing.assert_array_equal(got[:, 1], net+c[2]-c[5])
    np.testing.assert_array_equal(got[:, 2], (y[3]+y[4]+y[5])/3)
    with pytest.raises(ValueError):
        stations.boundary(f, o, c, y, 0, 9)


def test_same_direction_and_ties():
    first = np.array([[[1., -2., 4.], [-4., 1., -1.]], [[0., 0., 0.], [1., 1., 1.]]])
    # Contacts zero and two tie on the first pair.
    for name in ('contact', 'fixed'):
        np.testing.assert_array_equal(ratio.directions(first, name), [[1, 0, 0], [1, 0, 0]])
    q = ratio.directions(first, 'bisector')
    np.testing.assert_allclose(np.linalg.norm(q, axis=1), 1.)
    np.testing.assert_array_equal(q[1], [1, 0, 0])
    unit = first[0]/np.linalg.norm(first[0], axis=1)[:, None]
    np.testing.assert_allclose(abs(unit@q[0])[0], abs(unit@q[0])[1])


@pytest.mark.parametrize('swap', [False, True])
def test_score_values_cannot_select(swap):
    raw = np.zeros((1, 2, 3, 3))
    raw[0, :, int(swap)] = [[1, 2, -3], [4, -5, 2]]
    raw[0, :, 1-int(swap)] = [[1.e6, 9, 0], [1.e6, 7, 1]]
    raw[0, :, 2] = [[0, 30, 0], [8, 40, 6]]
    covariance = np.array([np.diag([1., 4., 9.])])
    x, y = ratio.project(raw, covariance, (8, 2), swap, 'contact')
    np.testing.assert_allclose(x[0], np.array([9, -7])/np.sqrt(6))
    np.testing.assert_allclose(y[0], np.array([30, -40])*np.sqrt([8, 2])/2)
    raw[0, :, 2, 2] = 1.e9
    changed = ratio.project(raw, covariance, (8, 2), swap, 'contact')
    np.testing.assert_allclose(changed, (x, y))


def scalar_log(x, y, first, second):
    # Directly integrate the added determinant noise and multiply the factors.
    def factor(u, v, s, stake):
        d = u[0]*v[1]*second-u[1]*v[0]*first
        extra = u[0]**2*(1-second**2)+u[1]**2*(1-first**2)
        return 1+stake*erf(d/sqrt(2*(s*s+extra)))

    terms = [prod(factor(u, v, s, sign*stake) for u, v in zip(x, y, strict=True))
             for s in ratio.SCALES for stake in ratio.STAKES for sign in (-1, 1)]
    return log(fsum(terms)/len(terms))


def test_integrated_sign_and_enclosures():
    rng = np.random.default_rng(16)
    x, y = rng.normal(size=(2, 53, 2))
    check = ratio.Ratio(x, y, (8, 2))
    result = check.test(4.)
    assert json.loads(json.dumps(result, allow_nan=False)) == result
    for reciprocal in (False, True):
        for a, b in [(0., .1), (.2, .4), (.75, 1.)]:
            low, high = check.bounds(a, b, reciprocal)
            for u in np.linspace(a, b, 5):
                scales = (1., u) if reciprocal else (u, 1.)
                value = scalar_log(x, y, *scales)
                assert low-1.e-10 <= value <= high+1.e-10
                if u or not reciprocal:
                    r = 2/u if reciprocal else 2*u
                    assert check.test(r)['log_e'] == pytest.approx(value, abs=1.e-10)


def test_both_infinite_limits_and_informative_ratio():
    quiet = np.zeros((40, 2))
    silent = ratio.Ratio(quiet, quiet, (4, 1))
    assert silent.cover() == [[0., None]]
    assert silent.test(1.)['ties'] == 40
    with pytest.raises(ValueError):
        silent.test(-1.)
    # At ratio 4 the means of the first column are parallel to (2*Y0,Y1).
    x = np.tile([12., 6.], (128, 1))
    y = np.tile([6., 6.], (128, 1))
    meter = ratio.Ratio(x, y, (4, 1))
    regions = meter.cover()
    assert meter.test(1.)['reject'] and not meter.test(4.)['reject']
    assert len(regions) == 1
    a, b = regions[0]
    assert 1. < a < 4. < b < 10.
    for value in np.linspace(0, 8, 51):
        if not meter.test(value)['reject']:
            assert a <= value <= b


def test_sign_endpoints_and_reference():
    d = np.zeros(5, dtype=clock.DTYPE)
    d['write'] = [2, 3, 5, 6, 7]
    d['age'] = [1, 2, 3, 4, 1]
    d['poly'][:, 0] = .25
    d['high'] = .125
    d['stay'] = [False, True, True, False, False]
    # Only openings 2,3,4,5 are inside. An exchange at the last is allowed.
    np.testing.assert_array_equal(hands.enclosed(d, 1, 5), [False, False, True, True, False])
    bits = np.array([[1, -1]]*5)
    result = hands.scores(d, bits)
    assert result.keys() == hands.RATES.keys()
    np.testing.assert_allclose(hands.probabilities(d, np.zeros((2, 2))), .375**2)
    reference = hands.probabilities(d, hands.calibration())
    expected = np.where(bits > 0, reference, 1-reference)
    stopped = np.where(bits > 0, .375**2, 1-.375**2)
    np.testing.assert_allclose(result['stop'], np.log(expected/(stopped+1.e-9)))
    with pytest.raises(ValueError):
        hands.scores(d, bits*0)
