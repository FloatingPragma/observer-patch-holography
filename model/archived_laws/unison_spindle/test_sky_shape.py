"""Audit the distance tests against the released rows and exact control curves."""
import json
from itertools import combinations
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import brentq

from . import early_sky, sky_shape


def test_every_contrast_by_direct_rows():
    z, data, cov, m, s = sky_shape.readings()
    # Read the released row order separately. The last radial row comes first.
    dm = [1, 3, 5, 7, 9, 12]
    dh = [2, 4, 6, 8, 10, 11]
    np.testing.assert_array_equal(m@data, data[dm])
    np.testing.assert_allclose(s@data, (1+z)*data[dh])
    result = sky_shape.report()
    assert result['family_bound'] < .001
    stored = json.loads(Path(sky_shape.__file__).with_suffix('.json').read_bytes())
    for item, saved, (i, j) in zip(result['pairs'], stored['pairs'],
                                    combinations(range(6), 2), strict=True):
        assert item['pair'] == saved['pair'] == [z[i], z[j]]
        loc = [dm[i], dh[i], dh[j]]
        a, b = np.log(1+z[[i, j]])
        # Integrate the back extension of the last secant by its endpoint average.
        x = (1+z[i])*data[dh[i]]
        y = (1+z[j])*data[dh[j]]
        start = (b*x-a*y)/(b-a)
        assert item['contrast'] == pytest.approx((start+x)*a/2-data[dm[i]])
        coeff = np.array([-1., a*(1+b/(b-a))*(1+z[i])/2, -a*a*(1+z[j])/(2*(b-a))])
        matrix = cov[np.ix_(loc, loc)]

        def low(eps):
            v = coeff-eps*abs(coeff)
            return v@data[loc]-4*np.linalg.norm(np.linalg.cholesky(matrix).T@v)

        assert low(0.) == pytest.approx(item['lower'])
        assert brentq(low, -1., 1.) == pytest.approx(item['tolerance'])
        for key in ('contrast', 'se', 'lower', 'bend', 'tolerance'):
            assert item[key] == pytest.approx(saved[key])
    only, = [r for r in result['pairs'] if r['lower'] > 0]
    assert only['pair'] == [.934, 2.33]
    assert only['bend'] > 9.71 and only['tolerance'] > .0152
    assert only['lower'] > 1.039


def test_known_bends_and_convex_clocks():
    z, _, cov, m, s = sky_shape.readings()
    u = np.log1p(z)

    def evaluate(transverse, radial):
        data = m.T@transverse+s.T@(radial/(1+z)**2)
        return sky_shape.compare(z, data, cov, m, s)

    for k in (-2., 0., 3.):
        rows = evaluate(10*u+u**2-k*u**3/6, 10+2*u-k*u**2/2)
        for r in rows:
            a, b = np.log1p(r['pair'])
            assert 12*r['contrast']/(a*a*(3*b-a)) == pytest.approx(k, abs=1.e-10)
    for p in (-1., -.5, .2, 1.):
        rows = evaluate(30*np.expm1(p*u)/p, 30*np.exp(p*u))
        assert all(r['contrast'] < 0 for r in rows)


def test_curved_charts_on_all_fifteen_pairs():
    from scipy.stats import chi2
    z, data, cov, m, s = sky_shape.readings()
    result = sky_shape.charts(z, data, cov, m, s)
    saved = json.loads(Path(sky_shape.__file__).with_suffix('.json').read_bytes())['charts']
    assert result['family_bound'] == pytest.approx(15*chi2.sf(25., 4))
    assert saved['family_bound'] == pytest.approx(result['family_bound'])
    assert saved['family_bound'] < .001
    assert saved['radius'] == result['radius'] == 5
    assert saved['ratio'] == result['ratio'] == 5/3
    dm, dh = [1, 3, 5, 7, 9, 12], [2, 4, 6, 8, 10, 11]
    for row, item, (i, j) in zip(result['pairs'], saved['pairs'],
                                  combinations(range(6), 2), strict=True):
        assert row['pair'] == item['pair'] == [z[i], z[j]]
        loc = [dm[i], dm[j], dh[i], dh[j]]
        matrix = np.linalg.cholesky(cov[np.ix_(loc, loc)])
        a, b = np.log1p(z[[i, j]])

        def worst(fn):
            # Go to the extreme point on the covariance ellipse, then
            # recompute the entire contrast from the four displaced readings.
            gradient = np.array([fn(*col) for col in matrix.T])
            return fn(*(data[loc]-5*matrix@(gradient/np.linalg.norm(gradient))))

        def gap(k, ma, mb, x, y):
            x, y = x*(1+z[i]), y*(1+z[j])
            left = (b*x-a*y)/(b-a)
            return k*(a*(left+x)/2-ma)+mb-ma-(b-a)*(x+y)/2

        margin = worst(lambda ma, mb, x, y: mb-5*ma/3)
        assert row['ratio_margin'] == pytest.approx(margin)
        for label, k in [('quadratic', 16/9), ('spherical', 98/27)]:
            if margin > 0:
                # Calibrate the coefficient by feeding an exact quadratic radial profile.
                factor = gap(k, -a**3/6, -b**3/6, -a*a/(2*(1+z[i])), -b*b/(2*(1+z[j])))
                assert row[label] == pytest.approx(worst(lambda *v: gap(k, *v))/factor)
            else:
                assert row[label] is None
        for key in ('ratio_margin', 'flat_or_open', 'quadratic', 'spherical'):
            assert item[key] == pytest.approx(row[key])
    found, = [r for r in result['pairs'] if r['flat_or_open'] > 0]
    assert found['pair'] == [.934, 2.33]
    assert found['flat_or_open'] > 4.94
    assert found['spherical'] > 3.46
    assert found['quadratic'] > .17


def test_curvature_alone_cannot_force_a_bend():
    z, _, cov, m, s = sky_shape.readings()
    u = np.log1p(z)
    # Allow a spherical distance to turn over, staying short of the antipode.
    for k in (0., 1.5):
        path = 20*u+u**2-k*u**3/6
        slope = 20+2*u-k*u**2/2
        for radius in (15., 25., 1000.):
            for fn, key in ((np.sin, 'spherical'), (np.sinh, 'flat_or_open')):
                transverse = radius*fn(path/radius)
                data = m.T@transverse+s.T@(slope/(1+z)**2)
                rows = sky_shape.charts(z, data, cov*1.e-12, m, s)['pairs']
                assert any(row[key] is not None for row in rows)
                assert all(row[key] is None or row[key] <= k+1.e-10 for row in rows)


def test_volume_point_forces_a_turn_by_direct_row_number():
    from math import erfc
    z, data, cov, _, _ = early_sky.acoustic_data()
    study = sky_shape.turnover(*sky_shape.readings())
    saved = json.loads(Path(sky_shape.__file__).with_suffix('.json').read_bytes())['turnover']
    assert z[0] == study['near'] == .295 and z[-1] == study['far'] == 2.33
    assert study['family_bound'] == pytest.approx(5*erfc(3.6/np.sqrt(2))/2)
    assert study['family_bound'] < .001
    # Cancel the log factors algebraically. Constrain the cap from D_V directly.
    v = np.eye(len(z))[0]/np.cbrt(z[0]/(1+z[0])*np.sin(np.log1p(z[0]))**2)
    cap = data@v
    assert cap == pytest.approx(study['scaled_volume']/study['beta'])
    root = np.linalg.cholesky(cov)
    tails = []
    for i, row, stored in zip([2, 4, 6, 8, 10], study['centres'], saved['centres'], strict=True):
        assert z[i] == row['z'] == stored['z']
        a = (1+z[i])*np.eye(len(z))[i]
        far = (1+z[-2])*np.eye(len(z))[-2]
        bounds = []
        p = []
        for j, k in enumerate([a-v, np.eye(len(z))[-1]-v, a-far]):
            mean = k@data
            error = np.linalg.norm(root.T@k)
            for record in (row, stored):
                assert record['contrasts'][j] == pytest.approx(mean)
                assert record['se'][j] == pytest.approx(error)
            bounds.append(mean-3.6*error)
            p.append(erfc(mean/(np.sqrt(2)*error))/2)
        assert row['lower'] == pytest.approx(min(bounds))
        assert stored['lower'] == pytest.approx(min(bounds))
        assert row['tail'] == pytest.approx(max(p))
        assert (min(bounds) > 0) == (z[i] == .934)
        tails.append(max(p))
    assert study['adjusted_tail'] == pytest.approx(5*min(tails))
    assert saved['adjusted_tail'] == pytest.approx(.00055072224455)
    assert saved['centres'][2]['lower'] == pytest.approx(.046969614945)


def test_no_turn_on_monotone_rates_even_beyond_the_spherical_equator():
    z, _, cov, m, s = sky_shape.readings()
    near = .295
    u = np.log1p(np.r_[near, z])
    for slope in (-10., 0., 10.):
        rate = 30+slope*u
        path = 30*u+slope*u*u/2
        for fn, radius in ((np.sinh, 18.), (np.sin, 18.), (np.sin, 300.), (np.sin, 16.)):
            if fn == np.sin and radius <= 18:
                assert np.pi/2 < path[-1]/radius < np.pi
            transverse = radius*fn(path/radius)
            data = m.T@transverse[1:]+s.T@(rate[1:]/(1+z)**2)
            data[0] = np.cbrt(near*transverse[0]**2*rate[0]/(1+near))
            test = sky_shape.turnover(z, data, cov*1.e-14, m, s)
            assert all(row['lower'] <= 0 for row in test['centres'])
            # The near minimum includes the receiver at u=0, where S=30.
            assert test['scaled_volume']/test['beta'] >= min(30., rate[0], transverse[-1])


@pytest.mark.parametrize("include_volume", [False, True])
def test_same_observations_opposite_intermediate_changes(include_volume):
    z, data, _, m, s = sky_shape.readings()
    raw = json.loads(Path(sky_shape.__file__).with_suffix('.json').read_bytes())
    saved = raw['all_bins' if include_volume else 'profiles']
    transverse, radial = m@data, s@data
    if include_volume:
        z = np.r_[.295, z]
        u = np.log1p(z[0])
        first = data[0]*np.cbrt((1+z[0])/(z[0]*u*u))
        transverse = np.r_[u*first, transverse]
        radial = np.r_[first, radial]
    result = sky_shape.profiles(z, transverse, radial)
    for k in ('minimum', 'correction', 'tilt', 'mid_slopes'):
        np.testing.assert_allclose(result[k], saved[k])
    between = saved['between']
    assert between['z'] == pytest.approx(1.6728510162)
    np.testing.assert_allclose(between['radial'], [11.602793, 11.035466])
    a = np.r_[0., np.log1p(z)]
    rates = np.r_[radial[0], radial]
    # The polynomial has degree seven. Four nodes integrate it exactly.
    x, w = np.polynomial.legendre.leggauss(4)
    t = np.polynomial.Polynomial([0., 1.])
    step = 10*t**3-15*t**4+6*t**5
    bump = (t*(1-t))**3
    for side, sign in enumerate((-1, 1)):
        intervals = []
        for i, width in enumerate(np.diff(a)):
            y = rates[i]+(rates[i+1]-rates[i])*step+bump*(
                140*result['correction'][i]+sign*result['tilt'][i]*(2*t-1))
            for end in (0, 1):
                assert y(end) == pytest.approx(rates[i+end])
                for k in (1, 2):
                    assert abs(y.deriv(k)(end)) < 1.e-9
            assert np.min(y(np.linspace(0, 1))) >= result['minimum'] > 22
            assert y.deriv()(.5)/width == pytest.approx(result['mid_slopes'][side][i])
            assert sign*y.deriv()(.5) > 0
            intervals.append(width*(w@y((1+x)/2))/2)
        np.testing.assert_allclose(np.cumsum(intervals), transverse, atol=1.e-10, rtol=0.)
        if include_volume:
            v = np.cbrt(z[0]*intervals[0]**2*rates[1]/(1+z[0]))
            assert v == pytest.approx(data[0])
        point = (np.log1p(between['z'])-a[-2])/(a[-1]-a[-2])
        assert y(point)/(1+between['z']) == pytest.approx(between['radial'][side])


def test_bad_mean_or_calibration_is_rejected(monkeypatch):
    z, data, cov, m, s = sky_shape.readings()
    with pytest.raises(ValueError, match='denominator'):
        sky_shape.lower_ratio(m[1], s[1], data, 1.e6*cov)
    with pytest.raises(ValueError, match='positive'):
        sky_shape.profiles(z, 0.*(m@data), s@data)
    monkeypatch.setattr(early_sky.view.trial_booking, 'digest', lambda path: 'changed')
    with pytest.raises(ValueError, match='unexpected acoustic'):
        sky_shape.readings()
