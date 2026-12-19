"""Independent checks for the moving rate bound and the winding ambiguity."""
import json

import numpy as np
import pytest

from . import route_clock as rc


@pytest.fixture(scope='module')
def samples():
    return rc.group()


def test_probability_projection(samples):
    all_rows = samples[0]
    rows = all_rows[::53]
    radii = np.linspace(0, 4*np.pi, len(rows))
    lo, hi = rc.envelope(rows, radii)
    grid = rc.cf.plus(rows, radii*np.linspace(-1, 1, 7001)[:, None])
    assert np.all(grid >= lo-1.e-14) and np.all(grid <= hi+1.e-14)
    np.testing.assert_allclose(grid.min(axis=0), lo, atol=1.e-6)
    np.testing.assert_allclose(grid.max(axis=0), hi, atol=1.e-6)
    p = rc.cf.plus(rows, rc.RATE*rows['age'])
    q = np.clip(p, lo, hi)
    for r in [lo, hi]:
        assert np.all(r*p/q+(1-r)*(1-p)/(1-q) <= 1+1.e-12)
    loss = rc.advantage(rows, rc.RATE, radii, slack=0)
    np.testing.assert_allclose(np.exp(loss), np.where(rows['plus'], p/q, (1-p)/(1-q)))
    with pytest.raises(ValueError):
        rc.envelope(rows, -radii)


def test_integrated_deficit():
    # A clock moving on unequal pieces with waits and variable scale.
    for time in [.85, .95, 1.]:
        dt = time*np.array([.1, .5, .25, .15])
        speed = np.array([.8, .01, 0., .9999])
        scale = np.full(4, .998)
        scale[-1] += (1-dt@scale)/dt[-1]
        assert dt@(scale*np.sqrt(1-speed**2)) < rc.budget(1, dt@speed)
    np.testing.assert_allclose(rc.budget(1, .8, 1), .6)
    with pytest.raises(ValueError):
        rc.budget(1, 1)


def test_winding_on_every_leg(samples):
    rows = samples[0]
    # Two unobserved turns per rest period. The moving hand takes the
    # positive fraction u of each period with no extra turns.
    w = rc.RATE+4*np.pi
    u = rc.RATE/w
    v2 = 1-u**2
    assert u < .05
    for key in rc.travel.KEYS:
        d = rc.travel.read(key)
        i, j, wrap = rc.ev.edges(d)['hands'].T
        for name, fixed in [('cutoff_events', True), ('travel_chart', False)]:
            p = np.array(json.loads((rc.HERE/(name+'.json')).read_bytes())[key]['sites'], np.int64)
            dt = p[j, 3]-p[i, 3]
            dt = dt+840000*wrap if fixed else .845*(dt+1000000*wrap)
            dist2 = ((p[i, :3]-p[j, :3])**2).sum(axis=1)
            assert np.all(dt > 0) and np.all(399*dt**2 > 400*dist2)
            height2 = (v2*dt**2-dist2)/4
            fraction = np.sqrt(1-(height2+dist2/4)/(dt/2)**2)
            np.testing.assert_allclose(fraction, u, rtol=0, atol=1e-12)
    p = rc.cf.plus(rows, rc.RATE*rows['age'])
    for factor in (1, u):
        np.testing.assert_allclose(p, rc.cf.plus(rows, factor*w*rows['age']), atol=1.e-12)


def test_rate_cover_and_zero_wrap():
    c, lower = rc.calibration()
    assert c[0] == 0 and abs(c[-1]-2*np.pi) < 1.e-14 and lower[0] == lower[-1]
    assert lower.min() < 0 and lower[c >= 1].min() > 92
    assert abs(c[lower.argmin()]-rc.RATE) <= rc.cf.DT


def test_retiming_controls(samples):
    rows, caps, masks = samples
    assert np.all(caps['fixed'] <= caps['retimed']+1.e-10)
    assert np.all(caps['retimed'] <= caps['shorter'])
    record = rc.compare(rows, caps, masks)
    assert [record['counts'][k] for k in ('all', 'single', 'retained', 'lost')] == [7425,4390,2699,336]
    test = record['bounded'][str(rc.RATE)]
    assert 64.26 < test['original_steady']['all'] < 64.27
    assert 27.03 < test['fractional_steady']['all'] < 27.04
    assert 21.31 < test['retimed']['all'] < 21.32
    assert 1.45 < test['retimed']['retained'] < 1.47
    assert test['retimed']['origin_zero'] < 0 and test['retimed']['stayed'] < 0
    assert 7.80 < record['bounded']['0.6']['retimed']['all'] < 7.81
    assert 9.18 < record['two_percent'] < 9.19
    assert test['endpoints']['all'] < 1 and abs(test['line']['all']) < 1.e-6
    joint = record['common']
    assert 8.50 < joint['retimed']['bound'] < 8.51
    assert joint['retimed']['band'] == [.57,.58]
    assert joint['fixed']['bound'] > 11.56
    assert joint['1.05']['bound'] > np.log(20) > joint['1.1']['bound']
    assert max(joint[k]['bound'] for k in ('endpoints','retained')) < 0
