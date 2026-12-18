"""Audit Loom hand durations independently of the forward appointment loop."""
import json

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from ..chime import sphere
from ..unison_dwell.read import receive
from . import route_clock as rc


@pytest.fixture(scope='module')
def samples():
    return rc.sample()


def test_geodesic_by_fixed_momentum():
    # Integrate the extremal velocity v=P/sqrt(P^2+a^2) at constant momentum P.
    for q in [.999, 1., 1.001, 1.+1.e-10]:
        period, s, e = .88, .012, .74

        def scale(t):
            if q == 1:
                return 1/period
            return (q-1)/np.log(q)/(period+(q-1)*t)
        for r in [0., .3, .727]:
            def distance(p):
                return quad(lambda t:p/np.hypot(p, scale(t)), s, e)[0]
            p = brentq(lambda p:distance(p)-r, 0, 1000)
            expected = quad(lambda t:scale(t)**2/np.hypot(p, scale(t)), s, e)[0]
            tau, home = rc.durations(s, e, r*r, period, q)
            assert tau == pytest.approx(expected, abs=1.e-12)
            assert home == pytest.approx(quad(scale, s, e)[0], abs=1.e-12)
    with pytest.raises(ValueError):
        rc.durations(0, .5, .25, 1, 1)


def reverse_path(info, sites, codes, row):
    """Walk one sign backwards from each address using only its own slot list."""
    home = row['end']
    cursor = sites[home].copy()
    total = length = swaps = 0
    for t in range(row['write']-1, row['write']-1-row['age'], -1):
        cursor[3] = 1000000
        slot = 2
        while slot >= -1:
            if slot >= 0:
                other = info['partners'][home][slot]
                x = set(info['faces'][home]) & set(info['faces'][other])
                target = sites[320+info['edge_index'][tuple(sorted(x))]]
            else:
                target = sites[home]
            delta = cursor-target
            assert delta[3] > 0
            radius2 = delta[:3]@delta[:3]
            total += np.sqrt(delta[3]**2-radius2)
            length += np.sqrt(radius2)
            cursor = target.copy()
            if slot >= 0:
                w = int(codes[home, t, slot])
                if (w//27+w//9%3) % 2 and w//27 != w//3%3:
                    slot = info['partners'][other].index(home)
                    home = other
                    swaps += 1
            slot -= 1
    assert row['origin'] == home
    return total/1.e6, length/1.e6, swaps


def test_reverse_all_signs(samples):
    sites = json.loads((rc.HERE/'cutoff_events.json').read_bytes())
    for key, rows, clocks, _, _, lengths, (r2, t2) in samples[1]:
        info, _, _, _ = receive(rc.HERE/'records'/key)
        codes = sphere._codes(info).reshape(320, -1, 3)
        sides = {tuple(sorted((a, b))) for f in info['faces'] for a, b in zip(f, f[1:]+f[:1], strict=True)}
        info['edge_index'] = {x:i for i, x in enumerate(sorted(sides))}
        p = np.asarray(sites[key]['sites'], np.int64)
        checks = np.array([reverse_path(info, p, codes, row) for row in rows])
        np.testing.assert_allclose(checks[:, 0], clocks[:, 0], atol=1e-12, rtol=0)
        np.testing.assert_allclose(checks[:, 1], lengths[:, 0], atol=1e-12, rtol=0)
        assert checks[:, 2].max() > 1
        assert np.all(checks[rows['stay'], 2] == 0)
        assert 400*r2 < 399*t2


def test_probability_projection(samples):
    theta, blocks = samples
    rows = blocks[0][1][::7]
    radii = np.linspace(0, 4*np.pi, len(rows))
    lo, hi = rc.envelope(rows, radii)
    grid = rc.cf.plus(rows, radii*np.linspace(-1, 1, 7001)[:, None])
    assert np.all(grid >= lo-1.e-14) and np.all(grid <= hi+1.e-14)
    np.testing.assert_allclose(grid.min(axis=0), lo, atol=1.e-6)
    np.testing.assert_allclose(grid.max(axis=0), hi, atol=1.e-6)
    p = rc.cf.plus(rows, theta*rows['age'])
    q = np.clip(p, lo, hi)
    for r in [lo, hi]:
        assert np.all(r*p/q+(1-r)*(1-p)/(1-q) <= 1+1.e-12)
    with pytest.raises(ValueError):
        rc.envelope(rows, -radii)


def test_retiming_and_tied_rate(samples):
    th, blocks = samples
    for _, rows, times, _, _, lengths, _ in blocks:
        a = rows['age']
        assert np.all(times[:, :3] <= rc.budget(a, lengths[:, 0])[:, None]+1.e-12)
        assert np.all(lengths[:, 1] <= lengths[:, 0]+1.e-12)
        factor = .05
        np.testing.assert_allclose(rc.cf.plus(rows, (th/factor)*(a*factor)),
                                   rc.cf.plus(rows, a*th), atol=1.e-14)
    with pytest.raises(ValueError):
        rc.budget(1, 1)


def test_detour_each_leg():
    # Build two sublegs meeting at the time midpoint. The transverse
    # midpoint height is real even on the shortest return period.
    v2 = 399/400
    for key in rc.ev.KEYS:
        data = rc.chart(key)
        d, start, end, wrap, r2, _ = data
        s = start/rc.ev.UNIT
        for b, q in rc.CHARTS.values():
            periods = b*q**np.arange(len(d.stock))[:, None]
            e = end/rc.ev.UNIT+periods*wrap
            mid = (s+e)/2
            height2 = (v2*(e-s)**2-r2/rc.ev.UNIT**2)/4
            assert np.min(height2) > 0
            subleg2 = height2+r2/(4*rc.ev.UNIT**2)
            elapsed = np.zeros_like(height2)
            for x, y in [(s, mid), (mid, e)]:
                _, home = rc.durations(x, y, subleg2, periods, q)
                elapsed += home*np.sqrt(1-subleg2/(y-x)**2)
            _, full = rc.durations(s, e, r2/rc.ev.UNIT**2, periods, q)
            np.testing.assert_allclose(elapsed, .05*full, atol=1e-12, rtol=0)


def test_clock_controls(samples):
    out = rc.compare(*samples)
    assert [out['counts'][k] for k in ('all', 'single', 'retained', 'lost')] == [5272,3044,1908,320]
    for name, value in zip([*rc.CHARTS, 'line'], [61.4866,62.153,103.603,-.005], strict=True):
        bound = out['direct'][name]
        assert bound['lower'] <= bound['sampled']
        assert abs(bound['lower']-value) < .002
    test = out['bounded'][str(samples[0])]
    assert all(test[k]['retained'] > 8.5 for k in rc.CHARTS)
    assert all(test[k]['no_swap'] < 1 and test[k]['home_zero'] < 1 for k in rc.CHARTS)
    assert 20.24 < test['retimed']['all'] < 20.25
    assert test['retimed']['retained'] < 2.46 and test['shorter']['all'] > 7.19
    assert test['endpoints']['all'] < 1 and abs(test['line']['all']) < 1.e-6
    assert 8.69 < out['bounded']['0.6']['retimed']['all'] < 8.70
    assert min(out['bounded']['0.8'][k]['all'] for k in rc.CHARTS) > 8.24
