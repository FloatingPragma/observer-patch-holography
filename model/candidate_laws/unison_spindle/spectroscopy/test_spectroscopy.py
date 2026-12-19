"""Cross-check the angular forecast and the drive-free electric comparison."""
import json
from pathlib import Path

import numpy as np
from numpy.polynomial import polynomial as poly
import pytest

from ...unison_loom import facets, relativity as kg
from . import bands, drive, extra, impulse, profile, spatial


def test_chart_inputs_and_symbol():
    raw = spatial.chart()
    only = {key:dict(mu=raw[key]['mu']) for key in ('4', '5')}
    for level in (4, 5):
        mu = np.repeat(raw[str(level)]['mu'], facets.MULTIPLETS)
        k = spatial.proposal(level, only)['finite']
        np.testing.assert_allclose(k**2*4**level*2/3, mu)
    # Average the six exact wave directions over a complete turn.
    dots = np.cos(2*np.pi*np.arange(32)/32)
    assert 6*(dots**2).mean() == pytest.approx(3.)
    assert 6*(dots**4).mean()/24 == pytest.approx(3/32)
    assert 6*(dots**6).mean()/720 == pytest.approx(1/384)
    k = spatial.proposal(2, only)['finite']
    assert spatial.intercept(k)['intercept'] == pytest.approx(.008296928, abs=1.e-8)
    np.testing.assert_array_equal(k, spatial.proposal(2, raw)['finite'])


def test_disclosed_packet_and_projection():
    key, info, tape = next(bands.archived())
    contrast = tape['lo'][0]-tape['hi'][0]
    packet = drive.disclosed(info, contrast, 24)
    assert set(packet) == {'layout', 'contrast', 'current'}
    assert set(packet['layout']) == {'level', 'faces', 'neighbors', 'partners', 'ballots'}
    assert len(packet['current']) == 24
    meters, inst = impulse.readings(info, tape)
    np.testing.assert_allclose(np.array(packet['current'])@inst['P'], meters['flux'][:24],
                               atol=1.e-11, rtol=0.)
    # An opening common shift, final signs and loop answers cannot enter.
    blank = dict(info, seed=121, final_loads=[])
    assert drive.disclosed(blank, contrast, 24) == packet
    assert len(meters['loop']) == info['passes']


def test_emitter_impulse_and_polarization_tie():
    rng = np.random.default_rng(814)
    k = np.array([.7, 1.4, 2.])
    x0 = rng.normal(size=3)
    j, m = rng.normal(size=(2, 20, 3))
    expected = kg.propagate(x0, j, m, k).reshape(20, 3, 3)
    # Change the restoring coefficient while keeping the observed electric
    # impulse coefficient fixed. A free polarization can absorb any change.
    for omega2 in (np.zeros_like(k), k*k, k*k+.7):
        x, p = x0, np.zeros_like(k)
        for t, (flux, response) in enumerate(zip(j, m, strict=True)):
            other = response+(k*k-omega2)*x/k
            loop = omega2*x/k+other
            after = p+flux-kg.H*k*loop
            np.testing.assert_allclose([p, loop, after], expected[t], atol=1.e-12)
            x, p = x+kg.H*after, after


@pytest.mark.parametrize('initial', [False, True])
def test_whitened_loop_allowing_unknown_initial_field(initial):
    rng = np.random.default_rng(4813)
    n = 20
    A, s, B = impulse.rotate(n, initial)
    np.testing.assert_allclose(A@(np.eye(n)+float(initial))@A.T, np.eye(n), atol=1.e-12)
    np.testing.assert_allclose(A@np.tri(n)@B.T, np.diag(s), atol=1.e-12)
    g = .33
    start = rng.normal(size=3) if initial else np.zeros(3)
    transfer, loop = rng.normal(size=(2, n, 3))
    alpha = np.array([.52, .6, .7])
    after = start+np.cumsum(transfer-g*loop, axis=0)
    before = np.vstack([start, after[:-1]])
    x, y, d = impulse.channels(before, after, loop, transfer, alpha, initial)
    np.testing.assert_allclose(y, g*d*x, atol=1.e-12)
    x += rng.normal(size=x.shape)
    y += rng.normal(size=y.shape)
    num, var = impulse.coefficients(x, y, d, g)
    w = d/(1+(g*d)**2)**2
    for gain in np.linspace(0., 2., 19):
        u, v = y-gain*d*x, x+gain*d*y
        assert np.sum(w*u*v) == pytest.approx(poly.polyval(gain, num))
        assert np.sum(w*w*v*v*(1+(gain*d)**2)) == pytest.approx(poly.polyval(gain, var))
    accepted = impulse.interval(num, var)
    for gain in np.linspace(0., 2., 101):
        if abs(impulse.score(num, var, gain)) <= impulse.LIMIT:
            assert any(a <= gain <= b for a, b in accepted)


def test_sign_reversal_and_no_signal():
    # Keep both accepted pieces when the characteristic polynomial has two roots.
    keep = impulse.interval(np.array([.75, -2., 1.]), np.array([1.e-7, 0., 0., 0., 0.]))
    assert len(keep) == 2
    for (a, b), z in zip(keep, (.5, 1.5), strict=True):
        assert a <= z <= b
    assert impulse.interval(np.zeros(3), np.ones(5)) == [[0., 2.]]


@pytest.mark.parametrize('fixed', [True, False])
def test_profile_uses_entire_circle(fixed):
    rng = np.random.default_rng(413)
    settings = {'k':np.linspace(.52, 1.6, 24), 'alpha':np.linspace(.4, .7, 24)}
    data = dict(x0=rng.normal(size=24), j=rng.normal(size=(24, 24)), m=rng.normal(size=(24, 24)))
    observed = rng.normal(size=(72, 24))
    reader = profile.Profile()
    reader.add(data, observed, settings, fixed, settings['k'])
    a = profile.coefficients(reader.samples[0])
    angles = rng.uniform(0., np.pi, 137)
    expected = profile.losses(profile.gains(angles, 0., 1/kg.H), data, observed, settings, fixed)
    np.testing.assert_allclose(profile.value(a, angles), expected, atol=1.e-5, rtol=1.e-9)
    gain = settings['k']
    direct = kg.propagate(**data, k=gain)
    weight = np.ones_like(observed)
    weight[1::3] /= settings['alpha']
    cost = .5*kg.S*np.sum(weight*(observed-direct)**2, axis=0)
    forecast = profile.losses(gain, data, observed, settings, fixed)
    np.testing.assert_allclose(np.diag(forecast), cost, rtol=1.e-10)
    reader.report(gain, .01)
    with pytest.raises(ValueError):
        reader.add(dict(data, j=np.zeros((25, 24))), observed, settings, fixed, settings['k'])


def test_separated_profile_and_intersection():
    coefficient = np.array([profile.LIMIT, 0., -1.])
    arcs = profile.intervals(coefficient)
    assert len(arcs) == 2
    assert arcs[0, 0] == 0.
    assert arcs[1, 1] == pytest.approx(2/kg.H)
    angles = np.linspace(0., np.pi, 8001)
    good = profile.value(coefficient, angles) <= profile.LIMIT
    for k in profile.gains(angles)[good]:
        assert any(lo <= k <= hi for lo, hi in arcs)
    assert profile.intersect([[0., .1], [.2, .4]], [[.05, .3]]) == [[.05, .1], [.2, .3]]


@pytest.mark.parametrize('fixed', [True, False])
def test_added_gap_score_matches_direct_mechanics(fixed):
    rng = np.random.default_rng(108)
    k = spatial.proposal(2, spatial.chart())['finite']
    inst = dict(k=k*.99, alpha=np.linspace(.52, .66, 24))
    data = dict(x0=rng.normal(size=24), j=rng.normal(size=(48, 24)), m=rng.normal(size=(48, 24)))
    y = rng.normal(size=(144, 24))
    totals = extra.compare(k, data, y, inst, fixed)
    observed = extra.result(totals)
    assert observed['n'] == 48*3*15
    for i, shift in enumerate((0., extra.GAP)):
        trial = 2*np.sin(.5*kg.H*np.sqrt(profile.frequency2(k)+shift))/kg.H
        direct = np.diag(profile.losses(trial, data, y, inst, fixed))[:15]
        assert totals[i+2] == pytest.approx(2*direct.sum(), rel=1.e-10)
    r = observed['tests']
    assert r['finite']['z']+r['added']['z'] == pytest.approx(observed['separation'])


def test_report_checks_and_frozen_controls():
    r = json.loads((Path(__file__).parent/'report.json').read_bytes())
    for name in ('earlier', 'prospective'):
        group = r[name]
        assert group['early_error'] < 1.e-6
        assert group['numerical'] < 1.e-7
        assert not group['rejected']
        for field in ('finite', 'finite_classical'):
            for degree, band in enumerate(group['tests'][field], 1):
                assert band['n'] == (2*degree+1)*3*group['reports']
                assert min(band['upper'], band['two_sided']) > .01/8
        for field in ('round', 'facets'):
            for band in group['tests'][field][2:]:
                assert band['toward_mesh'] > 5.
    earlier = json.loads((Path(bands.__file__).parents[1]/'field_transfer.json').read_bytes())
    previous = earlier['groups']['check']['whole_third']
    for label, key in [('field', 'round'), ('facets_5', 'facets')]:
        fresh = r['earlier']['tests'][key][2]
        assert fresh['toward_mesh'] == pytest.approx(previous[label]['toward_mesh'], abs=1.e-7)
    assert r['chart'] == spatial.CHART
    assert r['loop']['reports']-r['loop']['later'] == r['prospective']['reports']
    for window in r['loop']['scale'].values():
        assert any(lo <= 1 <= hi for lo, hi in window['intervals'])
    for tests in r['loop']['tests'].values():
        for row in tests:
            assert abs(row['zero']) > r['loop']['limit']
            assert max(abs(row[k]) for k in ('native', 'proposal')) < r['loop']['limit']
    for summary in r['prospective']['scans'].values():
        assert any(lo <= 0. < extra.GAP <= hi for lo, hi in summary['shared'])
    for law, row in r['hands']['laws'].items():
        group = row['phase']
        assert (group['01'][0][1] < group['00'][0][0]) == (law == 'spindle')
        assert any(a <= 0 <= b for a, b in row['matched'])


def test_extra_readings_and_boundaries():
    r = json.loads(Path(extra.__file__).with_suffix('.json').read_bytes())
    assert r['gap'] == extra.GAP
    assert r['kernel'] == drive.standalone.KERNEL
    assert r['early_error'] < 1.e-6
    for name, result in r['results'].items():
        assert result['n'] == 48015
        first, second = [result['tests'][k] for k in ('finite', 'added')]
        assert result['log_gain'] == pytest.approx((second['chi2']-first['chi2'])/2)
        assert first['z']+second['z'] == pytest.approx(result['separation'])
        assert not first['reject']
        assert second['reject'] == (name == 'fixed')
        assert second['reject'] == (min(second['upper'], second['two_sided']) < .01/8)
