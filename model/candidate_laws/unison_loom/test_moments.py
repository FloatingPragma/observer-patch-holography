"""Reconstruct from endpoint gains and zonal polynomials in an independent frame."""
import json

import numpy as np
import pytest
from scipy.special import eval_legendre
from scipy.stats import t

from . import latency, moment_map as sky, moment_scale as scale


def compare(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k in a:
            compare(a[k], b[k])
    elif isinstance(a, list):
        assert len(a) == len(b)
        for x, y in zip(a, b):
            compare(x, y)
    elif isinstance(a, float):
        assert a == pytest.approx(b, rel=1.e-7, abs=1.e-8)
    else:
        assert a == b


def test_archive():
    for name, module in [('moment_map', sky), ('moment_scale', scale)]:
        compare(module.collect(), json.loads((sky.HERE/(name+'.json')).read_bytes()))


def test_hidden_words_and_copies():
    info, raw = sky.delivery('L2-7093')
    assert set(info) == {'partners', 'level', 'faces'}
    before = sky.meter(info, raw)
    raw[:, :, :3] = 255
    raw[:, :, -2:] = 255
    words = raw[:, :, 3:-2].view('<f8')
    words[:, :, 6:18] = np.nan
    words[:, :, :6] = np.concatenate((words[:, :, 3:6], words[:, :, :3]), axis=2)
    np.testing.assert_array_equal(before, sky.meter(info, raw))
    with pytest.raises(AssertionError):
        words[1, 3, 18] += 1
        sky.meter(info, raw)


def test_ratio_bound():
    for a, b in [(0., 0.), (4., -6.), (7., 3.), (-5., -7.), (1., -6.), (2.7, -2.2)]:
        points = np.geomspace(.0001, 1.e4, 10001)
        keep = np.abs(b-a*points) < sky.CUT*np.hypot(1, points)
        bounds = sky.positive_scale(a, b)
        if bounds:
            lo, hi = bounds
            assert np.all(points[keep] >= lo)
            if hi is not None:
                assert np.all(points[keep] <= hi)
            for k in bounds:
                if k:
                    assert abs(b-a*k) == pytest.approx(sky.CUT*np.hypot(1, k))
        else:
            assert not np.any(keep)


def polynomials(info):
    # Independent zonal basis from the addition theorem, arbitrary poles.
    x = sky.bearings(info)
    j = np.arange(32)
    z = 1-(2*j+1)/len(j)
    r = np.sqrt(1-z*z)
    poles = np.array([r*np.cos(j*2.4), r*np.sin(j*2.4), z])
    for ell in range(1, 7):
        u, s, _ = np.linalg.svd(eval_legendre(ell, x@poles), full_matrices=False)
        assert np.count_nonzero(s > 1.e-7) == 2*ell+1
        yield u[:, :2*ell+1]


def independent(key):
    info, _, _, j, o, c, _, _ = latency.packet(key)
    D = sky.balance.design(info)[0]
    delta = j.cumsum(axis=0)@D.T
    u = 1-np.array(info['initial_loads'])
    v = delta-u
    public, raw = sky.delivery(key)
    np.testing.assert_array_equal(delta, scale.transfers(raw))
    np.testing.assert_array_equal(sky.meter(public, raw), [o, c])
    P = list(polynomials(info))
    w = [D.T@p for p in P]
    W = np.column_stack(w)
    F = np.linalg.inv(W.T@W)
    n = (len(c)-1)//3
    data = (c[:-1]+o[1:])/2
    ctrl = ((o[1:]-c[:-1])/2)[n:len(data)-n]
    return w, P, W, F, data, ctrl, u, v, c, o


def test_identity_and_score_without_spherical_harmonics():
    archive = json.loads((sky.HERE/'moment_map.json').read_bytes())['primary']
    scores = []
    late = []
    for key in archive['records']:
        w, p, W, F, data, _, _, _, c, o = independent(key)
        # Matched filter through the projection on seam space.
        a = c[:21].mean(axis=0)@W@F@W.T
        scores.append(a/np.linalg.norm(a))
        late.append(o[22:43].sum(axis=0)/np.sqrt(63))
        # Independently minimize along the half-circle by a dense scan.
        aa, bb = data[:42].reshape(2, 21, -1).mean(axis=1)*np.sqrt(14)
        angle = np.linspace(0., np.pi/2, 10001)
        losses = []
        for d in w:
            x, y = aa@d, bb@d
            G = np.linalg.inv(d.T@d)
            co, si = np.cos(angle), np.sin(angle)
            losses.append(np.min((x@G@x)*si**2+(y@G@y)*co**2-2*si*co*(x@G@y)))
        ref = json.loads((sky.HERE/'moment_scale.json').read_bytes())['primary']['records'][key]
        np.testing.assert_allclose(losses, ref['rigid']['losses'], atol=1.e-5)
    np.testing.assert_allclose(np.array(late)@np.array(scores).T, archive['comparison']['late'],
                               atol=1.e-9)


def test_two_depths_and_growing_rival():
    block = json.loads((sky.HERE/'moment_scale.json').read_bytes())['primary']['records']
    for key, record in block.items():
        w, polys, W, F, data, ctrl, u, v, _, _ = independent(key)
        ref = record['relative']
        for row in ref['tests']:
            k = row['bound']
            ids = np.arange(row['labels'][0]-1, row['labels'][1])
            h = np.zeros_like(data[ids])
            for degree, (d, p) in enumerate(zip(w, polys), 1):
                G = np.linalg.inv(d.T@d)
                # Residualize the current term in the inverse covariance metric.
                b = (u+k**degree*v[ids])@p
                bG = b@G
                z = v[ids]@p
                zG = z@G-bG*((z*bG).sum(1)/(b*bG).sum(1))[:, None]
                contrast = (1-k**degree)*zG
                for ratio in (k, k*k):
                    zeta = ((u+ratio**degree*v[ids])@p*contrast).sum(1)
                    assert zeta.max() < 1.e-7
                h += contrast@d.T
            val = np.sum(data[ids]*h)
            variance = np.trace(h@(ctrl.T@ctrl/len(ctrl))@h.T)
            assert val/np.sqrt(variance) == pytest.approx(row['statistic'])
            assert t.sf(row['statistic'], len(ctrl))*16 < .05
        # Independent inverse-covariance readout of all four scale means.
        measured = record['internal']
        for group in measured['blocks']:
            ids = np.array(group['labels'])-1
            for i, ell in enumerate(measured['degrees']):
                d, p = w[ell-1], polys[ell-1]
                G = np.linalg.inv(d.T@d)
                s = (u+v[ids])@p
                h = ((s@G)@d.T)*(group['weights']/((s@G)*s).sum(1))[:, None]
                assert np.sum(h*data[ids]) == pytest.approx(group['estimates'][i])
                err = np.sqrt(np.trace(h@(ctrl.T@ctrl/len(ctrl))@h.T))
                assert err == pytest.approx(group['errors'][i])
        # Supplied equal strength does not prevent a common dilation.
        tgrid = np.linspace(0., 1., len(v))
        for i, p in enumerate(polys, 1):
            static = (u+v)@p
            expanded = np.exp(.7*i*tgrid)[:, None]*static
            np.testing.assert_allclose(expanded/np.exp(.7*i*tgrid)[:, None], static, atol=1.e-10)
