"""Check angular fluctuations, exchanged signs and hand feedback independently."""
from math import pi, sqrt

from flint import arb, ctx
import numpy as np
import pytest

from ..unison import candidate
from . import clock, contact, feedback, paired, partner, spacing, thermal
from .clock import HERE
from .test_thermal import MANIFEST, compare, design, saved


def routes(info, basis):
    # Replay the other legal layering and the second endpoint's account.
    visits, pairs, order, _, _ = candidate.appointments(info)
    words = spacing.sphere._codes(info).reshape(len(visits), -1, 3).astype(int)
    track = np.zeros((info['passes'], len(visits), 8))
    count = 0
    for ids, i, j, _, b in spacing.sphere._layers(pairs, visits):
        w = words[j, :, b].T
        changed = w//27 != w//3 % 3
        odd = (w//27 + w//9 % 3) % 2 == 1
        t, col = np.where(changed & odd)
        count += len(t)
        delta = basis['P'][order[ids[col]]]
        x, y = i[col], j[col]
        track[t, x], track[t, y] = track[t, y]-delta, track[t, x]+delta
    return count, track


def variance(k, alpha, action, length):
    # Propagate two by two, adding independent disturbances at each contact.
    C = action*thermal.field.quiet(k)
    M = np.array([[1-(k/3)**2, 1/3], [-k*k/3, 1]])
    v = []
    for _ in range(length):
        C[0, 0] += 3*action**2
        v.append(C[0, 0])
        C[1, 1] += 3*(action*k)**2/alpha
        C = M@C@M.T
        C[0, 0] += 3*action**2
    return np.array(v)


def thermal_pair(theta, u):
    # Direct substitution loses about 28 decimal places at the fastest rate.
    with ctx.workprec(224):
        z = arb(float(theta))/(2*arb(float(u)))
        g = (-z).exp()
        diagonal = z.cosh()/(6*z.sinh())
        cross = 1/(6*z.sinh())
        a = (1+g*g)*diagonal
        b = 2*g*cross
        compare(paired.scales(theta, u), dict(difference=float(2*(diagonal-cross)),
                reverse=float(2*(diagonal+cross)), independent=float(2*diagonal)))
        return float(a-b), float(a+b)


@pytest.mark.parametrize('key', MANIFEST)
def test_propagation(key):
    info, tape, _, pair = spacing.receive(HERE/'records'/key)
    assert pair == MANIFEST[key]['receipts']
    b, r = thermal.band_inputs(info, tape)
    count, path = routes(info, b)
    got, actual = feedback.paths(info, b)
    assert got == count
    np.testing.assert_allclose(actual, path, atol=1.e-13)
    moving, scaled = contact.paths(info, b)
    np.testing.assert_allclose(scaled, 5*path[0]/6, atol=1.e-13)
    data = clock.observations(key, pair)
    d = data[(data['write'] == 1) & moving[data['receiver']]]
    p = clock.chance(d, clock.LOW, clock.RHO*clock.LOW)
    prob = np.where(d['plus'], p, 1-p)
    base = abs(d['poly'][:, 0] + d['poly'][:, 1]*np.exp(-1j*clock.LOW))**2+abs(d['high'])**2
    assert (prob-base)@(d['plus']-base) == pytest.approx(saved('contact')['panels'][key]['score'])
    for name, u in paired.RATES.items():
        stored = saved('partner')['panels'][key][name]
        total, change, gain = np.zeros(len(path)), 0., 0.
        for i, band in enumerate(thermal.BANDS):
            k, alpha = b['k'][band][0], b['alpha'][band][0]
            a, rev = thermal_pair(2*np.arcsin(k/6), u)
            assert a == pytest.approx(stored['actions'][i], abs=1.e-25, rel=1.e-12)
            reverse = rev*thermal.field.quiet(k)[1, 1]
            assert reverse == pytest.approx(stored['limits'][i], rel=1.e-12)
            total += variance(k, alpha, a, len(path))*(path[:, :, band]**2).sum((1, 2))
            U = design(k, alpha, len(path))
            _, V = thermal.field.response(len(path), k, alpha)
            block = a*U@U.T + a*a*V@V.T
            y = r[:, band]
            change += y.shape[1]*np.sum(block**2)
            lam, vec = np.linalg.eigh(block[:len(y), :len(y)])
            assert lam.min() > -1.e-10
            gain += .5*((lam/(1+lam))@np.sum((vec.T@y)**2, axis=1)
                        -y.shape[1]*np.log1p(lam).sum())
        assert stored['frobenius2'] == pytest.approx(change, rel=1.e-10, abs=1.e-30)
        assert stored['gain'] == pytest.approx(gain, abs=1.e-10)
        bound = saved('feedback')['panels'][key]['transport'][name]
        assert 5/12*np.sqrt(total).sum() == pytest.approx(bound, rel=1.e-10)


def test_shared_gaussian():
    # Conditional Bernoulli variances plus the variance of the conditional mean.
    w = np.array([.18, -.2, .1])
    b = np.array([.36, .39, .51])
    c = w + 1j*np.array([.08, .07, -.27])
    r = np.array([[.4, -.6], [.5, .2], [-.3, .7]])
    x, weight = np.polynomial.hermite.hermgauss(24)
    z = np.stack(np.meshgrid(x, x)).reshape(2, -1)*sqrt(2)
    p = b[:, None] + (c[:, None]*np.exp(1j*r@z)).real
    q = np.outer(weight, weight).ravel()/pi
    m = w@(p-b[:, None])
    v = (w*w)@(p*(1-p)) + (m-m@q)**2
    expected = contact.moments(b, c, w, r)
    assert expected['mean'] == pytest.approx(m@q, abs=1.e-13)
    assert expected['variance'] == pytest.approx(v@q, abs=1.e-13)


def test_all_reports():
    for module in (paired, partner, contact, feedback):
        compare(module.report(), saved(module.__name__.split('.')[-1]))
    item = saved('contact')['groups']['all']
    assert item['signs'] == 714
    assert item['predictions']['F30']['one_side']['cantelli'] < .0061
    assert item['predictions']['F30']['opposite_tail'] < 3.e-209
    out = saved('feedback')
    assert out['exchanges'] == 6307
    assert out['rates']['F30']['total'] < .032
    assert out['rates']['F60']['total'] < 2.e-5
