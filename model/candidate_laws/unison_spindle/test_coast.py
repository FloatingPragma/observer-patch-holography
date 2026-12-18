"""Cross-check proper times and every scored sign without tracing the packed paths."""
import json
from math import log

import numpy as np
import pytest

from ..chime import ports, sphere
from ..unison_loom import balance, connection, reader
from . import clock, coast, detours
from .clock import HERE, LOW, RHO, STOP

SAVED = json.loads((HERE/'coast.json').read_bytes())
FREE = json.loads((HERE/'detours.json').read_bytes())


def integrate(key, mesh, q, s, steps):
    # Rebuild times from each address's neighbour list, then use conserved
    # comoving momentum and numerical proper-time quadrature on each leg.
    sites = np.array(json.loads((coast.radar.cutoff_events.HERE/'cutoff_events.json')
                               .read_bytes())[key]['sites'])*1.e-6
    x = np.zeros((mesh.n, 5, 4))
    x[:, 0] = x[:, -1] = sites[:mesh.n]
    for e, (i, j) in enumerate(mesh.pair):
        x[i, mesh.slot[e, 0]+1] = x[j, mesh.slot[e, 1]+1] = sites[mesh.n+e]
    x *= s
    length = np.linalg.norm(np.diff(x[:, :, :3], axis=1), axis=-1)
    b = (1 if q <= 1 else .84)*np.power(q, np.arange(steps))[:, None, None]
    times = x[None, :, :, 3]+(1-s)*b
    times[:, :, -1] = b[:, :, 0]
    h = -log(q)
    w = h*b/(1-q) if h else b
    inv = w-h*times
    a, z = inv[:, :, :-1], inv[:, :, 1:]
    delta = np.diff(times, axis=2)
    # Bisection on the magnitude of the conserved spatial momentum.
    lo, hi = np.zeros_like(a), np.full_like(a, 1.e4)
    for _ in range(55):
        p = (lo+hi)/2
        dist = delta*p*(a+z)/(np.hypot(1, p*a)+np.hypot(1, p*z))
        lo, hi = np.where(dist > length, lo, p), np.where(dist > length, p, hi)
    assert np.max(abs(dist-length)) < 1.e-10
    elapsed = np.zeros_like(delta)
    for t, weight in zip(*np.polynomial.legendre.leggauss(5)):
        u = (a*(1-t)+z*(1+t))/2
        elapsed += weight*delta/(2*u*np.hypot(1, p*u))
        elapsed[:, :, :1] += weight*(1-s)*b/(2*(w-h*(1-s)*b*(t+1)/2))
    return elapsed


def direct(info, tape, signs, durations):
    """Independent full hand, spectral link update and separate clock on each leg."""
    mesh = reader.layout(info)
    drive = connection.Mesh(info)
    flux = balance.observations(info, tape, signs)[2]
    codes = sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    electric = np.zeros((len(mesh.pair), 5, 5), complex)
    hand = np.tile(reader.RESET, (len(durations), mesh.n, 1))
    age = np.zeros(hand.shape[:2])
    out = np.zeros((len(durations), durations.shape[1], mesh.n, 2))
    def advance(i, span):
        age[:, i] += span
        v = hand[:, i, :3]
        fixed = (v @ ports.N[1])[..., None]*ports.N[1]
        hand[:, i, :3] = fixed+(v-fixed)*np.exp(-1j*LOW*span[..., None])
        hand[:, i, 3:] *= np.exp(-1j*LOW*RHO*span[..., None])

    for k in range(durations.shape[1]):
        z = np.expm1(1j*(tape['lo'][k]-tape['hi'][k])/np.sqrt(12))[:, None, None]
        pulse = np.eye(5)+z*ports.P[mesh.port]+z.conj()*ports.Q[mesh.port]
        if k == 0:
            link = pulse
        word = codes[mesh.pair[:, 1], k, mesh.slot[:, 1]]
        swap = (flux[k] != 0) & ((word//27+word//9 % 3) % 2 == 1)
        for edges in mesh.visits:
            a, b = mesh.pair[edges].T
            for i, slot in zip((a, b), mesh.slot[edges].T):
                advance(i, durations[:, k, i, slot])
            f = pulse[edges] @ hand[:, a, :, None]
            g = connection.adj(pulse[edges]) @ hand[:, b, :, None]
            moves = swap[edges, None, None]
            hand[:, a] = np.where(moves, connection.adj(link[edges]) @ g, f)[..., 0]
            hand[:, b] = np.where(moves, link[edges] @ f, g)[..., 0]
            i, j = mesh.pair[edges[swap[edges]]].T
            age[:, i], age[:, j] = age[:, j], age[:, i]
        advance(np.arange(mesh.n), durations[:, k, :, 3])
        val = hand[:, :, 0]+np.where(np.arange(mesh.n) % 2, -1j, 1)*hand[:, :, 3]
        out[:, k, :, 0] = abs(val)**2/2
        out[:, k, :, 1] = age
        ask = np.flatnonzero(signs[k])
        hand[:, ask], age[:, ask] = reader.RESET, 0.
        link, electric = drive.step(link, electric, flux[k])
    return out


@pytest.mark.parametrize('key', SAVED)
def test_predictions(key):
    info, tape, signs, _ = coast.radar.receive(HERE/'records'/key)
    data, charts = coast.prepare(key)
    d = data[0]
    ref = clock.chance(d, LOW, LOW*RHO)
    assert len(d) == SAVED[key]['signs'] == FREE[key]['signs']
    assert abs(np.log(ref).sum()-SAVED[key]['nominal']) < 1.e-6
    shape = (min(STOP, len(signs)), len(info['faces']), 4)
    maximum = detours.envelope(charts[1])
    times = [maximum.reshape(shape)/2]
    mesh = reader.layout(info)
    for chart, fit, fixed in zip(charts, SAVED[key]['charts'], FREE[key]['exact_chart'], strict=True):
        assert chart.ratio == fit['q'] == fixed['q']
        assert abs(chart.floor-fit['minimum_scale']) < 1.e-10
        full = integrate(key, mesh, chart.ratio, 1., shape[0])
        assert np.allclose(full.ravel(), chart.elapsed(1.)[0], atol=1.e-10, rtol=0.)
        assert np.allclose(integrate(key, mesh, chart.ratio, .01, shape[0]).ravel(),
                           chart.elapsed(.01)[0], atol=1.e-10, rtol=0.)
        times.append(full)
        for s in (.995, .9975, 1.):
            assert np.all(chart.elapsed(s)[0] <= maximum)
        for tag, s, moving in [('flight', 1., True), ('timing', 1., False), ('reduced', .01, True)]:
            p, _, t = coast.predict(data, chart, s, moving)
            assert abs(np.log(ref/(p+coast.ALLOWANCE)).sum()-fit[tag]) < 1.e-5
            if not moving:
                assert np.max(abs(t-d['age'])) < 1.e-9
        assert fit['flight'] > 130 and fit['timing'] > log(20) > abs(fit['reduced'])
        assert np.max(abs(coast.predict(data, chart, 0.)[0]-ref)) < 1.e-8
        bound = detours.score(d, *detours.interval(data, full.ravel()))
        assert abs(bound['log_e']-fixed['log_e']) < 1.e-4
        assert fixed['log_e'] > log(20)
        for name in ('rate', 'scale'):
            assert fit[name]['lower'] >= log(20)
    check = direct(info, tape, signs, np.array(times))[:, d['write']-1, d['receiver']]
    for j, chart in enumerate(charts):
        p, _, t = coast.predict(data, chart, 1.)
        assert np.max(abs(t-check[1+j, :, 1])) < 1.e-8
        plus = check[1+j, :, 0]
        assert np.max(abs(p-np.where(d['plus'], plus, 1-plus))) < 1.e-7
    # Compute end probabilities at the angular limits without using arcsine.
    c, u = check[0].T
    angle = np.minimum(np.pi/2, LOW*RHO*u/2)
    x = np.maximum(0., np.sqrt(c)*np.cos(angle)-np.sqrt(1-c)*np.sin(angle))**2
    y = 1-np.maximum(0., np.sqrt(1-c)*np.cos(angle)-np.sqrt(c)*np.sin(angle))**2
    low, high = detours.interval(data, maximum)
    assert np.max(abs(low-np.maximum(0., x-coast.ALLOWANCE))) < 1.e-7
    assert np.max(abs(high-np.minimum(1., y+coast.ALLOWANCE))) < 1.e-7
    out = detours.score(d, low, high)
    saved = FREE[key]['family']
    assert np.allclose(saved['rows'], out['rows'], atol=1.e-6, rtol=0.)
    assert abs(out['log_e']-saved['log_e']) < 1.e-5 and out['log_e'] > log(20)
    assert len(out['rows']) == saved['informative']
    assert detours.score(d, np.zeros(len(d)), np.ones(len(d)))['log_e'] == 0.


def test_derivatives_and_interval_cover():
    data, charts = coast.prepare('L2-6093')
    ref = clock.chance(data[0], LOW, LOW*RHO)
    for chart in charts:
        for rate in (True, False):
            def calc(x):
                if rate:
                    return coast.predict(data, chart, 1., low=x, vary_rate=True)
                return coast.predict(data, chart, x)
            v, h = .921, 1.e-6
            fd = (calc(v+h)[0]-calc(v-h)[0])/(2*h)
            assert np.max(abs(fd-calc(v)[1])) < 1.e-6
            if rate and chart.ratio != .999:
                continue
            boxes = coast.cover(data, chart, ref, rate=rate)
            assert boxes[0][0] <= (0 if rate else chart.floor)
            assert boxes[-1][1] == (2*np.pi if rate else 1.)
            assert all(a[1] == b[0] for a, b in zip(boxes, boxes[1:]))
            assert min(x[2] for x in boxes) >= log(20)
