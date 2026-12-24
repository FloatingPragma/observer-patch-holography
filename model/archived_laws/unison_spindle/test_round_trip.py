"""Physical inputs, alternatives, clock signs and timing checks for the field exchange."""
from itertools import product
from math import log

import numpy as np
import pytest

from ..chime import ports, sphere
from ..unison.candidate import appointments
from ..unison_loom import balance, connection, reader
from ..unison_loom.test_late_signal import visit
from . import clock, launch_radius, relay_hand, relay_range, round_trip as rt, sender_hand
from .test_thermal import MANIFEST, compare, saved


def data(key):
    info, tape, signs = rt.receive(key, MANIFEST[key]['receipts'])
    _, p = rt.prepare(info, tape['lo']-tape['hi'])
    return info, tape, signs, p


@pytest.mark.parametrize('key', [k for k in MANIFEST if k.startswith('L2')])
def test_legal_pair_orbit(key):
    info, tape, _, p = data(key)
    m = p['mesh']
    labels = list(product(range(8), repeat=2))
    book = np.array([rt.inputs(p, a, b)[1] for a, b in labels])
    bits = np.tile((tape['lo'][:rt.END] > tape['hi'][:rt.END]), (len(book), 1, 1))
    for j, (a, b) in enumerate(labels):
        bits[j, 0, p['source']] = rt.WORDS[a]
        bits[j, p['k']-1, p['edges']] = rt.WORDS[b]
    # Rebuild all 64 transfer histories under both legal schedules.
    visits, pairs, index, _, _ = appointments(info)
    assert set(m.pair[p['source']].ravel()) == {p['home'], *info['partners'][p['home']]}
    assert len(set(p['ends'].ravel())) == 6
    for e, ends in zip(p['edges'], p['ends'], strict=True):
        for h in m.pair[e]:
            assert set(ends) <= set(info['faces'][h])
    for reverse in (False, True):
        layers = sphere._layers(pairs, visits, reverse)
        loads = np.tile(info['initial_loads'], (len(book), 1)).astype(int)
        for t in range(rt.END):
            np.testing.assert_array_equal(visit(layers, index, loads, bits[:, t]), book[:, t])
            flags = (loads == 0).any(axis=1).astype(int)+2*(loads == 2).any(axis=1)
            assert (flags == info['stop_flags'][t+1]).all()
        np.testing.assert_array_equal(loads, np.broadcast_to(loads[0], loads.shape))


def test_words():
    out = rt.report()
    compare(out, saved('round_trip'))
    for leg in ('outward', 'inward'):
        assert out[leg]['assignments'] == 4096
        assert out[leg]['tail'] == 3
    assert out['earlier']['24']['tail'] == 1768


def test_received_charts():
    out = relay_range.report()
    reference = saved('relay_range')
    assert out['max_sd'] < .044
    for key, r in out['histories'].items():
        d = np.array(r['lags'])
        t = np.array(r['epochs'])
        for h in (.0001, .1, 1.):
            # Set the free epochs to satisfy all three central pairs.
            # Check whether the same epochs work between relays.
            x = np.exp(-h*t)
            c = np.exp(-h*d)
            u = (1+x*c[0])/(x+c[0])
            directed = x[:, None]*(u[:, None]-c*u[None, :])/h
            assert np.max(abs(directed-directed.T)) > 1.e-8
        for row in [r, reference['histories'][key]]:
            for label, chart in row['charts'].items():
                v = np.array(chart.pop('positions'))
                assert np.linalg.matrix_rank(v) == int(label)
                length = np.linalg.norm(v[:, None]-v[None, :], axis=-1)
                for scale, error in chart['errors'].items():
                    h = float(scale)
                    # Integrate null speed by independent Gaussian quadrature.
                    x, w = np.polynomial.legendre.leggauss(12)
                    def span(y):
                        return (y/2)*(np.exp(-h*(t[:, None, None]+y[:, :, None]*(1+x)/2)) @ w)
                    assert error < .5
                    assert (length >= span(d-error)-1.e-10).all()
                    assert (length <= span(d+error)+1.e-10).all()
    compare(out, reference)


def terminal(info, tape, signs, item, atol=1.e-6):
    """Independent spectral link evolution followed by sparse hand transport."""
    m = reader.layout(info)
    mesh = connection.Mesh(info)
    origin = item['home']
    d = (tape['lo']-tape['hi'])/np.sqrt(12)
    val, vec = np.linalg.eigh(ports.H[m.port])
    pulse = (vec*np.exp(1j*d[:, :, None]*val)[:, :, None]) @ connection.adj(vec)
    V = pulse[0]
    E = np.zeros_like(V)
    flux = balance.observations(info, tape, signs)[2]
    words = sphere._codes(info).reshape(m.n, -1, 3).astype(int)
    if not item['private']:
        for J in flux[:item['end']-1]:
            V, E = mesh.step(V, E, J)
    for idx in (0, 1):
        hand = reader.RESET.copy()
        who = origin
        for k in range(item['last'], item['end']):
            if idx == 0 or k >= rt.END:
                fixed = clock.AXIS @ hand[:3]
                hand[:3] = fixed+np.exp(-1j*clock.LOW)*(hand[:3]-fixed)
                hand[3:] *= np.exp(-1j*clock.LOW*clock.RHO)
            if k >= len(words[0]):
                continue
            # Follow the next local slot instead of a schedule of batches.
            slot = 0
            while slot < 3:
                other = info['partners'][who][slot]
                e, = np.flatnonzero((m.pair == sorted([who, other])).all(axis=1))
                hand = (pulse[k, e] if who < other else pulse[k, e].conj().T) @ hand
                word = words[who, k, slot]
                if (word//27+word//9 % 3) % 2 and word//27 != word//3 % 3:
                    assert k+1 == item['end']
                    hand = (V[e] if who < other else V[e].conj().T) @ hand
                    slot = info['partners'][other].index(who)
                    who = other
                slot += 1
        assert who == item['receiver']
        chance = abs(hand[0]+(-1j if who % 2 else 1)*hand[3])**2/2
        assert abs(chance-item['plus'][idx]) < atol


def test_clocks():
    output = relay_hand.report()
    compare(output, saved('relay_hand'))
    assert output['gains']['turns'] > log(20)
    final = sender_hand.report()
    compare(final, saved('sender_hand'))
    for key, item in final['histories'].items():
        info, tape, signs, p = data(key)
        terminal(info, tape, signs, item)
        homes, sets = relay_hand.signs(info, tape, signs, p)
        for station, d in zip(output['histories'][key][1:], sets[1:], strict=True):
            bound = station['turns']
            for x in np.linspace(0., bound['max_angle'], 29):
                assert launch_radius.logloss(d, x).sum() >= bound['lower_gain']-1.e-10
        assert output['histories'][key][0]['elapsed']+item['covered'] == rt.END
