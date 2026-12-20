"""Audit allocation selection, the remote projection and the conditional sign test."""

import json

import numpy as np
import pytest

from ...chime import ports
from ...unison_loom import balance, connection, reader
from .. import clock_trial as trial
from . import allocation, panel, study


@pytest.fixture(scope='module')
def archive():
    base = trial.ROOTS['spindle']
    key = 'L2-7093'
    entry = json.loads((base/'manifest.json').read_bytes())[key]
    return trial.read(base, key, entry)


def test_projection_and_selection(archive):
    info, tape, h = archive
    c = balance.loops(info, balance.design(info)[0])
    flux = balance.observations(info, tape, h)[2]
    grid = reader.layout(info)
    final, odd, signs, gain = allocation.appointments(info, tape, grid)
    np.testing.assert_array_equal(flux, gain)
    received = allocation.measure(info, tape)
    electric = (tape['lo']+tape['hi'])/2+flux-tape['close']
    for group, records in enumerate(received):
        expected = []
        for t in range(8, info['passes']-1):
            used = set()
            for k, edge in enumerate(final):
                if odd[t, k] == group:
                    continue
                ends = np.flatnonzero(c[edge])
                edges = set(np.flatnonzero(c[:, ends].any(axis=1)))
                if edges & used:
                    continue
                used.update(edges)
                values = np.zeros(5)
                for j in ends:
                    others = np.setdiff1d(np.flatnonzero(c[:, j]), [edge])
                    p = signs[t, k]*c[edge, j]
                    real = tape['rate'][t+1, j, ::2]
                    values[0] += real@[.4*np.tan(1/18), .6*np.tan(1/12)]
                    for row, at in [(1, t+1), (3, t)]:
                        values[row] += p*(tape['rate'][at, j, 1::2]@[.4, -.6])
                        local = electric[at, others]*c[others, j]
                        values[row+1] += .5*(len(others)+1)*p*local.mean()
                expected.append(values)
        np.testing.assert_allclose(records, expected, rtol=0., atol=1.e-13)


def test_one_turn_and_external_electric_change(archive):
    # A calculation on a replica. The experiment itself never reads link matrices.
    info, tape, h = archive
    mesh = connection.Mesh(info)
    grid = reader.layout(info)
    c = balance.loops(info, balance.design(info)[0]).T
    z = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12.)
    links = reader.pulses(ports.H[grid.port], z)
    ledger = np.zeros_like(links)
    flux = balance.observations(info, tape, h)[2]
    last, odd, _, _ = allocation.appointments(info, tape, grid)
    t = panel.WIDTH+np.flatnonzero(odd[panel.WIDTH:].any(axis=1))[0]
    for f in flux[:t]:
        links, ledger = mesh.step(links, ledger, f)
    sites, direction, weights, _ = allocation.pairs(c, last)
    k = np.flatnonzero(odd[t])[0]
    index = last[k]
    assert weights[k, index] == 0.
    outcomes = []
    for sign in (-1, 1):
        f = flux[t].copy()
        f[index] += (sign-np.sign(tape['lo'][t, index]-tape['hi'][t, index]))/2
        updated, _ = mesh.step(links, ledger, f)
        loops, gradient = mesh.evaluate(updated)
        a, ai, b, bi = connection.channels(loops)[sites[k]].T
        p = (.4*np.tan(1/18)*a+.6*np.tan(1/12)*b).sum()
        x = sign*direction[k]@(.4*ai-.6*bi)
        y = sign*weights[k]@connection.central(gradient)/3
        outcomes.append([p, x, y])
    means = np.mean(outcomes, axis=0)
    assert abs(means[0]) > 1.e-5
    np.testing.assert_allclose(means, means[0], rtol=0., atol=2.e-13)


def test_saved_intervals():
    d = json.loads(allocation.RECEIPT.read_bytes())
    original = json.loads(study.RECEIPT.read_bytes())
    assert d['manifests'] == original['manifests']
    assert d['starts'] == len(panel.KEYS)
    for k in ('electric', 'imaginary'):
        for name, result in d[k].items():
            s, v = np.array(result['sums']), np.array(result['products'])
            rate = result['rate']

            def check(b):
                a, r = rate*(s[0]-b*s[1]), rate**2*(v[0, 0]-2*b*v[1, 0]+b*b*v[1, 1])
                return max(a-r/2, -a-r/2)

            assert check(0) == pytest.approx(result['zero'])
            if name == 'next':
                assert check(1) == pytest.approx(result['one'])
                for a, b in result['intervals']:
                    for end in (a, b):
                        if abs(end) < 4:
                            assert check(end) == pytest.approx(np.log(2000.))
                for slope in np.linspace(-4, 4, 321):
                    accepted = any(a <= slope <= b for a, b in result['intervals'])
                    assert accepted == (check(slope) < np.log(2000.))
