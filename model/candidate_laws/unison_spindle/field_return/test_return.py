"""Cross-check against the ring-by-ring and spectral implementations on earlier records."""

import base64
import hashlib
import json
import zlib

import numpy as np
import pytest
from scipy.linalg import expm

from ...chime import ports, sphere
from ...unison_loom import balance, connection, reader
from .. import clock_trial as trial
from ..field_forecast import signs
from ..two_readings import allocation
from . import compare, onset, study, survey


@pytest.fixture(scope='module')
def archive():
    base = trial.ROOTS['spindle']
    key = 'L2-7093'
    info, tape, h = trial.read(base, key, json.loads((base/'manifest.json').read_bytes())[key])
    return info, tape, h, survey.Placement(info)


def test_opening_only(archive):
    info, tape, _, placement = archive
    grid, answer, plus, minus = survey.first_survey(placement, info, tape)
    words = sphere._codes(info).reshape(grid.n, -1, 3)[:, 0]
    # Remove future transactions and outcomes, including the stopping information.
    raw = words.tobytes()
    first = dict(info, passes=1, records=base64.b64encode(zlib.compress(raw)).decode(),
                 records_sha256=hashlib.sha256(raw).hexdigest(), final_loads=None)
    small = {k: v[:int(k in ('lo', 'hi'))].copy() for k, v in tape.items()}
    _, even = signs.first(first, small)
    selected = placement.sources[even[placement.sources]]
    small['lo'][0, selected] = tape['hi'][0, selected]
    small['hi'][0, selected] = tape['lo'][0, selected]
    _, opposite, left, right = survey.first_survey(placement, first, small)
    assert answer == -opposite
    for a, b in zip(plus+minus, left+right, strict=True):
        np.testing.assert_array_equal(a, b)
    assert survey.orientations(np.ones(len(even)), np.zeros_like(even), selected) is None
    with pytest.raises(ValueError):
        survey.expected_gains(grid, sphere._codes(info))

    # Process contacts in the other legal order, one appointment at a time.
    drive = survey.expected_gains(grid, words)
    np.testing.assert_array_equal(drive[0], allocation.appointments(info, tape, grid)[-1][0])
    loads = (words[:, -1]//3 % 3).astype(float)
    remaining = np.zeros(grid.n, int)
    order = []
    while len(order) < len(grid.pair):
        ready = np.all(remaining[grid.pair] == grid.slot, axis=1)
        i = int(np.flatnonzero(ready)[0])
        order.append(i)
        remaining[grid.pair[i]] += 1
    for expected in drive[1:]:
        for i in order:
            u, v = grid.pair[i]
            target = (loads[u]+loads[v])/2
            assert expected[i] == pytest.approx(target-loads[u], abs=1.e-14)
            loads[u] = loads[v] = target


def test_circuits(archive):
    info, _, _, placement = archive
    incidence = balance.design(info)[0]
    for station in placement.at.values():
        np.testing.assert_allclose(station.circulation@incidence.T, 0., atol=1.e-14)
        np.testing.assert_allclose(station.circulation@station.circulation.T,
                                   np.eye(len(station.corners)), atol=1.e-14)
    addresses = np.concatenate(list(placement.stations.values()))
    assert len(set(addresses)) == len(addresses)
    assert placement.addresses()['closest'] == {'0': 0, '2': 1, '3': 2}


def test_conditional_spectral_update(archive):
    info, tape, _, placement = archive
    grid = reader.layout(info)
    mesh = connection.Mesh(info)
    np.testing.assert_array_equal(mesh.ends, grid.pair)
    nominal, changes = survey.conditional(placement, grid, info, tape)
    gains = allocation.appointments(info, tape, grid)[-1][:survey.FULL]
    z, even = signs.first(info, tape)
    flipped = z.copy()
    at = placement.sources[even[placement.sources]]
    flipped[at] *= -1

    def trace(launch, add):
        u = expm(1j*launch[:, None, None]*ports.H[grid.port])
        e = np.zeros_like(u)
        loops, electric = [], []
        for gain, delta in zip(gains, add, strict=True):
            loops.append(connection.channels(mesh.loops(u)))
            u, e = mesh.step(u, e, gain+delta)
            electric.append(connection.central(e))
        return np.array(loops), np.array(electric)

    def verify(expected, site, series):
        for key, x in site.read(series).items():
            np.testing.assert_allclose(x, expected[key], rtol=0., atol=1.e-9)

    actual = trace(z, np.zeros_like(gains))
    other = trace(flipped, np.zeros_like(gains))
    sender = placement.at[0]
    verify(nominal, sender, actual)
    for d, (p, alt, absent, late) in changes.items():
        receiver = placement.at[d]
        verify(p, receiver, actual)
        verify(alt, receiver, other)
        # Reconstruct the correction without the circuit or force matrices.
        delta = np.zeros_like(gains, float)
        for corners, ids, reverse in mesh.rings:
            for c, edges, negative in zip(corners, ids, reverse, strict=True):
                if c in receiver.corners:
                    diff = actual[0][:, c]-other[0][:, c]
                    g = (2*diff[:, 1]-3*diff[:, 3])/5
                    delta[:, edges] += g[:, None]*np.where(negative, -1, 1)/len(edges)
        np.testing.assert_allclose(delta@balance.design(info)[0].T, 0., atol=1.e-14)
        verify(absent, sender, trace(z, delta))
        delta[1:] -= delta[:-1].copy()
        verify(late, sender, trace(z, delta))


def test_short_and_tied(archive):
    decisions = compare.tally([{'a': ((0, 0), None)}, {'a': ((1, 1), None)}])['a']
    assert decisions['vote'] == dict(n=2, ties=1, correct=1, p=.75)
    assert decisions['early'] == dict(n=1, ties=1, correct=1, p=1.)
    info, tape, h, _ = archive
    part = study.collect([('short', dict(info, passes=11), tape, h[:11], h[:11])])
    brief = study.combine([part])
    assert brief['reports'] == [11] and brief['clocks'] is None and brief['blind'] == 0
    assert compare.pooled([]) == {} and compare.tally([]) == {}


def test_projection_and_covariance():
    rng = np.random.default_rng(42)
    p, n, late, y = rng.normal(size=(4, survey.FULL, 3))
    w = compare.residual(p, [n, late])
    assert abs(w@(3*n-2*late+np.arange(3)).ravel()) < 1.e-12
    assert abs(w@(p.ravel()-w)) < 1.e-12
    assert not compare.residual(3*n+1, [n]).any()
    # Enumerate a unit perturbation of every original detector separately.
    def direct(x):
        a = np.diff(p-n, axis=0)
        q = (a*np.diff(x-n, axis=0)).sum(axis=1)
        return np.array([q.sum(), q@np.arange(1, len(p))])
    coef = np.array([direct(y+e.reshape(y.shape))-direct(y) for e in np.eye(y.size)])
    cov = 1.5*coef.T@coef
    np.testing.assert_allclose(compare.moments(p, n, y, 1.5),
                               [*direct(y), cov[0, 0], cov[0, 1], cov[1, 1]])


def test_unbounded():
    assert compare.nonpositive(-1, 0, 1) == [[None, -1], [1, None]]
    assert compare.nonpositive(0, -2, 1) == [[.5, None]]
    assert compare.nonpositive(0, 0, 1) == []
    assert compare.centroid([0., 0., 1., 0., 1.])['cover'] == [[None, None]]
    assert compare.centroid([1., 5., 0., 0., 0.])['cover'] == [[5., 5.]]


def test_early_evidence():
    null = np.array([[0., 1.], [1., 1.], [0., 1.], [0., 2.]])
    target = null.copy()
    target[2, 0] = 4.
    # Separate offsets and a factor on the alternative cannot supply the evidence.
    outcome = target + 9*null + [1., -8.]
    terms = onset.contributions(target, null, outcome, 2.)
    np.testing.assert_array_equal(terms[0], [0., 16., 0.])
    np.testing.assert_array_equal(terms[1], [0., 64., 0.])
    assert onset.disclosed([terms]*4)['z'] == [None, 4., None]
    assert onset.disclosed([terms]*4)['first'] == 2
    assert onset.disclosed([terms])['ideal_first'] is None
    choices = onset.choices(target, null, target, 1)
    assert onset.blind([choices]*16)['first'] == 2
    assert onset.blind([choices]*4)['first'] is None
