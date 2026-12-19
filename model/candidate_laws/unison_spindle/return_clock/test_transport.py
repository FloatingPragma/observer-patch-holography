"""Check delivered routes against earliest appointments and a forward density."""
import json
from itertools import product

import numpy as np
import pytest

from ...chime import sphere
from ...unison_loom import connection, seal_clock
from ...unison_weave.law import PLUS, TEST
from .. import clock, clock_trial as trial, law
from ..clock_drift import test_drift
from . import angles, apparatus, predict, read, routes


@pytest.fixture(scope='module')
def archive():
    base = trial.loom.HERE/'clock_replica'
    key = 'L2-106093'
    row = json.loads((base/'manifest.json').read_bytes())[key]
    info, tape, h = trial.read(base, key, row)
    with np.load(base/'records'/key/'versions.npz') as book:
        return (info, tape, h, routes.plan(info, tape), dict(book),
                row['receipts'][0]['active_sha256'])


def forward(info, tape, spindle):
    """No route selection. Propagate all densities, using the other legal order."""
    instrument = apparatus.LoomTraveller(info, 3, None)
    mesh = connection.Mesh(info)
    words = sphere._codes(info).reshape(instrument.n, -1, 3).astype(int).transpose(1, 0, 2)
    tick = law.STEP if spindle else np.diag([1]*3+[np.exp(-1j*np.pi/6)]*2)
    reset = np.outer(PLUS, PLUS.conj())
    state = np.tile(reset, (instrument.n, 1, 1))
    axes = TEST[np.arange(instrument.n) % 2]
    proj = axes[:, :, None]*axes[:, None, :].conj()
    operators = [np.sqrt((1+s/3)/2)*proj + np.sqrt((1-s/3)/2)*(np.eye(5)-proj)
                 for s in (-1, 1)]
    def act(u, rho):
        return u @ rho @ connection.adj(u)
    out = []
    for k, code in enumerate(words[:routes.PREFIX]):
        pulses = instrument.turns(tape['lo'][k], tape['hi'][k])
        if not k:
            link, electric = pulses.copy(), np.zeros_like(pulses)
        flux = np.zeros(len(link))
        state = act(tick, state)
        for ids, a, b, slot, _ in instrument.layers:
            e = instrument.idx[ids]
            f = code[a, slot]
            flux[e] = f//3 % 3 - f//27
            state[a] = act(pulses[e], state[a])
            state[b] = act(connection.adj(pulses[e]), state[b])
            move = ((f//27+f//9 % 3) % 2 == 1) & (flux[e] != 0)
            i, j, u = a[move], b[move], link[e[move]]
            state[i], state[j] = act(connection.adj(u), state[j]), act(u, state[i])
        out.append((proj @ state).trace(axis1=1, axis2=2).real)
        ask = (code//27 != code//3 % 3).any(axis=1)
        state[ask] = sum(act(u[ask], state[ask]) for u in operators)
        state[ask & instrument.station] = reset
        link, electric = mesh.step(link, electric, flux)
    return np.array(out)


@pytest.mark.parametrize('spindle', [True, False])
def test_sharp_predictions(archive, spindle):
    info, tape, h, trips, _, _ = archive
    direct = forward(info, tape, spindle)
    assert len(set((r.end, r.steps[-1].home) for r in trips)) == len(trips)
    assert any(r.returned and not r.tied and r.start for r in trips)
    assert any(r.tied for r in trips)
    assert any(not r.start for r in trips)
    for n in {len(t.steps) for t in trips}:
        rows = [r for r in trips if len(r.steps) == n]
        assert all(r.end-r.start == n for r in rows)
        p = predict.chances(rows, *predict.reference(spindle))
        goal = [direct[r.end-1, r.steps[-1].home] for r in rows]
        np.testing.assert_allclose(p[:, 0], goal, rtol=0., atol=1.e-8)
    mask = np.asarray(info['ballots']) % 2 == 0
    count, tests, _ = read.compare(trips, h, spindle)
    alternate = np.where(mask, h, -h)
    assert (count, tests) == read.compare(trips, alternate, spindle)[:2]
    assert len(tests) == count['admitted']
    assert sum(count.values())-count['returned'] == len(trips)


@pytest.mark.parametrize('spindle', [True, False])
def test_last_station(archive, spindle):
    info, tape, h, _, book, digest = archive
    d = angles.owners(info, tape, h != 0, book, digest)
    delay = seal_clock.distances(info['neighbors']).max(1)+1
    age = len(h)-((h != 0)*np.arange(1, len(h)+1)[:, None]).max(0)
    home = np.flatnonzero((age <= 12) & (np.asarray(info['ballots']) % 2 == 0))
    d['receiver'], d['write'] = home, len(h)+delay[home]
    extended = {k:np.pad(tape[k], ((0, int(delay.max())), (0, 0))) for k in ('lo', 'hi')}
    for t in (.397, 1.53):
        direct = test_drift.fixed_home(info, extended, d, t, spindle)
        actual = clock.chance(d, t if spindle else 0., t*clock.RHO if spindle else t)
        np.testing.assert_allclose(actual, direct, atol=1.e-11, rtol=0.)


def test_angles_and_cell_bound(archive):
    rows = [r for r in archive[3] if len(r.steps) == 3 and all(s.crossings for s in r.steps)][:4]
    assert len(rows) == 4
    coef = angles.spectrum(rows)
    x, y = np.array([.01, .37, 5.94]), np.array([.75, 4., 1.35])
    p, dx, dy = angles.probabilities(coef, x, y)
    np.testing.assert_allclose(p, predict.chances(rows, x, y), atol=1.e-12, rtol=0.)
    h = 1.e-6
    for derivative, u, v in ((dx, h, 0.), (dy, 0., h)):
        diff = predict.chances(rows, x+u, y+v)-predict.chances(rows, x-u, y-v)
        np.testing.assert_allclose(derivative, diff/(2*h), atol=1.e-9, rtol=0.)
    width = np.pi/128
    for u, v in product((-1, .32, 1), repeat=2):
        test = predict.chances(rows, x+u*width, y+v*width)
        for outcome in product([True, False], repeat=4):
            plus = np.array(outcome)
            log = np.log(np.where(plus[:, None], test, 1-test)).sum(0)
            bound = angles.support((p, dx, dy), plus, (3*width)**2, width)
            assert np.all(log <= bound)


def test_actual_weak_branches(archive):
    """Force each possible outcome on a superposition and reconstruct its mixture."""
    meter = apparatus.SpindleTraveller(archive[0], 3, None)
    ask = np.ones(meter.n, bool)
    rng = np.random.default_rng(42)
    word = rng.normal(size=(meter.n, 5))+1j*rng.normal(size=(meter.n, 5))
    word /= np.linalg.norm(word, axis=1, keepdims=True)
    view = TEST[np.arange(meter.n) % 2]
    axes = view[:, :, None]*view[:, None, :].conj()
    x = abs((view.conj()*word).sum(1))**2
    p = np.where(meter.station, x, (1+x)/3)
    meter.in_contact = True
    def density(v):
        return v[:, :, None]*v[:, None, :].conj()
    branches = []
    for mark in (1, -1):
        class Draw:
            def random(self, size):
                assert size == len(p)
                return p-1.e-8*mark
        meter.word = word.copy()
        meter.source = Draw()
        assert np.all(meter.read(ask) == mark)
        np.testing.assert_allclose(meter.word[meter.station], np.tile(PLUS, (meter.n//2, 1)))
        branches.append(density(meter.word))
    result = branches[0]*p[:, None, None]+branches[1]*(1-p[:, None, None])
    expected = predict.weak(density(word), axes)
    expected[meter.station] = predict.START
    np.testing.assert_allclose(result, expected, atol=1.e-13, rtol=0.)
