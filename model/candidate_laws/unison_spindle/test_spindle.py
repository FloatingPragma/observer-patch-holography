"""Independent instrument, clock and matched-chart controls."""
from hashlib import sha256
import json

import numpy as np
import pytest

from . import clock, flight, law, profile
from ..chime import ports
from ..unison_dwell.read import receive
from ..unison_loom import clock_fit

HERE = law.HERE
MANIFEST = json.loads((HERE/'manifest.json').read_bytes())
RESULT = json.loads((HERE/'clock.json').read_bytes())


def test_geometry_and_gauge():
    assert np.allclose(np.linalg.eigvalsh(law.G), [0, 1, 1, clock.RHO, clock.RHO])
    assert np.allclose(law.STEP.conj().T @ law.STEP, np.eye(5))
    angles = np.arange(5)*2*np.pi/5
    assert np.allclose(np.sort((1-np.cos(angles))/(1-np.cos(angles[1]))),
                       np.linalg.eigvalsh(law.G))
    # Every twelfth free tick is central on the two blocks. A single one isn't.
    turn = np.linalg.matrix_power(law.STEP, 12)
    assert np.allclose(turn @ ports.H, ports.H @ turn)
    assert not np.allclose(law.STEP @ ports.H, ports.H @ law.STEP)
    raw = np.linalg.matrix_power(law.STEP, 1)
    axis = ports.N[1]
    for count in (0, 1, 12, 22, 23, 24):
        a = axis[0]**2
        expected = (a+(1-a)*np.exp(-1j*count*clock.LOW)+
                    np.exp(-1j*count*clock.LOW*clock.RHO))/2
        assert np.allclose(clock.reader.RESET @ np.linalg.matrix_power(raw, count)
                           @ clock.reader.RESET, expected)


def test_same_repair_fresh_hands():
    assert sha256((HERE/'manifest.json').read_bytes()).hexdigest() == RESULT['manifest_sha256']
    assert law.loom.verify(HERE/'records') == MANIFEST
    other = json.loads((law.loom.HERE/'manifest.json').read_bytes())
    for k, row in MANIFEST.items():
        assert [name for name, digest in row['files'].items()
                if digest != other[k]['files'][name]] == ['versions.npz']
        assert row['receipts'][0]['active_sha256'] != other[k]['receipts'][0]['active_sha256']


@pytest.fixture(scope='module')
def groups():
    return {k: clock.observations(k, v['receipts']) for k, v in MANIFEST.items()}


def test_all_receivers_and_controls(groups):
    saved = json.loads((HERE/'flight.json').read_bytes())
    for k, d in groups.items():
        expected = RESULT['histories'][k]
        got = clock.compare(d)
        assert np.allclose(expected['log_ratios'], got['log_ratios'], atol=1.e-5)
        if k.startswith('L2'):
            assert got['least_n'] == 55 and got['least'] > 15
        else:
            assert got['rejected'] < 78
        assert got['loom'] > np.log(20) and got['stopped'] > np.log(20)
        v = flight.result(k, MANIFEST[k]['receipts'])
        assert v['max_probability_error'] < 1.e-7
        assert v['loom_equality_error'] < 1.e-9
        assert abs(v['log_gain']-saved[k]['log_gain']) < 1.e-4
        assert v['log_gain'] > 35
        # Simulator diagnostic only. Check the actual draw stream after
        # all the predictions above, never an input to the observer.
        rng = np.random.default_rng([int(k.split('-')[1]), 638])
        p = abs(clock.amplitude(d, clock.LOW, clock.LOW*clock.RHO))**2
        assert np.array_equal(rng.random(len(d)) < p, d['plus'])


def test_first_write_response(groups):
    for d in groups.values():
        a, design = flight.fringes(d)
        assert np.linalg.svd(design, compute_uv=False)[-1] > .15
        for b, c in ((.3, -.67), (1.4, 3.), (clock.LOW, clock.RHO*clock.LOW)):
            phase = np.array([b, c, c-b])
            recovered = a+design @ np.r_[np.cos(phase), np.sin(phase)]
            assert np.allclose(recovered, abs(clock.amplitude(d[:len(a)], b, c))**2)


def test_matched_baseline_and_bad_sign(groups):
    k = 'L2-6093'
    info, tape, signs, _ = receive(HERE/'records'/k)
    diff = tape['lo'][:52]-tape['hi'][:52]
    base = clock_fit.design(info, diff, stop=52)
    d = groups[k]
    assert np.array_equal(base['age'], d['age'])
    assert np.allclose(clock_fit.plus(base, d['age']*clock.LOW),
                       abs(clock.amplitude(d, 0, clock.LOW))**2)
    signs[0, d['receiver'][0]] = 0
    with pytest.raises(ValueError, match='damaged delivery'):
        clock.design(info, diff, signs[:52])


def test_holdout_and_branches(groups):
    train, test = (np.concatenate([d for k, d in groups.items() if k.startswith(level)])
                   for level in ('L1', 'L2'))
    fit = clock.fit(train)
    assert np.allclose(fit['angles'], RESULT['calibration']['angles'], atol=1.e-5)
    assert abs(clock.score(test, *fit['angles'])-RESULT['predicted']) < .01
    saved = json.loads((HERE/'profile.json').read_bytes())
    for label, data, remaining in [('L2-6093', groups['L2-6093'], {0, 21, 42, 55, 76}),
                                   ('L2', test, {0, 55})]:
        panel = saved[label]
        assert {int(n) for n in panel['branches']} == remaining
        for n, entry in panel['branches'].items():
            x = entry['witness_low']
            ll = clock.score(data, x, clock.RHO*(x+2*np.pi*int(n)))
            assert ll > panel['threshold']
            assert abs(ll+entry['witness_log_ratio']-clock.score(
                data, clock.LOW, clock.RHO*clock.LOW)) < 1.e-5
        # Check the interval formula at the centre, on edges and at corners.
        for r in (.05, .005, .0002):
            upper = profile.bound(data, .54, 1.37, r)
            for x in (-r, 0, r):
                for y in (-r, 0, r):
                    assert upper >= clock.score(data, .54+x, 1.37+y)


def test_interval_minors(groups):
    from . import rank
    saved = json.loads((HERE/'rank.json').read_bytes())
    for k, data in groups.items():
        info, tape, signs, _ = receive(HERE/'records'/k)
        with rank.ctx.workprec(192):
            homes, m = rank.minor(info, tape, signs)
            assert homes == saved[k]['homes']
            assert abs(m.det()) > rank.arb('9e-7')
            assert rank.arb(saved[k]['determinant']).contains(m.det())
            points = np.array([[float(m[i, j]) for j in range(6)] for i in range(6)])
            assert np.allclose(points, flight.fringes(data)[1][:6], atol=1.e-12, rtol=0)
