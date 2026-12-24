"""Check both sides of the comparison independently of the archived conclusions."""
from itertools import product
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from ...chime import ports
from ...unison import observer
from ...unison_loom import law as loom, reader
from .. import clock, law, trial_booking as booking
from . import apparatus, interval, prefix, signals, support


@pytest.fixture(scope='module')
def archive():
    base = loom.HERE/'clock_replica'
    key = 'L2-106093'
    from .. import clock_trial as trial
    row = json.loads((base/'manifest.json').read_bytes())[key]
    info, tape, h = trial.read(base, key, row)
    # Use these older contact settings for algebra tests only.
    return signals.open_signs(info, tape, h)


def test_reduced_exponential(archive):
    d = archive[::5].copy()
    d['z'][:4] = [0., 0., -5., 5.]
    assert set(d['port']) == {0, 1, 5}
    study = signals.Joint(d)
    for x in (0., .39, 2*np.pi, 16., 1000.):
        generator = d['z'][:, None, None]*ports.H[d['port']]-law.G*x
        op = np.stack([expm(1j*g) for g in generator])
        answer = np.einsum('ni,nij,j->n', d['tail'], op, reader.RESET)
        np.testing.assert_allclose(study.amplitude(x), answer, atol=1.e-11, rtol=0.)
        if x > 0:
            a, b, c = study.parts(1/x)
            direct = a+b*np.exp(-1j*x)+c*np.exp(-1j*clock.RHO*x)
            np.testing.assert_allclose(direct, answer, rtol=0., atol=1.e-11)


@pytest.mark.parametrize('ordered', (False, True))
def test_off_grid_and_every_outcome(archive, ordered):
    d = archive[(archive['port'] != 1) & (archive['eta'] == 1)][:5]
    assert len(d) == 5
    p = support.reference(d)
    plan = support.plan(d, p, ordered=ordered)
    q = plan[1]
    g = (p-q)/(q*(1-q))
    bits = np.array(list(product([True, False], repeat=len(p))))
    factors = np.exp([support.score(plan, y)['log_test'] for y in bits])
    rotor = signals.Joint(d)
    for v in (0., .0148, .048, .13271, 1/support.FAST):
        a, b, c = signals.ordered(d) if ordered else rotor.parts(v)
        for z, w in product(np.exp(1j*np.linspace(.123, 6.27, 11)), repeat=2):
            r = signals.chance(d, a+b*z+c*w)
            assert g@(r-q) <= plan[2]+plan[3]
            weights = np.where(bits, r, 1-r).prod(axis=1)
            assert weights@factors <= 1+1.e-12


def test_chord_and_high_limit(archive):
    d = archive[::6]
    joint = signals.Joint(d)
    def prob(x):
        p = signals.chance(d, joint.amplitude(x))
        return np.where(d['plus'], p, 1-p)
    for a in (0., .371, 2., 4.7):
        h = .07
        top = interval.chord(prob(a), prob(a+h), h)
        for x in np.linspace(a, a+h, 16):
            assert np.log(prob(x)).sum() <= top
    fast = 2*np.pi*832040+clock.LOW
    x, y = np.exp(-1j*fast), np.exp(-1j*clock.RHO*fast)
    a, b, c = signals.ordered(d)
    # Nominal split-pulse and very fast split-pulse readings are close.
    low = np.exp(-1j*clock.LOW)
    high = np.exp(-1j*clock.RHO*clock.LOW)
    assert np.max(abs(a+b*x+c*y-(a+b*low+c*high))) < 1.e-5
    aa, bb, cc = joint.parts(1/fast)
    assert np.max(abs(aa+bb*x+cc*y-joint.amplitude(clock.LOW))) > .03


def test_replay_signs_including_intermediate_branches():
    forecasts = []
    class Check(apparatus.JointPort):
        def read(self, ask):
            if self.in_contact and len(forecasts) < 36:
                axis = apparatus.stations.TEST[self.basis[ask]]
                z = (axis.conj()*self.word[ask]).sum(1)
                eta = np.where(self.station[ask], 1., apparatus.stations.STRENGTH)
                forecasts.append((1-eta)/2+eta*abs(z)**2)
            return super().read(ask)
    seed = apparatus.FRESH[0]
    log, tape, book = loom.simulate(2, seed, exchange=Check, hand_stream=638)
    ordinary, fields, hands = law.settle(2, seed)
    assert ordinary == log
    for name in fields:
        np.testing.assert_array_equal(fields[name], tape[name])
    np.testing.assert_array_equal(hands['hand'] != 0, book['hand'] != 0)
    assert np.any(hands['hand'] != book['hand'])
    info, view, h, _ = observer.delivered(log, tape, book, 319, corner_bundle=True)
    frames = []
    d = signals.open_signs(info, view, h, frames=frames)
    settings = np.asarray(info['ballots']) % 2 == 0
    values = prefix.responses(settings, h, frames)
    assert len(values[0]) == len(forecasts)
    for p, q, y in zip(values[0], forecasts, h[:len(forecasts)], strict=True):
        np.testing.assert_allclose(p[y != 0], q, atol=1.e-8, rtol=0.)
    # Flipping all signs cannot affect a prediction after a known reset.
    swapped = prefix.responses(settings, -h, frames)
    for arm in (0, 1):
        ids = (arm, d['label']-1, d['end'])
        np.testing.assert_allclose(values[ids], swapped[ids], atol=1.e-11, rtol=0.)
    assert np.max(abs(values-swapped)) > .01


def test_weak_amplification_and_reset():
    frames = [(np.array([1, 0]),)]*4
    reads = np.array([[0, 1], [0, 0], [0, 1], [1, 0]])
    sizes = [1.e-7]*4
    station = np.array([True, False])
    radius = prefix.stability(station, reads, frames, sizes, support.ERROR)
    assert radius == pytest.approx((3+2*np.sqrt(2))*1.001e-7)
    reads[1, 0] = 1
    reset = prefix.stability(station, reads, frames, sizes, support.ERROR)
    assert reset == pytest.approx((1+np.sqrt(2))*1.001e-7)
    with pytest.raises(ArithmeticError):
        prefix.stability(station, reads, frames, sizes, 2.e-7)


def test_partial_pulse_overlap_can_hide_fast_clocks(archive):
    # Keep the observed joint turn. Put any additional turns before the pulse.
    # Consecutive Fibonacci numbers give arbitrarily good simultaneous returns.
    d = archive[::9]
    h = d['z'][:, None, None]*ports.H[d['port']]-clock.LOW*law.G
    coupled = np.stack([expm(1j*g) for g in h])
    expected = coupled @ reader.RESET
    extra = 2*np.pi*832040
    unseen = expm(-1j*extra*law.G)
    measured = coupled @ unseen @ reader.RESET
    assert np.max(np.linalg.norm(expected-measured, axis=1)) < 1.e-5
    assert np.max(abs(signals.Joint(d).amplitude(clock.LOW+extra)
                      -signals.Joint(d).amplitude(clock.LOW))) > .03


def test_complete_bookings():
    base = Path(__file__).parent
    path = base/'manifest.json'
    book = json.loads(path.read_bytes())
    report = json.loads((base/'signs.json').read_bytes())
    assert booking.digest(path) == report['manifest']
    assert list(book) == list(report['rows']) == [f'L2-{s}' for s in apparatus.FRESH]
    for key, row in book.items():
        assert row['instrument'] == 'JointPort' and row['collider'] == booking.KERNEL
        left, right = row['receipts']
        assert (left['receiver'], right['receiver']) == (0, 319)
        assert left['active_sha256'] == right['active_sha256']
        assert left['last_repair'] == right['last_repair'] == row['writes']
        assert 0 < report['rows'][key]['radius'] < support.ERROR
    rows = list(report['rows'].values())
    assert sum(r['count'] for r in rows) == report['prefix']['count']
    assert sum(r['log_test'] for r in rows) == pytest.approx(report['prefix']['log_test'])
    for name, count in [('charged', 'charged'), ('all', 'one')]:
        panel = report[name]
        assert sum(r[count] for r in rows) == panel['count']
        for test in (panel['fast'], panel['separate']):
            assert test['log_test'] == pytest.approx(test['raw']-test['cost']-test['padding'])
        for retained in panel['angles'].values():
            assert any(a < clock.LOW < b for a, b in retained)
        assert panel['fast']['log_test'] > support.LIMIT
        assert (panel['separate']['log_test'] > float(support.LIMIT)) == (name == 'all')
    control = json.loads((base/'control.json').read_bytes())
    assert control['manifests'] == [booking.digest(base.parent/'return_clock'/f)
                                    for f in ('manifest.json', 'repeat_manifest.json')]
    assert control['prefix']['log_test'] > support.LIMIT
    assert control['prefix']['radius'] < support.ERROR


def test_local_windows_include_every_long_history():
    from ..clock_drift import read as drift
    base = Path(__file__).parent
    rows = json.loads((base/'manifest.json').read_bytes())
    study = json.loads((base/'windows.json').read_bytes())
    assert study['manifest'] == booking.digest(base/'manifest.json')
    assert study['accepted'] == [k for k, row in rows.items() if row['writes'] >= 31]
    blocks = study['windows']
    assert [b['labels'] for b in blocks] == [[1, 10], [11, 20], [21, 30]]
    for group in ('charged', 'all'):
        assert all(r[group]['fast'] > support.LIMIT for r in blocks)
        quotients = drift.differences([dict(angle=r[group]['nominal'], kick=r['kick'])
                                        for r in blocks])
        for key, value in quotients.items():
            np.testing.assert_allclose(value, study[group][key])
        lo, hi = quotients['change']
        assert lo < 1 < hi
