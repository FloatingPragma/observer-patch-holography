"""Check the cost against every outcome, and forecast local seals by direct rotations."""
from itertools import product
import json
from pathlib import Path

import numpy as np
import pytest

from ...unison_loom import seal_clock
from .. import clock, clock_trial as trial
from . import owners, test_drift

HERE = Path(__file__).parent


def test_all_outcomes_and_free_phases():
    """Enumerate a two-group example. Test off-grid rates and group-specific shifts."""
    a = np.array([.31,.53,.42,.27])
    c = np.array([.25+.05j, .37j, -.29j, -.05-.17j])
    delay = np.array([22,23,22,23])
    age = np.array([16,23,26,29])
    turns = age-16
    bits = np.array(list(product([False, True], repeat=4)))
    plan = owners.prepare(a, c, age, delay, turns)
    logs = np.array([owners.evaluate(plan, b)[1] for b in bits])
    scan = np.array([owners.scan(a, c, age, delay, turns, b) for b in bits])
    for phi in np.linspace(-3., 3., 16):
        extra = np.where(delay == 22, phi, -2*phi)
        for t in (0., .023, .2):
            p = a+(c*np.exp(-1j*(extra+turns*t*np.sin(age)))).real
            weights = np.where(bits, p, 1-p).prod(1)
            assert weights@np.exp(logs-t*plan[-1]) <= 1+1.e-11
        for offset in (-1., .17, 1.):
            times = owners.ANGLES+offset*owners.HALF
            p = a+(c*np.exp(-1j*(extra+np.outer(times, turns)))).real
            probs = np.where(bits[:,None,:], p, 1-p).prod(2)
            assert (probs*np.exp(scan)).sum(0).max() <= 1+1.e-11


def test_owner_signs_from_local_pulses_only():
    base = trial.loom.HERE/'clock_replica'
    key = 'L2-106093'
    info, tape, h = trial.read(base, key, json.loads((base/'manifest.json').read_bytes())[key])
    hops = seal_clock.distances(info['neighbors'])
    delay = 1+hops.max(1)
    age, a, c = seal_clock.design(info, tape['lo']-tape['hi'], h != 0)
    # No pulse in the delay after the last active label. Extend the tape by identities.
    extended = {k:np.pad(tape[k], ((0, int(delay.max())),(0,0))) for k in ('lo','hi')}
    d = np.zeros(len(delay), clock.DTYPE)
    d['age'] = age+delay
    d['write'] = len(h)+delay
    d['plus'] = True
    d['receiver'] = np.arange(len(delay))
    for angle in (0., clock.LOW, .87):
        direct = test_drift.fixed_home(info, extended, d, angle, False)
        np.testing.assert_allclose(direct, a+(c*np.exp(-1j*angle*d['age'])).real,
                                   rtol=0., atol=1.e-11)


def test_seals_and_frozen_sample():
    archive = json.loads((HERE/'owners.json').read_bytes())
    checked = owners.report()
    assert checked['manifest'] == archive['manifest']
    for got, ref in zip(checked['pooled'], archive['pooled'], strict=True):
        assert got['owners'] == ref['owners']
        assert got['log_test'] == pytest.approx(ref['log_test'], abs=1.e-4)
        np.testing.assert_array_equal(got['angles'], ref['angles'])
    confirm = json.loads((HERE/'confirmation.json').read_bytes())
    companion = json.loads((HERE/'comparison_fresh.json').read_bytes())
    assert confirm['short'] == {'L2-122093':30, 'L2-135093':27}
    keys = [f'L2-{seed}' for seed in owners.FRESH]
    assert set(keys) == set(confirm['short']) | set(confirm['rows'])
    assert sorted(confirm['rows']) == companion['included']
    for name in ('loom','spindle'):
        path = HERE/(name+'.json')
        book = json.loads(path.read_bytes())
        assert sorted(book) == keys
        assert trial.booking.digest(path) == companion['manifests'][name]
        if name == 'loom':
            assert trial.booking.digest(path) == confirm['manifest']
        for k, row in book.items():
            assert row['writes'] >= 31 if k in confirm['rows'] else row['writes'] == confirm['short'][k]
            assert [r['receiver'] for r in row['receipts']] == [0,319]
    for r, group in zip(confirm['pooled'], zip(*confirm['rows'].values(), strict=True), strict=True):
        n, score, price = np.sum(group, axis=0)
        assert r['owners'] == n
        assert r['log_test'] == pytest.approx(score)
        assert r['excluded_below'] == pytest.approx((score-np.log(1000))/price)
        assert any(lo <= clock.LOW <= hi for lo, hi in r['angles'])
