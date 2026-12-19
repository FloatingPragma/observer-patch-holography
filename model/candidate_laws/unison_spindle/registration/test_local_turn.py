"""Cross-check contact, arrival and completely free phase alternatives."""
from itertools import product
import json

import numpy as np
import pytest

from .. import clock_trial, law
from . import hold, hold_angle, local_turn as turn, stopped


@pytest.fixture(scope='module')
def archive():
    key = 'L2-7093'
    entry = json.loads((law.HERE/'manifest.json').read_bytes())[key]
    info, tape, h = clock_trial.read(law.HERE, key, entry)
    row = key, info, tape, h, h
    data, bits, counts, error = turn.sample([row])
    assert error < 1.e-7
    assert counts['idle'] == len(data) == 36
    with pytest.raises(ValueError, match='reused'):
        turn.sample([row, row])
    return data, bits


def test_free_detector_on_recorded_pulses(archive):
    data, _ = archive
    for theta in (0., .52, 2.17):
        p = hold_angle.probability(data, theta, 1.37, .52, 1.37)
        q, s, h = stopped.imitate(data, p)
        lo, hi = turn.envelope(data, 0.)
        np.testing.assert_allclose(q, np.clip(p, lo, hi), atol=1.e-13, rtol=0.)
        actual = hold_angle.probability(data, 0., 0., -s, -h)
        np.testing.assert_allclose(q, actual, atol=1.e-11, rtol=0.)
        if not theta:
            np.testing.assert_allclose(p, q, rtol=0., atol=1.e-12)


def test_second_moment_by_enumeration():
    data = np.zeros(5, dtype=hold.FIELDS)
    data['terms'][:] = [.08, .03, -.06, 0., .32]
    p = np.linspace(.05, .26, len(data))
    q, _, _ = stopped.imitate(data, p)
    words = np.array(list(product([0, 1], repeat=len(p))), dtype=bool)
    alt, null = [np.where(words, r, 1-r).prod(axis=1) for r in (p, q)]
    result = stopped.power(data, p)
    np.testing.assert_allclose(np.exp(result['log_second_moment']), (alt**2/null).sum())
    order = np.argsort(alt/null)[::-1]
    accept = np.cumsum(null[order]) <= .001
    assert alt[order][accept].sum() <= result['power_at_one_per_thousand']


def test_joint_support_and_product(archive):
    data, _ = archive
    # Deliberately group different settings, ignore the calibration of the archive.
    g = np.arange(len(data)) % 5
    p = hold_angle.probability(data, .52, 1.37, .52, 1.37)
    rng = np.random.default_rng(433)
    for x in (0., .04, 1.273, -2.91):
        base, z = turn.design(data, x)
        # Limit the optimizer to one iteration. The bound must still work.
        q = turn.denominator(p, g, base, z, iterations=1)
        w = (p-q)/(q*(1-q))
        extreme, bound = turn.support(turn.moments(g, w, z), 64)
        s, h = -np.angle(extreme[:, :2].T)
        witness = hold_angle.probability(data, x, 0., s[g], h[g])
        np.testing.assert_allclose(witness, base+(z*extreme[g]).sum(axis=1).real,
                                   atol=1.e-13, rtol=0.)
        assert np.all(np.bincount(g, w*(witness-base)) <= bound+1.e-12)
        # A nontrivial common distribution of rotations in each group.
        turns = rng.uniform(-np.pi, np.pi, (2, 300, g.max()+1))
        spec = hold_angle.probability(data, x, 0., turns[0][:, g], turns[1][:, g])
        means = .4*spec+.6*witness
        expected = means*p/q+(1-means)*(1-p)/(1-q)
        penalty = turn.penalty(data, x, q, w, g)
        for j in np.unique(g):
            assert (np.log(expected[:, g == j]).sum(axis=1) <= penalty[j]+1.e-11).all()


def test_angular_interpolation_and_charges(archive):
    data, bits = archive
    with pytest.raises(ValueError, match='matched'):
        turn.comparison(data, bits[:1], (.52, 1.37), 'home')
    a = data.copy()
    a['idle'][0] = 0
    with pytest.raises(ValueError, match='held'):
        turn.comparison(a, bits, (.52, 1.37), 'home')
    for kind in ('contact', 'home', 'individual'):
        group, signs = turn.grouping(data, kind)
        if group is not None:
            np.testing.assert_array_equal(signs[group], data['charge'])
        result = turn.comparison(data, bits, (.52, 1.37), kind)
        assert result['both']['n'] == len(data)
        assert result['both']['groups'] == len(signs)
        assert result['both']['spindle'] == result['both']['loom']
        assert result['both']['spindle']['stop'] == pytest.approx(
            result['vacancy']['spindle']['stop']+result['double']['spindle']['stop']+turn.ROUNDING)
        q = np.full(len(data), .4)
        w = np.linspace(-2., 2., len(data))
        edge = max(turn.penalty(data, x, q, w, group).sum() for x in (0., .01))
        for x in np.linspace(0., .01, 11):
            actual = hold_angle.probability(data, x, 0., .32, -1.25)
            assert w@(actual-q) <= edge+.01**2*abs(w).sum()/16


def test_contact_verdict_and_size_on_the_paired_records():
    result = json.loads(turn.LEARNED.with_name('local_turn.json').read_bytes())
    assert len(set(turn.KEYS)) == result['settlements'] == 288
    assert result['calibration'] == turn.trial_booking.digest(turn.LEARNED)
    assert result['max_error'] < turn.PROBABILITY_ERROR
    for kind, group in result['tests'].items():
        assert group['both']['n'] == result['counts']['idle'] == 9007
        assert group['vacancy']['n']+group['double']['n'] == group['both']['n']
        for label, item in group.items():
            resolved = kind == 'home' or (kind == 'contact' and label != 'double')
            assert (item['spindle']['stop'] > float(turn.LIMIT)) == resolved
            assert item['loom']['stop'] < turn.LIMIT
            assert item['spindle']['learned'] < turn.LIMIT
    power = result['power']['spindle']
    assert power['matched'] == 8687
    assert np.sqrt(.001*np.exp(power['log_second_moment'])) == pytest.approx(
        power['power_at_one_per_thousand'])
    assert power['power_at_one_per_thousand'] < .0663
