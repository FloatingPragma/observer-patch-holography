"""Offline checks for the receiver envelope. No fresh archives needed."""
import json
import math

from flint import ctx
import numpy as np
import pytest
from scipy.optimize import minimize

from .. import clock_trial, law
from . import calibrate, envelope as env, envelope_replay as replay, envelope_support as ball


@pytest.fixture(autouse=True)
def precision():
    with ctx.workprec(ball.BITS):
        yield


def direct(a, c, x, z):
    t = np.zeros(len(a), complex)
    for col in a.T[::-1]:
        t = t*np.exp(-1j*x)+col
    return abs(t+c*np.exp(-1j*z))**2


def test_full_rank_does_not_remove_the_gap(monkeypatch):
    a = np.array([[.5], [.5]])
    c = np.array([.5, .5j])
    w = np.ones(2)
    assert np.linalg.matrix_rank(np.column_stack((c.real, c.imag))) == 2
    data = ball.rows(a, c)
    lo, hi, _ = ball.enclose(data, w, 1.e-10)
    assert lo <= 1+1/math.sqrt(2) <= hi
    assert (2-hi)/np.linalg.norm(w) == pytest.approx((math.sqrt(2)-1)/2)
    z = np.angle(w@(a[:, 0].conj()*c))
    assert w@direct(a, c, 0, z) == pytest.approx(lo)
    assert w@direct(a, c, 0, -z) == pytest.approx(1.)
    assert w@direct(a, c, 0, np.array([0, math.pi/2])) > hi+.2
    with pytest.raises(ArithmeticError, match='mixture exceeds'):
        ball.diagnostic(data, w, w, [[0., z, 1.]], hi-.001)
    monkeypatch.setattr(ball, 'circle', lambda n: [(i, i+1) for i in range(n-1)])
    with pytest.raises(ValueError, match='circle'):
        ball.enclose(data, w, 1.e-5)


def test_periodic_singletons_and_degenerate_cases():
    # A maximum inside the wrap cell, at zero, and an order-four zero.
    for x in (-.11, 0.):
        a = np.array([[.5, .5*np.exp(1j*x)]])
        data = ball.rows(a, np.zeros(1))
        lo, hi, _ = ball.enclose(data, [1.], 1.e-8)
        assert abs(1-lo) < 1.e-8 and hi >= 1-1.e-15
        assert ball.enclose(data, [1.], 0., budget=0)[1] >= hi
    repeated = ball.rows(np.array([[.25, -.5, .25]]), np.zeros(1))
    for w in ([0.], [-1.]):
        lo, hi, _ = ball.enclose(repeated, w, 1.e-7)
        assert lo <= 0 <= hi < 1.e-7
    with pytest.raises(ValueError):
        ball.enclose(repeated, [math.nan], 0.)
    with pytest.raises(ValueError):
        ball.rows(np.array([[math.inf]]), np.ones(1))


@pytest.mark.parametrize('degree', [1, 5, 48])
def test_direct_two_angle_search_and_mixtures(degree):
    rng = np.random.default_rng(413+degree)
    a, c = np.split(rng.standard_normal((4, degree+2))+1j*rng.standard_normal((4, degree+2)),
                    [-1], axis=1)
    c = c.ravel()
    a, c = a/(3*degree), c/5
    w = np.array([.6, -.25, -.5, .1])
    data = ball.rows(a, c)
    lo, hi, _ = ball.enclose(data, w, 1.e-6)
    assert 0 < hi-lo < 2.e-6
    # Deliberately omit conjugation. This witness changes the support.
    grid = np.arange(2048)*2*np.pi/2048
    t = a@np.exp(-1j*np.outer(np.arange(degree+1), grid))
    wrong = w@(abs(t)**2+abs(c[:, None])**2)+2*abs((w*c)@t)
    assert abs(max(wrong)-hi) > 1.e-5
    for v in (1, -1):
        order = np.arange(4)[::v]
        phase = np.exp(1j*np.arange(4))
        alt = ball.rows((a*phase[:, None])[order], (c*phase)[order])
        other = ball.enclose(alt, w[order], 1.e-6)
        assert other[0] <= hi and other[1] >= lo
    pairs = rng.uniform(-np.pi, np.pi, (200, 2))
    values = np.array([w@direct(a, c, x, z) for x, z in pairs])
    assert max(values) <= hi
    if degree < 48:
        def loss(u):
            return -(w@direct(a, c, *u))
        best = min(minimize(loss, p, method='BFGS', tol=1.e-10).fun
                   for p in pairs[values.argsort()[-8:]])
        assert lo-1.e-8 <= -best <= hi
    q = ball.mixture(data, [[float(x), float(z), .25] for x, z in pairs[:5]])
    assert sum(float(v)*p for v, p in zip(w, q, strict=True)) <= hi


def test_known_fit_conflict_and_unresolved():
    a = np.array([[.5], [.5]])
    c = np.array([.5, .5j])
    base = np.full(2, .5)
    common = direct(a, c, .2, .7)
    r, steps = env.fit(a, c, base, common, (.2, .7), np.ones(2))
    assert np.linalg.norm(r) < 1.e-12
    np.testing.assert_allclose([float(x) for x in ball.mixture(ball.rows(a, c), steps)], common)
    r, _ = env.fit(a, c, base, np.ones(2), (.2, .7), np.array([1, 2]))
    _, hi, _ = ball.enclose(ball.rows(a, c), r, 1.e-8)
    assert (sum(r)-hi)/np.linalg.norm(r) > .20
    assert replay.conditional([2.145, 2.147], 2)['status'] == 'unresolved'
    assert replay.conditional([0., 0.], 2)['status'] == 'open'
    assert replay.conditional([2.15, 2.16], 100)['status'] == 'reject'


def test_fixture_ignores_answers_and_detects_leaks():
    key = 'L2-7093'
    entry = json.loads((law.HERE/'manifest.json').read_bytes())[key]
    info, tape, h = clock_trial.read(law.HERE, key, entry)
    d, tags = calibrate.records(info, tape, h)
    flipped, labels = calibrate.records(info, tape, -h)
    np.testing.assert_array_equal(tags, labels)
    use = tags[:, 1] != 0
    d, tags = d[use], tags[use]
    clean = env.settings(d)
    assert len(d) == 662
    with pytest.raises(ValueError, match='settings only'):
        env.design(d, tags, 'home', (.52, 1.37))
    reference = env.design(clean, tags, 'home', (.52, 1.37))[0]
    assert env.design(env.settings(flipped[use]), tags, 'home', (.52, 1.37))[0] == reference
    assert reference['singletons'] and not reference['old']['active']
    with pytest.raises(ValueError, match='duplicate'):
        replay.unique([(key, 1, 3)]*2)
    for x, y in [(math.nan, math.nan), (math.inf, 1.), (1, True), ({'a':1}, {})]:
        with pytest.raises(ValueError):
            replay.check(x, y)


def test_only_primary_expected_improvements_qualify():
    def case(name, old, fw):
        return env.proceed({'spindle':{name:{'fw':{'margin':[fw, fw+.01]},
                                           'old':{'margin':[old-.01, old]}}}})
    assert not case('wait', 1., 5.)
    assert not case('report', 1., 2.146)
    assert not case('home', 2.2, 2.29)
    assert case('home', 2.2, 2.31)


def test_mutate_both_streams_before_split(monkeypatch):
    key = 'L2-7093'
    entry = json.loads((law.HERE/'manifest.json').read_bytes())[key]
    info, tape, h = clock_trial.read(law.HERE, key, entry)

    def extract(a, b):
        def deliveries(root, **kwargs):
            yield key, info, tape, a, b
        monkeypatch.setattr(replay.split, 'deliveries', deliveries)
        return replay.audit(None, [key], {})

    ids, d, tags, y = extract(h, -h)
    flipped, damaged, labels, other = extract(-h, h)
    assert ids == flipped
    np.testing.assert_array_equal(tags, labels)
    np.testing.assert_array_equal(d, damaged)
    for arm in replay.fresh.ARMS:
        np.testing.assert_array_equal(y[arm], ~other[arm])
    for name in ('home', 'report'):
        assert env.design(d, tags, name, (.52, 1.37))[0] == env.design(
            damaged, labels, name, (.52, 1.37))[0]

    original = calibrate.records

    def leaking(info, tape, stream):
        data, groups = original(info, tape, stream)
        keep = stream[data['write']-1, data['receiver']] > 0
        return data[keep], groups[keep]

    monkeypatch.setattr(calibrate, 'records', leaking)
    with pytest.raises((AssertionError, ValueError)):
        extract(h, -h)


def test_deposited_decisions_follow_the_design():
    from hashlib import sha256
    from . import envelope_book, fresh, predict

    for name in ('pilot', 'replication'):
        result = json.loads((predict.HERE/f'envelope_{name}.json').read_bytes())
        replay.check(result, result)  # Reject any nonfinite number.
        design = {k:v for k, v in result.items() if k not in ('linear', 'scores', 'design_hash')}
        raw = (json.dumps(design, indent=2, allow_nan=False)+'\n').encode()
        assert sha256(raw).hexdigest() == result['design_hash']
        assert design['config'] == env.CONFIG
        assert design['configuration'] == env.digest(env.CONFIG)
        assert set(design['designs']) == set(result['scores']) == set(fresh.ARMS)
        if name == 'pilot':
            assert design['keys'] == fresh.RECEIVER_KEYS
            assert design['proceed'] == env.proceed(design['designs'])
            replay.check(result['linear'], json.loads((predict.HERE/'receiver.json').read_bytes()))
        else:
            assert design['keys'] == envelope_book.reservation()
        assert result['linear']['manifests'] == design['manifests']
        for arm, models in design['designs'].items():
            assert set(models) == set(env.NAMES)
            for key, row in models.items():
                scores = result['scores'][arm][key]
                pick = 'fw' if row['fw']['margin'][0] > row['old']['margin'][0] else 'old'
                assert row['choice'] == pick
                assert row['distance_lower'] <= row['distance_upper']
                for label in ('old', 'fw'):
                    lo, hi = scores[label]
                    assert 0. <= hi-lo <= .001
                    assert hi-lo == pytest.approx(row[label]['width'], abs=1.e-10)
                if name == 'replication':
                    replay.check(scores['conditional'], replay.conditional(scores[pick], design['signs']))
                else:
                    assert 'conditional' not in scores
