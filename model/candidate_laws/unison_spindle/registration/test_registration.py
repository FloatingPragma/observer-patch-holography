"""Check the gain inversion, detector errors and the two concealed messages."""
import json
from pathlib import Path

import numpy as np
import pytest

from ...unison_loom import balance
from .. import clock_trial as trial, law
from ..paired_signals import choice
from . import meters, signals, bounds, read

HERE = Path(__file__).parent


def test_window_origin_and_pure_shift():
    rng = np.random.default_rng(42)
    y = rng.normal(size=(47, 21))*40
    for lag in (-6, -2, 0, 3, 6):
        x = np.zeros_like(y)
        x[meters.CORE] = 2*y[meters.CORE-lag]+rng.normal(size=y.shape[1])*50
        parts = meters.products(meters.Meters(x, y, y))
        fit = bounds.interval(parts)
        assert fit['pure'] == [lag]
        assert fit['mean'][0] <= lag <= fit['mean'][1]
        assert fit['gain'][0] < 2 < fit['gain'][1]
    result = bounds.interval(meters.products(meters.Meters(-y, y, y)))
    assert result['status'] == 'empty'
    assert result['mean'] is None


def test_mixture_is_distinct_from_a_single_lag():
    y = np.random.default_rng(28).normal(size=(47, 15))*100
    x = y.copy()
    t = meters.CORE
    x[t] = .25*y[t+4]+.75*y[t-2]
    fit = bounds.interval(meters.products(meters.Meters(x, y, y)))
    assert fit['pure'] == []
    assert .35 < fit['mean'][0] <= .5 <= fit['mean'][1] < .65
    assert 2.5 <= fit['absolute'] < 2.65
    y.fill(0.)
    blank = bounds.interval(meters.products(meters.Meters(x, y, y)))
    assert blank['pure'] == list(meters.LAGS)
    assert blank['mean'] == [-6, 6]


def test_projection_covariance_against_raw_meter_incidence():
    rng = np.random.default_rng(4)
    guide = rng.normal(size=(47, 8))
    B = rng.normal(size=(8, 4))
    data = meters.Meters(guide, guide, guide, B)
    _, _, _, cx, cy = meters.products(data)
    # Construct every reading's coefficients on the original independent noises.
    w = meters.shifted(guide)
    h = np.diff(np.eye(35), axis=0)
    mx = meters.flat(np.einsum('itj,tk->ikj', w, h))
    my = meters.flat(np.einsum('itj,jk->itk', w, B))
    np.testing.assert_allclose(cx, 3*mx@mx.T)
    np.testing.assert_allclose(cy, (3*13/25)*my@my.T)
    a, b = signals.covariance(w[0], B)
    mat = np.einsum('te,ts->tse', w[0], h).reshape(34, -1)
    np.testing.assert_allclose(a, 3*mat@mat.T, atol=1.e-12)
    np.testing.assert_allclose(np.diag(b), 3*13/25*np.linalg.norm(w[0]@B, axis=1)**2)
    assert np.count_nonzero(b-np.diag(np.diag(b))) == 0


def test_pure_exclusion_never_discards_a_witness():
    rng = np.random.default_rng(87)
    for _ in range(50):
        m, F, a, b = rng.normal(size=(4, 17))
        a, b = abs(a), abs(b)
        s = 10.**rng.uniform(-5., 5.)
        F = m*s+np.hypot(s*a, b)*rng.uniform(-1., 1., size=17)
        data = m, F[:, None], a, b
        assert bounds.point(data, 0)


def test_archive_receivers_and_distinct_meters():
    key = 'L2-7093'
    entry = json.loads((law.HERE/'manifest.json').read_bytes())[key]
    info, tape, h = trial.read(law.HERE, key, entry)
    bits = tape['lo'] > tape['hi']
    pair = choice.choose(info, bits)
    assert pair == (33, 1, 381)
    ledger = choice.disclosed(info, bits, pair)
    rows = list(meters.windows(pair, info, tape, h))
    assert len(rows) == 8
    for kind, _, _, data in rows:
        if kind == 'force':
            assert not data.guide[0].any()
        assert np.isfinite(np.array(meters.products(data)[1])).all()
    # The masks use the same corners as the original detector.
    D = balance.design(info)[0]
    B = balance.loops(info, D)
    initial = tape['lo'][0]-tape['hi'][0]
    args = info, initial, pair, ledger, bits[1, 381]
    _, bands, _, _ = next(choice.axes(*args, second=bits[33, 381]))
    for name, homes, edges in meters.groups(info, B, 381):
        np.testing.assert_array_equal(edges, (B[:, ~bands[name]] == 0).all(axis=1))
        assert not edges[381]
        assert not np.any(D[homes][:, ~edges])
    observed = dict(signals.measure(pair, info, tape, h, ledger))
    flipped = dict(signals.measure(pair, info, dict(tape, rate=-tape['rate']), h, ledger))
    assert len(observed) == 4
    for key, (values, _) in observed.items():
        np.testing.assert_array_equal(values[0], flipped[key][0][0])
        np.testing.assert_array_equal(values[1], -flipped[key][0][1])
        assert values.any()


def test_centroid_with_correlated_noise():
    x = np.linspace(0., 4., len(signals.LAGS))
    h = np.diff(np.eye(len(x)+1), axis=0)
    cov = h@h.T
    assert signals.centroid(x*0., cov) is None
    lo, hi = signals.centroid(x, cov)
    assert lo < x@signals.LAGS/x.sum() < hi
    for t in (lo, hi):
        w = signals.LAGS-t
        assert abs(w@x) == pytest.approx(signals.read.Z*np.sqrt(w@cov@w))


def test_deposited_calibration():
    evidence = json.loads((HERE/'calibration.json').read_bytes())
    assert evidence['loom_matches']
    for arm in ('spindle', 'javascript'):
        for name, outcome in evidence[arm].items():
            lag = int(name.endswith('_late'))
            assert read.change(outcome['panels']) == outcome['change']
            assert outcome['change'][0] < 0 < outcome['change'][1]
            for row in outcome['panels'].values():
                assert row['unit'] and row['pure'] == [lag]
                assert row['mean'][0] < lag < row['mean'][1]
                assert row['gain'][0] < 1
                assert row['gain'][1] is None or row['gain'][1] > 1


def test_archived_choice_and_centroid_controls():
    arms = json.loads((HERE/'transmissions.json').read_bytes())
    for arm in arms.values():
        for key, row in arm.items():
            assert row['loops']['hits'] == 14
            assert row['electric']['hits'] == (12 if key == 'first_far' else 14)
            assert (row['electric']['tail'] > .001) == (key == 'first_far')
            assert row['equality']['tail'] > .001
        for send in ('first', 'repeat'):
            a, b = [arm[send+'_'+k]['loops']['centroid'] for k in ('near', 'far')]
            assert b[0] > a[1]
