"""Audit direction, availability, placement and detector-error reuse on a prior archive."""

import json

import numpy as np
import pytest

from ...unison_loom import balance
from .. import clock_trial as trial
from . import meters, score


@pytest.fixture(scope='module')
def archive():
    base = trial.ROOTS['spindle']
    key = 'L2-7093'
    entry = json.loads((base/'manifest.json').read_bytes())[key]
    info, tape, h = trial.read(base, key, entry)
    chart = meters.Chart.from_report(info)
    run = meters.Meters.read(info, tape, chart)
    return info, tape, h, chart, run


def test_independent_loops_and_gains(archive):
    info, tape, h, chart, run = archive
    incidence = balance.design(info)[0]
    c = balance.loops(info, incidence)
    np.testing.assert_array_equal(chart.turn, c.T)
    flux = balance.observations(info, tape, h)[2]
    all_loops = (2*tape['rate'][:, :, 1]-3*tape['rate'][:, :, 3])/5
    remote = set()
    seen = {0}
    for _ in range(3):
        seen |= {j for i in seen for j in info['neighbors'][i]}
    for j in seen:
        if set(info['faces'][j]).isdisjoint(info['faces'][0]):
            remote.add(j)
    assert remote == set(meters.HOMES[1:])
    for k, home in enumerate(meters.HOMES):
        np.testing.assert_array_equal(chart.select[k].sum(axis=0), incidence[home])
        outside = list(set(range(c.shape[1]))-set(info['faces'][home]))
        assert not chart.force[k][:, outside].any()
        np.testing.assert_allclose(run.impulse[:, k], all_loops@chart.force[k].T, atol=1.e-13)
        for i, side in enumerate(chart.sides[k]):
            s = incidence[home, side]
            np.testing.assert_array_equal(run.gain[:, k, i], s*flux[:, side])
            np.testing.assert_allclose(chart.force[k, i], -2*s*c[side]/abs(c).sum(axis=0))
    assert np.all(np.linalg.matrix_rank(chart.maps) == 2)


def short(run, n):
    return meters.Meters(*(getattr(run, k)[:n].astype(bool if k == 'quiet' else float)
                           for k in meters.Meters.__dataclass_fields__))


def test_history_is_local_and_no_window_runs_across_settlements(archive):
    *_, run = archive
    data = meters.Panel.collect([short(run, n) for n in (3, 4, 8, 9, 10)])
    assert data.start.tolist() == [19, 28, 29]
    assert data.ordinal.tolist() == [4, 4, 5]
    assert data.length.tolist() == [9, 10, 10]
    for k in range(len(meters.HOMES)):
        prefix = short(run, 10)
        for key in ('close', 'opening', 'gain', 'impulse'):
            arr = getattr(prefix, key)
            arr[4:] = np.nan
            arr[:, np.arange(7) != k] = np.nan
        f = meters.Forecast.prepare(prefix, np.array([4]))
        np.testing.assert_allclose(f.send[0, k], data.forecast.send[0, k])
        c, o, a, g = (getattr(run, key)[:4, k] for key in ('close', 'opening', 'impulse', 'gain'))
        expected = (a[3]-a[0])/24-sum(c[:-1])/48-sum(o[1:])/96-sum(g)/6
        np.testing.assert_allclose(f.send[0, k], expected)
        if k == 0:
            local = -(sum(c)+g[1]+2*g[2]+3*g[3])/256
            np.testing.assert_allclose(f.here[0], local)
    with pytest.raises(ValueError):
        meters.Forecast.prepare(run, np.array([3]))


def test_score_by_direct_windows_and_shared_errors(archive):
    *_, chart, run = archive
    data = meters.Panel.collect([short(run, 16)])
    u = data.forecast.send[:, 0]
    scores = score.matrices(data, chart, u, score.REMOTE, chart.maps)
    # Independently add the linear coefficients at each observed address,
    # including repetitions of a loop at different receiving homes.
    for name in ('electric', 'loop'):
        electric = name == 'electric'
        design = chart.select if electric else chart.force
        errors = np.zeros((16, design.shape[-1], 3, 3))
        actual = np.zeros((3, 3))
        gain = 0.
        loss = 0.
        for start, w in zip(data.start, u, strict=True):
            for j, b in enumerate(chart.maps, 1):
                if electric:
                    y = (run.opening[start+4, j]-run.opening[start, j]
                         - run.gain[start:start+4, j].sum(axis=0))
                else:
                    y = run.impulse[start:start+4, j].sum(axis=0)
                gain += y@y-(y-w@b)@(y-w@b)
                loss += y@y
                actual += np.outer(w, y@b.T)
                effect = np.einsum('i,ja->aij', w, b@design[j])
                if electric:
                    errors[start+4] += effect
                    errors[start] -= effect
                else:
                    errors[start:start+4] += effect
        direct = errors.reshape(-1, 9)
        np.testing.assert_allclose(score.baseline(data, score.REMOTE, data.ordinal >= 4)[name],
                                   loss)
        cross, left, right = scores[name]
        np.testing.assert_allclose(actual, cross, atol=1.e-13)
        np.testing.assert_allclose(2*np.trace(cross)-np.sum((u@chart.maps)**2), gain)
        variance = 3 if electric else 39/25
        np.testing.assert_allclose(variance*direct.T@direct, np.kron(left, right), atol=1.e-13)


def test_reflection_and_projection(archive):
    *_, chart, run = archive
    data = meters.Panel.collect([run])
    u = data.forecast.send[:, 0]
    part, dim = data.remove_history(u, score.REMOTE)
    assert dim > 1
    assert np.abs(part.mean(axis=0)).max() < 1.e-10
    for key, homes in (('gain', slice(None)), ('close', score.REMOTE)):
        previous = run.history(data.start, homes, key).reshape(len(u), -1)
        assert np.abs(previous.T@part).max() < 1.e-9
    keep = data.ordinal >= 4
    flipped = np.eye(3)-2*np.outer(meters.BASIS[:, 1], meters.BASIS[:, 1])
    direct = score.evaluate(data, chart, u, score.REMOTE, chart.maps, keep)
    other = score.evaluate(data, chart, u, score.REMOTE, chart.maps@flipped, keep)
    delta = score.orientation(data, chart, u, score.REMOTE, chart.maps)
    for key in ('loop', 'electric'):
        diff = np.mean(direct[key]['gain'])-np.mean(other[key]['gain'])
        np.testing.assert_allclose(np.mean(delta[key]), diff)


def test_rank_and_empty_windows(archive):
    *_, chart, run = archive
    data = meters.Panel.collect([short(run, 10)])
    result = score.scores(data, chart)
    assert len(result['panels']) == 26
    for key in ('loop', 'electric'):
        assert result['panels']['in_64_all'][key] == dict(gain=None, rank=None)
        assert result['coefficients']['in']['difference'][key] is None
    one = np.outer(meters.BASIS[:, 0], meters.BASIS[:, 0])
    eye = np.eye(3)
    assert score.rank(eye, one, eye) is None
    assert score.rank(eye, eye, one) is None
    assert score.rank(100*one, eye, eye)['one_bound'] == pytest.approx(1.)
    assert score.rank(100*eye, eye, eye)['one_bound'] < score.ALPHA
    none = score.scores(meters.Panel.collect([short(run, 8)]), chart)
    assert none['panels']['out_partial']['starts'] == 0
    assert none['panels']['local_4_all']['electric']['rank'] is None
