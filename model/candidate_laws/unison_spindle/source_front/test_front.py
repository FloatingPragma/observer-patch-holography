"""Tests of the mask, causal support, sign exchange and the rank comparison."""

from math import comb

import numpy as np
import pytest

from model.candidate_laws.chime import sphere
from model.candidate_laws.unison_dwell.read import receive
from model.candidate_laws.unison_loom import connection, reader
from model.candidate_laws.unison_spindle import clock
from model.candidate_laws.unison_spindle.source_front import distance, forecast, panel, shape, study, timing
from model.candidate_laws.unison_spindle.surface_memory import mirror, returns


@pytest.fixture(scope='module')
def archive():
    info, tape, _, _ = receive(clock.HERE/'records/L2-6093')
    initial = study.released(info)
    grid = reader.layout(initial)
    mesh = connection.Mesh(initial)
    chart = returns.chart(initial)
    words = sphere._codes(info).reshape(grid.n, -1, 3)
    contrast = tape['lo'][0]-tape['hi'][0]
    start = forecast.prepare(initial, grid, chart, mesh, words[:, 0], contrast)
    return initial, grid, chart, mesh, words, start


def test_launch_is_an_involution(archive):
    info, grid, chart, mesh, words, start = archive
    assert len(start.ids) > 0
    assert set(info) == {'level', 'faces', 'neighbors', 'ballots', 'partners', 'initial_loads'}
    opposite = forecast.prepare(info, grid, chart, mesh, words[:, 0], start.contrasts[0])
    np.testing.assert_array_equal(opposite.ids, start.ids)
    np.testing.assert_array_equal(opposite.contrasts, start.contrasts)
    np.testing.assert_array_equal(np.flatnonzero(start.contrasts[0] != start.contrasts[1]), start.ids)
    upper = words[grid.pair[:, 1], 0, grid.slot[:, 1]].astype(int)
    even = (upper//27+upper//9 % 3) % 2 == 0
    incident = [set(info['faces'][i]) & set(info['faces'][j]) for i, j in grid.pair]
    other = [j for j, rings in enumerate(incident)
             if even[j] and max(chart.distance[0, list(rings)]) <= 4]
    np.testing.assert_array_equal(start.ids, other)
    with pytest.raises(ValueError, match='first report'):
        panel.select(grid, chart, words)


def test_later_integer_drive_only_turns_the_first_unknown_phase(archive):
    _, grid, _, mesh, words, start = archive
    drive = mirror.gains(grid, words[:, :4])
    full, error = forecast.predict(grid, mesh, start.contrasts, drive, start.distance)
    assert error < 1.e-9
    assert forecast.magnitude_error(start, full) < 1.e-10
    # The complex answers do change with the later drive.
    assert abs(full['ring'][:, 1]-start.reports['ring'][:, 1]).max() > .001
    damaged = full['ring'].copy()
    damaged[:, 1] *= .5
    with pytest.raises(ArithmeticError, match='magnitude'):
        forecast.magnitude_error(start, dict(ring=damaged))


def test_support_and_off_site_mask(archive):
    info, grid, _, _, _, start = archive
    source = set(grid.pair[start.ids].ravel())
    ring = start.distance['ring']
    assert all(ring[v] <= 1 for i in source for v in info['faces'][i])
    # At every later close, also require a whole contact before an
    # activated ring can change the next one.
    for name in forecast.CHANNELS:
        left, right = start.reports[name]
        diff = abs(left-right).max(axis=-1)
        for t, row in enumerate(diff):
            assert row[start.distance[name] > t+1].max(initial=0.) < 1.e-11
        assert diff[0, start.distance[name] == 1].max() > .001
        cutoff = start.distance[name] >= 2
        readings = right.copy()
        readings[:, ~cutoff] = np.nan
        scores = shape.margins(start.reports[name], readings, start.distance[name])
        assert scores['two'] > 0
        assert all(np.isfinite(scores[k]) for k in ('three', 'four', 'early'))


@pytest.mark.parametrize('bands', shape.BANDS)
def test_projection_and_reflection(archive, bands):
    start = archive[-1]
    statistic = start.reports['electric']
    x = statistic[1]-statistic[0]
    d = start.distance['electric']
    frame = shape.design(x, d, bands)
    assert frame is not None
    vectors, time = frame
    for v in vectors:
        np.testing.assert_allclose(v@v, 1., atol=1.e-12)
    np.testing.assert_allclose(time@time.T, np.eye(len(bands)), atol=1.e-12)
    np.testing.assert_allclose(time.sum(axis=1), 0., atol=1.e-12)
    assert shape.determinant(x, x, d, bands)['sign'] == 1
    assert shape.determinant(x, x+5, d, bands)['sign'] == 1
    assert shape.determinant(x[:len(bands)], x[:len(bands)], d, bands) is None
    rng = np.random.default_rng(39)
    k = len(bands)
    # Construct a rank k-1 mean with arbitrary detector offsets. Reflect
    # the projected noise along a time direction annihilating the mean.
    offsets = rng.normal(size=x.shape[1:])
    mean = rng.normal(size=(len(x), k-1))@rng.normal(size=(k-1, x.shape[1]))
    signal = shape.project(mean[:, :, None]+offsets, d, bands, frame)
    u = np.linalg.svd(signal)[0][:, -1]
    R = np.eye(k)-2*np.outer(u, u)
    np.testing.assert_allclose(R@signal, signal, atol=1.e-12)
    noise = rng.normal(size=(k, k))
    np.testing.assert_allclose(np.linalg.norm(R@noise), np.linalg.norm(noise))
    np.testing.assert_allclose(shape.expand(signal+R@noise), -np.linalg.det(signal+noise),
                               rtol=0., atol=1.e-11)


def test_exact_worst_case_count():
    assert shape.TESTS == 26
    for n in (16, 128):
        for wins in range(n+1):
            bound = shape.lower_count(n, wins)
            for k in {bound, max(0, bound-1)}:
                numerator = sum(comb(n-k, i) for i in range(wins-k, n-k+1))
                excluded = numerator*2600 <= 2**(n-k)
                assert excluded == (k < bound)


def test_distance_score_independent_of_origins_and_coordinate_frames(archive):
    start = archive[-1]
    theta = np.random.default_rng(42)
    for channel in forecast.CHANNELS:
        p = start.reports[channel]
        x = (p[1]-p[0])[:, start.distance[channel] == 1]
        y = x+theta.normal(size=x.shape)
        expected = distance.signs(x, y)
        assert expected == distance.signs(x-3, y+5)
        assert expected == distance.signs(-x, -y)
        tc = theta.permutation(len(x))
        idx = theta.permutation(x.shape[1])
        assert expected == distance.signs(x[tc][:, idx], y[tc][:, idx])
        assert distance.signs(x, x) == {k: 1 for k in distance.ORDERS}
        assert distance.signs(x*0, x) == {k: None for k in distance.ORDERS}
        # A separate eigensystem in the original coordinates.
        a = (x-x.mean(axis=0)).reshape(len(x), -1)
        b = (y-y.mean(axis=0)).reshape(len(x), -1)
        vec = np.linalg.eigh(a@a.T)[1][:, ::-1]
        for k in distance.ORDERS:
            subspace = vec[:, :k]
            alt = subspace.T@b@a.T@subspace
            assert np.linalg.slogdet(alt)[0] == expected[k]


def test_tails_and_separation():
    from scipy.special import ndtr
    assert distance.TESTS == 36
    values = np.array([distance.separation(k, 128) for k in range(129)])
    assert np.all(np.diff(values) >= 0) and values[64] == 0
    for k in (93, 128):
        p = ndtr(values[k]/np.sqrt(6))
        # At the returned positive limit the optimized exponential
        # tail for a Bernoulli sum agrees with the allocated risk.
        if k == 128:
            tail = p**128
        else:
            factor = k*(1-p)/((128-k)*p)
            tail = (1-p+factor*p)**128/factor**k
        assert tail == pytest.approx(distance.RISK, rel=1.e-10)


def test_two_families_use_separate_error_budgets(archive):
    start = archive[-1]
    initial, local = {}, {}
    for kind in forecast.CHANNELS:
        x = start.reports[kind]
        diff = x[1]-x[0]
        initial.update(shape.tests(kind, start, start.reports, x[1], diff, True))
        local.update(distance.tests(kind, start, start.reports, diff))
    assert len(set(initial) | set(local)) == 62
    assert len(shape.summarize([initial])) == 26
    assert len(distance.summarize([local])) == 36
    with pytest.raises(ValueError, match='incomplete'):
        distance.summarize([local, initial])


def test_timing_uses_first_settings_and_keeps_short_windows(archive):
    from scipy.stats import norm
    start = archive[-1]
    means = start.reports['ring']
    diff = means[1]-means[0]
    full = {'ring': 2*means}
    a = timing.measure('ring', start, full, diff)
    b = timing.measure('ring', start, full, -diff[:3])
    panel_results = timing.summarize([a, b, {}])['intervals']
    for d in timing.DISTANCES:
        cuts = panel_results[f'ring_{d}']
        assert str(d-1) not in cuts
        assert panel_results[f'electric_{d}'][str(d)] is None
        for key, result in cuts.items():
            index = int(key)-1
            n = 2 if index < 3 else 1
            assert result['starts'] == n
            vec = diff[index, start.distance['ring'] == d]
            assert result['readings'] == n*vec.size
            scale = np.linalg.norm(vec)*np.sqrt(n)
            assert result['forecast'] == pytest.approx(scale)
            assert result['projected'] == pytest.approx(scale if n == 1 else 0)
            assert result['disclosed'] == pytest.approx(2*scale)
            z = norm.isf(.01/224)
            assert result['best_power'] == pytest.approx(norm.sf(z-2*scale/np.sqrt(6)))
    empty = timing.estimate([(3, 0., 0., 0., 0.)])
    assert 'projected' not in empty and empty['best_power'] == pytest.approx(.01/224)
