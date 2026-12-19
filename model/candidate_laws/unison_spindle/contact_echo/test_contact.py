"""On checked-in deliveries, challenge the choices, the clocks and the forecast cut."""

from dataclasses import asdict, replace
import json

import numpy as np
import pytest

from ...unison_loom import balance, law as loom
from .. import clock, clock_trial as trial, law
from . import audit, joint, meters, opening, pair_check, rates, routes, timing


def test_either_station_can_run_arbitrarily():
    p = np.array([.92, .1, .95, .95])
    q = np.array([.2, .8, .15, .16])
    design = joint.design(np.array([0, 0, 1, 1]), p, q, 2)
    bits = joint.WORDS[:16, :4].astype(bool)
    results = np.stack([joint.score(design, x) for x in bits])
    values = np.exp(results[:, 0, 1]).reshape(4, 4)
    np.testing.assert_array_equal(results[:, 1], 0.)
    for cols, scores in ((slice(0, 2), values), (slice(2, 4), values.T)):
        # Fix each possible answer at the other station.
        local = joint.WORDS[:4, :2]
        for error in (-joint.ERROR, 0., joint.ERROR):
            rates = q[cols]+error
            prob = np.where(local, rates, 1-rates).prod(axis=1)
            assert np.max(scores@prob) <= 1.+1.e-12
    assert np.where(bits, p, 1-p).prod(axis=1)@values.ravel() > 1.
    sample = np.column_stack([np.ones(8), np.full(8, 2.)])
    assert joint.bound(sample)['minimum_exceptions'] == 5


def test_two_launches_one_exact_reception():
    from . import shared_arrival
    for base in (law.HERE, loom.HERE):
        answer = shared_arrival.resolve(base)
        assert answer['markers'] == [((127, 1, 16), (186, 11, 12)),
                                     ((127, 4, 16), (186, 11, 12))]
        assert answer['meetings'] == [17, 23]
        assert answer['assignments'] == (
            [[0, 1, 2, 1]]*4 + [[1, 1, 2, 1]]*2 + [[1, 0, 1, 1], [1, 0, 1, 0]])


def records(base):
    key = 'L2-6093'
    entry = json.loads((base/'manifest.json').read_bytes())[key]
    return trial.read(base, key, entry)


@pytest.fixture(scope='module')
def archive():
    info, tape, h = records(law.HERE)
    return info, tape, h, *routes.inputs(info, tape['lo']-tape['hi'])


def test_change_one_bit_and_reselect(archive):
    info, tape, _, circuit, words, flips = archive
    trip, delta = circuit.select(words, flips)
    assert trip.markers() == ((34, 7, 30), (68, 18, 19))
    contact = int(circuit.index[trip.gate])
    assert (contact, trip.steps, trip.matched) == (74, 8, 36)
    assert set(delta.ravel()) == {-1, 0, 1}
    np.testing.assert_array_equal(delta.sum(axis=0), 0)
    other, toggled, _ = circuit.alternate(words, flips, trip)
    assert np.count_nonzero(toggled != flips) == 1
    reverse, opposite = circuit.select(other, toggled)
    assert reverse == trip
    np.testing.assert_array_equal(opposite, -delta)
    measured = meters.readings(info, tape, words, delta, trip)
    assert audit.verify(info, tape, words, trip, contact, measured) < 1.e-12
    with pytest.raises(ValueError, match='changed route'):
        audit.verify(info, tape, words, replace(trip, path=trip.path[:-1]), contact, measured)
    changed = dict(tape, close=tape['close'].copy())
    changed['close'][trip.back] += balance.design(info)[0][trip.A]
    with pytest.raises(ArithmeticError, match='electric'):
        audit.verify(info, changed, words, trip, contact, measured)
    blocked = routes.Circuit(info)
    blocked.flags = list(blocked.flags)
    blocked.flags[trip.begin+1] = -1
    assert blocked.alternate(words, flips, trip) is None


def test_local_clock_cuts(archive):
    info, tape, h, circuit, words, flips = archive
    primary, _ = circuit.select(words, flips)
    trips = circuit.windows(words, flips, primary)
    assert trips[0] == primary and len(trips) == 10
    x = tape['lo']-tape['hi']
    learned = timing.calibration()
    with pytest.raises(ValueError, match='intervals'):
        timing.windows([primary, primary], h != 0)
    with pytest.raises(TypeError):
        timing.designs(info, x, h, trips, learned)
    data, (error, delay_error) = timing.designs(info, x, h != 0, trips, learned)
    assert error < 1.e-7 and delay_error < 1.e-10
    assert not any('plus' in data[arm].dtype.names for arm in ('spindle', 'loom'))
    assert np.any(data['age'] > data['exposure'])
    assert data['span'][:, :, 1].sum() == data['exposure'].sum()
    assert data['span'][0, :, 0].tolist() == [23, 1]
    other = records(loom.HERE)[2]
    bits = timing.answers(data, h, other)
    np.testing.assert_array_equal(timing.answers(data, -h, -other), ~bits)
    stats = rates.compare(dict(**data, bits=bits), data['selected'] % 2 == 0)
    assert stats['spindle']['informative_delay'] > 0
    assert stats['loom']['informative_delay'] == 0
    counts, logs = pair_check.check(info, tape, h, other,
                                    [asdict(r) for r in trips], learned)
    np.testing.assert_array_equal(counts[:, :2], data['span'][:, :, :2].sum(axis=0))
    for k, (tables, use, j) in joint.predictions(data).items():
        np.testing.assert_allclose(joint.score(tables, bits[use, j])[:, 1], logs[k],
                                   atol=1.e-7, rtol=0.)
    for j, arm in enumerate(('spindle', 'loom')):
        use = data['selected'] % 2 == 0
        ref = rates.logged(data['forecast'][use, j], bits[use, j]).sum()
        cover = stats[arm]['cover']
        for r in np.linspace(0., 2., 101):
            amp = clock.amplitude(data[arm][use], *(timing.NATIVE[j]*r))
            if ref-rates.logged(abs(amp)**2, bits[use, j]).sum() < rates.LIMIT:
                assert any(a <= r <= b for a, b in cover)


def test_unmarked_hand_and_stop_wait(archive):
    info, tape, h, *_ = archive
    mask = h[:8] != 0
    x = tape['lo'][:8]-tape['hi'][:8]
    view = dict(info, passes=8)
    d = clock.design(view, x, mask.astype(int))
    pair = timing.NATIVE[0]
    for take in (np.ones_like(mask), np.zeros_like(mask), mask):
        w = clock.design(view, x, mask.astype(int), window=(take, *pair))
        np.testing.assert_allclose(clock.amplitude(w, *pair), clock.amplitude(d, *pair), atol=1e-12)
    stopped = clock.design(view, x, mask.astype(int), stop_wait=True)
    marked = clock.design(view, x, mask.astype(int), window=(mask, 0., 0.))
    np.testing.assert_array_equal(stopped['age'], marked['age'])
    np.testing.assert_allclose(stopped['poly'], marked['poly'], atol=1.e-12)
    with pytest.raises(ValueError, match='incompatible'):
        clock.design(view, x, mask.astype(int), window=(mask[:-1], *pair))


def test_opening_forecast_in_opposite_legal_order(archive):
    info, _, _, c, words, _ = archive
    x = words[:, 0, 0].astype(int)//27-1
    step, fixed = opening.forecast(info['partners'], x)
    np.testing.assert_allclose(step.sum(axis=0), 1.)
    np.testing.assert_allclose(step.sum(axis=1), 1.)
    # Propagate one source and kill paths the instant they reach a second neighbor.
    source = int(np.flatnonzero(x)[0])
    restricted = np.eye(c.n)[source]
    allowed = {source, *info['partners'][source]}
    field = x.astype(float)
    for k in range(1, max(opening.HORIZONS)+1):
        for _, left, right, *_ in c.orders[1]:
            field[left] = field[right] = (field[left]+field[right])/2
            restricted[left] = restricted[right] = (restricted[left]+restricted[right])/2
            for site in set(left) | set(right):
                if site not in allowed:
                    restricted[site] = 0.
        if k not in fixed:
            continue
        mean, weights, proxy = fixed[k]
        np.testing.assert_allclose(field, mean, atol=1.e-13)
        assert np.isclose(weights[0, source]-weights[1, source],
                          (restricted[source]-8.**(-k))*x[source])
        v = weights.copy()
        budget = np.zeros(len(v))
        for _ in range(k):
            for _, left, right, *_ in reversed(c.orders[0]):
                budget += np.sum((v[:, left]-v[:, right])**2, axis=1)/4
                v[:, left] = v[:, right] = (v[:, left]+v[:, right])/2
        np.testing.assert_allclose(budget, proxy, atol=1.e-12)
    # Force an early cut. Project the first actual close without further data.
    y = (words[:, :1, 2].astype(int)//3 % 3-1).T
    D = balance.design(info)[0]
    stats = opening.measure(info['partners'], x, y, np.zeros((1, D.shape[1])), D)
    for row, (k, (mean, w, _)) in zip(stats, fixed.items(), strict=True):
        expected = w@(np.linalg.matrix_power(step, k-1)@y[0]-mean)
        np.testing.assert_allclose(row[:, 1], expected, atol=1.e-12)
