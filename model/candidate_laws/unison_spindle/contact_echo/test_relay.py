"""Audit the two-choice selection, time cuts, projections and four-way bound."""

from dataclasses import replace
from itertools import product
import json

import numpy as np
import pytest

from .. import clock_trial as trial, law
from . import panel, relay, relay_signals as signals, routes


@pytest.fixture(scope='module')
def archive():
    base = law.HERE
    key = 'L2-7093'
    info, tape, h = trial.read(base, key, json.loads((base/'manifest.json').read_bytes())[key])
    return info, tape, h, *relay.select(info, tape)


def test_separate_bookings():
    first = sum(panel.GROUPS.values(), [])
    second = sum(panel.RELAYS.values(), [])
    assert len(set(first+second)) == 1536
    assert (second[0], second[-1]) == ('L2-4194093', 'L2-4961093')


def test_return_truth_table_and_reselection(archive):
    info, tape, _, z, settings, labels = archive
    assert z.markers() == ((259, 2, 13), (127, 3, 4))
    assert z.unit == -1 and z.local == 9
    assert labels == (1, 1)
    c, words, flips = routes.inputs(info, tape['lo']-tape['hi'])
    for (x, y), (v, f) in settings.items():
        assert z.assignment(f) == (x, y)
        assert relay.choose(info, c, v, f) == z
        again = relay.table(c, v, f, z)
        for k in settings:
            np.testing.assert_array_equal(again[k][0], settings[k][0])
        assert v[z.B, z.receive, 2]//3 % 3 == 1-x
        assert v[z.A, z.back, 2]//3 % 3 == 1-x*y
    for fake in (replace(z, local=z.local+1), replace(z, unit=1)):
        with pytest.raises(ValueError):
            relay.table(c, words, flips, fake)


def test_forecast_does_not_read_assignments_or_later_gains(archive):
    info, tape, _, z, settings, _ = archive
    opening = tape['lo'][0]-tape['hi'][0]
    for prefix in (True, False):
        count = z.release+1 if prefix else info['passes']
        cut = {k:(v[:,:count], None) for k,(v, _) in settings.items()}
        expected, edges = signals.forecasts(info, opening, z, settings, prefix=prefix)
        reduced, _ = signals.forecasts(info, opening, z, cut, prefix=prefix)
        np.testing.assert_array_equal(reduced, expected)
        check, _ = signals.forecasts(info, opening, z, cut, direct=True, prefix=prefix)
        np.testing.assert_allclose(check, expected, rtol=0., atol=1.e-7)
        assert len(edges) == 3
        assert np.linalg.norm(expected[1]-expected[2]) > 0.


def test_cut_before_first_different_word(archive):
    info, tape, _, z, settings, labels = archive
    result = signals.read(info, z, tape, settings, labels)
    changed = {k:v.copy() for k,v in tape.items()}
    for k in ('rate', 'lo', 'hi', 'close'):
        changed[k][z.local:] += 1.e3
    again = signals.read(info, z, changed, settings, labels)
    for k in signals.INSTRUMENTS:
        assert result[k+'_before'] == again[k+'_before']
        assert result[k+'_full'] != again[k+'_full']
        assert result[k+'_early'] == again[k+'_early']


def test_unknown_offset_and_late_scale():
    delta = np.arange(30, dtype=float).reshape(10, 3)**2
    scale = np.sqrt(delta+1.)
    for k in signals.LAGS:
        r = signals.residual(delta, scale, k)
        assert np.linalg.norm(r) > 1.e-6
        np.testing.assert_allclose((r/scale).sum(axis=0), 0., atol=1.e-12)
        late = np.zeros_like(delta)
        late[k:] = delta[:-k]
        assert abs(signals.dot(r, late/scale)) < 1.e-10
        assert abs(signals.dot(r, delta/scale-r)) < 1.e-10
    assert signals.residual(delta[:0], scale[:0], 1).size == 0


def test_arbitrary_additive_means_and_capping():
    table = np.array([3., 7., -4.]).reshape(3, 1, 1)
    scale = np.ones((1, 1))
    for base, first, second in product((-1.e3, -1., 0., .1, 1., 1.e3), repeat=3):
        scores = []
        for x, y in relay.CASES:
            value = (base+x*first+y*second)*scale
            scores.append(signals.scores(table, value, scale, x, y))
        assert abs(sum(r['mixed'] for r in scores)) < 1.e-9
        assert sum(r['mixed'] > 0 for r in scores) <= 3
        assert sum(np.exp(signals.capped([r])['log_e']) for r in scores) <= 4+1.e-12
    for x, y in relay.CASES:
        actual = table[x*(1+y)]
        s = signals.scores(table, actual, scale, x, y)
        assert s['mixed'] == s['power']/2
        assert s['signal'] == x*s['power']


def test_force_gain_matches_local_field_equations(archive):
    from ...chime import ports
    from ...unison_loom import connection, reader
    from ..paired_signals import choice
    from . import relay_force

    info, tape, _, z, settings, labels = archive
    actual = settings[labels][0]
    grid = reader.layout(info)
    mesh = connection.Mesh(info)
    phase = (tape['lo'][0]-tape['hi'][0])*np.sqrt(connection.S)/2
    link = reader.pulses(ports.H[grid.port], phase)
    electric = np.zeros_like(link)
    # Calculate noiseless expectations only for a unit test of the map.
    answers = {k:[] for k in ('rate', 'lo', 'hi', 'close')}
    for flux in choice.gains(grid, actual)[:z.back+1]:
        faces, grad = mesh.evaluate(link)
        answers['rate'].append(connection.channels(faces))
        for k in ('lo', 'hi'):
            answers[k].append(connection.central(electric))
        link, electric = mesh.step(link, electric, flux, grad)
        answers['close'].append(connection.central(electric))
    products = relay_force.sample(info, {k:np.stack(v) for k,v in answers.items()}, z, actual)
    for k in ('A0', 'B0', 'before0'):
        col, order = products[k]
        s, ww, uw, uu = col.T
        np.testing.assert_allclose(uw, s*ww, atol=1.e-12)
        np.testing.assert_allclose(uu, s*s*ww, atol=1.e-12)
        assert abs(order[0]) < 1.e-12
        assert any(lo <= 1 <= hi for lo,hi in relay_force.cover(col))
    assert abs(products['A1'][1][0]) > 1.e-4


def test_time_order_is_invariant_and_bounds_the_null_variance():
    from .relay_force import cover, skew
    rng = np.random.default_rng(413)
    u, w = rng.normal(size=(2, 12, 3))
    stat = (u*skew(w)).sum()
    assert np.isclose(stat, -(w*skew(u)).sum())
    assert np.isclose(stat, ((u+1)*skew(w-7)).sum())
    upper = np.sum(skew(u)**2+skew(w)**2)
    for g in (0., .3, -8., 1.e5):
        d = np.array([-.62, .77, 1.53])*g
        r = (u-d*w)/np.sqrt(1+d*d)
        x = (w+d*u)/np.sqrt(1+d*d)
        assert np.isclose((r*skew(x)).sum(), stat)
        assert np.sum(skew(x)**2) <= upper
    s = np.tile([.1, .2, .3], (12, 1))
    u = 1.4*s*w
    row = np.stack((s, w*w, u*w, u*u), axis=-1).reshape(-1, 4)
    intervals = cover(np.tile(row, (1000, 1)))
    assert len(intervals) == 1
    a, b = intervals[0]
    assert 1.2 < a < 1.4 < b < 1.6


def test_votes_rebuilt_from_the_other_service_order(archive):
    from dataclasses import asdict
    from . import relay_check
    info, tape, _, z, settings, labels = archive
    row = dict(relay=asdict(z), assignment=labels, reports=info['passes'])
    check = relay_check.votes(info, tape, row)
    measured = signals.read(info, z, tape, settings, labels)
    hidden = signals.hidden(info, z, tape, settings, labels)
    for (meter, cut, role), vote in check.items():
        if cut == 'hidden':
            score = hidden[1][meter]
        else:
            key = 'mixed' if role == 'interaction' else 'signal'
            score = measured[meter+'_'+cut][key]
        assert vote == np.sign(score)


def test_forward_experiment_uses_a_legal_prefix(archive):
    from ...chime import sphere
    from . import return_prefix as prefix
    info, tape, _, *_ = archive
    c, words, flips = routes.inputs(info, tape['lo']-tape['hi'])
    weights = prefix.response(c)
    live, seen = [], set()
    for t in range(6):
        live, queries = prefix.survey(c, words[:, t], flips[t], weights, live, t)
        assert len({(p.active, p.A) for p in queries}) == len(queries)
        for p in queries:
            # Flip the proposed launch and replay only through the last
            # disclosed close. Check both ends of the next comparison.
            changed = flips[:t+1].copy()
            changed[p.first, p.gate] ^= 1
            loads = words[:, p.first, 0]//27
            for r in range(p.first, t+1):
                sphere._pass(loads, c.orders[1], changed[r])
                assert 0 in loads and 2 in loads
            old = words[:, t, 2]//3 % 3
            a, b = c.order[p.relay]
            assert p.B in (a, b) and c.distance[p.A, p.B] >= 3
            assert p.active == (old[a]+old[b]) % 2
            assert p.active != (loads[a]+loads[b]) % 2
            assert loads[p.B] != old[p.B] and loads[p.A] == old[p.A]
            # Start the two opposite columns after the first appointments
            # and propagate using the other legal order on the remaining pairs.
            d = np.zeros(c.n)
            d[a], d[b] = .5, -.5
            first = c.orders[0][0][0]
            for ids, i, j, _, _ in c.orders[1]:
                remaining = ~np.isin(ids, first)
                u, v = i[remaining], j[remaining]
                d[u] = d[v] = .5*(d[u]+d[v])
            assert d[p.A] == p.weight != 0
            seen.add(p.active)
    assert seen == {0, 1}


def test_reverse_service_matches_forward_totals():
    from hashlib import sha256
    from . import prefix_check, return_prefix
    key = 'L2-9093'
    base = law.HERE
    info, tape, _ = trial.read(base, key, json.loads((base/'manifest.json').read_bytes())[key])
    direct = prefix_check.check(info, tape)
    forecast = return_prefix.record(info, tape)
    np.testing.assert_allclose(direct, forecast, atol=1.e-10, rtol=0.)
    assert np.all(forecast[:, 1] > 0)
    digest = sha256(forecast[:, :3].astype('<i8').tobytes()).hexdigest()
    result = dict(starts=1, counts_sha256=digest, tests=return_prefix.summarize(forecast[None]))
    assert prefix_check.check_totals(result, direct[None]) == forecast[:, 1].sum()
    result['tests']['odd']['contacts'] += 1
    with pytest.raises(ValueError, match='odd contacts'):
        prefix_check.check_totals(result, direct[None])


def test_strict_choices_are_exhaustive():
    from .individual import Leg, decide

    leg = Leg(0, 1, 2, 3, 0, 0)
    for a, b, d in product(range(3), repeat=3):
        m = a+b
        r = leg.setting([a, b, d])
        answers = []
        for x, y in product((0, 1), repeat=2):
            peer = m//2+(m % 2)*x
            value = (peer+d)//2+((peer+d) % 2)*y
            answer = decide(r, value)
            assert not answer or answer == 2*x-1
            answers.append(answer)
        assert np.count_nonzero(answers) == m % 2


def test_single_input_matches_reversed_service(archive):
    from ...chime import sphere
    from . import individual
    info, tape, *_ = archive
    c, words, flips = routes.inputs(info, tape['lo']-tape['hi'])
    count = 0
    for leg in individual.legs(c):
        i, b, d, j = leg.source, leg.peer, leg.middle, leg.target
        observed = [[c.order[g] for g in np.flatnonzero((c.ends == site).any(axis=0))]
                    for site in (i, b, d, j)]
        first, middle, last = {i, b}, {b, d}, {d, j}
        assert set(observed[0][0]) == set(observed[1][0]) == first
        assert set(observed[1][1]) == set(observed[2][0]) == middle
        assert set(observed[2][1]) == set(observed[3][leg.slot]) == last
        for t in range(1, 5):
            past = words[:, t-1, 2]//3 % 3
            threshold = leg.setting(past)
            if threshold is None:
                continue
            count += 1
            g = c.order.index(tuple(sorted(middle)))
            votes, marked = [], []
            for x, y in product((0, 1), repeat=2):
                change = flips[t].copy()
                change[[leg.gate, g]] = x, y
                mark = individual.pass_mark(c, leg, past, change)
                v = sphere._pass(past.copy(), c.orders[1], change)
                answer = individual.decide(threshold, leg.input(v))
                if mark is not None:
                    assert leg.input(v)-mark == int(b == c.order[leg.gate][1-x])
                    marked.append((x, y))
                if answer:
                    assert mark is not None
                    assert (answer > 0) == (b == c.order[leg.gate][1-x])
                votes.append(answer)
            assert np.count_nonzero(votes) == 1
            assert len(marked) == 2 and marked[0][1] == marked[1][1]
    assert count > 0


def test_individual_return_and_withheld_choice():
    from . import individual
    base = law.HERE/'clock_replica'
    key = 'L2-112093'
    info, tape, _ = trial.read(base, key, json.loads((base/'manifest.json').read_bytes())[key])
    counts, (event,) = individual.record(info, tape)
    assert counts['enabled'] == 3 and counts['strict_same'] == 1
    assert counts['peer'] == 2 and counts['source'] == 1 and counts['same'] == 1
    assert event['t'] == 1 and event['signs'] == [1, 1]
    c, words, flips = routes.inputs(info, tape['lo']-tape['hi'])
    back = individual.Leg(**event['back'])
    assert (back.source, back.target) == (294, 212)
    past = words[:, 1, 2]//3 % 3
    mark = individual.pass_mark(c, back, past, flips[2])
    # The mark uses no source choice. The receiver uses one input only.
    wrong = flips[2].copy()
    wrong[back.gate] ^= 1
    assert individual.pass_mark(c, back, past, wrong) == mark == 1
    lone = np.zeros_like(words[:, 2])
    lone[212, back.slot] = 9*2
    sign = individual.decide(back.setting(past), back.input(lone))
    assert sign == 1
    with pytest.raises(ValueError, match='wrong remote decision'):
        individual.check_choice(c, back, past, lone, wrong, sign)
