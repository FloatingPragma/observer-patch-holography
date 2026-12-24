"""Use shipped deliveries, analytic controls and deliberate detector changes."""

import csv
import json

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import norm

from model.candidate_laws.chime import sphere
from model.candidate_laws.unison_dwell.read import receive
from model.candidate_laws.unison_loom import law as loom
from model.candidate_laws.unison_spindle import clock, overlap_clock
from model.candidate_laws.unison_spindle.balanced_source import (
    calibration, exposure, masked, measure, panel, predict,
)


@pytest.fixture(scope='module')
def archive():
    key = 'L2-6093'
    info, tape, spindle, _ = receive(clock.HERE/'records'/key)
    other, _, alt, _ = receive(loom.HERE/'records'/key)
    assert info == other
    return info, tape, spindle, alt


def test_select_before_answers(archive):
    info, tape, h, alt = archive
    peers = info['partners']
    start = info['initial_loads']
    choices = []
    code = sphere._codes(info)
    for i, v in enumerate(peers):
        a = v[0]
        if peers[a][0] != i or start[i] != 1 or start[a] != 1:
            continue
        def triggered(j):
            return any(w//27 != w//3 % 3 for w in code[j, 1:3])
        if triggered(i) and triggered(a):
            choices.append((any(start[x] != 1 for x in v), i, a))
    assert panel.choose(info) == (min(choices) if choices else None)
    assert panel.choose(dict(info, initial_loads=[1]*len(peers))) is None
    if choices:
        _, a, b = min(choices)
        assert measure.match(archive, archive, (a, b), '11') == 0
    broken = dict(info, passes=info['passes']+1)
    with pytest.raises(ValueError, match='changed passes'):
        measure.match(archive, (broken, tape, h, alt), (0, 1), '02')


def test_direct_clocks_and_withholding(archive):
    info, tape, h, alt = archive
    # Deliberately omit the withheld electric, loop and hand answers.
    f = predict.forecast(info, {k: tape[k] for k in ('lo', 'hi')})
    n = len(f.ask)
    np.testing.assert_array_equal(f.ask, h[:n] != 0)
    np.testing.assert_array_equal(f.ask, alt[:n] != 0)
    assert f.moving.any() and (f.ask & ~f.moving).any()
    assert max(f.errors.values()) < 1.e-8
    np.testing.assert_allclose(predict.restore(info, f, f), f.hands[0], atol=1.e-10)
    direct = overlap_clock.periods(f.power)
    assert np.max(abs(f.hands[0]-f.hands[2])) > .001
    for name, result in calibration.rates(f.power).items():
        np.testing.assert_allclose(result, direct[name], rtol=2.e-14)
    for i in [0., .1, 1., 10., 50.]:
        expected = quad(lambda s: np.exp(-i*s*s/(24*(1+s*s))), 0., 1.)[0]
        np.testing.assert_allclose(calibration.rates(i)['integrated'], expected)


def test_hidden_source_does_not_enter_the_forecast(archive):
    info, tape, h, alt = archive
    i, j = next((a, b) for a, (b, _, _) in enumerate(info['partners'])
                if info['partners'][b][0] == a and
                info['initial_loads'][a] == info['initial_loads'][b] == 1)
    other = dict(info, initial_loads=list(info['initial_loads']), records=None)
    other['initial_loads'][i], other['initial_loads'][j] = 2, 0
    settings = masked.disclose(other, {k: tape[k] for k in ('lo', 'hi')}, (i, j))
    assert set(settings.chart) == {'partners', 'neighbors', 'ballots', 'level', 'faces'}
    assert np.count_nonzero(settings.initial == -1) == 2
    result = masked.decode(settings, '11')
    assert masked.check({'11': result}, {'11': predict.forecast(info, tape)}) < 1.e-8
    original = masked.classify(settings, {'11': result}, (tape, h, alt))
    local = h.copy()
    local[:, [i, j]] *= -1
    assert masked.classify(settings, {'11': result}, (tape, local, alt)) == original
    with pytest.raises(ValueError, match='unmasked'):
        masked.decode(settings._replace(initial=np.array(info['initial_loads'])), '11')


def test_age_one_uses_departure_power(archive):
    info, tape, h, alt = archive
    data, (n, used), errors = exposure.sample(*archive)
    f = predict.forecast(info, tape)
    grid = f.grid
    assert used < n == int(f.ask.sum())
    assert max(errors) < 1.e-7
    # Trace the arriving word backwards rather than forwarding an address.
    words = sphere._codes(info).reshape(grid.n, -1, 3).astype(int)
    start, chosen = [], []
    for t, active in enumerate(f.ask):
        before = np.arange(grid.n)
        for edges in grid.visits[::-1]:
            i, j = grid.pair[edges].T
            code = words[j, t, grid.slot[edges, 1]]
            move = (code//27 != code//3 % 3) & (abs(code//27-code//9 % 3) == 1)
            i, j = i[move], j[move]
            before[i], before[j] = before[j], before[i]
        for end in np.flatnonzero(active):
            src = np.flatnonzero(before == end).item()
            keep = t == 0 or f.ask[t-1, src]
            chosen.append(keep)
            if keep:
                start.append(src)
    np.testing.assert_array_equal(start, data['source'])
    for j, signs in enumerate((h, alt)):
        np.testing.assert_array_equal(data['signs'][:, j], signs[:len(f.ask)][f.ask][chosen] > 0)
        for k, power in enumerate(('previous', 'now'), start=1):
            z = calibration.columns(data['matrix'], predict.ANGLES[j], np.exp(-data[power]/48))
            q = data['base']+z.real.sum(axis=1)
            np.testing.assert_allclose(q, f.hands[k, j, chosen], rtol=0., atol=1.e-8)


def test_expected_factor_under_arbitrary_offsets(archive):
    data, _, _ = exposure.sample(*archive)
    base, x = data['base'], data['matrix']
    angles = predict.ANGLES[0]
    target = base+calibration.columns(x, angles, 1.).real.sum(axis=1)
    z = calibration.columns(x, angles, np.exp(-data['now']/48))
    q, w, penalty = calibration.witness(target, base, z)
    assert min((1+w*(1-q)).min(), (1-w*q).min()) > 0.
    assert abs(w@z).max() < 1.e-9 and abs(w).max() > .001
    for a in np.linspace(-np.pi, np.pi, 9):
        for b in np.linspace(-np.pi, np.pi, 11):
            p = base+(z@np.exp(-1j*np.array([a, b, a-b]))).real
            expected = p*(1+w*(1-q))+(1-p)*(1-w*q)
            assert np.log(expected).sum() <= penalty
    # A uniform shift fits the nuisance angles exactly.
    _, w, _ = calibration.witness(target, base, calibration.columns(x, angles, .85))
    assert abs(w).max() < 1.e-10


def test_gain_change_bound(archive):
    data, _, _ = exposure.sample(*archive)
    x, base = data['matrix'], data['base']
    u, v = angles = predict.ANGLES[0]
    target = base+calibration.columns(x, angles, 1.).real.sum(axis=1)
    change = np.exp(-data['previous']/48)-1
    z = calibration.columns(x, angles, 1+change)
    _, w, _ = calibration.witness(target, base, z)
    shift = np.multiply.outer(change, [u, v, u-v])
    a, b = calibration.sensitivity(w, z, shift)
    for delta in np.linspace(-1, 1, 21):
        trial = calibration.columns(x, angles, 1+(1+delta)*change)
        assert abs(w@(trial-z)).sum() <= a*abs(delta)+b*delta**2+1.e-12
    n = len(base)
    row = calibration.evidence(target, base, z, [np.arange(n)], data['signs'][:, 0], shift)
    assert row['groups'] == 1 and 0 <= row['excluded_percent'] <= 100


def test_gaussian_and_rotation(archive):
    true, other, seen = (np.array(x) for x in ([1., 2.], [2., 1.], [4., 1.]))
    score = measure.gaussian(true, other, seen)
    independent = (norm.logpdf(seen, true, np.sqrt(3))-norm.logpdf(seen, other, np.sqrt(3))).sum()
    assert score['expected'] == pytest.approx(1/3)
    assert score['log_gain'] == pytest.approx(independent)
    grid = predict.reader.layout(archive[0])
    for edge in range(len(grid.pair)):
        phase = predict.rotation(grid, edge, 1)
        assert np.count_nonzero(phase[:, 1] != 1.) == 2
        np.testing.assert_allclose(abs(phase), 1.)
        np.testing.assert_allclose(phase, predict.rotation(grid, edge, -1).conj())


def test_pooled_gain_decisions():
    result = json.loads((panel.HERE/'calibration.json').read_bytes())
    assert result['kernel'] == panel.KERNEL
    sources = list(result['sources'].values())
    assert sum(v['starts'] for v in sources) == 1680
    assert sum(v['kept'] for v in sources) == 1259375
    assert sum(v['total'] for v in sources) == 2302523
    limit = np.log(1600.)
    assert result['limit'] == pytest.approx(limit)
    assert len(result['tests']['pooled']) == 16
    for label, test in result['tests']['pooled'].items():
        assert test['groups'] == (320 if '_source_' in label else 24)
        allowed = [r for r in range(101) if test['log_bound'] >
                   limit+test['linear']*(r/100)+test['quadratic']*(r/100)**2]
        assert test['excluded_percent'] == max(allowed, default=0)
        if label.startswith('spindle_'):
            assert 39 in allowed
        elif label.endswith('_integrated') and label != 'loom_source_previous_integrated':
            assert not allowed


def test_case_decisions():
    result = json.loads((panel.HERE/'results.json').read_bytes())
    counts = result['counts']
    assert list(result['cases']) == panel.KEYS
    with (panel.HERE/'margins.csv').open(encoding='utf8', newline='') as stream:
        rows = list(csv.DictReader(stream))
    cases = {k: v for k, v in result['cases'].items() if v}
    assert [r['key'] for r in rows] == list(cases)
    assert len(rows) == counts['eligible'] == 76
    assert sum(c['full_ball'] for c in cases.values()) == counts['full_ball'] == 20
    assert sum(min(c['writes'], predict.WINDOW) for c in cases.values()) == counts['reports']
    for row in rows:
        case = cases[row['key']]
        assert [int(row['a']), int(row['b'])] == case['sites']
        assert row['prepared'] == case['target']
    for channel in measure.CHANNELS:
        one = np.array([float(r[channel+'_ordinary']) for r in rows])
        two = np.array([float(r[channel+'_reverse']) for r in rows])
        best = np.minimum(one, two)
        assert int((best > 1.e-6).sum()) == counts[channel+'_leading']
        assert int((best > measure.SINGLE).sum()) == counts[channel+'_resolved']
        assert int((two > 1.e-6).sum()) == counts[channel+'_orientation']
        wrong = np.minimum(-best, abs(one-two))
        assert int((wrong > measure.SINGLE).sum()) == counts[channel+'_wrong'] == 0
        for values, name in [(one, 'ordinary'), (two, 'reverse')]:
            gain = result['scores'][f'outside_{channel}_{name}']['log_gain']
            assert abs(values.sum()-gain) < 1.e-6
    assert counts['standing'] == 3249
    assert counts['spindle_standing_flips'] == counts['loom_standing_flips'] == 0
    assert counts['turned'] == 2*counts['second'] == 304
    assert counts['doublet'] == counts['third'] == 152
