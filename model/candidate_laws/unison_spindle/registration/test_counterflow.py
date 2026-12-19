"""Path, angle and coverage controls on local records and synthetic answers."""
import json
from pathlib import Path

import numpy as np
import pytest

from .. import clock_trial, law
from . import counterflow, drift, hold, hold_angle, paired_phase as phase
from . import unknown_turn


@pytest.fixture(scope='module')
def archive():
    key = 'L2-7093'
    entry = json.loads((law.HERE/'manifest.json').read_bytes())[key]
    info, tape, h = clock_trial.read(law.HERE, key, entry)
    return info, tape, h, counterflow.panel(info, tape, h, -h)


def test_same_appointment_and_distinct_resets(archive):
    info, tape, h, result = archive
    train, pairs, unit_bits, bits, counts = result
    assert [len(train), len(pairs), counts['changed_partner']] == [19, 143, 3]
    assert len(pairs) == counts['immediate']+counts['idle']-sum(
        counts[k] for k in ('no_return', 'older_partner', 'changed_partner'))
    np.testing.assert_array_equal(np.bincount(pairs['idle']@[2, 1]), [98, 33, 0, 12])
    assert np.all(unit_bits[:, 0] != unit_bits[:, 1])
    assert np.all(bits[:, :, 0] != bits[:, :, 1])
    assert np.all(pairs['charge'][:, 1] == 0)
    words = hold.sphere._codes(info).reshape(320, -1, 3).astype(int)
    for pair, answer in zip(pairs, bits, strict=True):
        for row, sign in zip(pair, answer, strict=True):
            i, j, t = row['home'], row['end'], row['write']-1
            assert sign[0] == (h[t, j] > 0)
            assert words[i, t, 0]//27-1 == row['charge']
            reset = np.flatnonzero(h[:t, i])
            assert t-(reset[-1]+1 if len(reset) else 0) == row['idle']
    broken = h.copy()
    broken[pairs['write'][0, 0]-1, pairs['end'][0, 0]] = 0
    with pytest.raises(AssertionError):
        counterflow.panel(info, tape, h, broken)
    with pytest.raises(ValueError, match='duplicated'):
        counterflow.collect([(*result[:-1], {'a':counts})]*2)


def contains(segments, angle):
    return any(a <= angle+2*k*np.pi <= b for a, b in segments for k in range(-2, 3))


@pytest.mark.parametrize('idle', [0, 1])
def test_box_bound_and_projected_circle(archive, idle):
    _, _, _, (_, pairs, _, bits, _) = archive
    data = pairs.ravel()
    take = data['idle'] == idle
    d, b = data[take], bits[:, :, 0].ravel()[take]
    ref = hold_angle.probability(d, .41, 1.4, .41, 1.4)
    freq, coeff, log_ref = phase.spectrum(d, b, ref)
    rng = np.random.default_rng(433)
    points = rng.uniform(-np.pi, np.pi, (128, 2+idle))
    centre = np.array([.41]*(1+idle)+[1.4*(1+idle)])
    angles = phase.intervals(phase.project(freq, coeff, log_ref, centre, 5), centre[-1], 5)
    assert contains(angles, centre[-1])
    for radius in (0., .001, .1, 1.):
        value, low = phase.bounds(freq, coeff, log_ref, points, radius)
        for test, bound in zip(points+rng.uniform(-radius, radius, points.shape), low, strict=True):
            p = hold_angle.probability(d, test[0], 0., *test[-2:])
            score = log_ref-np.log(np.where(b, p, 1-p)).sum()
            assert score >= bound-1.e-9
            if score <= phase.LIMIT:
                assert contains(angles, test[-1])


def test_wrapped_arcs_and_absent_pair(archive):
    a = phase.difference([[2, 4]], [[-1, 0]], 3)
    np.testing.assert_array_equal(a, [[-4, -3], [2, 4]])
    np.testing.assert_array_equal(phase.difference(a, [[-4, 4]], 3), [[-4, 4]])
    _, pairs, _, bits, _ = archive[-1]
    result = phase.table(pairs, bits[:, :, 0], (.5, 1.4), depth=4)
    assert result['total']['charged10']['n'] == 0
    assert result['excess']['0'] == [[-np.pi, np.pi]]
    only_equal = pairs['idle'][:, 0] == pairs['idle'][:, 1]
    assert phase.check(pairs[only_equal], bits[only_equal, :, 0], (.5, 1.4))['incoming_gain'] == 0.


def test_incoming_memory_can_imitate_a_charge_turn(archive):
    _, pairs, _, bits, _ = archive[-1]
    d = pairs.ravel()
    extra = 1.*(d['charge'] != 0)*d['idle']
    shifted = d.copy()
    shifted['terms'][:, 4] *= np.exp(-1j*extra)
    x, y = .52, 1.37
    p = hold_angle.probability(d, x, y, x, y+extra)
    np.testing.assert_allclose(p, hold_angle.probability(shifted, x, y, x, y), atol=1.e-13)
    shots = np.tile(pairs, (60, 1))
    alt = np.random.default_rng(313).random(shots.shape) < np.tile(p.reshape(-1, 2), (60, 1))
    assert phase.check(shots, alt, (x, y))['against_fit'] > np.log(1000.)


@pytest.mark.parametrize('trial', [-2.7, -.1, 0., 1.4])
def test_phase_support_per_exchange(archive, trial):
    _, pairs, _, bits, _ = archive[-1]
    base, response = drift.design(pairs, .52)
    forecast = (response*np.exp(-1j*1.35*(pairs['idle']+1))).real
    radius = .072
    weights, support = drift.contrasts(response, forecast, trial, radius)
    rng = np.random.default_rng(42)
    for _ in range(24):
        common = rng.uniform(-np.pi, np.pi, len(pairs))
        angle = trial+rng.uniform(-radius, radius, len(pairs))
        turns = np.column_stack([common+angle, common])
        direct = hold_angle.probability(pairs.ravel(), .52, 0., .52, turns.ravel())
        observed = direct.reshape(pairs.shape)-base
        np.testing.assert_allclose(observed, (response*np.exp(-1j*turns)).real, atol=1.e-13)
        assert np.all((weights*observed).sum(axis=1) <= support+1.e-13)


def test_known_turn_with_shared_drift(archive):
    _, pairs, _, bits, _ = archive[-1]
    # Synthetic answers only. Encode a changed analyser on the charged side.
    same = pairs[pairs['idle'].sum(axis=1) == 0]
    panel = np.tile(same, (32, 1))
    rng = np.random.default_rng(519)
    x, y = .52, 1.37
    common = rng.uniform(-.45, .45, (len(panel), 1))
    for delta in (0., 2.):
        changed = panel.copy()
        changed['terms'][:, 0, 4] *= np.exp(-1j*delta)
        base, gain = drift.design(changed, x)
        p = base+(gain*np.exp(-1j*(y+common))).real
        answers = rng.random(p.shape) < p
        arcs = phase.intervals(drift.scan(changed, answers, x, y, 6), 0., 6)
        assert contains(arcs, 0.)
        # Reading the original settings translates the interval by delta.
        assert not contains(arcs, np.pi)
        if delta:
            assert not contains(arcs, -delta)


def test_committed_results():
    r = json.loads(Path(phase.__file__).with_suffix('.json').read_bytes())
    t = json.loads(Path(drift.__file__).with_suffix('.json').read_bytes())
    assert r['counts']['pairs'] == t['pairs'] == 34911
    assert r['subset']['spindle']['against_fit'] > np.log(1000.)
    for arm in ('spindle', 'loom'):
        for name, row in r['tables'][arm].items():
            assert row['fixed']['incoming_gain'] > np.log(1000.)
            assert contains(row['matched'], 0.)
            assert all(contains(v, 0.) for v in row['receiver'].values())
            assert contains(row['incoming']['charged1'], 0.) == (arm == 'loom')
            for fit in t['tables'][arm].values():
                outcome = fit['tables'][name]
                assert contains(outcome['matched'], 0.)
                assert contains(outcome['phase']['00'], 0.)
                assert contains(outcome['phase']['11'], 0.)
                if arm == 'spindle':
                    assert not contains(outcome['phase']['01'], 0.)


def test_unknown_turn_bound_with_independent_variable_offsets(archive):
    _, pairs, _, bits, _ = archive[-1]
    low, y = .4, 1.7
    base, response = drift.design(pairs, low)
    target = base+(response*np.exp(-1j*y*(1+pairs['idle']))).real
    rng = np.random.default_rng(413)
    settings = [drift.design(pairs, x) for x in 2*np.pi*np.arange(5)/5]
    witness = unknown_turn.certificate(base, response, target, bits[:, :, 0], np.pi)
    w, h, intercept = witness
    a, b = unknown_turn.coefficients(settings, witness)
    assert np.linalg.norm(w) == pytest.approx(1.)
    for x, delta in rng.uniform(-np.pi, np.pi, (23, 2)):
        common = rng.uniform(-np.pi, np.pi, len(pairs))
        turns = np.column_stack([common+delta, common])
        direct = hold_angle.probability(pairs.ravel(), x, 0., x, turns.ravel())
        actual = np.sum((bits[:, :, 0]-direct.reshape(pairs.shape))*w)
        harmonic = np.exp(1j*x*np.array([0, 1, 2, -2, -1]))
        score = (harmonic@(a+b*np.exp(-1j*delta))).real
        assert score <= actual+1.e-10
        centre, gain = drift.design(pairs, x)
        z = (gain[:, 0]*w[:, 0]*np.exp(-1j*delta)+gain[:, 1]*w[:, 1])
        tangent = intercept-(centre*w).sum()-.5*(abs(z)**2/h).sum()
        assert score == pytest.approx(tangent, abs=1.e-10)
    none = unknown_turn.scan(pairs[:0], bits[:0, :, 0], (low, y))
    np.testing.assert_array_equal(none, [[-128, 128]])


def test_offset_difference_survives_unknown_rate():
    r = json.loads(Path(unknown_turn.__file__).with_suffix('.json').read_bytes())
    for arm, tables in r['tables'].items():
        group = tables['both']['phase']
        assert (group['01'][0][1] < group['00'][0][0]) == (arm == 'spindle')
        for row in tables.values():
            assert contains(row['phase']['01'], 0.) == (arm == 'loom')
            assert contains(row['phase']['10'], 0.)
            assert contains(row['matched'], 0.)
