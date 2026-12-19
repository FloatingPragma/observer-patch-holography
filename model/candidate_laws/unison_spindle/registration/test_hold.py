"""Cross-check held readings by tracking the independent native hand polynomial."""
import json

import numpy as np
import pytest

from ...unison_loom import balance
from .. import clock, clock_trial as trial, law
from . import hold, hold_angle as rate


@pytest.fixture(scope='module')
def archive():
    key = 'L2-7093'
    entry = json.loads((law.HERE/'manifest.json').read_bytes())[key]
    info, tape, h = trial.read(law.HERE, key, entry)
    d, count = hold.panel(info, tape)
    assert count['single'] == sum(count[s] for s in ('older', 'tied', 'immediate', 'idle'))
    assert count['immediate'] and count['idle'] and count['tied']
    return info, tape, d, h


def test_native_hand_and_held_age(archive):
    info, tape, d, h = archive
    n = min(len(h), clock.STOP)
    other = clock.design(info, (tape['lo']-tape['hi'])[:n], h[:n], native=True)
    by_address = {(r['write'], r['receiver']):i for i, r in enumerate(other)}
    indices = [by_address[t, e] for t, e in zip(d['write'], d['end'], strict=True)]
    assert len(set(indices)) == len(d)
    selected = other[indices]
    assert not selected['stay'].any()
    np.testing.assert_array_equal(selected['age'], d['idle']+1)
    a, b, u, v, c = d['terms'].T
    np.testing.assert_allclose(np.column_stack([a, b+u, v]), selected['poly'][:, :3],
                               atol=1.e-7, rtol=0.)
    np.testing.assert_allclose(c, selected['high'], atol=1.e-7, rtol=0.)
    assert not selected['poly'][:, 3:].any()


def test_electric_measurement_and_covariance(archive):
    info, tape, d, h = archive
    meter = hold.electric(info, tape, d)
    edges, polarities = balance.endpoints(info)
    for charge, name in [(-1, 'vacancy'), (1, 'double')]:
        v = [0., 0.]
        weights = np.zeros_like(tape['close'])
        active = (d['charge'] == charge) & (d['idle'] == 1)
        for t, i in zip(d['write'][active]-1, d['home'][active], strict=True):
            assert h[t-1, i] == 0
            e = edges[i]
            w = polarities[i]
            weights[t, e] += w
            q0 = info['initial_loads'][i]-1
            v[0] += q0+w@tape['close'][t-1, e]
            v[1] += q0+w@(tape['lo'][t, e]+tape['hi'][t, e])/2
        expected = [active.sum(), 3*np.sum(weights**2), *v]
        np.testing.assert_allclose(meter[name], expected, atol=1.e-10, rtol=0.)
    with pytest.raises(ValueError):
        hold.electric(info, tape, np.tile(d, 2))


def test_turns_match_ordered_operators():
    rng = np.random.default_rng(42)
    for idle in (0, 1):
        for _ in range(10):
            ops = []
            for _ in range(2):
                block = np.zeros((5, 5), complex)
                for sector in (slice(3), slice(3, 5)):
                    z = block[sector, sector].shape
                    unitary, _ = np.linalg.qr(rng.normal(size=z)+1j*rng.normal(size=z))
                    block[sector, sector] = unitary
                ops.append(block)
            x, y, b, h = rng.normal(size=4)
            v = hold.reader.RESET.copy()
            for op, low, high in zip(ops[1-idle:], [x, b][1-idle:], [y, h][1-idle:], strict=True):
                keep = clock.AXIS@v[:3]
                v[:3] = keep+(v[:3]-keep)*np.exp(-1j*low)
                v[3:] *= np.exp(-1j*high)
                v = op@v
            data = np.zeros(1, hold.FIELDS)
            data['idle'] = idle
            data['terms'] = hold.coefficients(ops[1], ops[0] if idle else None)
            assert rate.probability(data, x, y, b, h)[0] == pytest.approx(abs(v[0]+v[3])**2/2)


def test_projection_and_equivalent_detector(archive):
    _, _, d, h = archive
    bits = h[d['write']-1, d['end']] > 0
    angles = np.array([.53, 1.37])
    for name in ('low', 'high'):
        keep = (d['idle'] > 0) if name == 'low' else np.ones(len(d), bool)
        rows = d[keep]
        blocks = rate.compress(rows, bits[keep], angles, name)
        for theta in (-2.5, 0., 2.4):
            aim = rate.probability(rows, *angles, *angles)
            M = rate.columns(rows, theta, name)
            v = aim-M[:, 0]
            direct = np.zeros(len(rows))
            for q in (-1, 1):
                for parity in (0, 1):
                    take = (rows['charge'] == q) & (rows['end'] % 2 == parity)
                    X = M[take, 1:]
                    direct[take] = v[take]-X@np.linalg.pinv(X)@v[take]
            direct /= np.linalg.norm(direct)
            raw = direct@(bits[keep]-M[:, 0])
            assert rate.evaluate(blocks, theta) == pytest.approx(raw, abs=1.e-8)
            # Even different rotations in the four channels give zero projection.
            a = rows['charge']+.27*(rows['end'] % 2)
            x, y = (theta, a) if name == 'low' else (a, theta)
            possible = rate.probability(rows, x, y, 2*a, 3*a)
            assert abs(direct@(possible-M[:, 0])) < 1.e-10
    extra = .72
    common = rate.probability(d, *angles, *angles)
    moved = rate.probability(d, angles[0], angles[1]+extra,
                             angles[0], angles[1]-extra*d['idle'])
    np.testing.assert_allclose(moved, common, atol=1.e-12, rtol=0.)


def test_shifted_reference_control(archive):
    _, _, d, _ = archive
    data = np.tile(d, 90)
    x, y = .52, 1.37
    # A shift of the detector on held signs looks like the same added angle.
    shifted = data.copy()
    delta = 1.1
    shifted['terms'][:, 4] *= np.exp(-1j*delta*data['idle'])
    expected = rate.probability(shifted, x, y, x, y)
    np.testing.assert_allclose(expected, rate.probability(data, x, y+delta, x, y),
                               atol=1.e-12, rtol=0.)
    rng = np.random.default_rng(3433)
    readings = rng.random(len(data)) < expected
    result = rate.scan(data, readings, (x, y), 'high')
    assert any(lo <= y+delta <= hi for lo, hi in result['intervals'])
    # The projection must allow its own aim. Test the aim separately.
    assert result['learned'] == 0.
    assert rate.challenge(data, readings, (x, y))['against_learned'] > np.log(1000.)
    # A shift of both phases also miscalibrates the moving report.
    # Neither of those contrasts resolves the known change in this control.
    assert result['stopped'] < rate.receiver.BOUND
    both = rate.scan(data, readings, (x, y+delta), 'high')
    assert both['stopped'] < rate.receiver.BOUND
    aimed = rate.scan(data, readings, (x, y+delta), 'high', transfer=(x, y))
    # Even the correctly aimed test has little power on just 36 held settings.
    assert aimed['stopped'] < rate.receiver.BOUND
    assert any(lo <= y+delta <= hi for lo, hi in aimed['intervals'])


def test_deposit_distinguishes_the_two_controls():
    results = json.loads((hold.predict.HERE/'hold.json').read_bytes())
    for key, n in [('matched', 3099), ('earlier', 4748)]:
        rows = results[key]
        counts = rows['counts']
        assert counts['single'] == sum(counts[k] for k in ('older', 'tied', 'immediate', 'idle'))
        assert n == counts['idle']
        assert rows['synthetic']['stop'] > rate.receiver.BOUND
        assert rows['synthetic']['unshifted'] > rate.receiver.BOUND
        assert rows['synthetic']['shifted'] == 0.
        for label, q in [('vacancy', -1), ('double', 1)]:
            for name in (label, label+'_neutral'):
                means = rows['electric'][name]
                for col in ('close', 'opening'):
                    assert abs(means[col]-q) < means['radius'] < abs(means[col])
        for arm in hold.fresh.ARMS:
            for group in rows[arm].values():
                assert group['low']['n'] == group['high']['held']
                assert group['challenge']['against_learned'] < np.log(1000.)
                for col in ('high', 'low'):
                    retains_zero = any(a <= 0 <= b for a, b in group[col]['intervals'])
                    if col == 'high':
                        assert retains_zero == (arm == 'loom')
                    assert group[col]['learned'] == 0.
        assert rows['spindle']['both']['high']['held'] == n
