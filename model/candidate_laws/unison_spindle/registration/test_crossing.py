"""Check the transfer phase calculation with independent path and sign controls."""
import json

import numpy as np
import pytest

from .. import clock_trial as trial, law
from . import calibrate, crossing as cr, predict, replay


@pytest.fixture(scope='module')
def sample():
    key = 'L2-7093'
    entry = json.loads((law.HERE/'manifest.json').read_bytes())[key]
    info, tape, h = trial.read(law.HERE, key, entry)
    d, tags = calibrate.records(info, tape, h)
    mask = tags[:, 1] != 0
    data = d[mask]
    bits = h[data['write']-1, data['receiver']] > 0
    return info, tape, data, tags[mask, 2], bits


def test_exchange_replay_and_common_phase(sample):
    info, tape, d, moves, _ = sample
    assert (moves > 1).any()
    angles = np.array([[.4, 1.1], [.4, 1.1], [1.7, 3.2], [1.7, 3.2]])
    delta = np.array([0., .83, -.23, -.23])
    arr = replay.direct(info, tape, angles, doublet=delta, common=[0., 0., 0., 1.91])
    for n, pair in enumerate(angles):
        p = cr.observed(d, moves, np.ones(len(d), bool), np.r_[pair, delta[n]])
        np.testing.assert_allclose(p, arr[:, n], atol=1.e-7, rtol=0.)
    assert np.max(abs(arr[:, 1]-arr[:, 0])) > .3
    np.testing.assert_allclose(arr[:, 2], arr[:, 3], atol=1.e-12, rtol=0.)


def test_quadratic_bound_for_both_outcomes():
    grid = np.r_[np.geomspace(1.e-10, .6, 70), .92, .99999, 1.]
    v, u = np.meshgrid(grid, grid)
    score = (cr.weight(v)*(u-v)-1/v)*(u-v)
    assert np.all(score <= np.log(v/u)+1.e-5)


def test_minorant_and_shifted_detector(sample):
    _, _, d, moves, bits = sample
    ref = predict.predict(d, (.45, 1.35))
    v = np.where(bits, ref, 1-ref)
    rng = np.random.default_rng(42)
    points = 2*np.pi*rng.random((64, 3))
    freq, coeff = cr.polynomial(d, moves, bits, ref)
    value, gradient = cr.evaluate(freq, coeff, points)

    def direct(p):
        diff = cr.observed(d, moves, bits, p)-v
        return np.sum(diff*(cr.weight(v)*diff-1/v))

    expected = [direct(p) for p in points]
    np.testing.assert_allclose(expected, value, atol=1.e-9, rtol=0.)
    for j in range(3):
        h = np.eye(3)[j]*1.e-6
        g = [(direct(p+h)-direct(p-h))/2.e-6 for p in points]
        np.testing.assert_allclose(g, gradient[:, j], atol=2.e-6, rtol=1.e-7)
    for p, score in zip(points, value, strict=True):
        assert score <= np.log(v/cr.observed(d, moves, bits, p)).sum()+1.e-6

    # Change the analyser reference per crossing. Every predicted sign is
    # recovered by adding this offset back to the trial transfer angle.
    shifted = d.copy()
    shifted['high'] *= np.exp(1j*moves*.73)
    shifted_value, _ = cr.evaluate(*cr.polynomial(shifted, moves, bits, ref),
                                   points+[0., 0., .73])
    np.testing.assert_allclose(shifted_value, value, atol=1.e-9, rtol=0.)
    with pytest.raises(ValueError):
        cr.polynomial(d, moves*0, bits, ref)


def test_cube_does_not_discard_narrow_minimum_on_seam():
    centre = np.array([.4, 1., 0.])
    offset = np.array([.014, np.pi-1.e-6, -.522])
    freq = np.vstack([np.zeros((1, 3)), np.eye(3)])
    coeff = 1.e5*np.r_[3., -np.exp(1j*(centre+offset))]
    lo, hi = np.array(cr.cover(freq, coeff, centre)['angles']).T
    assert np.all(lo <= centre+offset) and np.all(hi >= centre+offset)
    assert lo[1] < centre[1]-3. and hi[1] > centre[1]+3.
    assert hi[2]-lo[2] < .1


def test_bounds_use_both_charges_and_the_frozen_rates():
    record = json.loads((predict.HERE/'crossing.json').read_bytes())
    learned = json.loads((predict.HERE/'learned.json').read_bytes())
    for arm in cr.fresh.ARMS:
        group = record[arm]
        for key in ('signs', 'one_and_one', 'one_and_two', 'two_and_one'):
            assert group['retained'][key] == group['vacancy'][key]+group['double'][key]
        assert group['retained']['signs'] == 33233
        point = np.r_[learned[arm]['constant']['angles'], 0.]
        for result in group.values():
            lo, hi = np.array(result['angles']).T
            assert np.all(lo < point) and np.all(point < hi)
            assert lo[2] > -.19 and hi[2] < .18
            assert result['against_frozen'] < cr.LIMIT
            assert result['log_advantage'][0] == pytest.approx(0.)
            assert result['log_advantage'][-1] > cr.LIMIT
