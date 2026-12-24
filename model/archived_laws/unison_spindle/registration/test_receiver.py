"""Check receiver calibrations on a tracked settlement or the full matched archive."""
import argparse
import json
from pathlib import Path

import numpy as np
import pytest

from .. import clock_trial as trial, law
from . import calibrate, fresh, predict, receiver, split


@pytest.fixture(scope='module')
def sample():
    key = 'L2-7093'
    entry = json.loads((law.HERE/'manifest.json').read_bytes())[key]
    info, tape, h = trial.read(law.HERE, key, entry)
    d, tags = calibrate.records(info, tape, h)
    d = d[tags[:, 1] != 0]
    return d, tags[tags[:, 1] != 0], h[d['write']-1, d['receiver']] > 0


def direct(data, x, z):
    """Horner evaluation at different triplet rates, one total phase per doublet."""
    a = np.zeros(len(data), complex)
    for coefficient in data['poly'].T[::-1]:
        a = a*np.exp(-1j*x)+coefficient
    return abs(a+data['high']*np.exp(-1j*z))**2


def by_sampling(d, keys, forecast, answers):
    """Sample all coefficients on a product grid using the probabilities alone."""
    buckets = {}
    for i, key in enumerate(zip(*keys, strict=True)):
        buckets.setdefault(key, []).append(i)
    residual = np.zeros(len(d))
    offset = np.zeros(len(d))
    phases = np.exp(-2j*np.pi*np.arange(3)/3)
    for ids in buckets.values():
        sub = d[ids]
        n = 2*sub['age'].max()+1
        a = np.fft.fft(sub['poly'], n=n, axis=1)
        probs = abs(a[:, :, None]+sub['high'][:, None, None]*phases)**2
        probs = probs.reshape(len(ids), -1)
        b = probs.mean(axis=1)
        offset[ids] = b
        z = probs-b[:, None]
        v = forecast[ids]-b
        residual[ids] = v-z@(np.linalg.pinv(z, rcond=1e-10)@v)
    return float((answers-offset)@residual/np.linalg.norm(residual))


def test_direct_phase_grid_supplies_the_same_contrast(sample):
    d, tags, bits = sample
    estimated = (.5, 1.37)
    aim = direct(d, estimated[0], d['age']*estimated[1])
    direct_score = by_sampling(d, [tags[:, 0]], aim, bits)
    result = receiver.comparisons(d, tags, bits, estimated)['wait']
    assert result['score']+result['leakage'] == pytest.approx(direct_score, abs=1.e-9, rel=0.)


def test_free_rates_have_no_projection(sample):
    d, tags, _ = sample
    wait = tags[:, 0]
    base = np.sum(abs(d['poly'])**2, axis=1)+abs(d['high'])**2
    transported = direct(d, .51, 1.3*d['age'])
    w, leak, count = receiver.contrast(d, [wait], transported-base)
    assert count == len(np.unique(wait))
    assert np.linalg.norm(w) == pytest.approx(1.)
    assert leak < 1.e-9 and w@(transported-base) > .1
    rng = np.random.default_rng(3128)
    for _ in range(12):
        rates = rng.uniform(-np.pi, np.pi, size=(2, wait.max()+1))
        p = direct(d, *rates[:, wait])
        assert abs(w@(p-base)) <= leak+1.e-12
    # Grouping by incoming age makes this particular projection disappear.
    zero, error, _ = receiver.contrast(d, [d['age']], transported-base)
    assert not zero.any() and error == 0.
    with pytest.raises(ValueError):
        receiver.contrast(d, [wait[:-1]], transported-base)


def test_weights_and_scores_ignore_the_sign_field(sample):
    d, tags, bits = sample
    base = receiver.comparisons(d, tags, bits, (.5, 1.37))
    damaged = d.copy()
    damaged['plus'] = ~bits
    assert receiver.comparisons(damaged, tags, bits, (.5, 1.37)) == base
    flipped = receiver.comparisons(d, tags, ~bits, (.5, 1.37))
    for group, row in base.items():
        assert row['expected_along_aim'] == flipped[group]['expected_along_aim']
        assert row['leakage'] == flipped[group]['leakage']
    assert base['wait']['score'] != flipped['wait']['score']
    with pytest.raises(ValueError):
        receiver.comparisons(d, tags*0, bits, (.5, 1.37))


def test_matched_manifest_and_selection():
    assert not set(fresh.RECEIVER_KEYS).intersection(fresh.KEYS)
    assert len(fresh.RECEIVER_KEYS) == 48
    with pytest.raises(ValueError):
        fresh.check({'spindle':{}})
    dummy = {arm:{k:dict(files={'home.json':'a', 'pass.npz':'b'})
                  for k in fresh.RECEIVER_KEYS} for arm in fresh.ARMS}
    fresh.check(dummy, fresh.RECEIVER_KEYS)
    with pytest.raises(ValueError):
        fresh.check(dummy)
    dummy['loom'][fresh.RECEIVER_KEYS[0]]['files']['pass.npz'] = 'c'
    with pytest.raises(ValueError):
        fresh.check(dummy, fresh.RECEIVER_KEYS)


def test_comparison_keeps_both_ties_and_rejections(tmp_path):
    results = json.loads((predict.HERE/'receiver.json').read_bytes())
    assert results['signs'] == 32208
    assert 10*np.exp(-2*results['threshold']**2) == pytest.approx(.001)
    for arm in fresh.ARMS:
        group = results[arm]
        assert {k for k, row in group.items() if row['rejected']} == {'wait', 'apparatus'}
        assert set(group) == {'wait', 'apparatus', 'home', 'report', 'reverse'}
        for row in group.values():
            assert row['rejected'] == (row['score'] > results['threshold']+1.e-6)
            assert 0. <= row['leakage'] < 1.e-9
    (tmp_path/'spindle').mkdir()
    (tmp_path/'spindle'/'manifest.json').write_text('{}')
    with pytest.raises(ValueError, match='different matched sample'):
        receiver.report(tmp_path)


def check_grid(root):
    results = json.loads((predict.HERE/'receiver.json').read_bytes())
    d, tags, signs = split.sample(root, keys=fresh.RECEIVER_KEYS, manifests=results['manifests'])
    use = tags[:, 1] != 0
    d = d[use]
    assert len(d) == results['signs']
    wait, charge, moves = tags[use].T
    fitted = json.loads((predict.HERE/'learned.json').read_bytes())
    other = [charge, moves, d['receiver'] % 2]
    groups = dict(wait=[wait], apparatus=[wait, *other], report=[wait, *other, d['write']],
                  home=[wait, d['receiver']], reverse=[d['age'], *other])
    for arm in fresh.ARMS:
        x, y = fitted[arm]['constant']['angles']
        for key, fields in groups.items():
            count = wait if key == 'reverse' else d['age']
            aim = direct(d, x, count*y)
            measured = by_sampling(d, fields, aim, signs[arm][use])
            delta = measured-results[arm][key]['score']
            print(arm, key, measured, delta)
            if not abs(delta) < 1.e-6:
                raise ArithmeticError('different calibration score')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    check_grid(parser.parse_args().root)
