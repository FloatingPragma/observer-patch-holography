"""Check the per-owner uncertainty against independent propagation and all signs."""
from itertools import product
import json
from pathlib import Path

import numpy as np
import pytest

from ...unison_loom import seal_clock
from .. import clock_trial as trial, clock, law
from . import audit, terminal, shared, hands, exchange


@pytest.fixture(scope='module')
def archive():
    base = law.HERE
    key = 'L2-7093'
    entry = json.loads((base/'manifest.json').read_bytes())[key]
    info, tape, h = trial.read(base, key, entry)
    hops = seal_clock.distances(info['neighbors'])
    with np.load(base/'records'/key/'versions.npz') as data:
        delay, bits = seal_clock.seal_bits(info, dict(data), entry['receipts'][0]['active_sha256'], hops)
    panel = terminal.compile_panel(info, tape['lo']-tape['hi'], h != 0, delay)
    return panel, info, tape, h, delay, bits


def test_separate_matrix_product_and_envelope(archive):
    panel, info, tape, h, delay, bits = archive
    ids, age, lengths, p = audit.direct(info, tape, h, delay, np.array([clock.LOW]))
    np.testing.assert_array_equal(panel.home, ids)
    np.testing.assert_array_equal(panel.age, age)
    assert np.all((age > 0) & (age <= 48))
    ref, stopped, grid = terminal.reference_and_limits(panel, True)
    np.testing.assert_allclose(ref, p, atol=1.e-11, rtol=0.)
    powers = np.exp(-1j*clock.LOW*np.arange(panel.fixed.shape[1]))
    np.testing.assert_allclose(lengths[:, :, 0], np.stack([abs(panel.fixed@powers),
                               abs(panel.moving@powers), abs(panel.doublet)]), atol=1.e-11, rtol=0.)
    answer = bits[ids] > 0
    direct, _, _ = audit.check(info, tape, h, delay, bits)
    active = terminal.evidence(ref, grid, answer)
    np.testing.assert_allclose(active[:, audit.BOUNDARY], direct[:, 1:], atol=1.e-9, rtol=0.)
    np.testing.assert_allclose(terminal.evidence(ref, stopped, answer)[:, 0], direct[:, 0],
                               atol=1.e-9, rtol=0.)
    assert not active[:, int(clock.LOW/(2*terminal.RADIUS))].any()
    # Owners can absorb every Loom doublet angle in their private phase.
    forecast, bounds, scan = terminal.reference_and_limits(panel, False)
    assert scan is None
    assert not terminal.evidence(forecast, bounds, answer).any()


def test_envelope_contains_off_grid_phases(archive):
    panel, *_ = archive
    _, stopped, grid = terminal.reference_and_limits(panel, True)
    rng = np.random.default_rng(952)
    n = len(panel.home)
    for lower, upper, angles in [(grid[0], grid[1], np.arange(terminal.N)*2*terminal.RADIUS),
                                  (stopped[0], stopped[1], -terminal.EPS)]:
        for index in rng.integers(len(angles), size=20):
            phase = np.exp(-1j*np.arange(panel.fixed.shape[1])*angles[index])
            u, v = np.exp(2j*np.pi*rng.random((2, n)))
            probability = abs(panel.fixed@phase+u*(panel.moving@phase)+v*panel.doublet)**2
            assert np.all(lower[:, index] <= probability)
            assert np.all(probability <= upper[:, index])


def test_conditional_test_over_all_answers():
    p = np.array([.25, .6, .9, .3])
    lo = np.array([.4, .45, .2, .7])
    hi = np.array([.8, .65, .6, .7])
    for m in product(*zip(lo, hi, strict=True)):
        total = 0.
        for draw in product((False, True), repeat=len(p)):
            bits = np.array(draw)
            weight = np.prod(np.where(bits, m, 1-np.array(m)))
            ratio = terminal.evidence(p, (lo[:, None], hi[:, None]), bits)
            total += weight*np.exp(ratio.sum())
        assert total <= 1.+1.e-14
    assert audit.budget(12., np.array([.1, 3., 2., 4.])) == 1


def test_deposited_seal_result():
    data = json.loads((Path(__file__).parent/'terminal.json').read_bytes())
    paired, other, check = data['paired'], data['other'], data['audit']
    assert len(paired['counts']) == 14 and len(other['counts']) == 146
    assert set(paired['counts']).isdisjoint(other['counts'])
    for row in (paired, other):
        counts = np.sum(list(row['counts'].values()), axis=0)
        for i, key in enumerate(row['loom']):
            assert row['loom'][key]['owners'] == row['spindle'][key]['owners'] == counts[i]
            assert row['loom'][key]['log_against_stop'] == 0.
    strong = other['spindle']['all']
    assert paired['spindle']['all']['log_against_stop'] < terminal.THRESHOLD
    assert strong['owners'] == check['n'] == 36828
    assert strong['log_against_stop'] == pytest.approx(check['stopped'], abs=1.e-8)
    assert min(check['detector']) > terminal.THRESHOLD
    assert strong['rejected_through'] > .045
    assert strong['angles'] == [[2*terminal.RADIUS*136, 2*terminal.RADIUS*214]]
    assert check['cell'] == [135, 136, 213, 214]
    assert (np.array(check['boundary']) > terminal.THRESHOLD).tolist() == [True, False, False, True]


def test_shared_angles_and_complete_windows(archive):
    _, info, tape, h, _, _ = archive
    records = hands.local(info, tape['lo']-tape['hi'], h != 0)
    records['plus'] = h[records['write']-1, records['receiver']] > 0
    _, values = shared.scores(records, True)
    for cell in (0, 84, 1000):
        x = (2*cell+1)*terminal.RADIUS
        p = clock.chance(records, clock.LOW, clock.LOW*clock.RHO)
        p = np.where(records['plus'], p, 1-p)
        a = abs(records['poly']@np.exp(-1j*np.arange(clock.STOP+1)*x))
        b = abs(records['high'])
        err = records['age']*terminal.RADIUS/4+1.e-10
        q = np.clip(p, np.maximum(0., abs(a-b)-err)**2, (a+b+err)**2)
        lr = np.where(records['plus'], p/q, (1-p)/(1-q))
        np.testing.assert_allclose(np.log(lr), values[:, cell], atol=1.e-9, rtol=0.)
    assert not list(shared.ranges(47))
    assert dict(shared.ranges(96)) == dict(late=slice(48, 96), before=slice(0, 48),
                                           after=slice(48, 96))
    data = json.loads((Path(__file__).parent/'shared.json').read_bytes())
    for group, row in data['spindle'].items():
        assert row['log_against_stop'] < terminal.THRESHOLD
        assert data['loom'][group]['log_against_stop'] == 0.
        if group != 'all':
            assert row['kick'][0][0] < 1/3 < row['kick'][0][1]


def test_exchanged_hands_have_both_paths_and_disjoint_charge_classes(archive):
    _, info, tape, h, _, _ = archive
    data, charge, pad = exchange.paths(info, tape, h)
    assert np.all(~data['stay'])
    assert np.all((0 < data['age']) & (data['age'] <= data['write']))
    assert 0. < pad.max() < .001
    forward = clock.design(info, tape['lo'][:52]-tape['hi'][:52], h[:52], native=True)
    other = forward[(~forward['stay']) & (forward['write'] <= 48)]
    for z in (0., .45, clock.LOW, 4.54):
        x, y = [clock.amplitude(r, z, .72) for r in (data, other)]
        assert np.all(abs(x-y) <= pad+1.e-12)
    masks = exchange.groups(data, charge, True)
    np.testing.assert_array_equal(masks['vacancy'] | masks['double'], masks['charged'])
    assert not (masks['early'] & masks['late']).any()
    assert (data['write'][masks['first']] == 1).all()
    assert set(charge) == {-1, 0, 1}
    # Mask all outcomes once more. Neither coefficients nor route tags may move.
    swapped = exchange.paths(info, tape, -h)
    for item, new in zip((data, charge, pad), swapped, strict=True):
        np.testing.assert_array_equal(item, new)


def test_exchanged_evidence():
    data = json.loads((Path(__file__).parent/'exchange.json').read_bytes())
    assert data['max_amplitude_padding'] < 1.76e-9
    counts = list(data['counts'].values())
    assert len(counts) == 146
    for j, (name, row) in enumerate(data['result'].items()):
        scores = [v[j] for v in counts if j < len(v)]
        assert row['signs'] == sum(scores) and row['settlements'] == len(scores)
        assert row['loom'] == 0.
        assert row['log_against_stop'] > terminal.THRESHOLD
        assert len(row['angles']) == 1
        lo, hi = row['angles'][0]
        assert 0 < lo < clock.LOW < hi < 2*np.pi
        if name == 'charged':
            assert row['signs'] == 101061
            assert row['rejected_through'] > .1509
    assert all(v[0] == v[2]+v[3] and v[2] == v[4]+v[5] for v in counts)
