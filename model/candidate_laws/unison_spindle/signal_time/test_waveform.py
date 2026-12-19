"""Cross-check delay inversion and the gain calibration needed to read the marks."""
import json

import numpy as np
import pytest

from . import certificate, joint_delay, mixture, results, shift, waveform


def templates(x):
    padded = np.vstack([np.zeros((3, x.shape[1])), x])
    return np.stack([padded[3-j:48-j] for j in range(-3, 4)])


def contains(bounds, x):
    return any(a <= x <= b for a, b in bounds)


def test_delay_scores_annihilate_each_meter_even_with_signed_gains():
    rng = np.random.default_rng(16)
    base, pulse = rng.normal(size=(2, 48, 9))
    base[:, 2] = 0.
    pulse[:, 5] = 0.
    versions = templates(pulse)
    for k in range(6):
        for r in (0., .24, .81, 1.):
            a, b, gain = rng.normal(size=(3, 9))
            moved = (1.-r)*versions[k]+r*versions[k+1]
            obs = a+b*base
            obs[:45] += gain*moved
            block = waveform.scores(base, pulse, obs, 0.)[k]
            assert abs(block[0]@[1-r, r]) < 1.e-10
            # Verify the full covariance by evaluating both scores on basis vectors.
            if r == 0. and k == 3:
                samples = []
                for i in range(45):
                    y = np.zeros((48, 1))
                    y[i] = 1.
                    samples.append(waveform.scores(base[:, :1], pulse[:, :1], y, 0.)[k, 0])
                direct = waveform.scores(base[:, :1], pulse[:, :1], obs[:, :1], 0.)[k]
                w = np.stack(samples)
                np.testing.assert_allclose(3*w.T@w, direct[2:])


def test_shift_interpolation_and_loss_of_all_information():
    rng = np.random.default_rng(110)
    base = rng.normal(size=(48, 10))
    pulse = 50*rng.normal(size=base.shape)
    durations = [32, 90]
    for delay in (-.03, -.008, .0, .009, .027):
        trial = []
        for t in durations:
            lo = int(np.floor(t*delay))
            r = t*delay-lo
            x, y = templates(pulse)[3+lo:5+lo]
            obs = base.copy()
            obs[:45] += (1-r)*x+r*y
            trial.append(waveform.scores(base, pulse, obs, 0.))
        bounds = waveform.invert(np.stack(trial), durations)
        assert contains(bounds, delay)
        if delay in (-.008, .009):
            assert not contains(bounds, 0.)
        if delay == .027:
            # The contrast on the negative side of zero misses this much
            # larger positive displacement. Both separated ranges must stay.
            assert len(bounds) == 2 and contains(bounds, 0.)
        if delay == -.03:
            assert len(bounds) == 2 and contains(bounds, .03)
    blank = np.zeros((2, 6, 4, 2))
    np.testing.assert_allclose(waveform.invert(blank, durations), [[-3/90, 3/90]])
    # The polynomial 1/4 - (2x-1)^2 retains two separated intervals.
    regions = list(waveform.cover(0., 1., (-.75, 1.25, -.75)))
    assert contains(regions, .25) and contains(regions, .75)
    assert not contains(regions, .5)
    assert contains(list(waveform.cover(0., 1., (1., -1., 1.))), .5)
    with pytest.raises(ValueError):
        waveform.invert(blank, [0, 0])


def test_shifted_mixtures_and_reused_readings():
    rng = np.random.default_rng(176)
    records = []
    for _ in range(2):
        background, pulse = rng.normal(size=(2, 48, 13))
        # Two different mixtures with mean one, including negative lags.
        mixture_b = [0., 0., 0., 0., 1., 0., 0.]
        mixture_a = [.25, 0., 0., 0., .25, 0., .5]
        resp = templates(pulse)
        signal = np.einsum('tij,t->ij', resp, mixture_a)
        signal[:, ::2] = np.einsum('tij,t->ij', resp[:, :, ::2], mixture_b)
        y = background*rng.normal(size=13)+rng.normal(size=13)
        y[:45] += signal*rng.normal(size=13)
        now = mixture.record(background, pulse, y)
        assert now[0][0] == pytest.approx(now[0][1])
        assert now[3] == now[4] == 13
        records.append(now)
    for span in (32, 45, 59):
        both = mixture.station(*records, span)
        w = np.zeros((13, span+45))
        w[:, :45] -= records[0][2][:, :, 1]
        w[:, span:] += records[1][2][:, :, 1]
        assert both[2] == pytest.approx(3*np.sum(w*w))
    assert mixture.centroid(np.zeros(2), np.zeros((2, 2)), 5.) == [-3., 3.]


def test_received_waveform_and_one_percent_delay_control():
    r = json.loads((results.HERE/'shift.json').read_bytes())
    changed = json.loads((results.HERE/'mixture.json').read_bytes())
    marks = shift.decisions()
    assert len(marks) == 38 and marks.keys() == r['intervals'].keys()
    for source in ('standalone', 'alternate'):
        for name in results.NAMES:
            row = r[source][name]
            for mode in ('fraction', 'reports'):
                sets = row[mode]
                assert all(contains(b, 0.) for tag in ('near', 'far') for b in sets[tag])
                assert .986 < sets['ratio'][0] < 1 < sets['ratio'][1] < 1.018
            target = row['control']['far'][1]
            assert contains(target, .01) and not contains(target, 0.)
        assert r[source]['joint']['control']['ratio'][0] > 1.
        item = changed[source]
        assert item['sets'].keys() == marks.keys()
        assert item['columns'] == [63204, 63204] and not item['excluded']
        assert item['ratio'][0] < .97 < 1 < item['ratio'][1]
        effect = np.mean([d/r['intervals'][k] for k, d in marks.items()])
        assert item['mean_mark'] == pytest.approx(effect)
        allowance = .03*np.mean([12/t for t in r['intervals'].values()])
        assert effect < item['unit_gain'][0]-allowance < 0 < item['unit_gain'][1]


def test_station_lower_bound_on_every_bin_with_overlap():
    rng = np.random.default_rng(451)
    raw = rng.normal(size=(4, 6))
    v = raw@raw.T
    z = rng.normal(size=4)
    bins = 12
    bound = joint_delay.station(z.reshape(2, 2), [v[:2, :2], v[2:, 2:]], v[:2, 2:], bins)
    for i, j in np.ndindex(bins, bins):
        for u, t in [(0., 0.), (0., 1.), (1., 0.), (1., 1.), (.34, .78)]:
            x, y = -3+6*(i+u)/bins, -3+6*(j+t)/bins
            w = np.array([[-x, 1, 0, 0], [0, 0, -y, 1]])
            exact = (w@z)@np.linalg.solve(w@v@w.T, w@z)
            assert 0. <= bound[j-i+bins-1] <= exact+1.e-10
    # Plus or minus one bin of freedom per station, including both boundaries.
    p, q = np.arange(23, dtype=float), np.arange(23, dtype=float)[::-1]
    assert joint_delay.gap(p, q, 12) == 0.
    assert joint_delay.gap(p, q, -12) == 44.
    with pytest.raises(ValueError):
        joint_delay.gap(p, q, 13)


def test_four_measurements_together_exclude_the_change_on_contact_178():
    r = json.loads((results.HERE/'mixture.json').read_bytes())
    k = certificate.KEY
    assert certificate.check_bounds() == certificate.F(-119, 10)
    assert shift.decisions()[k] == -8
    for series in r.values():
        joint = series['joint']
        assert joint['cases'].keys() == shift.decisions().keys()
        assert {key for key, (x, _) in joint['cases'].items() if x > joint['limit']} == {k}
        assert joint['cases'][k][0] > 41.89 > joint['limit']
        assert joint['limit'] < 27.89
        assert joint['certificate']['max_drop'] < 6.64
        assert joint['certificate']['zero_cost'] < joint['limit']
        for size, panel in joint['samples'].items():
            assert (panel['lower'][0] > panel['limit']) == (int(size) >= 2)
            assert panel['lower'][1] < panel['limit']
