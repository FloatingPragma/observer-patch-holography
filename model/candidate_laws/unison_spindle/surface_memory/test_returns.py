"""Audit the post-return forecast from complementary legal launch words."""

from itertools import product
import json
from math import comb

import numpy as np
import pytest

from ...chime import sphere
from ...unison_loom import connection, reader
from .. import clock_trial as trial
from . import first_bound, mirror, reflections, return_control, returns


@pytest.fixture(scope='module')
def archive():
    base = trial.ROOTS['spindle']
    entry = json.loads((base/'manifest.json').read_bytes())['L2-6093']
    info, tape, _ = trial.read(base, 'L2-6093', entry)
    grid = reader.layout(info)
    words = sphere._codes(info).reshape(grid.n, -1, 3)
    groups = returns.select(info, tape, grid, words)
    return info, tape, grid, words, groups


def test_complement_order_and_restoration(archive):
    info, tape, grid, words, groups = archive
    ledger = mirror.gains(grid, words)
    selected = [k for k, g in groups.items() if isinstance(g, returns.Group)][:3]
    assert len(selected) == 3
    assert len(groups[selected[0]].bits) > 1
    for flips in product([False, True], repeat=3):
        which = {k for k, flip in zip(selected, flips, strict=True) if flip}
        other, changed, alt = reflections.reverse(
            info, tape, grid, words, [(k, groups[k].seams) for k in which])
        checks = returns.select(other, changed, grid, alt)
        opposite = mirror.gains(grid, alt)
        for k, group in groups.items():
            if isinstance(group, str):
                assert checks[k] == group
                continue
            np.testing.assert_array_equal(group.seams, checks[k].seams)
            np.testing.assert_array_equal(group.bits ^ (k in which), checks[k].bits)
            pair = group.alternatives(ledger[k:k+2])
            np.testing.assert_array_equal(pair, checks[k].alternatives(opposite[k:k+2]))
            assert not np.any(pair[:, 2:])
            with pytest.raises(ValueError):
                group.alternatives(ledger[k:k+3])


def test_outside_masks_and_earliest_meter(archive):
    info, tape, grid, words, groups = archive
    geometry = returns.chart(info)
    mesh = connection.Mesh(info)
    ledger = mirror.gains(grid, words)
    initial = tape['lo'][0]-tape['hi'][0]
    for k, group in groups.items():
        if isinstance(group, str):
            continue
        outside, distant = geometry.regions(grid, group.seams)
        seen = set()
        for a, b in grid.pair[group.seams]:
            seen.update(set(info['faces'][a]) & set(info['faces'][b]))
        halo = {v for f in info['faces'] if seen.intersection(f) for v in f}
        for i, face in enumerate(info['faces']):
            if i in grid.pair[group.seams]:
                assert not outside[face].any()
        assert set(np.flatnonzero(~distant)) == halo
        branches = group.alternatives(ledger[k:k+2])
        mean = mirror.field_means(grid, mesh, initial, ledger[:k], branches)[0]
        np.testing.assert_array_equal(mean[0, 0, outside], mean[1, 0, outside])
        np.testing.assert_array_equal(mean[0, 1, distant], mean[1, 1, distant])
        # There is no unknown future drive in the lag-two opening.
        actual = reader.replay(info, tape, _mask(words), stop=k+3)
        np.testing.assert_allclose(mean[group.bits[0], 1], actual['loop'][k+2], atol=2.e-8)
        break


def _mask(words):
    return np.any(words//27 != words//3 % 3, axis=2).T


def test_restricted_scores_keep_ties_and_truncations():
    rng = np.random.default_rng(413)
    predicted = rng.normal(size=(2, 5, 6, 4))
    outside = np.array([False, True, True, False, False, True])
    distant = np.array([False, False, True, False, False, False])
    for n in range(1, 5):
        y = rng.normal(size=(n, 6, 4))
        expected = []
        for mask, length in ((outside, n), (outside, 1), (distant, n)):
            errors = predicted[:, 1:length+1, mask]-y[:length, mask]
            left, right = (errors**2).sum(axis=(1, 2, 3))
            expected.append(int(np.sign(left-right)))
        y[:, ~outside] = 1000.
        assert returns.grade(predicted, y, outside, distant) == expected
        tie = predicted[[0, 0]]
        assert returns.grade(tie, y, outside, distant) == [0, 0, 0]
    summary = returns.summarize({'x':dict(reports=4, groups=[[[5], [0], [0, 0, 0]]])})
    assert summary['tests']['outside']['first'] == [1, 1]
    assert summary['tests']['outside']['ties'] == 1
    assert summary['exclusions']['incomplete'] == 1


def test_conditional_sensitivity_and_ties():
    from statistics import NormalDist

    means = np.zeros((2, 4, 3, 4))
    means[1, 0, 1, 2] = 2*np.sqrt(3)
    region = np.array([True, True, False])
    for bit in (0, 1):
        fixed = means[bit]
        assert return_control.expected(means, fixed, bit, region) == pytest.approx(
            NormalDist().cdf(1.))
        assert return_control.expected(means, fixed, bit, ~region) == float(bit == 0)
        assert return_control.expected(means, means[1-bit], bit, region) == pytest.approx(
            NormalDist().cdf(-1.))


def test_sensitivity_uses_exact_heterogeneous_count_distribution():
    p = np.arange(1, 13)/13
    result = return_control.detection(p)
    assert result['threshold'] == 11
    expected = np.prod(p)*(1+np.sum((1-p)/p))
    assert result['power'] == pytest.approx(expected)
    assert return_control.detection([.5]*3)['power'] == 0.


def test_first_opening_ceiling(archive):
    from statistics import NormalDist

    info, tape, grid, words, groups = archive
    geometry = returns.chart(info)
    weights = first_bound.budgets(geometry, grid)
    # Check every source against the native incidence, without graph distances.
    assert len(weights) == 480
    for e, (a, b) in enumerate(grid.pair):
        exposed = geometry.incidence[e].astype(bool)
        seen = set(info['faces'][a]+info['faces'][b])
        counts = np.zeros(len(exposed))
        for edge in geometry.incidence:
            i, j = np.flatnonzero(edge)
            if exposed[i] and j not in seen:
                counts[j] += 6/geometry.incidence[:, i].sum()
            if exposed[j] and i not in seen:
                counts[i] += 6/geometry.incidence[:, j].sum()
        np.testing.assert_array_equal(weights[e], counts)
    bound = first_bound.single()
    assert bound['copies'] == 958
    assert bound['bits'] < .001237
    scale = connection.H**3*np.linalg.norm(connection.Y)/2
    assert NormalDist().cdf(scale*np.max(np.linalg.norm(weights, axis=1))) == pytest.approx(
        bound['bound'])
    ledger = mirror.gains(grid, words)
    start = tape['lo'][0]-tape['hi'][0]
    mesh = connection.Mesh(info)
    for k, group in groups.items():
        if isinstance(group, str):
            continue
        choices = group.alternatives(ledger[k:k+2], 2)
        a, b = mirror.field_means(grid, mesh, start, ledger[:k], choices)[0]
        outside, _ = geometry.regions(grid, group.seams)
        actual = np.linalg.norm((a-b)[1, outside])/(2*np.sqrt(3))
        assert actual <= first_bound.separation(geometry, grid, weights, group.seams)
    records = json.loads(returns.RECEIPT.read_bytes())['records']
    result = first_bound.panel(geometry, grid, records)
    assert result['groups'] == 523
    assert .52044 < result['average'] < .52045 and result['maximum'] < .54559


def test_recorded_hits():
    saved = json.loads(returns.RECEIPT.read_bytes())
    records = saved['records']
    assert list(records) == returns.KEYS and saved['kernel'] == returns.KERNEL
    rebuilt = returns.summarize(records)
    for k, row in rebuilt['tests'].items():
        row['tail'] = pytest.approx(row['tail'], rel=1.e-12, abs=0.)
    assert rebuilt == saved['results']
    hits = {key:[] for key in returns.TESTS}
    for record in records.values():
        n = record['reports']
        assert len(record['groups']) == len([t for t in returns.TIMES if t+1 < n])
        for t, item in zip(returns.TIMES, record['groups']):
            if isinstance(item, str):
                assert item in ('empty', 'stop')
                continue
            ids, bits, decisions = item
            assert len(ids) == len(set(ids)) == len(bits) > 0
            assert set(bits) <= {0, 1}
            if n == t+2:
                assert not decisions
                continue
            for key, d in zip(returns.TESTS, decisions, strict=True):
                assert d in (-1, 0, 1)
                hits[key].append((d == 1) == bool(bits[0]))
    for key, rows in hits.items():
        count, n = sum(rows), len(rows)
        expected = sum(comb(n, k) for k in range(count, n+1))/2**n
        test = saved['results']['tests'][key]
        assert [test['correct'], test['decisions']] == [count, n]
        assert test['tail'] == pytest.approx(expected, rel=1.e-12, abs=0.)
