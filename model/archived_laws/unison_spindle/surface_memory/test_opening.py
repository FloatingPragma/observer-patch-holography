"""Audit the opening preparation, frame, information cut and decision rule."""

from dataclasses import replace
import json
from math import comb
from unittest.mock import patch

import numpy as np
import pytest

from ...chime import ports, sphere
from ...unison_loom import connection, reader
from .. import clock_trial as trial
from . import opening, returns


@pytest.fixture(scope='module')
def archive():
    base = trial.ROOTS['spindle']
    entry = json.loads((base/'manifest.json').read_bytes())['L2-8093']
    info, tape, _ = trial.read(base, 'L2-8093', entry)
    grid = reader.layout(info)
    words = sphere._codes(info)[:, :3]
    slots = opening.endpoints(info)[0]
    contrast = tape['lo'][0]-tape['hi'][0]
    source = opening.select(slots, grid, words, contrast)
    return info, tape, grid, words, slots, source


def test_choice_by_actual_turn_separation(archive):
    info, _, grid, words, slots, source = archive
    opening.audit(info, slots, grid, words, source)
    assert source.contrasts[0, source.ids[0]] < 0 < source.contrasts[1, source.ids[0]]
    strengths = []
    for z in np.sqrt(1/3)*source.contrasts[0]/2:
        differences = [ports.pulse(index, z)-ports.pulse(index, -z) for index in (0, 7)]
        squared = np.linalg.norm(differences, axis=(1, 2))**2
        np.testing.assert_allclose(squared, 8*np.sin(z)**2, atol=1.e-13)
        strengths.append(squared[0])
    # Even total iff the two outgoing loads coincide.
    eligible = (words//3 % 3 == words % 3).all(axis=1)
    best = max(np.flatnonzero(eligible), key=lambda h:sum(np.array(strengths)[slots[h]]))
    assert source.home == best
    assert opening.select(slots, grid, np.ones_like(words)*9, source.contrasts[0]) is None
    with pytest.raises(ValueError):
        opening.select(slots, grid, sphere._codes(info), source.contrasts[0])


def alternate(grid, source):
    """Recompute the pulses, prefix products and Taylor step independently."""
    result = []
    for contrast in source.contrasts:
        z = np.sqrt(1/3)*contrast/2
        links = reader.pulses(ports.H[grid.port], z)
        electric = np.zeros_like(links)
        branch = []
        for t in range(opening.LAGS):
            _, gradient = reader.loops_and_gradient(grid, links)
            if t == 0:
                electric += source.gain[:, None, None]*reader.Y
            electric -= reader.H*gradient
            links = links@reader.drift(electric)
            branch.append(reader.loops_and_gradient(grid, links)[0])
        result.append(branch)
    return np.array(result)


def test_alternate_products_and_empty_future(archive):
    info, _, grid, _, _, source = archive
    actual = opening.predict(grid, connection.Mesh(info), source)
    np.testing.assert_allclose(actual, alternate(grid, source), atol=1.e-10, rtol=0.)
    # Suppress the contrast rather than removing the other initial settings.
    same = replace(source, contrasts=source.contrasts[[1, 1]])
    left, right = opening.predict(grid, connection.Mesh(info), same)
    np.testing.assert_array_equal(left, right)


def test_removing_the_force_keeps_the_initial_difference_local(archive):
    info, _, grid, _, _, source = archive
    mesh = connection.Mesh(info)
    zeros = np.zeros((len(grid.pair), 5, 5), complex)
    with patch.object(mesh, 'force', return_value=zeros):
        a, b = opening.predict(grid, mesh, source)
    outside, _ = returns.chart(info).regions(grid, source.ids)
    np.testing.assert_array_equal(a[:, outside], b[:, outside])
    assert np.max(abs(a-b)) > .1


def test_cut_and_actual_error_comparison(archive):
    info, tape, grid, _, _, source = archive
    geometry = returns.chart(info)
    row = opening.record(info, tape, geometry)
    forecast = opening.predict(grid, connection.Mesh(info), source)
    n = opening.LAGS
    outside, _ = geometry.regions(grid, source.ids)
    dist = geometry.distance[geometry.faces[source.home]].min(axis=0)
    answers = tape['rate'][1:n+1]
    expected = []
    for r, steps in [(1, slice(None)), (2, slice(None)), (3, slice(None)), (2, slice(-1, None))]:
        use = outside & (dist >= r)
        a, b = forecast[:, steps][:, :, use]
        y = answers[:len(a), use]
        expected.append(int(np.sign(np.sum((a-y)**2)-np.sum((b-y)**2))))
    assert row['votes'] == expected
    # Erase unused readings and change every later comparison and later transfer.
    changed = {key:v.copy() for key, v in tape.items()}
    for key in ('lo', 'hi'):
        changed[key][1:] = np.nan
    changed['close'][:] = np.nan
    changed['rate'][0] = np.nan
    changed['rate'][1:, ~outside] = np.nan
    changed['rate'][n+1:] = np.nan
    codes = sphere._codes(info).copy()
    codes[:, 3:] = 0
    with patch.object(sphere, '_codes', return_value=codes):
        assert opening.record(info, changed, geometry) == row
    assert opening.grade(forecast[[0, 0]], answers[:1], outside, dist) == [0]*4


def test_saved_comparisons():
    saved = json.loads(opening.RECEIPT.read_bytes())
    assert saved['kernel'] == opening.KERNEL
    assert list(saved['records']) == opening.KEYS
    assert saved['tests'] == list(opening.TESTS)
    rows = [r for r in saved['records'].values() if r['status'] == 'graded']
    n = len(rows)
    assert n == saved['results']['graded']
    assert n+sum(saved['results']['exclusions'].values()) == len(opening.KEYS)
    for j, name in enumerate(opening.TESTS):
        yes = sum((r['votes'][j] == 1) == r['positive'] for r in rows)
        tail = sum(comb(n, k) for k in range(yes, n+1))/2**n
        test = saved['results']['tests'][name]
        assert yes == test['correct']
        assert test['tail'] == pytest.approx(tail, rel=1.e-12, abs=0.)
        lower = max(0., 2*yes/n-1-np.sqrt(2*np.log(400)/n))
        assert test['tv_lower'] == pytest.approx(lower)
    assert opening.distinguishable(0, 0) == 0.


def test_paired_early_comparison():
    rows = json.loads(opening.RECEIPT.read_bytes())['records'].values()
    correct = np.array([[(v > 0) == r['positive'] for v in r['votes']] for r in rows])
    two, early = correct[:, 1], correct[:, 3]
    assert (sum(two & ~early), sum(early & ~two)) == (32, 22)
    assert sum(comb(54, k) for k in range(32, 55))/2**54 == pytest.approx(.110164247)


def check_early(root):
    """Audit the saved control after grading. Only the audit accesses the error stream."""
    from . import audit_offset

    panel = json.loads(opening.RECEIPT.read_bytes())
    verified, rings, peak = 0, 0, 0.
    records = opening.split.deliveries(root, keys=opening.KEYS, manifests=panel['manifests'])
    for key, info, tape, _, _ in records:
        if not verified:
            geom = returns.chart(info)
        grid = reader.layout(info)
        source = opening.select(opening.endpoints(info)[0], grid, sphere._codes(info)[:, :3],
                                tape['lo'][0]-tape['hi'][0])
        outside, distant = geom.regions(grid, source.ids)
        use = outside & distant
        forecasts = alternate(grid, source)
        first = forecasts[:, 0][:, use]
        np.testing.assert_array_equal(first[0], first[1])
        y = tape['rate'][1, use]
        a, b = forecasts[:, -1][:, use]
        vote = int(np.sign(np.sum((a-y)**2)-np.sum((b-y)**2)))
        np.testing.assert_equal(vote, panel['records'][key]['votes'][3])
        _, noise = audit_offset.errors(info, tape, int(key.split('-')[1]))
        err = y-first[0]
        delta = (2*err[:, 1]-3*err[:, 3])/5-noise[1, use]
        np.testing.assert_allclose(delta, 0., atol=1.e-10, rtol=0.)
        peak = max(peak, abs(delta).max())
        verified += 1
        rings += len(y)
    np.testing.assert_equal(verified, len(opening.KEYS))
    print(verified, rings, peak)


if __name__ == '__main__':
    from pathlib import Path
    import sys

    check_early(Path(sys.argv[1]))
