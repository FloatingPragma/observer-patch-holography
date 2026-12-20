"""Cross-check travel intervals, surface bounds and anonymous contact decisions."""

import json

import numpy as np
import pytest
from scipy.sparse.csgraph import shortest_path

from ...chime import sphere
from ...unison.candidate import appointments
from . import crossed, front, front_length, identify, locate


def survey():
    rng = np.random.default_rng(4286093)
    rng.integers(7, size=320)
    faces = sphere.sphere(2).tolist()
    info = dict(level=2, faces=faces, neighbors=sphere.adjacency(faces),
                ballots=rng.permutation(320).tolist())
    _, order, index, _, _ = appointments(info)
    ends = np.array([sorted(set(faces[i]) & set(faces[j])) for i, j in order])
    return ends, index


def test_contact_graph_and_missing_response():
    ends, _ = survey()
    # Independent route using contacts, never a corner distance matrix.
    x, y = ends.T
    adjacency = (x[:, None] == x) | (x[:, None] == y)
    adjacency |= adjacency.T.copy() | (y[:, None] == y)
    expected = shortest_path(adjacency, unweighted=True)[list(front.GATES)].astype(int)
    np.testing.assert_array_equal(front.steps(ends), expected)
    data = json.loads((crossed.HERE/'front.json').read_bytes())['contacts']
    np.testing.assert_array_equal(expected[:, front.GATES], data['first'])
    assert np.min(data['at_bound']) > 1.e-12
    assert sum(row[1] for row in data['by_delay'].values()) == 4800
    assert sum(row[2] for row in data['by_delay'].values()) == 4795
    signals = 1.*(np.arange(14)[None, :, None] == expected[:, None, :]+1)
    assert front.fronts(signals, expected)['first'] == data['first']
    signals[0, :, front.GATES[1]] = 0.
    assert front.fronts(signals, expected)['first'][0][1] == -1
    signals[0, 1, front.GATES[1]] = 1.
    with pytest.raises(ValueError, match='before'):
        front.fronts(signals, expected)


def test_certificate_and_counterexamples(tmp_path):
    r = np.array([[0, 9, 4, 5], [9, 0, 7, 5], [4, 7, 0, 9], [5, 5, 9, 0]])
    result = front_length.check(r)
    assert result == json.loads((crossed.HERE/'front.json').read_bytes())['squared_lengths']
    assert result['max_side_sum_times_100'] == 12696
    # Shorter arcs on a circle can give exactly these four stations.
    stations = np.array([0, 98, 36, 142])
    delta = abs(stations[:, None]-stations)
    np.testing.assert_array_equal((np.minimum(delta, 187-delta)+9)//10, r)
    changed = r.copy()
    changed[1, 0] = changed[0, 1] = 8
    with pytest.raises(ValueError):
        front_length.check(changed)
    faulty = tmp_path/'weights.txt'
    weights = front_length.WEIGHTS.read_text(encoding='ascii')
    faulty.write_text(weights.replace('161', '162', 1), encoding='ascii')
    with pytest.raises(ValueError, match='unproved'):
        front_length.check(r, faulty)
    faulty.write_text(weights.replace('161', '-161', 1), encoding='ascii')
    with pytest.raises(ValueError, match='invalid'):
        front_length.check(r, faulty)


def test_address_codes_and_ties():
    ends, index = survey()
    predicted = front.steps(ends, locate.SOURCES)
    for k in locate.SOURCES:
        assert index[k] == locate.BOOK['test'][str(k)][2]
    first = predicted[:10].T
    assert len(np.unique(first, axis=0)) == 455
    np.testing.assert_array_equal(locate.decode(predicted.T, predicted.T[::-1]), np.arange(479, -1, -1))
    tied = locate.decode(first, first)
    assert (tied == -2).sum() == 48
    assert locate.decode(first, np.full((1, 10), 13)).item() == -1
    fake = np.zeros((2, 13, 480))
    fake[:, 7, 5] = .25
    assert locate.labels(fake)[5, 0] == 7
    assert locate.labels(fake, .25)[5, 0] == 13


def test_two_source_and_nuisance_controls():
    rng = np.random.default_rng(1)
    base, a, b = rng.normal(size=(3, 91, 480))
    copies = np.array([base, base+a, base+b, base+a+b])
    np.testing.assert_allclose(front.contrast(copies), 0., rtol=0., atol=2.e-15)
    blank = np.zeros((4, 91))
    held = blank.copy()
    blank[3, 6:] = 1.
    assert front.score(blank, held)['gain'] == 0.
    assert front.score(blank, blank)['gain'] == pytest.approx(1.)
    assert front.score(held, held)['norm'] == 0.
    pulses = 100*np.eye(7)
    order = np.array([5, 4, 0, 6, 3, 2, 1])
    picked, keep = identify.identify(pulses, -pulses[order])
    np.testing.assert_array_equal(picked, order)
    assert np.all(keep.sum(axis=1) == 1)
    pulses[2] = -pulses[0]
    assert identify.identify(pulses, pulses)[0][0] == -1
