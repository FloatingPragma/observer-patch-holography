"""Independent predictions, arrival paths and arithmetic of two separated reports."""
import json
from math import log, pi, sqrt

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.sparse.csgraph import shortest_path

from ..unison import candidate
from ..unison_loom import balance, connection
from . import patches, spacing, spacing_control, twins
from .clock import HERE


def saved(name):
    return json.loads((HERE/(name+'.json')).read_bytes())


SCORES = saved('spacing')
PAIRS = saved('patches')


@pytest.mark.parametrize('key', SCORES)
def test_meter(key):
    info, tape, signs, _ = spacing.receive(HERE/'records'/key)
    layout, mesh, u, force, charge, readings = spacing.settings(key)
    result = spacing.result(key)
    assert result['layout'] == SCORES[key]['layout'] == layout
    for mode in ('all', 'no_current_phase'):
        for field, num in result[mode].items():
            assert np.allclose(num, SCORES[key][mode][field], rtol=1.e-6, atol=1.e-6)
    alt = connection.Mesh(info)
    contrast = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
    z = np.expm1(1j*contrast)[:, None, None]
    gate = np.eye(5)+z*spacing.ports.P[mesh.port]+z.conj()*spacing.ports.Q[mesh.port]
    gradient = alt.force(gate)
    assert np.max(abs(gradient-force)) < 1.e-11
    j = balance.observations(info, tape, signs)[2][0]
    assert np.array_equal(j @ balance.loops(info, balance.design(info)[0]), charge)
    # Direct matrix exponentials, independent of the phase factorization.
    p = np.array([.0, 1/9, .1573, 1/6, 2/9, .46, 2/3])
    blocks = list(spacing.curves(mesh, u, force, charge, readings, p))
    for i, angle in enumerate([.1, 1/18, pi, 0., 2., -.2, 5.1]):
        w = 6*angle*j[:, None, None]*connection.Y-p[i]*gradient
        links = gate @ np.array([expm(x) for x in w])
        mean = connection.channels(alt.loops(links))
        for _, m, y, trace, _ in blocks:
            col = 0 if trace is blocks[0][3] else 2
            assert np.max(abs(trace[i]*np.exp(1j*m*angle) -
                              (mean[:, col]+1j*mean[:, col+1]))) < 1.e-9
        actual = np.sum((readings-mean)**2)/3
        expected = spacing.loss(blocks, np.ones(mesh.corners, bool), i, angle)
        assert abs(actual-expected) < 1.e-7
    # Independent forecast of all candidate step counts with spectral drift.
    compare = spacing_control.score(key)
    control = saved('spacing_control')[key]
    assert compare['schedule'] == control['schedule']
    assert abs(compare['reference']-result['all']['reference_chi2']) < 1.e-6
    links, e = gate, np.zeros_like(gate)
    for k in range(24):
        links, e = alt.step(links, e, j if k == 0 else np.zeros_like(j))
        pred = connection.channels(alt.loops(links))
        loss = (np.sum((readings-pred)**2)/3-control['reference'])/2
        assert abs(loss-control['log_loss'][k]) < 1.e-5
        assert abs(loss-compare['log_loss'][k]) < 1.e-5
    assert min(compare['log_loss'][1:]) > log(20)
    if key.startswith('L2'):
        assert result['all']['interval'][1] < 1/6
        assert result['all']['at_or_above_twin'] > log(100)
        assert result['no_current_phase']['at_or_above_contact'] > log(20)
        assert layout['contact_min_product'] == 27/32
    if key == 'L1-9092':
        assert result['all']['at_or_above_contact'] < log(20)


def geometry(info):
    # Reconstruct labels by full graph distances to the twelve degree-five roots.
    faces = np.array(info['faces'])
    n = 2**info['level']
    degree = np.bincount(faces.ravel())
    adj = np.zeros((len(degree), len(degree)), int)
    adj[faces, np.roll(faces, -1, axis=1)] = 1
    roots = np.flatnonzero(degree == 5)
    d = shortest_path(adj, directed=False, unweighted=True)
    coords = np.maximum(n-d[:, roots], 0).astype(int)[faces]
    return coords, degree, adj


def check_gap(a, b, quarters):
    # Minimum distance of two disjoint closed triangles in their common
    # plane occurs between a vertex of one and an edge of the other.
    assert np.array_equal(a.sum(0) > 0, b.sum(0) > 0)
    # Also check separation by a supporting line.
    ok = False
    for x, y in ((a, b), (b, a)):
        for i in range(3):
            v = y[i]-y[i-1]
            for u in x:
                delta = u-y[i-1]
                diff = 2*delta-min(2, max(0, delta@v))*v
                assert 3*(diff@diff) >= 2*quarters
                gap = min(x@diff)-max(y@diff)
                ok |= gap > 0 and 6*gap**2 >= quarters*(diff@diff)
    assert ok


@pytest.mark.parametrize('key', SCORES)
def test_localized_choice(key):
    info, tape, signs, _ = spacing.receive(HERE/'records'/key)
    coords, degree, adj = geometry(info)
    proof = PAIRS[key]['stability']
    v = np.zeros(len(degree), int)
    for i, val in proof['coefficients']:
        v[i] = val
    a, b = np.nonzero(np.triu(adj))
    assert proof['numerator'] == 6*sum((v[a]-v[b])**2)
    assert proof['denominator'] == sum(degree*v**2)
    assert proof['numerator'] > 8*proof['denominator']
    data = patches.report(key)
    assert data == PAIRS[key]
    simple = twins.tags(key)
    assert simple == saved('twins')[key]
    peers, pairs, idx, _, _ = candidate.appointments(info)
    layers = spacing.sphere._layers(pairs, peers)
    assert len(layers) == saved('spacing_control')[key]['schedule']['depth']
    codes = spacing.sphere._codes(info).reshape(len(peers), -1, 3).astype(int)
    records = {r[0]: r for r in data['rows']}
    point = {r[0]: r for r in simple['rows']}
    assert len(records) == data['trials']
    assert len(point) == simple['trials']
    if key.startswith('L2'):
        assert data['wide'] >= 16 and data['log_e_wide'] >= 16*log(2)
    else:
        assert not len(records)
    for label in sorted(set(records) | set(point)):
        k = label-1
        start = np.array(info['initial_loads']) if not k else codes[:, k-1, 2]//3 % 3
        bits = tape['lo'][k] > tape['hi'][k]
        def read(edge, bit):
            coins = bits.copy()
            coins[edge] = bit
            return spacing.sphere._pass(start.copy(), layers, coins[idx].astype(int))
        if label in records:
            _, choice, gap, edge, i, j, forecasts = records[label]
            check_gap(coords[i], coords[j], gap)
            assert bits[edge] == choice
            for bit in (0, 1):
                answers = read(edge, bit)[[i, j]]
                assert answers.tolist() == forecasts[bit]
                assert ((answers == codes[[i, j], k]).all(1) == (bit == choice)).all()
        if label in point:
            _, edge, a, b, c, slot, total, given, x, y = point[label]
            assert start[a]+start[b] == total and total % 2 == 1
            assert peers[a][0] == b and peers[b][:2] == [a, c] and peers[c][slot] == b
            assert sum((coords[a].sum(0)-coords[c].sum(0))**2) == 18
            assert bits[edge] == given
            for bit in (0, 1):
                record = read(edge, bit)
                assert (record[a, 0]//3 % 3 == x) == (bit == given)
                assert (record[c, slot]//9 % 3 == y) == (bit == given)
