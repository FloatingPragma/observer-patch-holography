"""Audit selection, both forecast branches and the timing control independently."""

from dataclasses import replace
from itertools import combinations
import json
from math import comb

import numpy as np
import pytest

from ...unison_loom import balance, reader
from .. import clock_trial as trial
from . import mirror, offset, reflections


@pytest.fixture(scope='module')
def archive():
    base = trial.ROOTS['spindle']
    entry = json.loads((base/'manifest.json').read_bytes())['L2-6093']
    info, tape, h = trial.read(base, 'L2-6093', entry)
    available = mirror.mirrors(info)
    launch = mirror.select(info, tape, available)
    return info, tape, h, available, launch


def test_geometry_and_parity(archive):
    info, _, _, available, _ = archive
    assert len(available) == 120
    force = offset.impulse(info).toarray()
    for e, view in available.items():
        ring, electric = view.ring, view.electric
        assert electric.image[e] == e and electric.sign[e] == 1
        assert sorted(ring.image[ring.distance == 0]) == list(np.flatnonzero(force[e]))
        assert not np.any(ring.image[ring.distance == 0] == np.flatnonzero(force[e]))
        for m in (ring, electric):
            np.testing.assert_array_equal(m.image[m.image], np.arange(len(m.image)))
            np.testing.assert_array_equal(m.distance, m.distance[m.image])
            np.testing.assert_array_equal(m.sign*m.sign[m.image], np.ones_like(m.sign))
        # The impulse commutes with the reflection in the actual meter frames.
        np.testing.assert_array_equal(force[electric.image]*electric.sign,
                                      force[:, ring.image]*ring.sign[:, 1])


def test_erasure_and_information_cut(archive):
    info, tape, h, available, q = archive
    assert (q.t, q.e) == (1, 380)
    reflections.audit(info, tape, available, q)
    changed = {k:v.copy() for k, v in tape.items()}
    for key in ('close', 'rate'):
        changed[key].fill(np.nan)
    for key in ('lo', 'hi'):
        changed[key][q.t+2:] *= -1
    again = mirror.select(info, changed, available)
    assert (q.t, q.e) == (again.t, again.e)
    np.testing.assert_array_equal(q.initial, again.initial)
    truncated = replace(q, ledger=q.ledger[:q.t+2])
    np.testing.assert_array_equal(truncated.until_return().ledger, q.until_return().ledger)
    np.testing.assert_array_equal(again.until_return().ledger, q.until_return().ledger)
    assert not np.any(q.until_return().ledger[q.t+2:])
    # Independent reading of the flux from the partner's report.
    j = balance.observations(info, tape, h)[2]
    restored = q.ledger.copy()
    bit = int(tape['lo'][q.t, q.e] > tape['hi'][q.t, q.e])
    restored[q.t:q.t+2, q.e] += bit*np.array([1, -1])
    np.testing.assert_array_equal(j, restored)


def test_second_loop_and_electric_implementation(archive):
    info, tape, h, available, q = archive
    m = reader.layout(info)
    n = q.t+mirror.HORIZON+1
    expected = reader.replay(info, tape, h, stop=n)
    bit = int(tape['lo'][q.t, q.e] > tape['hi'][q.t, q.e])
    # reader uses independent ring products and a scaled Taylor exponential.
    from ...unison_loom.connection import Mesh
    ring, electric = mirror.templates(m, Mesh(info), q)
    np.testing.assert_allclose(ring[bit], expected['loop'][q.t+1:], atol=2.e-8)
    np.testing.assert_allclose(electric[bit, :, :, 0], expected['electric'][q.t:-1], atol=2.e-8)
    view = available[q.e]
    for values, detector in [(ring, view.ring), (electric, view.electric)]:
        ahead = np.arange(1, mirror.HORIZON+1)[:, None] <= detector.distance
        np.testing.assert_array_equal(values[0][ahead], values[1][ahead])
        assert (abs(values[0]-values[1]) > .01).any()
        even, odd = detector.split(values)
        np.testing.assert_allclose(even+odd, values, atol=1.e-14)
        np.testing.assert_allclose((even*odd).sum(axis=(2, 3)), 0, atol=1.e-11)
        # Any sign-dependent even response alone remains invisible to the difference.
        result = mirror.classify(detector, even, even, values[bit])
        assert result['far_sum'] == 2*bit-1
        assert result['far_difference'] == result['near'] == 0
        assert result['early'] == result['until_return'] == 0


def test_time_and_channel_cut(archive):
    info, tape, _, available, q = archive
    n = mirror.HORIZON
    rings, electric = mirror.observe(tape, q.t, n)
    np.testing.assert_array_equal(rings, tape['rate'][q.t+1:q.t+n+1])
    for j in (0, n-1):
        k = q.t+j
        expected = tape['close'][k]/2+(tape['lo'][k+1]+tape['hi'][k+1])/4
        np.testing.assert_allclose(electric[j, :, 0], expected)
    empty = rings[None, :1].repeat(2, axis=0)
    decisions = mirror.classify(available[q.e].ring, empty, empty, rings[:1])
    assert not any(decisions.values())


def test_independent_noise_and_instrument_convolution(archive):
    info, tape, h, available, q = archive
    w = np.random.default_rng(42).standard_normal((11, 480))
    force = offset.impulse(info)
    # Scatter every endpoint and each of the four loop readings explicitly.
    wa = np.zeros((15, 480))
    wl = np.zeros((14, 162, 2))
    for k, weights in enumerate(w):
        wa[k] -= weights
        wa[k+4] += weights
        wl[k:k+4] += (weights@force)[:, None]*np.array([2, -3])/5
    np.testing.assert_allclose(offset.noise(w, force), [3*np.sum(x*x) for x in (wa, wl)])
    # Rebuild a central product from the raw (unmasked) ledger and the old reader.
    view = available[q.e].electric
    count, values = offset.products(tape, q, view, force)
    _, _, j, _, _, _, a, b, z, B = balance.observations(info, tape, h)
    assert count == len(h)-q.t-8
    products = np.zeros(2)
    for k in range(q.t+2, len(h)-6):
        drive = j[k:k+4].sum(axis=0)
        x = a[k+4]-a[k]-drive
        y = b[k+3]-b[k-1]-drive
        ring = -B@z[k:k+4].sum(axis=0)
        for e in np.flatnonzero(view.distance >= 7):
            f, s = view.image[e], view.sign[e, 0]
            products += y[e]*np.array([x[e]-s*x[f], ring[e]-s*ring[f]])/2
    np.testing.assert_allclose(products, values[2, [0, 3]], atol=1.e-8)


def test_limits_keep_opposite_and_unresolved_gains():
    one = np.ones(5)
    assert 'negative' in offset.pure(-one, one, .01*one, .01*one)
    assert offset.affine_interval(np.array([1., -1.]), np.array([3., -2.])) == [2., 3.]
    assert offset.affine_interval(np.array([0.]), np.array([-1.])) is None
    assert offset.affine_interval(np.array([-1.]), np.array([0.])) == [0., None]
    tied = offset.constraints(one, np.ones((5, 5)), one, one)
    assert offset.mixture(*tied) == dict(max_off=1., mean=[-2., 2.])


def test_saved_sign_errors_and_ties():
    saved = json.loads(reflections.RECEIPT.read_bytes())
    records = saved['records']
    assert list(records) == reflections.KEYS
    assert saved['kernel'] == reflections.KERNEL
    assert saved['tests'] == list(reflections.TESTS)
    assert saved['mirrors'] == 120
    for meter, tests in saved['results'].items():
        for j, name in enumerate(reflections.TESTS):
            count = tests[name]
            pairs = [(r[meter][j], r['sign']) for r in records.values() if 'sign' in r]
            yes = sum(x == y for x, y in pairs)
            no = sum(x == -y for x, y in pairs)
            assert yes == count['correct'] and no == count['wrong']
            assert yes+no+count['abstain'] == len(records)
            n = yes+no
            exact = sum(comb(n, k) for k in range(yes, n+1))/2**n
            assert count['tail'] == pytest.approx(exact, rel=1.e-12, abs=0.)
            if name in ('near', 'far_difference', 'far_sum'):
                assert count['tail'] < .001
            if name == 'early':
                assert count['tail'] > .001


def test_saved_shift_bounds_by_independent_vertex_enumeration():
    saved = json.loads(offset.RECEIPT.read_bytes())
    panel = json.loads(reflections.RECEIPT.read_bytes())
    assert saved['manifests'] == panel['manifests']
    assert saved['intervals'] == [
        max(r['reports']-r['report']-7, 0) if 'report' in r else 0
        for r in panel['records'].values()]
    values = np.asarray(saved['products'])
    a, g = values[:, 0], values[:, 1:6]
    se, sl = np.sqrt(values[:, 6:]).T
    np.testing.assert_allclose((a-g[:, 2])/np.hypot(se, sl), saved['unit'])
    # Preserve the failed unit check on the earliest instrument.
    np.testing.assert_array_equal(np.flatnonzero(np.abs(saved['unit']) > offset.Z), [0])
    assert offset.limits(values)['pure'] == saved['pure']
    assert [k for k, v in saved['pure'].items() if v] == ['0']
    lo, hi = saved['pure']['0']['positive']
    assert 0 < lo < 1 < hi
    # Exact variance gives disjoint requirements despite the broad outer interval.
    def endpoints(i):
        x, y = a[i], g[i, 2]
        coef = [y*y-(offset.Z*sl[i])**2, -2*x*y, x*x-(offset.Z*se[i])**2]
        assert coef[0] > 0
        return np.sort(np.roots(coef))
    assert endpoints(0)[1] < .98135 < .99827 < endpoints(-1)[0]
    # Five active inequalities plus the probability simplex. Scale rows
    # before solving. The inverse gain is bounded by the positive central product.
    assert a[2] > offset.Z*se[2]
    rows = np.vstack([np.column_stack((s*g/(offset.Z*sl[:, None]),
                                       -(s*a+offset.Z*se)/(offset.Z*sl))) for s in (-1, 1)]
                     + [-np.eye(6)])
    rhs = np.r_[np.ones(10), np.zeros(6)]
    vertices = []
    for group in combinations(range(len(rhs)), 5):
        ids = list(group)
        try:
            v = np.linalg.solve(np.vstack([rows[ids], [1, 1, 1, 1, 1, 0]]), np.r_[rhs[ids], 1])
        except np.linalg.LinAlgError:
            continue
        if np.all(rows@v <= rhs+1.e-8):
            vertices.append(v[:5])
    points = np.array(vertices)
    result = saved['mixture']
    assert 1-points[:, 2].min() == pytest.approx(result['max_off'])
    shifts = points@np.arange(-2, 3)
    np.testing.assert_allclose([shifts.min(), shifts.max()], result['mean'], atol=1.e-8)
