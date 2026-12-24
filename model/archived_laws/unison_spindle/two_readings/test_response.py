"""Check the first moment calculation, detector coordinates and finite comparison."""

from itertools import product
import json

import numpy as np
import pytest
from scipy.stats import chi2

from ...chime import ports
from ...unison_loom import connection, reader
from .. import clock_trial as trial
from . import moments, panel, response, study


@pytest.fixture(scope='module')
def archive():
    base = trial.ROOTS['spindle']
    key = 'L2-8093'
    entry = json.loads((base/'manifest.json').read_bytes())[key]
    info, tape, _ = trial.read(base, key, entry)
    grid = reader.layout(info)
    return info, tape, grid, response.circuits(grid)


def test_all_words_and_aligned_control():
    assert moments.certify() == {5:30, 6:66}
    p, q = moments.projectors()
    for block, rays in [(ports.P[:, :3, :3], p), (ports.Q[:, 3:, 3:], q)]:
        for index, exact in rays.items():
            numeric = [[complex(exact[i, j]) for j in range(exact.ncols())]
                       for i in range(exact.nrows())]
            np.testing.assert_allclose(numeric, block[index], atol=1.e-14, rtol=0.)
    # A common port on the whole circuit leaves only one nonconstant harmonic.
    for m in (5, 6):
        a = np.array([moments.response([0]*m, rays) for rays in (p, q)], float)
        np.testing.assert_allclose(a[0, 1:], a[1, 1:], atol=1.e-13)


def direct_integral(word, block, powers):
    """Gaussian quadrature for one link at a time, retaining powers of the sum."""
    nodes, weights = np.polynomial.hermite_e.hermegauss(32)
    weights /= np.sqrt(2*np.pi)
    n = 3 if block == 0 else 2
    part = slice(0, 3) if block == 0 else slice(3, 5)
    values = np.zeros((5, n, n), complex)
    values[0] = np.eye(n)
    for port, a in zip(word, powers, strict=True):
        steps = np.array([ports.pulse(port, z)[part, part] for z in nodes])
        # Ordinary moments of the partial sum, without normal ordering.
        new = np.zeros_like(values)
        for k in range(5):
            for mask in product((0, 1), repeat=k):
                j = sum(mask)
                moment = np.einsum('t,tij->ij', weights*(a*nodes)**j, steps)
                new[k] += moment@values[k-j]
        values = new
    a, _, b, _, c = values.trace(axis1=1, axis2=2).real
    return np.array([a, (b-a)/np.sqrt(2), (c-6*b+3*a)/np.sqrt(24)])


def test_independent_integral_and_single_seam(archive):
    grid = archive[2]
    p, q = moments.projectors()
    for _, ids, _ in grid.rings:
        word = grid.port[ids[0]]
        for k, rays in enumerate([p, q]):
            answer = direct_integral(word, k, np.ones(len(word))/np.sqrt(len(word)))
            expected = np.array(moments.response(word, rays), float)
            np.testing.assert_allclose(answer, expected, rtol=0., atol=1.e-13)
            single = direct_integral(word, k, np.eye(len(word))[0])
            assert abs(single[1]+np.sqrt(12)*single[2]) < 1.e-13


def test_circuits_and_forecast(archive):
    info, tape, grid, chart = archive
    z, y = response.inputs(tape)
    mesh = connection.Mesh(info)
    np.testing.assert_array_equal(grid.pair, mesh.ends)
    turns = np.array([ports.pulse(i, t) for i, t in zip(grid.port, z, strict=True)])
    check = connection.channels(mesh.loops(turns))[:, ::2]
    np.testing.assert_allclose(response.first_product(grid, z), check, atol=1.e-13, rtol=0.)
    sources = chart.sources(z[None])[0]
    neighbors = [set() for _ in range(grid.corners)]
    for face in info['faces']:
        for i in face:
            neighbors[i].update(set(face)-{i})
    distant = chart.distant(sources[None])[0]
    for corners, ids, backwards in mesh.rings:
        m = ids.shape[1]
        x = np.where(backwards, -z[ids], z[ids]).sum(axis=1)/np.sqrt(m)
        np.testing.assert_allclose(sources[corners, 0], (x*x-1)/np.sqrt(2.))
        for i in corners:
            second = set.union(*(neighbors[j] for j in neighbors[i]))-neighbors[i]-{i}
            np.testing.assert_allclose(distant[i], sources[sorted(second)].mean(axis=0), atol=1.e-14)
    # No later contrast, closing, imaginary trace or late real trace enters.
    erased = {k:v.copy() for k, v in tape.items()}
    for k in ('lo', 'hi'):
        erased[k][1:] = np.nan
    erased['close'][:] = np.nan
    erased['rate'][panel.WIDTH:] = np.nan
    erased['rate'][:, :, 1::2] = np.nan
    a, b = response.inputs(erased)
    np.testing.assert_array_equal(z, a)
    np.testing.assert_array_equal(y, b)


def test_response_invariant_to_input_mix():
    rng = np.random.default_rng(1284)
    raw = rng.normal(size=(9, 15, 2))
    y = rng.normal(size=(9, 8, 15, 2))
    x = response.columns(raw)
    q, _ = np.linalg.qr(x)
    a = np.array([q.T@v.reshape(-1, 2)/np.sqrt(3) for v in y.swapaxes(0, 1)])
    expected = np.linalg.svd(a.reshape(8, 4), compute_uv=False)
    for design in (raw, raw@np.array([[1., 3.], [2., -4.]])):
        out = response.compare(design, y, y[:, 0], distant=False)
        np.testing.assert_allclose(out['common']['singular'], expected)
        assert out['common']['df'] == 12
        assert out['first_error'] == 0.
        assert out['late']['df'] == 2
    missing = response.compare(np.zeros_like(raw), y, y[:, 0], distant=False)
    assert missing == {'status':'deficient'}


def test_mixed_and_separated_controls():
    rng = np.random.default_rng(923)
    t = np.arange(8.)
    u = rng.normal(size=(2, 2))
    v = rng.normal(size=(2, 2))
    fixed = np.stack([u@np.diag([a, a*a])@v for a in t])
    assert response.rank_test(fixed.reshape(8, 4), 2)['score'] < 1.e-24
    changed = np.vstack([np.eye(4), np.eye(4)])*5
    test = response.rank_test(changed, 2)
    assert test['score'] == pytest.approx(100.)
    assert test['tail'] == pytest.approx(chi2.sf(100, 12), rel=1.e-12, abs=0.)
    # Changing the source and the receiver axes together cannot repair rank three.
    folded = (u@changed.reshape(8, 2, 2)@v).reshape(8, 4)
    assert np.linalg.matrix_rank(folded) == 4


def test_sign_control(archive):
    chart = archive[-1]
    rng = np.random.default_rng(8)
    z = rng.normal(size=(9, chart.turn.shape[1]))
    y = np.zeros((9, 8, chart.turn.shape[0], 2))
    assert response.fixed_signs(chart, z, y, draws=15)['tail'] == [1., 1.]
    y[:, 3:8] = chart.sources(z)[:, None]
    assert response.fixed_signs(chart, z, y, draws=15)['tail'][0] == 1/16
