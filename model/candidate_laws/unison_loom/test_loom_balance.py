"""Independent checks of the charge and source tests on delivered Loom records."""
import json

import numpy as np
import pytest

from ..unison.round_screen.receive import loads
from ..unison_weave.transport import face
from . import balance as b


@pytest.fixture(scope='module')
def sample():
    return b.receive(b.HERE/'records'/f'L1-{b.BOOKINGS[0][1]}')[:3]


def test_contacts_and_cycles(sample):
    info, tape, signs = sample
    D, chosen, f, q, delta, marked, o, c, z, B = b.observations(*sample)
    ordinary = loads(info, tape)
    np.testing.assert_array_equal(f, ordinary)
    np.testing.assert_array_equal(q+delta, (ordinary@D.T).cumsum(axis=0))
    np.testing.assert_array_equal(f@D.T, delta)
    low, high = D.argmax(axis=0), D.argmin(axis=0)
    signed = np.where(ordinary > 0, signs[:, low], signs[:, high])*ordinary
    np.testing.assert_array_equal(marked, signed)
    assert 0 in chosen
    np.testing.assert_array_equal(D[chosen]@D[chosen].T, 3*np.eye(len(chosen)))
    for v in range(B.shape[1]):
        steps = face(info, v)
        perimeter = np.zeros(len(D.T))
        for i,j in steps:
            index, = np.nonzero((D[i]*D[j]) < 0)[0]
            perimeter[index] = 2/len(steps) if i < j else -2/len(steps)
        np.testing.assert_allclose(perimeter, B[:, v], atol=1.e-15)
    np.testing.assert_allclose(D@B, 0, atol=1.e-15)
    # A circulation is invisible to the local divergence but present on edges.
    np.testing.assert_allclose((c+B[:, 0])@D.T, c@D.T, atol=1.e-13)
    assert np.linalg.matrix_rank(B) == D.shape[1]-D.shape[0]+1


def test_dense_edge_covariance_and_force(sample):
    values = b.observations(*sample)
    D, _, f, q, delta, marked, o, c, z, B = values
    result = b.panel(*values)
    prev = np.zeros_like(f)
    prev[1:] = f[:-1]
    N = len(D.T)
    covariance = (2*np.eye(N)+13/25*(B@B.T))/b.S
    inv = np.linalg.inv(covariance)
    cols = np.stack([c-o+z@B.T, f, marked, prev], axis=-1)
    expected = sum(a.T@inv@a for a in cols)
    np.testing.assert_allclose(expected, result['cases']['edge']['gram'], rtol=1.e-11, atol=1.e-9)
    lap = np.linalg.pinv(D@D.T, hermitian=True)
    cut = sum((D@a).T@lap@(D@a) for a in cols)*b.S/2
    np.testing.assert_allclose(cut, result['cases']['all_step']['gram'], rtol=1.e-11, atol=1.e-9)
    assert result['cases']['all_step']['n']+result['cases']['cycle']['n'] == f.size
    for key, beta in [('nominal', 1.), ('omit', 0.), ('reverse', -1.)]:
        r = c-o-f+beta*(z@B.T)
        direction = (z-(13/50)*beta*((c-o-f)@B))@B.T
        noise = (2*np.eye(N)+beta**2*13/25*(B@B.T))/b.S
        assert result['force'][key]['dot'] == pytest.approx(np.sum(r*direction))
        assert result['force'][key]['variance'] == pytest.approx(np.sum(direction*(direction@noise)))
        # Covariance of residual with direction vanishes for each null.
        A = np.column_stack([np.eye(N), beta*B])
        F = np.column_stack([-13/50*beta*(B@B.T), B])
        variances = np.r_[np.full(N, 2.), np.full(B.shape[1], 13/25)]/b.S
        np.testing.assert_allclose((A*variances)@F.T, 0, atol=1.e-14)


def test_source_work(sample):
    args = b.observations(*sample)
    D, _, f, q, delta, marked, o, c, z, B = args
    work = b.panel(*args)['work']
    lap = np.linalg.pinv(D@D.T, hermitian=True)
    terminal = q[-1]+delta[-1]
    assert work['cut_prediction'] == pytest.approx(terminal@lap@terminal/12)
    cut = f@D.T@lap@D
    assert work['cut_read'] == pytest.approx(np.sum(cut*(o+c))/12)
    assert work['cut_var'] == pytest.approx(np.sum(cut**2)/(72*b.S))
    assert work['source'] == pytest.approx(np.sum((o+f)**2-o**2)/12)
    difference = work['midpoint']-work['source']-work['predicted_difference']
    assert difference == pytest.approx(np.sum(f*(c-o-f+z@B.T))/12)
    assert work['difference_residual_var'] == pytest.approx(
        (2*np.sum(f**2)+13/25*np.sum((f@B)**2))/(144*b.S))


def test_all_settlements():
    result = b.run()
    archived = json.loads((b.HERE/'balance.json').read_bytes())
    assert result['manifest_sha256'] == archived['manifest_sha256']
    assert len(result['trials']) == 8
    for row in result['trials']:
        assert row['receipts'][0]['active_sha256'] == row['receipts'][1]['active_sha256']
        assert row['cases']['edge']['n'] == row['writes']*row['homes']*3//2
    for group in ('train', 'held', 'shorter'):
        a, ref = result[group], archived[group]
        for label in ('home0', 'local', 'local_step', 'all', 'all_step', 'cycle', 'edge'):
            assert a[label]['n'] == ref[label]['n']
            assert a[label]['log_advantage'] == pytest.approx(ref[label]['log_advantage'], abs=1.e-8)
        for label in a['force']:
            assert a['force'][label]['z'] == pytest.approx(ref['force'][label]['z'])
