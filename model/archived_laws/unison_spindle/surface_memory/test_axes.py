"""Check the radial cancellation and the all-direction certificate independently."""

from fractions import Fraction
import json
from math import prod
from pathlib import Path

import numpy as np
import pytest

from . import axes, rotation


def scaled_legendre(degree, left, right, v):
    """(b-a)^l P_l((2v-a-b)/(b-a)), using the polynomial recurrence."""
    x = 2*v-left-right
    prior, current = 0, 1
    for n in range(degree):
        prior, current = current, Fraction((2*n+1)*x*current-n*(right-left)**2*prior, n+1)
    return current


@pytest.mark.parametrize('degree', range(1, 8))
def test_exact_radial_combination(degree):
    knots = [Fraction(i*i+i+1, 7) for i in range(degree+2)]
    c = [1/prod(a-b for b in knots if b != a) for a in knots]
    for j in range(len(knots)-1):
        # Equality at l+1 rational points identifies a degree-at-most-l polynomial.
        for t in range(1, degree+2):
            v = knots[j]+t*(knots[j+1]-knots[j])/(degree+2)
            total = sum(c[i]*c[k]*(knots[k]-knots[i])*
                        scaled_legendre(degree, knots[i], knots[k], v)
                        for i in range(j+1) for k in range(j+1, len(knots)))
            assert total == (-1)**degree*sum(c[:j+1])
    assert c[0] != 0
    for power in range(1, degree+1):
        assert sum(sum(c[:i+1])*(b**power-a**power)
                   for i, (a, b) in enumerate(zip(knots[:-1], knots[1:], strict=True))) == 0


def test_a_hidden_direction_at_arbitrary_positive_durations_survives():
    t = np.arange(120)
    j = np.stack([np.sin(t), np.cos(t), np.cos(t/3)], axis=1)
    n = np.array([3., 1., -4.])
    n /= np.linalg.norm(n)
    flat = j-(j@n)[:, None]*n
    for rate in (-1., 0., 1.):
        impulse = flat+rate*(1+t%11)[:, None]*n
        best, _, _ = axes.worst_cell(impulse, j, resolution=8)
        assert best <= 1.e-10
    assert axes.worst_cell(j, 0*j, resolution=8)[0] == 0.


def test_enclosing_signed_impulses_and_angular_allowance():
    j = np.vstack((np.eye(3), -np.eye(3)))
    lower, u, w = axes.worst_cell(j, j, resolution=16)
    assert lower == pytest.approx(1-np.sqrt(2)/16)
    assert min(w) >= 0 and np.linalg.norm(w) == pytest.approx(1.)
    np.testing.assert_allclose(-w@j, u)


def test_weighted_electric_increments_include_the_last_and_first_edges():
    r = np.arange(27).reshape(9, 3)
    data = dict(close=np.sin(r), opening=np.cos(r))
    w = np.arange(1, 10)/20
    u = np.array([1., -2., 2.])/3
    a, var, b, control = axes.electric(data, u, w)
    y = (data['close'][:-1]+data['opening'][1:])/2
    z = (data['close'][:-1]-data['opening'][1:])/2
    expected = np.vstack([np.zeros(3), y, data['close'][-1]])
    null = np.vstack([np.zeros(3), z, np.zeros(3)])
    assert a == pytest.approx(-w@np.diff(expected, axis=0)@u)
    assert b == pytest.approx(-w@np.diff(null, axis=0)@u)
    diff = np.eye(len(w))-np.eye(len(w), k=-1)
    assert var == pytest.approx(w@diff@np.diag([1.5]*8+[3.])@diff.T@w)
    assert control == pytest.approx(w@diff@np.diag([1.5]*8+[0.])@diff.T@w)


def test_positive_affine_rescaling_cancels_for_nonuniform_pencils():
    # Six directions integrate the dipole second moments exactly.
    rays = np.vstack([np.eye(3), -np.eye(3)])
    impulses = np.roll(rays, 2, axis=0)
    # For these impulses m is the minimum 1-norm of a Euclidean unit vector.
    b = 1.
    factor = axes.optical_factor(axes.LIMIT+b, 1.)
    assert factor == pytest.approx((4*b)**2/3)
    assert axes.optical_factor(axes.LIMIT-.2, 1.) == 0.
    change = np.sqrt(3)*impulses@rays.T
    np.testing.assert_allclose(change@(np.sqrt(3)*rays)/6, impulses, atol=1.e-14)
    durations = np.arange(1., 37.).reshape(6, 6)

    def product(widths):
        return widths.sum(axis=0)*np.sum(change**2/widths, axis=0)

    assert product(durations).mean() >= factor
    np.testing.assert_allclose(product(durations), product(durations*np.arange(1., 7.)))


def test_same_spheres_for_the_two_questions():
    source = json.loads(rotation.RECEIPT.read_bytes())
    outcome = json.loads(Path(axes.__file__).with_suffix('.json').read_bytes())
    assert source['manifests'] == outcome['manifests']
    comparison = axes.summary(outcome['records'])
    assert comparison['resolved'] == outcome['summary']['resolved']
    for key in ('limit', 'electric_z', 'cancellation_z'):
        assert comparison[key] == pytest.approx(outcome['summary'][key], abs=1.e-10)
    for item in outcome['records'].values():
        expected = axes.optical_factor(item['lower'], item['noise'])
        assert item['optical'] == pytest.approx(expected, abs=1.e-10)
    assert source['modes'] == sum(x['complete'] for x in source['records'].values())
    assert source['starts'] == sum(x['complete'] > 0 for x in source['records'].values())
    assert {k:r['writes'] for k, r in source['records'].items()} == {
        k:r['writes'] for k, r in outcome['records'].items()}
