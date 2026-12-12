"""Audit the open detector independently of diagonalization and floating thresholds."""

import numpy as np
import pytest
import sympy as sp
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import frame_escape as e


def test_preparation_and_cuts_for_every_source():
    word, f = e.blank()
    assert len(set(e.donors())) == 30
    assert (e.exits()[0], e.exits()[1], e.exits()[4]) == (9, 179, 669)
    assert sum(v*v for v in f.values()) == 4200
    for k, (p, b, d) in enumerate(e.arms.copies()):
        assert f[tuple(sorted((p[1], b[1][0])))] == (-4 if p[1] < b[1][0] else 4)
        sites = p+(b[1][0],)
        vals = []
        for j in sites:
            assert word[j] == 0 and word[d[0]] == 5
            route = e.arms.route(f, d[0], j)
            # Divergence fixes every flux on this tree, irrespective of the hop path.
            readings = f.copy()
            for u, v in zip(route, route[1:]):
                readings[min(u, v), max(u, v)] += 3 if u < v else -3
            vals.append(sum(s*s for s in readings.values())-4200)
        np.testing.assert_array_equal(vals, e.field(k))
        np.testing.assert_array_equal(e.numerator(k, 1)@e.R, 9*e.R)


@pytest.mark.parametrize("gain,rank", [(1, 9), (2, 10)])
def test_exact_observability_and_repeated_no_click(gain, rank):
    a = sp.Matrix(e.numerator(0, gain))
    obs = sp.Matrix.vstack(*[(a**j)[9, :] for j in range(10)])
    assert obs.rank() == rank
    if gain == 1:
        assert obs.nullspace() == [sp.Matrix(e.R)]
        # Sturm count on the complement, including the complete lower spectrum.
        poly = a.charpoly().as_poly()
        rest = poly.exquo(sp.Poly(poly.gen-9, poly.gen))
        assert rest.eval(9) != 0
        assert rest.count_roots(-sp.oo, 9) == 5
        assert rest.count_roots(9, sp.oo) == 4
    h = e.hamiltonian(gain=gain)
    u = expm(-2j*h)
    keep = u[:9, :9]
    no_click = np.linalg.matrix_power(keep, e.CHECKS)
    ideal = np.zeros_like(keep)
    if gain == 1:
        ideal = np.outer(e.R[:9], e.R[:9])*np.exp(-.5j*e.CHECKS)/5
    np.testing.assert_allclose(no_click, ideal, atol=2e-12, rtol=0)
    # Full ten-outcome step with exit clicks recorded, including all losses.
    live = np.eye(9, dtype=complex)
    lost = np.zeros(9)
    for _ in range(e.CHECKS):
        lost += abs(u[9, :9]@live)**2
        live = keep@live
    np.testing.assert_allclose(lost, 1-np.sum(abs(ideal)**2, axis=0), atol=4e-12, rtol=0)
    assert e.integer_bound(gain) == (10**18 if gain == 1 else 10**12)


def test_wrong_release_and_missed_exit():
    with pytest.raises(ValueError):
        e.integer_bound(.5)
    field = e.field(0)
    # Omitting the exit restores nine confined lines.
    diff = np.diff(np.eye(9), axis=0)
    h = np.diag(field[:9])/36+diff.T@diff/2
    assert np.min(np.diff(np.linalg.eigvalsh(h))) > 0
    np.testing.assert_allclose(expm(2j*h)@expm(-2j*h), np.eye(9), atol=1e-14)
    out = e.response()
    assert out["comparisons"] == 49152
    assert out["lines"][1]["exit_weights"][5] < 1e-25


def test_all_positive_gains_and_neutral_alternative():
    # Reciprocal gain t enters linearly after dividing by J/2. Drop the
    # instrument site and enforce the two endpoint equations independently.
    t = sp.Symbol("t", positive=True)
    unit = sp.eye(10)
    kinetic = sp.Matrix(e.neutral(0))/18
    cost = sp.diag(*map(int, e.field(0)))/18
    at_energy = kinetic+t*cost-(1-t/2)*unit
    u = sp.Matrix([1, 0, -1]+[0]*7)
    for i in range(2, 8):
        u[i+1] = sp.expand((at_energy[i, :]*u)[0])
    defect = (at_energy*u).applyfunc(sp.factor)
    assert (defect+u[7]*unit[:, 8]).applyfunc(sp.expand) == sp.zeros(10, 1)
    assert sp.factor(u[7]-t*(t-1)*(7*t-13)*(7*t**2-13*t-12)/36) == 0
    for inv, weight in [(1, sp.Rational(1, 5)), (sp.Rational(13, 7), sp.Rational(49, 268)),
                        ((13+sp.sqrt(505))/14, (645+sp.sqrt(505))/8480)]:
        assert sp.simplify(1/u.dot(u).subs(t, inv)-weight) == 0
    assert u.subs(t, 0) == sp.Matrix(e.NEUTRAL)
    assert u.subs(t, 1) == sp.Matrix(e.R)
