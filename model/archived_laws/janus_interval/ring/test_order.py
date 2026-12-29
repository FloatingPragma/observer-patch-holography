"""Check the covariance obstruction and the surviving two-point completion exactly."""

from fractions import Fraction

import pytest
import sympy as sp

from ...janus_carry.trial import neighbours
from . import reader


def test_ordered_columns():
    b = sp.Symbol("b", real=True)
    # Rows are coordinates of each reading on the first two free measurements.
    x = sp.Matrix([[1, 0], [0, 1]])
    for t in range(3):
        x = x.col_join(2*b*x[-1, :]-x[-2, :])
    delay = sp.eye(5)
    for i in range(2, 5):
        delay[i, i-2] = sp.Rational(1, 2)
    delay[4, 0] = sp.Rational(3, 8)
    y = (delay*x).expand()
    zero = sp.Matrix([[b, sp.Rational(1, 2), -2*b, 1, 0]])
    assert (zero*y).expand().is_zero_matrix
    area = sp.Matrix([[0, -1], [1, 0]])
    sine = (x*area*x.T).expand()
    filtered = (y*area*y.T).expand()
    assert (zero*sine[:, 0]).expand()[0] == -sp.Rational(1, 2)
    assert (zero*filtered).expand().is_zero_matrix
    assert (filtered[:, 0]-delay*sine[:, 0]).expand().is_zero_matrix
    assert filtered[2, 1] == sp.Rational(1, 2)
    assert filtered[3, 2] == sp.Rational(1, 4)+2*b**2
    assert sp.simplify(filtered[4, 3]) != 1
    gram = sp.Matrix([[1, b], [b, 1]])/6+sp.I*area/12
    assert sp.expand(144*gram.det()) == 3-4*b**2


@pytest.mark.parametrize("level", [0, 1])
def test_small_screens(level):
    _, faces, _ = reader.surface(neighbours(level))
    sizes = sp.Matrix(list(map(len, faces)))
    d = sp.diag(*sizes)
    j = sp.Matrix([[int(k in row) for k in range(len(faces))] for row in faces])
    # Congruence by sqrt(D). Replace only the constant direction's eigenvalue by +1.
    positive = 3*d-4*j*d.inv()*j+2*sizes*sizes.T/sum(sizes)
    _, pivots = positive.LDLdecomposition(hermitian=False)
    assert all(value > 0 for value in pivots.diagonal())


def test_large_corner_bound():
    # A calculation on a refinement, independent of any settled books.
    for k in (4, 8, 16, 32):
        norm = 5*k*k+sum(30*r*(k-r)**2 for r in range(1, k))
        cost = sum(5*(2*r+1) for r in range(k))
        bound = 1-Fraction(cost, norm)
        assert bound == 1-Fraction(2, k*k+1)
        assert 4*bound**2 > 3
