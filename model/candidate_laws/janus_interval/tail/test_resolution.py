"""An independent algebraic check of the resolved-clock obstruction."""

import sympy as sp

from ...janus import network
from ..test_interval import response


def test_two_turns():
    unit = sp.eye(12)
    other = response(False)
    # At most one jump. Ready directions jump to spent directions.
    zero = sp.zeros(12)
    generator = (-unit).row_join(other).col_join(zero.row_join(zero))
    assert generator**2 == -generator
    assert generator * sp.ones(24, 1) == sp.zeros(24, 1)

    for short in (True, False):
        straight = sp.Rational(1, 6 if short else 16)
        # exp(-log(s) Q) by Q^2 = -Q. Both hidden flags report the same direction.
        one = sp.eye(24) + (1-straight)*generator
        step = one[:12, :] * unit.col_join(unit)
        assert step == (straight*unit + (1-straight)*other).expand()
        # The short setting asks a straight second question after a straight first.
        repeat = sp.Rational(3, 8) if short else straight
        after_change = repeat*unit + (1-repeat)*other
        after_stay = unit if short else step
        kernel = (straight*after_stay + (1-straight)*other*after_change).expand()
        for i in network.ports:
            assert step[i, i] == straight
            assert step[i, network.opp[i]] == 0
            assert kernel[i, network.opp[i]] == (sp.Rational(1, 24) if short else sp.Rational(9, 128))
            for j in network.ports:
                if i != j and network.opp[i] != j:
                    assert step[i, j] > 0 and step[j, network.opp[i]] > 0
        # The full table fixes the determinant even if the generator changes.
        determinant = kernel.det(method="domain-ge").simplify()
        assert determinant == sp.Rational(1, 2**(30 if short else 60))
        assert sp.prod(straight*after_stay[i, i] for i in network.ports) < determinant
