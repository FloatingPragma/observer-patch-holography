"""Independent return amplitudes via explicit initial and outgoing columns."""

from cmath import exp
from fractions import Fraction as F

from model.candidate_laws.reciprocal_seam.openwave.row_02.strict_anchor import echo


def test_coherent_comparison():
    echo.test_echo()
    # At either collar the stationary and shifted bridge words have
    # amplitudes -1/2 and +1/2. The c1 adjoint takes the inner product.
    column = (-0.5, 0.5, -0.5, 0.5)
    for steps in (0, 1, 5, 17):
        for lower, upper, double in ((0, 0, 0), (3, 1, 2), (5, 1, 4)):
            phases = [
                exp(-1j * steps * (lower + upper - double + v * v / 36) / 3)
                for v in (0, 3, 0, 3)
            ]
            overlap = sum(x * x * z for x, z in zip(column, phases, strict=True))
            for n in (1, 2):
                weights = echo.echo(n, F(lower), F(upper), F(double))
                actual = sum(
                    float(w) * exp(-1j * steps * float(g) / 3)
                    for (_, g), w in weights.items()
                )
                assert abs(actual - overlap**n) < 1e-13
