"""Exact two-channel rival. Both original separated-basis diagonal energies are six."""

from fractions import Fraction as F


def control(mutual):
    compact, diagonal, coupling = F(1), F(6), F(1, 4)
    # The antisymmetric mode is dark. In the compact / symmetric block,
    # the traceless part K of the generator obeys K² = omega² I.
    symmetric, antisymmetric = diagonal + mutual, diagonal - mutual
    diff = (compact - symmetric) / 2
    k = ((diff, coupling), (coupling, -diff))
    square = [
        [sum(k[i][r] * k[r][j] for r in range(2)) for j in range(2)] for i in range(2)
    ]
    omega2 = diff**2 + coupling**2
    assert square == [[omega2, 0], [0, omega2]]
    assert (symmetric + antisymmetric) / 2 == diagonal
    # exp(-itK)=cos(t omega)I-i sin(t omega)K/omega.
    return coupling**2 / omega2


if __name__ == "__main__":
    assert control(F(0)) == F(1, 101) and control(F(-5)) == 1
    print(
        "Identical isolated energies; exact maximum separated probabilities are 1/101 and 1."
    )
