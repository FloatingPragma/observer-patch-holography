"""Check the central command, selectivity, finite calibration margins and controls."""

from fractions import Fraction as F
from itertools import product
from math import isqrt


def phase(turn, t, twice_spin, q):
    # Centre of the cover. Express the resulting phase in sixth roots;
    # faithful Q being scalar z forces the abelian phase onto this grid.
    a, b, s = turn
    return (2 * a * t + 3 * b * twice_spin + s * q) % 6


def port(exponent):
    # (1 + z g + z² g²)/3 on g a cube root, as a sum in Z[z].
    assert exponent in (0, 2, 4)
    power = (1 + exponent // 2) % 3
    basis = [(1, 0), (0, 1), (-1, -1)]
    real, imag = zip(*(basis[(k * power) % 3] for k in range(3)), strict=True)
    assert sum(imag) == 0
    return F(sum(real), 3) ** 2


def main():
    turns = list(product(range(3), range(2), range(6)))
    kernel = {t for t in turns if phase(t, 1, 1, 1) == 0}
    assert len(kernel) == 6
    qualified = {t for t in turns if phase(t, 1, 1, 1) == 2}
    assert qualified == {((1 + a) % 3, b, s) for a, b, s in kernel}
    # Triality, twice spin, q=6Y for all five candidate rosters.
    rival = [
        (1, 1, 1),
        (1, 0, -2),
        (1, 0, 4),
        (0, 1, -3),
        (0, 0, 6),
        (0, 0, -6),
        (0, 0, 0),
    ]
    opposite = [(-1, 0, 2), (-1, 0, -4)]
    for field in rival + opposite:
        assert all(phase(t, *field) == 0 for t in kernel)
        assert {phase(t, *field) for t in qualified} == {(2 * field[0]) % 6}
        for t in qualified:
            assert port(phase(t, *field)) == (field in opposite)
    # Noncentral command diag(z,z*,1), acting on a single enrolled triplet.
    false_standard = (2, 4, 0)
    assert false_standard[0] == 2 and port(false_standard[1]) == 1
    assert not sum(((k == 2) - (k == 4)) for k in false_standard)
    epsilon = F(1, 10000)
    assert 36 * 12 * epsilon == F(432, 10000)
    assert 9 * 12 * epsilon == F(108, 10000)
    # Conservative lower bound for the opposite-triality success at this setting.
    delta_upper = F(isqrt(12 * 10**8 // 10000) + 1, 10000)
    assert delta_upper**2 > 12 * epsilon
    assert (1 - 4 * delta_upper) ** 2 > F(74, 100)
    print(
        "All six lifts of one qualified command agree on every roster. "
        "Wrong-carrier restriction can put a rival triplet in the positive port."
    )


if __name__ == "__main__":
    assert __debug__
    main()
