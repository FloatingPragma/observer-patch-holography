"""An exact higher-spin rival on the binary icosahedral group, and two spin meters."""

from fractions import Fraction as Q
from math import comb

from sympy import I, expand, simplify, sqrt, symbols


def invariants(degree):
    """A5 class average on the integer-spin harmonic of degree."""
    third = 1 + 3 * (degree // 3) - degree
    fifth_pair = 2 + 5 * (degree // 5) - degree
    size = (2 * degree + 1) + 15 * (-1) ** degree + 20 * third + 12 * fifth_pair
    assert size % 60 == 0
    return size // 60


def invariant_six():
    """Magnetic weights of the unique invariant of spin 6 in an edge-midpoint frame."""
    u = symbols("u", real=True)
    phi = (1 + sqrt(5)) / 2
    x, y, z = (u * u - 1) / 2, (u * u + 1) / (2 * I), u
    assert expand(x * x + y * y + z * z) == 0
    vertices = []
    for a in (-1, 1):
        for b in (-phi, phi):
            vertices.extend(((0, a, b), (a, b, 0), (b, 0, a)))
    # Restrict the invariant sextic to the null cone, removing all trace terms.
    poly = expand(sum((i * x + j * y + k * z) ** 6 for i, j, k in vertices))
    coeff = [simplify(poly.coeff(u, k) / poly.coeff(u, 0)) for k in range(13)]
    norms = [simplify(v.conjugate() * v / comb(12, k)) for k, v in enumerate(coeff)]
    return {k - 6: Q(simplify(n / sum(norms))) for k, n in enumerate(norms) if n}


def main():
    assert [invariants(degree) for degree in range(8)] == [1, 0, 0, 0, 0, 0, 1, 0]
    # Spin j = k+1/2 contains the fundamental doublet once per invariant in
    # (j tensor 1/2) = k plus (k+1).
    assert [invariants(k) + invariants(k + 1) for k in range(7)] == [
        1,
        0,
        0,
        0,
        0,
        1,
        1,
    ]
    weights = invariant_six()
    assert weights == {
        m: Q(n, 1024)
        for m, n in zip(
            range(-6, 7, 2), [105, 154, 231, 44, 231, 154, 105], strict=True
        )
    }
    # Project the invariant in spin-(11/2) tensor spin-(1/2) onto a down
    # reference. The surviving carrier has projection m_total+1/2.
    up_code = {m: prob * (6 - m) / 6 for m, prob in weights.items()}
    assert sum(up_code.values()) == 1
    first = sum(w * (m + Q(1, 2)) for m, w in up_code.items())
    second = sum(w * (m + Q(1, 2)) ** 2 for m, w in up_code.items())
    assert (first, second) == (Q(-11, 6), Q(143, 12))
    # Remove the common exp(-iθ/2) phase at θ=π/3. All total m are even.
    cos = {0: Q(1), 2: Q(-1, 2), 4: Q(-1, 2)}
    sin_over_root3 = {0: Q(0), 2: Q(1, 2), 4: Q(-1, 2)}
    real = sum(w * cos[m % 6] for m, w in up_code.items())
    imag = -sum(w * sin_over_root3[m % 6] for m, w in up_code.items())
    survival = real**2 + 3 * imag**2
    assert survival == Q(14353, 786432)
    # Opposite code states belong to different eigenvalues of the π turn
    # about the edge; the intervening same-axis rotation cannot mix them.
    assert sum(w * (-1) ** (m % 2) for m, w in up_code.items()) == 1
    assert second - Q(1, 4) == Q(35, 3)
    print("Every icosahedral turn has an identical doublet inside spin 11/2.")
    print("Edge-axis 60-degree survival:", survival, "versus 1 for spin 1/2.")
    print("One squared spin projection in action units:", second, "versus 1/4.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
