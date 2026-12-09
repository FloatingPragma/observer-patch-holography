"""Exact transfer functions on the four enrolled electric faces."""

from fractions import Fraction as Q

import sympy as sp

TAPS = ((251, 249), (254, 249), (228, 248))
EDGES = ((53, 42), (203, 200), (254, 242))
Z = sp.symbols("z")


def rational_transfer(faces):
    boundaries = [list(zip(face, face[1:] + face[:1], strict=True)) for face in faces]
    edges = sorted(
        {tuple(sorted(pair)) for boundary in boundaries for pair in boundary}
    )

    def oriented(a, b):
        column = sp.zeros(len(edges), 1)
        column[edges.index(tuple(sorted((a, b))))] = 1 if a < b else -1
        return column

    incidence = sp.Matrix.hstack(
        *(
            sum((oriented(*pair) for pair in boundary), sp.zeros(len(edges), 1))
            for boundary in boundaries
        )
    )
    emit = sp.Matrix.hstack(*(oriented(*pair) for pair in EDGES))
    read = sp.Matrix.vstack(*(oriented(*pair).T for pair in TAPS))
    face_green = (
        (1 - Z) ** 2 * sp.eye(len(faces)) + Z * incidence.T * incidence / 9
    ).inv()
    columns = (emit - Z * incidence * face_green * incidence.T * emit / 9) / (1 - Z)
    return (read * columns).applyfunc(sp.factor)


def certify(matrix):
    p = (9 * Z**2 - 13 * Z + 9) * (9 * Z**2 - 11 * Z + 9)
    row = (sp.Matrix([[Z, 9 - 12 * Z + 9 * Z**2, 0]]) * matrix).applyfunc(sp.factor)
    assert row[0] == row[1] == 0 and sp.cancel(row[2] - Z / (1 - Z)) == 0
    assert all(sp.cancel(p * matrix[i, 0] - Z**2 * matrix[i, 1]) == 0 for i in (0, 1))
    det = sp.factor(matrix.extract((0, 2), (0, 1)).det())
    assert det.as_leading_term(Z) == -(Z**3) / 729
    leading = [
        [sp.factor(matrix[i, j]).as_leading_term(Z) for j in (0, 1)] for i in (0, 2)
    ]
    assert leading == [[-(Z**3) / 729, -Z / 9], [-(Z**2) / 81, -(Z**2) / 81]]
    return dict(
        upstream_polynomial=[int(sp.expand(p).coeff(Z, i)) for i in range(5)],
        added_station_determinant=str(det),
        remote_null_filter=[1, 9, -12, 9],
    )


def first_coefficients(matrix, length):
    """Series by rational long division, giving coefficients at local read n."""
    result = {}
    for i in range(matrix.rows):
        for j in range(matrix.cols):
            a, b = map(lambda v: sp.Poly(v, Z), sp.fraction(matrix[i, j]))
            numerator = [Q(v) for v in reversed(a.all_coeffs())]
            denominator = [Q(v) for v in reversed(b.all_coeffs())]
            values = []
            for n in range(length):
                value = numerator[n] if n < len(numerator) else Q(0)
                value -= sum(
                    c * values[n - k] for k, c in enumerate(denominator[1 : n + 1], 1)
                )
                values.append(value / denominator[0])
            result[i, j] = values
    return result


def decode(observed, coefficients):
    """Recover both signed current streams through the last available two-read lookahead."""
    inputs = []
    for t in range(len(observed) - 2):

        def clean(tap, n):
            past = sum(
                coefficients[tap, j][n - s] * uv[j]
                for s, uv in enumerate(inputs)
                for j in (0, 1)
            )
            return observed[n][tap] - past

        scatter = clean(0, t + 1) / coefficients[0, 1][1]
        launch = (clean(2, t + 2) - coefficients[2, 1][2] * scatter) / coefficients[
            2, 0
        ][2]
        inputs.append((launch, scatter))
    return inputs
