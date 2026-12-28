"""Exact weak actions on two coupled triplets and their installed port realization."""

from pathlib import Path
import runpy

import numpy as np
from sympy import I, Matrix, Rational, diag, eye, kronecker_product, sqrt, trace, zeros


def spin_one():
    up = sqrt(2) * Matrix([[0, 1, 0], [0, 0, 1], [0, 0, 0]])
    return ((up + up.H) / 2, (up - up.H) / (2 * I), diag(1, 0, -1))


def check_installed():
    """Build the triplet basis by lowering the actual highest weight twice."""
    installed = runpy.run_path(str(Path(__file__).with_name("installed.py")))
    up, z, triplet = installed["installed_ladder"]()
    vals, vecs = np.linalg.eigh(z)
    top = vecs[:, -1]
    assert abs(vals[-1] - 1) < 1e-12
    middle = up.conj().T @ top / np.sqrt(2)
    bottom = up.conj().T @ middle / np.sqrt(2)
    basis = np.column_stack((top, middle, bottom))
    test = installed["check"]
    test(basis @ basis.conj().T, triplet)
    for command, canonical in zip(
        ((up + up.conj().T) / 2, (up - up.conj().T) / (2j), z), spin_one(), strict=True
    ):
        test(command @ basis, basis @ np.array(canonical, dtype=complex))
    ports = installed["ports"]
    turns = {tuple(ports.PORTS)}
    generators = []
    for ring in ports.RINGS:
        turn = list(ports.PORTS)
        for a, b in zip(ring, ring[1:] + ring[:1]):
            turn[a] = b
            turn[ports.OPPOSITE[a]] = ports.OPPOSITE[b]
        generators.append(turn)
    for _ in range(3):
        turns |= {tuple(g[i] for i in t) for t in turns for g in generators}
    assert len(turns) == 60
    traces = []
    for t in turns:
        permutation = np.eye(13)[:, [*t, 12]]
        rotated = permutation @ basis
        action = basis.conj().T @ rotated
        test(rotated, basis @ action)
        test(np.linalg.det(action), 1)
        traces.append(np.trace(action))
    phi = (1 + np.sqrt(5)) / 2
    expected = [-1] * 15 + [1 - phi] * 12 + [0] * 20 + [phi] * 12 + [3]
    test(np.sort(np.real(traces)), np.sort(expected))
    test(np.imag(traces), 0)


def check_pair():
    one = [kronecker_product(x, eye(3)) for x in spin_one()]
    two = [kronecker_product(eye(3), x) for x in spin_one()]
    product = sum((a * b for a, b in zip(one, two, strict=True)), zeros(9))
    # J1.J2 has eigenvalues -2, -1, +1 at total weak isospin 0, 1, 2.
    projector = eye(9) - (product + 2 * eye(9)) * (product + eye(9)) / 6
    assert projector**2 == projector == projector.H and trace(projector) == 4
    total = [projector * (a + b) * projector for a, b in zip(one, two, strict=True)]
    diff = [
        sqrt(6) / 4 * projector * (a - b) * projector
        for a, b in zip(one, two, strict=True)
    ]
    factors = [
        [(t + sign * d) / 2 for t, d in zip(total, diff, strict=True)]
        for sign in (1, -1)
    ]
    for which, factor in enumerate(factors):
        for axis, x in enumerate(factor):
            y, z = factor[(axis + 1) % 3], factor[(axis + 2) % 3]
            assert (x * y - y * x - I * z).expand() == zeros(9)
            assert (x * x - projector / 4).expand() == zeros(9)
            assert all(
                (x * other - other * x).expand() == zeros(9)
                for other in factors[1 - which]
            )
        raising = factor[0] + I * factor[1]
        assert (raising**2).expand() == zeros(9)
        assert trace(raising.H * raising).expand() == 2

    basis = eye(9)
    plus_zero, zero_plus = basis[:, 1], basis[:, 3]
    plus_minus, minus_plus = basis[:, 2], basis[:, 6]
    coherent = (plus_zero - zero_plus) / sqrt(2)
    symmetric = (plus_zero + zero_plus) / sqrt(2)
    cases = [
        (basis[:, 0], 0),
        (plus_zero, Rational(1, 2)),
        (plus_minus, Rational(5, 6)),
        (coherent, 1),
        (symmetric, 0),
    ]
    for state, expected in cases:
        assert (state.H * projector * state)[0] == expected

    # Changing only the visit order can also leave an exterior order witness.
    # Tracing out a perfectly distinguishing witness makes both superpositions
    # the same classical mixture and predicts 1/2 in both filter settings.
    incoherent = (plus_zero * plus_zero.H + zero_plus * zero_plus.H) / 2
    assert trace(projector * incoherent) == Rational(1, 2)

    # From the product highest/lowest preparation the retained probability has
    # contributions from both the singlet and the m=0 triplet.
    singlet = (plus_minus - basis[:, 4] + minus_plus) / sqrt(3)
    triplet_zero = (plus_minus - minus_plus) / sqrt(2)
    assert (triplet_zero.H * (one[2] - two[2]) * singlet)[0] == 2 * sqrt(6) / 3
    assert (triplet_zero.H * diff[2] * singlet)[0] == 1

    scalar = singlet * singlet.H
    sectors = (scalar, projector - scalar, eye(9) - projector)
    response = Matrix(
        [
            [(v.H * sector * v)[0] for sector in sectors]
            for v in (basis[:, 0], plus_zero, plus_minus)
        ]
    )
    assert response.inv() == Matrix([[1, -3, 3], [-1, 2, 0], [1, 0, 0]])
    # Adding tr(P)=4 to tr(QE) - tr(PE) bounds the full effect error.
    assert Matrix([[-1, -3, 5]]) * response.inv() == Matrix([[7, -3, -3]])

    # The four surviving projections of these product states form a connected
    # pure-state test for retaining coherences. No entangled input is needed.
    plus_x = Matrix([1, sqrt(2), 1]) / 2
    minus_x = Matrix([1, -sqrt(2), 1]) / 2
    frame = [
        projector * v
        for v in (
            plus_zero,
            basis[:, 5],
            plus_minus,
            kronecker_product(plus_x, minus_x),
        )
    ]
    assert Matrix.hstack(*frame).rank() == 4
    for ket in frame[:3]:
        assert (ket.H * frame[3])[0] != 0
    raw_difference = one[2] - two[2]
    assert raw_difference * coherent == symmetric
    assert raw_difference * symmetric == coherent
    assert diff[2] * coherent == zeros(9, 1)


def rotation_classes():
    """Orthogonality of the three diagonal sectors on just the proper cell turns."""
    phi = (1 + sqrt(5)) / 2
    table = []
    for t in (3, -1, 0, phi, 1 - phi):
        # 3 x 3 = scalar + antisymmetric vector + symmetric traceless tensor.
        table.append([1, t, t**2 - t - 1])
    chars = Matrix(table)
    assert (chars.T * diag(1, 15, 20, 12, 12) * chars).applyfunc(
        lambda x: x.expand()
    ) == 60 * eye(3)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check_installed()
    check_pair()
    rotation_classes()
    print(
        "Two measured triplet inputs would need a coherent 4-dimensional retained sector."
    )
    print("Acceptance for ++, +0, +-, antisymmetric and symmetric: 0, 1/2, 5/6, 1, 0.")
    print("The two addressed weak actions commute and each has squared generators P/4.")
