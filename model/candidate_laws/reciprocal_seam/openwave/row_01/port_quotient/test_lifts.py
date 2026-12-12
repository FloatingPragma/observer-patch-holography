"""Check the twists independently against the frame, menu and quotient."""

from fractions import Fraction as F

import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_01.port_quotient import (
    lifts as l,
)
from model.experiments.joined_seam.current_epoch import oriented_cell_frames


def test_declared_weighting_on_both_lifts():
    """Compute the actual twelve-port sums without using the predicted weights."""
    colour, weak = oriented_cell_frames()
    pauli = [
        sp.Matrix([[0, 1], [1, 0]]),
        sp.Matrix([[0, -sp.I], [sp.I, 0]]),
        sp.diag(1, -1),
    ]
    total = [sp.zeros(5), sp.zeros(5)]
    for j in range(12):
        n, w = (
            frame[:, j] / sp.sqrt(frame[:, j].dot(frame[:, j]))
            for frame in (colour, weak)
        )
        x, y, z = n
        cross = sp.Matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        p = (sp.eye(3) - n * n.T - sp.I * cross) / 2
        q = (
            sp.eye(2) + sum((a * b for a, b in zip(w, pauli, strict=True)), sp.zeros(2))
        ) / 2
        weight = sp.Rational(1, 12) - w[2] / 4
        for m in (0, 1):
            r, s = l.twist(m)
            generator = sp.diag(p + r * sp.eye(3), -q - s * sp.eye(2))
            assert sp.simplify(sp.trace(generator)) == 0
            total[m] += weight * generator
    for m, matrix in enumerate(total):
        parent = sp.trace(matrix[3:, 3:]).simplify()
        assert parent == -(1 + 360 * m)
        c, u, v = l.twist(m).charge()
        assert (matrix / -parent - sp.diag(c, c, c, u, v)).applyfunc(
            sp.simplify
        ) == sp.zeros(5)


def test_full_pulses_and_changed_commands():
    zero = l.twist(0)
    for m in (-1, 0, 1, 2, 10**15):
        l.check(m)
        for t in (F(1, 12), F(-1, 12), F(1, 5), F(-1, 5)):
            assert l.twist(m).pulse(t) == zero.pulse(t)
    assert l.check(1) == (361, F(1, 3), F(-180, 361), F(-181, 361))
    # A trace-balanced twist that matches every double misses the singles.
    for t in (F(1, 12), F(1, 60)):
        wrong = l.Lift(20, 30).pulse(t)
        assert wrong[5:] == zero.pulse(t)[5:]
        assert wrong[3] - zero.pulse(t)[3] == F(1, 2)
    assert l.twist(1).pulse(F(1, 7)) != zero.pulse(F(1, 7))


def test_quotient_kernel_and_finite_ambiguity():
    for m in (12, 60):
        preserve = [k for k in range(m) if all((2 * k * j) % m == 0 for j in range(m))]
        assert preserve == [0, m // 2]
    for k in range(-181, 182):
        d = 2 * k + 1
        # On scalar B=zI, det(B)^k B=z^d I.
        roots = [F(j, abs(d)) for j in range(abs(d))]
        assert all((t * d) % 1 == 0 for t in roots)
        assert (len(roots) == 1) == (k in (-1, 0))
        shares = {F(k, d), F(k + 1, d)}
        assert (shares == {0, 1}) == (len(roots) == 1)
