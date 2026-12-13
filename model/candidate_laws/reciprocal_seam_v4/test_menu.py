"""Control for confusing a protected five-level current with a larger menu.

Counterfactual instrument: store both addresses coherently with the link and
an exterior charge reference. Allow a common variable-angle port turn at
any tested count, compensated on that reference without leaving a record of the input.
Phases of held arms are removed in the same frame. Bare label turns between
different charges would violate the fixed boundary account of one Sector.
The tests grant this extra control. They do not infer it from free release.
"""

from itertools import combinations
from math import cos, hypot, pi, sin

import numpy as np
import pytest

from ..reciprocal_seam.particles.standard_model.gauge_mass_constraints import (
    port_service,
)
from .dynamics import Sector


def _step():
    """Code basis ordered by address, then label. Include both launch columns."""
    step = np.zeros((10, 10), complex)
    for k in range(5):
        cell = Sector(edges=((0, 1),), labels={0: k + 1, 1: 0}, flux=(0,))
        order = [cell.words.index(w) for w in ((k + 1, 0), (0, k + 1))]
        for j, col in enumerate(order):
            step[[k, k + 5], k + 5 * j] = cell.evolve(1, np.eye(2)[col])[order]
    np.testing.assert_allclose(step.conj().T @ step, np.eye(10), atol=1e-13, rtol=0)
    return step


def _rank(rows):
    x = np.asarray(rows).reshape(len(rows), -1)
    s = np.linalg.svd(np.c_[x.real, x.imag], compute_uv=False)
    assert not np.any((1e-10 < s) & (s < 1e-4))
    return int(sum(s >= 1e-4))


def test_common_pulses_on_the_joint_reader():
    """At a fixed final wait, pull each insertion back to the input frame.

    The adjoints only express tangent vectors in one frame. They require no
    inverse release. The commutators test Lie closure. Its upper bound
    is 24 because these traceless generators and all their brackets are
    common on colour (3² parameters) and arbitrary at most on weak labels
    with two addresses (4² parameters), subject to one trace constraint.
    """
    u = _step()
    ports = np.asarray([np.kron(np.eye(2), h) for h in port_service()])
    basis = []
    wait = np.eye(10)
    for direct, closed in ((12, 12), (14, 15), (16, 19), (18, 24)):
        basis.extend(wait.conj().T @ ports @ wait)
        assert _rank(basis) == direct
        brackets = [1j * (a @ b - b @ a) for a, b in combinations(basis, 2)]
        assert _rank(basis + brackets) == closed
        wait = u @ wait

    # The colour action is common to both addresses. Weak X and Y gain
    # a non-scalar address factor K, giving two extra slopes at age one.
    def block(k):
        return u[np.ix_([k, k + 5], [k, k + 5])]

    k = block(3).conj().T @ block(4)
    g, d = pi / 4, 9 / 216
    w = hypot(g, d)
    assert (np.exp(1j * d) * k[1, 0]).real == pytest.approx(
        sin(g) * d * sin(w) / w, abs=1e-12
    )
    assert abs(k[1, 0]) > 0.026
    np.testing.assert_allclose(block(0), block(1), atol=1e-13, rtol=0)


def test_early_or_late_turn_all_arrivals():
    """Compare a common weak flip before or after two waits on fresh copies."""
    wait = np.linalg.matrix_power(_step(), 2)

    def probabilities(a, b):
        gate = np.eye(5, dtype=complex)
        gate[a, a] = gate[b, b] = cos(pi / 2)
        gate[a, b] = gate[b, a] = 1j * sin(pi / 2)
        pulse = np.kron(np.eye(2), gate)
        # Start in label a at the first holder. Count all arrivals at B.
        return [sum(abs(v[5:, a]) ** 2) for v in (wait @ pulse, pulse @ wait)]

    early, late = probabilities(3, 4)
    assert early == pytest.approx(0.9971885560484741, abs=1e-12)
    assert late == pytest.approx(1, abs=1e-12)
    assert late - early > 0.0028
    red, green = probabilities(0, 1)
    assert red == pytest.approx(0.9999652538289624, abs=1e-12)
    assert red == pytest.approx(green, abs=1e-12)
