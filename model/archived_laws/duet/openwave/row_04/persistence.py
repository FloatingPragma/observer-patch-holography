"""Finite check of the late load-answer bound in README.md, without trajectory sampling."""

from fractions import Fraction as F
from math import exp, pi

import numpy as np

from ... import candidate as duet


def gap_check(laplacian):
    """Exact elimination of L + 11ᵀ/20 − (3/4)I. Positive pivots certify the gap."""
    size = len(laplacian)
    matrix = [
        [F(int(x)) + F(1, size) - (F(3, 4) if i == j else 0) for j, x in enumerate(row)]
        for i, row in enumerate(laplacian)
    ]
    pivots = []
    for i, row in enumerate(matrix):
        pivot = row[i]
        assert pivot > 0
        pivots.append(pivot)
        for target in matrix[i + 1 :]:
            factor = target[i] / pivot
            for j in range(i + 1, size):
                target[j] -= factor * row[j]
    return min(pivots)


def motion_check(laplacian, edges, p, q):
    """Certify the three consecutive edge answers, without any price labels."""
    theta = F(9, 10) * F(3, 4) / 13
    contraction = 1 / (1 + theta)
    # The nonconstant eigenvalues of K-K² are t/(1+t)² for theta < t <= 6/13.
    uniform = theta / (10 * (1 + theta) ** 2)
    error = F(3, 8) * contraction**128
    bound = F(29, 1000) ** 2 * (uniform - error)
    assert bound > F(3, 10**6)

    # A changed transfer pays the first half into inactive storage. The load
    # meter is unchanged. Before each next edge question survival costs s.
    survival_upper = 1 / (1 + 3 * F(9, 10) / 13)
    assert survival_upper**128 < F(1, 10**10)

    # Independent numerical comparison, all 30 edges and all 20 starts.
    eye = np.eye(len(laplacian))
    kernel = np.linalg.inv(eye + (p * q / 13) * laplacian)
    arrivals = np.linalg.matrix_power(kernel, 129)
    survival = 1 / (1 + 3 * p * q / 13)
    for i, j in edges:
        mean = (p - q) * (eye[i] - eye[j])
        contrast = arrivals @ (mean * ((kernel - kernel @ kernel) @ mean))
        assert np.min(contrast) > float(bound)
        frozen = np.full(len(eye), p - q)
        np.testing.assert_allclose((kernel - kernel @ kernel) @ frozen, 0, atol=1e-12)
        stopped = survival**129 * mean**2 * (survival - survival**2)
        assert np.max(stopped) < 1e-10
    return dict(
        skipped_edge_questions=128,
        contraction_upper=str(contraction),
        contrast_lower="3/1000000",
        fixed_bias_contrast=0,
        first_payment_to_inactive_store_upper="1/10000000000",
    )


def verify():
    if not __debug__:
        raise RuntimeError("The certificate requires Python assertions")
    mesh, divergence, cycles = duet.graph()
    laplacian = divergence @ divergence.T
    assert (mesh.n, len(mesh.pair), mesh.corners) == (20, 30, 12)
    assert np.all(laplacian.diagonal() == 3) and np.all(laplacian.sum(axis=1) == 0)
    assert np.all(np.isin(laplacian, [-1, 0, 3]))
    assert duet.MINIMUM2 == 6 and duet.BETA == 1 / 16
    assert duet.OFFER_WEIGHTS == (0.65, 0.25, 0.10)
    minimum_pivot = gap_check(laplacian)

    # Check the active doublet, including every port and both signs of its turn.
    for port in range(12):
        for angle in (-pi / 6, pi / 6):
            turn = duet.pulse(port, angle)
            np.testing.assert_allclose(turn[:3, 3:], 0, atol=1e-12)
            np.testing.assert_allclose(turn.conj().T @ turn, np.eye(5), atol=1e-12, rtol=0)
    law = duet.ExponentialRepair(np.ones(mesh.n, int), mesh, divergence, cycles)
    rates = []
    for half_units in (6, 7):
        law.reserve2[0] = half_units
        law.energy2 = law.total()
        rates_by_level, (ready, wait) = law.readiness_amplitudes(law.store_levels(0))
        np.testing.assert_allclose(abs(ready) ** 2 + abs(wait) ** 2, 1, atol=1e-12, rtol=0)
        rate = exp(-(half_units / 2 - duet.GAMMA) / 16)
        np.testing.assert_allclose(rates_by_level[3:], rate, atol=1e-12, rtol=0)
        rates.append(rate)

    # exp(-x) > 1-x, and 1-exp(-x) > x-x²/2 at x=1/32.
    x = F(1, 32)
    assert (1 - x) ** 3 > F(9, 10)
    assert (1 - x) * (x - x * x / 2) > F(29, 1000)
    contraction = 1 / (1 + F(9, 10) * F(3, 4) / 39)
    floor = F(1, 20) - contraction**256
    assert floor * F(29, 1000) > F(1, 1000)

    # Numerical cross-check for every starting home and receiver. The rational
    # inequalities above, rather than this calculation, certify the bound.
    p, q = rates
    kernel = np.linalg.inv(np.eye(mesh.n) + (p * q / 39) * laplacian)
    np.testing.assert_allclose(kernel.sum(axis=1), 1, rtol=0, atol=1e-12)
    assert np.all(kernel > 0)
    minimum = np.linalg.matrix_power(kernel, 256).min()
    assert minimum > float(floor)
    # The control ignores the surplus only when answering a load question.
    # It keeps exactly the same transfer law, so the arrival kernel is shared.
    blind_rates = np.full(mesh.n, p)
    np.testing.assert_allclose(kernel @ blind_rates, p, rtol=0, atol=1e-12)
    return {
        "minimum_pivot": str(minimum_pivot),
        "contraction_upper": str(contraction),
        "subsequent_load_questions": 256,
        "ready_probability_gap_lower": "1/1000",
        "price_blind_gap": 0,
        "motion": motion_check(laplacian, mesh.pair, p, q),
    }


if __name__ == "__main__":
    print(verify())
