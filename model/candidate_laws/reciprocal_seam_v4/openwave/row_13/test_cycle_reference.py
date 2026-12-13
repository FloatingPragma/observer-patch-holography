"""Independent 6 + 6 prices with either sign of the net switching work."""

import numpy as np

from . import continuous_split as isolated
from ..row_15 import count_energy as clock


def test_both_work_signs():
    # No restarted fragments. B and V are the total price and return of a
    # twenty-sweep block, with the fourth electric exposure left in place.
    eye = np.eye(120)
    floors = np.array([[1.7323, 1.7378], [1.7397, 1.7403], [1.7407, 1.7407]])
    for side in (0, 1):
        _, d, u = isolated.p.half(6, 6 * side, return_sweep=True)
        a = next(clock.visits(side == 0))
        assert clock.f.LAYERS[0] == (8, 4, 0)
        # Same word order, opposite first matching on the two sides.
        direct = clock.f.half(side == 0)[0]
        np.testing.assert_allclose(u.toarray(), direct, rtol=0, atol=2e-14)
        b = np.zeros_like(eye, dtype=complex)
        v = eye
        for _ in range(20):
            b += v.conj().T @ (d @ v)
            v = u @ v

        total = np.zeros_like(b)
        power = eye
        for n in range(20, 1221, 20):
            total += power.conj().T @ (b @ power)
            power = v @ power
            work = power.conj().T @ (a @ power) - a
            row = 0 if n == 20 else 2 if n == 1220 else 1
            for sign in (-1, 1):
                price = (total + sign * work) / n
                isolated.factor(price - floors[row, side] * eye)
        np.testing.assert_allclose(
            power, np.linalg.matrix_power(direct, 1220), rtol=0, atol=1e-10
        )
    # Operator allowance on each complete corrected side mean, including
    # the checked Cholesky residual. Side bounds add even on entangled inputs.
    assert np.all(
        floors.sum(axis=1) - 2 * isolated.ALLOWANCE > [3.4698, 3.4797, 3.4811]
    )
