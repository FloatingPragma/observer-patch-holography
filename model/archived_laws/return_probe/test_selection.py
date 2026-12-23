"""Cross-check all frequencies, mixture constraints, and the repair cost."""

from itertools import product

from flint import ctx
import numpy as np

from ..return_vote.frames import opposite, ports
from . import memory, selection, sequential


def test_independent_tables_and_cost():
    old, live, reset = selection.tables()
    directions = sequential.chart()

    def ordinary(a, b):
        return (1 + directions @ a) * (1 + directions @ b) / (4 * (3 + a @ b))

    with ctx.workprec(256):
        for k, (i, j) in enumerate(product(ports, repeat=2)):
            u, v = directions[i], directions[j]
            np.testing.assert_allclose(ordinary(u, v), old[k], atol=1e-14)
            a, b = np.array(memory.repair((i, 1), (j, 1), True), dtype=float)
            label = 2 * (1 + u[1] * v[1]) / (3 + u @ v)
            ref = np.eye(3)[1]
            np.testing.assert_allclose(label * ordinary(a, b), live[k, 0], atol=1e-14)
            np.testing.assert_allclose(
                (1 - label) * ordinary(ref, -ref), live[k, 1], atol=1e-14
            )
            expected = (
                ordinary(ref, ref) * (1 + u[1]) * (1 + v[1])
                + ordinary(-ref, -ref) * (1 - u[1]) * (1 - v[1])
            ) / (3 + u @ v)
            np.testing.assert_allclose(expected, reset[k, 0], atol=1e-14)
    # The metric maps all pure inputs to equal radius about the uniform table.
    even = (old + old[:, opposite]) / 2 - 1 / 12
    odd = (old - old[:, opposite]) / 2
    radius = 96 * np.mean(odd**2 + 5 * even**2, axis=1)
    np.testing.assert_allclose(radius, 2 / 3, atol=1e-14, rtol=0)
    assert np.ptp(np.mean(odd**2 + even**2, axis=1)) > 0.001
    assert selection.mixture_test() > 0.001
