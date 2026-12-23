"""Audit the geometric repair independently against the successive matrix forecasts."""

from itertools import product

from flint import ctx
import numpy as np

from ..return_vote.frames import turns, ports
from . import memory, sequential


def test_native_reversals():
    directions = sequential.chart()
    for axis in (0, 1):
        rotation = -np.eye(3)
        rotation[axis, axis] = 1
        permutation = tuple(np.argmax((directions @ rotation) @ directions.T, axis=1))
        assert permutation in turns
        np.testing.assert_array_equal(
            directions @ rotation, directions[list(permutation)]
        )


def responses(a, b, axis):
    x, y, z = a[axis], b[axis], a @ b
    return np.array([(1 + x) * (1 + y), (1 - x) * (1 - y), 1 + z - 2 * x * y]) / (3 + z)


def test_combined_reading():
    predictions = sequential.matrices()
    directions = sequential.chart()
    fixed = 0
    with ctx.workprec(256):
        for i, j in product(ports, repeat=2):
            u, v = directions[i], directions[j]
            a, b = np.array(memory.repair((i, 1), (j, 1), True), dtype=float)
            np.testing.assert_allclose([a @ a, b @ b], [1, 1], atol=1e-14)
            if np.array_equal(u * [-1, 1, -1], v):
                fixed += 1
                assert (
                    min(
                        np.linalg.norm(u - a) + np.linalg.norm(v - b),
                        np.linalg.norm(v - a) + np.linalg.norm(u - b),
                    )
                    < 1e-14
                )
            p, q, z = responses(u, v, 1)
            for name in memory.ARMS[1:]:
                axis = int(name.startswith("repeat"))
                ref = np.eye(3)[1]
                inside = (p + q) * responses(a, b, axis)
                if name.endswith("reset"):
                    inside = p * responses(ref, ref, axis) + q * responses(
                        -ref, -ref, axis
                    )
                expected = np.stack([inside, z * responses(ref, -ref, axis)])
                np.testing.assert_allclose(
                    expected, predictions[name][i, j], rtol=0, atol=1e-14
                )
    assert fixed == 12


def test_second_word_changes_the_question():
    from . import panel
    from ..return_vote import law, run

    mesh, desk = law.issue(next(run.screens()))
    for arm in memory.ARMS[1:]:
        data = panel.settled(mesh, desk, 23124003, arm)
        assert len(data[0]) == 60
