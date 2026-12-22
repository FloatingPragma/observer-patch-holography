import math
from functools import reduce

import numpy as np

from . import measure


def test_physical_rotation_on_the_entire_five_ring_register():
    _, _, _, _, core, host, phase, _, _ = measure.align_source()
    turn = measure.instrument.geometry()[1]
    vectors = np.stack([reduce(np.kron, [core if k == j else host for k in range(5)]) for j in range(5)])
    physical = reduce(np.kron, [turn] * 5)
    for j, vector in enumerate(vectors):
        rotated = (physical @ vector).reshape((3,) * 5).transpose(4, 0, 1, 2, 3).ravel()
        np.testing.assert_allclose(rotated, phase * vectors[(j + 1) % 5], atol=1e-12)
        for sign in (1, -1):
            swapped = vector.reshape((3,) * 5).swapaxes(j, (j + 1) % 5).ravel()
            normalized = (vector + sign * swapped) / np.sqrt(2)
            np.testing.assert_allclose(normalized, measure.link(j, sign) @ vectors, atol=1e-12)


def test_gauge_independent_cycle_equal_to_all_signs_and_different_from_rigid_turn():
    phases = np.exp(1j * np.array([.2, -.6, 1.9, .21, -2.1]))
    for signs in measure.WORDS:
        rays = [measure.link(j, s) * phases[j] for j, s in enumerate(signs)]
        loop = np.prod([np.vdot(u, v) for u, v in zip(rays, rays[1:] + rays[:1], strict=True)])
        np.testing.assert_allclose(loop, math.prod(signs) / 32, atol=1e-12)
        np.testing.assert_allclose(loop, measure.cycle_read(signs, False), atol=1e-12)
        assert measure.cycle_read(signs, True) == 0
    _, _, _, _, _, _, phase, _, _ = measure.align_source()
    step = phase * np.roll(np.eye(5), 1, axis=0)
    np.testing.assert_allclose(np.linalg.matrix_power(step, 5), np.eye(5), atol=1e-12)
    np.testing.assert_allclose(np.linalg.matrix_power(np.exp(-1j * np.pi / 5) * step, 5), -np.eye(5), atol=1e-12)
