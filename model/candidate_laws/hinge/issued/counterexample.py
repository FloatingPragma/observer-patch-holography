"""A response with the same 24 recorded codes and turns, but a nonclosing bracket."""

from fractions import Fraction

import numpy as np
from scipy.linalg import expm

from .actuator import calibration, meter, motor, mount


def compare(margin):
    # The rows and skew matrices below are six times the perturbation generators.
    identity = np.eye(12, dtype=np.int64)
    w = 6 * (identity + identity[list(motor.opposite)]) - 1
    k = np.zeros_like(motor.A0)
    k[:, 12, :12] = w
    k[:, :12, 12] = -w
    assert not k.sum(axis=0).any()
    assert np.array_equal(k[list(motor.opposite)], k)
    assert np.all(np.sum(w**2, axis=1) == 60)
    for frame in motor.turns:
        assert np.array_equal(w[np.ix_(frame, frame)], w)
    u = np.array([1] * 12 + [0], dtype=np.int64)
    z = motor.A0.sum(axis=0)
    assert not motor.A1.sum(axis=0).any()
    for a in (motor.A0, motor.A1, k):
        assert not ((a @ u)[:, :12]).any()
        bracket = (z @ a - a @ z) @ u
        expected = 144 * np.column_stack([w, np.zeros(12, dtype=np.int64)])
        assert np.array_equal(bracket, expected if a is k else np.zeros_like(bracket))
    eps = Fraction(1, 65536)
    shift = 2 * motor.gain * Fraction(13, 1000) * Fraction(13, 10) * eps
    assert motor.P - motor.phi < 0.013 and shift < Fraction(str(margin))
    other = motor.D + float(eps) * k / 6
    for word, (i, s) in calibration().items():
        x = expm((motor.P - motor.phi) * s * other[i]) @ mount()
        assert meter(x) == word
    # An additional numerical comparison on the two actuators only.
    responses = []
    for d in (motor.D, other):
        row = []
        for sign in (1, -1):
            g = np.einsum("i,ijk->jk", sign * w[0] / 6, d)
            row.append(meter(expm(16 * g) @ mount())[0])
        responses.append(row)
    assert responses == [[0, 0], [-1, 1]]
    return dict(
        epsilon=str(eps),
        displacement_bound=float(shift),
        additional_hold=16,
        fold=responses[0],
        perturbed=responses[1],
    )
