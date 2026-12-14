"""All colour snapshots, exact radial moments and a separating fourth radius."""

from fractions import Fraction as F
import json

import numpy as np

from . import shell_signs
from .test_stress_balance import chain

CENTRES = (F(1, 2), F(3, 2), F(2), F(5), F(7))
SHIFT = (0, F(2, 5), -F(1, 2), F(3, 20), -F(1, 20))


def cells(x, f, h, v):
    tail = 30 * h - F(21, 2) * f
    base = [12 * x, F(18, 5) * f, F(9, 2) * f, tail / 8, tail / 4]
    return tuple(a + b * v for a, b in zip(base, SHIFT, strict=True))


def moment(mass, r2):
    return sum(a * max(0, r2 - s) for a, s in zip(mass, CENTRES, strict=True))


def test_control_cone():
    # A and B separately, including all coherences, using dyadic operators.
    turns = list(chain(5, 3))
    eye = np.eye(243)
    words = np.arange(243).reshape((3,) * 5)
    p = [(eye - eye[words.swapaxes(j, j + 1).ravel()]) / 2 for j in range(4)]
    for k, (gate, (q, _, _, force, _)) in enumerate(turns):
        next_q = turns[1 - k][1][0]
        energy = (q + gate.conj().T @ next_q @ gate) / 2
        pressure = (force[:-1] + force[1:]) / 2
        u, idle, v, last = p[:: 1 - 2 * k]
        a, b = [eye - (1 + 1j) * op for op in (u, v)]
        common = a.conj().T @ idle @ a + b.conj().T @ idle @ b
        c = last + b.conj().T @ last @ b
        g = 4 * c - v
        assert np.array_equal(g, g.conj().T) and np.array_equal(g @ g, 7 * g)
        assert np.array_equal(2 * v, energy[2] - pressure[2])
        for profile, expected in [
            (energy, [common + v, u + c, 2 * u + c]),
            (energy + pressure, [2 * common, 2 * c, 2 * u + 2 * c]),
        ]:
            x = profile[2]
            f = profile[1] + profile[3] - x
            h = profile[0] + profile[4]
            assert np.array_equal([x, f, h], expected)


def test_moments_and_total():
    # Test the linear map on a basis and all extreme rays of the larger cone.
    for basis in np.eye(4, dtype=int).tolist():
        x, f, h, v = map(F, basis)
        profile = cells(x, f, h, v)
        assert [moment(profile, k * k) for k in (1, 2, 3)] == [
            6 * x,
            42 * x + 18 * f,
            102 * x + 48 * f + 30 * h,
        ]
        assert sum(profile) == sum(cells(x, f, h, 0))
    for x, f, h, v in [(1, 0, 0, 0), (0, 0, 1, 0), (0, 1, 1, 0), (0, 1, 1, 4)]:
        assert min(cells(*map(F, (x, f, h, v)))) >= 0


def test_contrast_and_clock():
    data = json.loads(shell_signs.OUT.read_bytes())

    def contrast(name):
        return (
            sum(
                (
                    np.array(data["trials"][key][name]).mean(axis=0) * sign
                    for key, sign in [("psi", 1), ("reference", -1)]
                )
            )
            / data["unit"]
        )

    np.testing.assert_allclose(
        contrast("energy"), np.array([0, 1, 2, 1, 0]) / 3, atol=1e-10, rtol=0
    )
    assert abs(contrast("pressure")).max() <= 1 / data["unit"]
    v = F(1, 3)
    a, b = [cells(F(2, 3), 0, 0, h) for h in (0, v)]
    assert a[1:] == (0,) * 4 and b[2] < 0 and b[4] < 0
    assert moment(b, F(7, 4)) - moment(a, F(7, 4)) == F(1, 30)
    # Lower and upper bounds on 1/sqrt(s) at the extremes of both bumps.
    assert F(8137, 10000) ** 2 * F(151, 100) < 1
    assert F(7089, 10000) ** 2 * F(199, 100) > 1
    assert v * (F(4, 5) * F(8137, 10000) - F(7089, 10000) + F(1, 10)) > F(14, 1000)
    assert F(8193, 10000) ** 2 * F(149, 100) > 1
    assert F(7053, 10000) ** 2 * F(201, 100) < 1
    assert v * (F(4, 5) * F(8193, 10000) - F(7053, 10000)) < -F(16, 1000)
