"""Read all 25 settings and verify the supporting operators exactly."""

import json
import numpy as np

from . import end_dark as m
from .history_check import compare
from .test_contact_clock import native


def project(v):
    # v has norm sqrt(2), retaining dyadic coordinates.
    return np.outer(v, v.conj()) / 2


def proof():
    u, v, w, y = np.diff(m.E, axis=0)
    U, V, W, Y = map(project, (u, v, w, y))
    t, r = m.E - (1 + 1j) * U, m.E - (1 + 1j) * W
    a = t @ r
    x, h, z = t.conj().T @ v, r.conj().T @ v, a.conj().T @ y
    X, H, Z = map(project, (x, h, z))
    effects = np.array(
        [
            [12 * W, 84 * W + 36 * U, 204 * W + 156 * U],
            [24 * X, 168 * X + 72 * Z, 408 * X + 312 * Z + 60 * U],
            [24 * H, 168 * H + 72 * Y, 408 * H + 312 * Y + 60 * U],
        ]
    )
    return a, effects, (u, y, z)


def test_tomography_and_native_clock():
    data = json.loads(m.OUT.read_bytes())
    compare(
        m.read(),
        data,
        ("blank", "hit", "moments", "mirror", "centre", *data["calibration"]),
    )
    a, effects, _ = proof()
    unit = data["unit"]
    blank = np.array(data["blank"]) / unit

    def observed(label):
        hits = np.array(data["calibration"][label]) / unit
        return m.moments(4 * (hits - blank) * np.array([-1, -1, 1, -1, 1, -1, -1, 1]))

    mat = np.zeros_like(effects)
    for j in range(5):
        mat[:, :, j, j] = observed(str(j))
    for i, j in m.combinations(range(5), 2):
        diag = (mat[:, :, i, i] + mat[:, :, j, j]) / 2
        mat[:, :, i, j] = (
            observed(f"{i}r{j}") - diag - 1j * (observed(f"{i}i{j}") - diag)
        )
        mat[:, :, j, i] = mat[:, :, i, j].conj()
    assert abs(mat - effects).max() < 1e-6
    left, right = m.marker(native())
    for k, g in enumerate([left, right]):
        target = a if k == 0 else a[::-1, ::-1]
        factor = g[4 - k * 4, 4 - k * 4]
        assert abs(abs(factor) - 1) < 1e-12
        assert abs(g - factor * target).max() < 1e-12
    for rho in m.stationary(a):
        assert (
            abs(rho - right @ left @ rho @ left.conj().T @ right.conj().T).max() < 1e-12
        )
    trials = data["stationary"]
    for k in trials:
        assert trials[k]["moments"] == trials[k]["mirror"]
    assert np.array_equal(
        np.array(trials["plus"]["moments"]) - trials["minus"]["moments"],
        unit * np.tile([12, 84, 204], (3, 1)) // 5,
    )


def test_support_and_signed_launch():
    a, effects, (u, y, z) = proof()
    J = a[::-1]
    M = J @ J @ J
    # 40D, 100 times the difference of the two launches.
    diff = 20 * (M - M.conj().T) / 1j - 4 * np.ones((5, 5))
    assert not (diff @ np.ones(5) + 20).any()
    assert not (diff @ J - J @ diff).any()
    assert diff.trace() == 0
    assert np.allclose(
        100 * (m.stationary(a)[0] - m.stationary(a)[1]), diff, rtol=0, atol=1e-13
    )
    U = project(u)
    assert not (U @ diff @ U).any()
    assert np.array_equal(
        5 * effects[:, 0] - 8 * effects[:, 1] + 3 * effects[:, 2],
        180 * U + 360 * np.array([0 * U, project(z), project(y)]),
    )
    for row, h, dark, phase, other in (
        (1, z, a.conj().T @ m.E[0], -1, 1),
        (2, y, m.E[0], 1j, 1j),
    ):
        P = project(h)
        assert not (U @ P).any() and not (P @ diff @ P).any()
        assert u.conj() @ diff @ h == 20 * other
        assert not (effects[row, 1] @ dark).any() and not (P @ dark).any()
        assert abs(u.conj() @ dark) == 1
        control = project(m.E[0] + phase * m.E[4]) - project(m.E[0] - phase * m.E[4])
        assert not ((P + U) @ (diff - 20 * control) @ (P + U)).any()
        # Coherent positive subdivision distinguishing the two remote ends.
        R = 90 * project(u + other.conjugate() * h)
        assert np.trace(R @ diff) == 1800 and np.trace(R @ control) == 90
        assert np.array_equal(
            180 * U + 360 * P - R, 90 * project(u - other.conjugate() * h) + 180 * P
        )
    for row in effects:
        assert np.array_equal(np.trace(row @ diff, axis1=1, axis2=2), [240, 1680, 4080])


def test_no_earlier_end_interference():
    data = json.loads(m.OUT.read_bytes())
    unit = data["unit"]
    controls = data["controls"]
    assert (
        controls["sharp"]["moments"][2][1] == 0
        and controls["inverse"]["moments"][1][1] == 0
    )
    for name, phase in (("quarter", 1j), ("half", -1)):
        plus, minus = controls[name]
        assert plus["hit"] == minus["hit"] and plus["moments"] == minus["moments"]
        assert plus["centre"] == [0, unit // 8, unit // 16]
        assert minus["centre"] == [0, unit // 8, 5 * unit // 16]
        a, b = m.marker(native())
        q = m.E[0] + phase * m.E[4]
        p = m.E[0] - phase * m.E[4]
        for j, g in enumerate([a, b, a]):
            q, p = g @ q, g @ p
            np.testing.assert_allclose(
                abs(q[2]) ** 2 / 2, plus["centre"][j] / unit, atol=1e-12, rtol=0
            )
            np.testing.assert_allclose(
                abs(p[2]) ** 2 / 2, minus["centre"][j] / unit, atol=1e-12, rtol=0
            )


def test_positive_smooth_realization_of_outer_phase_control():
    a, effects, (u, y, z) = proof()
    U = project(u)
    # K(R,s)=(R²−s)+. Unit bumps symmetric in s=x², width <.01.
    t0 = effects[0, 0] / 12
    for j in (1, 2, 3):
        assert np.array_equal(
            24 * ((j * j - 0.5) * t0 + max(0, j * j - 2.5) * U), effects[0, j - 1]
        )
    total_trace = 48 * (t0 + U)
    for row, b, c in ((1, z, 1), (2, y, -1j)):
        B = project(b)
        first = effects[row, 0] / 24
        left = 30 * project(u + c * b)
        right = 30 * project(u - c * b) + 36 * B
        assert np.array_equal(left + right, 60 * U + 96 * B)
        for j in (1, 2, 3):
            # Scale by 20 to keep all entries dyadic.
            contribution = (
                960 * (j * j - 0.5) * first
                + 576 * max(0, j * j - 1.5) * B
                + 5 * max(0, j * j - 5) * left
                + 10 * max(0, j * j - 7) * right
            )
            assert np.array_equal(contribution, 20 * effects[row, j - 1])
        # 20 times integral of x²N dx, with 200 times each stationary launch.
        total20 = 1920 * first + 1152 * B + 10 * left + 20 * right
        j3 = np.linalg.matrix_power(a[::-1], 3)
        d40 = 20 * (j3 - j3.conj().T) / 1j - 4 * np.ones((5, 5))
        for sign, mass in ((1, 4161), (-1, 3351)):
            scaled = 40 * m.E + sign * d40
            assert np.trace((20 * total_trace + total20) @ scaled) == 80 * mass
