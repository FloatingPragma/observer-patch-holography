import cmath
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.ports.marker import (
    read as marker,
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.rates.bearing import (
    read as r,
)


def test_readings():
    assert r.run() == json.loads((r.HERE / "readings.json").read_bytes())


def test_marker():
    # A nonlinear phase reader need not give the phase of the mean.
    # A common unknown input distribution cancels for pure displacement.
    cloud = [(-14, 0.19), (2, 0.78), (33, 0.03)]

    def read(y, copy=False):
        bank = sum(w * marker.trigger(x + y, copy=copy) for x, w in cloud)
        return complex(bank[2] - bank[0], bank[1] - bank[3])

    assert (
        abs(
            cmath.phase(read(0) * cmath.exp(1j / 108)) * 54
            - sum(x * w for x, w in cloud)
        )
        > 1e-3
    )
    for x in (0.062, -0.054):
        assert abs(27 * cmath.phase(read(x) / read(-x)) - x) < 1e-12
        assert abs(read(x, True)) < 1e-13


def test_completions():
    p, C, A = r.port.pump.chart()
    fields, radii = r.response(p, C, A)
    boundary = np.nonzero(np.array(p["right"]) < 0)[0]
    h, _ = r.cover.load()
    M, n = r.cover.sample(h[30] + h[31])
    frame = np.array(r.axes(M, n), float)
    for k in (1, 3, 8, len(boundary)):
        R = np.array(C, float)
        K = R @ np.linalg.inv(np.array(A, float)) @ R.T
        for group in np.array_split(boundary, k):
            K[np.ix_(group, group)] += 6 / len(group)
        current = R[:, 8]
        rate = np.zeros(len(current))
        for _ in range(3):
            rate -= K @ current / 9
            current = current + rate
        angles = r.port.slots(p, current)
        assert all(
            abs(float(x) - t) <= float(d) + 1e-14
            for x, d, t in zip(fields, radii, angles, strict=True)
        )
        for j in (0, 3):
            a, b = angles[j : j + 2]
            eta = 1.86e-10
            for move in (np.eye(3), np.array([[1, 1, 0], [0, 1, 0], [1, 0, -2]])):
                u, v, w = frame @ move
                d = a * u + b * v
                signed = np.linalg.det([d, d + eta * u, w]) / np.linalg.det([u, v, w])
                assert abs(signed + eta * b) < 1e-17


def test_coherent_marker():
    """Occupied-order phase factors with noncommuting fluctuations.
    An altered final phase tests the need for the zero local response.
    """
    X = np.array([[0, 1], [1, 0]], complex)
    Y = np.array([[0, -1j], [1j, 0]])
    Z = np.diag([1, -1])
    eye = np.eye(2)

    def turn(generator, angle):
        return eye * np.cos(angle) + 1j * generator * np.sin(angle)

    def compare(sign, changed):
        # Two stock orders, two fluctuating field components.
        psi = np.array([[0.6, 0.8j], [0, 0]], complex)
        for n, G in enumerate([X, Y, X if changed else Z]):
            psi = turn(X, np.pi / 12) @ psi
            psi[1] = turn(G, 0.31 + n / 11) @ psi[1]
            if n == 1:
                psi[1] *= np.exp(0.23j * sign)
        return np.exp(1j * 0.05 * sign / 54) * sum(
            np.vdot(v, turn(Z, 0.28) @ v) for v in psi
        )

    def decode(changed):
        return 27 * cmath.phase(compare(1, changed) / compare(-1, changed))

    assert abs(decode(False) - 0.05) < 1e-13
    assert abs(decode(True) - 0.05) > 1e-3
