"""Direct four-alternative oscillator replay and independent direction controls."""

from fractions import Fraction as Q
import json

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.rates import (
    read as r,
)


def test_receipt():
    assert r.run() == json.loads((r.HERE / "readings.json").read_bytes())


def test_direction_and_erasure():
    with pytest.raises(ValueError):
        r.angle([0.5, 0.5])
    p, _, _ = r.s.bridge.direction.prepare()
    C = r.s.bridge.paths.r.incidence(p)
    # These launchers are distinguishable. The receiver projects out their sum.
    responses = []
    for j in (0, 1):
        rows = list(r.late.trace(p, C[:, j].tolist(), 14))
        for n, row in enumerate(rows):
            assert row[0] - row[7] == (1 - 2 * j) * (r.mode(n + 1)[0] - r.mode(n)[0])
        responses.append([rows[0][0], rows[0][7]])
    assert responses == [[1, 0], [0, 1]]


def test_direct_four_paths():
    p, _, _ = r.s.bridge.direction.prepare()
    C = r.s.bridge.paths.r.incidence(p)
    weights = 6 / np.array(p["corners"])
    K = (C * weights) @ C.T
    # One finite extension. No cancellation assumption for the other modes.
    lam, U = np.linalg.eigh(K)
    positive = lam > 1e-9
    theta = 2 * np.arcsin(np.sqrt(lam[positive]) / 6)
    rate = 3 * np.sin(theta)
    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])
    eye = np.eye(len(C))

    def parity(x, y, base, n):
        a = U.T @ (np.stack([x * 0, y, x, x + y]).T)
        # The only part of the static voltage entering these paths is
        # times the contact difference. Construct an independent zero mode.
        f = U.T @ base
        energy = (a[~positive] + f[~positive, None]) ** 2
        static = -n * np.sum(energy, axis=0) / 108
        w = a[positive] / np.sqrt(36 * rate[:, None])
        start = w + f[positive, None] / np.sqrt(36 * rate[:, None])
        moving = start * np.exp(-1j * n * theta[:, None])
        returned = moving - w
        angle = static + np.sum((-w * moving.conj()).imag, axis=0)
        gram = returned.conj().T @ returned
        norms = gram.diagonal().real / 2
        overlap = (
            np.exp(
                gram
                - norms[:, None]
                - norms[None, :]
                + 1j * (angle[None, :] - angle[:, None])
            )
            / 4
        )
        return [
            np.sum(M * overlap).real
            for M in (np.kron(X, X), np.kron(Y, Y), np.kron(X, Y), np.kron(Y, X))
        ]

    for _, v, k, b in r.preparation():
        static = (eye[0] - eye[7] - (C[:, 0] - C[:, 1]) / 6) * float(v) * 3 / 5
        assert np.linalg.norm(K @ static) < 1e-13
        for route in (1, -5):
            alt = int(route == -5)
            sign = 1 if k else -1
            x = sign * (eye[0] - alt * C[:, 0])
            y = -eye[7] + alt * C[:, 1]
            for n in (1, 2, 5, 12):
                for t, loop, pulse in [
                    (1, 0, 3 * eye[6]),
                    (0, -3, 3 * C[:, 1]),
                    (0, -3, -3 * C[:, 0]),
                    (0, 0, -3 * C[:, 3]),
                    (1, 1, 3 * eye[6] + C[:, 0]),
                ]:
                    xx, yy, xy, yx = parity(x, y, static + pulse, n)
                    actual = [0.5 + (xx - sign * yy) / 4, 0.5 + (xy + sign * yx) / 4]
                    formula = r.bins(n, route, r.relative(n, route, b, k, t, loop))
                    np.testing.assert_allclose(actual, formula, atol=1e-12, rtol=0)


def test_rate_control():
    for i in (-5, 1):

        def rate(b, t):
            return r.decode(*(r.relative(n, i, b, Q(1, 3), t, 0) for n in (1, 2)))

        assert rate(-Q(2, 3), 1) == -Q(1, 324)
        assert rate(-Q(2, 3), 0) == Q(2, 324)
        assert rate(Q(0), 1) == -Q(3, 324)
        assert rate(Q(0), 0) == 0
        # Had both signals undergone one common rate change this minor would vanish.
        assert (
            rate(-Q(2, 3), 0) * rate(Q(0), 1) - rate(-Q(2, 3), 1) * rate(Q(0), 0) != 0
        )
