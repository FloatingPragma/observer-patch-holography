"""Independent additive generator, dispersive control and direct binned counts."""

import json
from math import sqrt

import numpy as np
from scipy.special import ndtr

from . import read as r


def test_receipt():
    assert r.run() == json.loads((r.HERE / "readings.json").read_bytes())


def price(c, delta, h):
    # Congruence by an electric and magnetic coefficient square root.
    root = np.linalg.cholesky(h).T
    coupling = root[:15, :15] @ c @ root[15:, 15:].T
    u, z, v = np.linalg.svd(coupling, full_matrices=False)
    a = 2 * np.arcsin(z / 6)
    f = a / np.sin(a)
    electric = np.eye(15) + u @ np.diag(f - 1) @ u.T
    magnetic = v.T @ np.diag(f) @ v
    mixed = -electric @ coupling / 6
    gram = np.block([[electric, mixed], [mixed.T, magnetic]])
    return np.trace(gram @ root @ delta @ root.T) / 36


def test_local_tractions():
    _, start, links, _, d, c = r.fixture()
    static, _ = r.static(start, links, d)
    wave = r.pulse(c, 4)[0] - r.pulse(c, 7)[0]
    add = r.Matrix.diag(static, r.zeros(3))
    full = np.array(wave + add, float)
    c = np.array(c, float)
    assert abs(price(c, full, np.eye(18)) - 0.003170472544) < 1e-12

    def derivative(delta, direction):
        h = 1e-4 * direction
        return (
            price(c, delta, np.eye(18) + h) - price(c, delta, np.eye(18) - h)
        ) * 5000

    for j in range(18):
        direction = np.zeros((18, 18))
        direction[j, j] = 1
        assert abs(derivative(full, direction)) < 1e-10
    # Omitting the stationary compensator unmasks an electric derivative.
    direction = np.zeros((18, 18))
    direction[2, 2] = 1
    assert abs(derivative(np.array(wave, float), direction) + 1 / 140) < 1e-9
    # Coupling two different magnetic faces is outside the local class.
    direction = np.zeros((18, 18))
    direction[15, 16] = direction[16, 15] = 1
    assert abs(derivative(full, direction) - 1 / 20) < 1e-9


def test_independent_bins():
    _, _, _, _, _, c = r.fixture()
    ring = c * r.ones(3, 1)
    _, _, rows = r.pulse(c, 4)
    n = np.arange(-48, 48)

    def code(z):
        s = sqrt(9 / (4 * sqrt(2)))
        return (
            (ndtr((n + 0.5 - z) / s) - ndtr((n - 0.5 - z) / s))
            .reshape(-1, 8)
            .sum(axis=0)
        )

    blank = code(0)
    live = blank * float(1 - r.LIVE[4])
    for w, v in rows:
        x = float(ring.dot(v[:15, :]) / 12)
        live += float(w) * (code(x) + code(-x)) / 2
    rim = json.loads((r.HERE / "readings.json").read_bytes())["rim"]
    np.testing.assert_allclose(blank, rim["negative"], atol=1e-12, rtol=0)
    np.testing.assert_allclose(live, rim["positive"], atol=1e-12, rtol=0)
