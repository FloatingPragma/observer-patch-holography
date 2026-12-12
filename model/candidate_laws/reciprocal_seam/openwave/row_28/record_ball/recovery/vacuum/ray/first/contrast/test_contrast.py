from itertools import product
import json
from math import exp, sqrt
from statistics import NormalDist

import numpy as np
from scipy.linalg import toeplitz

from . import read as r


def test_reproduction():
    assert r.record() == json.loads((r.HERE / "record.json").read_bytes())


def test_purification_and_meter():
    _, _, c = r.first.ground.setup()
    lam, v = np.linalg.eigh(c.T @ c)
    nu = np.sqrt(lam - lam**2 / 36)
    th = np.arccos(1 - lam / 18)
    normal = NormalDist()
    rec = json.loads((r.HERE / "record.json").read_bytes())
    for row, (f, j) in zip(rec["receivers"], [(6, 51), (0, 1)], strict=True):
        e = np.zeros(len(c))
        e[71] = -3
        b = np.zeros(27)
        d = [0.0]
        for _ in range(8):
            d.append(e[j] * c[j, f])
            b -= c.T @ e / 3
            e += c @ b / 3
        for item in row["history"]:
            t = item["age"]
            V = toeplitz(
                [9 * np.sum(v[f] ** 2 / nu * np.cos(i * th)) for i in range(t + 2)]
            )
            F = np.exp(1j * np.outer(np.arange(-1, t + 1), th)) * v[f] * 3 / np.sqrt(nu)
            B = np.column_stack((F.real, F.imag))
            assert np.max(np.abs(B @ B.T - V)) < 1e-12
            delta = np.array(d[: t + 2])
            a = np.linalg.lstsq(2 * B, delta, rcond=None)[0]
            assert np.max(abs(2 * B @ a - delta)) < 1e-9
            lo, hi = item["exponent"]
            assert lo - 1e-7 < a @ a / 2 < hi + 1e-7
            for duty in [0.7, 0.73, 0.75]:
                overlap = duty / sqrt(2) + sqrt((1 - duty) * (1 - duty / 2))
                if t < row["first_for_three_quarters"]:
                    assert exp(-hi) > overlap
                else:
                    z = normal.inv_cdf(duty)
                    assert normal.cdf(z - sqrt(8 * lo)) < duty / 2
                    noise = 8 * lo / (z - normal.inv_cdf(duty / 2)) ** 2 - 1
                    assert noise > 0
                    assert (
                        abs(normal.cdf(z - sqrt(8 * lo / (1 + noise))) - duty / 2)
                        < 1e-12
                    )


def test_noncommuting_pointer_operations():
    # Local kicks translate one pointer by a linear combination of
    # quadratures plus a removable momentum term.
    J = np.kron(np.eye(2), np.array([[0.0, 1.0], [-1.0, 0.0]]))
    for x, y, z in product((-2, 0, 1), repeat=3):
        covectors = [np.array([x, y]), np.array([y, z]), np.array([z, x])]
        M = np.eye(4)
        shear = 0.0
        for i, c in enumerate(covectors):
            h = np.zeros((4, 4))
            h[3, :2] = c
            h[:2, 3] = c
            M = (np.eye(4) + J @ h) @ M
            shear += sum(c @ J[:2, :2] @ p for p in covectors[:i])
        assert np.allclose(M @ J @ M.T, J)
        assert np.allclose(M[2], np.r_[sum(covectors), 1, shear])
