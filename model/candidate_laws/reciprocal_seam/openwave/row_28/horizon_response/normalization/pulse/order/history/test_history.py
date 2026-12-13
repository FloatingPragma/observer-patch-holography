from fractions import Fraction
import json
from math import exp

import numpy as np
import pytest
from scipy.optimize import brentq

from . import read as r


def test_replay():
    assert r.record() == json.loads((r.HERE / "record.json").read_bytes())


def direct():
    _, _, c = r.F.ground.setup()
    lam, u = np.linalg.eigh(c.T @ c)
    nu = np.sqrt(lam - lam**2 / 36)
    angle = np.arccos(1 - lam / 18)
    for row, f in zip(
        json.loads((r.HERE / "record.json").read_bytes())["receivers"],
        (6, 0),
        strict=True,
    ):
        j = row["seam"]
        e = np.zeros(c.shape[0])
        p = np.zeros(c.shape[1])
        e[71] = -3
        d = [0.0]
        for _ in range(8):
            d.append(e[j] * c[j, f])
            p -= c.T @ e / 3
            e += c @ p / 3
        F = np.exp(1j * np.outer(np.arange(-1, 8), angle)) * u[f] * 3 / np.sqrt(nu)
        V = F.conj() @ F.T
        yield row, np.array(d), V.real, 2 * V.imag


def test_central_records():
    for row, d, v, j in direct():
        for item in row["checks"]:
            n = item["count"] + 2
            q = np.array([float(Fraction(x)) for x in item["coefficients"]])
            assert np.max(abs(j[:n, :n] @ q)) < 2e-12
            assert np.max(abs(j[:n, :n] @ (q + np.eye(n)[0] / 100))) > 0.04
            b = (d[:n] @ q) ** 2 / (8 * q @ v[:n, :n] @ q)
            full = np.linalg.solve(v[:n, :n], d[:n]) @ d[:n] / 8
            for label, value in (("commuting", b), ("entire", full)):
                lo, hi = item[label]
                assert lo - 2e-6 < value < hi + 2e-6
        # A disclosure coin could make a calibrated output look uniform.
        for k, item in enumerate(row["checks"], 1):
            b = item["commuting"][0]
            p = (1 - exp(-k / 1000)) / (1 - exp(-b))
            assert 0 < p < 1 and abs(1 - p + p * exp(-b) - exp(-k / 1000)) < 1e-14


def test_joint_record():
    for row, d, v, j in direct():
        n = row["first_count"] + 2
        y = np.linalg.solve(v[:n, :n], d[:n])
        d, v, h = d[: n + 1], v[: n + 1, : n + 1], j[: n + 1, :n] @ y
        y = np.r_[y, 0.0]
        single = row["meters"]
        z = np.linalg.solve(v, d)
        assert abs(z @ h) > 0.01
        a = np.linalg.solve(v, h)
        z0 = z - a * (h @ z) / (h @ a)
        assert abs(z0 @ h) < 1e-12
        assert abs(z0 @ d / 8 - single["together"][0]) < 1e-9
        assert abs(z @ d / 8 - single["second_alone"][0]) < 1e-9

        def gap(s):
            struck = v + np.outer(h, h) / (4 * s)
            w = np.linalg.solve(struck, d)
            # Joint Gaussian records from a pure Gaussian pointer and a second meter.
            obs = np.stack([y, w])
            cov = obs @ struck @ obs.T + np.diag([s, 0])
            mu = obs @ d
            joint = mu @ np.linalg.solve(cov, mu) / 8
            assert abs(joint - mu[1] / 8) < 1e-9
            return joint - 2 * mu[0] ** 2 / (8 * cov[0, 0])

        if n == 5:
            lo, hi = single["variance_to_double"]
            assert lo < brentq(gap, 1e-4, 0.01) < hi
        else:
            assert gap(1e-4) > 0


@pytest.mark.xfail(
    raises=ValueError,
    strict=True,
    reason="unfinished: the shear multiplies columns of one length by a seam matrix of another",
)
def test_running_pointers():
    # In input coordinates the kicks give X+J q P. An incoming position
    # shear removes the unwanted lower-triangular terms of the time order.
    for row, d, v, j in direct():
        cols = np.array(
            [
                np.pad(
                    [float(Fraction(x)) for x in item["coefficients"]],
                    (0, 7 - item["count"]),
                )
                for item in row["checks"]
            ]
        )

        def shear(c):
            return c @ np.tril(j, -1) @ c.T

        s = shear(cols)
        assert np.allclose(s, s.T)
        for i, n in enumerate((5, 7, 9)):
            assert np.allclose((shear(cols[:, :n]) - s)[i], 0)
        n = row["first_count"] + 2
        y = np.linalg.solve(v[:n, :n], d[:n])
        z = np.linalg.solve(v[: n + 1, : n + 1], d[: n + 1])
        c = np.stack([np.pad(y, (0, 9 - n)), np.pad(z, (0, 8 - n))])
        target = np.tril(c @ j @ c.T, -1)
        s = target - shear(c)
        assert np.allclose(s, s.T)
        assert np.allclose((shear(c[:, :n]) + s)[0], 0)
        assert abs(target[1, 0]) > 0.01
