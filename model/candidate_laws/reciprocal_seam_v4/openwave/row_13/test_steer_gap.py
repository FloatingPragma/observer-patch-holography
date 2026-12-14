"""Check the unconditioned receiver, using actual pure two-copy amplitudes."""

from hashlib import sha256
import json

import numpy as np

from . import steer_gap as m


def test_transfer():
    # A basis with x the first line. S need not commute with any price.
    for p in (0.0015, 0.3, 0.8):
        x = np.array([1, 0, 0], complex)
        v = np.array([p, 1j * np.sqrt(p * (1 - p)), 0])
        u = x - v
        s = np.outer(v, v.conj()) / p
        h = np.array([[1, 1 - 2j, 0], [1 + 2j, 3, 1], [0, 1, 0]])
        both = np.kron(h, np.eye(3)) + np.kron(np.eye(3), h)
        out = np.zeros((2, 3, 3), complex)
        marked = np.zeros((3, 3), complex)
        for sign in (-1, 1):
            y = u - sign * 1j * v
            z = np.outer(x, y)
            w = (z + sign * 1j * z.T) / np.sqrt(2)
            assert (
                abs(np.vdot(z, both @ z.ravel()) - np.vdot(w, both @ w.ravel())) < 1e-12
            )
            # Exactly the same donor and opposite pulse exchange both marginals.
            other = (z - sign * 1j * z.T) / np.sqrt(2)
            np.testing.assert_allclose(other, -sign * 1j * w.T, atol=1e-14)
            # All failing and successful records retained.
            assert np.linalg.norm((np.eye(3) - s) @ w @ s.T) < 1e-14
            out += np.array([w @ w.conj().T, w.T @ w.conj()]) / 2
            marked += (np.outer(x, x.conj()) + np.outer(y, y.conj())) / 4
        blank = np.outer(x, x.conj())
        np.testing.assert_allclose(
            out[0], (1 - p) * blank + np.outer(v, v.conj()), atol=1e-14
        )
        np.testing.assert_allclose(
            out[1], p * blank + np.outer(u, u.conj()), atol=1e-14
        )
        np.testing.assert_allclose(out.mean(axis=0), marked, atol=1e-14)
        np.testing.assert_allclose(out[0].diagonal(), out[1].diagonal(), atol=1e-14)
        np.testing.assert_allclose(
            np.trace(s @ out, axis1=1, axis2=2), [2 * p - p * p, p * p], atol=1e-14
        )


def operators(values):
    a, b, c, d = np.array(values).reshape(3, 4).T / m.UNIT
    z = c - (a + b) / 2 + 1j * ((a + b) / 2 - d)
    return np.array([[a, z], [z.conj(), b]]).transpose(2, 0, 1)


def bounds(values, gap):
    x, z, u = operators(values)
    hi = np.linalg.eigvalsh(x)[-1]
    return np.linalg.eigvalsh(z - hi * gap)[0], np.linalg.eigvalsh(x - u - hi * gap)[0]


def energy(row):
    return np.array(row["field"]) + np.pi / 2 * np.sum(row["odd"], axis=0)


def test_calibration():
    data = json.loads(m.OUT.read_bytes())
    raw = m.p.OUT.read_bytes()
    assert data["paid_gap_sha256"] == sha256(raw).hexdigest()
    previous = json.loads(raw)
    assert data["unit"] == m.UNIT and all(
        data[k] == v for k, v in m.p.s.wiring().items()
    )
    for key in ("N", "P"):
        for old, rows in zip(previous[key], data[key], strict=True):
            p = old["gap"][0][0]
            for k, r in enumerate(rows):
                for old_row, new_row in zip(
                    [old["gap"][k], *old["visits"][k]],
                    [r["gap"], r["field"], *r["odd"]],
                    strict=True,
                ):
                    x, u, z = old_row
                    np.testing.assert_allclose(
                        np.array(new_row)[::4] / m.UNIT,
                        [x, p * z, (1 - p) * u],
                        rtol=0,
                        atol=2e-9,
                    )


def test_two_line_intervals():
    data = json.loads(m.OUT.read_bytes())
    # Reconstruct each four-setting effect. Include rounding in epsilon.
    eps = 2e-6
    e = 4 * eps
    assert 2.005 * e * (1 + 3 * np.pi / 2) + 1.5 * e < 0.00011
    assert 3.005 * e < 0.000025
    for key in ("N", "P"):
        for rows in data[key]:
            b = operators(rows[0]["gap"])[0]
            a, z = np.linalg.eigvalsh(b)
            assert a - e > (0.00149 if key == "N" else 0.00246)
            assert z + e < 0.005
            for j, row in enumerate(rows):
                val = energy(row)
                assert np.linalg.eigvalsh(operators(val)[0])[-1] < 1.49
                up, down = bounds(val, b)
                assert up - 0.00011 > (0.00076 if key == "N" else 0.00113)
                assert down - 0.00011 > (0.00024 if key == "N" else 0.00080)
                if j == 0:
                    assert down - 0.00011 > (0.00058 if key == "N" else 0.00096)
                up, down = bounds(row["gap"], b)
                assert up - 0.000025 > (0.00057 if key == "N" else 0.00103)
                assert down - 0.000025 > (0.00035 if key == "N" else 0.00096)


def test_right_end_alone():
    data = json.loads(m.OUT.read_bytes())
    e = 4 * 2e-6
    assert 5 * e < 0.000041
    assert [data["holders"][j] for j in (8, 9)] == [1557806850, 1557806862]
    for key in ("N", "P"):
        for start, rows in enumerate(data[key]):
            b = np.linalg.eigvalsh(operators(rows[0]["gap"])[0])[-1]
            for delay, row in enumerate(rows):
                links = data["layers"][(start + delay) % 4]
                for link, reading in zip(links, row["odd"], strict=True):
                    x, v, u = operators(reading)
                    margin = np.linalg.eigvalsh((1 - 2 * b) * x + v - u)[0] - 0.000041
                    if delay in (0, 4):
                        assert margin > (0.00014 if key == "N" else 0.00052)
                    if link == 8:
                        assert margin > (0.00158 if key == "N" else 0.00269)
