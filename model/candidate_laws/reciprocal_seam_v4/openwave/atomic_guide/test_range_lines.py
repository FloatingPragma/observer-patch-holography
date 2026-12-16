"""Independent two-seat rotations, rate inversion and an atomic positive control."""

from itertools import permutations
import json
from math import cos, pi, sin, sqrt

import numpy as np

from . import range_lines as rl


def independent(n, charge):
    # On the selected windows priorities strictly decrease, giving one visit at a time.
    direct = np.eye(n, dtype=complex)
    v = np.arange(n) * charge**2 / 108
    for i in reversed(range(n - 1)):
        g = pi / 4
        d = (v[i + 1] - v[i]) / 2
        w = sqrt(g * g + d * d)
        active = np.diag(np.exp(-1j * v))
        active[i : i + 2, i : i + 2] = np.exp(-1j * (v[i] + d + g)) * (
            cos(w) * np.eye(2) - 1j * sin(w) / w * np.array([[-d, -g], [-g, d]])
        )
        direct = active @ direct
    return direct


def test_phases_and_held_return():
    data = json.loads(rl.OUT.read_text())
    fresh = rl.report()
    assert data["guide"] == fresh["guide"]
    assert (
        data["manifest"]
        == fresh["manifest"]
        == "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
    )
    assert data["holders"] == fresh["holders"]
    for old, record in zip(data["spectroscopy"], fresh["spectroscopy"], strict=True):
        for k, v in old.items():
            np.testing.assert_allclose(v, record[k], rtol=0, atol=1e-10)
        n = old["places"]
        assert old["period"] == n - 1
        u = independent(n, -3 if old["label"] == 5 else 0)
        w = np.linalg.eigvals(u)
        np.testing.assert_allclose(
            np.sort(-np.angle(w)), old["phases"], rtol=0, atol=1e-10
        )
        for i, (a, b) in enumerate(old["calibration"]):
            assert (
                abs((2 * a - 1 + 1j * (2 * b - 1)) - np.linalg.matrix_power(u, i)[0, 0])
                < 1e-12
            )
        assert (
            abs(
                abs(np.linalg.matrix_power(u, old["held_stop"])[0, 0]) ** 2
                - old["predicted_return"]
            )
            < 1e-10
        )
        assert min(abs(a - b) for a, b in permutations(w, 2)) > 0.5
        errors = []
        for a, b, c in permutations(w, 3):
            first = np.angle(b / a) % (2 * pi)
            second = np.angle(c / b) % (2 * pi)
            if first + second < 2 * pi:
                errors.extend(
                    [abs(first - 5 / 27 * second), abs(second - 5 / 27 * first)]
                )
        assert abs(min(errors) - old["minimum_error"]) < 1e-10
        # Each plus rate, including supplied reference calibration, within 10^-7.
        norm = n * sqrt(8) * 1e-7
        assert old["gram_min"] > 0.0017
        radius = 2 * norm / (old["gram_min"] - norm)
        assert radius < 0.0021
        assert min(errors) > 0.0218 > 2 * (1 + 5 / 27) * np.arcsin(radius)


def test_hydrogenic_control():
    # Full two-sign procedure including unknown common phase, orientation and fourth line.
    for sign in (-1, 1):
        z = np.exp(1j * (3.1 + sign * np.array([-1.0, -0.25, -1 / 9, 1.0])))
        m = [np.mean(z**i) for i in range(5)]
        gram, _, phases = rl.decode(m)
        assert np.linalg.eigvalsh(gram).min() > 0.00001
        assert rl.defect(phases) < 1e-10


def test_charge_signs_and_echo():
    data = json.loads(rl.OUT.read_text())
    assert data["distances"] == [2, 3, 5, 9, 17]
    assert data["echo_counts"] == [8, 12, 20, 36, 68]
    for row, new in zip(data["experiments"], rl.report()["experiments"], strict=True):
        h = row["bias"]
        for field in ("first", "neutral"):
            for k, x in row[field].items():
                assert abs(x - new[field][k]) < 1e-12
        assert abs(row["neutral"]["price"]) < 1e-13 and row["neutral"]["jump"] == 0
        assert row["first"]["jump"] == 3
        assert abs(row["first"]["price"] - ((h + 3) ** 2 - h**2) / 108) < 1e-13
        np.testing.assert_allclose(new["extra"], row["extra"], rtol=0, atol=1e-12)
        np.testing.assert_allclose(
            row["extra"], np.array(rl.WIDTHS) * (9 + 6 * h) / 108, rtol=0, atol=1e-12
        )
        assert abs(row["extra"][2] / row["extra"][0] - 4) < 1e-11
