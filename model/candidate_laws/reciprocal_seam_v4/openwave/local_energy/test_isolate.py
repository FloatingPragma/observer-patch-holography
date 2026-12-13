"""Independent matrix evolution and launch checks on the two enlarged comparisons."""

from pathlib import Path
import json

import numpy as np
from scipy.linalg import expm

from ...runner import check
from ..joint_field.vacuum import modes, H, CHI
from . import isolate


def receipt():
    return json.loads(Path(isolate.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(isolate.read(), receipt())


def axes():
    chart, _, inc, areas, k, v, _, rot, base = modes()
    directions = (inc / np.sqrt(areas)) @ v / np.sqrt(k)
    r = H**2 * k
    x = directions * np.sqrt(r)
    for key in ("one_combination", "five_seams"):
        row = receipt()[key]
        b, z = np.zeros((2, len(chart.seams)))
        for pair, f, g in row["pair_weights"]:
            i = chart.index[tuple(pair)]
            from fractions import Fraction

            b[i] = float(Fraction(f))
            z[i] = float(Fraction(g))
        u = b @ x
        n = np.linalg.norm(u)
        u /= n
        np.testing.assert_allclose(z @ x / n, u * r, atol=1e-13, rtol=0)
        yield row, r, u, rot, base @ directions / np.sqrt(r), x, n, chart


def test_field_gate_locality_price_and_remote_impulse():
    for row, r, u, rot, _, x, n, chart in axes():
        a = u @ (u * r)
        w = u * r - a * u
        p = np.outer(u, w) + np.outer(w, u)
        m = np.diag(r) - p
        s = np.eye(26)
        o = s * 0
        free = np.block([[2 * s - np.diag(r), -s], [s, o]])
        kick = np.block([[s, o], [-p, s]])
        active = free @ kick
        price = np.block([[s, m / 2 - s], [m / 2 - s, s]])
        assert min(np.linalg.eigvalsh(price)) > 0
        np.testing.assert_allclose(active.T @ price @ active, price, atol=1e-13, rtol=0)
        assert np.linalg.norm(free.T @ price @ free - price) > 0.01
        symp = np.block([[o, -s], [s, o]])
        np.testing.assert_allclose(active.T @ symp @ active, symp, atol=1e-13, rtol=0)
        q = np.r_[-3 * n * u, 0 * u]
        visible = x[chart.index[tuple(row["receiver"])]]
        assert abs(visible @ q[:26]) < 1e-13
        assert abs(visible @ (free @ q)[:26]) > 0.04
        for _ in range(10):
            q = active @ q
            assert abs(visible @ q[:26]) < 1e-12


def test_same_displaced_input():
    for row, r, u, rot, initial, *_ in axes():
        c = 1 - (r * u) @ u / 2
        price = np.sqrt(1 - c * c)
        variance = 1 / (4 * CHI * rot.imag)
        mean = u @ initial
        v0 = (u * u) @ variance + mean**2
        cross = (u * u) @ (variance * rot.real) + mean**2
        occupation = 2 * CHI * (v0 - c * cross) / price - 0.5
        assert 0.02 < occupation < row["original_input"]["number_cap"] < 0.072
        assert row["original_input"]["fourth_cap"] < 0.259


def test_direct_evolution_and_switch_work():
    n = 6
    create = np.diag(np.sqrt(np.arange(1, n)), -1)
    count = np.diag(np.arange(n))
    basis = np.eye(3)
    centre = np.diag([1, 0, 0])
    for row, r, u, *_ in axes():
        c = 1 - (r * u) @ u / 2
        a = np.arccos(c)
        field = np.kron(np.eye(3), np.diag(np.exp(-1j * a * np.arange(n))))
        matter = np.kron(centre, np.eye(n))
        energy = row["cost"] * (matter + np.kron(np.eye(3), count))
        square = np.kron(np.eye(3), (create + create.T) @ (create + create.T))
        v = np.eye(3 * n, dtype=complex)
        for step, j in zip(row["visits"], (1, 2, 1, 2), strict=True):
            jump = np.kron(np.outer(basis[j], basis[0]), create)
            gate = field @ expm(-1j * np.pi / 4 * (jump + jump.T))
            np.testing.assert_allclose(
                gate.conj().T @ energy @ gate, energy, atol=1e-13, rtol=0
            )
            v = gate @ v
            excited = v[:, [0, n + 1, 2 * n + 1]]
            np.testing.assert_allclose(
                np.diag(excited.conj().T @ square @ excited),
                step["second"],
                atol=1e-13,
                rtol=0,
            )
            assert abs(np.linalg.norm(v[:n, ::n]) ** 2 / 3 - step["uniform"]) < 1e-13
            assert abs(step["mode_price"] + step["centre_price"] - row["cost"]) < 1e-13
        assert abs(step["marked_tip"] - 5 / 16) < 1e-13


def test_free_preparation_cannot_copy_four_stops():
    rng = np.random.default_rng(202)
    for row, r, u, *_ in axes():
        c = 1 - (u * r) @ u / 2
        theta = np.arccos(c)
        q = np.cos(2 * theta)
        moments = rng.normal(size=(2, 2))
        moments = moments @ moments.T

        def detector(v):
            d = np.diff(v)
            return d[2] - 2 * q * d[1] + d[0]

        z = np.exp(1j * theta * np.arange(4))
        v = np.vstack((z.real, z.imag))
        assert abs(detector(np.diag(v.T @ moments @ v))) < 1e-12
        assert detector([t["second"][1] for t in row["visits"]]) > 1
        # .05 absolute error on each normalized electric mean square
        assert 0.05 * (2 + 2 * abs(1 + 2 * q)) <= 0.4
