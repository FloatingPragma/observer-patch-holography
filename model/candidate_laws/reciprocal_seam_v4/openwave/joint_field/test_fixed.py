"""Full chart versus a direct oscillator, gate limits, price and readout checks."""

from pathlib import Path
import json

import numpy as np
import pytest
from scipy.linalg import expm
from numpy.testing import assert_allclose

from . import fixed as f
from .fixed import CHI, G, H, J, KAPPA, P, S, ID


@pytest.fixture(scope="module")
def source():
    return f.setup()


def test_gates():
    for j in (-4, -3, -1, 0, 1, 3, 4):
        for r in (-1.0, 0.0, 1.25, -j / 2):
            h, d = f.contact(r, j)
            assert_allclose(h @ d, d @ h, atol=3e-15)
            assert_allclose(f.gate(r, r, j), expm(-1j * h), atol=2e-15)
            for x in (-7.0, 0.3, 4.0):
                part = np.exp(-1j * CHI * x * x) * f.gate(x, r, j)
                rev = (
                    S @ f.gate(-x - j, -r - j, j) @ S * np.exp(-1j * CHI * (x + j) ** 2)
                )
                assert_allclose(part, rev, atol=3e-15)
                assert_allclose(
                    f.gate(x, r, j, 0),
                    np.diag([1, np.exp(-1j * CHI * j * (2 * x + j))]),
                    atol=1e-15,
                )
                if not j:
                    assert_allclose(
                        f.gate(x, r, j), expm(-1j * G * (ID - S)), atol=1e-15
                    )


def oscillator(geom, y, a, b, r, d, tilt):
    # A single normalized combination of the 394 creation operators is
    # driven on this first exposure. The other combinations remain in vacuum.
    nu, k = geom["omega"], geom["eigenvalues"]
    lift = geom["curl"] / np.sqrt(geom["area"])
    E = (lift @ geom["axes"]) * np.sqrt(KAPPA / (2 * nu))
    p = geom["axes"] * ((1j * nu + H * k / 2) * np.sqrt(KAPPA / (2 * nu)))
    v = E[a] / np.linalg.norm(E[a])
    dim = 14
    up = np.diag(np.sqrt(np.arange(1, dim)), -1)
    one = np.eye(dim)
    full = np.eye(2 * dim)
    power, read, swap = [np.kron(M, one) for M in (ID, P, S)]
    h, D = f.contact(r)
    x = (y + d)[a] * one + (E[a] @ v) * (up + up.T)
    gate = np.kron(h, one) + 2 * CHI * J * np.kron(D, x - r * one)
    tip = np.kron(D, one)
    initial = full[:, 0]
    z = expm(-1j * gate) @ initial
    assert np.linalg.norm(z[dim - 2 :: dim]) < 1e-12
    order = y + d
    flux = tilt * b.T @ d

    def readouts(t, state):
        def mean(op):
            return np.vdot(state, op @ state).real.item()

        def quad(coef):
            return np.kron(ID, coef * up + np.conj(coef) * up.T)

        phase = (1.0 - H**2 * k / 2 + 1j * H * nu) ** t
        z0 = flux - t * (b.T @ order)
        y0 = order + t * b @ z0
        Y = (2 * y0[a] - b[a] @ z0) * full + quad(((2 * E[a] - b[a] @ p) * phase) @ v)
        # Price on y: free quadratic in the displaced frame. Both the
        # occupation term and displacement cross terms must be included.
        Ec = E @ v
        pc = p @ v
        linear = CHI * ((2 * order - b @ flux) @ Ec + (2 * flux - b.T @ order) @ pc)
        cost = mean(quad(linear) + H * (nu @ (v * v)) * np.kron(ID, up @ up.T))
        cost += CHI * J * mean(read @ (Y + J * full))
        return np.array(
            [
                mean(read),
                mean(swap),
                cost,
                CHI * J * mean((tip - read) @ (Y - 2 * r * full)),
            ]
        )

    first = readouts(0, initial)
    last = readouts(1, z)
    return [last[0], last[1], last[2] - first[2], first[3], last[3]]


def test_pulses(source):
    src, a, y, geom, b, r, d = source
    saved = json.loads(Path(f.__file__).with_suffix(".json").read_text())
    assert src == saved["source"] and saved["reference"] == r == 0
    assert abs(f.incoming(geom)[0] - saved["variance"]) < 1e-12
    v = geom["curl"][:, 40]
    for name, drive, t in [
        ("blank", 0 * d, 0),
        ("negative", -d, 1),
        ("positive", d, 1),
        ("left", -v, 0),
        ("right", v, 0),
    ]:
        actual = f.compare(a, y, b, geom, r, drive, t, order=54)
        receipt = saved["trial"][name]
        for key, x in actual.items():
            assert abs(receipt[key] - x) < 1e-12
        independent = oscillator(geom, y, a, b, r, drive, t)
        keys = ["tip", "swap", "field_change", "correlation_in", "correlation_out"]
        assert_allclose(independent, [actual[k] for k in keys], rtol=0, atol=2e-12)
        assert abs(saved["balanced"][name] - 0.5) < 1e-14
        assert abs(f.compare(a, y, b, geom, -1.5, drive, t)["tip"] - 0.5) < 1e-14
    p = saved["trial"]
    assert p["right"]["tip"] - p["left"]["tip"] > 0.0029
    assert p["negative"]["field_change"] - p["positive"]["field_change"] > 0.003
    assert abs(p["negative"]["tip"] - p["positive"]["tip"]) < 1e-14


def test_stationary(source):
    _, a, y, geom, b, r, _ = source
    t = f.stationary(a, y, b, geom, r)
    assert_allclose(t["beat"], 1.569824801334808, atol=1e-12, rtol=0)
    # Direct work on each physical word, and the price in the first
    # generator on the displaced vacuum, all relative to the same held base.
    v = geom["active_sample"]
    k = geom["eigenvalues"]
    e = np.eye(1, len(y), a)[0]
    trans = (geom["curl"] / np.sqrt(geom["area"])) @ (geom["axes"] @ (v / k))
    h, D = f.contact(r)
    _, mat = np.linalg.eigh(h)
    angles = []
    for col, u in zip(mat.T, t["modes"], strict=True):
        prob = col[1] ** 2
        assert_allclose(D @ col, prob * col, atol=1e-14)
        shift = y - J * prob * trans
        assert_allclose(b.T @ (shift + J * prob * e), 0, atol=1e-12)
        price = CHI * (
            (1 - prob) * (shift @ shift)
            + prob * np.linalg.norm(shift + J * e) ** 2
            - y @ y
        )
        physical = price + G * (1 - col @ S @ col)
        assert abs(physical - u["price"]) < 1e-12
        angles.append(
            CHI * (shift @ shift - y @ y)
            + col @ (h + 2 * CHI * J * (shift[a] - r) * D) @ col
        )
    assert_allclose(angles, [u["price"] for u in t["modes"]], rtol=0, atol=1e-12)
    # Relative phases are checked from the two component amplitudes.
    amp = mat[1] * np.sign(mat[1]) / np.sqrt(2)
    q = trans.copy()
    p = np.zeros(len(b.T))
    for j in range(51):
        for row in t["traces"]:
            if j != row["count"]:
                continue
            for name, z in [("real", 1), ("imaginary", 1j)]:
                a0, a1 = amp * np.exp(-1j * j * np.array(angles))
                answer = 0.5 + 2 * t["overlap"] * (a0.conj() * z * a1).real
                assert abs(answer - row[name]) < 1e-12
            assert (
                abs(J**2 * prob * (1 - prob) * q[a] ** 2 / KAPPA - row["off_excess"])
                < 1e-12
            )
        p -= b.T @ q
        q += b @ p
    saved = json.loads(Path(f.__file__).with_suffix(".json").read_text())["stationary"]
    for key in t:
        if key in ("modes", "traces"):
            for p, q in zip(t[key], saved[key], strict=True):
                for col in p:
                    assert abs(p[col] - q[col]) < 1e-11
        else:
            assert abs(t[key] - saved[key]) < 1e-11


def test_sharp_kicks(source):
    _, a, y, geom, b, r, d = source
    t = f.stationary(a, y, b, geom, r)
    p, q = [u["tip"] for u in t["modes"]]
    k, nu = geom["eigenvalues"], geom["omega"]
    # Ordered product of interaction-picture displacements, with no
    # completion of squares in the oscillator energy.
    kick = -2j * CHI * J * geom["active_sample"] * np.sqrt(KAPPA / (2 * nu))
    step = 1 - H**2 * k / 2 + 1j * H * nu
    dr = np.zeros_like(kick)
    bare = np.diff(np.linalg.eigvalsh(f.contact(r)[0])).item() + 2 * CHI * J * (
        y[a] - r
    ) * (q - p)
    phase = 0.0
    predicted = {row["count"]: row["sharp"] for row in t["traces"]}
    for i in range(101):
        amp = np.exp(-0.5 * (q - p) ** 2 * np.vdot(dr, dr).real)
        answer = 2 * p * q * (1 - amp * np.cos(i * bare - (q * q - p * p) * phase))
        assert (
            abs(answer - t["sharp_envelope"] * (1 - np.cos(i * t["beat"])))
            < t["sharp_error"]
            < 0.00105
        )
        if i in predicted:
            assert abs(answer - predicted[i]) < 1e-11
        phase += np.vdot(dr, kick).imag
        dr += kick
        kick *= step
    assert abs(predicted[1] - f.compare(a, y, b, geom, r, 0 * d, 0)["tip"]) < 1e-12
