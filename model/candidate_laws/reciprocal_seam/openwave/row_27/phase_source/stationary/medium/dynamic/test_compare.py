"""Independent hand, phase, projection and control checks."""

import json
from itertools import product
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.dynamic import (
    compare as c,
    pulses,
)

DATA = json.loads((c.HERE / "readings.json").read_text())
G = np.array(DATA["autocorrelation"]) @ np.array([1, 1j])


def test_vacuum_and_closed_forms():
    a, b, d = (pulses.covariance(n) for n in (128, 256, 512))
    plane = (8 * (2 * d - b) - (2 * b - a)) / 7
    np.testing.assert_allclose(plane.real, G.real, atol=2e-12)
    np.testing.assert_allclose(G.imag, [0, 1 / 324, 1 / 243])
    np.testing.assert_allclose(d[1].imag, (1 - 1 / 512**2) / 324)
    np.testing.assert_allclose(d[2].imag, G[2].imag - 2 / (512**2 * 324))
    A = G.real[np.abs(np.subtract.outer(np.arange(3), np.arange(3)))]
    m, n, o = [
        np.exp(-8 * np.array(x) @ A @ x) for x in ([0, -2, 1], [1, -2, 1], [2, -2, 1])
    ]
    cal = DATA["calibration"]
    np.testing.assert_allclose(cal["active"], [o, -m - o, (m + o) / 2])
    j = n * np.sin(16 * (2 * G[1] - G[2]).imag)
    np.testing.assert_allclose(cal["diagonal"], j * np.array([1, -2, 1]))
    assert cal["bias"] < 0 and 0 < cal["aperture"] < np.pi


def terminal(pilot, sign, angle):
    """Propagate from each start word, tracking all coherent displacements."""
    bank = [(0, 1 / np.sqrt(2), np.zeros(3)), (1, sign / np.sqrt(2), np.zeros(3))]
    populations = []
    for j, t in enumerate([np.pi / 2, np.pi, angle]):
        out = []
        for word, amp, q in bank:
            out.append((word, amp * np.cos(t / 2), q))
            v = 1 - 2 * word
            phase = pilot[j] * v + 16 * v * (G[j::-1].imag @ q[: j + 1])
            out.append(
                (
                    1 - word,
                    amp * 1j * np.sin(t / 2) * np.exp(1j * phase),
                    q + v * np.eye(3)[j],
                )
            )
        bank = out
        A = G.real[np.abs(np.subtract.outer(np.arange(3), np.arange(3)))]
        B = G.imag[np.abs(np.subtract.outer(np.arange(3), np.arange(3)))] * np.sign(
            np.subtract.outer(np.arange(3), np.arange(3))
        )

        def prob(w):
            p = 0j
            for x, a, r in bank:
                for y, b, s in bank:
                    if x == w and y == w:
                        p += (
                            a.conjugate()
                            * b
                            * np.exp(-8 * (s - r) @ A @ (s - r) - 16j * r @ B @ s)
                        )
            assert abs(p.imag) < 1e-14
            return p.real

        populations.append(prob(1))
        assert abs(prob(0) + populations[-1] - 1) < 3e-15
    return np.array(populations)


def test_transparency_and_population_normalization():
    h = 1e-5
    cal = DATA["calibration"]
    recovered = []
    for sign in (1, -1):
        a = cal["aperture"]
        p = np.array(
            [
                -(terminal(h * x, sign, a) - terminal(-h * x, sign, a)) / h
                for x in np.eye(3)
            ]
        ).T
        current = np.diff(np.vstack([np.zeros(3), p]), axis=0)
        W = np.array([np.trace(current, -i) for i in range(3)])
        np.testing.assert_allclose(
            W,
            (cal["dephased_gain"] + sign * cal["gain"]) * np.array([1, -2, 1]),
            atol=2e-9,
        )
        recovered.append(W)
    for w in (0.1, 0.32, 0.7):
        z = np.exp(1j * w)
        first = (1 - z) ** 2
        second = z**2
        assert abs((first * np.conj(second)).imag) > 1e-4
        bank = np.array([1 + cal["bias"], 1 - cal["bias"]]) @ recovered / 2
        assert abs(bank @ [1, z, z * z]) < 2e-9


def test_source_insertion_both_orders():
    """Enumerate the source flip before and after a receiver history pair."""
    rng = np.random.default_rng(2726)
    T = 50
    n = np.arange(T + 1)
    s = T - n
    prices = rng.uniform(-0.01, 0.01, (2, 2))
    alpha = (prices[0] - prices[1]).mean()
    beta = (prices[:, 0] - prices[:, 1]).mean()
    twice_j = (prices[0, 0] + prices[1, 1] - prices[0, 1] - prices[1, 0]) / 2
    z = rng.uniform(-0.5, 0.5, T + 3) + 1j * rng.uniform(-0.5, 0.5, T + 3)
    z[:14] = 0
    H = z[:, None, None, None] / 16
    cross = alpha, np.array([[[beta]]]), twice_j
    for (a, x, _), (b, y, _) in product(pulses.paths(), repeat=2):
        diff = y - x
        tab = c.factor(H, T, cross, [-3], diff, 1 - a - b)[0]
        direct = 0j
        for start in (0, 1):
            direction = 1 - 2 * start
            for order in (1, -1):
                sec = 1 - start if order == 1 else start
                prior = b if order == 1 else a
                phase = s * (prices[1 - start, prior] - prices[start, prior])
                phase = phase + ((T + np.arange(3)) @ diff) * (
                    prices[sec, 1] - prices[sec, 0]
                )
                transverse = sum(
                    x * (z[n + j] - 1j * (n + j) * twice_j) for j, x in enumerate(diff)
                )
                field = np.exp(
                    -direction * transverse.real
                    + 1j * order * direction * transverse.imag
                )
                direct += (
                    0.25j
                    * order
                    * np.sum(c.g.window(s * c.g.C / 64) * field * np.exp(1j * phase))
                )
        np.testing.assert_allclose(direct, tab, atol=2e-15)


def test_held_wave_and_forecast():
    assert abs(DATA["source"]["work"] - (c.measure.S - 1)) < 1e-13
    assert len(DATA["records"]) == 10
    for row in DATA["records"]:
        R = np.linalg.norm(row["pos"] @ c.g.B)
        N = row["pos"] @ c.g.B / R
        assert len(row["tests"]) == 6
        for q in row["tests"]:
            n = q["direction"]
            fourth = np.mean((c.BEARINGS @ n) ** 2 * (c.BEARINGS @ N) ** 2)
            coeff = 8 * fourth * DATA["coefficient"] / R
            np.testing.assert_allclose(q["leading"], coeff, atol=1e-20)
            assert 0 < q["shift"] < q["odd"] and q["even"] < 0
            assert abs(q["dephased"]) < 4.12e-10
            assert (
                abs(q["ratio"] - 1)
                < {0.1: 0.223, 0.2: 0.098, 0.3: 0.073}[q["wave_number"]]
            )
    rec = DATA["forecast"]
    nodes, weights = np.polynomial.legendre.leggauss(20)
    x = nodes * rec["half_path"]
    b = rec["impact"]
    r = np.hypot(x, b)
    scale = rec["half_path"] * DATA["coefficient"]
    np.testing.assert_allclose(
        scale * weights @ ((1 + 2 * (x / r) ** 2) / r), c.g.C * rec["delay"], atol=1e-18
    )
    np.testing.assert_allclose(
        scale * weights @ (b * (1 + 6 * (x / r) ** 2) / r**3),
        rec["inward_normal"],
        atol=1e-18,
    )
