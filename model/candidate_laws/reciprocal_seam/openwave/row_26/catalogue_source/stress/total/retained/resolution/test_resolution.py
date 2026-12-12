"""Independent covariance check by averaging outcomes before taking determinants."""

import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.resolution import (
    read as r,
)


def test_report():
    assert r.run() == json.loads((r.HERE / "readings.json").read_text())


def test_history():
    patch, word, _, _ = r.joint.channel.launch()
    C = np.array(
        [
            [int(i == a) - int(i == b) for i in range(len(patch["ids"]))]
            for a, b in zip(patch["left"], patch["right"], strict=True)
        ]
    )
    areas = np.array(patch["corners"]) / 6
    # A spectral control retaining every known edge but no extra face columns.
    K = (C / areas) @ C.T
    lam, U = np.linalg.eigh(K)
    weights = np.sqrt(np.where(lam > 1e-10, lam, 0) / (1 - lam / 36))
    taps = list(r.TAPS)
    noise = (U[taps] * weights * 9) @ U[taps].T
    pulse = np.zeros(len(C))
    pulse[6] = 3
    E = np.column_stack([pulse, -3 * C[:, 0], 3 * C[:, 1], -3 * C[:, 3], 0 * pulse])
    B = np.zeros((len(areas), 5))

    def advance(e, b):
        flux = b - (C.T @ e) / (3 * areas[:, None])
        return e + C @ flux / 3, flux

    w = np.asarray(word)[:, None]

    def covariance(alpha, eps, reference):
        records = [(1 - eps, np.zeros(2))]
        for i, sgn in enumerate((-1, 0, 1)):
            initial = np.array([[107, 174], [102, 204], [97, 234]])[i] / 204
            service = eps * (1 / 6 + sgn * alpha)
            park = eps * (1 / 6 - sgn * alpha)
            probs = service * np.array([0.5, 0, 0, 0, 0.5]) + park * reference
            records.extend(
                (p, initial + v) for p, v in zip(probs, E[taps].T, strict=True)
            )
        p, y = map(np.asarray, zip(*records, strict=True))
        assert abs(sum(p) - 1) < 1e-14
        z = y - p @ y
        return noise + (z.T * p) @ z

    reference = np.array([0, 5, 29, 30, 344]) / 408
    plain = np.array([0, 0, 0, 0, 1])
    for n in range(65):
        if n == 1:

            def f(t):
                return covariance(t, 1, plain)

            np.testing.assert_allclose(
                (f(0.05) - f(-0.05)) / 0.1,
                float(r.W) * np.array([[4, -10], [-10, -24]]) / 5,
                atol=1e-13,
                rtol=0,
            )
        for eps in (1, 1 / 1024):
            a, c = covariance(0, eps, reference)[0]
            b = covariance(0, eps, reference)[1, 1]
            left, right = [covariance(t, eps, reference) for t in (-0.05, 0.05)]
            delta = (right - left) / (0.1 * eps)
            np.testing.assert_allclose(
                delta,
                float(r.W) * np.array([[87, -216], [-216, -540]]) / 85,
                atol=1e-10,
                rtol=0,
            )
            slope = (np.linalg.det(right) - np.linalg.det(left)) / (0.1 * eps)
            assert slope < -2 * float(r.W)
            assert abs(slope * 85 / (87 * b - 540 * a + 432 * c) - float(r.W)) < 1e-10
        plus, _ = advance(E + w, B)
        minus, _ = advance(E - w, B)
        np.testing.assert_allclose(
            (plus - minus)[taps] / 2,
            np.tile([[1 / 171], [-1 / 171]], (1, 5)),
            atol=1e-13,
            rtol=0,
        )

        def work(y):
            return np.sum(y * y, axis=0) + np.sum(
                areas[:, None] * B * B - B * (C.T @ y) / 3, axis=0
            )

        cost = (work(E + w) - work(E)) / 36
        np.testing.assert_allclose(
            cost + (work(E - w) - work(E)) / 36, 1 / 3, atol=1e-13, rtol=0
        )
        if n == 2:
            assert abs(cost[0] - 3077 / 18468) < 1e-13
        E, B = advance(E, B)
