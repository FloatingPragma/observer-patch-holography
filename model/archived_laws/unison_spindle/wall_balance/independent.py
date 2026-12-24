"""Station check with Legendre kernels, a 2 by 2 form and an independent CDF inverse."""

import json

import numpy as np
from scipy.special import chndtrinc, eval_legendre
from scipy.stats import chi2

from ...unison_loom import moment_map, relativity as kg
from . import power


def read(info, tape, cal, *, boost_tail=None):
    C, _ = kg.oriented(info)
    M = abs(C).sum(0) / 6
    E, k, V = np.linalg.svd(C / np.sqrt(M), full_matrices=False)
    i = k.argsort()[1:9]
    P = E[:, i]
    X = kg.chart(info["faces"]).xyz
    n = moment_map.bearings(info)
    z = n @ X.T
    data = ((tape["close"][:-1] + (tape["hi"][1:] + tape["lo"][1:]) / 2) / 2) @ P
    a, b = np.sqrt(np.array(cal["mean_square"]) * [3, 5])
    values = []
    grad = np.zeros((len(n), len(data), 3))
    for ell, amplitude in enumerate((a, b), 1):
        cut = kg.band(ell)
        weighted = (V[i[cut]] * np.sqrt(M)).T
        raw = eval_legendre(ell, z) @ weighted
        norm = np.linalg.norm(raw, axis=1)
        np.testing.assert_allclose(norm, norm[0], rtol=2.0e-11)
        values.append((raw / norm[:, None]) @ data[:, cut].T)
        deriv = np.ones_like(z) if ell == 1 else 3 * z
        G = np.stack([(deriv * X[:, j]) @ weighted for j in range(3)], axis=1)
        grad += (
            amplitude * np.einsum("nak,tk->nta", G, data[:, cut]) / norm[:, None, None]
        )
    grad -= np.sum(grad * n[:, None, :], axis=2)[:, :, None] * n[:, None, :]
    g = (a * a + 3 * b * b) / 6
    x, y = values
    if boost_tail is not None:
        # Degree two decomposes into value, gradient and the two
        # remaining directions at each point. No tangent axes needed.
        gy = np.einsum("nak,tk->nta", G, data[:, 3:]) / norm[:, None, None]
        gy -= np.sum(gy * n[:, None, :], axis=2)[:, :, None] * n[:, None, :]
        h = (
            np.sum(data[:, 3:] ** 2)
            - np.sum(y**2, axis=1)
            - np.sum(gy**2, axis=(1, 2)) / 3
        )
        lengths = np.array([a * a + b * b, 6 * g, 12 * b * b])
        sums = (
            np.stack(
                [
                    np.sum((a * x + b * y) ** 2, axis=1) / lengths[0],
                    np.sum(grad**2, axis=(1, 2)) / lengths[1],
                    h,
                ],
                axis=1,
            )
            / 1.5
        )
        df = len(data) * np.array([1, 2, 2])
        target = np.array([boost_tail, 1 - boost_tail, boost_tail])
        mu = np.where(chi2.cdf(sums, df) > target, chndtrinc(sums, df, target), 0.0)
        u, v, w = (mu * lengths * 1.5 / len(data)).T
        return (2 * v - np.sqrt(u * w)) / 3
    m = cal["model"]
    beta2 = m["beta"] ** 2
    q, r = np.square(m["roots"][:2])
    u, v, d = (
        a * a * (beta2 + 2 * q) / 6,
        b * b * (beta2 + 2 * r) / 6,
        a * b * (beta2 + q + r) / 6,
    )
    angle = np.arctan2(2 * d, u - v) / 2
    distance = np.hypot(u - v, 2 * d)
    hi = (u + v + distance) / 2
    lo = (u + v - distance) / 2
    major = np.cos(angle) * x + np.sin(angle) * y
    minor = -np.sin(angle) * x + np.cos(angle) * y
    return np.array([lo, g, hi]), np.stack(
        [(minor**2).sum(1), (grad**2).sum((1, 2)) / (6 * g), (major**2).sum(1)], axis=1
    ) / 1.5


def run():
    main = json.loads((power.HERE / "areas.json").read_bytes())
    moving = json.loads((power.HERE / "boosts.json").read_bytes())
    cal = json.loads((power.HERE / "power.json").read_bytes())["calibration"]
    out = {}
    for name in power.PINS:
        for key, info, tape, *_ in power.receipts(name):
            entry = main["panels"][name]["cases"][key]
            w, scores = read(info, tape, cal)
            np.testing.assert_allclose(w, entry["eigenvalues"], atol=1e-11)
            np.testing.assert_allclose(scores, entry["scores"], atol=1e-8, rtol=1e-9)
            n = info["passes"] - 1
            t = main["tail"]
            target = np.array([t, 1 - t, 1 - t])
            df = np.array([n, 2 * n, n])
            mu = np.where(
                chi2.cdf(scores, df) > target, chndtrinc(scores, df, target), 0.0
            )
            limits = 1.5 * (mu @ w) / n
            np.testing.assert_allclose(
                limits, entry["station_lower"], atol=1.0e-5, rtol=0
            )
            if not np.array_equal(limits > 0, np.array(entry["station_lower"]) > 0):
                raise ArithmeticError("sign discrepancy")
            predicted = read(info, tape, cal, boost_tail=moving["tail"])
            previous = np.asarray(moving["cases"][key]["lower"])
            np.testing.assert_allclose(predicted, previous, atol=1e-7, rtol=0)
            np.testing.assert_array_equal(predicted > 0, previous > 0)
            out[key] = dict(
                count=int((limits > 0).sum()),
                error=max(abs(limits - entry["station_lower"])),
                moving_count=int((predicted > 0).sum()),
                moving_error=max(abs(predicted - previous)),
            )
            print(key, out[key], flush=True)
    return dict(pins=power.PINS, cases=out)


if __name__ == "__main__":
    (power.HERE / "independent.json").write_text(
        json.dumps(run(), indent=2, allow_nan=False) + "\n"
    )
