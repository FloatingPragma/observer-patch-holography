"""Independent checks from native flux records and explicit inverse columns."""

from fractions import Fraction
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_23.dynamic_scale import (
    study as s,
)


R = json.loads(s.FILE.read_bytes())
U = R["unit"]


def test_replay():
    assert R == s.run()


def test_lowest_active():
    # Directly enumerate all 80 × C(79,3) assignments using the
    # grounded Green construction independently via a pseudoinverse.
    from itertools import combinations

    t, _, _, D, _, _ = s.acquire.chart(1)
    lap = (D @ D.T).toarray()
    G = np.linalg.pinv(lap)
    a, b, c = np.array(list(combinations(range(80), 3))).T
    base = G[a, a] + G[b, b] + G[c, c] + 2 * (G[a, b] + G[b, c] + G[a, c])
    low = float(Fraction(R["cases"][0]["work"][0]))
    count = 0
    minimum = []
    for h in range(80):
        candidates = (a != h) & (b != h) & (c != h)
        near = lap[h, a] + lap[h, b] + lap[h, c]
        live = candidates & (near > -lap[h, h])
        price = (base + 9 * G[h, h] - 6 * (G[h, a] + G[h, b] + G[h, c])) / 18
        count += np.sum(candidates & (abs(price - 1 / 6) < 1e-12))
        assert price[live].min() >= low - 1e-12
        for k in np.where(live & (abs(price - low) < 1e-12))[0]:
            minimum.append((h, [a[k], b[k], c[k]]))
    assert count == R["dark_stars"] == 53
    assert minimum == [(x["opening"][0], x["tips"]) for x in R["cases"]]


def test_direct_seams_and_inverse():
    t, C, area, D, _, _ = s.acquire.chart(1)
    D, C = D.toarray(), C.toarray()
    k, V = np.linalg.eigh((C / area) @ C.T)
    V, k = V[:, -26:], k[-26:, None]
    nu = np.sqrt(k * (1 - k / 36))
    rt = np.sqrt(2)
    inverse = np.array([[0, 1 / rt, 1 / rt], [1 / rt, 0.5, -0.5], [1 / rt, -0.5, 0.5]])
    np.testing.assert_allclose(inverse @ inverse, np.eye(3), atol=1e-15)

    def step(E, phi):
        flux = phi - C.T @ E / 3
        return E + (C / area) @ flux / 3, flux

    def cost(E, phi):
        return (
            np.sum(E**2, axis=0)
            + np.sum(phi**2 / area[:, None], axis=0)
            - np.sum(E * ((C / area) @ phi), axis=0) / 3
        ) / 18

    for row in R["cases"]:
        h, x = row["opening"]
        a, b = row["visitor"]
        q = np.zeros((80, 2))
        q[row["tips"]] = 1
        q[[h, x], [0, 1]] = -3
        base = np.linalg.lstsq(D, q, rcond=None)[0]
        np.testing.assert_allclose(
            np.sum(base**2, axis=0) / 18,
            [float(Fraction(w)) for w in row["work"]],
            atol=1e-12,
            rtol=0,
        )
        J = np.zeros_like(base)
        J[t.seams.index(tuple(sorted((h, x))))] = np.array([3, -3]) * np.sign(x - h)
        np.testing.assert_array_equal(D @ J, q[:, ::-1] - q)
        pulse = np.zeros_like(base)
        pulse[t.seams.index(tuple(sorted((a, b))))] = np.sign(a - b)
        sig = np.zeros(2)
        E, phi = J.copy(), np.zeros((len(area), 2))
        for n in range(max(R["ages"]) + 1):
            after, mag = step(E, phi)
            if n in R["ages"]:
                u = V.T @ (E - J) / np.sqrt(k)
                p = V.T @ ((C / area) @ phi) / np.sqrt(k)
                power = np.sum(
                    ((nu * u) ** 2 + (p - k * u / 6) ** 2) / (36 * nu), axis=0
                )
                z = np.exp(1j * sig - power / 2)

                def bill(fraction):
                    e = base + after * fraction
                    return cost(e + pulse, mag * fraction) - cost(e, mag * fraction)

                pred = [bill(0.5), bill(1), bill(0)]
                for mask in (-1j, 1j, 0, 0):
                    moved = []
                    for label in z:
                        rho = (
                            np.array([[1, np.conj(mask * label)], [mask * label, 1]])
                            / 2
                        )
                        out = inverse[:, 1:] @ rho @ inverse[:, 1:].T
                        moved.append(out[2, 2].real)
                    # The magnetic term is linear in the kick work.
                    correction = J * (np.array(moved) - 0.5)
                    de, dp = step(correction, np.zeros_like(phi))
                    e = base + after / 2 + de
                    pred.append(cost(e + pulse, mag / 2 + dp) - cost(e, mag / 2 + dp))
                expected = np.array(row["samples"][R["ages"].index(n)]) / U
                np.testing.assert_allclose(
                    np.asarray(pred).T, expected, rtol=0, atol=3e-11
                )
            sig -= np.sum(J * (2 * base + E), axis=0) / 108
            E, phi = after, mag


def test_remote_window_from_bills():
    seen = []
    for row in R["cases"]:
        Y = row["calibration"] / U
        B = row["no_radiation"] / U / (2 * np.tan(float(Fraction(row["gap"])) / 2))
        for window in row["windows"]:
            raw = np.array(window["mean"]) / U
            np.testing.assert_allclose(
                2 * raw[:, 0], raw[:, 1] + raw[:, 2], atol=2.1e-12, rtol=0
            )
            np.testing.assert_array_equal(raw[:, 5], raw[:, 6])
            scale = window["rate"] / R["rate_unit"]
            weight = (1 - np.exp(-scale * R["cutoff"])) / np.expm1(scale)
            result = (raw[:, 3] - raw[:, 4]).sum() * weight / Y / B
            assert abs(result - window["response"] / U) < 5e-10
            assert abs(result - window["predicted"] / U) < 0.002
            if window["rate"] == 125:
                seen.append(result)
    assert np.sum(np.array(seen) < 0.43) == 2
    assert np.sum(np.array(seen) > 0.57) == 2


def test_sideband_budget():
    t, C, area, _, _, _ = s.acquire.chart(1)
    C = C.toarray()
    k, U = np.linalg.eigh((C / area) @ C.T)
    k, U = k[-26:], U[:, -26:]
    phi = np.arccos(1 - k / 18)
    assert phi.min() > 0.366 and phi.max() < 1.009
    assert min(0.366 - 0.016, 2 * np.pi - (5 * 1.009 + 0.016)) > 0.349
    assert 0.5 / np.tan(0.349 / 2) < 2.85
    for row in R["cases"]:
        j = t.seams.index(tuple(sorted(row["opening"])))
        P = np.sum(U[j] ** 2 / (12 * np.sin(phi)))
        assert P < 0.04 and abs(row["no_radiation"] / R["unit"] - np.exp(-P)) < 1e-12
        g = float(Fraction(row["gap"]))
        assert 0 < g < 0.016
        B = np.exp(-P) / (2 * np.tan(g / 2))
        assert B > 60
        # The Poisson terms after order five have ratio at most P/7.
        tail = np.exp(-P) * (P**6 / 720) / (1 - P / 7)
        bound = (2.85 * (1 - np.exp(-P)) + 200 * (tail + np.exp(-4096 * 0.005))) / B
        assert bound < 0.002
        for w in row["windows"]:
            angle = w["rate"] / R["rate_unit"]
            predicted = np.sin(g / 2) ** 2 / (
                np.sinh(angle / 2) ** 2 + np.sin(g / 2) ** 2
            )
            assert abs(w["predicted"] / R["unit"] - predicted) < 3e-12
            assert abs(w["response"] / R["unit"] - predicted) < bound
