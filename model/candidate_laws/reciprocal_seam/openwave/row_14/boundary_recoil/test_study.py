"""Check the prices and directional readings using only the contacts and electric traces."""

import json
from itertools import product
import numpy as np
from . import study as s

RECEIPT = json.loads((s.HERE / "result.json").read_bytes())


def test_receipt():
    assert s.run() == RECEIPT


def test_envelope():
    t, _, D, _, _ = s.chart()
    inv = np.linalg.pinv(D)
    for k, r in enumerate(RECEIPT["ranges"]):
        (u, v, x, y), pairs = [s.src.MAIN, s.src.REVERSE][k // 2]
        region = [u, v, x, *sum(pairs, ())]
        signed = D[region, :].sum(0)
        within = np.abs(D[region, :]).sum(0) == 2
        Q = np.zeros((80, 2))
        Q[sum(pairs, ()), :] = 1
        Q[x if k % 2 else u, :] = -3
        Q[v, 0] = Q[y, 1] = -3
        a, b = (inv @ Q).T
        np.testing.assert_allclose(
            r["outward"], (signed * np.array([a, b])).T[signed != 0], atol=1e-10, rtol=0
        )
        core = (a[within] @ a[within] - b[within] @ b[within]) / 18
        # Each polarity can send its whole bill to either end. Enumerate vertices.
        costs = []
        for assign in product((False, True), repeat=8):
            z = iter(assign)
            price = core
            for j in np.flatnonzero(signed):
                l1 = next(z)
                l2 = next(z) if a[j] * b[j] < 0 else l1
                price += (l1 * a[j] ** 2 - l2 * b[j] ** 2) / 18
            costs.append(price)
        np.testing.assert_allclose(
            [r["lower"], r["upper"], r["whole"]],
            [min(costs), max(costs), (a @ a - b @ b) / 18],
            atol=1e-10,
            rtol=0,
        )
        assert r["upper"] < 0.24 and r["lower"] > 0.0225
        assert (r["whole"] > 0) == (k < 2)


def test_electric_records():
    t, _, D, f, _ = s.chart()
    C = f.c
    area = np.array(t.areas, float)
    R = np.linalg.pinv(np.vstack([C, area]))
    group = np.array(RECEIPT["faces"])
    j = [t.seams.index(tuple(edge)) for edge in RECEIPT["cuts"]]
    for k, r in enumerate(RECEIPT["readings"]):
        (u, v, x, y), pairs = [s.src.MAIN, s.src.REVERSE][k // 4]
        Q = np.zeros(80)
        Q[list(sum(pairs, ()))] = 1
        Q[[u, v]] = -3
        E = np.linalg.lstsq(D, Q, rcond=None)[0]
        for i, z in [(u, x), (v, y)]:
            if r["which"][1 if i == u else 2] == "U":
                E[t.seams.index(tuple(sorted([i, z])))] += 3 * np.sign(z - i)
        # Second order electric-only propagation.
        X = [E, E]
        for _ in range(7):
            X.append(2 * X[-1] - X[-2] - C @ ((C.T @ X[-1]) / area) / 9)
        for n in range(7):
            e = X[n + 1]
            mag = R @ np.r_[3 * (X[n + 2] - e), 0] + C.T @ e / area / 3

            def signal(z):
                b = mag[group] - (C.T @ z)[group] / 6
                return np.array([1, -1, -1]) * z[j] @ (b[:-1] + b[1:]) / 18

            assert abs(signal(e) - r["current"][n]) < 1e-10
            if n == 3 and k < 4:
                z = e.copy()
                z[j[1]] += r["kick"]["write"]
                assert abs(signal(z) - r["kick"]["after"]) < 1e-10
                assert abs(signal(z) - signal(e)) > 0.00058
        for n, inward in enumerate(r["inward"]):
            assert abs(r["inside"][n + 1] - r["inside"][n] - inward / 3) < 2e-10
    active = RECEIPT["readings"][3]
    assert sum(active["ends"]) > 0.04 and sum(active["change"]) < -0.06
