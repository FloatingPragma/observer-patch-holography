"""Check the dual photon calculation with seam updates and number sums."""

import json
from math import cos, exp, factorial, sqrt
from pathlib import Path

import numpy as np
from scipy.special import roots_hermitenorm

from . import light
from .inputs import load


def test_fixture():
    saved = json.loads(Path(light.__file__).with_suffix(".json").read_bytes())

    def same(a, b):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for k in a:
                same(a[k], b[k])
        elif isinstance(a, list):
            for i, j in zip(a, b, strict=True):
                same(i, j)
        elif isinstance(a, float):
            assert abs(a - b) < 1e-11
        else:
            assert a == b

    same(light.report(), saved)


def test_isolated_ten_face_timing_and_coverage():
    for trial in load()["light"]:
        result = light.read(trial)
        room = light.shape(trial)
        u, v = trial["receiver"]["offsets"]
        sel = light.pulse(room, u, v, 1)
        q0 = trial["source"]["primary"][0]
        sharp = light.pulse(room, *trial["source"]["offsets"], q0)

        def evolve(e, p):
            p = p - room.c.T @ e / 3
            return e + room.c @ p / 3, p

        p = np.zeros(10)
        e = sharp
        for y in result["sharp_steps"]:
            e, p = evolve(e, p)
            assert abs(sel @ e - y) < 2e-12
        if trial["kind"] == "signal":
            assert not set(result["receiver"]) & set(result["bypass"])
            assert abs(result["sharp_steps"][1] - 1 / 27) < 1e-12
        else:
            assert max(map(abs, result["sharp_steps"])) < 1e-12
            if not q0:
                continue
            assert len(set(result["receiver"]) & set(result["bypass"])) == 1
        path = result["bypass"]
        a, b = path[0], path[-1]
        charges = {int(key): z[1] for key, z in trial["stock"].items()}
        p = np.zeros(10)
        e = sharp
        for j in [0, 1, 2, 3, 4, 3, 2, 1, 0]:
            i, k = path[j : j + 2]
            e = e + light.pulse(room, i, k, charges[k] - charges[i])
            charges[k], charges[i] = charges[i], charges[k]
            e, p = evolve(e, p)
        assert (
            charges[a] == trial["stock"][str(b)][1]
            and charges[b] == trial["stock"][str(a)][1]
        )
        ex = room.u.T @ e / room.k
        action = np.sum(
            (room.nu * ex**2 + (room.v.T @ p - room.k * ex / 6) ** 2 / room.nu) / 36
        )
        assert abs(action - result["bypass_N"]) < 1e-12
        for row in result["records"]:
            assert abs(sel @ e - 2 * row["midpoint"]) < 2e-12
            e, p = evolve(e, p)


def test_number_and_receiver():
    z, wt = roots_hermitenorm(48)
    wt /= sum(wt)
    for trial in load()["light"]:
        if trial["kind"] == "strict_zero":
            continue
        t = light.read(trial)
        n = t["bypass_N"]
        r = exp(-n / 2)
        raw = np.array([exp(-n) * n**j / factorial(j) for j in range(40)])
        raw[0] = (1 - r) ** 2
        assert abs(raw.sum() / 4 - t["herald"]) < 1e-12
        pmf = raw / raw.sum()
        assert abs(pmf[1] - t["one_given_herald"]) < 1e-12
        assert abs(pmf[0] - t["neither"]) < 1e-12
        coincidence = sum(
            prob * (1 - 2.0 ** (1 - j)) for j, prob in enumerate(pmf) if j
        )
        assert abs(coincidence - t["both"]) < 1e-12
        assert pmf[1] >= 1 - pmf[0] - 2 * coincidence - 1e-12
        assert 0.78 < t["one_floor"] <= pmf[1] and t["sharp_one"] < 0.03
        for row in t["records"]:
            x = row["midpoint"] / t["vacuum_rms"]
            y = row["imaginary"]
            # Marginal wavefunctions at z, integrated over the other nine directions.
            # Their off-diagonal inner product gives a Gaussian fringe cos(yz).
            assert x * x + y * y <= n + 1e-12
            pair = np.cosh(x * z) * exp(-x * x / 2)
            fringe = r * np.cos(y * z) * exp(y * y / 2)
            for j, density in enumerate(
                [(pair - fringe) / (1 - r), (pair + fringe) / (1 + r), pair]
            ):
                assert density.min() > -1e-12 and abs(wt @ density - 1) < 1e-12
                for k, col in [(0.5, "half_cosine"), (1.0, "cosine")]:
                    assert abs((wt * density) @ np.cos(k * z) - row[col][j]) < 1e-12
            moments = []
            for angle in (0, np.pi / 3, 2 * np.pi / 3):
                q, h = (x + 1j * y) * np.exp(-1j * angle), z
                density = (
                    np.cosh(q.real * h) * exp(-(q.real**2) / 2)
                    - r * np.cos(q.imag * h) * exp(q.imag**2 / 2)
                ) / (1 - r)
                moments.append([(wt * density) @ (h + q.real) ** j for j in (2, 4)])
            a, b = np.mean(moments, axis=0)
            np.testing.assert_allclose(
                [a, b], [row["second"], row["fourth"]], atol=1e-11, rtol=0
            )
            lo, hi = row["local_one_interval"]
            assert abs(lo - (1.5 * (a - 1) - (b - 3) / 6)) < 1e-11
            assert abs(hi - (a - 1) / 2) < 1e-11
            # Given j quanta in the pulse, the chosen mode has binomial weight.
            f = (x * x + y * y) / n
            single = sum(p * j * f * (1 - f) ** (j - 1) for j, p in enumerate(pmf) if j)
            assert (
                abs(single - row["local_one"]) < 1e-12
                and lo - 1e-12 <= single <= hi + 1e-12
            )
            dark, bright, dephased = row["witness"]
            assert dark <= 1e-12 and bright >= -1e-12 and abs(dephased) < 1e-12
            assert (
                abs(dark + r * (cos(0.5 * x) - np.cosh(0.5 * y)) ** 2 / (1 - r) ** 2)
                < 1e-12
            )
            assert (
                abs(
                    (row["half_cosine"][0] * (1 - r) + row["half_cosine"][1] * (1 + r))
                    / 2
                    - row["half_cosine"][2]
                )
                < 1e-12
            )
        if trial["kind"] == "signal":
            assert t["records"][2]["witness"][0] < -0.00068
            assert 0.06 < t["herald"] < 0.071
            assert sqrt(n) > 0.5
