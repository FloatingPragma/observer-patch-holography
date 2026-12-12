"""Independent sign, reach and work controls for the broadcast comparison."""

from fractions import Fraction as Q
import json
import math

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.broadcast import (
    read as r,
)


def test_energy_only():
    for case in r.run()["cases"]:
        beta = float(Q(case["response"]))
        # Direct Bessel series from energy. No opening phase or shot here.
        lam = 7 if case["face"][0] == 38077 else 6
        z = 72 * 2 * float(Q(case["energy"])) / (r.K * (1 - lam / 36))
        loss = -sum((-z / 4) ** i / math.factorial(i) ** 2 for i in range(1, 20))
        assert z / 4 - z * z / 64 < loss < z / 4
        signal = -case["visibility"] * loss * beta
        assert 0 < signal < case["after_one"]
        np.testing.assert_allclose(
            [case["outer_excess"], case["reversed"]],
            [signal, -signal],
            atol=1e-15,
            rtol=0,
        )
        assert case["failure_bound"] < 0.005


def test_matrix_and_counterpulse():
    pairs, patches, _ = r.m.source_data()
    saved = json.loads((r.HERE / "readings.json").read_text())
    for case in saved["cases"]:
        i = next(k for k, row in enumerate(pairs) if row[:2] == case["face"])
        p = patches[i]
        edge = np.arange(len(p["taps"]))
        C = np.zeros((len(edge), len(p["ids"]) + 1), dtype=int)
        C[edge, p["left"]] += 1
        C[edge, p["right"]] -= 1
        C = C[:, :-1]
        plus, minus = 3 * (C[:, 0] + C[:, 1]), 3 * (C[:, 0] - C[:, 1])
        assert not plus @ minus and Q(int(plus @ plus), 2 * r.K) == Q(case["work"])
        for sign, v in ((1, plus), (-1, -plus), (0, minus)):
            pred = v - C @ ((C.T @ v) * 6 / np.array(p["corners"])) / 9
            for j, x in case["exterior_rows"]:
                assert v[j] == 0
                np.testing.assert_allclose(
                    pred[j], sign * float(Q(x)), atol=1e-15, rtol=0
                )


def test_information_is_an_order_correlation():
    for d in r.run()["cases"]:
        v = d["visibility"]
        c = v + d["difference"]
        beta = float(Q(d["response"]))

        def entropy(x):
            return -np.sum(x * np.log(x))

        for sigma in [0.1, 1, math.sqrt(32)]:
            for orientation in (1, -1):
                b = orientation * math.erf(abs(beta) / (math.sqrt(2) * sigma))
                cond = (1 + b * np.array([[1, -1], [-1, 1]])) / 2

                def marg(a):
                    return np.array([1 + a, 1 - a]) / 2

                def joint(a):
                    return marg(a)[:, None] * cond

                def mutual(a):
                    y = joint(a)
                    return entropy(y.sum(axis=0)) + entropy(y.sum(axis=1)) - entropy(y)

                bit = joint(c).sum(axis=0)
                ref = joint(v).sum(axis=0)
                inc = entropy(bit) - entropy(ref)
                np.testing.assert_allclose(
                    inc, mutual(c) - mutual(v), atol=1e-15, rtol=0
                )
                assert inc >= d["sign_entropy_increase_min"] - 1e-15
                assert (ref - bit) @ np.log(ref) >= d["sign_modular_slope_min"] - 1e-15
                np.testing.assert_allclose((bit + bit[::-1]) / 2, [0.5, 0.5])


def test_zero_mean_power():
    for d in r.run()["cases"]:
        beta = float(Q(d["response"]))
        w = float(Q(d["work"]))
        trial = d["assisted"]
        energy, second, mean = np.zeros(3)
        for orientation in (1, -1):
            for arrived in (0, 1):
                for presence in (0, 1):
                    c = d["visibility"] + presence * d["difference"]
                    p = (1 + (1 - 2 * arrived) * c) / 4
                    change = orientation * arrived * beta
                    weight = (2 * presence - 1) * p
                    energy += weight * (w * arrived + 0.7 * change)
                    second += weight * (0.7 + change) ** 2
                    mean += weight * change
        np.testing.assert_allclose(
            [energy, second, mean],
            [trial["excess_work"], trial["exterior_second"], 0],
            atol=5e-15,
            rtol=0,
        )
        assert trial["failure_bound"] < 0.005
        support = set(
            sum((list(x) for x in d["common_bookings"] + d["local_bookings"]), [])
        )
        assert trial["helper"] in support
        assert support.isdisjoint(d["receiver"][::3])
