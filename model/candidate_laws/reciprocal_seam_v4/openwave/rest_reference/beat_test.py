"""Interval certification of the stationary gaps, plus adversarial reference tests."""

import json
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np
from scipy.linalg import expm

from ...runner import check
from . import beat

iv = MPIntervalContext()
iv.dps = 40
DATA = json.loads(Path(beat.__file__).with_suffix(".json").read_bytes())


def test_probabilities():
    check(beat.read(), DATA)
    for panel in DATA["panels"].values():
        for t in panel["readings"]:
            assert t["amplitude"] > 0.155
            assert abs(complex(*t["changed_odd_price"])) < 0.008
            assert abs(complex(*t["marked"])) < 4e-8
            assert abs(complex(*t["shifted"])) < 0.0043
            assert t["discrepancy"] < 0.00056


def test_stationary_lines():
    for panel in DATA["panels"].values():
        h, f = panel["h"], panel["f"]
        g = iv.pi / 4
        v = [
            iv.mpf(a) / 108
            for a in ((h + 3) ** 2 + f * f, h * h + f * f, h * h + (f + 3) ** 2)
        ]
        for parity, key in enumerate(("even_phase", "odd_phase")):
            # Only two stays return to a lower position after one sweep.
            def stay(i, j):
                if i != 1 and j != 1:
                    return iv.exp(-iv.j * (v[i] + 2 * parity * g))
                d = (v[i] - v[j]) / 2
                w = iv.sqrt(g * g + d * d)
                return iv.exp(-iv.j * (v[i] - d + g)) * (
                    iv.cos(w) - iv.j * d * iv.sin(w) / w
                )

            tr = (
                stay(0, 1) * stay(0, 2)
                + stay(1, 0) * stay(1, 2)
                + stay(2, 0) * stay(2, 1)
            )
            total = 2 * sum(v) + 4 * g * (1 + parity)

            def real_cubic(eps):
                return (
                    iv.sin((total - 3 * eps) / 2)
                    - (tr * iv.exp(iv.j * (total - eps) / 2)).imag
                )

            # Three disjoint sign changes for the characteristic polynomial
            # on the unit circle exhaust the spectrum of each 3 by 3 block.
            phases = panel[key]
            assert all(0 < z < 3.5 for z in phases)
            assert min(np.diff(phases)) > 0.7
            for x in phases:
                e = iv.mpf(x)
                radius = iv.mpf("1e-10")
                assert real_cubic(e - radius) * real_cubic(e + radius) < 0
        assert (
            abs(panel["odd_phase"][0] - panel["even_phase"][0] - panel["gap"]) < 1e-13
        )


def test_reference_controls():
    data = json.loads((beat.BASE / "long_13952.json").read_bytes())
    for key, t in data["panels"].items():
        c = t["charge_A"]
        k = 1 if t["birth_first"] else -1
        s = beat.Sector(
            ((0, 1), (0, 2))[::k],
            {0: 5 if c else 4, 1: 4 if c else 5, 2: 0},
            (t["write_AH"], t["gate_reference"])[::k],
        )
        # Swap just the upper and the vacancy. Both have zero charge.
        flip = np.eye(6)[
            [s.words.index(tuple({0: 4, 4: 0, 5: 5}[q] for q in w)) for w in s.words]
        ]
        odd = (np.eye(6) - flip) / 2
        report = np.array([[w[2] == 5, w[2] != 0] for w in s.words], float)

        def sweep(extra):
            a, b = [expm(-1j * (s._generator(m) + extra)) for m in s.layers]
            return b @ a

        U = sweep(0)
        V = sweep(0.01 * odd)
        assert np.linalg.norm(V - U @ (np.eye(6) + (np.exp(-0.02j) - 1) * odd)) < 1e-12
        prices = np.diag([0.47 * w.count(4) for w in s.words])
        assert np.linalg.norm(sweep(prices) - np.exp(-0.94j) * U) < 1e-12
        probes = np.empty((6977, 2))
        a = b = s.launch()
        for i in range(len(probes)):
            probes[i] = (abs(b) ** 2) @ report
            assert abs((abs(a) ** 2) @ report[:, 0] - probes[i, 0]) < 1e-10
            a, b = U @ a, V @ b
        item = DATA["panels"][key]
        for record in item["readings"]:
            z = beat.detector(
                1 + probes[:, 0] - 2 * probes[:, 1], item["gap"], record["first_sweep"]
            )
            assert abs(z - complex(*record["changed_odd_price"])) < 1e-10
