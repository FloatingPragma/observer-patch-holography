"""Separate calculations at the charged source and the unoccupied receiver."""

import json
from fractions import Fraction as F
from math import asin, cos, log, pi, sin

import numpy as np
import pytest

from ... import dynamics
from . import q_release as qr


def test_launch_law_and_changed_exchange(monkeypatch):
    saved = json.loads(qr.OUT.read_bytes())
    fresh = json.loads(json.dumps(qr.report(), default=str))
    assert fresh.keys() == saved.keys()
    for k in ("manifest", "Q", "outer_rim"):
        assert saved[k] == fresh[k]
    for w, partial in saved["words"].items():
        assert partial.keys() == fresh["words"][w].keys()
        for k, x in partial.items():
            if k == "clock":
                np.testing.assert_allclose(x, [0.5, 1, 0.5, 0], rtol=0, atol=2e-14)
                np.testing.assert_allclose(x, fresh["words"][w][k], rtol=0, atol=2e-14)
            else:
                assert x == fresh["words"][w][k]
    for table in (fresh, saved):
        for t in (-1, 0, 1):
            p = (1 + sin(t * pi / 6)) / 2
            np.testing.assert_allclose(
                table["probabilities_AD_AC_BD_BC"][str(t)],
                [(1 - p) / 2, p / 2, p / 2, (1 - p) / 2],
                rtol=0,
                atol=1e-14,
            )
        np.testing.assert_allclose(
            table["uniform_first"], [1 / 6, 1 / 3, 1 / 3, 1 / 6], rtol=0, atol=1e-14
        )
        np.testing.assert_allclose(table["phase_i"], [0.25] * 4, rtol=0, atol=1e-14)
    _, _, panel, ids = qr.apparatus()
    # Independent equal-price two-pair factorization.
    for angle in (pi / 4, pi / 8, 0):
        monkeypatch.setattr(dynamics, "RATE", angle)
        c, s = cos(angle), sin(angle)
        for a in (-0.06, 0, 0.02, 0.51):
            x, y = cos(a), sin(a)
            expected = [
                (x * c * c - y * s * s) ** 2,
                (c * s * (x + y)) ** 2,
                (c * s * (x + y)) ** 2,
                (y * c * c - x * s * s) ** 2,
            ]
            np.testing.assert_allclose(
                qr.rates(panel, ids, a), expected, rtol=0, atol=2e-14
            )


def test_remote_without_forward_step():
    p, h, panel, ids = qr.apparatus()
    g = p.chart
    saved = json.loads(qr.OUT.read_bytes())
    q = tuple(saved["Q"])
    inner = g.index[q]
    outer = g.index[q[::-1]]
    assert g.area[inner] == 2 and g.area[outer] == 1
    # For two steps the last electric value is E + (3I - L)z₁
    # differenced across Q. z₁ is the first signed curl divided by -9A.
    for name, index in zip(qr.NAMES, ids, strict=True):
        row = saved["words"][name]
        contrast = int("A" in name) - int("D" in name)
        for shifted in (False, True):
            e = qr.sharp(h, panel, index, shifted)
            z = [
                -sum(e[d] for d in bd) / (9 * g.area[i])
                for i, bd in enumerate(g.boundary)
            ]
            assert z[outer] == 0 and z[inner] == F(4 * contrast - int(shifted), 18)

            def second(i, z=z):
                lap = sum(z[i] - z[g.index[d[::-1]]] for d in g.boundary[i])
                return 3 * z[i] - lap / (9 * g.area[i])

            expected = [z[inner], second(inner) - second(outer)]
            assert expected == list(map(F, row["shifted_Q" if shifted else "Q"]))
            assert expected[0] ** 2 == F(row["shifted_energy" if shifted else "stored"])
        assert F(row["initial_square"]) == 16
        assert (
            sum(map(F, row["incoming"])) == F(row["stored"]) == F(4 * contrast**2, 81)
        )
        assert sorted(F(x["transfer"]) for x in row["probes"]) == 4 * [F(1, 9)] + [
            F(2, 9)
        ]
    assert [F(saved["words"][w]["Q"][1]) for w in qr.NAMES] == [
        F(i, 81) for i in [2, 38, -36, 0]
    ]


def test_energy_entropy_and_conditional_area():
    data = qr.report()
    for t, rates in data["probabilities_AD_AC_BD_BC"].items():
        p = rates[1] + rates[2]
        u = sum(
            float(data["words"][w]["stored"]) * v
            for w, v in zip(qr.NAMES, rates, strict=True)
        )
        assert u == pytest.approx(4 * p / 81, abs=1e-14)
        h = -p * log(p) - (1 - p) * log(1 - p)
        assert -sum(x * log(x) for x in rates) == pytest.approx(h + log(2), abs=1e-14)
        assert h + p * log(2) == pytest.approx(
            log(2)
            + 81 * u * log(2) / 4
            - (p * log(2 * p) + (1 - p) * log(2 * (1 - p))),
            abs=1e-14,
        )
        assert p == pytest.approx(0.5 + 0.25 * int(t))
    # Per-answer tolerance 1e-6 relative to a pilot contrast k/9,
    # and 0.0005 on each material clock rate, with the short branch fixed.
    a = asin(0.001) / 6
    bound = ((pi / 4 + a) / (pi / 4 - a)) ** 2 * (1 + 18e-6) / (1 - 18e-6)
    assert 1.000885 < bound < 1.000886
