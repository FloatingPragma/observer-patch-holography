"""Independent trigonometric and branch checks of the B clock comparison."""

from fractions import Fraction
from itertools import product
import json
from math import hypot, pi, sin

import numpy as np
import pytest

from . import wake_clock as wc


def test_reader_and_calibration():
    fresh = wc.report()
    saved = json.loads(wc.OUT.read_text())
    assert list(wc.STOPS) == saved["stops"] == [1, 129, 4097]
    assert fresh["eps"] == saved["eps"] == 0.0005
    for key in (
        "beat_ratio",
        "exchange_ratio",
        "AB_from_exchange",
        "AB_from_raw_ratio",
    ):
        np.testing.assert_allclose(saved[key], fresh[key], rtol=0, atol=2e-10)
    assert 0.9998605 < saved["beat_ratio"][0] < saved["beat_ratio"][1] < 0.9998616
    assert (
        0.999975
        < saved["exchange_ratio"][0]
        < 1
        < saved["exchange_ratio"][1]
        < 1.000025
    )
    assert saved["AB_from_raw_ratio"][1] < 0.112
    assert saved["AB_from_exchange"][0] < 0.499 < 0.501 < saved["AB_from_exchange"][1]
    for name, field in (("active", 0), ("parked", 2)):
        row = saved[name]
        for key in row:
            if key in ("AB_E", "BK_E") or row[key] is None:
                assert row[key] == fresh[name][key]
            else:
                np.testing.assert_allclose(
                    row[key], fresh[name][key], atol=2e-10, rtol=0
                )
        assert row["BK_E"] == str(field)
        np.testing.assert_allclose(row["before"], 0.5, rtol=0, atol=2e-10)
        if field == 0:
            assert row["AB_E"] == "0"
            np.testing.assert_allclose(row["reference"], 0.5, rtol=0, atol=2e-10)
        else:
            assert row["AB_E"] == "380/729" and row["reference"] is None
        g, d = pi / 4, (1 - 2 * field) / 216
        w = hypot(g, d)
        p = [(g * sin(n * w) / w) ** 2 for n in wc.STOPS]
        np.testing.assert_allclose(p, row["hops"], atol=2e-10, rtol=0)
        assert abs(0.5 - p[0] * d / g - row["odd"]) < 1e-12
        # Split the design allowance between synthetic observation and inversion.
        half = wc.EPS / 2
        for *shifts, delta in product((-half, half), repeat=4):
            decoded = wc.bounds(np.add(shifts, p), row["odd"] + delta, half + 1e-12)
            assert decoded["beat"][0] <= w <= decoded["beat"][1]
            assert decoded["exchange"][0] <= g <= decoded["exchange"][1]
        with pytest.raises(ValueError, match="branch"):
            wc.bounds(p, row["odd"], 0.01)


def test_reflected_detuning_and_position_counterfeit():
    fresh = wc.report()
    saved = json.loads(wc.OUT.read_text())
    for src in (fresh, saved):
        for side, copy, field in zip(
            ("active", "parked"), src["reflected"], (1, -1), strict=True
        ):
            assert copy["BK_E"] == field
            np.testing.assert_allclose(
                copy["hops"], src[side]["hops"], rtol=0, atol=2e-10
            )
            assert abs(copy["odd"] + src[side]["odd"] - 1) < 1e-12
    # Rescaling the parked generator to match the active beat still misses the sign.
    r, s = (1 / (54 * pi), -3 / (54 * pi))
    assert 0 < 1 / (1 + r * r) - 1 / (1 + s * s) < wc.EPS
    p = sin(hypot(pi / 4, 1 / 216)) ** 2 / (1 + s * s)
    assert 0.5 - p * s - fresh["active"]["odd"] > 0.011


def test_after_both_returns():
    saved = json.loads(wc.OUT.read_text())
    fresh = wc.matched()
    for key, value in fresh.items():
        if key != "after":
            np.testing.assert_allclose(value, saved["matched"][key], atol=2e-10, rtol=0)
    assert 0.9999991 < fresh["AB_ratio"][0] < 1 < fresh["AB_ratio"][1] < 1.0000009
    assert fresh["beat_ratio"][1] < fresh["AB_ratio"][0]
    lo, hi = fresh["AB_from_raw_ratio"]
    assert 0.1078 < lo < hi < 0.1114
    lo, hi = fresh["AB_from_exchange_ratio"]
    assert 0.4198 < lo < 0.4995 < 0.5005 < hi < 0.5788
    for i, t in enumerate((0, 2)):
        ref = saved["matched"]["after"][i]
        row = fresh["after"][i]
        assert ref["t"] == row["t"] == t and ref["u"] == row["u"] == 0
        assert ref["initial_AB_BK"] == row["initial_AB_BK"] == [str(-2 - t)] * 2
        assert ref["source_cost"] == row["source_cost"] == ["0"] * 6
        assert row["source_cost"] == wc.balanced_signal.trial(t, 0, True)["source_cost"]
        p, labels, e, pairs, bk = wc.balanced_signal.prepare(t, 0)
        ab = p.faces["homes"]["A"], bk[0]
        labels[bk[0]] = 2
        for edge in pairs:
            wc.wake.fr.release(p, edge, e, labels)
        flux = [Fraction()] * len(p.chart.area)
        for _ in range(3):
            e, flux = wc.wake.iw.wave.advance(p.chart, e, flux)
        # Raw magnetic flux b must be converted before evaluating the field work.
        z = [b / (3 * area) for b, area in zip(flux, p.chart.area, strict=True)]
        paid, _ = wc.balanced_signal.launch(p, labels, e, z, pairs)
        assert paid == ["0"] * 3
        for name, edge in (("AB", ab), ("BK", bk)):
            assert e[edge] == t and ref[name + "_E"] == row[name + "_E"] == str(t)
            for key, value in row[name].items():
                np.testing.assert_allclose(value, ref[name][key], atol=2e-10, rtol=0)
            hops, odd = wc.read(p, labels, e, edge)
            np.testing.assert_allclose(hops, row[name]["hops"], atol=2e-10, rtol=0)
            assert abs(odd - row[name]["odd"]) < 1e-12
        np.testing.assert_allclose(row["AB"]["hops"], 0.5, atol=2e-10, rtol=0)
        baseline = saved[("active", "parked")[i]]
        np.testing.assert_allclose(
            row["BK"]["hops"], baseline["hops"], atol=2e-10, rtol=0
        )
        assert abs(row["BK"]["odd"] - baseline["odd"]) < 1e-12


def test_two_link_holdout_and_reflected_launch():
    saved = json.loads(wc.OUT.read_text())["matched"]
    fresh = wc.matched()
    assert 0 < fresh["A6_clock_only_bound"] < 4.1e-6
    assert fresh["A6_contrast"] - 2 * wc.EPS > 0.0036
    first, second = fresh["after"]
    assert (
        first["travel"]["A6_prediction"][0] - second["travel"]["A6_prediction"][1]
        > 2 * wc.EPS
    )
    g = pi / 4
    for i, row in enumerate(fresh["after"]):
        t = 2 * i
        path = row["travel"]
        d = (1 - 2 * t) / 216
        for key, value in path.items():
            np.testing.assert_allclose(
                value, saved["after"][i]["travel"][key], rtol=0, atol=2e-10
            )
        reflected = wc.returned(1 - t)
        np.testing.assert_allclose(
            reflected["travel"]["A"], path["A"], rtol=0, atol=1e-13
        )
        assert abs(row["BK"]["odd"] + reflected["BK"]["odd"] - 1) < 1e-13
        assert path["A"][0] == 0
        hop = row["BK"]["hops"][0]
        assert abs(path["A"][1] - hop**2) < 1e-13
        low, high = path["A6_prediction"]
        exact, marked = wc.route(g, d)
        assert low < exact < high and abs(exact - path["A"][-1]) < 1e-13
        # Full marking reduces the vacancy to an alternating classical walk.
        law = np.array([1.0, 0.0, 0.0])  # K, B, A
        for j in [0, 1] * 3:
            law[j : j + 2] = np.array([[1 - hop, hop], [hop, 1 - hop]]) @ law[j : j + 2]
        assert abs(law[2] - marked) < 1e-13
        assert abs(marked - path["A6_marked_prediction"]) < 1e-6
        assert low - marked > 0.24
    # Second launch. A clock rescaling acts on both terms of both layers.
    panel, _, _, _, bk = wc.balanced_signal.prepare(2, 0)
    ab = panel.faces["homes"]["A"], bk[0]
    three = wc.wake.fr.pw.Sector([bk, ab], {ab[0]: 1, bk[0]: 2, bk[1]: 0}, [2, 2])
    assert sorted(sum(f * f for f in word) for word in three.fluxes) == [
        2,
        2,
        5,
        5,
        8,
        8,
    ]
    for layer in three.layers:
        spectrum = np.linalg.eigvalsh(three._generator(layer))
        assert np.ptp(spectrum) / 2 <= g + 3 / 108 + 1e-14
    for scale in fresh["AB_ratio"]:
        shifted, _ = wc.route(g * scale, -scale / 72)
        assert abs(shifted - second["travel"]["A"][-1]) <= fresh["A6_clock_only_bound"]
    assert 6 * (g + 2 / 72) * 0.82e-6 < 4.1e-6
