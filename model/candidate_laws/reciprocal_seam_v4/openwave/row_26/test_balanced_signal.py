"""Check the saved two-copy readings against free action, amplitudes and controls."""

from collections import defaultdict
from fractions import Fraction as F
import json
from math import hypot, pi, sin

import numpy as np
import pytest

from . import balanced_signal as bs


def routes():
    return json.loads(bs.OUT.read_text())["trials"]


def test_held_detector():
    saved = json.loads(bs.OUT.read_text())
    assert (
        saved["manifest"]
        == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    assert saved["source_contacts"] == list(bs.pw.PAIRS)
    assert saved["exchange_angle"] == pytest.approx(pi / 4, abs=1e-13)
    assert saved["price_unit"] == pytest.approx(1 / 108, abs=1e-13)
    assert [(r["t"], r["u"]) for r in routes()] == [
        (0, 0),
        (1, 0),
        (-1, 0),
        (2, 0),
        (0, -2),
        (0, 2),
    ]
    for r in routes():
        t, u = r["t"], r["u"]
        for mode in ("active", "parked"):
            old = r[mode]
            new = bs.trial(t, u, mode == "active")
            assert old.keys() == new.keys() | {"predicted"}
            for k, v in new.items():
                if k == "initial_hop_odd":
                    np.testing.assert_allclose(old[k], v, rtol=0, atol=1e-13)
                elif isinstance(v, float):
                    assert old[k] == pytest.approx(v, abs=1e-13)
                else:
                    assert old[k] == v
            final = t if mode == "active" else t + 2
            last = u if mode == "active" else u + F(4, 27)
            assert F(old["last"]) == last
            assert F(old["field_if_moved"]) == (1 - 2 * final + last) * F(1, 108)
            d = (1 - 2 * final) / 216
            g = pi / 4
            w = hypot(g, d)
            hop = (g * sin(w) / w) ** 2
            odd = 0.5 - d * hop / g
            np.testing.assert_allclose(
                [old[k] for k in ("hop", "odd", "two", "sum_changes")],
                [hop, odd, (g * sin(2 * w) / w) ** 2, float(last) * hop / 108],
                rtol=0,
                atol=1e-13,
            )
        assert r["active"]["source_cost"] == ["0"] * 6
        assert r["parked"]["source_cost"] == []


def test_action_and_sharp_currents():
    # Independent raw b recurrence and Euler difference on the supplied chart.
    for r in routes():
        t, u = r["t"], r["u"]
        p, _, e, pairs, bk = bs.prepare(t, u)
        g = p.chart
        q = defaultdict(F)
        for d in e:
            q[d] = -e[d]
        x = defaultdict(F)
        flux = [F()] * len(g.area)
        for n in range(4):
            if n in (0, 3):
                sign = 1 if n == 0 else -1
                for edge, j in zip(pairs, [4, -4, 4], strict=True):
                    assert e[edge] == -sign * F(j, 2)
                    assert (
                        flux[g.index[edge]] / g.area[g.index[edge]]
                        == flux[g.index[edge[::-1]]] / g.area[g.index[edge[::-1]]]
                    )
                    bs.fr.outside.add(e, edge, sign * j)
            assert str(e[bk]) == r["active"]["BK"][n]
            assert e[bk] == [-2 - t - 2 * u, -1 - F(5, 3) * u, t - u, t][n]
            # K^T K x = C^T (9A)^−1 C x. Subtract the known jump
            # separately so the electric input is the pre-release one.
            grad = defaultdict(F)
            for i, bd in enumerate(g.boundary):
                y = sum(x[d] for d in bd) / (9 * g.area[i])
                assert flux[i] == -3 * g.area[i] * y
                for d in bd:
                    bs.fr.outside.add(grad, d, y)
            current = defaultdict(F)
            if n in (0, 3):
                for d, j in zip(pairs, [4, -4, 4], strict=True):
                    bs.fr.outside.add(current, d, j if n == 0 else -j)
            xx = defaultdict(F)
            for d in e:
                xx[d] = x[d] + e[d]
                assert xx[d] - 2 * x[d] + q[d] == current[d] - grad[d]
            q, x = x, xx
            if n < 3:
                e, flux = bs.pw.iw.wave.advance(g, e, flux)


def test_identical_local_detector_can_miss_opposite_work():
    base, flip, _, _, minus, plus = [x["active"] for x in routes()]
    assert base["hop"] == pytest.approx(flip["hop"], abs=1e-13)
    assert base["odd"] + flip["odd"] == pytest.approx(1, abs=1e-13)
    assert base["exchange"] < 0 < flip["exchange"]
    for key in ("hop", "two", "odd", "exchange"):
        assert base[key] == minus[key] == plus[key]
    assert minus["sum_changes"] < -0.00925 < 0.00925 < plus["sum_changes"]
    assert abs(base["sum_changes"]) < 1e-13
    # A midpoint applied as a different comparison changes the actual odd reading.
    assert abs(minus["odd"] - flip["odd"]) > 0.0058


def test_incident_pairs_fix_price():
    p, _, _, pairs, bk = bs.prepare(0)
    g = p.chart
    rows = json.loads(bs.OUT.read_text())["incidence_triplets"]
    for group, d in zip(rows, pairs + [bk], strict=True):
        assert group == bs.incidence_witness(g, d)
        assert tuple(group[0]) == d
        assert len(group) == 3 and all(
            tuple(v) in g.boundary[g.index[d]] for v in group
        )
        assert len({g.index[d]} | {g.index[b, a] for a, b in group}) == 4


def test_forward_prediction_and_degenerate_calibration():
    rows = routes()
    calibration = rows[0]["active"]
    weights = bs.inverse_weights(calibration)
    assert weights == (1, 1)
    assert calibration["raw_face_pairs"][:2] == [["6", "3"], ["241/27", "160/27"]]
    with pytest.raises(ValueError, match="dependent pilots"):
        bs.inverse_weights(rows[2]["active"])
    for row in rows:
        for name in ["active", "parked"]:
            data = row[name]
            raw = data["raw_face_pairs"]
            pred = bs.forecast(raw, data["initial_hop_odd"], weights)
            for key, v in pred.items():
                assert v == pytest.approx(data[key], abs=1e-13)
                assert v == pytest.approx(data["predicted"][key], abs=1e-13)
            if name == "active":
                a, b = map(F, raw[0])
                assert 4 * a - b - 21 == 4 * row["t"]
                assert 51 - 8 * a - b == 4 * row["u"]
    # (1,1) and (3/4,1/2) both pass the first free write,
    # but the latter fails an independent material comparison.
    wrong = bs.forecast(
        calibration["raw_face_pairs"],
        calibration["initial_hop_odd"],
        (F(3, 4), F(1, 2)),
    )
    assert abs(wrong["odd"] - calibration["odd"]) > 0.001


def test_contrast_energy_from_independent_difference_wave():
    p, _, _, pairs, bk = bs.prepare(0)
    g = p.chart
    e = defaultdict(F)
    b = [F()] * len(g.area)
    for d, j in zip(pairs, (4, -4, 4), strict=True):
        bs.fr.outside.add(e, d, j)
    for _ in range(3):
        e, b = bs.pw.iw.wave.advance(g, e, b)
    for d, j in zip(pairs, (4, -4, 4), strict=True):
        bs.fr.outside.add(e, d, -j)
    assert e[bk] == -2
    # Each electric square once, including boundary edges with only one surveyed face.
    energy = (
        sum(x * x for x in e.values()) / 2
        + sum(
            (b[i] ** 2 - b[i] * sum(e[d] for d in bd) / 3) / g.area[i]
            for i, bd in enumerate(g.boundary)
        )
    ) / 108
    assert (
        energy
        == F(24607, 59049)
        == F(json.loads(bs.OUT.read_text())["difference_energy"])
    )
    for case in routes():
        assert bs.contrast(case["active"], case["parked"]) == energy
