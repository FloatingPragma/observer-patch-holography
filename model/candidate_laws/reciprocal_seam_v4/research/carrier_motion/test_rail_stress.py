"""Independent angular, frequency and impulse checks on the occupied contact copies."""

import json
from fractions import Fraction as F
from itertools import product
from math import acos, hypot, pi, sin, sqrt

import numpy as np
import pytest

from . import rail_stress as m


def saved():
    return json.loads((m.HERE / "rail_stress.json").read_text())


def test_replay_and_declared_source():
    d = m.make()
    assert d == saved()
    assert d["control_response"]["BK"] == d["control_response"]["DL"] == ["0"] * 3
    assert len(d["settings"]) == 9
    assert d["GA_screen"] == {
        "preparations": 9,
        "including_parked": 18,
        "active_minus_parked": 1,
        "first_gap": "11/9",
        "two_increment_gap": "4/9",
        "ratio_gap": "349/83700",
    }
    # Offset and common gain cancel using two increments.
    calibrated = set()
    for a in d["settings"]:
        for values in [a["parked_GA"], [z[0] for z in a["outside"]]]:
            x, y = map(F, values)
            e0 = F(5, 2)
            e1 = e0 - 3 * x
            e2 = e1 - 3 * y
            calibrated.add((e2 - e1) / (e1 - e0))
    assert len(calibrated) == 18
    for v in d["settings"]:
        assert F(v["first_moment_in_u"]) == -F(v["work"])
        assert abs(v["first_moment"] + m.U * v["t"] / 27) < 1e-12
        assert v["comparison"]["inferred_flux"] == 8 + v["s"]
        assert v["comparison"]["held_BC_error"] < 4e-8


def test_axial_counter_and_wrong_polarization():
    d = saved()
    for raw in d["trits"]:
        X = m.survey(raw, True)
        np.testing.assert_allclose(
            X, [2 * m.U, 2 * m.U, 4 * m.U, 4 * m.U], atol=4e-8, rtol=0
        )
    # No quarter turns means real colour one against conjugate analysers.
    P = m.spectrum()
    np.testing.assert_allclose((P - P.conj())[:, 0, 0], 0, atol=1e-14)
    raw = d["trits"][0]
    raw["CD"][8] += 1000
    with pytest.raises(ValueError, match="held polarimeter"):
        m.survey(raw)
    # A coherent reversed bearing passes the per-port calibration but fails the survey.
    raw = d["trits"][1]
    raw["AG"] = [-v for v in raw["AG"]]
    assert abs(m.survey(raw)[0]) < 1e-12


def test_line_lattice():
    for v in saved()["settings"]:
        s = v["s"]
        e = 8 + s
        g = pi / 4
        for name, delta in [("DE", (1 - 2 * e) / 216), ("DL", 0), ("BC", (e + 2) / 27)]:
            r = hypot(g, delta)
            counts = v["launch_lines"][name]
            for j, k in enumerate(counts, start=1):
                assert abs(k / m.GRID - (g * sin(j * r) / r) ** 2) < 0.51 / m.GRID
        # Bound both recovered ratios and the positive integral flux by monotonicity.
        for flags in product([-0.5, 0.5], repeat=4):

            def phase(label, i, v=v, flags=flags):
                p, q, _ = v["launch_lines"][label]
                return acos(sqrt((q + flags[i + 1]) / (4 * (p + flags[i]))))

            de, dl = phase("DE", 0), phase("DL", 2)
            assert abs(de / dl - v["comparison"]["D_ratio"]) < 4e-7
            assert abs(108 * sqrt(de**2 - dl**2) + 0.5 - e) < 0.0004


def test_difference_impulse_from_faces():
    p = m.fr.outside.Panel()
    graph = p.chart
    j = {p.pairs[0]: 4, p.pairs[1]: -4}
    # Compute the exact incidence product with a single orientation per edge.
    weight = {}
    for area, boundary in zip(graph.area, graph.boundary, strict=True):
        circulation = sum(j.get(d, 0) - j.get(d[::-1], 0) for d in boundary)
        for a, b in boundary:
            key = tuple(sorted([a, b]))
            weight[key] = weight.get(key, F()) - F(
                (1 if a < b else -1) * circulation, 9 * area
            )
    active = {k: v for k, v in weight.items() if v}
    assert len(active) == 16
    assert set(map(abs, active.values())) == {F(4, 9), F(8, 9), F(4, 3)}
    assert active == {(a, b): F(v) for a, b, v in saved()["after_return_changed_links"]}
