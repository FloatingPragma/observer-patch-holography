"""Test the finite comparisons independently of any v4 geodesic claim."""

import json
from math import pi

import numpy as np
import sympy as sp

from . import radar_clock as r


def test_exact_lists():
    s = sp.sqrt(5)
    a, b = 5 + s, (5 + 3 * s) / 2
    target = sp.Matrix([0] * 3 + [a, b, b, a, b, a])

    def site(k):
        x = r.POINTS[k]
        return list(map(int, x)) + r.row(x)

    sites = sp.Matrix([site(k) for k in r.STATIONS])
    assert sites.rank() == 6
    assert (
        sites.col_join(
            sp.Matrix([[0] * 3 + list(x) for x in (r.sr.DIAG, r.sr.OFF)])
        ).rank()
        == 8
    )
    for ns, chords, weights in [
        (r.STATIONS, r.CHORDS, r.TWO),
        ("13456XYW", ["12"], r.ONE),
    ]:
        matrix = sp.Matrix(
            [site(k) for k in ns] + [[0] * 3 + r.row(r.line(k)) for k in chords]
        )
        coeff, free = matrix.T.gauss_jordan_solve(target)
        assert not free.rows
        np.testing.assert_allclose(np.array(coeff, float).ravel(), weights, rtol=1e-14)
    for keys, vectors, weights in [
        (r.CLOCKS, [r.POINTS[k] for k in r.CLOCKS], r.TIPS),
        (r.FOUR, [r.line(k) for k in r.FOUR], r.CROSS),
    ]:
        assert len(keys) == 4
        coeff, free = sp.Matrix([r.row(v) for v in vectors]).T.gauss_jordan_solve(
            target[3:, :]
        )
        assert not free.rows
        np.testing.assert_allclose(np.array(coeff, float).ravel(), weights, rtol=1e-14)
    data = json.loads(r.OUT.read_text())
    actual = r.report()
    for key in (
        "manifest",
        "direct_det",
        "visible_tip_sets",
        "visible_chord_sets",
        "minimum_with_clocks",
    ):
        assert json.loads(json.dumps(actual[key])) == data[key]
    assert actual["direct_det"] == "44 + 20*sqrt(5)"
    assert actual["visible_tip_sets"] == [tuple(r.CLOCKS)]
    assert len(actual["visible_chord_sets"]) == 4
    sets = actual["minimum_with_clocks"]
    assert len(sets[r.LAYOUT]) == 33 and r.CHORDS in sets[r.LAYOUT]
    assert len(sets[r.LAYOUT + "4W"]) == 8 and ("12",) in sets[r.LAYOUT + "4W"]


def test_ambiguity_and_recovery():
    saved = json.loads(r.OUT.read_text())["controls"]
    data = r.cases()
    hidden, moving = data["hidden"], data["motion"]
    for channel in ("clocks", "echo"):
        assert hidden[channel] == moving[channel]
    assert hidden["proper"] != moving["proper"]
    assert abs(hidden["lap"] - 30 - 12 * r.S) < 1e-12
    assert abs(hidden["assumed_free"]) < 1e-12
    ds = data["de_sitter"]
    assert abs(ds["assumed_free"] + 3) < 1e-12 and abs(ds["scalar"] - 6) < 1e-11
    assert abs(ds["optical"] + 6) < 1e-11
    assert len(r.slopes()) == 22
    for key, obs in data.items():
        raw = {k: obs["echo"][k] for k in r.slopes()}
        ans = r.curvature(raw, obs["proper"])
        assert ans["reciprocity"] is None
        assert abs(ans["scalar"] - obs["physical_scalar"]) < 1e-11
        assert abs(ans["area"] + 2 * pi * obs["physical_scalar"] / 15) < 1e-11
        for k in ("one", "four", "lap"):
            assert abs(ans["lap"] - obs[k]) < 1e-11
        assert abs(ans["area"] - saved[key]["area"]) < 1e-11
        raw["31"] = obs["echo"]["31"] + 0.125
        assert abs(r.curvature(raw, obs["proper"])["reciprocity"] - 0.125) < 1e-12


def test_error_propagation():
    table = r.errors()
    for key, high in [("half_echo", 834), ("proper", 286)]:
        assert high - 1 < sum(map(abs, table[key].values())) < high
    obs = r.cases()["anisotropic"]
    a, b = table.values()
    predicted = sum(w * obs["echo"][k] for k, w in a.items()) + sum(
        w * obs["proper"][k] for k, w in b.items()
    )
    assert abs(predicted - obs["area"]) < 1e-11
