"""Separate a response at two writes from transport on a repeated extension."""

from itertools import product
import json

import numpy as np

from . import directional_kick as d


def test_survey_and_bound():
    art = json.loads(d.OUT.read_bytes())
    src = json.loads(d.b.sg.INPUT.read_bytes())
    assert art["manifest"] == src["manifest"] == d.b.sg.PIN
    assert art["ports"] == [0, 1, 8, 1, 0, 1, 8]
    assert art["owners"] == src["sources"][0]["path"][-8:]
    x = np.array(art["slots"])
    assert np.all(x[4:] - x[:-4] == [-1, 2, -1])
    assert np.all((x[4] - x[0]) @ d.RESERVED.T == 0)
    assert np.all(x[:, 1] == np.arange(8) // 2)
    paths = d.signed_steps(src["sources"], json.loads(d.PORTS.read_bytes()))
    assert paths == art["paths"] and len(paths) == 9
    for path in paths:
        y = np.cumsum(path["steps"], axis=0)
        assert np.ptp(np.r_[0, y.sum(axis=1)]) == 1
    four = np.array([p["central_four"] for p in paths])
    assert np.all(four.sum(axis=1) == 0)
    assert np.any(np.cross(four[0], four[1]))


def test_three_kicks_and_inversion():
    old = json.loads(d.OUT.read_bytes())
    new = d.report()
    assert len(new["panels"]) == 4
    for case, prior in zip(new["panels"], old["panels"], strict=True):
        assert case["f"] == prior["f"]
        p = case["transfer"]
        gap = case["held_half_gap"]
        for i, sign in enumerate((1, -1)):
            panel = case["branches"][i]
            matrix = np.array(panel["response"])
            singular = np.array(panel["singular"])
            assert singular.min() > 0.001675 > 3 * 8 * d.b.EPS / np.sin(d.ANGLE)
            assert np.max(abs(matrix - matrix.T)) > 0.021
            saved = prior["branches"][i]
            np.testing.assert_allclose(matrix, saved["response"], atol=1e-12, rtol=0)
            for control in panel["controls"]:
                np.testing.assert_allclose(
                    control["odd"], control["expected"], atol=1e-12, rtol=0
                )
                assert np.linalg.norm(control["odd"]) > 0.01
            t = case["forecasts"][i]
            assert abs(t["slope"] - matrix[1, 1]) < 1e-12
            assert abs(t["half_gap"] - sign * gap) < 1e-12
            assert abs(t["curvature"] - sign * p / np.sin(gap)) < 1e-9
            plus, minus = [z["seat4"][1] for z in panel["quarter_turn"]["stops"]]
            for r, s, u in product((-d.b.EPS, d.b.EPS), repeat=3):
                y = np.sqrt(case["two_hops"] + r)
                z = 2 * (plus + s - minus - u)
                assert abs((y**2 + z**2) / (2 * z) - t["curvature"]) < 0.00014


def test_transverse_pitch_content():
    art = json.loads(d.OUT.read_bytes())
    x = np.array(art["slots"])
    # x_j grows linearly per cell plus a two-cell-periodic part.
    a = (x[4] - x[0]) / 2
    offsets = x - ((np.arange(8) - 1) // 2)[:, None] * a
    np.testing.assert_array_equal(offsets[4:], offsets[:4])
    for q in d.RESERVED:
        np.testing.assert_allclose(x @ q, offsets @ q)
        w = np.exp(1j * d.TEST_ANGLE * (x @ q))
        np.testing.assert_allclose(w[:4], w[4:])
        assert abs(np.exp(1j * d.TEST_ANGLE * (a @ q)) - 1) < 1e-15
