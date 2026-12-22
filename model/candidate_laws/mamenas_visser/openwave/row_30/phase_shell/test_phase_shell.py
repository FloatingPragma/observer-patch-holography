"""Checks for the free-intercept inference and the enrolled source record."""

import json
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from .__main__ import overlaps, run, slope_enclosure, squared_phase


def independent_lp(boxes):
    # Variables (slope, intercept); both inequalities for each rectangle.
    matrix, bound = [], []
    for (x0, x1), (y0, y1) in boxes:
        matrix.extend(([-x1, -1], [x0, 1]))
        bound.extend((-y0, y1))
    # An unscaled HiGHS feasibility tolerance of 1e-7 exceeds some native
    # vertical gaps. Express both sides in the same finer numerical units.
    scale = 1024
    solutions = [
        linprog(
            [sign, 0],
            A_ub=np.asarray(matrix) * scale,
            b_ub=np.asarray(bound) * scale,
            bounds=[(0, None), (None, None)],
            options={"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10},
        )
        for sign in (1, -1)
    ]
    return [sol.x[0] for sol in solutions] if all(sol.success for sol in solutions) else None


def exact_vertices(boxes):
    """Independently intersect every pair of boundary lines with rational arithmetic."""
    lines = [(-1, 0, 0)]
    for (x0, x1), (y0, y1) in boxes:
        lines.extend(((-Fraction(x1), -1, -Fraction(y0)), (Fraction(x0), 1, Fraction(y1))))
    values = []
    for (a, b, c), (d, e, f) in combinations(lines, 2):
        det = a * e - b * d
        if not det:
            continue
        slope, intercept = Fraction(c * e - b * f, det), Fraction(a * f - c * d, det)
        if all(x * slope + y * intercept <= z for x, y, z in lines):
            values.append(slope)
    return float(min(values)), float(max(values))


def test_gate_free_intercept_against_independent_linear_program():
    rng = np.random.default_rng(21230)
    for _ in range(100):
        slope, intercept = rng.uniform(0.1, 3), rng.uniform(-2, 2)
        x = np.arange(5) + rng.uniform(-0.04, 0.04, 5)
        y = intercept + slope * x
        cases = [[((v - 0.03, v + 0.02), (w - 0.08, w + 0.04)) for v, w in zip(x, y, strict=True)]]
        cases.append([*cases[0][:-1], ((3.96, 4.01), (y[-1] + 2, y[-1] + 3))])
        for boxes in cases:
            found = slope_enclosure(boxes)
            expected = independent_lp(boxes)
            if found is None or expected is None:
                assert found is expected is None
            else:
                np.testing.assert_allclose(found, expected, atol=2e-10)
    assert slope_enclosure([((0, 0), (0, 1)), ((0, 0), (2, 3))]) is None


def test_raw_moving_tapes_discriminate_after_refitting_all_intercepts():
    source = json.loads(Path(__file__).with_name("results.json").read_text())
    rows = run()["summary"]
    assert len(rows) == len(source["summary"]) == 6
    for row in rows:
        for name in ("guide", "onsite"):
            rec = row[name]
            assert "0" not in rec["held_q_E_99"]
            boxes = [
                (squared_phase(band["q"]), squared_phase(band["E"])) for band in rec["held_q_E_99"].values()
            ]
            np.testing.assert_allclose(rec["sine_squared_slope_99"], independent_lp(boxes), atol=2e-10)
            np.testing.assert_allclose(
                rec["sine_squared_slope_99"], exact_vertices(boxes), atol=2e-11, rtol=0
            )
            assert (name == "guide") == overlaps(rec["sine_squared_slope_99"], row["standing_cos_2g_99"])
        assert row["onsite"]["sine_squared_slope_99"][1] < 0.000013
        assert row["guide"]["sine_squared_slope_99"][0] > 0.99027
        if row["sites"] == 32:
            assert row["guide"]["ordinary_squared_slope_99"][1] < 0.996
