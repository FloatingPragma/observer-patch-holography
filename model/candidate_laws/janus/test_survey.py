"""Regress the complete word counts, curvature identities and two held-out schedules."""

from fractions import Fraction as F
from itertools import product
import json
import math

from . import law
from .survey import audit, collect, fisher, tensor


def test_survey_results():
    actual = json.loads(json.dumps(audit.analyze()))
    saved = json.loads((audit.ROOT / "results.json").read_text())

    def same(a, b):
        if isinstance(a, dict):
            return a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
        if isinstance(a, list):
            return all(same(x, y) for x, y in zip(a, b, strict=True))
        if isinstance(a, float):
            return math.isclose(a, b, abs_tol=1e-13, rel_tol=1e-13)
        return a == b

    assert same(actual, saved)
    assert actual["complete_runs"] == 9216
    assert actual["interval_proof"]["positive_coefficients"] == [18, 32, 49]
    branch = actual["local_ceiling"]
    assert branch["transverse_coefficients"] == [68, 68]
    assert max(branch["example"]["score_hessian"]) < 0
    assert branch["example"]["score"] < branch["example"]["uniform_score"]
    comparison = actual["single_reference"]
    assert comparison["ratio"] < 1 < comparison["target"]
    assert comparison["minimum_common_error"] > 0.216
    unit, ref, balanced, rare = actual["curvature_checks"]
    assert ref["area_coefficient"] < 0 < rare["area_coefficient"]
    assert unit["objective_second"] > 0 and ref["objective_second"] > 3
    assert balanced["area_coefficient"] < 0


def test_tensor_and_symmetric_formula_agree():
    for h, z in product((F(1, 6), F(1, 2), F(1, 100), F(1)), (F(1, 2), F(1, 3))):
        r, dr, ddr, _ = fisher.curvature(h, z)
        assert tensor.full((0, 0, z), (0, 0, 1), h) == (r, dr)
        assert tensor.quadratic((0, 0, z), (0, 0, 1), h) == (r, dr, ddr)
        if h == 1:
            assert (r, dr, ddr) == (F(3, 2), 0, 0)
    assert fisher.curvature(F(1, 6), 0)[:3] == (F(3, 2), 0, -F(592, 1125))
    for point, axis in [((F(2, 5), 0, 0), (1, 0, 0)), ((0, F(1, 2), 0), (0, 1, 0))]:
        assert tensor.full(point, axis) == (F(3, 2), 0)


def test_later_replies_in_other_schedules():
    for setting in collect.SETTINGS:
        words = json.loads((audit.ROOT / f"{setting}.json").read_text())["words"]
        q, r = map(int, setting)
        for (i, arm), order in product(enumerate(collect.ARMS), (0, 1)):
            f, g = 1 + (i % 2), 1 + (i // 2)
            u, v = (11, 4) if order else (0, 1)
            start = list(law.opening(20, 321))
            for h, slots in enumerate((((1, f), (q, u)), ((1, g), (r, v)))):
                start[h] = int(arm[h]), slots + start[h][1][2:]
            _, books, _, clocks = law.run(0, tuple(start), order=order)
            final = books[19][-1]
            assert all(row[-1] == final for row in books)
            pages = [final[0][0][0], final[1][0][0], final[0][0][1], final[1][0][1]]
            assert [p.q for p in pages] == [1, 1, q, r]
            for h, first in ((4, 5), (12, 6)):
                assert clocks[h][first - 1] == first
                assert collect.delivered(books[h][first - 4]) == pages[:3] + [None]
                assert collect.delivered(books[h][first - 3]) == pages
            word = "".join("+-"[a < 0] for p in pages for a in (p.x, p.y, p.w))
            idx = (((i * 2 + f - 1) * 2 + g - 1) * 12 + u) * 12 + v
            assert words[idx] == word
