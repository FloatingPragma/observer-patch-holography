"""Full-word event, generator and independent moment checks."""

import json
from itertools import combinations
import sympy as s

from . import action_second as m

F = s.Rational
pair = m.h.m


def test_single_frame_joint_effect_all_singlets():
    v, g, odd = pair.panel()
    left, eye = g.inv() * v.T, s.eye(5)
    for edges in m.MATCHINGS:
        mask = s.diag(*[int(all(w[j] == w[j + 1] for j in edges)) for w in pair.WORDS])
        event = left * mask * v
        even = eye
        for j in edges:
            even = even * (eye - odd[j])
        assert even.trace() == 1 and 3 * event == even
        for i, j in combinations(edges, 2):
            assert odd[i] * odd[j] == odd[i] + odd[j] - eye + 3 * event
        # Check both moments including the nonadjacent complement on A.
        cost = sum((odd[j] for j in edges), s.zeros(5))
        assert cost**2 == (
            3 * cost - 2 * eye + 6 * event
            if len(edges) == 2
            else 5 * cost - 6 * eye + 18 * event
        )


def test_exact_inverse_and_actual_timing():
    _, g, a, b, ref, x, table, _ = m.h.experiment()
    odd = pair.panel()[2]
    rows = m.moment_rows(g, a, b, odd)
    norm, o, middle, inner, d = (table[i, :] for i in range(5))
    a2, b2 = rows[0, :], rows[1, :]
    assert 36 * d == -37 * norm - 8 * o - 82 * middle + 47 * inner + 35 * a2
    assert 81 * d == -57 * norm - 158 * o + 78 * middle - 43 * inner + 35 * b2
    assert 27 * d == -15 * norm + 66 * middle - 37 * (2 * o + inner) - 12 * a2 + 17 * b2
    data = json.loads(m.OUT.read_bytes())
    assert data == m.report()
    assert data["replacement_determinants"] == ["-9/16", "-81/64"]
    for dial, rec in data["held_preparations"].items():
        t = F(dial)
        r = ref + t * x
        assert rec["predicted_012"] == [rec["observed_012"]] * 3
        assert F(rec["observed_012"]) == F(1, 17) - F(7, 9) * t
        for k, (turn, edges) in enumerate(zip((a, b), m.MATCHINGS, strict=True)):
            cost = sum((odd[j] for j in edges), s.zeros(5))
            moment = s.expand(s.trace(cost**2 * r))
            mean = s.expand(s.trace(cost * r))
            assert moment == F(rec["second_moments"][k])
            assert mean == F(rec["means"][k])
            assert moment - mean**2 == F(rec["variances"][k])
            assert moment == (
                F(22, 17) - F(4, 5) * t if k == 0 else F(69, 17) - F(9, 5) * t
            )
            r = pair.canon(turn * r * g.inv() * turn.H * g)
        assert r == ref + t * x
    control = data["outside_sweep_family"]
    assert control["observed_012"] == "1"
    assert control["predicted_012"] == ["43/54", "47/81", "13/27"]
