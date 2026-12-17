"""Check the inverse with missing interior logs, source variation and inconsistent panels."""

import json
from fractions import Fraction as F

import pytest
import sympy as sy

from . import rail_collar as rc
from .rail_motion import read


def test_receipt_and_controls():
    r = json.loads(json.dumps(rc.make()))
    assert r == read("rail_collar")
    assert [r["held_central_values_per_panel"], r["held_link_changes_per_panel"]] == [
        480,
        800,
    ]
    assert {row["unmasked_max_norm_gap"] for row in r["panels"].values()} == {"1/81"}
    assert r["outer_links"] == 153
    for row in r["additional_BK_checks_including_outer_pilot"]:
        t = row["launch"]
        assert F(row["change_each"]) == F(t * (3898 + t), 59049)


def test_two_visits_without_any_other_input():
    c = rc.Cut()
    g = c.graph
    e = c.opening([0] * 11)
    # Add a nonintegral launch, including outer edges, beyond the preparation dictionary.
    for i in range(len(g.boundary)):
        for d in g.boundary[i]:
            rc.fb.add(e, d, F((13 * i) % 19 - 9, 23))
    full = c.follow(e)
    visible = set(c.read_edges)
    records = [
        ({d: f[d] for edge in visible for d in [edge, edge[::-1]]}, None)
        for f, _ in full[:3]
    ]
    packets = c.surface(records)
    for key, v in c.views.items():
        data = packets[key]
        m = v.invert(data)
        assert m == sy.Matrix([sum(e[d] for d in g.boundary[i]) for i in range(17)])
        assert c.forecast(m, data[:36, :])[:, 3] == sy.Matrix(full[4][1][:6])
        # The eighteenth equation is a held check. Even quantized mode must reject this fault.
        fault = data.copy()
        fault[53] += 1
        for rounded in (True, False):
            with pytest.raises(ValueError, match="crossing"):
                v.invert(fault, rounded)
        with pytest.raises(ValueError, match="integer curls"):
            v.invert(data, True)
    records[0][0][next(iter(visible))] += 1
    with pytest.raises(ValueError, match="opposite"):
        c.surface(records)


def test_left_inverse_exact_on_basis_and_a_missing_row():
    c = rc.Cut()
    assert max(F(len(c.graph.boundary[i]), 9 * c.graph.area[i]) for i in c.outer) == F(
        2, 3
    )
    assert c.drive[:6, :].is_zero_matrix
    for v in c.views.values():
        assert v.independent == list(range(17))
        forward = sy.eye(17)[v.f, :].col_join((c.mass.inv() * c.step)[v.f, :])
        reader = v.reader[:, 36:]
        assert reader * forward == -c.mass
        both = [*range(8), *range(9, 17)]
        blind = forward[both, :].nullspace()
        assert len(blind) >= 1 and any(forward * blind[0])
        assert not any(forward[both, :] * blind[0])


def test_integer_opening():
    c = rc.Cut()
    for word, turns in [
        ([0] * 10, rc.ZERO),
        ([F(1, 2)] * 11, rc.ZERO),
        ([0] * 11, [1] * 18),
    ]:
        with pytest.raises(ValueError, match="integer"):
            c.opening(word, turns)
