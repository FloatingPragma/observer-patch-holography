"""Reconstruct the chart from the intervening experiments."""

import json
from itertools import combinations

import pytest

from . import pilot as p
from . import survey as s


def check(current, frozen):
    if isinstance(current, dict):
        assert current.keys() == frozen.keys()
        for k, v in current.items():
            check(v, frozen[k])
    elif isinstance(current, (tuple, list)):
        for x, y in zip(current, frozen, strict=True):
            check(x, y)
    elif isinstance(current, float):
        assert current == pytest.approx(frozen, abs=2e-12, rel=0)
    else:
        assert current == frozen


def test_pilot():
    trial = p.report()
    check(trial, json.loads((s.HERE / "pilot.json").read_text()))
    count = 0
    for row in trial["panels"]:
        path = row["sites"]
        if len(path) == 4:
            unit = row["period"]
            assert row["pilot"][12 * unit] == pytest.approx(1, abs=1e-12)
            assert max(row["pilot"][unit : 12 * unit : unit]) < 0.99
        for hit in row["results"]:
            assert hit["response_first"] == hit["joint_first"]
            assert abs(hit["contrast_at_joint"]) > 0.0607
            assert hit["visits"] == abs(
                path.index(hit["mirror"]) - path.index(row["sender"])
            )
            count += 1
    assert count == 52


def test_survey():
    trial = s.report()
    check(trial, json.loads((s.HERE / "survey.json").read_text()))
    rows = trial["returns"]
    d = s.infer(rows)
    assert len(d) == 210 and len(rows) == 678
    assert sum(r[-1] == d[s.BASE + r[0][0], s.BASE + r[0][-1]] for r in rows) == 264
    for route, start, period, mark, joint, change, prob, delta, visits in rows:
        assert start <= mark <= joint == change
        assert change - start == period * visits
        assert visits == len(route) - 1
        assert abs(delta) > 0.000216 and prob > 5.69e-8
    assert {r[-1] for r in rows if r[0][0] == 1118 and r[0][-1] == 1119} == {1, 5, 9}
    assert d[p.A1, p.F1] == d[p.F1, p.A1] == 1
    fits = trial["integer_charts"]
    assert len(fits) == 16
    assert {tuple(f[trial["sites"].index(1112)]) for f in fits} == {
        (0, 1, 2),
        (0, 2, 1),
    }
    for f in fits:
        for i, j in combinations(range(15), 2):
            assert s.distance(f[i], f[j]) == trial["distance"][i][j]
