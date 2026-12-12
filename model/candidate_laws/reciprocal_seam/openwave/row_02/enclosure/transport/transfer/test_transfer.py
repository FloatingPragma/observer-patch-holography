"""Check the source account against the vacancy and direct route."""

from fractions import Fraction as F
import json
from . import measure as m


def test_accounts():
    d = json.loads(m.OUT.read_text())
    assert m.run() == d
    a = d["vacancy_delay_nine"]
    assert a["all_sites"] == a["field_only"]
    assert a["receiver_only"]["Y"] > a["all_sites"]["Y"] + 0.12
    assert d["rest_energy"] is None
    for key, gap in zip(("024", "015", "123"), (0, 1, -1), strict=True):
        case = d["cases"][key]
        assert case["vacancy_control"][2] == 0
        assert F(case["paths"]["return"]["field_work"]) == F(gap, 6)
        assert F(case["paths"]["direct"]["field_work"]) == F(gap + 1, 6)
        assert F(case["tests"]["return"]["9"]["0"]["phase"]) == F(-gap, 2)
