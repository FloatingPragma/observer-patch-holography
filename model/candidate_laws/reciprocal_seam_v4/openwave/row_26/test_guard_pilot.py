"""Cross-check the primitive current rule and a source-dependent exit test."""

from fractions import Fraction as F
import json

from . import guard_pilot as g


def test_bank():
    data = json.loads(g.OUT.read_text())
    assert data == g.read()
    for i in data["readings"]:
        for j in data["readings"]:
            assert F(i["squared"]) - F(j["squared"]) == 8 * (
                F(i["hits"]) - F(j["hits"])
            )
            assert F(i["five_owner_squared"]) - F(i["squared"]) == F(27, 2)
    assert (
        len({(r["all_guard_ports"], r["exterior_words"]) for r in data["readings"]}) > 3
    )


def test_pilot_controls():
    assert g.pilot(0) == g.pilot(6)
    assert g.meter(0, {4: F(1)})[0] == 0
    assert g.meter(6, {4: F(1)})[0] == 9
    for j in range(7):
        q = g.e.CHARGE_THIRDS[j]
        y, h = g.meter(j, g.pilot())
        assert y == q * q + 3 * q + F(9, 2)
        assert h == (F(1, 2) if q == 1 else 0)
    assert g.at_load(1, g.pilot()) == [F(69, 10), F(3, 10)]


def test_held_prediction():
    data = json.loads(g.OUT.read_text())
    a, b = data["ordinary"], data["held"]
    assert F(b["squared"]) - F(a["squared"]) == -F(1, 110)
    assert F(b["hits"]) - F(a["hits"]) == -F(1, 880)
    assert F(a["exit_given_hit"]) == F(34, 69) < F(679, 1377) == F(b["exit_given_hit"])
