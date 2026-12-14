"""Hold out each of the three controls and check support ambiguity."""

from fractions import Fraction as Q
import json
import pytest

from . import weigh as m


def test_replay_and_attribution():
    r = m.run()
    assert r == json.loads(m.OUT.read_bytes())
    a, b = map(Q, r["delta_mu_over_R"])
    assert 0 < a < Q(1, 2000) < b
    assert a == Q("0.000499998") and b == Q("0.000500002")
    lwr, upr = map(Q, r["if_support_could_pay_whole_change"])
    assert lwr <= 0 < upr and r["v4_excitation_mass"] is None
    for name, h in [("blank", Q(9, 1000)), ("loaded", Q(1, 100))]:
        lo, hi = m.infer(r[name])
        assert lo <= h <= hi


def test_ruler_and_time_must_agree():
    data = m.run()
    for key in ["z", "ball_inner", "release"]:
        bad = dict(data["loaded"])
        bad[key] = data["blank"][key]
        with pytest.raises(ValueError, match="No common"):
            m.infer(bad)
    with pytest.raises(ValueError, match="Reversed"):
        m.difference((1, 2), (0, 1), (1, 0))
