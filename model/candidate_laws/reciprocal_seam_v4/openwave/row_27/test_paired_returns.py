"""Check both inferred pulse times against the independent first transfer."""

import json

import numpy as np
import sympy as sp

from . import paired_returns as p


def test_two_signed_tags():
    saved = json.loads(p.OUT.read_bytes())
    replay = p.report()
    prior = json.loads(p.d.OUT.read_bytes())
    assert replay["ports"] == [[1549354375, 8], [1549354416, 8]]
    leg = p.d.a.replay()["at_P_2"][0]
    assert leg == sp.Rational(1, 54)
    for record, old, (gain, wait) in zip(
        replay["runs"], saved["runs"], p.SETTINGS, strict=True
    ):
        bg = record.pop("p_background_at_two")
        np.testing.assert_allclose(
            bg, old.pop("p_background_at_two"), atol=2e-13, rtol=0
        )
        np.testing.assert_allclose(
            bg, [a["P8_2"] for a in prior["arms"]], atol=2e-13, rtol=0
        )
        assert bg[0] > bg[1] > bg[2]
        assert sp.Rational(record["p_tag"]) == leg
        assert sp.Rational(record["h_tag"]) == gain * leg**2
        assert record["sent"] == [0, 1]
        assert record["incident"] == [2, 3]
        assert record["turn"] == [2 + wait, 3 + wait]
        assert record["return_h"] == [4 + wait, 5 + wait]
        assert record["intervals"] == [1, 1, 1, 2 + wait / 2]
    assert replay == saved
