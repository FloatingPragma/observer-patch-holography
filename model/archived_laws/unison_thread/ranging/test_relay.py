"""Check the two-turn marker and its upper bound directly."""

import json
import numpy as np
import pytest
from scipy.linalg import expm
from ...unison_spindle.law import G, THETA
from ...chime import ports
from ...unison_weave.law import PLUS
from . import power, relay


def test_return_selection_and_upper_limit():
    report = relay.report()
    assert [r["distinct"] for r in report["summary"].values()] == [105, 35, 115]
    assert [r["signs"] for r in report["matched"]] == [[1, -1], [-1, -1]]
    for row in report["matched"]:
        assert row["answer"] == row["reset"] + 2
        assert row["stations"] == [794, 817, 819]
        assert row["slots"][0] == 2
        vectors = []
        for rate in (1, 0.8):
            v = PLUS.copy()
            for i, (p, x) in enumerate(zip(row["ports"], row["angles"], strict=True)):
                if i in (0, 3):
                    v = expm(-1j * THETA * rate * G) @ v
                v = expm(1j * x * (ports.P[p] - ports.Q[p])) @ v
            vectors.append(v)
        a, b = vectors
        eig = np.linalg.eigvalsh(np.outer(a, a.conj()) - np.outer(b, b.conj()))
        assert row["bounds"]["0.8"]["common"] == pytest.approx(
            abs(eig).max(), abs=1e-10
        )
        assert row["bounds"]["0.8"]["phase_aligned"] < 0.062
        with pytest.raises(ValueError):
            relay.incoming(dict(row, reason="interrupted"), 1)


def test_weak_source_has_little_power():
    actual = power.report()
    expected = json.loads((relay.HERE / "power.json").read_bytes())
    assert actual["source"] == expected["source"]
    assert actual["pooled"]["n"] == 255
    for field in ("common", "phase_aligned"):
        np.testing.assert_allclose(
            actual["pooled"][field], expected["pooled"][field], rtol=0, atol=1e-8
        )
    assert actual["pooled"]["common"][2] < 0.027
    assert actual["pooled"]["phase_aligned"][2] < 0.007
