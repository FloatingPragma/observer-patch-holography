"""Three-position energy comparison and controls for what can shift the answer."""

from math import pi
import json
import numpy as np
import pytest
from . import wait_meter as w
from . import directional_kick as d


def test_replay():
    recorded = json.loads(w.OUT.read_bytes())
    live = w.report()
    assert len(live["tests"]) == len(recorded["tests"]) == 108
    assert live["manifest"] == recorded["manifest"] == w.sg.PIN
    sources = json.loads(w.sg.INPUT.read_bytes())["sources"]
    for index, (r, s) in enumerate(zip(live["tests"], recorded["tests"], strict=True)):
        src = sources[index // 12]
        arm = src["settings"][index % 12]
        guide = w.sg.guide(src, arm)
        for seat, label in ((0, "left"), (7, "right")):
            assert src["path"][-8 + seat] == r[f"{label}_holder"]
            assert abs(d.rates(guide, np.eye(8)[seat], 3)[seat] - r[label]) < 1e-12
        assert abs(d.rates(guide, np.eye(8)[0], 1)[1] - r["transfer"]) < 1e-12
        assert (
            abs(d.rates(guide, np.eye(8)[2], 2)[2] - (1 - r["transfer"]) ** 2) < 1e-12
        )
        for field in (
            "left",
            "right",
            "reverse",
            "transfer",
            "first_contact",
            "direct",
        ):
            assert abs(s[field] - r[field]) < 1e-12
        v = r["inferred"]
        assert abs(v["K"] - r["first_contact"]) < 1e-12
        assert abs(r["direct"] - r["first_contact"]) < 1e-12
        assert abs(v["b"] - (2 * arm["f"] + 3) / 72) < 1e-12
        assert abs(v["exchange"] - pi / 4) < 1e-12 and abs(v["fee"]) < 1e-12


def test_shift_detection():
    receipt = json.loads(w.OUT.read_text())
    for r in receipt["tests"][:12]:
        fees = receipt["controls"][r["key"]]
        for name, shift in (("active", 0.006), ("first", 0.006), ("common", 0.0)):
            obs = fees[name]
            assert abs(obs["first_contact"] - r["direct"] - shift) < 1e-12
            expected = shift if name == "active" else 0.0
            assert abs(obs["inferred"]["K"] - expected - r["direct"]) < 1e-12
            assert abs(obs["inferred"]["fee"] - expected) < 1e-12
            if not expected:
                for key in ("left", "right", "transfer"):
                    assert abs(obs[key] - r[key]) < 1e-12
                assert (abs(obs["reverse"] - r["reverse"]) > 1e-4) == (name == "first")


def test_sign_is_an_input():
    r = json.loads(w.OUT.read_text())["tests"][0]
    args = r["transfer"], r["left"], r["right"]
    with pytest.raises(ValueError):
        w.decode(*args, 0)
    alt = w.decode(*args, -r["s"])
    assert abs(alt["K"] - r["direct"]) > 0.05
