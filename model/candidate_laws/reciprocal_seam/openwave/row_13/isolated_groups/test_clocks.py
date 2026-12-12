"""Verify every recorded step and test the decoder at adverse phases."""

from fractions import Fraction as F
import json

import numpy as np
import pytest

from . import resolve as r


def test_replay_and_reverse():
    data = json.loads((r.HERE / "clocks.json").read_text())
    assert json.loads(json.dumps(r.run())) == data
    for row in data["records"]:
        price = F(row["true"])
        read = sum(F(float(r.decode(x["signs"]))) for x in row["readings"])
        assert abs(read - price) <= F(str(row["radius"])) < abs(price)
        reversed_values = [
            r.decode([(a, -b) for a, b in x["signs"]]) for x in row["readings"]
        ]
        assert abs(sum(F(float(x)) for x in reversed_values) + price) < F(
            str(row["radius"])
        )
        assert len(row["readings"]) == row["contacts"]
    small = min(data["records"], key=lambda x: abs(F(x["true"])))
    assert 5 * small["radius"] > abs(F(small["true"]))


def test_adverse_phases_and_failures():
    for delta in (-3.55, 0, 3.55):
        for sign in (-1, 1):
            signals = []
            for i, n in enumerate(r.WAITS):
                x = -delta * n / 6 + sign * (-1) ** i * 0.459
                signals.append((0.42 * np.cos(x), 0.42 * np.sin(x)))
            assert abs(r.decode(signals) - delta) < 6 * 0.46 / r.WAITS[-1]
    with pytest.raises(ValueError, match="visibility"):
        r.decode([(0, 0)] * len(r.WAITS))
    with pytest.raises(ValueError, match="winding"):
        r.decode([(-1, 0)] * len(r.WAITS))


def test_main_replay():
    expected = json.loads((r.HERE / "result.json").read_text())
    assert r.st.run() == expected
