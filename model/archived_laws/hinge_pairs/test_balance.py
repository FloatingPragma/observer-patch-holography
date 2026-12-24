"""Cross-band forecasts and held records on complete settled releases."""

import json
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
import pytest

from . import balance


@pytest.mark.parametrize(
    "seed,control",
    [(14130254, False), (14130255, False), (14130256, False), (14130254, True)],
)
def test_balance(seed, control):
    digest, data = balance.collect(seed, control)
    base = Path(__file__).parent
    if control:
        base = base.parent / "hinge_corners"
    receipt = json.loads((base / f"pair_balance_{seed}.json").read_text())
    assert digest == [receipt["pilot"], receipt["sha256"]]
    for i, group in enumerate((data[:3], data[3:])):
        active = i == int(seed == 14130255)
        a, b = balance.assess(group)
        assert [a, b] == receipt["panels"][i]
        d = 7 if active and not control else 5
        assert Q(a["slope"]) == Q(1, d * d)
        assert a["failed"] == 6 and a["offset"] == "0"
        assert a["relations"] == [["9", "-18"], ["6", "-1"]]
        if active:
            assert b["failed"] == 12 and b["held"] == 19
            assert b["relations"] == [["9", "-18"], ["6", "-4"]]
            assert a["slope"] == b["slope"]
            assert Q(b["offset"]) == 3 * Q(b["slope"])
            assert a["coincidence"] == b["zero"] == str(1 - Q(6, d * d))
        else:
            assert b is None

    if seed == 14130256:
        # Disturb the last held reading by one raw unit. It must not be a
        # training input or be copied forward as a perfect prediction.
        data[1][2][1][0, -1, 0, 0] += 1
        with pytest.raises(ValueError, match="Full panel forecast"):
            balance.assess(data[:3])


def test_null_component_cannot_change_training():
    # A finite algebra check only. The first entry has eigenvalue zero.
    x = np.array([0, 2, 7], dtype=object)
    z = np.array([1, 4, 9], dtype=object)
    for constant in (0, 10**18):
        z[0] = constant
        y = (25 - 2 * (3 + x)) * z
        assert balance.fit(x * z, x * x * z, x * y, 5) == (Q(1, 25), Q(3, 25))
    with pytest.raises(ValueError, match="Nonunique"):
        balance.fit(x * z, x * z, x * y, 5)
