"""Independent active-block predictions and two exact field ambiguities."""

import json
from math import hypot, sin, pi
from pathlib import Path

import numpy as np

from ...runner import check
from . import origin

RECORD = json.loads(Path(origin.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(origin.read(), RECORD)
    assert abs(RECORD["electric"] - 1 / 108) < 1e-13
    assert (
        sum(
            r["triples"]
            for r in RECORD["panels"].values()
            if r["reports"][1]["count"] == 3
        )
        == 10
    )


def test_active_blocks():
    g = pi / 4
    for r in RECORD["panels"].values():
        for bank, sign in [("reports", 1), ("mirror", -1)]:
            available = 1.0
            for i, a in enumerate(r[bank]):
                delta = sign * r["prices"][a["leaf"] - 1]
                w = hypot(g, delta / 2)
                p = (
                    a["initial"]
                    + (1 - 2 * a["initial"]) * available * (g * sin(w) / w) ** 2
                )
                odd = 0.5 - (p - a["initial"]) * delta / (2 * g)
                np.testing.assert_allclose(
                    [a["p"], a["odd"]], [p, odd], atol=1e-13, rtol=0
                )
                assert abs(odd - 0.5) > 0.0044 and abs(p - a["initial"]) > 0.249
                if i == 0:
                    available = 1 - p


def test_label_ambiguities():
    for e in [-3, -1, 0]:

        def price(x):
            return (x + 3) ** 2 - x**2

        assert price(3 * e + 3) == 3 * price(e)
        assert price(e + 1) - 6 == price(e)
