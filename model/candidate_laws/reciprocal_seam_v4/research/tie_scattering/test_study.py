import json
from pathlib import Path

import numpy as np
from sympy import I, cancel, symbols

from .study import probe, report


def test_replay():
    record = report()
    assert record == json.loads(Path(__file__).with_name("result.json").read_text())
    assert record["neutral"] == record["charged"]
    assert [r["inferred"] for r in record["changed_phase"]] == [0.4, -0.1, -0.8]
    assert (
        abs(
            record["charged"][2]["terminal_01"]
            - record["changed_phase"][2]["terminal_01"]
        )
        > 0.04
    )


def test_contact_formula():
    h, k, d, e = symbols("h k d e")
    a, b = (1 - I) / 2, (1 + I) / 2

    def w(x):
        return (x - 1 - I) / x

    def defect(x, y, r):
        return r * w(y) - (a + b * w(x)) * (b + a * w(y))

    assert cancel(defect(h, k, 1) + I * (h - k + 1) / (h * k)) == 0
    r = (1 + I * e) / (1 - I * e)
    x, y = (1 + I * (1 + d)) / 2, (1 + I * (1 - d)) / 2
    s = -defect(x, y, r) / defect(y, x, r)
    assert cancel(I * d * (s - 1) / (s + 1) - (2 - e * d * d) / (2 * (1 + e))) == 0


def test_reflection_and_reversal():
    for labels in ((4, 4), (1, 5), (5, 1)):
        for d in (2, 3, 4):
            p = probe(labels, d, 0)
            np.testing.assert_allclose(p["S"], (1j * d + 1) / (1j * d - 1), atol=1e-13)
            for e in (0, 0.25):
                forward = probe(labels, d, e)
                reverse = probe(labels, -d, e)
                np.testing.assert_allclose(
                    forward["S"].conjugate(), reverse["S"], atol=1e-13
                )
