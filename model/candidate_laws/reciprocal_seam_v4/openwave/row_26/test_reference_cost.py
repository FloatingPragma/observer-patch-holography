from decimal import Decimal, localcontext
from fractions import Fraction as F
import json

import numpy as np
from scipy.special import softmax

from . import boundary_signals as sig, reference_cost as m


def test_rational_enclosures():
    assert m.read() == json.loads(m.OUT.read_text())
    assert m.read()["max_ratio_upper_1e4"] < 5200
    with localcontext() as context:
        context.prec = 50
        for x in [F(0), F(-1, 20), F(-2, 333), F(128, 3), F(140)]:
            low, high = m.exp_bound(x)
            value = (Decimal(x.numerator) / Decimal(x.denominator)).exp() * m.UNIT
            assert low <= value <= high


def test_derivatives_and_inversion():
    bank, d = sig.lines()
    B = np.array([sig.sr.branch_meter(z)[1] for z in bank])
    z = sig.sr.o.patch.SPECTRUM
    u = B @ z

    # This test uses the expanded 243-colour implementation.
    def gradients(beta):
        p = softmax(np.log(d) - beta * u)
        outer = -np.log(p / d)
        middle = -B @ np.log((p @ B) / [10, 8, 8])
        return np.diff(middle), np.diff(outer)

    for beta in [0.1, 1.0, 4.0, 7.0, 20.0, 100.0]:
        inner, outer = gradients(beta)
        assert np.linalg.norm(outer - beta * np.diff(u)) < 1e-10
        assert (
            np.linalg.norm(
                inner - np.diff(u) * (inner @ np.diff(u)) / (np.diff(u) @ np.diff(u))
            )
            > 0.001
        )
    beta = m.read()["opposite"]["outer"]
    inner, outer = gradients(beta)
    ratio = outer @ inner / (inner @ inner)
    assert 31.55 < ratio < 31.56
    assert inner @ np.diff(u) < 0 and outer @ np.diff(u) < 0
    assert np.linalg.norm(inner - outer / ratio) < 1e-5
