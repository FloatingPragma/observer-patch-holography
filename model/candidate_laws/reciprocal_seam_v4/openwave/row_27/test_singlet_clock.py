"""Independent triple replay and modular algebra checks in the colour basis."""

from fractions import Fraction as F
import json

import numpy as np
import sympy as sp

from . import singlet_clock as s


def operators():
    eye = sp.eye(27)

    def swap(i, j):
        a = np.eye(27, dtype=int).reshape(3, 3, 3, 27)
        return sp.Matrix(a.swapaxes(i, j).reshape(27, 27).tolist())

    x, y, z = swap(0, 1), swap(1, 2), swap(0, 2)
    sym = (eye + x + y + z + x * y + y * x) / 6
    alt = (eye - x - y - z + x * y + y * x) / 6
    return (eye - x) / 2, (eye - y) / 2, (sym, eye - sym - alt, alt)


def test_modular_blocks():
    p, q, (sym, mix, alt) = operators()
    flag = sp.kronecker_product(sp.diag(0, 0, 1), sp.eye(9))
    for sector in (sym, mix, alt):
        for price in (p, q):
            assert price * sector == sector * price
    for sector, weight in [(sym, 10), (alt, 2)]:
        transition = sector * flag * mix
        assert (transition.T * transition).trace() == sp.Rational(weight, 9)
    w = sp.symbols("w")
    a, b, c = s.spectrum(w)
    for val, slope in [(a, sp.Rational(81, 20)), (c, sp.Rational(81, 4))]:
        assert sp.diff(sp.log(b / val), w).subs(w, sp.Rational(4, 9)) == slope


def test_two_histories():
    data = s.report()
    assert json.loads(s.OUT.read_bytes()) == json.loads(json.dumps(data, default=str))
    p, q, sectors = operators()
    eye = sp.eye(27)
    # H,G,I or F,B,A. Read the same ordinary basis on the first two sites.
    eq = sp.diag(*[int(i // 9 == (i // 3) % 3) for i in range(27)])
    singletons = sp.diag(*([0] * 24 + [1] * 3))
    assert eq * p == sp.zeros(27)
    turns = (eye - (1 + sp.I) * q) * (eye - (1 + sp.I) * p)
    for name, key in [("GHI", 449), ("BFA", 701)]:
        result = data["records"][name]
        assert result["high_minus_low_odd_then_equal"] == F(key, 602112)
        for arm, sign in [("low", -1), ("reference", 0), ("high", 1)]:
            panel = result[arm]
            # Reconstruct from the real cycle and fixed swaps, independently of w.
            c = sp.Rational(1, 9) - sign * sp.Rational(key, 8 * 9408)
            weights = [(1 + c) / 3, 2 * (1 - c) / 3, c / 3]
            rho = sum(
                (
                    prob * sector / sector.trace()
                    for sector, prob in zip(sectors, weights, strict=True)
                ),
                sp.zeros(27),
            )
            assert list(s.spectrum(panel["switch"])) == [
                F(prob / d) for prob, d in zip(weights, [10, 16, 1], strict=True)
            ]
            assert rho * p == p * rho
            zero = (turns * (eye - p) * rho * (eye - p) * turns.H).expand()
            one = (turns * p * rho * p * turns.H).expand()
            assert one + zero == rho
            assert panel["wait_0_1_censored"] == [
                one.trace(),
                (q * zero).trace(),
                ((eye - q) * zero).trace(),
            ]
            assert panel["repeat_flip"] == (p * zero + (eye - p) * one).trace()
            assert panel["odd_then_equal"] == (eq * one).trace()
            assert panel["odd_then_both_singletons"] == (singletons * one).trace()


def test_remote_control():
    from . import singlet_tag
    from ..row_26 import class_screen

    edge = json.loads(class_screen.OUT.read_bytes())["colour_entropy_change"]
    remote = json.loads(singlet_tag.OUT.read_bytes())["records"]
    for name, path in [("GHI", "HGI"), ("BFA", "FBA")]:
        hit = F(remote[path]["high_minus_low"])
        assert hit == -F(edge[name]["log3_coefficient"]) / 4
        assert (
            hit
            == -F(12, 5) * s.report()["records"][name]["high_minus_low_odd_then_equal"]
        )
