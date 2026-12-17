"""Check the locked ninth forecast and the test for common rotational profiles."""

import json
from fractions import Fraction as F

import sympy as sy

from . import rail_ninth as rn


def test_ninth():
    r = rn.read("rail_ninth")
    assert json.loads(json.dumps(rn.make())) == r
    assert (
        r["prediction_digest"]
        == "c00e1964d51c306b02d69bd2de55096999ae8d8578563c7a6de5835ee7fd6174"
    )
    assert F(r["largest_absolute_error"]) < F(54592, 10**9)
    assert F(r["max_bound"]) < F(75523, 10**9)
    assert r["signs_forced"] == 196


def test_rotations():
    idx = list(rn.ACTIVE)
    x = sy.Symbol("x")
    K = [rn.decode(m)[idx, idx] for m in rn.read("rail_caps")["responses"]]
    p = sy.Poly((K[2] - 2 * x * K[1]).det(method="domain-ge"), x).monic()
    assert sy.gcd(p, p.diff()).degree() == 0
    assert (
        list(map(str, p.all_coeffs()))
        == rn.read("rail_ninth")["first_block_characteristic_polynomial"]
    )
    isotropic = sy.Poly((x - 1) * (x - 2) ** 3 * (x - 3) ** 5, x)
    assert sy.gcd(isotropic, isotropic.diff()).degree() == 6
