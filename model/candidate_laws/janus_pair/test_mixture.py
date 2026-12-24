"""Integer comparisons in Q(sqrt(5)) for the mixture and sharp error bound."""

from itertools import product
import json
from pathlib import Path

import pytest

from ..janus import law as janus, network
from . import mixture


def add(*terms):
    return tuple(map(sum, zip(*terms, strict=True)))


def mul(a, b):
    x, y = a
    z, t = b
    return x * z + 5 * y * t, x * t + y * z


def positive_or_zero(pair):
    x, y = pair
    if y >= 0:
        return x >= 0 or 5 * y * y >= x * x
    return x >= 0 and x * x >= 5 * y * y


def marginal(ring, q):
    # Independent mixture and instrument poles. Denominator 40 squared.
    rows = {}
    agree = (0, 0)
    for u, v in product(network.ports, repeat=2):
        p = mixture.prepare(u, ring)
        key = janus.reports(p, q, v)
        weight = mul(janus.weight(mixture.Q, u), janus.weight(q, v))
        rows[key] = add(rows.get(key, (0, 0)), weight)
        if key[0] == network.side(mixture.A, v):
            agree = add(agree, weight)
    assert add(*rows.values()) == (1600, 0)
    return rows, agree


def test_single_equivalence_and_joint_failure():
    for q in network.ports:
        first, a = marginal(False, q)
        second, b = marginal(True, q)
        assert first == second
        if q == mixture.Q:
            assert a == (960, 0)
            assert b == (-320, 640)


def dot5(a, b):
    sign = network.side(a, b)
    return (5 * sign, 0) if janus.aligned(a, b) else (0, sign)


def test_finite_sharpness():
    # 25 times the product mean. lambda = 2 sqrt(5) - 4.
    for p, a, q in product(network.ports, repeat=3):
        left, right = dot5(p, q), dot5(a, q)
        z = add(mul((-20, 10), dot5(p, a)), mul((5, -2), mul(left, right)))
        if p == a and not janus.aligned(a, q):
            assert z == (-75, 40)
        # 100 times each joint probability of the two decisions.
        for u, v in product((-1, 1), repeat=2):
            weight = add(
                (25, 0),
                mul((5 * u, 0), left),
                mul((5 * v, 0), right),
                mul((u * v, 0), z),
            )
            assert positive_or_zero(weight)


def test_books():
    path = Path(mixture.__file__).with_suffix(".json")
    if json.loads(path.read_text(encoding="utf-8")) != mixture.survey():
        pytest.fail("Janus preparation comparison changed")
