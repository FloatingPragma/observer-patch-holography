"""Independent tuple enumeration and field controls on the sharp alphabet."""

from itertools import product

import pytest
import sympy as sy

from . import rail_charge_map as cm
from .rail_motion import read


def test_all_words_with_direct_integer_keys():
    r = read("rail_charge_map")
    got = cm.make()
    for key in (
        "dual",
        "determinant",
        "modulus",
        "edges",
        "homes",
        "inventory",
        "matching_sizes",
    ):
        assert r[key] == got[key]
    assert r["probability"]["minimum_rate"] == pytest.approx(
        got["probability"]["minimum_rate"], abs=1.0e-12, rel=0
    )
    a, b = r["first_matching"]["outcomes"], got["first_matching"]["outcomes"]
    assert len(a) == len(b) == 8
    for left, right in zip(a, b, strict=True):
        assert left["change"] == right["change"] and left["residue"] == right["residue"]
        assert left["probability"] == pytest.approx(
            right["probability"], abs=1.0e-12, rel=0
        )
    # No NumPy vectorization or modular inverse in the injectivity test.
    keys = set()
    weights = r["homes"]
    for word in product((-3, 0, 1), repeat=11):
        z = sum(x * w for x, w in zip(word, weights, strict=True))
        k = (sum(word), z % r["modulus"], word[7] - word[1], word[9] - word[4])
        assert k not in keys
        keys.add(k)
    assert len(keys) == 177147
    assert r["inventory"]["singletons"] == 155405
    assert r["probability"]["miss_decimal"] < 0.001


def test_large_turns_repeated_preparations_and_ties():
    c = cm.Cut()
    r = cm.Reader(c)
    q = sy.Matrix([1, 0, -3, 0, 1, -3, 0, -3, 0, 0, 1])
    n = sy.Matrix([(-11) ** (11 + i) for i in range(17)])
    a = c.inc * c.paths.T * q
    m = a + c.lap * n
    assert r.residue(a) == r.residue(m)
    assert r.solve(sum(q), m, (-3, -1)) == (q, n)
    g = r.groups[0]
    assert r.changes(0, r.edge[2], g) == (0, 0, 1)
    assert r.changes(0, r.edge[2], r.groups[1]) == (0, 0, 1)
    assert r.edge[2] == r.edge[3]
    with pytest.raises(ValueError, match="outside"):
        r.changes(0, 1, g)
    with pytest.raises(ValueError, match="Incompatible"):
        r.moves(0, [r.edge[6], -r.edge[6]])
    with pytest.raises(ValueError, match="unique"):
        r.solve(20, m, (-3, -1))
    with pytest.raises(ValueError, match="Integer"):
        r.residue(a / 13)


def test_zero_response_and_the_exchange_control():
    r = read("rail_charge_map")
    c = cm.Cut()
    silent = c.follow(c.opening(r["equal_to_empty"]))
    blank = c.follow(c.opening([0] * 11))
    assert all(
        f[d] == b[d]
        for (f, _), (b, _) in zip(silent, blank, strict=True)
        for d in c.read_edges
    )
    assert silent[0][0][c.edges[6]] != 0
    q = r["equal_to_empty"]
    q[1], q[7] = q[7], q[1]
    changed = c.surface(c.follow(c.opening(q)))
    assert all(any(v) for v in changed.values())
