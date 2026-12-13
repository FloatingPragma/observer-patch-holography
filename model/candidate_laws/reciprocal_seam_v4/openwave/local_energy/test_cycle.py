"""Check the complete-cycle premises using impulses, mode algebra and the contact record."""

import json
from pathlib import Path

import sympy as sp

from ...runner import check
from . import contact, cycle, invariant


def receipt(module):
    return json.loads(Path(module.__file__).with_suffix(".json").read_bytes())


def test_cycle():
    record = receipt(cycle)
    check(cycle.read(), record)
    assert record["determinant"] == "2/27589005"
    assert record["two_step_determinant"] == 866009
    c = invariant.chart()
    p = 1000003
    for j, edge in enumerate(cycle.TIPS):
        trace = invariant.responses(c, edge, p, 2)
        for row, numbers in zip(record["rows"], record["k_and_k2"], strict=True):
            a, b = trace[c.index[tuple(row)]]
            v, w = [
                invariant.reduce_fraction(sp.Rational(numbers[k]), p)
                for k in (j, j + 2)
            ]
            assert (a + 3 * v) % p == 0
            assert (b - 2 * a - 3 * w) % p == 0
    r = receipt(contact)
    i = r["names"].index("strict")
    switches = [a[i] for a in r["changes_at_switch"]]
    assert abs(sum(switches[:2]) - record["gain"]) < 1e-13
    assert abs(record["gain"] - 0.01375922447783) < 1e-12


def test_conjugations():
    p, r = sp.symbols("p r")
    k = r**2

    def electric(t):
        return sp.Matrix([[1, 0], [-t * r, 1]])

    t = electric(p) * sp.Matrix([[1, r], [0, 1]]) * electric(1 - p)
    d = (t - sp.eye(2))[:, 0]
    expected = (
        (1 + p) * k - p * k**2,
        p * k,
        -(1 - p) * k,
        -(2 - p) * k + (1 - p) * k**2,
    )
    for power, coefficient in zip(range(-2, 2), expected, strict=True):
        assert sp.expand((t**power * d)[0] - coefficient) == 0
    assert sp.expand((t**2)[0, 1] - r * (2 - k)) == 0

    a, b = [
        (
            (1 - sp.I) * sp.eye(3)
            + (1 + sp.I) * sp.eye(3).elementary_row_op("n<->m", row1=0, row2=i)
        )
        / 2
        for i in (1, 2)
    ]
    for m, n in ((b, a), (b * a.H, a * b.H)):
        assert sp.simplify(m * m.H) == sp.simplify(n * n.H) == sp.eye(3)
        assert all(sp.simplify(m[i, i]) != 0 for i in range(3))
        assert sp.simplify(m[0, 2]) != 0
        assert sp.simplify(n[0, 1]) != 0
        for i in range(3):
            for j in range(3):
                if i != j:
                    image = sp.simplify(n[:, i] * n[:, j].H)
                    assert not image.is_diagonal()
                    assert sum(x != 0 for x in image) >= 2
