"""Certify the terminal binary comparison with integer Hermitian matrices."""

from itertools import combinations
import json
from pathlib import Path

import sympy as sp

from ...runner import check
from . import last_pair as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(m.read(), DATA)


def certify(bank, n, limit, above):
    assert len(bank) == n * n and all(0 <= r <= m.UNIT for r in bank)
    h = sp.diag(*[2 * (x - limit) for x in bank[:n]])
    for k, (i, j) in enumerate(combinations(range(n), 2)):
        s = bank[i] + bank[j]
        h[i, j] = 2 * bank[n + 2 * k] - s + sp.I * (s - 2 * bank[n + 2 * k + 1])
        h[j, i] = sp.conjugate(h[i, j])
    if not above:
        h = -h
    for i in range(1, n + 1):
        assert h[:i, :i].det(method="domain-ge") > 0


def test_unfiltered_banks():
    assert DATA["unit"] == 10**10
    for t, minimum in zip(("52", "64"), (10382, 9859), strict=True):
        certify(DATA["positive"][t], 3, minimum * 10**5, True)
    for t, maximum in zip(
        ("12", "24", "52", "64"), (3095, 8762, 7022, 6515), strict=True
    ):
        certify(DATA["split"][t], 16, maximum * 10**5, False)
    assert 1 + 30 * sp.sqrt(2) < 44
    assert 1 + 4 * sp.sqrt(2) < 7


def test_prior_bounds():
    # Lower bounds after allowing 10^-6 absolute error per frequency.
    for a, b, c in [(9850, 8770, 345), (10380, 7030, 3550), (10380, 3100, 22600)]:
        x = sp.Rational(a, 100000)
        y = sp.Rational(b, 100000)
        assert (sp.sqrt(x * (1 - y)) - sp.sqrt(y * (1 - x))) ** 2 > sp.Rational(
            c, 10**6
        )
    assert (9850 - 8770) * 10000 > 118 * (100000 - 8770)
