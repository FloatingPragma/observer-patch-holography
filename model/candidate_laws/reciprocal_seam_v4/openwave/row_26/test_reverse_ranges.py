"""Independent rank and exhaustive pairing checks."""

from collections import Counter
from itertools import permutations
import json

import sympy as s

from . import reverse_ranges as r


def test_all_assignments_and_scale():
    record = json.loads(r.OUT.read_bytes())
    assert r.report() == record
    enumeration = Counter(
        tuple(sorted(tuple(sorted(row[j : j + 2])) for j in (0, 2, 4)))
        for row in permutations(range(6))
    )
    assert set(enumeration) == set(r.MATCHES) and set(enumeration.values()) == {48}
    assert Counter(sum(i + j == 5 for i, j in a) for a in enumeration) == {
        0: 8,
        1: 6,
        3: 1,
    }
    m = r.m.report()
    for tag in ("balanced", "nearby"):
        u, v = [s.Rational(m[tag][k]) for k in ("ordinary_odd", "mirror_odd")]
        # A nonmirror cross distance always remains. Best assignment has no mirror diameter.
        for name, f in r.LENGTH.items():
            ratio = max(s.sqrt(2), f(u) / f(v))
            optimum = (ratio - 1) / (ratio + 1)
            assert s.simplify(s.sympify(record[tag][name]["best"]) - optimum) == 0
        direct = [s.sqrt((v if i + j == 5 else u) + v - 2 * u) for i, j in r.m.PAIRS]
        assert sum(r.fit(direct, a) == 0 for a in r.MATCHES) == 1


def test_rank_and_independent_errors():
    m = json.loads(r.m.OUT.read_bytes())
    record = json.loads(r.OUT.read_bytes())
    h = s.eye(6) - s.ones(6) / 6
    for tag in ("balanced", "nearby"):
        for name, f in r.LENGTH.items():
            row = record[tag][name]
            eps = s.Rational(row["equality_error"])
            bound = s.Rational(row["rank_error_bound"])
            d = s.zeros(6)
            for (i, j), e in zip(r.m.PAIRS, m[tag]["equal"], strict=True):
                q = 1 - 2 * s.Rational(e)
                d[i, j] = d[j, i] = f(q) ** 2
                for shift in (-2 * eps, 2 * eps):
                    assert 5 * abs(f(q + shift) ** 2 - f(q) ** 2) / 2 <= bound
            spectrum = (-h * d * h / 2).eigenvals()
            assert spectrum[0] == 1
            assert (
                min(t for t in spectrum if t != 0)
                == s.Rational(row["min_eigenvalue"])
                > bound
            )
    eps = s.Rational(4, 459)
    assert (s.Rational(15, 17) - s.Rational(7, 9)) / 2 - eps == 5 * eps
