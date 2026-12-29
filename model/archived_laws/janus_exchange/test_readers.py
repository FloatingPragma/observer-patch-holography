"""Audit loss of identifiability on the same axis changes and local returns."""

from fractions import Fraction
from itertools import product
from pathlib import Path
import json

import pytest

from ..janus import law as janus, network
from . import discrimination, law, oblique, readers


def test_two_factors():
    for q, r in product(network.ports, repeat=2):
        for x, y, u, v in product((-1, 1), repeat=4):
            a = law.Reply(1, janus.Page(x, q, y, x * y))
            b = law.Reply(0, janus.Page(u, r, v, u * v))
            p = network.pole(q, x * y)
            t = network.pole(r, u * v)
            predicted = law.retain(0, a, b, True)
            assert predicted == (t if janus.aligned(q, r) and x != u else p)
            assert predicted == (t if network.pole(q, y) == network.pole(r, v) else p)


def test_one_turn_without_tracking():
    # Compute the variation of the next full page from either of two
    # antipodal inputs. Both outcomes of the first sign count.
    totals = []
    for p, q in product(network.ports, repeat=2):
        diff = {}
        for u in network.ports:
            a, b = janus.weight(q, u)
            for direction, d in ((p, 1), (network.opp[p], -1)):
                key = janus.reports(direction, q, u)
                i, j = diff.get(key, (0, 0))
                diff[key] = i + d * a, j + d * b
        # Coefficients in these differences have disjoint support.
        assert all(i * j == 0 for i, j in diff.values())
        i = sum(abs(a) for a, b in diff.values())
        j = sum(abs(b) for a, b in diff.values())
        assert (i, j) == ((80, 0) if janus.aligned(p, q) else (0, 16))
        totals.append(Fraction(i * i + 5 * j * j, 80**2))
    assert sum(totals) / len(totals) == Fraction(1, 3)


@pytest.mark.parametrize("level,end", [(0, 5), (1, 11)])
def test_return_law(level, end):
    near = network.levels()[level][0].across.tolist()
    rows = [oblique.transport(near, 0, t) for t in range(2 * end + 1)]
    returns = [Fraction(r[0], 18**t) for t, r in enumerate(rows)]
    assert returns[1] == Fraction(5, 6)
    assert returns[2] == Fraction(19, 27)
    for i in range(2 * end):
        assert returns[i] > returns[i + 1] > Fraction(1, len(near))
    for r in range(end + 1):
        assert sum(a * a for a in rows[r]) == rows[2 * r][0]


def test_surveys():
    for module in (readers, discrimination):
        path = Path(module.__file__).with_suffix(".json")
        if json.loads(path.read_text(encoding="utf-8")) != module.survey():
            pytest.fail(f"Replay differs from {path.name}")
