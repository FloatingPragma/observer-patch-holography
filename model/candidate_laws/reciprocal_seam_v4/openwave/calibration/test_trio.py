"""Uncompressed density action, geometric constants and a rejecting control."""

from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

from ...runner import check
from . import trio


def test_certificate():
    record = json.loads(Path(trio.__file__).with_suffix(".json").read_bytes())
    check(trio.read(), record)
    q, z = F(record["q"]), F(record["translation"])
    assert trio.certificate(q, z, 70, False) > F(60, 100)
    assert trio.certificate(q, z, 70) > F(807, 1000)
    assert trio.certificate(q, z, 30) > F(579, 1000)
    assert F(record["full_swap_70"]) < F(1, 2)


def swap(x, j):
    pair = {j, j + 1}
    return tuple(sorted(set(x) ^ pair)) if len(pair.intersection(x)) == 1 else x


def direct(v):
    # Evaluate the unreflected local expansion 3-a-b-aba ± i(ab-ba)
    # on every occupied triple including those at each cut end.
    total = 0
    for x, a in v.items():
        for j in {i - d for i in x for d in range(3)}:
            left, right = swap(x, j), swap(x, j + 1)
            ab, ba = swap(right, j), swap(left, j + 1)
            aba = swap(ba, j)
            b = 3 * a - v.get(left, 0) - v.get(right, 0) - v.get(aba, 0)
            b += (-1) ** j * 1j * (v.get(ba, 0) - v.get(ab, 0))
            total += int((a.conjugate() * b).real)
    return F(total, 2 * sum(int((a.conjugate() * a).real) for a in v.values()))


def test_exact_price():
    # Each gate density shifts the left cell by at most one. The single-cell
    # expectation and one cross term therefore determine the entire form.
    taper, modes = trio.prepare()
    v = {x: complex(*a) for x, a in modes.items()}
    q0 = direct(v)
    q1 = direct({**v, **{tuple(j + 2 for j in x): -a for x, a in v.items()}})
    q, z, _ = trio.banks(taper, modes)
    assert q == q0 - 2 * z * (q1 - q0)
    assert z == -F(
        sum(taper[i] * taper[i + 1] for i in range(99)), sum(a * a for a in taper)
    )


def test_local_bound():
    # Beyond four vacancies there are no new local overlap patterns.
    for g, h in product(range(6), repeat=2):
        x = 0, 1 + g, 2 + g + h
        total = 0
        for j in {i - d for i in x for d in range(3)}:
            for r, a in enumerate(x):
                if not j <= a <= j + 2:
                    continue
                for b in set(range(j, j + 3)) - set(x):
                    left, m, n = sorted(set(x) ^ {a, b})
                    change = (m - left - 1 - g) ** 2 + (n - m - 1 - h) ** 2
                    assert change <= (1, 2, 1)[r] * (a - b) ** 2
                    total += change
        assert total <= 48


def test_whole_exchange():
    _, modes = trio.prepare()
    for x in modes:
        y = x
        for count in range(100):
            y = tuple(sorted(i + (-1) ** ((i - count) % 2) for i in y))
        assert (max(y[1] - y[0], y[2] - y[1]) <= 70) == (len({i % 2 for i in x}) == 1)
