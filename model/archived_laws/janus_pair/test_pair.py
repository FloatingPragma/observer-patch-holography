"""Check the complete one-question alphabet, recovery and disturbance controls."""

from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path

import pytest

from ..janus import law as janus, network
from . import audit, law, reader, release


def support(inputs, q, shared):
    """The full report. Decisions are products of the two signs."""
    if shared:
        return {tuple(janus.reports(p, q, u) for p in inputs) for u in network.ports}
    return set(
        product(*({janus.reports(p, q, u) for u in network.ports} for p in inputs))
    )


def separable(width, shared):
    rows = {
        key: [support(key, q, shared) for q in network.ports]
        for key in product(network.ports, repeat=width)
    }
    return {
        frozenset((a, b))
        for a, b in combinations(rows, 2)
        if all(x.isdisjoint(y) for x, y in zip(rows[a], rows[b], strict=True))
    }


def test_complete_alphabet():
    assert not separable(1, True)
    assert not separable(2, False)
    pairs = separable(2, True)
    assert len(pairs) == 144
    assert pairs == {
        frozenset(((p, p), (q, network.opp[q])))
        for p, q in product(network.ports, repeat=2)
    }


def test_forced_common_draw():
    # Allow every joint draw on the existing pole menu, selected from q
    # alone. Eliminate a support point if a parallel input fails locally.
    allowed = {}
    for q in network.ports:

        def response(u):
            return tuple(network.side(p, u) * network.side(q, u) for p in network.ports)

        pairs = {
            (u, v)
            for u, v in product(network.ports, repeat=2)
            if response(u) == response(v)
        }
        assert pairs == {(u, v) for u in network.ports for v in (u, network.opp[u])}
        allowed[q] = pairs

    # Compare arbitrary surviving support points across a mutual choice.
    # Take the common prior input along each local right pole so both
    # right signs are positive. Take the two left inputs with opposite
    # relative signs. The disagreement must cross the contact.
    rows = []
    for q, pairs in allowed.items():
        for u, v in pairs:

            def page(p, pole):
                x, y = janus.reports(p, q, pole)
                return janus.Page(x, q, y, x * y)

            rows.append(
                (
                    u == v,
                    law.Report(1, page(v, u), page(v, v)),
                    law.Report(0, page(network.opp[v], u), page(v, v)),
                )
            )
    for same, first, _ in rows:
        for other, _, second in rows:
            a, b = law.retain(0, first, second, True)
            assert (a == network.opp[b]) == (same == other)


def test_private_probe_error():
    # Direct sum over independent pole pairs for both parallel and opposite
    # inputs. Numerators are in Q(sqrt(5)) with common denominator 40^2.
    for p, s in product(network.ports, (-1, 1)):
        sum_a = sum_b = 0
        for q in network.ports:
            a = b = 0
            for u, v in product(network.ports, repeat=2):
                x, y = janus.reports(p, q, u)
                t, z = janus.reports(network.pole(p, s), q, v)
                if x * y * t * z != s:
                    i, j = janus.weight(q, u)
                    k, l = janus.weight(q, v)
                    a += i * k + 5 * j * l
                    b += i * l + j * k
            assert b == 0
            assert Fraction(a, 1600) == (0 if janus.aligned(p, q) else Fraction(2, 5))
            sum_a += a
            sum_b += b
        assert sum_b == 0 and Fraction(sum_a, 12 * 1600) == Fraction(1, 3)


def test_all_recombinations():
    for x, y, z, t, u, v in product((-1, 1), repeat=6):

        def make(j, q, a, b, c):
            return law.Report(j, janus.Page(a, q, c, a * c), janus.Page(b, q, c, b * c))

        first = make(1, 0, x, y, z)
        second = make(0, 1, t, u, v)
        for enabled in (False, True):
            a, b = law.retain(0, first, second, enabled)
            assert network.side(a, b) == (t * u if enabled and y == u else x * y)
            assert janus.aligned(a, b)
        assert law.retain(0, first, second._replace(peer=2), True) == law.retain(
            0, first, second, False
        )


@pytest.mark.parametrize("level", [0, 1])
def test_orders_and_distinct_axes(level):
    start = law.opening(level, 254, (7,))

    def q(h, r):
        return (3 * h + r) % 12

    a = law.settle(level, 254, start, q)
    audit.independent(level, 254, start, a, q)
    for order in (1, 2):
        assert a == law.settle(level, 254, start, q, order=order)
    path, _, neg, errors, _ = reader.evaluate(level, a, 7)
    assert neg == [[i] for i in path] and not errors
    # A changed contact breaks the projection replay.
    row = a[0][1]
    bad = row._replace(reply=row.reply._replace(peer=0))
    with pytest.raises(ValueError):
        audit.independent(level, 254, start, ((a[0][0], bad, *a[0][2:]), *a[1:]), q)


def test_releases():
    expected = json.loads(
        Path(release.__file__).with_suffix(".json").read_text(encoding="utf-8")
    )
    if release.survey() != expected:
        pytest.fail("Janus Pair release receipts changed")
