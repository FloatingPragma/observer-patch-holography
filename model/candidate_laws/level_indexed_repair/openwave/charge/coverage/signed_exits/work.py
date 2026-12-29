"""An independent work probe and an exact obstruction for all fixed ticket prices."""

from collections import Counter
from itertools import product

SITES = range(38)
PAIRS = ((0, 3), (3, 12), (1, 4), (10, 19), (12, 15), (17, 26))


def diff(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def check(rows, chart, unpack, join, h):
    roster, start, _ = chart
    ones = dict.fromkeys(SITES, 1)
    assert [(u, v, paid) for u, v, _, paid, _, _ in rows] == [
        (u, v, b) for u, v in PAIRS for b in (False, True)
    ]
    tables = {}
    for u, v, k, paid, setup, probes in rows:
        assert k == 0 and roster[u][0][start[u]] == v
        doors, stock, xs, sent, n = join(
            unpack(setup), roster, start, ones, {u if paid else v: 1}
        )
        assert stock == {**ones, v: 2} and n == int(paid) and not any(xs.values())
        assert sent[u, v] == n and doors == {**start, u: (start[u] + n) % 3}
        assert [(p, r) for p, r, _ in probes] == list(
            product([None, *SITES], (False, True))
        )
        amounts = {}
        for p, reverse, tapes in probes:
            w = unpack(tapes)
            assert set(w) == set(SITES)
            _, final, exits, _, tasks = join(
                w, roster, doors, stock, {} if p is None else {p: 1}
            )
            assert final == ones and sum(exits.values()) == 1 + (p is not None)
            # Independent service orders need not give the same receipt order or payload.
            counts = {i: Counter(x % 8 for x in w[i]) for i in SITES}
            directed = tuple(counts[i][side] for i in SITES for side in range(3))
            assert sum(directed) == tasks
            if reverse:
                assert amounts[p] == directed
            else:
                amounts[p] = directed
        tables[u, paid] = [diff(amounts[p], amounts[None]) for p in SITES]
    contrasts = {}
    for u, v in PAIRS:
        contrasts[u] = [
            diff(a, b) for a, b in zip(tables[u, True], tables[u, False], strict=True)
        ]
    # The fifth comparison is in the span of the second alone, component
    # by component. No rank tolerance or fit of an unknown price vector.
    null = contrasts[3]
    base = diff(null[23], null[20])
    for p, row in enumerate(contrasts[12]):
        if p in (4, 17, 18, 21, 22, 23, 26, 28, 31, 32, 35, 36, 37):
            assert not any(row)
        elif p in (3, 6):
            assert row == base
        else:
            assert diff(row, base) == diff(null[15 if p == 12 else 4], null[12])
    results = []
    for u, v in PAIRS:
        work = [sum(row) for row in contrasts[u]]
        results.append((h[u] - h[v], sum(x != 0 for x in work), min(work), max(work)))
    assert results == [
        (0, 36, -12, 40),
        (0, 33, -4, 20),
        (0, 38, 2, 68),
        (0, 17, -2, 23),
        (2, 25, 0, 12),
        (2, 37, -8, 35),
    ]
    return results
