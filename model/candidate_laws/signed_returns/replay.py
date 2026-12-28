"""Independent book-only solver. No clock, lane service index or reader object."""

from bisect import bisect_right
from fractions import Fraction

import numpy as np


def locations(near, slot, books):
    """Match directed ordinals. Check masks from the two original books."""
    out, into = {}, {}
    masks = {}
    for u, book in books.items():
        code = np.frombuffer(book, dtype="u1") & 7
        credit = np.cumsum(code >= 3, dtype=np.int32)
        for k, v in enumerate(near[u]):
            if v in books:
                out[u, v] = memoryview(credit[code == k])
                masks[u, v] = np.frombuffer(book, dtype="u1")[code == k] >> 3
        for k, v in enumerate(slot[u]):
            if v in books:
                into[v, u] = memoryview(credit[code == 3 + k])
    assert out.keys() == into.keys() and all(len(out[k]) == len(into[k]) for k in out)
    for u, book in books.items():
        raw = np.frombuffer(book, dtype="u1")
        for k, v in enumerate(slot[u]):
            if v in books:
                assert np.array_equal(masks[v, u], raw[(raw & 7) == 3 + k] >> 3)
    return out, into


def solve(near, books, index, opening, *, keep=True):
    """Forward substitution using credit inequalities at the two ends.

    Integer numerators have implicit common denominator 3**stage.
    The relay adds pairwise differences. A source pays the sum of claims.
    """
    out, into = index
    entitled = {u: (0, (opening.get(u, 0),) * 3) for u in books if u % 2 == 0}
    history = {}
    answered = {}
    scale = 1
    while entitled:
        incoming = {}
        for u, (cut, values) in entitled.items():
            history[u] = values
            for v, num in zip(near[u], values):
                if (u, v) not in out:
                    continue
                ds = out[u, v]
                # Index of first issue after all required credits, or the end.
                j = bisect_right(ds, cut - 1)
                if j == len(ds):
                    continue
                tick = into[u, v][j]
                key = (u, v, j + 1)
                assert key not in answered
                answered[key] = ds[j], tick, Fraction(num, scale)
                incoming.setdefault(v, {})[u] = (tick, num)
        entitled = {}
        # Each retained reading is two stages older than the next numerator.
        for v, sources in incoming.items():
            if len(sources) < 3:
                continue
            ticks, scores = zip(*(sources[w] for w in near[v]))
            if v % 2:
                old = history.get(v, (0, 0, 0)) if keep else (0, 0, 0)
                values = tuple(
                    9 * x + sum(q - r for r in scores) for q, x in zip(scores, old)
                )
            else:
                values = (9 * history[v][0] - sum(scores),) * 3
            entitled[v] = max(ticks), values
        scale *= 3
    return answered
