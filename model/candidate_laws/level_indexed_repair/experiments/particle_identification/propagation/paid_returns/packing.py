"""Check the first-door conditions with the reverse cyclic order of omissions."""

from functools import cache
import gzip
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
trial = run_path(str(HERE / "blind.py"))
routes = trial["routes"]
FRAME = trial["FRAME"]
SOURCE = trial["SOURCE"]


class Unresolved(AssertionError):
    """The allowed outside inputs leave two different contact bounds."""


@cache
def geometry():
    sphere = run_path(str(HERE.parents[1] / "sphere202.py"))
    n = 4**6
    edges = [sphere["opposite_side"](202, h, k) for h in range(n) for k in range(3)]
    neighbours = np.array([min(int(v), n) for v, _ in edges]).reshape(n, 3)
    back = np.array([k for _, k in edges]).reshape(n, 3)
    return neighbours, back


def predict(a, need, fixed=FRAME + (SOURCE,), *, next_response=False):
    """Enclose each prefix, optionally through the response to its last offers."""
    neighbours, back = geometry()
    n = len(neighbours)
    assert a.sink == 2 * n
    assert np.all(a.stock[:-1:2][a.active[:-1:2]] == 4)
    assert np.all((1 <= a.stock[a.active]) & (a.stock[a.active] <= 4))
    reserve = (0, a.stock[1:a.sink:2] - 1)
    known = np.zeros(2 * n + 1, bool)
    known[list(fixed)] = True
    assert known[a.sink] == 0 and not known[~a.active].any()
    assert known[list(need)].all()
    # Reserve two distinct indices for external inputs and true collectors.
    feeds = neighbours.copy()
    feeds[(neighbours < n) & (neighbours % 257 == 139)] = n + 1
    assert np.all(feeds[list(u // 2 for u in need)] < n)
    bias = np.zeros((2, 2, n, 3), dtype=np.int32)
    for lane in (0, 1):
        ids = np.minimum(2 * feeds + 1 - lane, 2 * n)
        offset = (a.hand[ids] - 1 - back) % 3
        bias[0, lane] = np.where(known[ids], 2 - offset, 0)
        bias[1, lane] = np.where(known[ids], 2 - offset, 2)
        bias[:, lane, feeds >= n] = 0

    # Count missing rather than paid jobs. No exterior contact can miss
    # more than once per opportunity. A collector always misses.
    missed = np.zeros((2, 2, n + 2), dtype=np.int32)
    books = {u: bytearray() for u in need}
    paid = dict.fromkeys(need, 0)
    absent = np.zeros((2 * n, 3), dtype=np.int32)
    pending = set(need)
    for t in range(320):
        lane = t % 2
        incoming = (missed[:, 1-lane, feeds] + bias[:, lane]) // 3
        spent = np.maximum(0, incoming.sum(axis=2) - reserve[lane])
        missed[:, lane, :n] = spent
        missed[1, lane, n] += 3
        missed[:, lane, n+1] += 3
        for u in tuple(pending):
            if u % 2 != lane:
                continue
            h = u // 2
            if not np.array_equal(incoming[0, h], incoming[1, h]):
                raise Unresolved(u, len(books[u]))
            gap = incoming[0, h] - absent[u]
            assert ((gap == 0) | (gap == 1)).all()
            absent[u] = incoming[0, h]
            book = books[u]
            start = len(book)
            if t:
                senders = [int(a.near[u, d]) for d in range(3) if gap[d] == 0]
                book.extend(3 + r for r, v in enumerate(a.priority[u]) if v in senders)
            total = 3 * (t // 2 + 1) - int(spent[0, h])
            assert 0 <= total - paid[u] <= 3
            book.extend((int(a.hand[u]) + i) % 3 for i in range(paid[u], total))
            paid[u] = total
            if next_response:
                assert start <= need[u]
                if start == need[u]:
                    assert len(book) > start
                    pending.remove(u)
            elif len(book) >= need[u]:
                pending.remove(u)
        if not pending:
            if next_response:
                return {u: bytes(b) for u, b in books.items()}
            return {u: bytes(b[:need[u]]) for u, b in books.items()}
    raise AssertionError("Insufficient replies for the registered test")


def verify():
    data = gzip.decompress(routes["ARCHIVE"].read_bytes())
    _, uses = trial["test"]["check"](data)
    answers = {}
    for key, a, words in routes["unpack"](data):
        case, skip, reverse = key
        if case != "original":
            continue
        need = {u: m for u, m in uses[key].items() if m}
        assert len(need) == 23
        predicted = predict(a, need)
        for u, b in predicted.items():
            assert b == bytes(x & 7 for x in words[u][:len(b)])
        answers[skip, reverse] = tuple(
            trial["test"]["local"](predicted[u], c)
            for u, c in zip(routes["PATH"], routes["CREDITS"], strict=True)
        )
    return answers


def opportunities(level):
    """Keep offsets divisible by 257 and discard up to seven protected blocks."""
    assert level >= 6
    return max(0, (20 * 4**(level - 6) + 256) // 257 - 7)


def groups(level, numerator=1, denominator=3):
    """Lower bound on the number of disjoint groups for a specified symbol."""
    assert 0 < 3 * numerator <= denominator
    k = len(FRAME) + 1
    size = (denominator**k + numerator**k - 1) // numerator**k
    return opportunities(level) // size


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(verify())
    print(len(FRAME), groups(202), groups(202, 7, 25))
    print(next(l for l in range(6, 203) if groups(l)))
