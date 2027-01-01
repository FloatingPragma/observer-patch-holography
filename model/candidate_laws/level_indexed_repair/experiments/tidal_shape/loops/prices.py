"""Can two launchers use the same local prices at observer 5?"""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "listener.py"))
BASES = (12, 0)


def intervals(books, row, source, label=None):
    """One trial only. Match issues and receipts by directed ordinal."""
    targets = row["roster"][str(source)][0]

    def arrivals(v):
        counts = Counter()
        for i, (incoming, peer) in enumerate(books[v]):
            # Physical peers survive a reversal of the receiver's priority.
            key = (v, peer, incoming) if label is None else label(v, i)
            if key is not None:
                counts[key] += 1
            if incoming and peer == source:
                yield counts.copy()

    streams = {v: arrivals(v) for v in targets}
    # The moved grant is between 46 and 14. Both launchers still buy seven.
    assert source in BASES and row["collar"]["grants"][str(source)] == 7
    stock = row["start"][str(source)][2] + 7
    intake = ()
    previous = {}
    rows = []
    for incoming, run in groupby(books[source], key=lambda entry: entry[0]):
        group = tuple(peer for _, peer in run)
        if incoming:
            intake = group
            stock += len(group)
            continue
        here = [next(streams[v]) for v in group]
        # A longer uninterrupted run spans visits. Consume its ordinals
        # and stock, but make no comparison using those launches.
        if len(group) > 3:
            stock -= len(group)
            continue
        assert len(group) == min(3, stock - 1) and len(set(group)) == len(group)
        for j in range(len(group) - 1):
            key = stock, intake, group, j
            if key in previous:
                left, right = previous[key]
                # Interval on first receiver minus interval on second.
                delta = here[j] - left
                delta.subtract(here[j + 1] - right)
                rows.append(delta)
            previous[key] = here[j], here[j + 1]
        stock -= len(group)
    assert stock == 1 and all(next(it, None) is None for it in streams.values())
    return rows


def rank(rows, keys, certificate=False):
    """A positive row in the span forces every nonnegative price to vanish."""
    pivots = {}

    def reduce(vector):
        for i, pivot in sorted(pivots.items()):
            if vector[i]:
                vector = [x - vector[i] * y for x, y in zip(vector, pivot)]
        return vector

    for row in rows:
        v = reduce([Fraction(row[k]) for k in keys])
        if any(v):
            i = next(j for j, x in enumerate(v) if x)
            pivots[i] = [x / v[i] for x in v]
    if certificate:
        # Coordinates are (observer, peer, receipt flag).
        weights = {(3, 0, 1): 2, (3, 0, 0): 5, (3, 8, 1): 4}
        assert weights.keys() <= set(keys)
        assert not any(reduce([Fraction(weights.get(k, 1)) for k in keys]))
    return len(pivots)


def read(rows, columns, bases, certificate=False):
    matrix = [r for s in bases for r in rows[s]]
    keys = sorted(set().union(*(columns[s] for s in bases)))
    receipts = [k for k in keys if k[2]]
    assert len(keys) == 2 * len(receipts) == (30 if bases == BASES else 18)
    if len(bases) == 1:
        # The isolated solution counts one for a receipt from this launcher.
        counter = [k for k in receipts if k[1] == bases[0]]
        assert len(counter) == 3
        assert all(sum(r[k] for k in counter) == 0 for r in matrix)
    return len(matrix), rank(matrix, receipts), rank(matrix, keys, certificate)


def check():
    data = json.loads(decompress((HERE / "source.json.gz").read_bytes()))
    saved = json.loads(decompress((HERE / "listener.json.gz").read_bytes()))
    arms = L["S"]["A"], L["S"]["B"]
    columns = {}
    original = {}
    for kind, reverse in (
        ("collar", False),
        ("moved", False),
        ("collar", True),
        ("moved", True),
    ):
        pooled = {s: [] for s in BASES}
        for arm in arms:
            row = data[arm]
            books, _, _, _ = L["decode"](row, saved[arm], kind, reverse)
            roster = row["roster"]
            trial = {}
            for s in BASES:
                keys = {
                    (v, u, inc)
                    for v in roster[str(s)][0]
                    for u in roster[str(v)][0]
                    for inc in (0, 1)
                }
                assert columns.setdefault(s, keys) == keys
                trial[s] = intervals(books, row, s)
                pooled[s].extend(trial[s])
            if arm == arms[0] and kind == "collar" and not reverse:
                # The worked receipt comparison from 12 at 232 and 235.
                example = {
                    (27, 44): 1,
                    (27, 46): 1,
                    (27, 12): 1,
                    (5, 14): -1,
                    (5, 12): -1,
                }
                assert example in [
                    {(v, u): n for (v, u, inc), n in r.items() if inc and n}
                    for r in trial[12]
                ]
                assert read(trial, columns, BASES, True) == (48, 15, 24)

        assert {v for s in BASES for v, _, _ in columns[s]} == {3, 5, 7, 25, 27}
        result = [read(pooled, columns, (s,)) for s in BASES]
        result.append(read(pooled, columns, BASES, True))
        if kind == "collar":
            assert result == [(60, 8, 13), (35, 8, 13), (95, 15, 24)]
        else:
            assert result == [(52, 6, 11), (31, 8, 13), (83, 14, 23)]
        if reverse:
            assert pooled[0] == original[kind][0]
            pairs = zip(pooled[12], original[kind][12], strict=True)
            changed = sum(x != y for x, y in pairs)
            assert changed == (22 if kind == "collar" else 16)
        else:
            original[kind] = pooled
        print(kind, "reversed" if reverse else "ordinary", result)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
