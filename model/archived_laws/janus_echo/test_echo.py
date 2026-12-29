"""Settlement, field transfer, and sharp limits on a blinded reader."""

from collections import Counter
import json
from itertools import product
from math import log, sqrt, prod
from hashlib import sha256
import pytest
from . import trial, reader, law


@pytest.mark.parametrize("level", [0, 1])
def test_books(level):
    seed = 14386000 + 1000 * level
    books = law.settle(level, seed)
    assert books == law.settle(level, seed, order=1) == law.settle(level, seed, order=2)
    near = law.network.levels()[level][0].across.tolist()
    trial.check(books, near, level)
    with pytest.raises(AssertionError):
        trial.check(books[:-1], near, level)
    duplicated = books[0][0]._replace(new=books[0][0].new * 2)
    with pytest.raises(AssertionError):
        trial.check([[duplicated, *books[0][1:]], *books[1:]], near, level)
    original = law.law.run(level, law.law.opening(len(near), seed))[1]
    assert all(log[0].reply == original[h][0][h][0] for h, log in enumerate(books))
    for selection in reader.detectors(level):
        view = reader.blind(books, selection)
        assert all(r > 0 and h > 0 for r, h in view)
        assert reader.recover(view) == law.field(books[0][0].reply)
        first = next(iter(view))
        a, b, c = view[first]
        view[first] = (a._replace(x=-a.x, y=-a.y), b, c)
        assert reader.recover(view) == -law.field(books[0][0].reply)


def test_orientation():
    # All pole orientation coins, at every possible three-bit local correction.
    signs = list(product((-1, 1), repeat=3))
    for r in signs:
        table = Counter(
            tuple(r[i] * s[i] * s[(i + 1) % 3] for i in range(3)) for s in signs
        )
        assert table == {s: 2 for s in signs if prod(s) == prod(r)}
        for i in range(3):
            assert len({(s[i], s[(i + 1) % 3]) for s in table}) == 4


def tied(pairs):
    mask, flips = reader.span(pairs)
    assert mask is None and flips & 1
    assert all((flips & v).bit_count() % 2 == 0 for _, v in pairs)
    return flips


@pytest.mark.parametrize(
    "level,sizes,limit,ambiguity", [(0, (9, 11), 3, 1), (1, (9, 27, 37), 5, 69905)]
)
def test_detection(level, sizes, limit, ambiguity):
    dist, rows = reader.forecast(level)
    groups = reader.detectors(level)
    assert tuple(map(len, groups)) == sizes
    used = set()
    for group, limits in zip(groups, reader.PATCHES[level], strict=True):
        low, high, stop = limits
        authors = {h for r, h in group}
        assert not used & authors
        used.update(authors)
        assert all(low <= dist[h] <= high and low <= r <= stop for r, h in group)
        result = 0
        for r, h in group:
            result ^= rows[r][h]
        assert result == 1
        tied(reader.queries(level, low, high, stop - 1))
        for missing in group:
            tied([((r, h), rows[r][h]) for r, h in group if (r, h) != missing])
    # Allow the distant detector even its own initial data.
    assert (
        tied(
            [
                ((r, h), row[h])
                for r, row in enumerate(rows)
                for h, k in enumerate(dist)
                if k > limit
            ]
        )
        == ambiguity
    )
    assert all(
        row[h] & 1 == 0 for row in rows for h, k in enumerate(dist) if k == max(dist)
    )
    assert any(row[h] & 1 for row in rows for h, k in enumerate(dist) if k == limit)


def test_summary():
    data = json.loads(trial.RECORD.read_text(encoding="utf-8"))
    assert [r["first"] for r in data] == [14386000, 14387000]
    for level, row in enumerate(data):
        near = law.network.levels()[level][0].across.tolist()
        assert (
            row["contacts_sha256"]
            == sha256(bytes(j for group in near for j in group)).hexdigest()
        )
        assert row["count"] == 64
        assert row["impulse"] == [
            sum(v & 1 for v in group) for group in reader.forecast(level)[1]
        ]
        for arm in law.ARMS:
            assert (
                len(bytes.fromhex(row["pages"][arm]))
                == len(bytes.fromhex(row["journals"][arm]))
                == 32
            )
            assert len(row["hits"][arm]) == len(reader.PATCHES[level])
            for n in row["hits"][arm]:
                if arm in ("echo", "reverse"):
                    assert n == 64
                else:
                    assert abs(n / 64 - 0.5) < sqrt(log(2000) / 128)
