"""Audit actual Janus Echo books on the two complete screens."""

from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from . import law, reader

RECORD = Path(__file__).with_name("results.json")
COUNT = 64


def check(books, near, level):
    """Check all arrivals against independent graph distances, including the last receipt."""
    n = len(books)
    _, rows = reader.forecast(level)
    assert len(near) == n == len(rows[0])
    for h, log in enumerate(books):
        d = reader.distances(near, h)
        assert len(log) == len(rows) + 1 == max(d) + 2
        for r, entry in enumerate(log):
            assert entry.tick == r and (entry.reply is None) == (r == len(rows))
            assert len(entry.new) == len(dict(entry.new))
            assert dict(entry.new) == {
                j: books[j][0].reply for j in range(n) if d[j] == r
            }
            assert entry.received == (
                tuple((j, books[j][r - 1].reply) for j in near[h]) if r else ()
            )
            if entry.reply is not None:
                assert len(entry.reply) == 3
                assert all(
                    p.x in (-1, 1)
                    and p.y in (-1, 1)
                    and p.x * p.y == p.w
                    and p.q in law.network.ports
                    for p in entry.reply
                )


def cube(books):
    return np.array(
        [[[tuple(p) for p in e.reply] for e in log[:-1]] for log in books],
        dtype=np.int16,
    ).transpose(1, 0, 2, 3)


def encoded(a):
    x, q, y, w = np.moveaxis(a, -1, 0)
    return ((q << 3) + 4 * (w > 0) + 2 * (y > 0) + (x > 0)).astype("u1").tobytes()


def values(a):
    return np.prod(a[..., 0], axis=2)


def receipts(level, count=COUNT):
    first = 14386000 + 1000 * level
    d, rows = reader.forecast(level)
    near = law.network.levels()[level][0].across.tolist()
    detectors = reader.detectors(level)
    pages = {arm: sha256() for arm in law.ARMS}
    journals = {arm: sha256() for arm in law.ARMS}
    hits = {arm: np.zeros(len(detectors), dtype=int) for arm in law.ARMS}
    positive = 0
    impulse = np.array([[(-1 if mask & 1 else 1) for mask in row] for row in rows])
    for k in range(count):
        for j, arm in enumerate(law.ARMS):
            books = law.settle(level, first + k, arm, order=(j + k) % 3)
            check(books, near, level)
            data = cube(books)
            pages[arm].update(encoded(data))
            journals[arm].update(sha256(repr(books).encode("ascii")).digest())
            field = values(data)
            # The source bit is read only after the fixed detectors have reported.
            answers = [
                reader.recover(reader.blind(books, selection))
                for selection in detectors
            ]
            target = field[0, 0]
            hits[arm] += np.equal(answers, target)
            if arm == "echo":
                original = data
                original_field = field
                positive += int(target > 0)
                for r, row in enumerate(rows):
                    for h, mask in enumerate(row):
                        val = 1
                        while mask:
                            bit = mask & -mask
                            val *= int(field[0, bit.bit_length() - 1])
                            mask -= bit
                        assert val == field[r, h]
            else:
                assert np.array_equal(data[..., [1, 3]], original[..., [1, 3]])
                if arm == "reverse":
                    assert np.array_equal(field * original_field, impulse)
                    for r, h in zip(*np.where(impulse < 0), strict=True):
                        assert r >= d[h]
                if arm == "still":
                    assert (field == field[:1]).all()
    return dict(
        level=level,
        first=first,
        count=count,
        positive=positive,
        contacts_sha256=sha256(bytes(j for group in near for j in group)).hexdigest(),
        hits={k: v.tolist() for k, v in hits.items()},
        impulse=[int((row < 0).sum()) for row in impulse],
        pages={k: v.hexdigest() for k, v in pages.items()},
        journals={k: v.hexdigest() for k, v in journals.items()},
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the journal checks")
    print(json.dumps([receipts(level) for level in (0, 1)]))
