"""An order comparison from two incoming contacts and one outward report."""

from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
PATHS = json.loads((HERE / "paths.json").read_text(encoding="utf-8"))
FILE = HERE / "trials.json.gz"


def programmes(n):
    """The central setting and every rotation of three comparison words."""
    yield "B" * (2*n)
    for i in range(2*n):
        for middle in ("AB", "AC", "BC"):
            word = "A" * (n-1) + middle + "C" * (n-1)
            yield word[i:] + word[:i]


def result(record):
    """Use only the receiver's two payers and its own intervening issue."""
    u, v, raw, report = record
    assert u != v and u in (3, 4, 5) and v in (3, 4, 5)
    first, second, third = bytes.fromhex(raw)
    assert first % 8 in (u, v)
    together = second % 8 >= 3
    other, issue = (second, third) if together else (third, second)
    assert {first % 8, other % 8} == {u, v} and issue % 8 < 3
    assert first >> 3 == (1 if first % 8 == u else 2)
    assert other >> 3 == (1 if other % 8 == u else 2)
    prediction = 0 if together else (-1 if first % 8 == u else 1)
    # A different observer sees only the union on the first outward ticket.
    assert issue >> 3 == report == {-1: 1, 0: 3, 1: 2}[prediction]
    return prediction


def bound(n):
    """Sum the early and late rotations. No common rate across sites."""
    rows = list(programmes(n))
    assert n >= 2 and len(rows) == len(set(rows)) == 6*n + 1
    for j in range(2*n):
        assert Counter(w[j] for w in rows[1::3]) == {"A": n, "B": 1, "C": n-1}
        assert Counter(w[j] for w in rows[2::3]) == {"A": n, "C": n}
        assert Counter(w[j] for w in rows[3::3]) == {"A": n-1, "B": 1, "C": n}
    return Fraction(n-1, n), Fraction(n, n-1)


def check(data):
    assert set(data) == set(PATHS)
    for key, (test, reference, pockets, out) in PATHS.items():
        n = len(pockets) // 2
        assert (len(test), len(reference), len(pockets)) == (4*n+3, 8*n+3, 2*n)
        assert test[0] == reference[0] and test[-1] == reference[-1]
        assert set(test) & set(reference) == {test[0], test[-1]}
        distinct = test + reference[1:-1] + out + [v for _, x, y in pockets for v in (x, y)]
        assert len(distinct) == len(set(distinct))
        assert {u for u, _, _ in pockets} <= set(test[1:-1])
        assert len({u for u, _, _ in pockets}) == 2*n
        tally = Counter()
        for word, row in zip(programmes(n), data[key], strict=True):
            programme, readings, hashes, depths = row
            assert word == programme and len(readings) == len(hashes) == 2
            assert all(len(bytes.fromhex(h)) == 32 for h in hashes)
            if key == "202":
                assert len(depths) == 2 and 0 <= depths[0] < 144 and 0 <= depths[1] < 150
            else:
                assert not depths
            before, after = map(result, readings)
            assert before == after == word.count("C") - word.count("A")
            tally[before] += 1
        assert tally == {-1: 2*n, 0: 2*n+1, 1: 2*n}
        yield int(key), test[0], test[-1], out[0], sum(tally.values()), bound(n)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    raw = gzip.decompress(FILE.read_bytes())
    print(sha256(raw).hexdigest())
    for row in check(json.loads(raw)):
        print(*row)
