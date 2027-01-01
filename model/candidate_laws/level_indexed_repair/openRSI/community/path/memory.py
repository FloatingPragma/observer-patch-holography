"""Check finite-memory readings on actual entrances and the sharp lag tests."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SRC = run_path(str(HERE / "check.py"))


def correlations(y):
    # No circular indexing in the measured comparisons. Every lag has
    # twenty-one recorded pairs on the same uninterrupted release.
    assert len(y) == 42 and y[:21] == y[21:]
    total = sum(y[:21])
    c = [21 * sum(y[i] * y[i + j] for i in range(21)) - total**2 for j in range(22)]
    assert c[0] > 0 and c[0] + 2 * sum(c[1:11]) == 0
    assert c[21] == c[0] > c[20] == c[1]
    return [F(v, c[0]) for v in c]


def observe(row):
    doors, books = SRC["replay"](row)
    records = SRC["labels"](doors, books)
    triples = [s for s, _ in records[27:69]]
    assert len(set(triples)) == 21 and triples[:21] == triples[21:]
    # The 21 indicators span the comparison space. Check each pair by
    # polarization, retaining the physical ordering at the 21 later lags.
    for i, s in enumerate(triples[:21]):
        correlations([int(v == s) for v in triples])
        for j, u in enumerate(triples[:i]):
            d = min(i - j, 21 - i + j)
            c = correlations([int(v == s) - int(v == u) for v in triples])
            assert all(c[k] == (-F(1, 2) if k == d else 0) for k in range(1, 11))
    # Example. Mark the preceding two trips if both paid through A's
    # first two door numbers in either order.
    words = [trip[0][1] for _, trip in records]
    y = [int({words[i - 2], words[i - 1]} == {0, 1}) for i in range(27, 69)]
    correlations(y)


def margins():
    def slope(t):
        return 11 * t**10 + 10 * t**11 - 1

    def value(t):
        return (1 - t + 2 * t**11) / (1 + t)

    lo, hi = F(0), F(3, 4)
    assert slope(lo) < 0 < slope(hi) and 1 - hi > 2 * hi**11
    for _ in range(48):
        t = (lo + hi) / 2
        if slope(t) > 0:
            hi = t
        else:
            lo = t
    assert slope(lo) <= 0 <= slope(hi)
    lower = (1 - hi + 2 * lo**11) / (1 + hi) / 20
    upper = value(hi) / 20
    assert F("0.00955429323") < lower <= upper < F("0.00955429324")
    print("Ten-lag minimum maximum error in (0.00955429323, 0.00955429324)")


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    data = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(data).hexdigest() == SRC["DIGEST"]
    rows = [r for r in json.loads(data) if r["funds"] == [600, 0]]
    assert len(rows) == 12
    for row in rows:
        observe(row)
    print(len(rows), "releases, 252 phase indicators and 2520 contrasts")
    margins()


if __name__ == "__main__":
    main()
