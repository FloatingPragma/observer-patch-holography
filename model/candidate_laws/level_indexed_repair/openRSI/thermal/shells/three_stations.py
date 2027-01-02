"""One exceptional gap for three radial clocks. See THREE_STATIONS.md."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A, B, W = 5170, 4720, 4300
# First possible ball radius and first radius covering all observed gaps.
COVER = {A: (18, 21), B: (14, 19), W: (16, 17)}
EXTRA = {3142, 3321, 3506, 3697, 4085, 4089, 4290, 4501, 4716}
# (release, station, starting receipt ordinal, multiplier).
CERT = (
    (148, B, 2, 7),
    (148, W, 1, -7),
    (148, W, 2, 13),
    (1148, W, 1, 20),
    (3142, A, 3, 3),
    (3142, B, 3, 7),
    (3142, W, 3, -10),
    (3321, B, 5, 47),
    (3323, A, 3, -3),
    (3323, W, 3, 3),
    (3506, A, 3, -3),
    (3506, B, 3, -7),
    (3506, W, 3, 10),
    (4298, A, 3, 3),
    (4298, W, 3, -3),
    (4509, B, 3, 54),
    (4509, B, 4, -13),
    (4509, W, 3, -54),
    (4511, W, 1, 45),
    (4511, W, 2, -22),
    (4941, B, 4, 14),
    (5166, A, 2, 8),
    (5166, A, 4, 40),
    (5166, B, 6, 40),
    (5166, W, 3, -40),
    (5397, A, 6, 7),
    (5397, B, 2, 7),
    (5397, W, 3, -7),
    (5401, A, 3, 8),
    (5401, B, 3, -8),
    (5403, B, 5, -60),
    (5403, B, 6, -60),
    (5403, W, 3, 60),
    (5632, A, 4, -32),
    (5632, A, 6, -7),
    (5632, B, 6, -25),
    (5632, W, 3, 32),
)


def check():
    c = run_path(str(HERE / "common_rates.py"))
    raw = decompress((HERE / "common_rates.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == c["DIGEST"]
    paths = {p[0]: p for p in json.loads(raw)}
    assert len(paths) == 520 and sum(map(len, paths.values())) == 229132
    _, links, _, book = c["N"]["read"]()
    assert [sum(book[u][3:]) for u in COVER] == [215, 329, 370]
    dist = {u: c["distances"](links, u) for u in COVER}
    triples, balls, length = {}, {}, {}
    gap_count = Counter()
    for h, p in paths.items():
        for u, (start, last) in COVER.items():
            # Position zero is a grant even on release 4300.
            hits = [i for i, v in enumerate(p) if i and v == u]
            for j, (x, y) in enumerate(pairwise(hits), 1):
                gap_count[u] += 1
                key = (h, u, j)
                triples[key] = Counter(tuple(p[t - 1 : t + 2]) for t in range(x, y))
                receipts = p[x + 1 : y + 1]
                length[key] = y - x
                within = Counter(dist[u][v] for v in receipts)
                n = 0
                counts = []
                for i in range(last + 1):
                    n += within[i]
                    counts.append(n)
                assert counts[-1] == y - x
                balls[key] = counts
                excess = h in EXTRA and j == 3
                deficit = {A: [14, 8, 3, 0], B: [26, 20, 14, 8, 3, 0], W: [3, 0]}[u]
                assert [y - x - v for v in counts[start:]] == [
                    e * excess for e in deficit
                ]
                # Giving each of these six arrivals half price realizes
                # a common discount of three with all prices positive.
                assert sum(v in (1489, 1493, 1614) for v in receipts) == 6 * excess
    assert gap_count == {A: 1174, B: 1182, W: 1058}
    assert {(h, u, 3) for h in EXTRA for u in COVER} <= length.keys()
    residual = Counter()
    coeff = Counter()
    for h, u, j, m in CERT:
        for t, n in triples[h, u, j].items():
            residual[t] += m * n
        for i, v in enumerate(balls[h, u, j]):
            coeff[u, i] += m * v
    assert len(CERT) == 37 and not any(residual.values())
    for u, (start, last) in COVER.items():
        assert min(coeff[u, i] for i in range(start)) > 0
        assert all(coeff[u, i] == 0 for i in range(start, last + 1))

    def block(h, u, j):
        return sum((triples[h, u, t] for t in range(j, j + 3)), Counter())

    for h, i, n in [(3892, 1, 110), (3321, 1, 348)]:
        assert block(h, A, 3) == block(h, B, 3) == block(h, W, i)
        assert block(h, A, 3).total() == n
    assert [length[3142, B, i] for i in range(1, 6)] == [10, 30, 142, 22, 52]
    assert [length[3892, A, i] for i in (1, 2)] == [12, 4]
    for h, theta in [(3892, Fraction(53, 55)), (3894, Fraction(7, 32))]:
        a, b, d = (length[h, W, j] for j in range(1, 4))
        assert h not in EXTRA and Fraction(d, a + b + d) == theta
    print("3414 gaps, 27 exceptional, 37-term cancellation, 139/74 <= P/Q <= 142/74")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
