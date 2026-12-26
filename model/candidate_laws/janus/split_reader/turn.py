"""Read the memory left after a middle verdict, separately for both signs."""

from collections import Counter
from functools import cache
from hashlib import sha256
import json
from math import fsum, log, sqrt
from pathlib import Path
import sys

from .directed import TABLE, native, transition

FIRST, COUNT = 44130000, 2048
HERE = Path(__file__).parent
SIGNS = (-1, 1)


def gram(distance):
    return {0: 1, 2: 1/sqrt(5), 4: -1/sqrt(5), 6: -1}[distance]


def dot(a, b):
    return gram(TABLE[a][b])


def volume(a, b, c):
    x, y, z = ([dot(i, j) for j in (0, 1, 4)] for i in (a, b, c))
    return fsum(x[i]*(y[i-2]*z[i-1] - y[i-1]*z[i-2]) for i in range(3))


@cache
def weights(u, q, v):
    # The volume of projections multiplies by the oriented anchor volume.
    transverse = dot(u, v) - dot(u, q)*dot(q, v)
    turn = volume(q, u, v)/sqrt(volume(0, 1, 4))
    return transverse, turn


def read(lines, replay_all=False):
    marks, histogram = Counter(), Counter()
    digest = sha256()
    for seed, line in zip(range(FIRST, FIRST + COUNT), lines, strict=True):
        index, signature, book = json.loads(line)
        if seed != index or len(book) != 80 or len(bytes.fromhex(signature)) != 32:
            raise ValueError(f"Bad book at {seed}")
        check = replay_all or seed in (FIRST, FIRST + COUNT - 1)
        if check and native(seed) != (signature, book):
            raise ValueError(f"Failed replay at {seed}")
        digest.update(line.rstrip(b"\r\n") + b"\n")
        for pages in book:
            transition(pages)  # checks all twelve entries
            (u, a, *_), (q, b, *_), (v, c, *_) = pages
            if abs(dot(u, q)) == 1:
                marks[a, int(a*b*dot(u, q))] += 1
            histogram[b, u, q, v] += a*c
    # Collapse settings with equal coefficients to finite integer sums.
    grouped = Counter()
    for (s, u, q, v), total in histogram.items():
        d = TABLE[u][q], TABLE[q][v], TABLE[u][v]
        turn = weights(u, q, v)[1]
        grouped[s, *d, (turn > 1e-8) - (turn < -1e-8)] += total
    return dict(digest=digest.hexdigest(),
                repeats=[[a, marks[a, 1], marks[a, -1]] for a in SIGNS],
                sums=[[*k, grouped[k]] for k in sorted(grouped)])


def pair(i, j, k, direction):
    a, b, c = map(gram, (i, j, k))
    return c-a*b, direction*sqrt(max(0, 1 + 2*a*b*c - a*a - b*b - c*c))


def report(data):
    for s, n, errors in data["repeats"]:
        if n <= 0 or errors:
            raise ValueError(f"Repeat test failed at {s}")
        yield s, n, 1 - (1/120)**(1/n)
    n = 80 * COUNT
    yield 9 * sqrt(2*log(240)/n)
    for s in SIGNS:
        sums = [(pair(*key), value) for sign, *key, value in data["sums"] if sign == s]
        yield s, *(9*fsum(x[i]*value for x, value in sums)/n for i in range(2))


if __name__ == "__main__":
    if sys.argv[1:] == ["--report"]:
        for item in report(json.loads((HERE / "turn.json").read_text())):
            print(item)
    elif sys.argv[1:] in ([], ["--all"]):
        data = read(sys.stdin.buffer, replay_all=bool(sys.argv[1:]))
        print(json.dumps(data, separators=(",", ":")))
    else:
        raise SystemExit("Expected --all, --report or no arguments")
