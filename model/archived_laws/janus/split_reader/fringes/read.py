"""Two projections of the last answers in unaltered Janus v1 settlements."""

from collections import Counter
from hashlib import sha256
import json
from math import fsum, log, sqrt
from multiprocessing import Pool
from pathlib import Path
import sys

from ..directed import TABLE, native, transition
from ..turn import gram, pair, weights

FIRST, COUNT = 49500000, 2048
HERE = Path(__file__).parent
G = 1/sqrt(5)
S = sqrt(1-G**2)
BIAS = ((3+sqrt(5))/(7+sqrt(5)), -G)


def signed(page):
    q, w, _, _ = page
    return q if w > 0 else TABLE[q].index(6)


def classify(triple):
    transition(triple)
    p, v, r = map(signed, triple)
    det = weights(v, p, r)[1]
    return TABLE[p][v], TABLE[p][r], TABLE[v][r], (det > 1e-8)-(det < -1e-8)


def collect(lines, pool, first=FIRST, count=COUNT):
    digest = sha256()
    histogram = Counter()
    seeds = range(first, first+count)
    for seed, line, expected in zip(seeds, lines, pool.imap(native, seeds), strict=True):
        index, signature, book = json.loads(line)
        if seed != index or len(book) != 80 or expected != (signature, book):
            raise ValueError(f"Different settlement at {seed}")
        digest.update(line.rstrip(b"\r\n")+b"\n")
        histogram.update(map(classify, book))
    return dict(first=first, count=count, digest=digest.hexdigest(),
                rows=[[*key, n] for key, n in sorted(histogram.items())])


def scores(i, j, k, orientation):
    a, b = gram(i), gram(j)
    if a == -1:
        raise ValueError("An antipodal reset is forbidden")
    yield "middle", a
    yield ("parallel" if j in (0, 6) else "oblique"), 1 if b > 0 else -1
    yield "reset", b
    if i != 0:
        horizontal, vertical = pair(i, j, k, orientation)
        yield "horizontal", horizontal/(S*S)
        yield "vertical", vertical/(S*S)


def report(data):
    for group, bias in enumerate(BIAS):
        means = dict(middle=bias, parallel=bias, oblique=G*bias,
                     reset=bias/3, horizontal=1/3, vertical=0)
        terms = {key: [] for key in means}
        counts = Counter()
        for i, j, k, sign, n in data["rows"]:
            if (i == 4) == bool(group):
                for key, x in scores(i, j, k, sign):
                    terms[key].append(n*x)
                    counts[key] += n
        for key, expected in means.items():
            n = counts[key]
            yield group, key, n, fsum(terms[key])/n, sqrt(2*log(480)/n), expected


if __name__ == "__main__":
    if sys.argv[1:] == ["--report"]:
        for row in report(json.loads((HERE/"results.json").read_text())):
            print(*row)
    elif sys.argv[1:] in ([], ["--repeat"]):
        series = (49510000, 4096) if sys.argv[1:] else (FIRST, COUNT)
        with Pool(8) as pool:
            result = collect(sys.stdin.buffer, pool, *series)
        print(json.dumps(result, separators=(",", ":")))
    else:
        raise SystemExit("Expected no arguments, --repeat or --report")
