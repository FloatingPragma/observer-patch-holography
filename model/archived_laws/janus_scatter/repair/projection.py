"""An observer comparison of two changes with the same single-page readings."""

from collections import Counter
from hashlib import sha256
import json
from math import fsum, log, log1p, sqrt
from multiprocessing import Pool
import sys

from . import trial
from .. import order, reader

D = 1/sqrt(5)


def contrast(p, page):
    """+/-2 on aligned axes, +/-1 otherwise. Use the actual signed reply."""
    q = reader.turn.signed(page)
    value = reader.turn.dot(p, q)
    return (2 if abs(value) == 1 else 1) * (1 if value > 0 else -1)


def collect(near, h, book, counts, pairs):
    for word, heard, _ in book[1:-1]:
        a = []
        for i, p in enumerate(reader.turn.inputs(near, h, heard)):
            first, second = word[1+2*i:3+2*i]
            a.append(contrast(p, first))
            counts[contrast(reader.turn.signed(first), second)] += 1
        counts.update(a)
        pairs[a[0], a[1]] += 1


def analyze(row):
    bad, no, yes, aligned = row["counts"]
    n = no+yes
    if bad or n == 0:
        raise ValueError("An aligned reversal or no oblique comparisons")
    total = aligned+n
    empirical = aligned*log(2)+no*log1p(-D)+yes*log1p(D)
    expected = log(2)/6 + 5/12*((1+D)*log1p(D)+(1-D)*log1p(-D))
    gaps = []
    for weight in (-0.25, 0.25):
        gaps.append(-fsum(k*log1p(weight*(a-D)*(b-D))
                          for a, b, k in row["pairs"] if abs(a) == abs(b) == 1))
    return (yes-no)/n, sqrt(2*log(80)/n), empirical/total, expected, *gaps


def repeat(kernel, pool, row):
    first, count = row["first"], row["count"]
    samples = [(i, None) for i in range(first, first+count)]
    digest = sha256()
    counts, pairs = Counter(), Counter()
    for line, data in order.verified(kernel, "routed", samples, pool, row["level"]):
        digest.update(line)
        for h, book in enumerate(data["books"]):
            collect(data["near"], h, book, counts, pairs)
    if digest.hexdigest() != row["digest"]:
        raise ValueError("Replay changed books")
    return dict(level=row["level"], digest=row["digest"],
                counts=[counts[i] for i in (-2, -1, 1, 2)],
                pairs=[[*key, k] for key, k in sorted(pairs.items())])


if __name__ == "__main__":
    if sys.argv[1] == "--report":
        for row in json.loads((trial.HERE / "projection.json").read_text()):
            print(row["level"], row["counts"], analyze(row))
    else:
        source = json.loads((trial.HERE / "results.json").read_text())
        with Pool(8) as pool:
            result = [repeat(sys.argv[1], pool, r) for r in source if r["rule"] == "routed"]
        print(json.dumps(result, separators=(",", ":")))
