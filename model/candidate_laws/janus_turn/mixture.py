"""Separate two conditional entropy hypotheses on new settled books."""

from collections import Counter
from hashlib import sha256
import json
from math import atanh, log, sqrt
from pathlib import Path
import sys

from . import law, reader, trial

SERIES = [(0, 44170000, 4096), (1, 44180000, 512)]
SIGNS = (-1, 1)
C = 1/sqrt(5)
D = (sqrt(5)-1)/4
BETA = D**3
GAMMA = D**2*sqrt(1-D**2)


def affine(sigma):
    return GAMMA*sqrt(2/5 + 2*sigma*C/5)


def price(sigma, t):
    k = C**2 + BETA*(sigma*C-C**2)
    return sum(atanh(t/y) for y in (1-2*C+k, 1-k, 1-k, 1+2*C+k))/4


def optimum():
    total = sum(map(affine, SIGNS))
    lo, hi = 0, total
    for _ in range(60):
        m = (lo+hi)/2
        if price(1, m) < price(-1, total-m):
            lo = m
        else:
            hi = m
    return {-1: total-m, 1: m}


def read(data, level):
    reader.validate(data, level)
    near = data["near"]
    side = law.network.side
    for h, book in enumerate(data["books"]):
        for word, heard, _ in book[1:-1]:
            for i, p in enumerate(reader.inputs(near, h, heard)):
                a, b = map(reader.signed, word[1+2*i:3+2*i])
                vote = law.orientation(b, a, p)
                if vote:
                    yield side(p, a)*side(a, b)*side(b, p), vote
                else:
                    yield 0, 0


def series(kernel, level, first, count):
    digest = sha256()
    cells = Counter()
    for line in trial.run(kernel, level, first, count, 1):
        digest.update(line)
        cells.update(read(json.loads(line), level))
    return dict(level=level, first=first, count=count, digest=digest.hexdigest(),
                repeated=cells[0, 0],
                distinct=[[s, cells[s, -1], cells[s, 1]] for s in SIGNS])


def report(run):
    for sigma, minus, plus in run["distinct"]:
        n = plus+minus
        if not n:
            raise ValueError("Missing axis class")
        mu, err = (plus-minus)/n, sqrt(2*log(160)/n)
        yield sigma, mu, err, price(sigma, mu-err), price(sigma, mu+err)


if __name__ == "__main__":
    if sys.argv[1:] == ["--report"]:
        print("One vote", optimum())
        for data in json.loads(Path(__file__).with_suffix(".json").read_text()):
            print(data["level"], list(report(data)))
    else:
        print(json.dumps([series(sys.argv[1], *s) for s in SERIES], indent=2))
