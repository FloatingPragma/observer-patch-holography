"""Report the planned tests without pooling or dropping a comparison."""

from fractions import Fraction
import json
from math import fsum, log, sqrt
from pathlib import Path

from . import passage

FORECAST = ((9, 27, 27, 1), (27, 1, 1, 3))


def tails(n, k, p):
    """Twice the smaller inclusive tail, capped at one. Exact arithmetic."""
    a, d = p.as_integer_ratio()
    b = d-a
    term = b**n
    below = 0
    for i in range(k):
        below += term
        term = term*(n-i)*a//((i+1)*b)
    total = d**n
    return min(Fraction(1), Fraction(2*min(below+term, total-below), total))


def lead(n, k, p, q):
    return k*log(p/q) + (n-k)*log((1-p)/(1-q))


def readings(data):
    for i, batch in enumerate(data):
        n = batch["count"]
        for j, k in enumerate(batch["routes"]):
            p, q = (Fraction(arm[j], 64) for arm in (FORECAST[i], FORECAST[1-i]))
            mean = fsum(x*m for x, m in zip(passage.BINS, batch["dots"][j], strict=True))/n
            yield batch["tag"], j, k, tails(n, k, p), lead(n, k, p, q), mean


def turns(table):
    for mask in range(1, 8):
        k = sum(m for j, m in enumerate(table) if j & mask == mask)
        p = Fraction(3, 4)**mask.bit_count()
        yield mask, k, tails(sum(table), k, p)


def load(name):
    return json.loads(Path(__file__).with_name(name+".json").read_text(encoding="utf-8"))


if __name__ == "__main__":
    data = load("passage")
    print("Tag, path, count, two-sided p, log lead, local mean")
    for tag, j, k, prob, score, mean in readings(data):
        print(tag, j, k, round(float(prob), 7), round(score, 2), round(mean, 6))
    print("Simultaneous half-width", sqrt(2*log(320)/passage.N))
    for label, series in load("repeat").items():
        print(label, "turn subset, count, two-sided p")
        for subset, k, prob in turns(series["counts"]):
            print(subset, k, round(float(prob), 7))
        if label == "repeat":
            print("Log lead", lead(4096, series["counts"][7], 27/64, 382/1024))
