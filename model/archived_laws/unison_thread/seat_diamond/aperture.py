"""Every fixed contact aperture and an independent meter-noise comparison."""

from collections import Counter
from functools import lru_cache
from itertools import combinations
import json
from math import prod, log2, fsum, sqrt

import numpy as np

from . import read, settle as s


def subsets(items):
    for k in range(len(items) + 1):
        yield from combinations(items, k)


def project(packed, subset):
    out = Counter()
    for row, w in packed.items():
        out[bytes(row[j] for j in subset)] += w
    return out


@lru_cache(None)
def factors(n):
    key = 2
    d = Counter()
    while key * key <= n:
        while n % key == 0:
            d[key] += 1
            n //= key
        key += 1
    if n > 1:
        d[n] += 1
    return d


def logged(hist, den):
    # Exact prime exponents for 2^(den * H). Counts are integers,
    # normalized to the same denominator across all words.
    out = Counter()
    for p, k in factors(den).items():
        out[p] = k * den
    for n in hist.values():
        for p, k in factors(n).items():
            out[p] -= k * n
    return out


@lru_cache(None)
def lower(p):
    return (p**4096).bit_length() - 1


def compare(x, y):
    # Sign of the difference of the two scaled logarithms.
    z = x.copy()
    z.subtract(y)
    # Each 4096 log₂(p) lies in [lower(p), lower(p)+1).
    estimate = sum(lower(p) * n for p, n in z.items())
    if estimate + sum(min(n, 0) for n in z.values()) > 0:
        return 1
    if estimate + sum(max(n, 0) for n in z.values()) < 0:
        return -1
    num = prod(p**n for p, n in z.items() if n > 0)
    den = prod(p ** (-n) for p, n in z.items() if n < 0)
    return (num > den) - (num < den)


def aperture(book, words, weights, v, den):
    edges = sorted(book[0]["regions"][v]["seen"])
    packed = {}
    for m, values in weights.items():
        out = Counter()
        for key, p in values.items():
            out[bytes(words[key][edges].astype("u1"))] += int(den * p)
        read.require(sum(out.values()) == den, "fractional count")
        packed[m] = out
    data = {}
    contributions = {}
    best = worst = ()
    zeros = positive = at_least_one = 0
    for idx in subsets(range(len(edges))):
        pick = tuple(edges[j] for j in idx)
        delta = Counter()
        for m, hist in packed.items():
            row = project(hist, idx)
            data[m, pick] = row
            multiplier = -2 if book[m]["word"] in (0, 40) else 1
            for p, n in logged(row, den).items():
                delta[p] += multiplier * n
        contributions[pick] = delta
        sign = compare(delta, {})
        positive += sign > 0
        zeros += sign == 0
        at_least_one += compare(delta, {2: 4 * den}) >= 0
        if compare(delta, contributions[best]) > 0:
            best = pick
        if compare(delta, contributions[worst]) < 0:
            worst = pick

    def result(pick):
        return dict(
            edges=list(pick),
            extra=fsum(n * log2(p) for p, n in contributions[pick].items()) / (4 * den),
        )

    return data, dict(
        count=len(contributions),
        positive=positive,
        zero=zeros,
        at_least_one=at_least_one,
        maximum=result(best),
        minimum=result(worst),
        full=result(tuple(edges)),
    )


def independent(book, rows, words, edges):
    _, c = s.circuits(book[0]["mesh"])
    weight = 6 / np.abs(c).sum(1)
    coeff = c[:, edges] * weight[:, None] / 3
    measures = []
    for key, row in rows.items():
        m, _, fresh = key
        if not fresh:
            continue
        w = words[key][edges]
        a, b, x = w // 27, w // 9 % 3, w // 3 % 3
        r = x - (a + b) / 2
        obs = np.array([row["meter"][row["edges"].index(e)] for e in edges])
        target = 4 * (r @ r)
        meter = 4 * (r @ (obs - (b - a) / 2))
        variance = 16 * (6 * (r @ r) + 3 * 13 / 25 * sum((coeff @ r) ** 2))
        contrast = (-2 if book[m]["word"] in (0, 40) else 1) / (4 * s.CHECK)
        measures.append((target, meter, variance, contrast))
    exact, y, var, h = np.array(measures).T
    total = sum(exact)
    sd = sqrt(sum(var))
    return dict(
        count=len(y),
        fair=total,
        meter=sum(y),
        coefficient=sum(y) / total,
        se=sd / total,
        z=(sum(y) - total) / sd,
        contrast_fair=h @ exact,
        contrast_read=h @ y,
        contrast_noise_se=sqrt(h**2 @ var),
    )


def report():
    book = s.outlines()
    rows = read.load()
    words = {k: read.check_packet(book[k[0]], k, r) for k, r in rows.items()}
    weights = {
        v: {m: read.tree(book, rows, words, m, v) for m in book} for v in s.ANCHORS
    }
    den = int(
        1 / min(min(w.values()) for arms in weights.values() for w in arms.values())
    )
    results = {}
    tables = []
    for v in s.ANCHORS:
        data, summary = aperture(book, words, weights[v], v, den)
        edges = summary["full"]["edges"]
        results[str(v)] = dict(**summary, fresh=independent(book, rows, words, edges))
        tables.append(data)
    a, b = tables
    common = a.keys() & b.keys()
    read.require(all(a[k] == b[k] for k in common), "shared comparisons disagree")
    return dict(denominator=den, common=len(common) // len(book), anchors=results)


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
