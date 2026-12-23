"""Exact A3 likelihood identities on paired address views. No generated observer evidence."""

from collections import Counter
from itertools import product
import json
from .law import vertices


# Represent a+b sqrt(5) by (a,b). The common denominator is tracked separately.
def mul(left, right):
    a, b = left
    c, d = right
    return (a * c + 5 * b * d, a * d + b * c)


def plus(x, y):
    return (x[0] + y[0], x[1] + y[1])


def dot_code(i, j):
    # n_i n_j = 1 or -1 or ±sqrt(5)/5. Check from the actuator coordinates.
    def c(a):
        return (2 * a, 0) if abs(a) != 2 else (a // 2, a // 2)

    g = (0, 0)
    for x, y in zip(vertices[i], vertices[j], strict=True):
        g = plus(g, mul(c(x), c(y)))
    # 4 times squared norm is 10+2 sqrt5.
    return {(10, 2): 5, (-10, -2): -5, (2, 2): 1, (-2, -2): -1}[g]


def law_step(c, a, b):
    # Ten times the conditional probability via the geometric integral.
    return (5 + a * b * c, 0) if abs(c) == 5 else (5, a * b * c)


def support(keys):
    return product((-1, 1), repeat=keys)


def accumulate(table, outcome, value):
    if value != (0, 0):
        table[outcome] = plus(table.get(outcome, (0, 0)), value)


def count(table):
    return tuple(sum(v[k] for v in table.values()) for k in (0, 1))


def facts(codes):
    m = 1 + len(codes)
    # Common denominator for the joint desk law. Endpoint fair factors 1/2.
    den = 4 * 20 ** (m - 1)
    prior = {}
    parallel = {}
    truth = {}
    for choices in support(2 * m):
        pairs = tuple(zip(choices[::2], choices[1::2], strict=True))
        prob = (1, 0)
        for i, c in enumerate(codes):
            prob = mul(prob, law_step(c, pairs[i][1], pairs[i + 1][0]))
        if prob == (0, 0):
            continue
        accumulate(parallel, pairs, prob)
        end = next((j + 1 for j, (a, b) in enumerate(pairs) if a != b), m)
        accumulate(prior, pairs[:end], prob)
    # Live sampler law derived independently in the text. First sign is fair.
    for signs in support(m):
        wt = (2**m, 0)
        for j, c in enumerate(codes):
            wt = mul(wt, law_step(c, signs[j], signs[j + 1]))
        accumulate(truth, tuple((x, x) for x in signs), wt)
    assert all(count(b) == (den, 0) for b in (prior, parallel, truth))
    failed = []

    def restrict(book, mask):
        return {i: book[i] for i in mask if i < len(book)}

    def agreed(table, mask):
        reduced = {}
        for v, wt in table.items():
            r = restrict(v, mask)
            if len(r) == len(mask) and all(a == b for a, b in r.values()):
                accumulate(reduced, tuple(r.values()), wt)
        return reduced

    for flags in product((0, 1), repeat=m):
        mask = tuple(i for i, active in enumerate(flags) if active)
        j = 1 + max(mask, default=-1)
        expected = agreed(truth, mask)
        test = agreed(prior, mask)
        assert set(expected) == set(test)
        assert {k: mul(w, (2**j, 0)) for k, w in test.items()} == expected
        independent = agreed(parallel, mask)
        if {k: mul(w, (2 ** len(mask), 0)) for k, w in independent.items()} != expected:
            failed.append(mask)
    assert failed == ([(0, 2)] if m == 3 else [])
    return dict(
        scripts_support=len(truth),
        ordered_support=len(prior),
        masks=2**m,
        parallel_failing=failed,
    )


def check():
    counts = Counter()
    for m in (1, 2, 3):
        for qs in product(range(12), repeat=m):
            codes = tuple(dot_code(i, j) for i, j in zip(qs, qs[1:]))
            counts[codes] += 1
    panel = [
        dict(codes=c, multiplicity=n, **facts(c)) for c, n in sorted(counts.items())
    ]
    trials = sum(counts.values())
    tests = sum(p["multiplicity"] * p["masks"] for p in panel)
    assert (trials, tests, len(panel)) == (1884, 14424, 21)
    return dict(scripts=trials, subsets=tests, dot_product_lists=len(panel))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Checks require Python assertions")
    print(json.dumps(check(), indent=2))
