"""Endpoint obstruction plus simultaneous safe routes on each admitted word."""

import argparse
from collections import deque
from fractions import Fraction as F
from hashlib import sha256
from itertools import accumulate, combinations, product
import json

from ....electric import swap_term
from . import compare as c, routes as r


def wire(h):
    # T_s ... T_0 B_0 ... B_d. List the positions of three individual ranks and B0.
    s = max(r.sites(h))
    d = max(r.ends(h, False))
    ids = list(range(s, -1, -1)) + list(range(10, d + 1))
    start = tuple(ids.index(i) for i in r.sites(h) + [10])
    goal = tuple(ids.index(i) for i in r.ends(h, False) + [10])
    edges = list(range(s - 1, -1, -1)) + list(range(10, d + 1))
    return start, goal, edges


def safe_route(h, p, b):
    start, goal, edges = wire(h)
    m = start[-1]

    def price(positions, q):
        # Omit fixed displacement squares. Hold F_s fixed, then use Gauss from
        # T_s inward. On B sum demands back towards the leg from the vacant end.
        a = [0] * (len(edges) + 1)
        for j, x in zip(positions, q, strict=True):
            a[j] = x
        T = sum((b + sum(q[:3]) - v) ** 2 for v in accumulate(a[: m - 1]))
        B = sum(v * v for v in accumulate(a[: m - 1 : -1]))
        return T + B

    conditions = []
    for k, lower in product(range(3), range(2)):
        q = [1, 1, 1, -3 * p]
        q[k] = -3 * lower
        if price(goal, q) <= price(start, q):
            conditions.append((q, price(start, q)))
    if not conditions:
        return []
    todo = deque([(start, [])])
    seen = {start}
    while todo:
        v, path = todo.popleft()
        if v == goal:
            return path
        for k, e in enumerate(edges):
            w = tuple(2 * k + 1 - i if i in (k, k + 1) else i for i in v)
            if w in seen:
                continue
            seen.add(w)
            if all(price(w, q) <= cap for q, cap in conditions):
                todo.append((w, path + [e]))
    raise AssertionError("no common route")


def replay(w, h, p, b, route, expected):
    word = list(c.release.insert(w, h, p)) + [0] * 7
    flux = r.gate.fields(word, b) + [0] * 7
    budget = sum(x * x for x in flux)
    for e in route:
        i, j = r.EDGES[e]
        step = swap_term(word[i], word[j], flux[e])
        word[i], word[j], flux[e] = step.left, step.right, step.flux
        assert sum(x * x for x in flux) <= budget
    assert flux == expected
    assert tuple(word[j] for j in r.occupancy(h, False)) == w and word[10] == 4 + p
    assert sum(x != 0 for x in word) == 10


def reidentify():
    # Fix any admitted first weak position. The other two remain uniform.
    tests = []
    for k in range(3):
        count = [0] * 36
        for a, b in product(range(3), repeat=2):
            for colours in c.DET:
                seq = iter(colours)
                w = [4 if j in (k, 3 + a, 6 + b) else next(seq) for j in range(9)]
                count = [
                    n + int(w[i] == w[j])
                    for n, (i, j) in zip(count, combinations(range(9), 2))
                ]
        assert count.count(0) == 9
        assert all(
            (hits == 0) == (i // 3 == j // 3)
            for hits, (i, j) in zip(count, combinations(range(9), 2))
        )
        tests.append(min(x for x in count if x))
    assert min(tests) == 72
    return dict(
        min_cross_hits=min(tests),
        trials=432,
        copies_for_99=min(n for n in range(100) if 2700 * 5**n < 6**n),
    )


def compare(p, b, patterns):
    routes = [safe_route(h, p, b) for h in range(5)]
    accepted = []
    delta = {}
    for h, i in product(range(10), range(3)):
        hits = 0
        for w in patterns[i]:
            ys, target = r.move(w, h, p, b, False)
            d = ys[-1] - ys[0]
            z = min(h, 4)
            k = next(j for j in range(3) if w[j] > 3)
            key = (z, w[k] - 4, k)
            assert delta.setdefault(key, d) == d
            if d <= 0:
                hits += 1
                replay(w, h, p, b, routes[z], target)
        accepted.append(hits)
    bounds = {}
    for duty in (2, 1):
        H, (x, *_), _ = c.release.folded(p, duty)
        u, _ = c.release.line(H, x, 1)
        rate = sum(y * y * k / 27 for y, k in zip(u, accepted, strict=True))
        eps = F(1, 10**10)
        bounds["full" if duty == 2 else "half"] = [
            max(0, int((rate - eps) * 10**10)),
            int((rate + eps) * 10**10) + 1,
        ]
    return dict(
        source="NP"[p],
        return_thirds=b,
        admitted_of_810=sum(accepted),
        rate_x1e10=bounds,
        admitted_per_27=accepted,
        exchange_edges=routes,
        change_x18=[
            [[delta[h, t, k] for k in range(3)] for t in range(2)] for h in range(5)
        ],
    )


def run():
    cases = []
    for p in range(2):
        _, patterns, _ = c.records(p)
        for b in [0] if p == 0 else [0, -1, -2]:
            cases.append(compare(p, b, patterns))
    return dict(
        source_sha256=sha256((c.HERE / "receipt.json").read_bytes()).hexdigest(),
        detector=reidentify(),
        cases=cases,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    text = json.dumps(run(), indent=2) + "\n"
    path = c.HERE / "branch.json"
    if parser.parse_args().write:
        path.write_text(text)
    assert path.read_text() == text
