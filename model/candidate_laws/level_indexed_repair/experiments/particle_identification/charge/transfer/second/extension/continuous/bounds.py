"""Exact reach of one excess with every changed ternary reading inside the moving panel."""

from collections import Counter, defaultdict
from functools import cache
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
prior = run_path(str(HERE.parent / "check.py"))
contacts, working, add = (prior[x] for x in ("contacts", "working", "add"))
weights, offsets = prior["calibrate"](prior["book"](prior["CHARGE"] / "books.json.gz"))


@cache
def ball(site, r):
    if not r:
        return frozenset({site})
    inner = ball(site, r - 1)
    return inner | {v for u in inner for v in contacts(u) if working(v)}


def audit(radius):
    endpoints = defaultdict(set)
    tails = Counter()
    lengths = Counter()
    furthest = 0
    matches = Counter()
    for source, sign in sorted(weights.items()):
        ready = {}
        delta = {source: sign}
        distances = {source: 0}

        def visit(u, n, previous=None):
            nonlocal furthest
            lengths[n] += 1
            if u not in distances:
                distances[u] = next(d for d in range(1, n + 1) if u in ball(source, d))
            d = distances[u]
            if d > radius:
                endpoints[u].add(source)
                tails[sign] += 1
                if u not in ready:
                    matches[previous, u, n] |= sign
            furthest = max(furthest, d)
            doors = contacts(u)
            old = ready.get(u)
            for k in range(3) if old is None else (old,):
                v = doors[k]
                if not working(v):
                    continue
                price = weights.get(v, 0)
                if price:
                    add(delta, u, -price)
                    add(delta, v, price)
                if delta.keys() <= ball(v, radius):
                    ready[u] = (k + 1) % 3
                    visit(v, n + 1, u)
                if price:
                    add(delta, u, price)
                    add(delta, v, -price)
            if old is None:
                ready.pop(u, None)
            else:
                ready[u] = old

        visit(source, 0)
        assert delta == {source: sign} and not ready

    both = {
        v for v, roots in endpoints.items() if {weights[u] for u in roots} == {1, 2}
    }
    # 1 and 2 label the two signs. The union 3 indicates that either is
    # possible at the same first receipt, last payer and payment count.
    earliest = min(
        (n for (_, _, n), seen in matches.items() if seen == 3), default=None
    )
    return (
        sum(lengths.values()),
        max(lengths),
        furthest,
        dict(Counter(map(len, endpoints.values()))),
        both,
        dict(tails),
        earliest,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    expected = [
        (246, 2, 1, {}, set()),
        (1782, 9, 2, {}, set()),
        (47649, 25, 5, {1: 42}, set()),
        (
            3254979,
            49,
            6,
            {1: 57, 2: 3, 3: 3},
            {32674307, 32674317, 32674423, 32674325, 32674407, 32674353},
        ),
    ]
    for r, row in enumerate(expected, 1):
        answer = audit(r)
        print(r, answer, flush=True)
        assert answer[:5] == row
        count = (0, 0, 183, 7272)[r - 1]
        assert answer[5] == ({1: count, 2: count} if count else {})
        assert answer[6] == (15 if r == 4 else None)
