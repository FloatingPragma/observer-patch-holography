"""Exact clock bounds from the first twenty releases, using only signed precedence."""

from collections import Counter, defaultdict
from functools import cache
from graphlib import TopologicalSorter
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
from json import loads
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "standalone.py"))
U = tuple(S["DOORS"])

# Receipt j at u is 10*u+j. Reverse local steps use the upper gap bound.
LONG = (83, 84, 85, 214, 384, 383, 234, 233, 382, 211, 212, 213, 83)
WALKS = (
    [
        (83, 84, 85, 214, 213, 83),
        (233, 382, 381, 231, 232, 233),
        LONG,
        (86, 85, 214, 384, 385, 215, 86),
    ],
    [
        (233, 382, 381, 231, 232, 101, 102, 233),
        LONG,
        (
            83,
            84,
            85,
            214,
            384,
            385,
            215,
            86,
            34,
            33,
            103,
            102,
            233,
            382,
            211,
            212,
            213,
            83,
        ),
        (216, 215, 86, 34, 35, 105, 106, 107, 239, 387, 217, 216),
        (89, 88, 216, 215, 86, 34, 35, 105, 106, 107, 239, 387, 217, 89),
        (211, 212, 213, 83, 32, 33, 103, 102, 233, 382, 211),
    ],
)


def order(books, reverse):
    # Erase release marks. Negative event names identify individual issues.
    sent, received, local = defaultdict(list), defaultdict(list), set()
    clocks = {}
    turns = (1, 3, 4, 4, 3, 4, 4, 1)
    for u, t, words in zip(U, turns, zip(*books, strict=True), strict=True):
        signed = bytes.fromhex("".join(words))
        assert Counter(k for k in signed if k < 3) == {0: t, 1: t, 2: t}
        ticks, events = [], []
        for k in signed:
            if k < 3:
                e = -100 * u - len(events)
                v = S["DOORS"][u][k]
                if v:
                    sent[u, v].append((e, ticks[-1] if ticks else None))
            else:
                e = 10 * u + len(ticks) + 1
                ticks.append(e)
                received[S["SLOTS"][reverse, u][k - 3], u].append(e)
            events.append(e)
        clocks[u] = ticks
        local.update(pairwise(events))
    assert tuple(map(len, clocks.values())) == (3, 9, 7, 7, 9, 7, 7, 3)
    assert sent.keys() == received.keys()
    links = set()
    for contact, issues in sent.items():
        for (issue, last), receipt in zip(issues, received[contact], strict=True):
            local.add((issue, receipt))
            if last is not None:
                links.add((last, receipt))
    assert {(82, 212), (213, 83), (85, 214)} <= links
    return clocks, local, links


def add(a, b, k=1):
    return tuple(x + k * y for x, y in zip(a, b, strict=True))


def certificate(command, trial):
    clocks, strict, links = trial
    # Integer polynomials in r, in ascending powers, reduced by r^n = sum c_i r^i.
    c = ((4, 0, 0), (4, 7, 8, 2, -2))[command]
    low = (1587401051968, 2023919339631)[command]
    n, scale = len(c), 10**12
    zero = (0,) * n
    one = (1,) + zero[1:]

    def times_r(p):
        return add((0,) + p[:-1], c, p[-1])

    def poly(*coeffs):
        p = zero
        for a in reversed(coeffs):
            p = add(times_r(p), one, a)
        return p

    points = [[x**i * scale ** (n - i) for i in range(n + 1)] for x in (low, low + 1)]
    left, right = [v[n] - sum(a * v[i] for i, a in enumerate(c)) for v in points]
    assert left < 0 < right

    @cache
    def sign(p):
        if p == zero:
            return 0
        lo = sum(a * points[a < 0][i] for i, a in enumerate(p))
        hi = sum(a * points[a > 0][i] for i, a in enumerate(p))
        assert lo > 0 or hi < 0
        return 1 if lo > 0 else -1

    if command == 0:
        weights = [poly(4), poly(0, 0, 1), poly(0, 2), poly(0, 0, 2, 1)]
        gap = [
            poly(7),
            poly(4),
            poly(0, 0, 2),
            poly(0, 4),
            poly(0, 0, 2),
            poly(5),
            poly(5),
            poly(20),
        ]
    else:
        weights = [
            poly(0, 0, -4, 0, 2),
            poly(0, -4, 0, 2),
            poly(0, 0, -4, -4, 2, 2),
            poly(8, 8, 10, -2, -2),
            poly(-8, -8, -4, 4, 4),
            poly(0, 8, 8, 10, -2, -2),
        ]
        common = poly(0, 0, 2, 1)
        gap = [
            poly(20),
            common,
            common,
            poly(0, 0, -8, -6, 2, 2),
            poly(0, 8, 12, 6, -2, -2),
            poly(0, 0, 2, 2),
            weights[0],
            poly(60),
        ]
    assert all(sign(v) > 0 for v in weights + gap)

    # Positive weighted sum of strict inequalities would give 0 > 0.
    balance = dict.fromkeys(U, zero)
    for walk, w in zip(WALKS[command], weights, strict=True):
        assert walk[0] == walk[-1] and links.intersection(pairwise(walk))
        for a, b in pairwise(walk):
            if (a, b) in links:
                continue
            u = a // 10
            assert a in clocks[u] and b in clocks[u] and abs(a - b) == 1
            balance[u] = (
                add(balance[u], w) if a < b else add(balance[u], times_r(w), -1)
            )
    assert set(balance.values()) == {zero}

    # Feasible with weak precedence. Perturb all dates by topological rank.
    def upper(test):
        ticks, edges, _ = test
        dag = TopologicalSorter()
        for a, b in sorted(edges):
            dag.add(b, a)
        rank = {v: i for i, v in enumerate(dag.static_order())}
        dates = dict.fromkeys(rank, zero)
        constraints = [(a, b, zero) for a, b in sorted(edges)]
        for seq, g in zip(ticks.values(), gap, strict=True):
            for a, b in pairwise(seq):
                constraints.extend([(a, b, g), (b, a, add(zero, times_r(g), -1))])
        for _ in range(len(dates)):
            changed = False
            for a, b, d in constraints:
                target = add(dates[a], d)
                if sign(add(target, dates[b], -1)) > 0:
                    dates[b] = target
                    changed = True
            if not changed:
                break
        else:
            raise AssertionError("No weak assignment")
        # Explicit strict control at epsilon=34%, r=67/33.
        forced = {a: add(poly(rank[a]), t, 10000) for a, t in dates.items()}
        assert all(sign(add(forced[b], forced[a], -1)) > 0 for a, b in edges)
        for seq, g in zip(ticks.values(), gap, strict=True):
            for a, b in pairwise(seq):
                d = add(forced[b], forced[a], -1)
                assert sign(add(d, g, -10000)) >= 0
                assert sign(add(add(zero, g, 670000), d, -33)) >= 0

    upper(trial)
    return upper


def check():
    raw = decompress((HERE / "streams.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == S["DIGEST"]
    trials = {}
    for (reverse, _, _, command, _, _), *menus in loads(raw):
        assert len(menus) == 3
        for records in menus:
            assert (
                sum(
                    S["leaf"](bytes.fromhex(row[i])) ** 2
                    for row in records[:20]
                    for i in (0, 7)
                )
                == 4
            )
            test = order(records[:20], reverse)
            assert trials.setdefault(command, test) == test
    certificate(0, trials[0])
    common = certificate(1, trials[1])
    common(trials[0])
    print("Both infima certified. Common rates pass at 34%.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
