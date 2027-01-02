"""Check signed reference purchases against both their predicted and optimal bills."""

from collections import Counter
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ACQ = run_path(str(HERE / "acquire.py"))
CHECK = run_path(str(HERE.parent / "read.py"))
LAB, Q = ACQ["LAB"], ACQ["Q"]
HASH = "717d9f9f6677708ab1059b186bbaebc104ec2802d90d5022c5d8dacfebdedddf"


def signature(chart, start, words, group):
    """Read the spendable amounts and routes without assuming any phase law."""
    local = {}
    routes = []
    for v in group:
        n, d = start[v]
        n -= 1
        for b in words[v]:
            assert b < 6
            if b >= 3:
                n += 1
            else:
                assert n > 0 and b == d
                n -= 1
                d = (d + 1) % 3
        local[v] = n, d
        dest = [chart[v][0][(d + j) % 3] for j in range(3)]
        routes.append(tuple(group.index(u) if u in group else -1 for u in dest))
    return local, tuple(n for n, d in local.values()), tuple(routes)


@cache
def optimize(spare, routes):
    """Price arbitrary measured routes using every possible final worker."""

    @cache
    def frontier(quotas):
        if not any(quotas):
            return ((0, 0, 0),)
        need = [count - n for count, n in zip(quotas, spare, strict=True)]
        for i, q in enumerate(quotas):
            for j in range(q):
                v = routes[i][j % 3]
                if v >= 0:
                    need[v] -= 1
        possible = set()
        for i, q in enumerate(quotas):
            if not q:
                continue
            previous = list(quotas)
            previous[i] -= 1
            for g in frontier(tuple(previous)):
                possible.add(tuple(map(max, g, need)))
        return tuple(
            g
            for g in possible
            if not any(
                f != g and all(x <= y for x, y in zip(f, g, strict=True))
                for f in possible
            )
        )

    return min(map(sum, frontier((20, 4, 8))))


def intervening(chart, books, reader, k):
    u, neighbor, _, secondary = reader
    marks = []
    for incoming, group in groupby(books[u], lambda b: b % 8 >= 3):
        if incoming:
            payers = [chart[u][1][b % 8 - 3] for b in group]
            if secondary in payers:
                marks.append(int(neighbor in payers))
                if len(marks) == k:
                    return marks[-1]
    raise AssertionError("missing intervening mark")


def check():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == ACQ["PLAN"]
    raw = decompress(ACQ["PATH"].read_bytes())
    assert sha256(raw).hexdigest() == HASH
    trials = json.loads(raw)
    assert [tuple(row[:3]) for row in trials] == list(ACQ["CASES"])
    archive = Q["load"]()
    layouts = {n: Q["LAB"]["layout"](n) for n in (202, 5)}
    costs = Counter()
    pairs = Counter()
    disjoint = Counter()
    for n, scan, setting, start, marks in trials:
        _, readers, circuits, chart, _ = layouts[n]
        keys = sorted(chart)
        initial = dict(zip(keys, start, strict=True))
        groups = LAB["appointments"](readers, circuits)
        books, _ = Q["validate_release"](
            chart, circuits, setting, archive[f"{n}/{scan}"][setting]
        )
        assert len(marks) == Q["LAB"]["COUNT"][n]
        last = None
        for k, (lengths, samples) in enumerate(marks, 1):
            words = {v: books[v][:j] for v, j in zip(keys, lengths, strict=True)}
            assert [len(w) for w in words.values()] == lengths
            bits = [CHECK["companion"](chart, words, books, r, k) for r in readers]
            assert bits == [int(setting == "---")] * 3
            total = 0
            for j, (group, sample) in enumerate(zip(groups, samples, strict=True)):
                local, spare, routes = signature(chart, initial, words, group)
                paid = CHECK["review"](chart, words, group, local, 20, sample)
                actual = sum(paid)
                optimum = optimize(spare, routes)
                x, y = bits[j : j + 2]
                prediction = 17 - x * y
                costs[setting, prediction, actual, optimum] += 1
                total += actual
                # Retrospective explanation, after scoring the frozen prediction.
                later = intervening(chart, books, readers[j + 1], k)
                assert later == 1 - y
                assert spare == (1 + x, 1 + later, 0)
                assert CHECK["recover"](chart, words, initial, group, x, later) == local
                assert paid == (17 - x, x, 0) and actual == 17 - x * later
            if last is not None:
                both = last + total
                pairs[setting, both] += 1
                if k % 2 == 0:
                    disjoint[setting, both] += 1
            last = total
    assert costs == {("---", 16, 17, 17): 40, ("bbb", 17, 17, 17): 40}
    assert pairs == {("---", 68): 16, ("bbb", 68): 16}
    assert disjoint == {("---", 68): 10, ("bbb", 68): 10}
    print("Reference, predicted, paid, minimum", costs)
    print("All adjacent totals", pairs)
    print("Disjoint adjacent totals", disjoint)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
