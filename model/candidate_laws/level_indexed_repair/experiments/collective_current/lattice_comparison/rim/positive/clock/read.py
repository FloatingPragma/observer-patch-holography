"""Compare calibrated emission gaps against a resting purchase and U's later marks."""

from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path

RIM = (
    Path(__file__).resolve().parents[4]
    / "phase_transport/half_rate/independent_time/price_current/resting_pair/rim"
)
L = run_path(str(RIM / "relay/read.py"))
T = L["T"]
R, A, C, U = (T[x] for x in ("R", "A", "C", "U"))
P, S = 65157, 65171


def bills():
    prev = T["PREV"]
    ((_, _, _, keys, arms),) = [
        x
        for x in prev["retrieve"](prev["MAIN"])
        if not x[0] and not x[1] and x[2] == 54
    ]
    buyer = L["BOOK"]["PARENT"]
    chart = L["BOOK"]["layout"]()[0]
    costs = [
        buyer["purchase"](
            buyer["SECOND"], flags, buyer["decode"](keys, start), sales, chart
        )[0]
        for flags, start, sales, *_ in arms
    ]
    assert costs == [4, 3, 3, 2]
    return [costs[0] - c for c in costs]


def predicted(g):
    # Count from P1. C's first receipt at U is the synchronization event.
    earliest = (3, 4) if g else (3,)
    if g == 1:
        return earliest + (7, 8, 11, 12, 15, 16, 19)
    return earliest + tuple(range(6 if g else 5, 19 if g else 20, 2))


def emitter(cal, chart, panel, words):
    assert U not in words
    sent, got, n, _ = A["ledger"](chart, words, panel - {U}, 21)
    graph = R["links"](cal, sent, got, n)
    issues = tuple(sent[C, U, k][0] for k in range(1, 10))
    for i, j in pairwise(issues):
        assert R["duration"](cal, graph, C, i, j)
        assert R["compare"](cal, (("h", C, n[C, i]),), (("h", C, n[C, j]),))
    slot = chart[C][0].index(U)
    credits = [
        sum(x >= 3 for x in words[C][:k]) for k, d in enumerate(words[C]) if d == slot
    ]
    assert credits[:6] == [3, 6, 9, 12, 15, 18]
    return issues


def receiver(cal, chart, at, panel, books, issues, g):
    sent, got, n, _ = A["ledger"](chart, books, panel, 21)
    edges = A["matched"](sent, got)
    R["witness"](edges)
    arrivals = tuple(got[C, U, k][0] for k in range(1, 10))
    assert all(
        edges[C, U, k] == (a, b)
        for k, (a, b) in enumerate(zip(issues, arrivals, strict=True), 1)
    )
    assert arrivals[0] == 3
    assert [j - i for i, j in pairwise(issues)] == [
        j - i for i, j in pairwise(arrivals)
    ]
    paths = T["Q"]["returns"](at, edges, n)
    assert len(paths) >= 18 and all(R["compare"](cal, p, cal[2]) for p in paths[:18])
    bits = [int(C in n[U, k]) for k in range(1, 19)]
    labels = []
    for k, x in enumerate(bits):
        p = P if k % 2 == 0 else S
        assert p in n[U, k + 1]
        labels.append(
            (2 * x - 1) if p == P else (1 if x != bits[k - 1] else 1j * (2 * x - 1))
        )
    assert labels[0:2] == [-1, -1j]
    goal = [(1 if not g else -1) * 1j ** (g * k) for k in range(14)]
    assert labels[4:17] == goal[:13]
    assert (labels[3] != goal[0] * 1j ** (-g)) == (g == 2)
    return labels[17] == goal[13]


def main():
    savings = bills()
    guess = [predicted(g) for g in savings]
    cal, chart, at, panel = L["clock"]()
    runs = L["trials"]("one")
    source = {}
    for key, books in runs.items():
        source[key] = emitter(cal, chart, panel, {w: books[w] for w in panel - {U}})
    misses = set()
    for (site, arm), books in runs.items():
        issues = source[site, arm]
        assert issues[:8] == guess[arm][:8]
        z = receiver(cal, chart, at, panel, books, issues, savings[arm])
        assert z == (issues[8] == guess[arm][8])
        if not z:
            assert issues[8] == 18
            misses.add((site, arm))
    assert misses == {(63134, 1), (63134, 2)}
    print("First eight and ninth C issues", Counter(source.values()))
    print("Extra mark misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
