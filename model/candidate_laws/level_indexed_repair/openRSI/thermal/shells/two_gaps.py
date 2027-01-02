"""One exceptional receipt gap cannot fit both records. See TWO_GAPS.md."""

from fractions import Fraction as Q
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

L = run_path(str(Path(__file__).with_name("launch_clock.py")))
A = L["A"]
TAIL = ("222111", "112131")


def at(cycle, j):
    return cycle[(j - 1) % len(cycle)]


def mismatches(word, h, cross):
    return {
        d
        for d in range(1, len(word))
        if any(
            word[i] != word[i + d] and (i < h <= i + d) == cross
            for i in range(len(word) - d)
        )
    }


def schedule(n, changes):
    indices = [1]
    for j in range(1, n):
        indices.append(indices[-1] + changes.get(j, 1))
    return indices


def values(cycle, start, times):
    return "".join(at(cycle, j + start - 1) for j in times)


def reductions():
    plain, extra = "112111222", "112131112"
    for h in (1, 8, 9):
        assert set(range(1, 7)) <= mismatches(plain, h, False)
    for h in (4, 5, 6, 7):
        assert set(range(2, 8)) <= mismatches(plain, h, True)
        assert set(range(1, 4)) <= mismatches(plain, h, False)
    for h in (2, 3):
        for word in (plain, extra):
            assert set(range(1, 6)) <= mismatches(word, h, False)
    places = [{i for i in range(1, 7) if at(w, i) == at(w, i + 1) == "1"} for w in TAIL]
    assert places == [{4, 5}, {6, 1}]
    for pair in places:
        assert sum((i % 6 + 1) in pair for i in pair) == 1
    shifts = [{(1 - i) % 6 for i in pair} for pair in places]
    assert shifts == [{2, 3}, {0, 1}] and shifts[0].isdisjoint(shifts[1])
    for w, c in zip((plain, extra), ("1121", "11213"), strict=True):
        assert values(c, 1, schedule(8, {7: 4})) == w[:8]
    for w in TAIL:
        assert all(L["period"]((w * 3)[i : i + 8]) == 6 for i in range(6))
    delta = Q(1, 50)
    assert (1 + 33 * delta) / 34 < Q(49, 1000)


def order(words, rev, times):
    # Test causal feasibility only. Place each B_j after completion
    # of payout j and before completion of payout j+1.
    books = A["P"]["decode"](words, rev)
    arcs = A["T"]["predecessors"](books)
    b = books[23]
    ends = []
    for k, peer in enumerate(b, 1):
        if peer == -40:
            while k < len(b) and b[k] < 0:
                k += 1
            ends.append((23, k))
    heard = [(40, k) for k, v in enumerate(books[40], 1) if v > 0]
    dates = {}
    for j, (s, r, t) in enumerate(zip(ends, heard, times, strict=True)):
        arcs[r].append(s)
        if j:
            arcs[s].append(heard[j - 1])
        dates[s] = 2 * t
        dates[r] = 2 * t + 1
    assert len(dates) == 2 * len(times)
    seen = [dates[i] for i in TopologicalSorter(arcs).static_order() if i in dates]
    assert seen == sorted(dates.values())


def check():
    reductions()
    count = 0
    for key, _, *rows in A["read"]():
        for (_, amount, _, amount2, _, extra), words, _ in rows:
            assert amount == amount2
            data = L["launches"](words, key[0])
            n = len(data.sizes)
            assert n == 6 * (amount // 20)
            assert L["period"](data.sizes) == (6 if extra else n - 2)
            common = schedule(n, {1: 2, 2: 3})
            assert values(TAIL[extra], 4, common) == data.sizes
            separate = schedule(n, {(n - 1 if extra else 2): 3})
            assert values(TAIL[extra], 1 if extra else 5, separate) == data.sizes
            order(words, key[0], common)
            count += 1
    assert count == 20
    print("20 native orders and two-gap schedules pass. One-gap shifts are disjoint.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
