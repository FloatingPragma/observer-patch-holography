"""One readout for both priority orders. Exact Fourier slots and date controls."""

from collections import Counter, defaultdict
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

E = run_path(str(Path(__file__).resolve().with_name("enclosed.py")))
T = E["T"]
SWAPS = (22, 33, 49, 60, 91, 99, 118, 137)
CHANGED = {j for i in SWAPS for j in (i, i + 1)}


def load():
    rows = T["load"](T["EX"] / "two_readings.json.gz", T["PANEL"])
    drives = T["load"](E["SKY"] / "drives.json.gz", T["DRIVES"])
    assert len(rows) == len(drives) == 288
    books, counts = {}, Counter()
    for r, trial in zip(rows, drives, strict=True):
        if r[2] != r[3]:
            continue
        w = T["decode"](r, trial[3])
        assert books.setdefault(r[0], w) == w
        counts[r[0]] += 1
    assert counts == {False: 72, True: 72}
    for w in books.values():
        for u, seq in w.items():
            assert sum(1 if v < 0 else -1 for v in seq) == 103 * (u == 10)
        assert len(w[23]) == 130 and w[23][-1] == -10
        assert len(w[10]) == 185 and w[10][-2:] == (23, -42)
    a, b = [E["read"](books[p][10]) for p in (False, True)]
    assert len(set(a) | set(b)) == 199 and len(set(a) & set(b)) == 167
    assert {j for j in range(1, 186) if a[j - 1] != b[j - 1]} == CHANGED
    for j in SWAPS:
        assert books[False][10][j - 1 : j + 1] == (3, 23)
        assert books[True][10][j - 1 : j + 1] == (23, 3)
    for word in (a, b):
        assert len(set(word[:183])) == 183
        for i, j in ((180, 184), (179, 185)):
            assert word[i - 1] == word[j - 1] and word[i - 2] != word[j - 2]
    return books, (a, b)


def event(p, u, j, merge):
    # Give the reversed arm a separate position only at changed contacts of 10.
    return u, j, int(merge and p and u == 10 and j in CHANGED)


def chronology(books, merge):
    local, flights = set(), set()
    for p, w in books.items():
        send, receive = {}, {}
        for u, seq in w.items():
            counts = Counter()
            for j, v in enumerate(seq, 1):
                e = event(p, u, j, merge)
                if j > 1:
                    local.add((event(p, u, j - 1, merge), e))
                if v == -42:
                    continue
                counts[v] += 1
                if v < 0:
                    send[u, -v, counts[v]] = e
                else:
                    receive[v, u, counts[v]] = e
        assert send.keys() == receive.keys()
        matched = {(send[k], receive[k]) for k in send}
        assert ((23, 130, 0), (10, 184, 0)) in matched
        flights.update(matched)
    vertices = {e for pair in local | flights for e in pair}
    source = sorted(e for e in vertices if e[0] == 10)
    assert len(vertices) == 639 + 16 * merge and len(source) == 185 + 16 * merge
    edges = local | flights | set(zip(source, source[1:]))
    before = defaultdict(set)
    for a, b in edges:
        before[b].add(a)
    dates = {}
    # 1000 integer units per Fourier tick. Fix every date at 10.
    fixed = {e: 1000 * j for j, e in enumerate(source, 1)}
    for e in TopologicalSorter(before).static_order():
        first = max((dates[a] + 1 for a in before.get(e, ())), default=0)
        dates[e] = fixed.get(e, first)
        assert dates[e] >= first
    assert dates.keys() == vertices
    return edges, flights, dates


def check(merge, books, words):
    edges, flights, base = chronology(books, merge)
    n = 199 if merge else 183
    for extra, tail in enumerate(((2 * n - 4, 3 * n - 5), (n, 2 * n - 4), (n, n + 1))):
        period = n + extra
        dates = base.copy()
        for j, tick in enumerate(tail, 184):
            dates[10, j, 0] = 1000 * (tick + 1)
        dates[23, 130, 0] += dates[10, 184, 0] - base[10, 184, 0]
        changed = {e for e in base if dates[e] != base[e]}
        assert (
            changed
            == ({(23, 130, 0), (10, 184, 0), (10, 185, 0)}, {(10, 185, 0)}, set())[
                extra
            ]
        )
        assert all(dates[b] > dates[a] for a, b in edges)
        assert all(dates[b] - dates[a] == base[b] - base[a] for a, b in flights)
        detector = {}
        for p, word in enumerate(words):
            ticks = []
            for j, label in enumerate(word, 1):
                t, remainder = divmod(dates[event(p, 10, j, merge)], 1000)
                assert not remainder
                ticks.append(t - 1)
                slot = (0 if merge else p, (t - 1) % period)
                assert detector.setdefault(slot, label) == label
            gaps = {j: ticks[j - 1] - ticks[j - 2] for j in range(2, 186)}
            assert (gaps[180] == gaps[184]) == (extra >= 1)
            assert (gaps[179] == gaps[185]) == (extra == 2)
        assert len(detector) == period * (1 if merge else 2)
        print("Interleaved" if merge else "Aligned", len(detector), "last ticks", tail)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    books, words = load()
    for merge in (True, False):
        check(merge, books, words)
