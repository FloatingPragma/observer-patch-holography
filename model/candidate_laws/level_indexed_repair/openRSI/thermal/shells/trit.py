"""Five stopped readings on the balanced command-one books. Run python3 -IBS trit.py."""

from collections import defaultdict
from fractions import Fraction as Q
from graphlib import TopologicalSorter
from math import lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "warning.py"))
P = run_path(str(HERE.parent / "past_93.py"))
STOPS = (9, 15, 16, 17, 21)  # Signed posting numbers at 19.
WORDS = {(3, 10): "FUIFF", (3, 38): "UFIUU", (21, 10): "UUIFF", (21, 38): "FFIUF"}


def trits(books, raw):
    """Read the local sign and compare a receipt's raw mark with the previous one."""
    assert books[19][::2] == [8] * len(raw[0])
    assert all(v <= 0 for v in books[19][1::2])
    assert books[19][15] == -8
    answers = {}
    for i, (a, b) in enumerate(zip(raw[0], raw[0][1:]), 2):
        assert a <= b
        answers[2 * i - 1] = "F" if b > a else "U"
        answers[2 * i] = "I"
    return answers


def predecessors(books):
    """Local order and directed payment matches, without a scheduler date."""
    arcs = {}
    sends = defaultdict(list)
    for u, word in books.items():
        for i, v in enumerate(word, 1):
            arcs[u, i] = [(u, i - 1)] if i > 1 else []
            if v < 0:
                sends[u, -v].append((u, i))
    used = defaultdict(int)
    for v, word in books.items():
        for j, u in enumerate(word, 1):
            if u > 0:
                arcs[v, j].append(sends[u, v][used[u, v]])
                used[u, v] += 1
    assert used == {edge: len(events) for edge, events in sends.items()}
    return arcs


def chart(m, raw, arcs):
    """Extend all 19 postings and both receipt books. Units h=1, D=m, delta=2."""
    n = len(raw[0])
    a, b = {1: Q(0)}, {1: Q(0)}
    for j in range(1, n, 3):
        late = j % 6 == 1 and j != 1
        gap = Q(m - 2 * late)
        for step in range(1, 4):
            b[j + step] = b[j] + gap * step / 3
        a[j + 1] = b[j] + Q(m, 2) - 2 * late
        span = Q(m - 2 * ((j + 3) % 6 == 1))
        a[j + 2] = a[j + 1] + (2 if late else span / 3)
        a[j + 3] = (a[j + 2] + a[j + 1] + span) / 2
    for at, other, row, start in ((a, b, raw[0], 122), (b, a, raw[1], 121)):
        for i, mark in enumerate(row, 1):
            if mark > start:
                assert other[mark - start] < at[i]
                if i == 1 or row[i - 2] < mark:
                    assert at[i] - other[mark - start] == Q(m, 2)
    dates = {(19, 2 * i - 1): a[i] for i in range(1, n + 1)}
    dates.update({(40, 2 * i - 1): b[i] for i in range(1, n + 1)})
    for i in range(1, n + 1):
        dates[19, 2 * i] = (a[i] + a[i + 1]) / 2
    # Every comparable pair of fixed dates must increase strictly. The remaining
    # finite partial order can then be interpolated in the open intervals.
    latest = {}
    for event in TopologicalSorter(arcs).static_order():
        prior = max((latest[v] for v in arcs[event]), default=-1)
        if event in dates:
            assert dates[event] > prior
        latest[event] = dates.get(event, prior)
    stops = tuple(dates[19, i] - a[5] for i in STOPS)
    assert stops == (0, m - 2, m - 1, m, 2 * m - 2)
    assert b[7] - b[4] == m and b[10] - b[7] == m - 2
    return {i: t for (u, i), t in dates.items() if u == 19}


def instruments():
    """Fourier clocks. A p-cycle overlaps at integer lag k exactly if p divides k."""
    word = WORDS[3, 10]
    for m in (3, 4, 5, 6, 8, 9, 10, 16, 30, 300):
        times = (0, m - 2, m - 1, m, 2 * m - 2)
        gaps = {
            s - t
            for s, a in zip(times, word)
            for t, b in zip(times, word)
            if a != b and s > t
        }
        assert gaps == {1, 2, m - 2, m - 1, m}
        assert any(d % 3 == 0 for d in gaps)
        if m <= 5:
            assert gaps == set(range(1, m + 1))
            levels = m + 1
            assert all(d % levels for d in gaps)
            # Mean excitation times delta in units of pi*hbar.
            cost = sum(Q(4 * j, levels) for j in range(levels)) / levels
            assert cost == Q(2 * m, m + 1) and cost * Q(22, 7) < Q(16, 3)
        else:
            # Tensor the trit with a two-level clock orthogonal at the unique
            # multiple of three among m-2,m-1,m.
            q = m - m % 3
            assert all(d % 3 or d % (2 * q) == q for d in gaps)
            cost = (
                sum(Q(4 * j, 3) + Q(2 * k, q) for j in range(3) for k in range(2)) / 6
            )
            assert cost == Q(4, 3) + Q(1, q)


def constants():
    """Rational enclosures for the two trigonometric minorants in TRIT.md."""
    lo, hi = Q(3), Q(22, 7)
    low, high = Q(5, 3), Q(7, 4)
    assert low**2 < 3 < high**2
    c = Q(2, 3)
    assert (4 * hi / 9) ** 2 + (c + 4 * hi / (9 * low)) ** 2 < Q(21, 10) ** 2
    assert 0 < c - 2 * hi / (9 * low)
    assert (2 * hi / 9) ** 2 + (c - 2 * lo / (9 * high)) ** 2 < Q(4, 5) ** 2
    assert Q(21, 10) + 8 * Q(4, 5) < 9
    assert low / 2 - Q(9, 24) > Q(2, 5)
    assert (3 * hi / 8) ** 2 + (Q(1, 2) + 3 * hi / 8) ** 2 < Q(21, 10) ** 2
    assert (hi / 4) ** 2 + Q(1, 4) < 1
    assert (hi / 8) ** 2 + (Q(1, 2) - lo / 8) ** 2 < Q(1, 4)


def check():
    data = W["R"]["read"](HERE / "warning.json.gz", W["DIGEST"])
    assert [row[0] for row in data] == [
        [rev, 0, 0, 1, 113, 118] for rev in (False, True)
    ]
    for key, opening, *rows in data:
        assert opening[0] == [121, 122]
        for n in (40, 60, 80):
            seen = set()
            for (a, x, b, y), words, raw in rows:
                if x != n or y != n:
                    continue
                replay = W["Replay"](opening, key[0], a, x, b, y).finish()
                assert replay.report() == (words, raw)
                W["F"]["audit"](words, key[0], replay.local())
                books = P["decode"](words, key[0])
                answers = trits(books, raw)
                assert "".join(answers[i] for i in STOPS) == WORDS[a, b]
                seen.add((a, b))
                if (a, b) == (3, 10):
                    assert [raw[0][i - 1] - 122 for i in (5, 8, 9, 11)] == [4, 4, 7, 10]
                    assert [raw[1][j - 1] - 121 for j in (4, 7, 10)] == [2, 5, 8]
                    arcs = predecessors(books)
                    for m in (3, 4, 5, 8, 10, 16):
                        dates = chart(m, raw, arcs)
                        # A longer uniform Fourier clock can label every posting.
                        scale = lcm(*(t.denominator for t in dates.values()))
                        ticks = {i: t * scale for i, t in dates.items()}
                        assert all(t.denominator == 1 for t in ticks.values())
                        assert len(set(ticks.values())) == len(books[19])
            assert seen == set(WORDS)
    instruments()
    constants()
    print(
        "24 balanced books, both priorities, five-stop bounds and clock controls verified."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
