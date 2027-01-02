"""Replay the two early enclosures and the O/X launch control in FIRST_GAP.md."""

from fractions import Fraction as Q
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "common_window.py"))
F = run_path(str(HERE / "four_cycles.py"))
C = P["C"]


def early(ends, labels, edges):
    pairs = [label[:2] for label in labels]
    extra = ends[9] == 14
    assert ends[2:10] == [4, 6, 7, 8, 9, 10] + ([12, 14] if extra else [11, 12])
    assert len(set(pairs[2:10])) == 8
    assert pairs[2] in ((38, 40), (40, 38))
    assert pairs[3:6] == [(-10, -38), (-38, 38), (38, -40)]
    assert edges[40, 23][1] == (3 if pairs[2][0] == 40 else 4) <= ends[2]
    assert edges[23, 40][ends[5]] == 2
    assert edges[23, 40][14 if extra else 15] == 3
    assert ends[9] <= (14 if extra else 15)


def control(opening, rev, n, extra, rows):
    r = P["W"]["Replay"](opening, rev, 21, n, 38, n)
    r.stock[10] += extra
    r.finish()
    assert [[21, n, 38, n, 10, extra], *r.report()] in rows
    w = C["books"](r)
    ends, labels = P["read"](r)
    pairs = [label[:2] for label in labels]
    send = [i for i, v in enumerate(w[23], 1) if v == -40][:6]
    assert send == [2, 8, 14 if extra else 15, 20, 26, 32]
    assert w[40][0:11:2] == [23] * 6
    assert w[40][1] == -23
    arcs = C["EXT"]["T"]["predecessors"](w)
    assert (40, 2) in arcs[23, 3 if rev else 4]
    assert all((23, i) in arcs[40, 2 * j + 1] for j, i in enumerate(send))

    start = 18 if extra else 20
    assert ends[start - 1 : 24] == (
        list(range(26, 33)) if extra else [26, 28, 30, 31, 32]
    )
    word = pairs[start - 1 : 24]
    assert len(set(word)) == (7 if extra else 4)
    assert extra or (len(set(word[:4])) == 4 and word[0] == word[-1])
    assert pairs[24] not in word

    # Synthetic dates in sixteenths. Propagate the latest fixed predecessor.
    fixed = {(23, i): 16 * k for k, i in enumerate(ends[:25], 1)}
    for j, i in enumerate(send):
        k = next(k for k, end in enumerate(ends, 1) if end >= i)
        fixed[23, i] = 16 * k - (ends[k - 1] - i)
        fixed[40, 2 * j + 1] = fixed[23, i] + 4
    for wait in range(0, 2 * extra + 1, 2):
        fixed[40, 9] = fixed[23, 26] + 4 + 16 * wait
        latest = {}
        for v in TopologicalSorter(arcs).static_order():
            before = max((latest[u] for u in arcs[v]), default=0)
            if v in fixed:
                assert fixed[v] > before
            latest[v] = fixed.get(v, before)
        assert fixed[40, 11] - fixed[40, 9] == 16 * (4 + 2 * extra - wait)
    return r.words[19], r.words[40], r.raw


def check():
    P["check"](early)
    for key, opening, *rows in P["A"]["read"]():
        for n in (40, 60):
            assert control(opening, key[0], n, 0, rows) == control(
                opening, key[0], n, 1, rows
            )
    # A uniform 25-level Fourier clock for each preparation.
    assert Q(24, 25) < 1
    for gap in range(1, 25):
        # The overlap polynomial is a multiple of 1+x^5+x^10+x^15+x^20.
        powers = [(j * gap) % 25 for j in range(25)]
        assert all(powers.count(i) == powers.count(i % 5) for i in range(25))
    four, single = Q("2.158"), Q(".49")
    F["threshold"](Q(1, 10000), Q(1, 1000), four)
    assert Q("1.54") > single * F["PI_HI"]
    assert 2 * four + single == Q("4.806")
    assert four + single == Q("2.648")
    assert 2 * four == Q("4.316")
    assert Q(36, 7) - 4 == Q(8, 7)
    print("Both early enclosures, O/X launch controls and noisy bounds pass.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
