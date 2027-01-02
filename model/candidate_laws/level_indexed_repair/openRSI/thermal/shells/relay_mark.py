"""Use the mark arriving at observer 23. See RELAY_MARK.md."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "return_prices.py"))
A = R["A"]
U = run_path(str(HERE / "two_returns.py"))


def replay_marks(opening, rev, menu, words, marks):
    """Compare graph readings with the running carried registers at 23."""
    books, past = U["past"](words, rev)
    r = A["start"](opening, rev, menu[1], menu[-1])
    seen = set()
    for _ in range(2000):
        if not any(r.stock.values()):
            break
        old = len(r.words[23])
        r.step()
        end = len(r.words[23])
        if end != old:
            point = (23, end)
            seen.add(point)
            assert past[point] == [
                max(0, v - u) for v, u in zip(r.known[23], r.start, strict=True)
            ]
    assert not any(r.stock.values()) and r.report() == (words, marks)
    intake, payout = R["stops"](books[23])
    assert seen == intake.keys() | payout.keys()
    return books, past, intake, payout


def dates_at_ends(books, marks, past):
    # Use pairs (constant, coefficient of t) to test the whole half-line.
    ends = {}
    for u, ms, base in zip((19, 40), marks, (122, 121), strict=True):
        receipts = [(u, i) for i, v in enumerate(books[u], 1) if v > 0]
        for j, (v, f) in enumerate(
            zip(receipts, R["advance"](ms, base, True), strict=True), 1
        ):
            assert v == (u, 2 * j - 1) and past[v][int(u == 19)] == f
            ends[v] = (Q(j) + (Q(1, 9) if u == 19 else 0), f + int(u == 19))
    return ends


def relay(dates, books, past, intake, payout, theta, extra):
    count = j = 0
    samples = []
    for (v, c), (w, b) in zip(intake.items(), payout.items(), strict=True):
        assert c == b and past[v] == past[w]
        block = books[23][w[1] - (c - count) : w[1]]
        # Next issue doors at intake follow from the previous count alone.
        assert block == [-(40, 10, 38)[i % 3] for i in range(count, c)]
        count = c
        d = 0
        if -40 in block:
            j += 1
            d = len(block) - 1 - block.index(-40)
            assert d == c - (3 * j - 2) and d in (0, 1)
        f = past[v][0]
        a = (c - theta * d) / 3
        dates[v] = (a + Q(1, 9), f)
        dates[w] = (a + Q(2, 9), f)
        if -40 in block:
            r, g = dates[40, 2 * j - 1]
            assert f == g
            assert r - dates[w][0] == Q(4, 9) - (1 - theta) * d / 3
            if j % 3 == 1:
                k = (j - 4) // 3
                expected = int(not extra and k > 0 and k % 2 == 1)
                assert d == expected and len(block) == 1 + expected
                assert f == max(0, 2 + 3 * k)
                samples.append((k, dates[w][0], f))
    assert j == len(books[40]) // 2
    # 4 is the origin of the regular part. Test coefficients separately.
    base = samples[1][1]
    for k, x, f in samples:
        shift = (1 - theta) / 3 if not extra and k > 0 and k % 2 else 0
        assert x - base == 3 * k + shift
        assert f - 2 == (-2 if k == -1 else 3 * k)


def check_order(arcs, dates):
    floors = {}
    gaps = []
    for v, ps in arcs.items():
        # Independently maximize the two coefficients over all ancestors.
        previous = [floors[u] for u in ps if u in floors]
        if previous:
            a = max(row[0] for row in previous)
            b = max(row[1] for row in previous)
            if v in dates:
                x, f = dates[v]
                assert f >= b and x - a >= Q(1, 9)
                gaps.append(x - a)
            else:
                floors[v] = (a, b)
        if v in dates:
            floors[v] = dates[v]
    assert min(gaps) == Q(1, 9)


def detector():
    for t, first, examples in (
        (Q(19, 20), Q(98, 117), [(Q(1), 117), (Q(7, 10), 117), (Q(0), 351)]),
        (Q(77, 79), Q(391, 468), [(Q(155, 158), 936)]),
    ):
        D = 3 * (1 + t)
        assert (3 + 2 * t) / D == first
        step = first.denominator * (2 if first.numerator % 2 else 1)
        assert step == (117 if t == Q(19, 20) else 936)
        for theta, gap in examples:
            offset = (1 - theta) / (3 * D)
            assert gap * first % 2 == 0 and gap * (1 + offset) % 2 == 1
            # Read on the same fixed projection, on all twelve samples.
            for k in range(-1, 11):
                bit = int(k > 0 and k % 2 == 1)
                phase = gap * (-first if k < 0 else k + offset * bit)
                assert phase % 2 == bit
        if t == Q(77, 79):
            assert step / (3 * D) == Q(158, 3)
            assert step % 2 == 0 and Q(158, 3).numerator % 2 == 0


def check():
    total = 0
    for key, op, *rows in A["read"]():
        for menu, words, marks in rows:
            books, past, i, p = replay_marks(op, key[0], menu, words, marks)
            arcs = R["graph"](books)
            for theta in (Q(0), Q(1)):
                dates = dates_at_ends(books, marks, past)
                relay(dates, books, past, i, p, theta, menu[-1])
                check_order(arcs, dates)
            total += 1
    assert total == 20
    detector()
    print(
        "20 native books. Carried counts, two clock endpoints and four detector examples pass."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
