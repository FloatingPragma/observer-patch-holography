"""Bound the issue gap at 12 using the ordered payments to 25 and 27."""

from itertools import pairwise
from pathlib import Path
from runpy import run_path


B = run_path(str(Path(__file__).resolve().with_name("bypass.py")))
X, Y, Z = B["X"], B["Y"], B["Z"]


def records():
    # Recheck the pinned source archive, the purchase and the directed matches.
    books, links, _, _ = B["records"]()
    assert (X, Y, Z) == (27, 12, 25)
    selected = [(i, -peer) for i, (_, peer) in enumerate(books[Y]) if -peer in (Z, X)]
    assert [v for _, v in selected] == [Z, X] * 37
    assert selected[20:22] == [(62, Z), (63, X)]
    assert books[Y][60:64] == [(184, X), (184, -5), (184, -Z), (184, -X)]
    counts = {}
    for v in (Z, X):
        # Running counts through each incoming event from Y.
        issues = receipts = incoming = 0
        for j, (credit, peer) in enumerate(books[v]):
            if peer < 0:
                issues += 1
            else:
                receipts += 1
            if peer != Y:
                continue
            i, target = selected[2 * incoming + int(v == X)]
            assert target == v and links[Y, v][incoming] == ((Y, i), (v, j))
            incoming += 1
            counts[v, incoming] = (issues, receipts, credit)
        assert incoming == 37
    return counts


def check_prices(counts):
    def span(v, i, j):
        a, b, start = counts[v, i]
        c, d, end = counts[v, j]
        assert d - b == end - start
        return start, end, c - a, d - b

    # The two Z gaps cost the same at any fixed prices per issue and receipt.
    first_x = span(X, 11, 21)
    first_z = span(Z, 11, 22)
    second_x = span(X, 28, 37)
    second_z = span(Z, 29, 37)
    assert first_x == (134, 161, 30, 27)
    assert first_z == (126, 148, 22, 22)
    assert second_x == (180, 207, 27, 27)
    assert second_z == (163, 185, 22, 22)
    assert first_z[2:] == second_z[2:]
    assert first_x[2] == second_x[2] + 3 and first_x[3] == second_x[3]
    # Short direct interval comparison and a check independent of clock units.
    assert span(X, 11, 25)[:2] == (134, 172)
    assert span(X, 25, 37)[:2] == (172, 207)
    assert span(Z, 11, 26)[:2] == (126, 156)
    assert span(Z, 26, 37)[:2] == (156, 185)
    assert 30 * 35 < 38 * 29


def control(counts):
    # All issues cost one. At X every receipt costs two. At Z a receipt
    # from Y costs five and every other receipt costs one.
    x = {i: p + 2 * q for (v, i), (p, q, _) in counts.items() if v == X}
    z = {i: p + q + 4 * i for (v, i), (p, q, _) in counts.items() if v == Z}
    u = (z[26] - z[11]) - (x[25] - x[11])
    v = (x[37] - x[25]) - (z[37] - z[26])
    assert (u, v) == (4, 3)

    def launches(gap):
        # Relative to the issue to Z after receipt 184. Constant transit
        # contributes no term to a difference on the same directed link.
        return [t for i in range(1, 38) for t in (z[i] - z[11], x[i] - x[11] + gap)]

    for gap in (1, 2, 3, 4):
        dates = launches(gap)
        assert dates[20:22] == [0, gap]
        assert all(a <= b for a, b in pairwise(dates))
        assert all(a < b for a, b in pairwise(dates)) == (gap in (2, 3))
    # The six selected sends already enforce both exact endpoints.
    assert launches(1)[-2] == launches(1)[-1]
    assert launches(4)[49] == launches(4)[50]
    print("All 74 launches admit exactly 1 < L < 4 on the priced projection.")


def main():
    counts = records()
    check_prices(counts)
    control(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
