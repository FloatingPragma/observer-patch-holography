"""Exact stationary event datings on all 752 signed observer books."""

from fractions import Fraction as Q
from itertools import pairwise
from math import lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE.parent / "clock_read.py"))["G"]
F, R, B, GUIDE = 62737, 62742, 62832, 1950


def conditions(books, pairs, uniform, *, common=True, adjustable=False):
    """date[b] - date[a] >= base + factor*d + steps*h - loose*epsilon."""
    bounds = {}

    def add(a, b, kind, base=0, factor=0, steps=0, loose=0):
        key = (a, b, kind)
        reading = (Q(base), factor, steps, loose)
        if key in bounds:
            assert bounds[key] == reading
        bounds[key] = reading

    for site, word in books.items():
        events = [(site, j) for j in range(len(word))]
        for a, b in pairwise(events + events[:1]):
            add(a, b, "order", -2 if b == events[0] else 0, steps=1)
        if site not in uniform:
            continue
        incoming = [
            v for v, (side, _, _) in zip(events, word, strict=True) if side == "in"
        ]
        assert incoming
        if len(incoming) == 1:
            continue  # Its period already fixes the one credit interval.
        spacing = Q(2, len(incoming))
        for a, b in pairwise(incoming + incoming[:1]):
            delta = spacing - (2 if b == incoming[0] else 0)
            loose = int(adjustable and site != GUIDE)
            add(a, b, "credit", delta, loose=loose)
            add(b, a, "credit", -delta, loose=loose)

    for arrival, issue in pairs.items():
        if common:
            add(issue, arrival, "payment", factor=1)
            add(arrival, issue, "payment", factor=-1)
        else:
            add(issue, arrival, "payment", steps=1)
    return bounds


def fit(books, bounds, *, price=0, gap=0, tolerance=0):
    """Construct integer-scaled dates satisfying every inequality."""
    events = [(u, i) for u, w in books.items() for i in range(len(w))]
    index = {v: i for i, v in enumerate(events)}
    scale = lcm(3, price.denominator, gap.denominator, tolerance.denominator)
    edges = []
    for (a, b, _), (base, factor, steps, loose) in bounds.items():
        weight = (base + factor * price + steps * gap - loose * tolerance) * scale
        assert weight.denominator == 1
        edges.append((index[a], index[b], int(weight)))
    dates = [0] * len(events)
    for _ in events:
        changed = False
        for a, b, weight in edges:
            trial = dates[a] + weight
            if dates[b] < trial:
                dates[b] = trial
                changed = True
        if not changed:
            break
    else:
        raise AssertionError("Requested example has incompatible inequalities")
    assert all(dates[b] - dates[a] >= w for a, b, w in edges)
    origin = dates[index[GUIDE, 0]]
    return {e: Q(t - origin, scale) for e, t in zip(events, dates, strict=True)}


def sum_cycle(bounds, path):
    """Sum lower bounds on a closed walk. Its left side telescopes to zero."""
    assert path[0][0] == path[-1][0]
    terms = [bounds[a, b, kind] for (a, kind), (b, _) in pairwise(path)]
    return tuple(map(sum, zip(*terms, strict=True)))


def source_loop():
    return [
        ((F, 0), "order"),
        ((F, 1), "payment"),
        ((B, 2), "order"),
        ((B, 3), "payment"),
        ((F, 2), "credit"),
        ((F, 0), ""),
    ]


def two_clock_loop():
    return [
        ((F, 0), "credit"),
        ((F, 2), "credit"),
        ((F, 3), "order"),
        ((F, 4), "order"),
        ((F, 5), "payment"),
        ((R, 4), "credit"),
        ((R, 5), "order"),
        ((R, 0), "payment"),
        ((F, 0), ""),
    ]


def relay_loop():
    return [
        ((63201, 2), "payment"),
        ((63206, 0), "credit"),
        ((63206, 4), "payment"),
        ((63203, 3), "order"),
        ((63203, 4), "payment"),
        ((63156, 4), "credit"),
        ((63156, 3), "payment"),
        ((63159, 2), "order"),
        ((63159, 3), "payment"),
        ((63152, 1), "credit"),
        ((63152, 2), "payment"),
        ((63201, 1), "order"),
        ((63201, 2), ""),
    ]


def main():
    books, pairs = READER["signed"](
        READER["load"](HERE.parent / "feedback/period.json.gz"), False
    )
    assert len(books) == 752 and len(pairs) == 1140
    assert sum(map(len, books.values())) == 2 * len(pairs)
    for receipt, issue in pairs.items():
        u, j = receipt
        v, i = issue
        assert books[u][j][:2] == ("in", v) and books[v][i][:2] == ("out", u)
    assert len(set(pairs.values())) == len(pairs)
    selected = {GUIDE, F}
    first = conditions(books, pairs, selected)
    assert sum_cycle(first, source_loop()) == (-Q(2, 3), 2, 2, 0)
    fit(books, first, gap=Q(1, 6))
    fit(books, first, price=Q(1, 3))
    fit(books, first, price=Q(1, 4), gap=Q(1, 100))
    print("1950 and F uniform: common positive transfer range (0, 1/3)")

    for selected in ({GUIDE, F, R}, {GUIDE, F, R, B}, set(books)):
        common = conditions(books, pairs, selected)
        varied = conditions(books, pairs, selected, common=False)
        assert sum_cycle(common, two_clock_loop()) == (0, 2, 3, 0)
        assert sum_cycle(varied, two_clock_loop()) == (0, 0, 5, 0)
        # Without a common transit, weak order is attainable even at all 752.
        fit(books, varied)
    print(
        "F + R: positive paid transit or strict local order impossible under both uniform clocks"
    )

    for relaxed in (F, R):
        others = conditions(books, pairs, set(books) - {relaxed}, common=False)
        dates = fit(books, others, gap=Q(1, 18))
        incoming = [
            dates[relaxed, j]
            for j, (side, _, _) in enumerate(books[relaxed])
            if side == "in"
        ]
        profile = [end - start for start, end in pairwise(incoming + [incoming[0] + 2])]
        expected = (11, 6, 19) if relaxed == F else (25, 1, 10)
        assert profile == [Q(n, 18) for n in expected]
        print(
            "751 uniform clocks; flexible transit; relaxed home",
            relaxed,
            "gap profile",
            *map(str, profile),
        )

    all_clocks = conditions(books, pairs, set(books), adjustable=True)
    assert sum_cycle(all_clocks, relay_loop()) == (Q(2, 3), 0, 3, 3)
    fit(books, all_clocks, tolerance=Q(2, 9))
    fit(books, all_clocks, price=Q(1, 4), gap=Q(1, 100), tolerance=2)
    print(
        "Common transit and uniform 1950: infimum of maximum other credit-spacing error 2/9"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
