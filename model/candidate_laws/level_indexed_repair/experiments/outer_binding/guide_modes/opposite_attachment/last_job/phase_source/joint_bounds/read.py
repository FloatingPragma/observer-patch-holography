"""Extend affine dates for both signed clocks over every science and funding ticket."""

from fractions import Fraction as F
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE.parents[1] / "reference/clock_transfer/read.py"))
P, Q = 195, 240
EDGE = F(1, 12)


def read(dose, raw, row, chart):
    bins, _, opening, complete = CLOCK["verify"](raw, row["combined"], chart)
    assert opening[0] < F(4, 3) < opening[1]
    assert complete[0] < F(4, 3) < complete[1]
    books = {int(u): bytes.fromhex(w) for u, w in raw["receipts"].items()}
    paired = CLOCK["tickets"](books, chart)
    previous = {
        (u, i): [(u, i - 1)] if i else []
        for u, t in books.items()
        for i in range(len(t))
    }
    for send, receipt in paired.items():
        previous[receipt].append(send)

    # Date each clock's own issue to its partner in a three-grant purchase.
    marks, events = {}, {}
    for source, partner in ((P, Q), (Q, P)):
        marks[source] = []
        for start, units in raw["funding"][str(source)]:
            if units == 3:
                assert set(books[source][start : start + 3]) == {0, 1, 2}
                (position,) = [
                    i
                    for i in range(start, start + 3)
                    if paired[source, i][0] == partner
                ]
                marks[source].append((source, position))
            if units == 6:
                assert source == P
                position = start - 1
                receive_code = books[P][position]
                assert receive_code >= 3
                payer = chart[P][1][receive_code - 3]
                assert payer not in events
                events[payer] = (P, position)
    assert set(events) == {Q, 242, 152}
    # Zero the P index on the mark immediately preceding the first science event.
    # For Q use its last mark whose signed payment reached P before that same event.
    zero = {
        P: sum(m[1] < events[Q][1] for m in marks[P]) - 1,
        Q: sum(paired[m][1] < events[Q][1] for m in marks[Q]) - 1,
    }
    assert zero == {P: 24, Q: 18}
    dates = {}
    for i, m in enumerate(marks[P]):
        dates[m] = (F(i - zero[P]), F(0))
    for j, m in enumerate(marks[Q]):
        dates[m] = (F(4, 3) * (j - zero[Q]), F(1))
    dates.update(
        zip(
            (events[Q], events[242], events[152]),
            ((1, -1), (14, 1), (17, -1))
            if dose == 356
            else ((0, 2), (13, -1), (16, 2)),
            strict=True,
        )
    )
    return previous, dates, bins, events


def evaluate(date, eps):
    return date[0] + date[1] * eps


def certify(previous, dates):
    # Track the last dated ancestors. At a date, all earlier dated ancestors
    # are covered transitively, so only this one need be propagated further.
    frontier = {}
    comparisons = 0
    for v in TopologicalSorter(previous).static_order():
        earlier = set().union(*(frontier[u] for u in previous[v]))
        if v not in dates:
            frontier[v] = earlier
            continue
        for u in earlier:
            assert evaluate(dates[u], F(0)) <= evaluate(dates[v], F(0)), (u, v, "limit")
            assert evaluate(dates[u], EDGE) < evaluate(dates[v], EDGE), (
                u,
                v,
                "positive",
            )
            comparisons += 1
        frontier[v] = {v}
    return comparisons


def full_calendar(previous, dates, eps):
    """Place every issue and every receipt at a strict rational date."""
    anchor = {v: evaluate(t, eps) for v, t in dates.items()}
    fixed = sorted(anchor, key=anchor.get)
    assert len(set(anchor.values())) == len(fixed)
    order = TopologicalSorter(previous)
    for earlier, later in zip(fixed, fixed[1:]):
        order.add(later, earlier)
    traversal = list(order.static_order())
    pins = [(i, anchor[v]) for i, v in enumerate(traversal) if v in anchor]
    pins.insert(0, (-1, min(anchor.values()) - 1))
    pins.append((len(traversal), max(anchor.values()) + 1))
    result = {}
    for (i, a), (j, b) in zip(pins, pins[1:]):
        for k in range(i + 1, min(j + 1, len(traversal))):
            result[traversal[k]] = a + (b - a) * F(k - i, j - i)
    assert result.keys() == previous.keys()
    assert all(
        result[u] < result[v] for v, parents in previous.items() for u in parents
    )
    assert all(result[v] == t for v, t in anchor.items())


def main():
    raw = CLOCK["load"](HERE.parent / "clocks.json.gz")
    trials = CLOCK["load"](HERE.parent / "tickets.json.gz")
    chart = {int(u): pair for u, pair in trials["chart"].items()}
    for dose in (356, 358):
        trial = trials["cases"][str(dose)]["benches"]["short"]
        graph, dates, bins, events = read(dose, raw[str(dose)]["short"], trial, chart)
        count = certify(graph, dates)
        full_calendar(graph, dates, F(1, 1000))
        assert bins[Q] == (0, 0) and bins[152] == (16, 12)
        assert bins[242] == ((14, 10) if dose == 356 else (12, 9))
        for eps in (F(0), F(1, 1000), EDGE):
            start, science, ref = [
                evaluate(dates[events[k]], eps) for k in (Q, 242, 152)
            ]
            assert ref - start == 16
            assert science - start == 13 + (2 if dose == 356 else -3) * eps
        # Show the other endpoint is sharp as well. Both clocks have the same
        # rates as before; 356 here fixes the partner's phase at 1/6.
        if dose == 356:
            for v, (base, _) in list(dates.items()):
                if v[0] == Q:
                    dates[v] = (base + F(1, 6), 0)
            dates.update(
                {
                    events[Q]: (F(1, 6), 1),
                    events[242]: (F(89, 6), -1),
                    events[152]: (F(97, 6), 1),
                }
            )
        else:
            dates.update(
                {events[Q]: (1, -1), events[242]: (12, 2), events[152]: (17, -1)}
            )
        assert certify(graph, dates) == count
        full_calendar(graph, dates, F(1, 1000))
        for eps in (F(0), F(1, 1000), EDGE):
            start, science, ref = [
                evaluate(dates[events[k]], eps) for k in (Q, 242, 152)
            ]
            assert ref - start == 16
            assert science - start == (
                F(44, 3) - 2 * eps if dose == 356 else 11 + 3 * eps
            )
        limits = [
            CLOCK["elapsed_ratio"](s, r)
            for s, r in zip(bins[242], bins[152], strict=True)
        ]
        joint = max(pair[0] for pair in limits), min(pair[1] for pair in limits)
        assert joint == (
            (F(13, 16), F(11, 12)) if dose == 356 else (F(11, 16), F(13, 16))
        )
        print(
            f"{dose}: {len(graph)} entries, {len(dates)} dated, {count} frontier comparisons; exact open bounds {joint[0]}, {joint[1]}."
        )
    print(
        "At common period ratio 4/3, science/reference ratios approach 13/16 from both sides."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
