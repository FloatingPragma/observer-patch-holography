"""Recover the clock constraints from matched local journals, using exact rationals."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE.parent / "affine/read.py"))
FORK = PREVIOUS["FORK"]

# Each receipt pair contributes a strict lower bound minus a strict upper
# bound on the same book's unknown origin. Summing removes that origin.
SPLIT = [
    ("bypass", "0", "222/stop86", 256, 237, Q(27, 86)),
    ("ring", "1", "222/stop86", 2, 236, Q(93, 3010)),
    ("ring", "1", "233/stop86", 2, 201, Q(47, 3010)),
    ("bypass", "0", "222/late86", 256, 225, Q(6, 43)),
]
COMMON = [
    ("ring", "0", "233/stop86", 3, 201, Q(69, 892)),
    ("ring", "1", "233/stop86", 2, 201, Q(44, 223)),
    ("bypass", "0", "222/late86", 256, 15, Q(201, 892)),
]


def receipts(pages, book, chart, home):
    start = len(bytes.fromhex(book["prior"][str(home)]))
    return [
        ((home, i), chart[str(home)]["incoming"][word % 8 - 3])
        for i, word in enumerate(pages[home], 1)
        if i > start and word % 8 >= 3
    ]


def counts(chart, stage, book):
    _, p, y, f, o = stage["members"]
    k = stage["clocks"][str(o)]
    parents, pages = FORK["history"](book, chart)
    at_o = receipts(pages, book, chart, o)
    at_y = receipts(pages, book, chart, y)
    before, after = FORK["project"](parents, [n for n, _ in at_o])
    k_count = y_count = 0
    o_counts = {}
    for event, payer in at_o:
        assert payer in (k, y)
        k_count += payer == k
        y_count += payer == y
        o_counts[event] = (k_count, y_count)
    o_rows = list(o_counts.values())
    f_count = b_count = p_count = 0
    columns = {}
    envelope = {}
    for event, payer in at_y:
        assert payer in (f, o, p)
        f_count += payer == f
        b_count += payer == o
        p_count += payer == p
        columns[event] = (f_count, b_count, p_count)
        ends = []
        for dates in (before, after):
            if event in dates:
                nk, ny = o_rows[dates[event] - 1]
                ends.append((nk, ny, -f_count, -b_count, -p_count))
            else:
                ends.append(None)
        envelope[event] = tuple(ends)
    assert p_count == 1
    # All fresh endpoints are dated in the additive-clock test; only the
    # specified pilot endpoints are dated in the independently paced control.
    k_marks = [n for n, payer in at_o if payer == k]
    f_marks = [n for n, payer in at_y if payer == f]
    assert len(k_marks) == len(f_marks) == 153
    return parents, o_counts, columns, envelope, k_marks, f_marks, pages


def word_comparison(parents, o, y, pages):
    """A second pair of intervals matches each received byte including payload."""
    on, yn = list(o), list(y)
    before, after = FORK["project"](parents, on)
    for i, j, first in ((31, 51, True), (163, 183, False)):
        left = (after if first else before)[yn[i - 1]]
        right = (before if first else after)[yn[j - 1]]
        at_y = Counter(pages[h][n - 1] for h, n in yn[i:j])
        at_o = Counter(pages[h][n - 1] for h, n in on[left:right])
        assert at_y == {60: 11, 61: 9} and at_o == {60: 1, 61: 11}
        assert (left, right) == ((17, 29) if first else (88, 100))


def row_gap(intervals, i, j):
    lower = intervals[i - 1][0]
    upper = intervals[j - 1][1]
    return tuple(a - b for a, b in zip(lower, upper, strict=True))


def dot(row, weights):
    return sum(a * b for a, b in zip(row, weights, strict=True))


def verify_fit(parents, o_counts, columns, envelopes, weights, limit):
    # The 5 columns multiply 1, O's Y-receipt price, Y's three weights.
    lower = [dot(lo, weights) for lo, _ in envelopes.values() if lo]
    upper = [dot(hi, weights) for _, hi in envelopes.values() if hi]
    assert max(lower) - min(upper) <= 2 * limit
    # Make the science price positive and construct a strict event-by-event
    # replay at the specified tolerance above the infimum.
    error = Q(1, 2) if limit < 1 else Q(4)
    weights = (*weights[:-1], (error - limit) / 2)
    lower = [dot(lo, weights) for lo, _ in envelopes.values() if lo]
    upper = [dot(hi, weights) for _, hi in envelopes.values() if hi]
    origin = (max(lower) + min(upper)) / 2
    fixed = {n: dot(row, weights[:2]) for n, row in o_counts.items()}
    last = None
    for j, (event, row) in enumerate(columns.items(), 1):
        target = origin + dot(row, weights[2:])
        a, b = target - error, target + error
        lo, hi = envelopes[event]
        if lo:
            a = max(a, dot(lo[:2], weights[:2]))
        if hi:
            b = min(b, dot(hi[:2], weights[:2]))
        assert a < b
        date = a + Q(j, len(columns) + 1) * (b - a)
        assert last is None or last < date
        assert abs(date - target) < error
        fixed[event] = last = date
    PREVIOUS["replay"](parents, fixed)


def check():
    scopes = ("books.json.gz", "late.json.gz")
    pilots = {}
    certificates = {}
    for archive in scopes:
        panels = FORK["READER"]["load"](HERE.parent / archive)
        assert panels.keys() == {"14", "18"}
        for width, panel in panels.items():
            for guide, holdings in panel["trials"].items():
                for holding, stage in holdings.items():
                    for run, book in stage["runs"].items():
                        parents, o, y, envelope, k_marks, f_marks, pages = counts(
                            panel["roster"], stage, book
                        )
                        intervals = list(envelope.values())
                        label = (guide, holding, run)
                        if label == ("ring", "0", "233/full"):
                            word_comparison(parents, o, y, pages)
                            a = row_gap(intervals, 34, 17)
                            b = row_gap(intervals, 167, 184)
                            assert a == (9, 1, -9, -8, 0) and b == tuple(-v for v in a)
                        for common, certificate in ((False, SPLIT), (True, COMMON)):
                            key = (width, common)
                            if key not in certificates:
                                certificates[key] = []
                            for g, h, r, i, j, weight in certificate:
                                if (g, h, r) == label:
                                    certificates[key].append(
                                        (weight, row_gap(intervals, i, j))
                                    )
                            weights = (
                                (1, Q(189, 446), Q(257, 446), Q(257, 446), 0)
                                if common
                                else (1, Q(5, 86), 1, Q(1, 86), 0)
                            )
                            verify_fit(
                                parents,
                                o,
                                y,
                                envelope,
                                weights,
                                Q(3489, 892) if common else Q(39, 86),
                            )
                        lo, hi = PREVIOUS["compare"](
                            parents, k_marks, f_marks, set(f_marks), Q(1)
                        )
                        pilots[width, *label] = (lo[0], hi[0])
    for width in ("14", "18"):
        limits = [(a, b) for (w, *_), (a, b) in pilots.items() if w == width]
        assert len(limits) == 24
        assert (max(a for a, b in limits), min(b for a, b in limits)) == (
            Q(143, 145),
            Q(141, 139),
        )
        ring = {}
        for holding in ("0", "1"):
            sub = [
                v
                for (w, g, h, _), v in pilots.items()
                if (w, g, h) == (width, "ring", holding)
            ]
            ring[holding] = max(a for a, b in sub), min(b for a, b in sub)
        assert ring == {"0": (Q(71, 72), Q(70, 69)), "1": (Q(135, 137), Q(141, 139))}
        ratio = ring["1"][0] / ring["0"][1], ring["1"][1] / ring["0"][0]
        assert ratio == (Q(9315, 9590), Q(10152, 9869))
        for common, target in (
            (False, (Q(39, 86), 0, 0, 0, Q(2, 43))),
            (True, (Q(3489, 892), 0, Q(-822, 223), Q(822, 223), Q(245, 892))),
        ):
            terms = certificates[width, common]
            assert sum(q for q, _ in terms) == Q(1, 2)
            assert (
                tuple(sum(q * row[j] for q, row in terms) for j in range(5)) == target
            )
        print(
            width,
            "split-weight tolerance >39/86, equal-pilot tolerance >3489/892; independent F/K rate 143/145 < rate < 141/139",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
