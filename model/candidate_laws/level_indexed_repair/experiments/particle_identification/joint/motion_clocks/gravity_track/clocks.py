"""Bound elapsed proper time using disjoint local receipt gaps on one paid route."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
import math
from itertools import pairwise
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
FREE = HERE.parents[3] / "transverse_survey/reciprocal_beams/boundary_range/free_return"
GRAVITY = runpy.run_path(str(FREE / "read.py"))


def released_flight():
    row = GRAVITY["load"](FREE / "held-books.json.gz")["1503/11"]
    sites = GRAVITY["site_books"](1503, 11)
    reader = GRAVITY["Reader"](sites)
    for raw in row["flights"][:35]:
        reader.read(raw, 47)
    path, legs = reader.read(row["flights"][35], 47)
    return path, legs


def receipt_window(legs, home, first, last):
    """Both endpoints are receipts. Retain their bilateral tickets and local dates."""
    receipts = [
        (receipt[0], receipt[2], ticket)
        for ticket, _, receipt in legs
        if receipt is not None
    ]
    start = next(i for i, event in enumerate(receipts) if event[:2] == (home, first))
    end = next(i for i, event in enumerate(receipts) if event[:2] == (home, last))
    return receipts[start : end + 1]


def longest_clock_chain(events, allowed):
    """Skip along the paid route, or follow one observer to its next receipt."""
    previous = {}
    length = [0] * len(events)
    parent = {}
    for i, (home, credit, _) in enumerate(events):
        if i:
            length[i] = length[i - 1]
        if home in allowed and home in previous:
            j = previous[home]
            assert events[j][1] + 1 == credit
            if length[j] + 1 > length[i]:
                length[i] = length[j] + 1
                parent[i] = j
        previous[home] = i
    chain = []
    i = len(events) - 1
    while i:
        if i in parent:
            chain.append((parent[i], i))
            i = parent[i]
        else:
            i -= 1
    chain.reverse()
    assert len(chain) == length[-1]
    assert all(j <= k for (_, j), (k, _) in pairwise(chain))
    return chain


def flexible_clock_witness(legs):
    """A finite flat-space embedding when all observer accelerations are free."""
    # Place local event endpoints at (x,0), with distinct x in [0,1/4).
    # Time runs in units of one assumed proper tick and c=1. Every transfer
    # gets one time unit from issue to receipt in this auxiliary frame.
    homes = sorted(
        {
            h
            for _, issue, receipt in legs
            for h in [issue[0], *([receipt[0]] if receipt else [])]
        }
    )
    x = {h: Fraction(i, 4 * len(homes)) for i, h in enumerate(homes)}
    local_events = {h: [] for h in homes}
    for i, (_, issue, receipt) in enumerate(legs):
        local_events[issue[0]].append((2 * i, False))
        if receipt is not None:
            assert abs(x[issue[0]] - x[receipt[0]]) < 1
            local_events[receipt[0]].append((2 * i + 1, True))
    gaps = 0
    for events in local_events.values():
        receipts = [i for i, (_, incoming) in enumerate(events) if incoming]
        for left, right in pairwise(receipts):
            elapsed = events[right][0] - events[left][0]
            # Travel transversely out and back between every local event,
            # at this constant speed magnitude for the full receipt gap.
            squared_speed = 1 - Fraction(1, elapsed**2)
            assert 0 <= squared_speed < 1
            pieces = [b[0] - a[0] for a, b in pairwise(events[left : right + 1])]
            assert all(dt > 0 for dt in pieces)
            assert sum(Fraction(dt, elapsed) for dt in pieces) == 1
            gaps += 1
    return gaps


def main(show_tickets=False):
    _, legs = released_flight()
    window = receipt_window(legs, 0, 1933, 1934)
    assert len(window) == 675
    assert [event[:2] for event in window if event[0] == 13] == [
        (13, 1974),
        (13, 1975),
        (13, 1976),
    ]
    left = next(i for i, ev in enumerate(window) if ev[:2] == (26, 1966))
    right = next(i for i, ev in enumerate(window) if ev[:2] == (26, 1967))
    assert window[left + 1] == (13, 1974, (26, 2, 657))
    assert window[right - 1][:2] == (13, 1976)
    assert window[right] == (26, 1967, (13, 0, 660))
    early = receipt_window(legs, 0, 1932, 1933)
    assert [h for h, _, _ in early] == [0, 7, 0]
    for title, expected, events, allowed in (
        ("short trip, peers", 0, early, {7}),
        ("13 within 26", 2, window[left : right + 1], {13}),
        ("three face observers within 0", 2, window, {13, 47, 51}),
        ("all peers within 0", 110, window, {h for h, _, _ in window} - {0}),
    ):
        chain = longest_clock_chain(events, allowed)
        # Independent greedy certificate for the maximum number of unit-weight
        # nonoverlapping gaps: take the earliest possible finish after each cut.
        last_cut = 0
        last_seen = {}
        greedy = 0
        for i, (h, _, _) in enumerate(events):
            if h in allowed and last_seen.get(h, -1) >= last_cut:
                last_cut = i
                greedy += 1
            last_seen[h] = i
        assert len(chain) == greedy == expected
        stations = {events[j][0] for j, _ in chain}
        print(f"{title}: {len(chain)} successive gaps at {len(stations)} stations.")
        if show_tickets:
            for j, k in chain:
                print(events[j], "to", events[k])
    intervals = Counter(h for h, _, _ in window if h)
    assert max(intervals.values()) - 1 == 2
    print(
        "Lower bound on the supremum speed of observer 0 in the endpoint rest frame:",
        math.sqrt(1 - 1 / 110**2),
        "times c under the equal-tick flat interpretation.",
    )
    print(
        "Flat embedding with varying motion verified for",
        flexible_clock_witness(legs),
        "complete local receipt gaps in the flight.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--tickets",
        action="store_true",
        help="print both dated receipts of each chosen gap",
    )
    main(parser.parse_args().tickets)
