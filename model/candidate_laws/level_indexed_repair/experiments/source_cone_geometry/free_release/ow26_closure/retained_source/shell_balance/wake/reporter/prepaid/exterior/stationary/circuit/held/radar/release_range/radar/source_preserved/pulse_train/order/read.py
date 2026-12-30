"""Eliminate clock origin using the full signed endpoint order of an echo train."""

from collections import Counter
from fractions import Fraction as Q
from graphlib import TopologicalSorter
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TRAIN = run_path(str(HERE.parent / "read.py"))


def clock_order(rows, chart, edge):
    """Parents of each endpoint include its previous local entry and its paired issue."""
    parents, latest, receipts, last = {}, {}, {}, {}
    periods = [0, 0]
    totals = [(0, 0)]
    for round_index, row in enumerate(rows):
        issues, arrivals = {}, {}
        for text, words in row["words"].items():
            h = int(text)
            ordinal = Counter()
            for w in bytes.fromhex(words):
                tag, op = divmod(w, 8)
                assert op < 6
                node = len(parents)
                parents[node] = [last[h]] if h in last else []
                last[h] = node
                if op < 3:
                    v = chart[text]["doors"][op]
                    if v is None:
                        continue  # retain the local issue in the order
                    link, book = (h, v), issues
                else:
                    u = chart[text]["incoming"][op - 3]
                    assert u is not None
                    link, book = (u, h), arrivals
                    if h in edge:
                        side = edge.index(h)
                        periods[side] += 1
                        receipts[node] = (side, periods[side], round_index)
                ordinal[link] += 1
                ticket = (*link, ordinal[link])
                assert ticket not in book
                book[ticket] = (node, tag)
        assert issues.keys() == arrivals.keys()
        for ticket, (dest, tag) in arrivals.items():
            start, stamp = issues[ticket]
            assert stamp == tag
            parents[dest].append(start)
        totals.append(tuple(periods))
    # Each clock's own receipt history is a chain. Its greatest preceding index
    # is enough to represent every strict comparison with the opposite clock.
    cross = [[], []]
    topological = list(TopologicalSorter(parents).static_order())
    for node in topological:
        known = [0, 0]
        for previous in parents[node]:
            for s, value in enumerate(latest[previous]):
                known[s] = max(known[s], value)
        if node in receipts:
            side, tick, _ = receipts[node]
            assert known[side] == tick - 1
            other = known[1 - side]
            if other:
                cross[side].append((tick, other))
            known[side] = tick
        latest[node] = known
    return cross, totals, topological, parents, receipts


def band(record, start, stop):
    cross, totals, _, _, _ = record
    i0, j0 = totals[start]
    im, jm = totals[stop]
    below = [(i, j) for j, i in cross[1] if j0 < j <= jm and i0 < i <= im]
    above = [(i, j) for i, j in cross[0] if i0 < i <= im and j0 < j <= jm]
    # H_i < T_j: o > i-qj. T_l < H_k: o < k-ql.
    lower, upper = Q(0), None
    adjacent = [None, None]
    impossible = None
    for i, j in below:
        for k, last_target in above:
            coeff, rhs = last_target - j, k - i
            if coeff == 0:
                if rhs <= 0:
                    impossible = (i, j, k, last_target)
            elif coeff < 0:
                if lower.numerator * coeff > rhs * lower.denominator:
                    lower, adjacent[0] = Q(rhs, coeff), (i, j, k, last_target)
            elif upper is None or rhs * upper.denominator < upper.numerator * coeff:
                upper, adjacent[1] = Q(rhs, coeff), (i, j, k, last_target)
    return lower, upper, impossible, adjacent, below, above


def verify_extension(record, start, stop, q, o):
    # Put all undated endpoints between the nearest fixed dates. A small step
    # in topological rank keeps even unrelated, as-yet-undated chains strict.
    _, _, topo, parents, receipts = record
    anchors = {
        node: Q(i) if side == 0 else o + q * i
        for node, (side, i, r) in receipts.items()
        if start <= r < stop
    }
    extend_dates(topo, parents, anchors)


def extend_dates(topo, parents, anchors):
    dates = sorted(set(anchors.values()))
    minimum = min((v - u for u, v in zip(dates, dates[1:])), default=Q(1))
    step = minimum / (len(topo) + 1)
    times = {}
    origin = (dates[0] if dates else Q(0)) - minimum
    for node in topo:
        left = max((times[v] for v in parents[node]), default=origin)
        times[node] = anchors[node] if node in anchors else left + step
        assert times[node] > left


def nestings(record):
    cross, totals, *_ = record
    assert totals[2] == (5, 5)
    # Only first-two-volley receipts appear in this test.
    before = [{i: previous for i, previous in events if i <= 5} for events in cross]
    windows = list(combinations(range(1, 6), 2))
    return {
        (h0, h1, t0, t1): (
            before[1].get(t0, 0) >= h0 and before[0].get(h1, 0) >= t1,
            before[0].get(h0, 0) >= t0 and before[1].get(t1, 0) >= h1,
        )
        for h0, h1 in windows
        for t0, t1 in windows
    }


def check_prefix(record, formed):
    _, _, topo, parents, stamps = record
    outer = {(0, 1): Q(0), (0, 4): Q(1)}
    eps = Q(1, 1000) if formed else Q(-1, 1000)
    outer.update({(1, 2): eps, (1, 5): 1 - eps})
    dated = {
        event: outer[(s, k)] for event, (s, k, _) in stamps.items() if (s, k) in outer
    }
    extend_dates(topo, parents, dated)


def main():
    data = TRAIN["load"](HERE.parent / "books.json.gz")
    assert set(data) == {"14", "18"}
    for width, panel in data.items():
        nested = {}
        for arm, trial in panel["trials"].items():
            for mode, rows in trial["continuation"]["rounds"].items():
                edge = tuple(trial["continuation"]["edge"])
                record = clock_order(rows, panel["roster"], edge)
                _, quiet, transfer, endpoints = TRAIN["inspect"](
                    arm, mode, trial, panel["roster"], panel["sources"]
                )
                assert record[1][1:] == endpoints
                formed = arm == "C3"
                reply = mode == "on_reply"
                if reply:
                    assert quiet == 2
                    nested[arm] = nestings(record)
                    check_prefix(record, formed)
                else:
                    assert quiet == int(not formed)
                earliest = 3 if reply else 2
                for n in range(1, earliest + 1):
                    lo, hi, bad, *_ = band(record, 0, n)
                    assert (bad is None and (hi is None or lo < hi)) == (n < earliest)
                for name, start, stop in (
                    ("quiet", 0, quiet),
                    ("two", 0, 2),
                    ("first", 0, len(rows) // 2),
                    ("second", len(rows) // 2, len(rows)),
                    ("all", 0, len(rows)),
                ):
                    lo, hi, bad, witness, below, above = band(record, start, stop)
                    ok = bad is None and (hi is None or lo < hi)
                    if name in ("first", "second", "all"):
                        assert not ok and bad is None
                    if name == "all":
                        assert (lo, hi) == (
                            (Q(3, 2), Q(1, 2)) if reply else (2, Q(1, 3))
                        )
                    if reply and name in ("quiet", "two"):
                        assert (lo, hi) == ((Q(1, 2), 1) if formed else (1, Q(3, 2)))
                    if not reply and name == "quiet":
                        assert hi is None and lo == int(not formed)
                    q = o = None
                    if ok:
                        q = (lo + hi) / 2 if hi is not None else lo + 1
                        low = max((i - q * j for i, j in below), default=None)
                        high = min((i - q * j for i, j in above), default=None)
                        if low is None:
                            o = Q(0) if high is None else high - 1
                        else:
                            o = low + 1 if high is None else (low + high) / 2
                        verify_extension(record, start, stop, q, o)
                    print(
                        width,
                        arm,
                        mode,
                        name,
                        lo,
                        hi,
                        "feasible" if ok else "empty",
                        "witness",
                        witness,
                        "origin/rate",
                        o,
                        q,
                        "fixed-leg",
                        transfer.get(name),
                    )
        left, right = nested["C3"], nested["blank"]
        assert right == nested["direct"]
        assert [key for key in left if left[key][0] and right[key][1]] == [(1, 4, 2, 5)]
        assert not any(left[key][1] and right[key][0] for key in left)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
