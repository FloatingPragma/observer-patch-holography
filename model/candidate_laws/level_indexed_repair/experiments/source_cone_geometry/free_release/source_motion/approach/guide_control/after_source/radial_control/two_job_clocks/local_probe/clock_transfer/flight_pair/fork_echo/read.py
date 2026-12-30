"""Measure a reflected label at a named port and bracket its propagation."""

from fractions import Fraction as Q
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FLIGHT = run_path(str(HERE.parent / "read.py"))
load = FLIGHT["load"]


def clock_bounds(graph, anchors):
    order = tuple(TopologicalSorter(graph).static_order())
    low, high = {}, {}
    for n in order:
        times = [low[p] for p in graph[n] if p in low]
        if times:
            low[n] = max(times)
        if n in anchors:
            assert n not in low or low[n] < anchors[n]
            low[n] = anchors[n]
    for n in reversed(order):
        if n in anchors:
            assert n not in high or anchors[n] < high[n]
            high[n] = anchors[n]
        if n in high:
            for p in graph[n]:
                high[p] = min(high[p], high[n]) if p in high else high[n]
    return low, high


def range_interval(events, low, high):
    # One positive propagation time d per leg. Then B=A+d and D=C+d.
    a, b, c, end = events
    assert low[b] < high[c]
    lo = max(0, low[b] - high[a], low[end] - high[c])
    hi = min(
        high[b] - low[a],
        high[end] - low[c],
        high[c] - low[a],
        (high[end] - low[a]) / 2,
        high[end] - low[b],
    )
    assert lo < hi
    return lo, hi


def choose(events, low, high, d):
    a, b, c, end = events
    al = max(low[a], low[b] - d)
    ah = min(high[a], high[b] - d)
    cl = max(low[c], low[end] - d)
    ch = min(high[c], high[end] - d)
    s = (al + min(ah, ch - d)) / 2
    t = (max(cl, s + d) + ch) / 2
    assert al < s < ah and cl < t < ch and s + d < t
    return dict(zip(events, (s, s + d, t, t + d), strict=True))


def date_on(series, node):
    assert node[0] == series[0][0] and node not in series
    n = sum(t < node for t in series)
    assert n and n < len(series)
    return n


def shot(table, book, base, homes, clocks, gate, arms):
    graph, _, paired, issues = table
    y, f, o = homes
    K, F = clocks
    # Read the original historical prefix and the new actual optical bytes.
    pages = {
        int(h): bytes.fromhex(base["prior"][h] + words) for h, words in book.items()
    }

    def tagged(t):
        return bool(pages[t[0]][t[1] - 1] & 128)

    def first(u, v=None, after=None):
        return next(
            (
                t
                for t in issues[u]
                if tagged(t)
                and (v is None or paired[t][0] == v)
                and (after is None or t > after)
            ),
            None,
        )

    def check_ticket(t):
        h, j = paired[t]
        assert pages[h][j - 1] // 8 == pages[t[0]][t[1] - 1] // 8
        assert tagged(t)
        return h, j

    a = first(o, y)
    if arms == "no-launch":
        assert a is None and all(not tagged(t) for ts in issues.values() for t in ts)
        return
    assert a and a > K[gate - 1]
    b = check_ticket(a)
    c = first(y, o)
    if arms == "no-reflection":
        assert first(y) is None
        return
    outgoing = first(y)
    assert b < outgoing <= c
    end = check_ticket(c)
    first_dest = check_ticket(outgoing)[0]
    f_issue = first(y, f)
    if f_issue:
        check_ticket(f_issue)
    return (a, b, c, end), (
        date_on(K, a),
        date_on(F, b),
        date_on(F, outgoing),
        first_dest,
        date_on(F, c),
        date_on(K, end),
    )


def read():
    archive = load(HERE.parent / "books.json.gz")
    base = archive["14"]
    assert base == archive["18"]
    optical = {
        (gate, mode): load(HERE / f"14-{mode}-{gate}.json.gz")
        for gate in (1, 39)
        for mode in ("both", "no-launch", "no-reflection")
    }
    for gate in (1, 39):
        assert optical[gate, "both"] == load(HERE / f"18-both-{gate}.json.gz")
    measures = {}
    common_low, common_high = Q(0), None
    all_inputs = []
    upper_unsynced = None
    hide = bytes(i & 127 for i in range(256))
    for guide, sources in base["trials"].items():
        for occ, sample in sources.items():
            _, p, y, f, o = sample["members"]
            for name, old in sample["runs"].items():
                key = f"{guide}/{occ}/{name}"
                table = FLIGHT["ledger"](old, base["roster"])
                graph, _, paired, issues = table

                def receipts(h, sender):
                    return [paired[t] for t in issues[sender] if paired[t][0] == h]

                X, F, K = (
                    receipts(15, 8),
                    receipts(y, f),
                    receipts(o, sample["clocks"][str(o)]),
                )
                assert all(len(ms) == 153 for ms in (X, F, K))
                FLIGHT["rates"](y, o, p, table, (X, F, K))
                anchors = {
                    t: Q(j) - shift
                    for series, shift in ((X, Q(1, 2)), (F, Q(1, 2)), (K, 0))
                    for j, t in enumerate(series, 1)
                }
                low, high = clock_bounds(graph, anchors)
                assert [
                    [len(row) - 1 for row in observation] for observation in old["bids"]
                ] == [[2, 2 - int(occ)]] * 2
                all_events = []
                for gate in (1, 39):
                    for mode in ("no-launch", "no-reflection", "both"):
                        book = optical[gate, mode][key]
                        assert set(book) == set(old["words"])
                        assert all(
                            bytes.fromhex(v).translate(hide)
                            == bytes.fromhex(old["words"][h])
                            for h, v in book.items()
                        )
                        got = shot(table, book, old, (y, f, o), (K, F), gate, mode)
                    events, dates = got
                    al, ah = range_interval(events, low, high)
                    common_low = max(al, common_low)
                    common_high = ah if common_high is None else min(ah, common_high)
                    s, b, _, dest, c, end = dates
                    # F/K from separate calibration turns. No common origin or fixed phase here.
                    bound = (end - s + 1 - Q(135, 138) * max(c - b - 1, 0)) / 2
                    upper_unsynced = (
                        bound if upper_unsynced is None else min(bound, upper_unsynced)
                    )
                    measures[key, gate] = (
                        s,
                        b,
                        dates[2],
                        str(dest)[-6:],
                        c,
                        end,
                        al,
                        ah,
                    )
                    all_events.append(events)
                assert max(high[e] for e in all_events[0]) < min(
                    low[e] for e in all_events[1]
                )
                all_inputs.append((key, graph, anchors, low, high, all_events))
    print(
        "Exact common reciprocal range (K pilot periods), specified equal pilot rates/phases",
        common_low,
        common_high,
        "; phase-free upper bound from independent rates",
        upper_unsynced,
    )
    assert (common_low, common_high, upper_unsynced) == (0, Q(1, 2), Q(93, 92))
    for _, graph, anchors, low, high, events in all_inputs:
        for d in (Q(1, 8), Q(3, 8)):
            dates = anchors.copy()
            for group in events:
                dates.update(choose(group, low, high, d))
            FLIGHT["AFFINE"]["replay"](graph, dates)
    for hold, s, k, f in (("0", 40, 42, 43), ("1", 39, 129, 129)):
        row = measures[f"ring/{hold}/222/long", 39]
        assert (row[0], row[4], row[5]) == (s, f, k)
    # Empty Y pays back after F9 and O catches before K9.
    empty = measures["ring/0/222/long", 1]
    assert empty[4:6] == (9, 8)
    # On the two occupied requests O sends after K1 (K39), and Y
    # has the signed receipt before its F2 (F40).
    early = measures["ring/1/222/long", 1]
    late = measures["ring/1/222/long", 39]
    assert (early[:2], late[:2]) == ((1, 1), (39, 39))
    assert 31 * 2 + 7 * 40 == 38 * 9 and 31 * 1 + 7 * 39 == 38 * 8
    print(
        "64 independently signed ranges, 64 whole-history strict datings; matching work traffic on both collars."
    )
    return measures, (common_low, common_high), upper_unsynced, all_inputs


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    read()
