"""Bracket 66's receipt dates on 45's calendar using only local order and paid tickets."""

from argparse import ArgumentParser
from collections import defaultdict, deque
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from dataclasses import dataclass
from runpy import run_path

HERE = Path(__file__).resolve().parent
RANGE = HERE.parents[1]
FLIGHTS = run_path(str(RANGE.parent / "flights.py"))
A, B = 45, 66


@dataclass
class History:
    count: int
    local: list
    contacts: list
    anchors: dict
    starts: dict


def events(stations, row, origins):
    """One node per local word, and one separate initial receipt anchor per participant."""
    next_id = 0
    starts = {}
    local, contacts, anchors = [], [], {}
    paid, got = defaultdict(list), defaultdict(list)
    for home_text, encoded in row.items():
        h = int(home_text)
        starts[h] = next_id
        mark = h in (A, B)
        if mark:
            credit = origins[home_text]["credit"]
            anchors[next_id] = (h, credit)
        prev = next_id
        next_id += 1
        for b in bytes.fromhex(encoded):
            op = b & 7
            local.append((prev, next_id))
            if op < 3:
                peer = stations[h]["near"][op]
                if peer in stations:
                    paid[h, peer].append((next_id, b >> 3))
            else:
                assert op < 6
                peer = stations[h]["priority"][op - 3]
                got[peer, h].append((next_id, b >> 3))
                if mark:
                    credit += 1
                    anchors[next_id] = (h, credit)
            prev = next_id
            next_id += 1
    assert paid.keys() == got.keys()
    for edge, sent in paid.items():
        for (before, payload), (after, value) in zip(sent, got[edge], strict=True):
            assert payload == value
            contacts.append((before, after, set(edge) == {A, B}))
    return History(next_id, local, contacts, anchors, starts)


def edges(graph, mode):
    if mode not in ("direct", "bypass", "all"):
        raise ValueError(f"Unknown contact selection {mode}")
    count = graph.count
    after = [[] for _ in range(count)]
    indegree = [0] * count

    def arrow(i, j):
        after[i].append(j)
        indegree[j] += 1

    for i, j in graph.local:
        arrow(i, j)
    for i, j, direct in graph.contacts:
        if mode == "all" or direct == (mode == "direct"):
            arrow(i, j)
    order = []
    pending = deque(i for i, n in enumerate(indegree) if not n)
    while pending:
        i = pending.popleft()
        order.append(i)
        for j in after[i]:
            indegree[j] -= 1
            if not indegree[j]:
                pending.append(j)
    assert len(order) == count
    return after, order


def cross_bounds(graph, mode):
    after, order = edges(graph, mode)
    anchors = graph.anchors
    previous = {h: [-1] * graph.count for h in (A, B)}
    lower, upper = {}, {}
    for i in order:
        if i in anchors:
            h, t = anchors[i]
            previous[h][i] = t
            opposite = previous[A if h == B else B][i]
            if opposite >= 0:
                if h == B:
                    lower[t] = opposite
                else:
                    upper[opposite] = min(t, upper.get(opposite, t))
        for j in after[i]:
            for h in (A, B):
                previous[h][j] = max(previous[h][j], previous[h][i])
    return lower, upper


def calibrate(lower, upper):
    """For every L(j) <= T(j) and T(k) <= U(k), bound the intervening tick lengths."""
    fast, slow = [], []
    for j, a in lower.items():
        for k, b in upper.items():
            if j == k:
                assert a <= b
            elif k > j:
                fast.append((F(b - a, k - j), (j, a, k, b)))
            else:
                slow.append((F(a - b, j - k), (j, a, k, b)))
    if not fast or not slow:
        return {
            "bounded": False,
            "lowerAnchors": len(lower),
            "upperAnchors": len(upper),
        }
    rate_min, ceiling_witness = min(fast)
    rate_max, floor_witness = max(slow)
    assert rate_min > 0
    if rate_max <= rate_min:
        return {"constantRateInterval": [str(max(F(0), rate_max)), str(rate_min)]}

    def first(t):
        return max(
            a + (t - j) * (rate_min if t >= j else rate_max) for j, a in lower.items()
        )

    dates = [
        first(t)
        for t in range(
            min(lower.keys() | upper.keys()), max(lower.keys() | upper.keys()) + 1
        )
    ]
    assert all(rate_min <= b - a <= rate_max for a, b in zip(dates, dates[1:]))
    assert all(first(t) >= a for t, a in lower.items()) and all(
        first(t) <= a for t, a in upper.items()
    )
    return dict(
        requiredStretch=str(rate_max / rate_min),
        slowestAtLeast=str(rate_max),
        fastestAtMost=str(rate_min),
        slowBracket=floor_witness,
        fastBracket=ceiling_witness,
    )


def run():
    roster = next(
        c[1] for c in FLIGHTS["SURVEY"]["cases"]() if c[0] == "1500/11/annulus"
    )
    with gzip.open(RANGE / "range-books.json.gz", "rt") as f:
        archive = json.load(f)
    results = {}
    for placement, entry in archive.items():
        for name, arm in entry["stages"].items():
            for mode in ("ordinary", "immediate"):
                graph = events(roster, arm[mode]["words"], arm["origins"])
                results[f"{placement}/{name}/{mode}"] = {
                    gate: calibrate(*cross_bounds(graph, gate))
                    for gate in ("direct", "bypass", "all")
                }
    return results


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    result = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    path = HERE / "calendars.json"
    if args.record:
        path.write_text(result)
    assert path.read_text() == result
    print("Verified causal clock brackets on twelve complete probe records.")
