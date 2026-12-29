"""Can two arms share every receipt date and the two propagation durations?"""

from argparse import ArgumentParser
from collections import defaultdict, deque
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def merged(archive, roster):
    arrows = defaultdict(set)
    fixed = {}
    stamps = {}
    special = {}
    node_set = set()
    for m, row in archive.items():
        arm = row["stages"]["after96"]
        log = arm["ordinary"]["words"]
        issues, arrivals = defaultdict(list), defaultdict(list)
        for text, tape in log.items():
            h = int(text)
            credit = arm["origins"][text]["credit"] if h in (45, 66) else 0
            prev = (h, credit) if h in (45, 66) else (m, h, 0)
            node_set.add(prev)
            if h == 45:
                fixed[prev] = Q(credit)
            if h in (45, 66):
                stamps[m, h, credit] = prev
            for i, w in enumerate(bytes.fromhex(tape), 1):
                op = w & 7
                node = (m, h, i)
                if op >= 3:
                    assert op < 6
                    credit += 1
                    if h in (45, 66):
                        node = (h, credit)
                        stamps[m, h, credit] = node
                        if h == 45:
                            fixed[node] = Q(credit)
                node_set.add(node)
                arrows[prev].add(node)
                prev = node
                if op < 3:
                    peer = roster[h]["near"][op]
                    if peer in roster:
                        issues[h, peer].append((node, w >> 3, credit, i))
                else:
                    peer = roster[h]["priority"][op - 3]
                    arrivals[peer, h].append((node, w >> 3, credit, i))
        assert set(issues) == set(arrivals)
        for edge, out in issues.items():
            for source, receiver in zip(out, arrivals[edge], strict=True):
                assert source[1] == receiver[1]
                arrows[source[0]].add(receiver[0])
        send = issues[45, 66][6]
        got = arrivals[45, 66][6]
        j = next(j for j, r in enumerate(issues[66, 45]) if r[3] > got[3])
        answer, end = issues[66, 45][j], arrivals[66, 45][j]
        assert [p[2] for p in (send, got, answer, end)] == [
            1971,
            1988,
            1990,
            1974 if m == "10" else 1973,
        ]
        special[m] = [p[0] for p in (send, got, answer, end)]
    incoming = {h: 0 for h in node_set}
    for ys in arrows.values():
        for y in ys:
            incoming[y] += 1
    queue = deque(n for n, v in incoming.items() if v == 0)
    order = []
    while queue:
        x = queue.popleft()
        order.append(x)
        for y in arrows[x]:
            incoming[y] -= 1
            if not incoming[y]:
                queue.append(y)
    assert len(order) == len(node_set), "shared receipt-credit maps induce strict cycle"
    return arrows, order, fixed, stamps, special


def extension(order, arrows, fixed):
    gap = Q(1, 16 * len(order))
    actual = {}
    for x in order:
        earliest = actual.get(x, Q(0))
        if x in fixed:
            if earliest > fixed[x]:
                return None, (x, str(earliest), str(fixed[x]))
            actual[x] = fixed[x]
        else:
            actual[x] = earliest
        after = actual[x] + gap
        for y in arrows[x]:
            if y not in actual or actual[y] < after:
                actual[y] = after
    assert all(actual[x] < actual[y] for x in order for y in arrows[x])
    assert all(actual[x] == t for x, t in fixed.items())
    return actual, None


def read(base):
    src = run_path(str(base.parent / "flights.py"))["SURVEY"]
    roster = next(c[1] for c in src["cases"]() if c[0] == "1500/11/annulus")
    archive = json.loads(gzip.decompress((base / "range-books.json.gz").read_bytes()))
    edges, order, reference, stamps, special = merged(archive, roster)
    # Explicit witness, in sixteenths of one 45 receipt unit. Each tick is
    # positive. These coordinates are proposed, then tested on every edge.
    grid = [
        31201,
        31249,
        31297,
        31301,
        31305,
        31345,
        31349,
        31393,
        31397,
        31401,
        31441,
        31445,
        31449,
        31489,
        31505,
        31509,
        31548,
        31553,
        31558,
        31588,
        31633,
        31637,
        31649,
        31681,
        31685,
        31697,
    ]
    observed = {tick for (_, home, tick) in stamps if home == 66}
    assert observed == set(range(1972, 1998)) and len(grid) == len(observed)
    chart = {t: Q(n, 16) for t, n in zip(sorted(observed), grid, strict=True)}
    slopes = [chart[t + 1] - chart[t] for t in range(1972, 1997)]
    assert min(slopes) == Q(1, 4) and max(slopes) == 3
    fixed = {**reference, **{(66, t): v for t, v in chart.items()}}
    accounts = {}
    for name, second_reply in (
        ("equalLegs", Q(3947, 2)),
        ("equalTurnaround", Q(3945, 2)),
    ):
        requested = dict(fixed)
        for m, events in special.items():
            end = 1974 if m == "10" else 1973
            reply = second_reply if m == "10" else Q(3945, 2)
            times = [Q(7885, 4), Q(7887, 4), reply, Q(end)]
            for key, t in zip(events, times, strict=True):
                assert requested.setdefault(key, t) == t
        actual, why = extension(order, edges, requested)
        if actual is None:
            raise ValueError(why)
        durations = {}
        timestamps = {}
        for m, events in special.items():
            times = [actual[v] for v in events]
            durations[m] = [
                str(b - a) for a, b in zip(times[:-1], times[1:], strict=True)
            ]
            timestamps[m] = [str(t) for t in times]
        assert durations["11"] == ["1/2", "3/4", "1/2"]
        assert durations["10"] == (
            ["1/2", "7/4", "1/2"] if name == "equalLegs" else ["1/2", "3/4", "3/2"]
        )
        accounts[name] = dict(durations=durations, timestamps=timestamps)
    return dict(
        vertices=len(order),
        edges=sum(map(len, edges.values())),
        certifiedMinimumOrderGap=str(Q(1, 16 * len(order))),
        calendar66={str(k): str(v) for k, v in chart.items()},
        minimumAndMaximum66Tick=[str(min(slopes)), str(max(slopes))],
        accounts=accounts,
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, default=HERE.parents[2])
    p.add_argument("--record", action="store_true")
    opts = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    values = json.dumps(read(opts.source.resolve()), sort_keys=True, indent=2) + "\n"
    out = HERE / "witness.json"
    if opts.record:
        out.write_text(values)
    assert out.read_text() == values
    print(
        "Verified equal-leg and equal-turnaround accounts on identical complete receipt calendars and strict causal edges."
    )
