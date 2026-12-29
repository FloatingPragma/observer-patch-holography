"""Reconstruct the front, source-off control and local pilot comparisons."""

from collections import Counter, defaultdict, deque
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def chart_distances(rosters, source, radius):
    depth = {source: 0}
    directions = defaultdict(set)
    queue = deque([source])
    while queue:
        u = queue.popleft()
        for side, v in enumerate(rosters[u][0]):
            if v is None:
                continue
            if v not in depth:
                depth[v] = depth[u] + 1
                if v in rosters:
                    queue.append(v)
            if depth[v] == depth[u] + 1:
                directions[v].update({side} if u == source else directions[u])
    assert set(rosters) == {u for u, d in depth.items() if d <= radius}
    return depth, directions


def read(data):
    charts = {int(u): row for u, row in data["charts"].items()}
    source = data["source"]
    depth, directions = chart_distances(charts, source, data["radius"])
    # Independently check exact physical contact distances for the inner
    # sphere. The larger survey uses the working chart of the bounded run.
    physical = run_path(str(HERE.parents[1] / "photon/path_parity/read.py"))["peers"]
    ideal = {source: 0}
    wave = {source}
    for d in range(1, 13):
        wave = {v for u in wave for v in physical(u)} - ideal.keys()
        ideal.update(dict.fromkeys(wave, d))
    assert ideal == {u: d for u, d in depth.items() if d <= 12}
    assert 865 in data["collectors"] and 605 not in data["collectors"]
    for u in (776, 870):
        assert 865 in physical(u) and None in charts[u][0]
    assert 605 in physical(580) and None in charts[580][0]
    entries = {}
    bilateral = defaultdict(lambda: [[], []])
    for u, (doors, slots) in charts.items():
        key = str(u)
        on = bytes.fromhex(data["marked"][key])
        off = bytes.fromhex(data["erased"][key])
        lengths = bytes.fromhex(data["increments"][key])
        assert len(lengths) == data["services"] and sum(lengths) == len(on)
        assert off == bytes(w & ~8 for w in on)
        local = []
        offset = 0
        for service, n in enumerate(lengths, 1):
            for w in on[offset : offset + n]:
                op = w & 7
                incoming = op >= 3
                v = slots[op - 3] if incoming else doors[op]
                local.append((service, v, incoming, w >> 3))
                if v in charts:
                    edge = (v, u) if incoming else (u, v)
                    bilateral[edge][int(incoming)].append((service, w >> 3))
            offset += n
        entries[u] = local
    assert all(issues == receipts for issues, receipts in bilateral.values())

    delays = Counter()
    pilot_errors = Counter()
    calibrated = Counter()
    failures = []
    pilot_only = Counter()
    examples = {}
    ages = defaultdict(set)
    rows = {}
    for u, local in entries.items():
        d = depth[u]
        if not d:
            continue
        arrivals = [(t, v, mark) for t, v, credit, mark in local if credit]
        rank = next(i for i, (_, _, mark) in enumerate(arrivals) if mark & 1)
        service, payer, _ = arrivals[rank]
        assert service >= d
        delays[service - d] += 1
        outward = [v for v in charts[u][0] if v is not None and depth.get(v) == d + 1]
        eligible = [v for v in charts[u][1] if v is not None and depth[v] == d - 1]
        assert eligible
        if not outward:
            rows[u] = (d, service, rank + 1, None, None, None)
            continue
        pilot = min(outward)
        first = eligible[0]
        slot = charts[u][1].index(first)
        turn = (d + 1) // 2
        before = sum(v == pilot for _, v, _ in arrivals[:rank])
        forecast = turn - 1 + int(charts[u][1].index(pilot) < slot)
        # These full-turn checks count only the fixed neighbour's payments,
        # irrespective of source payload. Issuing services alternate lanes.
        early = Counter(t for t, v, _ in arrivals if v == pilot and t <= d)
        due = range(1 if d % 2 else 2, d + 1, 2)
        regular = all(early[t] == 1 for t in due)
        calibrated[(d <= 12, regular)] += 1
        matched = (
            payer == first
            and rank + 1 == 3 * (turn - 1) + slot + 1
            and before == forecast
        )
        pilot_errors[(d <= 12, matched)] += 1
        pilot_only[(d <= 12, before == forecast)] += 1
        if d <= 12 and not matched:
            failures.append(
                (
                    u,
                    d,
                    rank + 1,
                    3 * (turn - 1) + slot + 1,
                    payer,
                    first,
                    pilot,
                    before,
                    forecast,
                    regular,
                )
            )
        rows[u] = (d, service, rank + 1, pilot, before, forecast)
        if d <= 12:
            assert service == d
            ages[d].add(before)
        # Keep one physical station on each unambiguous initial direction.
        if d == 12 and len(directions[u]) == 1:
            side = next(iter(directions[u]))
            if side not in examples or u < examples[side]:
                examples[side] = u
    assert sum(d <= 12 for d, *_ in rows.values()) == 234
    assert all(rows[u][3] is not None for u in rows if depth[u] <= 12)
    assert set(examples) == {0, 1, 2}
    late = max(rows, key=lambda u: (rows[u][1] - rows[u][0], -u))
    assert len(rows) == 1864 and delays == {0: 1771, 2: 79, 4: 10, 6: 4}
    assert pilot_only[True, True] == 232 and pilot_errors[True, True] == 230
    assert {f[0] for f in failures} == {776, 783, 869, 870}
    assert rows[580] == (22, 28, 19, 583, 8, 10)

    print("Native receipt delays beyond shortest depth:", sorted(delays.items()))
    print(
        "Pilot and payer/credit forecasts (inner,matched):",
        sorted(pilot_errors.items()),
    )
    print("One pilot each due turn (inner,regular):", sorted(calibrated.items()))
    print("Independent pilot forecasts:", sorted(pilot_only.items()))
    print("Inner misses, actual/forecast credit, payer, pilot counts:", failures)
    for side, u in sorted(examples.items()):
        print("Depth-12 single direction", side, "receiver", u, rows[u])
    print("Most delayed, lowest address", late, rows[late])
    print(
        "Inner pilot readings before first source bit:",
        [(d, sorted(v)) for d, v in sorted(ages.items())],
    )
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    read(json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes())))
