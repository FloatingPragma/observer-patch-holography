"""Route the three stored occupations and two clock pulses to the same receiver."""

from collections import deque
from dataclasses import replace
from functools import cache
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "pairs/work"))
from transfer import MODES, PARENT, WELLS, chart, fly, guides, issue, launch, setup  # noqa: E402


@cache
def mount(isolated=False):
    original, receiver, _ = guides()
    hub = original[0][-2]
    joint = original[1][-3]
    mesh, _, _, parked, _ = setup(10, 0)
    taken = parked | {
        int(k)
        for row in PARENT["trials"].values()
        for frame in row["flight"]
        for k in frame
    }
    allowed = {
        2 * h + side
        for i, h in enumerate(mesh.names)
        for side in (0, 1)
        if mesh.active[2 * i + side]
    } - (taken - set(WELLS))
    edges = {s: sorted(v for v in chart(s) if v in allowed) for s in allowed}
    pilots = [v for v in chart(receiver) if v != hub]

    def path(start, goal, length, bans):
        available = allowed - bans
        distance = {goal: 0}
        todo = deque([goal])
        while todo:
            u = todo.popleft()
            for v in edges[u]:
                if v in available and v not in distance:
                    distance[v] = 1 + distance[u]
                    todo.append(v)

        def visit(trail):
            remaining = length + 1 - len(trail)
            u = trail[-1]
            if u == goal:
                return trail if remaining == 0 else None
            if distance.get(u, length + 1) > remaining:
                return None
            for v in edges[u]:
                if v in available and v not in trail:
                    selected = visit(trail + [v])
                    if selected:
                        return selected
            return None

        return visit([start])

    def outward(start, length, banned):
        def visit(trail):
            if len(trail) == length:
                return trail
            for v in edges[trail[-1]]:
                if v not in banned and v not in trail:
                    route = visit(trail + [v])
                    if route:
                        return route
            return None

        trail = visit([start])
        return [*reversed(trail), receiver] if trail else None

    fast = original[1]
    for middle_length in (10, 12):
        forbidden = set(fast) | set(WELLS) | set(pilots)
        mid_start = path(WELLS[0], hub, middle_length - 1, forbidden - {WELLS[0], hub})
        if not mid_start:
            continue
        middle = mid_start + [receiver]
        for slow_length in (17, 19, 21):
            banned = forbidden | set(middle)
            slow_start = path(
                WELLS[2], joint, slow_length - 2, banned - {WELLS[2], joint}
            )
            if not slow_start:
                continue
            slow = slow_start + [hub, receiver]
            banned.update(slow)
            for early, late in (pilots, pilots[::-1]):
                if isolated:
                    doors = chart(early)
                    sink = doors[(doors.index(receiver) + 1) % 3]
                    if sink in banned or sink not in allowed or sink in pilots:
                        continue
                    late_path = outward(late, middle_length + 3, banned | {sink})
                    if late_path:
                        early_path = outward(early, 6, banned | {sink} | set(late_path))
                        if early_path:
                            return (
                                [middle, fast, slow],
                                [early_path, late_path],
                                receiver,
                            )
                    continue
                early_path = outward(early, 6, banned)
                if early_path:
                    late_path = outward(
                        late, middle_length + 3, banned | set(early_path)
                    )
                    if late_path:
                        return [middle, fast, slow], [early_path, late_path], receiver
    raise RuntimeError("No fully separated clock paths on the commissioned collar.")


@cache
def mounting(wide, priority, isolated=False):
    mesh, loc, ring, _, _ = setup(wide, priority)
    signals, pilots, receiver = mount(isolated)
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    directions = {}
    for route in [*signals, *pilots]:
        for u, v in zip(route, route[1:]):
            assert directions.setdefault(u, v) == v
    for u, v in directions.items():
        assert stock[loc(u)] == 0
        stock[loc(u)] = int(u not in WELLS)
        hand[loc(u)] = chart(u).index(v)
        assert mesh.near[loc(u), hand[loc(u)]] == loc(v)
    hand[loc(receiver)] = chart(receiver).index(pilots[0][-2])
    return replace(mesh, stock=stock, hand=hand), loc, ring


def acquire(wide, isolated=False):
    signals, refs, receiver = mount(isolated)
    rosters = [{}, {}]
    rows = {}
    for priority, roster in enumerate(rosters):
        base, loc, ring = mounting(wide, priority, isolated)
        for short in (0, 1):
            for pilots in (0, 1):
                for mode in MODES:
                    prefix = "pilots" if mode.startswith("standard") else mode
                    opening = launch(ring, short, pilots, prefix)
                    if mode.startswith("standard"):
                        opening.append(WELLS[int(mode[-1]) // 2])
                    bank, flight = fly(base, loc, opening, roster)
                    assert (
                        flight
                        == PARENT["trials"][f"{priority}/{short}/{pilots}/{prefix}"][
                            "flight"
                        ]
                    )
                    assert (
                        not bank.credit[loc(receiver)] and not bank.debit[loc(receiver)]
                    )
                    queries = {}
                    clock_settings = [
                        ("long", [refs[0][0], refs[1][0]]),
                        ("short", [refs[0][0], refs[1][6]]),
                        ("dark", []),
                    ]
                    if isolated:
                        clock_settings += [
                            ("early", [refs[0][0]]),
                            ("late", [refs[1][0]]),
                        ]
                    for setting, sources in clock_settings:
                        grants = [loc(v) for v in (*WELLS, *sources)]
                        _, queries[setting] = issue(bank, grants, roster)
                    rows[f"{priority}/{short}/{pilots}/{mode}"] = dict(
                        flight=flight, queries=queries
                    )
    return dict(
        signals=signals, pilots=refs, receiver=receiver, rosters=rosters, rows=rows
    )


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--isolated", "--record"}:
        raise SystemExit(
            "Use --isolated for the echo-free clock and --record to save a missing archive."
        )
    isolated = "--isolated" in sys.argv
    data = acquire(13, isolated)
    assert data == acquire(15, isolated)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / ("isolated.json.gz" if isolated else "books.json.gz")
    if "--record" in sys.argv and not archive.exists():
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(archive.read_bytes())
    queries = sum(len(row["queries"]) for row in data["rows"].values())
    print(
        f"{len(data['rows'])} original flights and {queries} clock queries agree on both collars."
    )
