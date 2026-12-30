"""Bracket far crests by causal paths to a separately enrolled observer."""

from collections import deque
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1]
OLD = run_path(str(SOURCE / "chronology/read.py"))
NEAR, MIDDLE, FAR = 64157, 62751, 62737


def bounds(past, future, beats):
    earlier = [n for n, v in enumerate(beats, 1) if v in past]
    later = [n for n, v in enumerate(beats, 1) if v in future]
    return (max(earlier), min(later)) if earlier and later else None


def dates(data, key):
    full = data["scans"][key + "/three"]
    blank = data["scans"][key + "/blank"]
    panel = {
        int(u): {"issues": sides, "payers": payers, "book": full[u]}
        for u, (sides, payers) in data["chart"].items()
    }
    before, after, _, close, _ = OLD["build"](panel)
    gap, _, delay = map(int, key.split("/")[-3:])
    near_dates = (1 + delay, 3 + delay, 3 + delay + gap)
    targets = []
    for t in near_dates:
        vertices = []
        for station, shift in ((NEAR, 0), (MIDDLE, 2), (FAR, 4)):
            v, amplitude = OLD["observation"](station, t + shift, close)
            if amplitude != 1:
                assert (
                    station == FAR and gap == 4 and delay == 1 and t == near_dates[-1]
                )
                assert amplitude == -1
                break
            vertices.append(v)
        for a, b in zip(vertices, vertices[1:]):
            assert b in OLD["reachable"](after, a)
        targets.append(
            (
                OLD["reachable"](before, vertices[2]),
                OLD["reachable"](after, vertices[2]),
            )
            if len(vertices) == 3
            else None
        )
    return panel, full, blank, targets


def candidates(panel, full, blank):
    excluded = set()
    for s in (NEAR, MIDDLE, FAR):
        excluded.update([s, *panel[s]["issues"]])
    # Nearest to the middle receiver by measured adjacency, then physical
    # address. Those choices are made on the training acquisition only.
    distance = {MIDDLE: 0}
    queue = deque([MIDDLE])
    while queue:
        s = queue.popleft()
        for v in panel[s]["issues"]:
            if v in panel and v not in distance:
                distance[v] = distance[s] + 1
                queue.append(v)
    for s in sorted(set(distance) - excluded, key=lambda u: (distance[u], u)):
        for payer in sorted(
            v for v in panel[s]["payers"] if v in panel and v not in excluded
        ):
            if full[str(s)] == blank[str(s)] and full[str(payer)] == blank[str(payer)]:
                yield s, payer


def dates_on_clock(station, payer, panel, targets):
    raw = bytes.fromhex(panel[station]["book"])
    incoming = 3 + panel[station]["payers"].index(payer)
    ticks = [(station, j) for j, w in enumerate(raw) if w % 8 == incoming]
    sends = bytes.fromhex(panel[payer]["book"])
    side = panel[payer]["issues"].index(station)
    assert [w // 8 for w in raw if w % 8 == incoming] == [
        w // 8 for w in sends if w % 8 == side
    ]
    return [bounds(*event, ticks) if event else None for event in targets]


def score():
    with gzip.open(HERE / "clocks.json.gz") as f:
        data = json.load(f)
    p, full, blank, events = dates(data, "2/0/0")
    for u, v in candidates(p, full, blank):
        if all(dates_on_clock(u, v, p, events)):
            break
    else:
        raise AssertionError(
            "No enrolled independent clock brackets all three far crests."
        )
    assert (u, v) == (62725, 63106)
    primary = {44: OLD["load"](HERE / "books.json.gz")}
    wide = OLD["load"](HERE / "wider.json.gz")
    result = {}
    for key in sorted({k.rsplit("/", 1)[0] for k in data["scans"]}):
        panel, live, dark, targets = dates(data, key)
        b = dates_on_clock(u, v, panel, targets)
        quiet = (live[str(u)] == dark[str(u)], live[str(v)] == dark[str(v)])
        assert quiet == (True, True)
        parts = key.split("/")
        gap, rev, delay = map(int, parts[-3:])
        for label, records in (("three", live), ("blank", dark)):
            row = (
                primary[44][key + "/" + label]
                if len(parts) == 3
                else wide[f"{parts[0]}/{rev}/{label}"]
            )
            for station, work in row["books"].items():
                if station in records:
                    assert work.startswith(records[station])
        third = (
            None
            if len(parts) == 3 and gap == 4 and delay
            else (5 + gap + delay, 8 + gap + delay)
        )
        assert b == [(3 + delay, 6 + delay), (5 + delay, 8 + delay), third]
        result[key] = b, quiet
    print("Witness and payer:", u, v)
    for k, r in result.items():
        print(k, *r)
    return u, v, result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    score()
