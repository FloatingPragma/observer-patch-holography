"""Equal passage counts with different edge multiplicities on one clock."""

from collections import Counter
from itertools import islice
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "route.py"))
C, G, R = T["C"], T["G"], T["R"]
RINGS = ((197, 198, 193, 768, 775, 770), (774, 769, 896, 903, 898, 773))
X = (0, 1, 2, 1, 2, 3, 4, 3, 4, 5, 0)
Y = (0, 1, 2, 3, 4, 5, 4, 3, 2, 1, 0)


def forecast(leg, k, channels):
    """Use only the anchored local rotations and directed exits on their cycles."""
    waits = []
    for h, (u, v) in enumerate(zip(leg, leg[1:])):
        if u not in channels:
            waits.append(0)
            continue
        reader, word = channels[u]
        j = k + sum(waits) + (h-reader % 2)//2
        waits.append(next(i for i in range(3) if (u, v) in word[(j+i) % len(word)]))
    return tuple(waits)


def visible(books, ring, doors):
    """A regular neighbour supplies each station on the two circuits."""
    regular = G["SUPPLY"]-{32}
    for u in ring:
        v = next(v for v in doors[u] if v in regular)
        # One initial service may lack a paid input. Only use the later window.
        rows = list(islice(R["blocks"](books, u, True), 1, 240))
        assert len(rows) == 239 and all(v in got and sent for got, sent in rows)


def compare(books, shared, doors, ring, scores):
    visible(books, ring, doors)
    reader = ring[0]
    root = G["ANCHOR"]-1
    bits = C["presence"](books[reader], reader, G["PAYERS"][reader], G["TURNS"])
    calibration = C["calibrate"](bits, root)
    positions = C["table"](calibration)
    # Only the on-circuit word forecasts waits. The other dates both marks alone.
    source = ring[-1]
    other, = (u for u in calibration if u != source)
    clock = {other: calibration[other]}
    dial = C["table"](clock)
    channels = T["learn"](doors, {reader: {source: calibration[source]}})
    dispatch, incoming = T["index"]({u: books[u] for u in ring})
    walks = [tuple(ring[i] for i in w) for w in (X, X[::-1], Y)]
    contrasts, directions = set(), set()
    for k in range(1, G["HOLD"]+1):
        times, skipped = [], []
        start = C["read"](bits, clock, root+k, dial)
        for walk in walks:
            planned = forecast(walk, k, channels)
            _, home, waits, _ = T["follow"](walk, root+k, dispatch, incoming, shared)
            assert root+k < home < 240 and planned == waits
            mark = C["read"](bits, calibration, home, positions)
            duration = (mark-k) % len(positions)
            assert duration == home-root-k
            assert duration-sum(waits) == 5
            stop = C["read"](bits, clock, home, dial)
            assert (stop-start-5-sum(planned)) % len(dial) == 0
            misplaced = forecast(walk, k+1, channels)
            scores["shifted"] += int((stop-start-5-sum(misplaced)) % len(dial) != 0)
            times.append(duration)
            skipped.append(sum(waits))
            scores["duration", duration] += 1
        x, back, y = times
        alternating = x+back-2*y
        directional = x-back
        scores["trials"] += 1
        scores["alternating"] += int(alternating != 0)
        scores["directional"] += int(directional != 0)
        contrasts.add(alternating)
        directions.add(directional)
        if any(skipped):
            skipped[next(i for i, count in enumerate(skipped) if count)] -= 1
            a, b, c = (t-w for t, w in zip(times, skipped))
            assert a+b-2*c != 0
            scores["lost_skip"] += 1
    scores["varying"] += int(len(contrasts) > 1)
    scores["varying_direction"] += int(len(directions) > 1)


def check():
    scores = {ring[0]: Counter() for ring in RINGS}
    for row in C["archive"]():
        doors = {int(h): tuple(pair[0]) for h, pair in row["contacts"].items()}
        for trial in row["trials"]:
            if trial["drop"] == 214:
                continue
            books, shared = R["tickets"](row, trial)
            for ring in RINGS:
                compare(books, shared, doors, ring, scores[ring[0]])
    return {r: dict(s) for r, s in scores.items()}


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
