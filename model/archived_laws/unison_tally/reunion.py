"""A matched event calibration and a later same-home return."""

from collections import Counter
import json
from pathlib import Path
import sys
from .meters import require
from .impact import blinded


def held(pair, distances):
    """The first two matched events set the moving clock scale."""
    t, r = pair
    require(0 <= r < t, "null or spacelike calibration")
    scale = t * t - r * r
    return scale, [scale + x * x for x in distances]


def reunion(homes, ranges):
    # First return with a positive measured separation at an interior blink.
    # For two or three periods each interior event is next to a home event.
    for j in (2, 3):
        for i in range(j - 1):
            if homes[i] != homes[j]:
                continue
            r = max(ranges[i], ranges[j - 1])
            if r:
                return i, j, r


def read_track(track):
    count = Counter(tracks=1)
    times, ranges, _ = zip(*track["durations"])
    homes = [track["start"][1], *track["ends"]]
    k, pred = held((times[0], ranges[0]), ranges[1:])
    ok = pred == [t * t for t in times[1:]]
    if ok:
        count["both"] = 1
    if len(set(times)) != 1:
        count["changed"] = 1
        if ok:
            count["changed_right"] = 1
    if k == track["m2"]:
        count["agrees_mechanical"] = 1
    if track["clock"]:
        require(ok and k == track["m2"], "direct calibration")
    event = reunion(homes, ranges)
    if event is None:
        return count, None
    i, j, r = event
    home = sum(times[i:j])
    count["returns"] = 1
    if len(set(times[i:j])) > 1:
        count["unequal"] = 1
    # Hold the entire home duration out of the mechanical calculation.
    impulse = blinded(track["impact"])
    if impulse is None:
        count["singular"] = 1
        return count, None
    m2 = impulse[0][0]
    count["mechanical"] = 1
    gap = home * home - (j - i) ** 2 * m2 - 4 * r * r
    if gap < 0:
        count["violates"] = 1
    elif gap == 0:
        count["equal"] = 1
    else:
        count["strict"] = 1
    return count, (track["start"], homes[i], i, j, r, home, m2, gap)


def census(report):
    tally = {}
    for name, row in report.items():
        total = tally.setdefault(name.split("-")[0], Counter())
        for track in row["examples"]:
            c, x = read_track(track)
            total.update(c)
            if x:
                print(name, x)
    return tally


if __name__ == "__main__":
    print("Unison Tally with impacts. The final law remains open.")
    for dest in sys.argv[1:]:
        data = json.loads((Path(dest) / "report.json").read_text())
        print(dest, census(data))
