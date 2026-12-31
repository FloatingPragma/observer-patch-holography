"""Forecast the joint readings from earlier bids and signed purchases."""

from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
PRE = run_path(str(HERE / "predict.py"))
LABELS = (2, 77, 81, 100, 112)
PAIR_BITS = (3, 5, 9, 17, 6, 10, 18, 12, 20, 24)


def passages():
    plan = json.loads((HERE / "forecast.json").read_bytes())["3"]
    old = {int(h): row for h, row in plan["paths"].items()}
    homes, pairs = PRE["classify"](old)
    buyers = sorted({h for i, j, _ in pairs for h in (i, j)})
    assert buyers == plan["timed"]
    books, roster, sink, stock, door = PRE["setup"](PRE["KEY"], 3, 96)
    result = {(h,): old[h] for h in homes}
    for i, j in combinations(buyers, 2):
        for order in ((i, j), (j, i)):
            here, turn = stock.copy(), door.copy()
            tracks = []
            for h in (*order, 2):
                track = PRE["LAB"]["local_route"](h, roster, sink, here, turn)
                assert here[h] and track[-1] != sink and not here[track[-1]]
                here[track[-1]] = 1
                for u in track[:-1]:
                    turn[u] = (turn[u] + 1) % 3
                tracks.append(track)
            result[order] = tracks
        assert result[i, j][-1] == result[j, i][-1]
    assert len(result) == 317
    return books, result


def first(tracks):
    path = tracks[-1]
    assert path.count(2) == 2 and path[-4:] == [2, 11, 24, 43]
    return tuple(path[:-3])


def receipts(books):
    return Counter({int(h): sum(t % 8 >= 3 for t in bytes.fromhex(w))
                    for h, w in books.items()})


def predict(tracks, prior, labels=LABELS):
    """One mobile grant at a time. No service dates or driver simulation."""
    seen = defaultdict(int, {h: 1 << k for k, h in enumerate(labels)})
    pages = defaultdict(dict)
    credit = prior.copy()
    witness = None
    route = first(tracks)
    assert route[1] == route[-2] == 9 and len(route) % 2 == 1
    assert all(2 not in stage for stage in tracks[:-1])
    for stage in (*tracks[:-1], route):
        assert {1, 4, 11, 22}.isdisjoint(stage)
        for h, v in zip(stage, stage[1:]):
            credit[v] += 1
            if v == 83 and witness is None:
                witness = h
            joined = seen[h] | seen[v]
            if joined != seen[v] and joined.bit_count() == 2:
                pages[v][joined] = (v, credit[v])
            seen[v] = joined
            for slot, stamp in pages[h].items():
                pages[v].setdefault(slot, stamp)
    assert witness in (56, 110, 114)
    return (len(route)//2, seen[2], tuple(sorted(pages[2].items()))), witness


def train(cases):
    lookup = {}
    for key, route in cases:
        assert lookup.setdefault(key, route) == route
    return lookup


def assess(rows):
    single = train((code, path) for order, ((code, _), path) in rows.items()
                   if len(order) == 1)
    assert len(single) == 30 and len(set(single.values())) == 26
    joint = train(row for order, row in rows.items() if order[0] <= order[-1])
    assert len(joint) == 78 and len(set(joint.values())) == 71
    tally = Counter()
    mistakes = []
    overlap = defaultdict(set)
    for order, ((key, answer), route) in rows.items():
        if order[0] <= order[-1]:
            overlap[key].add((answer, route))
        if len(order) > 1:
            forward = order[0] < order[1]
            lookup = single if forward else joint
            code = key if forward else (key, answer)
            if code not in lookup:
                result = "unlisted"
            elif lookup[code] == route:
                result = "match"
            else:
                result = "wrong"
                mistakes.append(order)
            tally["increasing" if forward else "decreasing", result] += 1
    assert set(mistakes) == {(114, 135), (114, 170)}
    assert tally == {("increasing", "unlisted"): 61, ("increasing", "match"): 28,
                     ("increasing", "wrong"): 2, ("decreasing", "match"): 81,
                     ("decreasing", "unlisted"): 10}
    conflicts = {tuple(sorted((a, b))) for pairs in overlap.values()
                 for (a, x), (b, y) in combinations(pairs, 2) if x != y}
    assert conflicts == {(56, 110), (56, 114), (110, 114)}
    return dict(tally)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    source, trials = passages()
    initial = receipts(source)
    forecasts = {k: (predict(t, initial), first(t)) for k, t in trials.items()}
    print(len(forecasts), assess(forecasts))
