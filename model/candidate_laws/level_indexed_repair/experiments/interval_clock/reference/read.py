"""Identify the preparation, turn and exit by paired original tickets."""

from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path


def load():
    raw = gzip.decompress(Path(__file__).with_name("books.json.gz").read_bytes())
    data = json.loads(raw)
    assert data["law"] == "level_indexed_repair/0.1"
    assert (data["level"], data["placement"], data["seed"]) == (1, 1, 1477)
    return data


def trace(roster, grants, frames):
    """Only one grant moves at once. Follow a paid issue to its exact receipt."""
    paths, previous = [], {}
    for u, frame in zip(grants, frames, strict=True):
        notes = {station: iter(bytes.fromhex(raw)) for station, raw in frame}
        assert len(notes) == len(frame)
        path = [u]
        while True:
            side = next(notes[u], None)
            if side is None:
                break
            assert 0 <= side < 3
            if u in previous:
                assert side == (previous[u]+1) % 3
            previous[u] = side
            v = roster[u][0][side]
            receipt = next(notes[v])
            assert 3 <= receipt < 6 and roster[v][1][receipt-3] == u
            path.append(v)
            u = v
        assert all(next(it, None) is None for it in notes.values())
        paths.append(path)
    return paths


def edges(paths):
    return Counter(pair for path in paths for pair in zip(path, path[1:]))


def read(data):
    ring, rim = data["ring"], data["rim"]
    roster = {int(u): row for u, row in data["roster"].items()}
    assert len(set(ring+rim)) == 12
    for i, u in enumerate(ring):
        out = roster[u][0]
        j = out.index(ring[i-1])
        assert out[(j+1) % 3] == ring[(i+1) % 6] and out[(j+2) % 3] == rim[i]
    counts = Counter()
    joint = Counter()
    turns = Counter()
    first = Counter()
    second = Counter()
    for a in range(6):
        x, z = ring[a-3], ring[a]
        target = ring[(a+1) % 6]
        def outcome(path):
            if path[-1] in rim:
                return (a-rim.index(path[-1])) % 6
            return "target" if path[-1] == target else "elsewhere"

        arms = data["shots"][str(a)]
        assert len(arms) == 729
        for setting, (zx, xz) in zip(product(range(3), repeat=6), arms, strict=True):
            e, follow = trace(roster, [z, x], zx)
            hand, after = trace(roster, [x, z], xz)
            assert edges([e, follow]) == edges([hand, after])
            counts["orders"] += 1
            counts["payments"] += len(e)+len(hand)+len(after)+len(follow)-4
            assert e[-1] in rim+[target] and hand[-1] in rim+[target]
            assert min(len(e), len(follow), len(hand), len(after)) >= 2
            j = roster[x][0].index(hand[1])
            # The chamber menu can prepare j in advance. Classify
            # by the first paid issue, then check that input setting.
            assert j == setting[a-3]
            k = outcome(e)
            first[a, k] += 1
            second[a, outcome(after)] += 1
            counts["different Z endpoints"] += after[-1] != e[-1]
            counts["different X issues"] += follow[1] != hand[1]
            if k in (0, 1, 2):
                counts["accepted"] += 1
                assert x not in e
                assert follow[1] == hand[1]
                joint[a, j, k] += 1
            # One local receipt for each subsequent issue on the first X
            # exposure. Only the initial payee is used for prediction.
            visits = [v for u, v in zip(hand, hand[1:]) if u == x]
            assert hand[-1] != x
            for r, v in enumerate(visits):
                assert v == roster[x][0][(j+r) % 3]
            turns[a, j, len(visits)-1] += 1
    return counts, first, second, joint, turns


def check():
    data = load()
    counts, first, second, joint, turns = read(data)
    assert counts == Counter({"orders": 4374, "payments": 36456, "accepted": 2106,
                              "different Z endpoints": 612, "different X issues": 162})
    for a in range(6):
        labels = (0, 1, 2, 3, 4, 5, "target")
        assert [first[a, k] for k in labels] == [243, 81, 27, 9, 3, 0, 366]
        assert [second[a, k] for k in labels] == [258, 83, 33, 17, 3, 14, 321]
        for j in range(3):
            assert [joint[a, j, k] for k in range(3)] == [81, 27, 9]
            assert sum(turns[a, j, r] for r in range(3)) == 243
        assert [sum(turns[a, j, r] for j in range(3)) for r in range(3)] == [567, 135, 27]
    for j in range(3):
        direct, shifted = 1, 1
        for a in range(6):
            direct *= joint[a, j, 0]
            shifted *= joint[a, j, 1]
        assert direct == 3**6 * shifted and shifted > 0
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
