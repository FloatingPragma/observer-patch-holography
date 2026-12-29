"""Filter hidden launches by the exact outside journals of a continuing chamber."""

from collections import Counter
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LAB = HERE.parents[1] / "return_clock/continuing_calibration"
OLD = runpy.run_path(str(LAB / "forecast.py"))
load = OLD["load"]


def advance(doors, hand, source, outside, ring, roster, collectors):
    """Match one extra unit. No inside record or final hand enters the filter."""
    cursor = {u: 0 for u in outside}
    ready = list(hand)
    ticks = [0] * 6
    u = ring[source]
    while True:
        if u in ring:
            i = ring.index(u)
            v = doors[i][ready[i]]
            ready[i] = (ready[i] + 1) % 3
        else:
            if cursor[u] == len(outside[u]):
                break
            b = outside[u][cursor[u]]
            if b >= 3:
                return None
            cursor[u] += 1
            v = roster[str(u)][0][b]
        if v in collectors:
            break
        if v in ring:
            ticks[ring.index(v)] += 1
        else:
            if cursor.get(v, 0) >= len(outside.get(v, b"")):
                return None
            b = outside[v][cursor[v]]
            if b < 3 or roster[str(v)][1][b - 3] != u:
                return None
            cursor[v] += 1
        u = v
    if any(cursor[k] != len(words) for k, words in outside.items()):
        return None
    return tuple(ready), tuple(ticks)


def first(doors, hand, source, ring):
    """Clocks through the first outward payment only. No exterior data."""
    ready = list(hand)
    ticks = [0] * 6
    v = ring[source]
    while v in ring:
        i = ring.index(v)
        v = doors[i][ready[i]]
        ready[i] = (ready[i] + 1) % 3
        if v in ring:
            ticks[ring.index(v)] += 1
    return v, tuple(ticks)


def clocks(path, ring):
    return tuple(path[1:].count(u) for u in ring)


def readout(data, collectors):
    ring, rim, roster = data["ring"], data["rim"], data["roster"]
    doors = [roster[str(u)][0] for u in ring]
    assert len(set(ring + rim)) == 12
    for i, row in enumerate(doors):
        assert set(row) == {rim[i], ring[i - 1], ring[(i + 1) % 6]}
    outside = [
        {int(u): bytes.fromhex(words) for u, words in f.items() if int(u) not in ring}
        for f in data["frames"]
    ]

    def match(j, hand, source):
        return advance(doors, hand, source, outside[j], ring, roster, collectors)

    hands = set(product(range(3), repeat=6))
    sizes, forecast, complete = [], [], []
    for j, s in enumerate(data["sources"]):
        if j >= 7:
            assert len(hands) == 1
            forecast.append((j, first(doors, next(iter(hands)), s, ring)))
        readings = [m for h in hands if (m := match(j, h, s)) is not None]
        assert readings
        hands = {h for h, _ in readings}
        sizes.append(len(hands))
        if j >= 7:
            assert len(readings) == 1
            complete.append(readings[0][1])
        if j == 47:
            anchor, = hands
    assert len(data["sources"]) == len(outside) == 72
    return sizes, forecast, complete, anchor, match


def audit(data, collectors, forecast, complete):
    # Scoring only. Join both ends of each actual contact to recover the paid path.
    ring = data["ring"]
    paths = [
        OLD["flight"](frame, data["roster"], ring[s], collectors)
        for s, frame in zip(data["sources"], data["frames"], strict=True)
    ]
    assert [clocks(p, ring) for p in paths[7:]] == complete
    for j, (catcher, counts) in forecast:
        path = paths[j]
        k = next(i for i, v in enumerate(path) if v not in ring)
        assert path[k] == catcher and clocks(path[:k], ring) == counts
    return paths


def histories(anchor, match):
    """Keep the possible clocks and launch identities without reading their values."""
    hands = {anchor}
    layers = []
    for j in range(48, 72):
        layer = [
            (h, s, *m) for h in hands for s in range(6)
            if (m := match(j, h, s)) is not None
        ]
        layers.append(layer)
        hands = {end for _, _, end, _ in layer}
    return layers


def restrict(layers, selected, ticks, modulus=None):
    """Accept an entire reading, or only its phase, at each selected observer."""
    subset = [i for i in range(6) if selected & (1 << i)]
    filtered = []
    for layer, actual in zip(layers, ticks, strict=True):
        filtered.append([
            e for e in layer
            if all((e[3][i] - actual[i]) % modulus == 0 if modulus
                   else e[3][i] == actual[i] for i in subset)
        ])
    return filtered


def count(layers):
    # Forward multiplicities and backward viability. A tied prefix can die later.
    ways = {layers[0][0][0]: 1}
    past = []
    for layer in layers:
        past.append(ways)
        after = Counter()
        for h, _, end, _ in layer:
            if h in ways:
                after[end] += ways[h]
        ways = after
    viable = set(ways)
    answers = []
    for layer, start in reversed(list(zip(layers, past, strict=True))):
        edges = [e for e in layer if e[0] in start and e[2] in viable]
        assert edges
        answers.append((len({e[1] // 3 for e in edges}), len({e[3] for e in edges})))
        viable = {e[0] for e in edges}
    return sum(ways.values()), len(ways), tuple(reversed(answers))


def panels(layers, ticks, modulus):
    rows = []
    for mask in range(64):
        n, _, answers = count(restrict(layers, mask, ticks, modulus))
        rows.append((mask, n, sum(s == 1 for s, _ in answers), sum(t == 1 for _, t in answers)))
    return rows


def examine():
    data = load(LAB / "books.json.gz")
    collectors = set(load(LAB / "tasks.json.gz")["collectors"])
    sizes, forecast, complete, anchor, match = readout(data, collectors)
    paths = audit(data, collectors, forecast, complete)
    layers = histories(anchor, match)
    print("Hand counts", sizes[:10], "forecasts", len(forecast))
    print("All credits, last block, first exits", sum(map(sum, complete)),
          sum(map(sum, complete[-24:])), sum(sum(c) for j, (_, c) in forecast if j >= 48))
    print("Unknown sources", count(layers))
    for mode in (None, 3):
        rows = panels(layers, complete[-24:], mode)
        print(mode, "fully resolved", [r for r in rows if r[1] == 1],
              "signs", [r for r in rows if r[2] == 24], "all", rows[-1])
    return data, paths, layers, complete[-24:]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    examine()
