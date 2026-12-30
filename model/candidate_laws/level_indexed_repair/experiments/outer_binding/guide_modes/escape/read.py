"""Reconstruct every free route and every priced fork from the bilateral words."""

from collections import Counter, deque
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARMS = ("open", "closed", "return", "closedReturn", "spectator", "misdirect")
EXPECTED = {
    3: (
        (13, 0, 13, 0, 15, 5, 13, 5, 13, 0, 13, 0),
        (13, 0, 13, 0, 15, 5, 13, 5, 13, 0, 13, 0),
    ),
    202: ((5, 0, 3, 0, 5, 2, 3, 0, 5, 0, 5, 0), (5, 0, 4, 0, 5, 2, 4, 2, 5, 0, 5, 0)),
}


def trace(words, chart, start):
    tapes = {int(key): deque(bytes.fromhex(w)) for key, w in words.items()}
    path = [start]
    while tapes.get(path[-1]):
        u = path[-1]
        out = tapes[u].popleft()
        assert out < 3
        v = chart[u][0][out]
        inc = tapes[v].popleft()
        assert 3 <= inc <= 5 and chart[v][1][inc - 3] == u
        path.append(v)
    assert not any(tapes.values())
    return path


def prefix(a, b, station):
    if station in a:
        assert b[: a.index(station) + 1] == a[: a.index(station) + 1]
    else:
        assert a == b


def verify(level, data):
    chart = {int(k): v for k, v in data["chart"].items()}
    home, remote, barrier, leaf = (
        data[k] for k in ("source", "remote", "barrier", "leaf")
    )
    line = data["path"]
    index = line.index(barrier)
    assert home == line[19] and remote == line[index - 1]
    neighbours = chart[barrier][0]
    assert neighbours[(neighbours.index(remote) + 1) % 3] == leaf
    assert neighbours[(neighbours.index(leaf) + 1) % 3] == line[index + 1]
    pockets = {data["pocket"], data["leftPocket"]}
    active = set(line) | pockets
    # The occupied line plus both original pockets has no bypass around the barrier.
    assert (
        leaf not in active
        and data["wrong"] not in active
        and data["spectator"] not in active
    )
    for i, u in enumerate(line):
        expected = set(line[max(i - 1, 0) : i]) | set(line[i + 1 : i + 2])
        if i == 11:
            expected.add(data["leftPocket"])
        if i == 19:
            expected.add(data["pocket"])
        assert set(chart[u][0]) & active == expected
    assert set(chart[data["pocket"]][0]) & active == {home}
    assert set(chart[data["leftPocket"]][0]) & active == {line[11]}
    parent = json.loads(
        gzip.decompress((HERE.parent / f"level{level}.json.gz").read_bytes())
    )
    ids = parent["cases"]["4/pulse+4"]["flights"]
    library = data["books"]
    cases = data["cases"]
    assert set(map(int, cases)) == set(range(1, 65)) | set(range(2049, 2113))
    metrics = Counter()
    first = {}
    for n in sorted(map(int, cases)):
        row = cases[str(n)]
        assert library[row["blank"]] == {}
        original = {str(parent["sites"][u]): w for u, w in parent["books"][ids[n - 1]]}
        assert library[row["open"]] == original
        routes = {name: trace(library[row[name]], chart, home) for name in ARMS}
        prefix(routes["open"], routes["return"], leaf)
        prefix(routes["closed"], routes["closedReturn"], leaf)
        prefix(routes["open"], routes["closed"], data["pocket"])
        prefix(routes["return"], routes["closedReturn"], data["pocket"])
        prefix(routes["open"], routes["misdirect"], leaf)
        prefix(routes["open"], routes["spectator"], data["spectator"])
        for name, path in routes.items():
            assert len(path) > 1
            if remote not in path:
                continue
            block = n >= 2049
            metrics[block, name, "apart"] += 1
            if home not in path[path.index(remote) + 1 :]:
                continue
            assert name in ("return", "closedReturn")
            metrics[block, name, "return"] += 1
            if block and name not in first:
                first[name] = n
                end = path[-1]
                expected = {
                    "resident": {home: 1},
                    "released": {home: 0},
                    "apart": {home: 1, remote: 0},
                    "reattach": {home: 0, remote: 1},
                    "final": {home: 1, remote: 1, end: 1},
                    "beforeExit": {end: 2},
                }
                cuts = row[name + "Costs"]
                assert set(cuts) == set(expected)
                for stamp, prices in cuts.items():
                    assert {int(u): a["price"] for u, a in prices.items()} == expected[
                        stamp
                    ]
                    for u, report in prices.items():
                        assert len(trace(report["words"], chart, int(u))) == 2
        for key in row:
            assert key in (*ARMS, "blank") or (
                key.endswith("Costs") and first.get(key[:-5]) == n
            )
    assert first == dict.fromkeys(
        ("return", "closedReturn"), 2050 if level == 3 else 2052
    )
    for i, block in enumerate((False, True)):
        observed = tuple(
            metrics[block, k, t] for k in ARMS for t in ("apart", "return")
        )
        assert observed == EXPECTED[level][i]
        print(
            level,
            "held" if block else "first",
            dict(zip(ARMS, zip(observed[::2], observed[1::2]))),
        )
    print(level, "first held paid cuts", first)


if __name__ == "__main__":
    assert __debug__
    raw = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(raw) == {"3", "202"}
    for level in (3, 202):
        verify(level, raw[str(level)])
