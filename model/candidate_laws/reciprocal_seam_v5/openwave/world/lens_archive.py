"""Complete small contact balls and the actual predecessors of the contact-10 test."""

import json
import sys
from bisect import bisect_left
from collections import Counter, deque
from hashlib import sha256
from pathlib import Path

import numpy as np

from . import frames, stress
from .records import assess, glue, stream

DATA = Path(__file__).with_suffix(".json")
RADII = {1118: 3, 1115: 3, 1112: 4, 1114: 4}
BASE = stress.BASE


def ball(read, centre, radius):
    """Every gateway of every strict interior vertex. Retain the last shell too."""
    q, distance = deque([(centre, 0)]), {}
    while q:
        x, d = q.popleft()
        if x in distance:
            continue
        distance[x] = d
        links = read(x)
        if d < radius:
            q.extend((y, d + 1) for y, rank in links.items() if rank)
    return distance


def links(row):
    raw = bytes.fromhex(row[3])
    return {
        h: int.from_bytes(raw[i : i + 2], "little")
        for h, i in zip(row[2], (8, 10, 12), strict=True)
    }


def extract(folder=stream.DEFAULT.parent, *, radii=None):
    """Optional indexed reads on the mounted run. No scan of a full material array."""
    assert sha256((folder / "manifest.json").read_bytes()).hexdigest() == stream.PIN

    def table(name, fmt, width):
        return np.memmap(folder / "material" / name, fmt, "r").reshape(-1, width)

    keys = table("keys.u64", "<u8", 1)[:, 0]
    adj = table("neighbors.u32", "<u4", 3)
    rows = table("rows.u8", "u1", 48)
    start = table("visits.u8", "u1", 12)
    field = table("electric.i8", "i1", 8)
    join = np.memmap(
        folder.parents[1] / "receiver-analysis/v5-matched.bin", stream.ROW, "r"
    )
    chosen = {}

    def read(x):
        if x not in chosen:
            key = BASE + x
            i, j = bisect_left(keys, key), bisect_left(join["k"], key)
            assert keys[i] == join[j]["k"] == key
            chosen[x] = [
                x,
                i,
                [int(keys[h]) - BASE for h in adj[i]],
                rows[i, :14].tobytes().hex(),
                int(start[i, 0]),
                field[i, :3].tolist(),
                j,
                join[j].tobytes().hex(),
            ]
        return links(chosen[x])

    for h, r in (RADII if radii is None else radii).items():
        ball(read, h, r)
    return {
        "manifest": stream.PIN,
        "join": assess.HASH,
        "base": BASE,
        "columns": [
            "home",
            "index",
            "neighbours",
            "row14",
            "start",
            "field3",
            "join_index",
            "joined",
        ],
        "rows": sorted(chosen.values()),
    }


def records():
    data = json.loads(DATA.read_bytes())
    assert data["manifest"] == stream.PIN and data["join"] == assess.HASH
    assert (
        sha256((stream.ROOT / "manifest.json").read_bytes()).hexdigest() == stream.PIN
    )
    assert data["base"] == BASE
    return {r[0]: r for r in data["rows"]}


def ldc(rows):
    """Use the official reconstruction and feed world/verify_ldc.mjs."""
    v = np.frombuffer(b"".join(bytes.fromhex(r[7]) for r in rows.values()), stream.ROW)
    assert v["k"].tolist() == [BASE + h for h in rows]
    args = (
        v["c"].astype(int),
        v["b"].astype(int),
        [(1 + d) // 2 for d in stream.decode(v)[:3]],
        glue.signs((v["reports"] >> 10) & 3, (v["reports"] >> 14) & 3),
    )
    x = glue.chart(*args)
    y = glue.wide(x, *args, 1674)
    a = glue.ORIGINS.copy()
    b = a.copy()
    b[4:, 2] -= 1670
    points, views = [], []
    for i, r in enumerate(v):
        h = assess.record(r)
        assert h["load"] == bytes.fromhex(rows[h["key"] - BASE][3])[0]
        points.append(
            [
                h["key"],
                h["load"],
                h["versions"],
                h["ports"],
                [*x[:, i].tolist(), int(y[2, i])],
            ]
        )
    counts = np.array([p[2] for p in points])
    for chart in range(4):
        pts, anchors = (x.T, a) if chart < 2 else (y.T, b)
        axis = chart % 2 + 1
        for j, anchor in enumerate(anchors):
            coords = frames.coordinates(pts - anchor, axis)
            restored = frames.recover(coords, counts[:, j], j < 4, axis) + anchor
            assert np.array_equal(restored, pts)
            assert np.array_equal(
                abs(restored[:, None, :] - anchors).max(axis=2), counts
            )
            views.append(
                {BASE + k: t for k, t in zip(rows, coords.tolist(), strict=True)}
            )
    return {
        "panel": list(map(int, stream.PANEL)),
        "manifest": stream.PIN,
        "rows": points,
        "anchors": [[*p.tolist(), int(b[i, 2])] for i, p in enumerate(a)],
        "views": views,
    }


def predecessors(rows, late=False, exterior=False):
    """Close the guard, both-end boundary and target under earlier local services."""
    done = set()

    def include(u, v):
        d = links(rows[u])[v]
        assert d and links(rows[v])[u] == d
        edge = (d, min(u, v), max(u, v))
        if edge not in done:
            done.add(edge)
            for x in (u, v):
                for y, t in links(rows[x]).items():
                    if 0 < t < d:
                        include(x, y)

    for edge in ((790, 1113), (785, 1106), (785, 796), (1106, 1107), (1118, 1119)):
        include(*edge)
    if late:
        include(1117, 1119)
    if exterior:
        include(790, 796)
    return sorted(done)


def replay(rows, late=False, exterior=False):
    """Exact weights in units of 1/256. Every odd visit costs one fair bit."""
    assert not (late and exterior)
    ordered = predecessors(rows, late, exterior)
    assert [d for d, _, _ in ordered] == [3, 6, 7, 8, 9, 15, 16, 19] + (
        [20] if late or exterior else []
    )
    sites = sorted({x for _, u, v in ordered for x in (u, v)})
    start = [rows[x][4] for x in sites]
    edges = [(sites.index(u), sites.index(v)) for _, u, v in ordered]
    total = 0
    for (word, field, tape), z in stress.law.primary(
        start, edges, [0] * len(edges)
    ).items():
        assert all(a in (1, 2) and b in (1, 2) for _, _, a, b, _ in tape)
        weight = 256 >> sum(a != b for _, _, a, b, _ in tape)
        assert weight and abs(abs(z) ** 2 - weight / 256) < 1e-14
        total += weight
        border = sum(tape[j][i] == 1 for j in (3, 4, 6) for i in (2, 3))
        yield dict(zip(sites, word, strict=True)), field, tape, border, weight
    assert total == 256


def counts(rows, late=False):
    public = Counter()
    for stocks, field, tape, border, weight in replay(rows, late):
        if field[2] == 3:
            public[border, tape[7][2:4], field[7], (stocks[1118], stocks[1119])] += (
                weight
            )
    return public


def exterior_counts(rows):
    """Read the load at 796 on entry to its next service after contact 11."""
    assert sorted(d for d in links(rows[796]).values() if d) == [9, 20, 35]
    assert links(rows[796])[799] == 35
    bins = Counter()
    for stocks, field, tape, border, weight in replay(rows, exterior=True):
        x = int(tape[4][2] == 1)
        z = int(stress.law.LOADS[stocks[796]] == 1)
        guard = int(field[2] == 3)
        target = int(tape[7][2:4] == (1, 1))
        bins[x, border, z, guard, target] += weight
    return bins


if __name__ == "__main__":
    rows = records()
    if "--ldc" in sys.argv:
        print(json.dumps(ldc(rows)))
    else:
        for h, r in RADII.items():
            print(h, r, sorted(ball(lambda k: links(rows[k]), h, r)))
        print(predecessors(rows), counts(rows))
        print(exterior_counts(rows))
