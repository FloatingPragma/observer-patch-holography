"""Audit a release component near B, with the archived opening and a fresh sharp test."""

import json
from bisect import bisect_left
from collections import Counter
from hashlib import sha256
from math import hypot, pi, sin
from pathlib import Path

import numpy as np

from ... import dynamics as law
from ..world import frames
from . import panel, selector

stream = panel.stream
DATA = Path(__file__).with_suffix(".json")


def locate(order, b):
    """Follow only the public local contact order. No terminal input."""
    m, other = (peer for _, peer in order[b])
    (first, k) = (peer for _, peer in order[m])
    left_wall = order[k][0][1]
    x = order[left_wall][0][1]
    (_, wall), (_, y) = order[x]
    (_, peer), (_, right_wall) = order[y]
    assert other != m and first == b and wall == left_wall and peer == x
    return k, left_wall, x, y, right_wall


def extract(folder=stream.DEFAULT.parent):
    """Optional eleven-home verification against the mounted v5 run and joint table."""
    assert sha256((folder / "manifest.json").read_bytes()).hexdigest() == stream.PIN

    def table(name, dtype, width):
        return np.memmap(folder / "material" / name, dtype, "r").reshape(-1, width)

    keys = table("keys.u64", "<u8", 1)[:, 0]
    adj = table("neighbors.u32", "<u4", 3)
    rows = table("rows.u8", "u1", 48)
    visits = table("visits.u8", "u1", 12)
    electric = table("electric.i8", "i1", 8)
    joint = np.memmap(
        folder.parents[1] / "receiver-analysis/v5-matched.bin", stream.ROW, "r"
    )
    selected = {}

    class Orders(dict):
        def __missing__(self, k):
            i, j = bisect_left(keys, k), bisect_left(joint["k"], k)
            assert keys[i] == joint[j]["k"] == k
            peers = list(map(int, keys[adj[i]]))
            selected[str(k)] = {
                "index": i,
                "neighbours": peers,
                "row": rows[i, :24].tobytes().hex(),
                "visits": visits[i].tobytes().hex(),
                "electric": electric[i].tobytes().hex(),
                "joined": [j, joint[j].tobytes().hex()],
            }
            self[k] = order(selected[str(k)])
            return self[k]

    by_home = Orders()
    _, *path = locate(by_home, stream.PANEL[4])
    selector.predecessors(by_home, path)
    return {"manifest": stream.PIN, "join": panel.assess.HASH, "homes": selected}


def order(row):
    ranks = panel.ranks(bytes.fromhex(row["row"]))
    return sorted((t, h) for t, h in zip(ranks, row["neighbours"], strict=True) if t)


def read():
    data = json.loads(DATA.read_bytes())
    assert data["manifest"] == stream.PIN and data["join"] == panel.assess.HASH
    assert (
        sha256((stream.ROOT / "manifest.json").read_bytes()).hexdigest() == stream.PIN
    )
    homes = {int(k): v for k, v in data["homes"].items()}
    joined = np.frombuffer(
        b"".join(bytes.fromhex(r["joined"][1]) for r in homes.values()), stream.ROW
    )
    assert joined["k"].tolist() == list(homes)
    versions = np.array([panel.assess.record(z)["versions"] for z in joined])
    args = (
        joined["c"].astype(int),
        joined["b"].astype(int),
        [(1 + d) // 2 for d in stream.decode(joined)[:3]],
        frames.glue.signs((joined["reports"] >> 10) & 3, (joined["reports"] >> 14) & 3),
    )
    primary = frames.glue.chart(*args)
    wide = frames.glue.wide(primary, *args, 1674)
    for pts, (_, anchors) in zip((primary.T, wide.T), frames.tables()[1], strict=True):
        for i, anchor in enumerate(anchors):
            for axis in (1, 2):
                coord = frames.coordinates(pts - anchor, axis)
                assert np.array_equal(
                    frames.recover(coord, versions[:, i], i < 4, axis) + anchor, pts
                )
        assert np.array_equal(abs(pts[:, None, :] - anchors).max(axis=2), versions)
    for record, home in zip(joined, homes.values(), strict=True):
        assert record["reports"] & 3 == bytes.fromhex(home["row"])[0]
    (b,) = joined["k"][versions[:, 4] == 0]
    orders = {k: order(row) for k, row in homes.items()}
    route = locate(orders, int(b))
    edges = selector.predecessors(orders, route[1:])
    # Read the successor on k's clock. Its other end is already covered.
    k = route[0]
    assert orders[k][0][1] == route[1]
    r, peer = orders[k][1]
    edges.append((r, min(k, peer), max(k, peer)))
    assert all(
        (s, min(i, j), max(i, j)) in edges
        for i in (k, peer)
        for s, j in orders[i]
        if s < r
    )
    return homes, route, sorted(edges)


def archived(homes, route, edges):
    """Verify the sharp terminals and the two actual trigger readings without a seed."""
    k, wall, x, y, end = route
    visited = {h: bytes.fromhex(r["visits"]) for h, r in homes.items()}
    word = {h: w[0] for h, w in visited.items()}
    for rank, a, b in edges:
        for i, j in ((a, b), (b, a)):
            row = homes[i]
            slot = row["neighbours"].index(j)
            if i == k and rank == order(row)[1][0]:
                guard = bytes.fromhex(row["row"])[4 + slot] & 3
            assert (rank, j) in order(row) and word[i] == visited[i][2 + slot]
            assert (
                bytes.fromhex(row["row"])[4 + slot] & 15
                == law.LOADS[word[i]] + 4 * law.LOADS[word[j]]
            )
        left, right = [
            visited[i][5 + homes[i]["neighbours"].index(j)] for i, j in ((a, b), (b, a))
        ]
        changes = [
            np.frombuffer(bytes.fromhex(homes[i]["electric"]), "i1")[
                homes[i]["neighbours"].index(j)
            ].item()
            for i, j in ((a, b), (b, a))
        ]
        assert changes[0] == -changes[1]
        assert any(
            (z.left, z.right, z.flux) == (left, right, changes[0])
            for z in law.write(word[a], word[b])
        )
        word[a], word[b] = left, right
        if {a, b} == {y, end}:
            terminal = changes[int(b == y)]
    assert all(word[h] == visited[h][1] for h in (wall, x, y, end))
    return guard, terminal, tuple(word[h] for h in (wall, x, y, end))


def fresh(homes, route, edges, colour):
    """Sum the public evidence and final alternative under every primary branch."""
    k, wall, x, y, end = route
    ids = sorted({a for _, i, j in edges for a in (i, j)})
    word = [bytes.fromhex(homes[h]["visits"])[0] for h in ids]
    word[ids.index(end)] = colour
    contacts = [(ids.index(i), ids.index(j)) for _, i, j in edges]
    states = law.primary(word, contacts, [0] * len(edges))
    seen = Counter()
    out = Counter()
    for (labels, links, tape), z in states.items():
        # The next input at k discloses the placement on k--wall.
        observer = ids.index(k)
        guard = next(
            r[2 + r[:2].index(observer)]
            for r in tape
            if observer in r[:2] and ids.index(wall) not in r[:2]
        )
        a, b = labels[ids.index(x)], labels[ids.index(y)]
        ready = tuple(law.LOADS[labels[ids.index(i)]] for i in (wall, x, y, end)) == (
            2,
            1,
            1,
            2,
        )
        y_flux = links[-1] if contacts[-1][0] == ids.index(y) else -links[-1]
        assert (guard == 1 and y_flux == 4) == (ready and law.Q[colour] == 1)
        if ready:
            assert a in (4, 5) and b == colour and links[-2] == 0

        count = round(64 * abs(z) ** 2)
        assert abs(count - 64 * abs(z) ** 2) < 1e-12
        out[guard, y_flux, a, b, ready] += count
        if guard == 1 and tape[-1][2 + contacts[-1].index(ids.index(y))] == 2:
            seen[(tuple(r[:4] for r in tape), ready)] += count
    assert len(seen) == 2 and list(seen.values()) == [8, 8]
    assert len({key[0] for key in seen}) == 1
    assert sum(out.values()) == 64
    return out


def rate(j, n):
    angle = hypot(pi / 4, j * j / 216)
    return ((pi / 4) / angle * sin(n * angle)) ** 2


if __name__ == "__main__":
    homes, route, edges = read()
    print(route, edges, archived(homes, route, edges))
    print(fresh(homes, route, edges, bytes.fromhex(homes[route[-1]]["visits"])[0]))
    print({j: [rate(j, n) for n in range(5)] for j in (1, 4)})
