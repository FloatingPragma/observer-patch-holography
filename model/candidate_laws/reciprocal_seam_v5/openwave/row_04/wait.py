"""One terminal charge on two nested releases of the same v5 strict product."""

import itertools
import json
from bisect import bisect_left
from hashlib import sha256
from math import cos, hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ... import dynamics as law
from ... import sharp
from ..world import frames
from . import panel

stream = panel.stream
PATH = (1597162846, 1597162834, 1597162835, 1597162832, 1597163360, 1597163456)
RECEIPT = Path(__file__).with_suffix(".json")


def extract(folder=stream.DEFAULT.parent):
    """Optional direct archive check of just these six rows and their shared reports."""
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
    records = []
    for k in PATH:
        i, j = bisect_left(keys, k), bisect_left(joint["k"], k)
        assert keys[i] == joint[j]["k"] == k
        records.append(
            {
                "key": k,
                "index": i,
                "peers": list(map(int, keys[adj[i]])),
                "row24": rows[i, :24].tobytes().hex(),
                "visits": visits[i].tobytes().hex(),
                "electric": electric[i].tobytes().hex(),
                "joined": [j, joint[j].tobytes().hex()],
            }
        )
    return {"manifest": stream.PIN, "join": panel.assess.HASH, "records": records}


def admission(records):
    """Extend the published 41-name check to six further names with the same anchors."""
    v = np.frombuffer(
        b"".join(bytes.fromhex(t["joined"][1]) for t in records), stream.ROW
    )
    assert tuple(v["k"]) == PATH
    readings = [panel.assess.record(t) for t in v]
    assert all(
        a["load"] == bytes.fromhex(b["row24"])[0]
        for a, b in zip(readings, records, strict=True)
    )
    counts = np.array([a["versions"] for a in readings])
    args = (
        v["c"].astype(int),
        v["b"].astype(int),
        [(1 + d) // 2 for d in stream.decode(v)[:3]],
        frames.glue.signs((v["reports"] >> 10) & 3, (v["reports"] >> 14) & 3),
    )
    base = frames.glue.chart(*args)
    wide = frames.glue.wide(base, *args, 1674)
    for points, (_, anchors) in zip((base.T, wide.T), frames.tables()[1], strict=True):
        for axis in (1, 2):
            for j, anchor in enumerate(anchors):
                xyz = frames.coordinates(points - anchor, axis)
                restored = frames.recover(xyz, counts[:, j], j < 4, axis) + anchor
                assert np.array_equal(restored, points)
                assert np.array_equal(
                    abs(restored[:, None] - anchors).max(axis=2), counts
                )
    return counts.tolist()


def register(data):
    """Check the sharp preparation, including its last 06 offer, independently of returns."""
    assert data["manifest"] == stream.PIN and data["join"] == panel.assess.HASH
    raw = (stream.ROOT / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == stream.PIN
    run = json.loads(raw)
    seed, shot = run["seed"], run["shot"]
    assert (seed, shot) == (2026120202, 0)
    records = data["records"]
    versions = admission(records)
    edges = list(itertools.pairwise(PATH))
    ballots = {}
    incoming, outgoing, electric, ranks = {}, {}, {}, {}
    for k, t in zip(PATH, records, strict=True):
        row = bytes.fromhex(t["row24"])
        ballots[k] = int.from_bytes(row[14:22], "little")
        visit = bytes.fromhex(t["visits"])
        e = np.frombuffer(bytes.fromhex(t["electric"]), "i1")
        word = sharp.stock(row[0], seed, shot, k)
        assert word == visit[0]
        for rank, slot in sorted((r, s) for s, r in enumerate(panel.ranks(row)) if r):
            peer = t["peers"][slot]
            assert visit[2 + slot] == word
            incoming[k, peer] = word
            word = visit[5 + slot]
            if peer in PATH:
                assert (k, peer) in edges or (peer, k) in edges
                outgoing[k, peer], electric[k, peer], ranks[k, peer] = (
                    word,
                    int(e[slot]),
                    rank,
                )
        assert word == visit[1]
    assert [bytes.fromhex(t["visits"])[1] for t in records] == [0, 0, 0, 0, 4, 5]
    assert edges == sorted(
        edges, key=lambda e: sorted(map(ballots.get, e), reverse=True), reverse=True
    )
    for a, b in edges:
        assert ranks[a, b] == ranks[b, a] and electric[a, b] == electric[b, a] == 0
        arm = sharp.draw(incoming[a, b], incoming[b, a], 0, a, b, seed, shot)
        assert (arm.left, arm.right, arm.flux) == (outgoing[a, b], outgoing[b, a], 0)
    x, y = PATH[-2:]
    assert (incoming[x, y], incoming[y, x]) == (0, 6)
    assert all(
        max(panel.ranks(bytes.fromhex(t["row24"]))) == ranks[x, y] for t in records[-2:]
    )
    for t in records[:-2]:
        assert max(panel.ranks(bytes.fromhex(t["row24"]))) < ranks[x, y]
    for a, b in (*edges, *((b, a) for a, b in edges)):
        t = records[PATH.index(a)]
        report = bytes.fromhex(t["row24"])[4 + t["peers"].index(b)]
        assert report & 15 == law.LOADS[incoming[a, b]] + 4 * law.LOADS[incoming[b, a]]
    return versions, [ranks[e] for e in edges]


def terminal(homes, control="strict"):
    """Conditional on the last 06 input and the other holders vacant at release."""
    assert homes in (PATH, PATH[1:]) and control in ("strict", "copy", "plus")
    edges = list(itertools.pairwise(homes))
    n = len(homes)
    assert sorted(homes)[-2:] == list(PATH[-2:])
    start = law.launch([0] * (n - 1) + [6], [0] * (n - 1))
    joint = law.visit(start, (n - 2, n - 1, n - 2))
    if control == "copy":
        joint = {
            (word, links, tape + (links[-1],)): z
            for (word, links, tape), z in joint.items()
        }
    if control == "plus":
        joint = {k: abs(z) for k, z in joint.items()}
    result = law.distribution(law.release(joint, edges, n - 1))
    return sum(p for (w, _), p in result.items() if w[-2] == 5)


def prediction(r):
    """Unmarked, copied and sign-reversed probabilities from two local rotations."""
    g, d = pi / 4, 1 / 24
    w = hypot(g, d)
    h = (g * sin(w) / w) ** 2
    marked = (h + (1 - h) ** 2) / 2
    delta = cos(g) * sqrt(h) * (1 - h) * sin((2 * r + 3) * d)
    return marked + delta, marked, marked - delta


def report(data):
    counts, ranks = register(data)
    rates = [
        [float(terminal(path, c)) for c in ("strict", "copy", "plus")]
        for path in (PATH[1:], PATH)
    ]
    return {"versions": counts, "order": ranks, "strict_copy_plus": rates}


if __name__ == "__main__":
    stored = json.loads(RECEIPT.read_bytes())
    print(json.dumps(report(stored["input"]), indent=2))
