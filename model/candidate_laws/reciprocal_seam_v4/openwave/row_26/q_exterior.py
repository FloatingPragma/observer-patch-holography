"""Bounded Q-release chart for two disjoint 36-link panels at field write 11."""

import json
import sys
from hashlib import sha256
from pathlib import Path

from . import q_release as q

OUT = Path(__file__).with_suffix(".json")
PIN = "5ff6cc5121c765b97fd6f50d5aef62667e1a4606b3e97dde150682a2378ed1c1"


def extend(g, edges, radius):
    """Trace both sides of each edge and the successive adjacent faces."""
    seen = {g.face(*d) for e in edges for d in (e, e[::-1])}
    front = seen.copy()
    sizes = [len(seen)]
    for _ in range(radius):
        front = {g.face(b, a) for i in sorted(front) for a, b in g.boundary[i]} - seen
        seen |= front
        sizes.append(len(seen))
    return seen, sizes


def apparatus():
    raw = OUT.read_bytes()
    assert sha256(raw).hexdigest() == PIN
    data = json.loads(raw)
    p, h, s, _ = q.apparatus()
    assert data["manifest"] == p.faces["runs"]["level202-r3000"]
    assert data["survey"] == p.reg["rail_sha256"]
    g = p.chart
    rows = {a: rest for a, *rest in data["rows"]}
    assert len(rows) == 637 and rows.keys().isdisjoint(g.rows)
    g.rows.update(rows)
    kicks = list(map(tuple, data["kicks"]))
    assert kicks[:5] == [(h[i], h[j]) for i, j in ("GA", "AB", "BC", "DE", "EH")]
    assert kicks[5:7] == [tuple(p.reg["panels"][x]["tap"]) for x in "PQ"]
    panels = [list(map(tuple, arm)) for arm in data["panels"]]
    assert len(kicks) == 9 and [len(arm) for arm in panels] == [36, 36]
    seeds = {g.index[d] for e in kicks for d in (e, e[::-1])}
    assert all(g.index[d] in seeds for e in s.edges[1:] for d in (e, e[::-1]))
    source, sizes = extend(g, kicks, 6)
    assert sizes == [10, 26, 54, 105, 164, 237, 329]
    target, sizes = extend(g, panels[0] + panels[1], 3)
    assert sizes == [67, 132, 196, 272] and target <= source
    assert len(g.area) == 329 and g.visited == g.rows.keys()
    return g, kicks, panels


def verify_archive(path):
    """Optional read of only the registered owners and reciprocal slots."""
    import numpy as np

    q.sm.verify_archive(path)
    data = json.loads(OUT.read_bytes())
    assert sha256(path.read_bytes()).hexdigest() == data["manifest"]
    n = json.loads(path.read_bytes())["owners"]
    rows = apparatus()[0].rows

    def read(name, dtype, width):
        return np.memmap(
            path.parent / "material" / name, dtype=dtype, mode="r", shape=(n, width)
        )

    names = np.array(sorted(rows), dtype=np.uint64)
    keys = read("keys.u64", "<u8", 1)[:, 0]
    ids = np.searchsorted(keys, names)
    assert np.array_equal(keys[ids], names)
    flags = read("rows.u8", "u1", 48)
    assert read("core-mask.u8", "u1", 1)[ids].all() and (flags[ids, 47] == 1).all()
    near = read("neighbors.u32", "<u4", 3)
    peers = near[ids]
    rev = read("reverse.u8", "u1", 3)[ids]
    assert (rev < 3).all() and (near[peers, rev] == ids[:, None]).all()
    live = ((flags[ids, 7, None] >> np.arange(3)) & (flags[peers, 7] >> rev) & 1) != 0
    assert np.array_equal(live, (flags[ids, 4:7] >> 4) != 3)
    signed = keys[peers].astype(np.int64)
    signed[~live] *= -1
    assert np.array_equal(signed, [rows[int(i)] for i in names])
    print(data["manifest"], len(names), "signed rows verified")


if __name__ == "__main__":
    verify_archive(Path(sys.argv[1]))
