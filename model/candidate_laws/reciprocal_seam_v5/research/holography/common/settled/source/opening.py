"""Close the actual Level 202 appointments on the panel and read the exterior entries."""

import json
from bisect import bisect_left
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

import numpy as np

from ......openwave.world import lens_archive as lens
from ...nesting import compare

law = compare.sharp.law
HERE = Path(__file__).resolve().parent
PIN = lens.stream.PIN
BASE = lens.BASE
PANEL = (
    785,
    787,
    790,
    796,
    1104,
    1105,
    1106,
    1107,
    1112,
    1113,
    1114,
    1115,
    1117,
    1118,
    1119,
)
LATE = [(31, 338, 1105), (35, 796, 799), (41, 1114, 1161), (42, 788, 1112)]
EARLY = [(5, 784, 787), (6, 784, 1104)]
GUARD = {338: 4, 788: 2, 1161: 4}
LENS_PIN = "3a9e3ea28adbb6106f6dcfe97fc8b82ec96a59e75db1bf72498cdff6cf8a9f4c"


def slot(rows, u, v):
    row = rows[u]
    k = row["peer"].index(v)
    rank = row["rank"][k]
    i = row["visits"]
    return rank, i[2 + k], i[5 + k], row["field"][k]


def before(read, targets):
    done = set()

    def include(t, u, v):
        if (t, u, v) in done:
            return
        done.add((t, u, v))
        for x in (u, v):
            row = read(x)
            for y, r in zip(row["peer"], row["rank"], strict=True):
                if 0 < r < t:
                    include(r, min(x, y), max(x, y))

    for e in targets:
        include(*e)
    return sorted(done)


def all_links(read):
    return sorted(
        {
            (r, min(x, y), max(x, y))
            for x in PANEL
            for y, r in zip(read(x)["peer"], read(x)["rank"], strict=True)
            if r
        }
    )


def indexed(folder=lens.stream.DEFAULT.parent):
    assert sha256((folder / "manifest.json").read_bytes()).hexdigest() == PIN

    def arr(name, fmt, n):
        return np.memmap(folder / "material" / name, fmt, "r").reshape(-1, n)

    keys = arr("keys.u64", "<u8", 1)[:, 0]
    adj = arr("neighbors.u32", "<u4", 3)
    r = arr("rows.u8", "u1", 48)
    v = arr("visits.u8", "u1", 12)
    f = arr("electric.i8", "i1", 8)
    core = arr("core-mask.u8", "u1", 1)
    rows = {}

    def read(h):
        if h not in rows:
            i = bisect_left(keys, h + BASE)
            assert int(keys[i]) == h + BASE and int(core[i, 0]) == 1
            rows[h] = {
                "index": i,
                "peer": [int(keys[z]) - BASE for z in adj[i]],
                "rank": [int(r[i, t]) + 256 * int(r[i, t + 1]) for t in (8, 10, 12)],
                "field": f[i, :3].tolist(),
                "visits": v[i].tolist(),
            }
        return rows[h]

    before(read, all_links(read))
    return {"manifest": PIN, "rows": {str(k): v for k, v in sorted(rows.items())}}


def checkpath(rows, ordered):
    stock = {h: v["visits"][0] for h, v in rows.items()}
    last = {}
    bits = 0
    for t, u, v in ordered:
        a, x, b, f = slot(rows, u, v)
        l, y, c, g = slot(rows, v, u)
        assert a == l == t and f == -g and stock[u] == x and stock[v] == y
        assert last.get(u, 0) < t and last.get(v, 0) < t
        choices = law.write(x, y)
        hits = [z for z in choices if (z.left, z.right, z.flux) == (b, c, f)]
        assert hits
        out = hits[0]
        assert abs(abs(out.amplitude) ** 2 * len(choices) - 1) < 1e-13
        stock[u], stock[v] = b, c
        last[u] = last[v] = t
        bits += int(len(choices) > 1)
    for h, t in last.items():
        if t == max(rows[h]["rank"]):
            assert stock[h] == rows[h]["visits"][1]
    return bits


def entrance(rows, edges, homes):
    sites = sorted({h for _, u, v in edges for h in (u, v)})
    ids = [(sites.index(u), sites.index(v)) for _, u, v in edges]
    outcomes = Counter()
    for (word, _, tape), z in law.primary(
        [rows[h]["visits"][0] for h in sites], ids, [0] * len(edges)
    ).items():
        weight = F(1, 2 ** sum(abs(x - y) for _, _, x, y, _ in tape))
        assert abs(float(weight) - abs(z) ** 2) < 1e-13
        outcomes[tuple(word[sites.index(h)] for h in homes)] += weight
    assert sum(outcomes.values()) == 1
    return outcomes


def archive():
    assert PIN == compare.sharp.SHA
    assert sha256(lens.DATA.read_bytes()).hexdigest() == LENS_PIN
    lensrows = lens.records()
    source = json.loads((HERE / "homes.json").read_bytes())
    assert source["manifest"] == PIN
    rows = {int(h): r for h, r in source["rows"].items()}
    for h in set(lensrows) & set(rows):
        l = lensrows[h]
        row = rows[h]
        assert (l[1], l[2], list(lens.links(l).values()), l[4], l[5]) == (
            row["index"],
            row["peer"],
            row["rank"],
            row["visits"][0],
            row["field"],
        )
    contacts = all_links(rows.__getitem__)
    past = before(rows.__getitem__, contacts)
    assert set(rows) == {h for _, u, v in past for h in (u, v)}
    checkpath(rows, past)
    inner = [e for e in contacts if e not in EARLY + LATE]
    assert len(inner) == 16 and all(e in contacts for e in EARLY + LATE)
    # Every conditioning event has disjoint inputs outside the panel.
    boundaries = [before(rows.__getitem__, EARLY)] + [
        [
            z
            for z in before(rows.__getitem__, [e])
            if z != e and z[1] not in PANEL and z[2] not in PANEL
        ]
        for e in LATE
    ]
    components = [{v for _, i, j in block for v in (i, j)} for block in boundaries]
    assert sum(map(len, components)) == len(set.union(*components))
    assert set.union(*components) & set(PANEL) == {787, 1104}
    assert sorted(inner + LATE + [e for sub in boundaries for e in sub]) == past
    for rank, x, y in LATE:
        assert rank == max(rows[x if x in PANEL else y]["rank"]) or rank == 41
    assert max(rows[799]["rank"]) == 35
    for i, home in enumerate((338, 799, 1161, 788), 1):
        block = boundaries[i]
        assert block == before(rows.__getitem__, block)
        checkpath(rows, block)
        assert slot(rows, home, ({338: 1105, 799: 796, 1161: 1114, 788: 1112}[home]))[
            1
        ] == GUARD.get(home, 6)
    pre = entrance(rows, boundaries[0], (787, 1104))
    ext = entrance(rows, boundaries[2], (799,))
    return rows, inner, pre, ext, boundaries


if __name__ == "__main__":
    data = indexed()
    (HERE / "homes.json").write_text(json.dumps(data, separators=(",", ":")) + "\n")
    rows, inner, pre, ext, parts = archive()
    print(len(rows), inner, pre, ext, list(map(len, parts)))
    print([slot(rows, u, v)[3] for _, u, v in inner])
    print("panel", lens.stream.PANEL)
