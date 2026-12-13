"""Two complete layers around taps 34, 36 and 134 on the 38077 preparation."""

from collections import defaultdict, deque
import json
from pathlib import Path
from struct import Struct

import networkx as nx

from .. import read as source

HERE = Path(__file__).resolve().parent
N = source.native
SEED = 141351
ROOT = source.SEND


def mounted():
    """Use bounded addressed rows. All reverse slots are checked by the chart builder."""
    N.stock.verify(full=True)
    folder = N.stock.m.ARCHIVE / N.stock.m.RUN
    manifest = json.loads((folder / "manifest.json").read_bytes())
    count = manifest["owners"]
    handles = {}
    for name, fmt in N.FORMATS.items():
        size = Struct(fmt).size
        path = folder / "material" / name
        assert (
            path.stat().st_size
            == size * count
            == manifest["files"][N.stock.m.RUN + "/material/" + name]["bytes"]
        )
        handles[name] = path.open("rb", buffering=0)
    saved = {}

    def visit(i):
        if i not in saved:
            assert 0 <= i < count and len(saved) < 4096
            block = b""
            for name, fmt in N.FORMATS.items():
                s = Struct(fmt)
                handles[name].seek(s.size * i)
                block += handles[name].read(s.size)
            saved[i] = block.hex()
        return saved[i]

    try:
        chart(visit)
    finally:
        for f in handles.values():
            f.close()
    return sorted([k, v] for k, v in saved.items())


def chart(fetch, depth=2):
    rows = {}

    def read(i):
        if i not in rows:
            raw = bytes.fromhex(fetch(i))
            rec = {}
            pos = 0
            for name, fmt in N.FORMATS.items():
                s = Struct(fmt)
                rec[name] = s.unpack_from(raw, pos)
                pos += s.size
            assert (
                len(raw) == pos
                and rec["core-mask.u8"] == (1,)
                and rec["rows.u8"][47] == 1
            )
            rows[i] = rec
        return rows[i]

    assert read(SEED)["keys.u64"] == (ROOT,)

    def mate(x, s):
        src = read(x)
        y = src["neighbors.u32"][s]
        t = src["reverse.u8"][s]
        dst = read(y)
        assert t < 3 and dst["neighbors.u32"][t] == x and dst["reverse.u8"][t] == s
        flag = src["rows.u8"][4 + s] >> 4
        assert flag in (0, 1, 3) and flag == dst["rows.u8"][4 + t] >> 4
        assert (flag != 3) == bool(
            (src["rows.u8"][7] >> s) & (dst["rows.u8"][7] >> t) & 1
        )
        if flag != 3:
            assert src["electric.i8"][s] == -dst["electric.i8"][t]
        return y, t, flag != 3

    owner = {}
    faces = []

    def fill(pair):
        if pair in owner:
            return owner[pair]
        name = len(faces)
        darts = []
        queue = [pair]
        n = 0
        while queue:
            d = queue.pop()
            if d in owner:
                assert owner[d] == name
                continue
            owner[d] = name
            n += 1
            v, t, active = mate(*d)
            queue.append((v, (t + 1) % 3))
            if not active:
                queue.append((v, t))
            else:
                darts.append(d)
        faces.append((n, darts))
        return name

    queue = deque()
    dist = {}
    for d in ((SEED, 1), mate(SEED, 1)[:2]):
        j = fill(d)
        queue.append(j)
        dist[j] = 0
    assert len(dist) == 2
    while queue:
        i = queue.popleft()
        # Also close the return loop and the three sides used by the 3518 clock.
        if dist[i] < depth or i in (13, 17, 18, 19):
            for dart in faces[i][1]:
                j = fill(mate(*dart)[:2])
                if j not in dist:
                    dist[j] = dist[i] + 1
                    queue.append(j)
    g = nx.Graph()
    for _, darts in faces:
        for d in darts:
            g.add_edge(d[0], mate(*d)[0])
    keep = nx.node_connected_component(g, SEED)
    isolated = set()
    todo = list(set(g) - keep)
    while todo:
        x = todo.pop()
        if x in isolated:
            continue
        assert x not in keep
        isolated.add(x)
        for s in range(3):
            y, t, on = mate(x, s)
            if on:
                todo.append(y)

    def key(i):
        return read(i)["keys.u64"][0]

    cols = []
    for _, darts in faces:
        c = defaultdict(int)
        for d in darts:
            if d[0] in keep:
                x, y = key(d[0]), key(mate(*d)[0])
                c[tuple(sorted((x, y)))] += 1 if x < y else -1
        cols.append({e: z for e, z in c.items() if z})
    rows_by_key, links, _ = N.links(rows, set())
    return cols, [m for m, _ in faces], rows_by_key, links, dist
