"""Fresh vacancy prediction after a fixed roster screen on the v5 archive."""

import json
from bisect import bisect_left
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import numpy as np

from ... import dynamics as law
from ..world import lens_archive
from . import panel, selector, vacancy

FILE = Path(__file__).with_suffix(".json")
KEY, SIZE = 1590000000, 2**18


def screen(start, shared, neighbours, loads, ranks, wall):
    """Choose L,C,R without using any terminal answers from L, C or R."""
    counts = {}
    stages = np.zeros(SIZE, dtype=np.uint8)

    def passed(name, centres):
        counts[name] = len(centres)
        stages[centres - start] += 1

    c = np.arange(start, start + SIZE)
    passed("centres", c)
    c = c[shared[c] >= 0]
    passed("shared", c)
    c = c[(ranks[c] > 0).sum(1) >= 2]
    passed("two_visits", c)
    slot = ranks[c].argsort(axis=1)[:, 1:]
    left, right = neighbours[c[:, None], slot].T
    ok = (shared[left] >= 0) & (shared[right] >= 0)
    c, left, right = c[ok], left[ok], right[ok]
    passed("shared_ends", c)
    ls, rs = ranks[left].argmax(1), ranks[right].argmax(1)
    ok = (neighbours[left, ls] == c) & (neighbours[right, rs] == c)
    passed("both_last", c[ok])
    ok &= (loads[left, ls] & 15) == 5
    passed("two_singles", c[ok])
    ok &= np.isin(loads[right, rs] & 15, [1, 4])
    passed("vacancy_input", c[ok])
    lines = {}
    for line in zip(left[ok], c[ok], right[ok], strict=True):
        ends = [
            j for i in line for j, t in zip(neighbours[i], ranks[i], strict=True) if t
        ]
        if sum(j in line for j in ends) == 4:
            lines[line] = sorted(set(ends) - set(line))
    passed("line", np.array([t[1] for t in lines], dtype=int))
    covered = {t: z for t, z in lines.items() if all(shared[i] >= 0 for i in z)}
    passed("all_shared", np.array([t[1] for t in covered], dtype=int))
    kept = {t: z for t, z in covered.items() if all(wall[i] == 2 for i in z)}
    passed("closed", np.array([t[1] for t in kept], dtype=int))
    return kept, counts, sha256(stages.tobytes()).hexdigest()


def extract(folder=panel.stream.DEFAULT.parent):
    """Optional bounded rerun. Open the tagged histories only after selection."""
    assert (
        sha256((folder / "manifest.json").read_bytes()).hexdigest() == panel.stream.PIN
    )
    root = folder.parents[1] / "receiver-analysis"
    keys = np.memmap(folder / "material/keys.u64", "<u8", "r")
    peers = np.memmap(folder / "material/neighbors.u32", "<u4", "r").reshape(-1, 3)
    rows = np.memmap(folder / "material/rows.u8", "u1", "r").reshape(-1, 48)
    index = np.memmap(root / "contacts/index.i32", "<i4", "r")
    first = bisect_left(keys, KEY)
    kept, counts, stamp = screen(
        first, index, peers, rows[:, 4:7], rows[:, 8:14].view("<u2"), rows[:, 1]
    )
    tags = np.memmap(folder / "material/visits.u8", "u1", "r").reshape(-1, 12)
    electric = np.memmap(folder / "material/electric.i8", "i1", "r").reshape(-1, 8)
    joined = np.memmap(root / "v5-matched.bin", panel.stream.ROW, "r")
    records = {}

    class Lookup(dict):
        def __missing__(self, h):
            i = bisect_left(keys, h)
            j = int(index[i])
            assert j >= 0 and keys[i] == joined[j]["k"] == h
            records[h] = [
                h,
                i,
                list(map(int, keys[peers[i]])),
                rows[i, :24].tobytes().hex(),
                tags[i].tobytes().hex(),
                electric[i].tobytes().hex(),
                j,
                joined[j].tobytes().hex(),
            ]
            self[h] = vacancy.order(records[h])
            return self[h]

    cases = []
    for line, z in kept.items():
        trio = [int(keys[i]) for i in line]
        walls = [int(keys[i]) for i in z]
        selector.predecessors(Lookup(), trio + walls)
        cases.append([trio, walls])
    return {
        "manifest": panel.stream.PIN,
        "join": panel.assess.HASH,
        "first": first,
        "key": KEY,
        "stages": counts,
        "centre_stage_sha256": stamp,
        "cases": cases,
        "rows": sorted(records.values()),
    }


def cases():
    data = json.loads(FILE.read_bytes())
    assert data["manifest"] == panel.stream.PIN and data["join"] == panel.assess.HASH
    assert (
        sha256((panel.ROOT / "manifest.json").read_bytes()).hexdigest()
        == data["manifest"]
    )
    records = {r[0]: r for r in data["rows"]}
    lens_archive.ldc({k - lens_archive.BASE: r for k, r in records.items()})
    orders = {k: vacancy.order(r) for k, r in records.items()}
    for line, walls in data["cases"]:
        left, c, right = line
        assert [j for _, j in orders[c][-2:]] == [left, right]
        assert orders[left][-1][1] == orders[right][-1][1] == c
        exits = [j for i in line for _, j in orders[i]]
        assert (
            sorted(set(exits) - set(line)) == walls
            and sum(j in line for j in exits) == 4
        )
        yield line, walls, selector.predecessors(orders, line + walls), records


def forecast(line, walls, edges, records):
    """Every alternative, scoring failed input or closure checks separately."""
    ids = sorted({i for _, x, y in edges for i in (x, y)})
    start = [bytes.fromhex(records[i][4])[0] for i in ids]
    offers = [(ids.index(x), ids.index(y)) for _, x, y in edges]
    left, c, right = map(ids.index, line)
    a, b = [
        next(k for k, pair in enumerate(offers) if set(pair) == {c, t})
        for t in (left, right)
    ]
    counts = Counter()
    for (w, f, t), amp in law.primary(start, offers, [0] * len(edges)).items():
        m = Fraction(1, 2 ** sum(abs(x - y) for _, _, x, y, _ in t))
        assert abs(float(m) - abs(amp) ** 2) < 1e-14
        gates = (
            t[a][2:4] == (1, 1),
            sum(t[b][2:4]) == 1,
            *(w[ids.index(h)] == 6 for h in walls),
        )
        links = tuple(f[k] if c == offers[k][0] else -f[k] for k in (a, b))
        counts[gates, (w[left], w[c], w[right]), links] += m
    assert sum(counts.values()) == 1
    return counts


if __name__ == "__main__":
    for case in cases():
        print(
            case[0],
            {(w, e): str(p) for (g, w, e), p in forecast(*case).items() if all(g)},
        )
