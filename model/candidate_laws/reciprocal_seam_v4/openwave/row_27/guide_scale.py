"""One-write field calibration at the six holders of each neutral guide."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).with_suffix(".json")
IN = OUT.parent.parent / "row_26/offset_inputs.json"
RUN = "level202-r13952"
ROOT = (
    Path(
        "/Volumes/My Passport/OPH Universes/Reciprocal Seam v4/20261213-v4-r13952-01/observations"
    )
    / RUN
)
AXES = ((3, 1, 10), (0, 2, 8))
PIN = "9d7543997bb3a4c1b4e23c2d8c329cbf7311c919ede8228e9f09ffbda39dc6ba"


def samples(data, root):
    raw = (root / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == data["manifest"]
    manifest = json.loads(raw)

    def array(name, fmt, k):
        path = root / "material" / name
        assert (
            path.stat().st_size == manifest["files"][RUN + "/material/" + name]["bytes"]
        )
        return np.memmap(path, mode="r", dtype=fmt, shape=(manifest["owners"], k))

    keys = array("keys.u64", "<u8", 1)[:, 0]
    adj = array("neighbors.u32", "<u4", 3)
    ports = array("ports.u8", "u1", 3)
    rev = array("reverse.u8", "u1", 3)
    core = array("core-mask.u8", "u1", 1)[:, 0]
    electric = array("electric.i8", "i1", 8)
    out = {}
    for r in data["sources"]:
        ids = np.searchsorted(keys, np.array(r["owners"], dtype=np.uint64)).tolist()
        assert np.array_equal(keys[ids], r["owners"])
        seen = set()
        for i in ids:
            for k in range(3):
                u, s = i, k
                for _ in range(64):
                    assert electric[u, s] != -128
                    seen.add(u)
                    u, s = int(adj[u, s]), (int(rev[u, s]) + 1) % 3
                    for _ in range(3):
                        if electric[u, s] != -128:
                            break
                        s = (s + 1) % 3
                    if (u, s) == (i, k):
                        break
                assert (u, s) == (i, k)
        out[r["entry"]] = [
            [
                i,
                int(keys[i]),
                int(core[i]),
                *ports[i].tolist(),
                *adj[i].tolist(),
                *rev[i].tolist(),
                *electric[i, :3].tolist(),
            ]
            for i in sorted(seen)
        ]
    return out


def chart(raw, owners):
    rows = {r[0]: r for r in raw}
    assert all(
        r[2] and any(tuple(r[3:6]) in (a, a[1:] + a[:1], a[2:] + a[:2]) for a in AXES)
        for r in raw
    )
    keys = {r[1]: r[0] for r in raw}
    flow = {3: (1, 0), 1: (0, 1), 10: (-1, -1), 0: (-1, 0), 2: (0, -1), 8: (1, 1)}
    sides = {}
    sizes = {}
    for name in owners:
        for slot in range(3):
            start = keys[name], slot
            u, k = start
            darts = []
            x = y = area = 0
            for _ in range(64):
                assert rows[u][12 + k] != -128
                darts.append((u, k))
                dx, dy = flow[rows[u][3 + k]]
                area += dx * y - dy * x
                x, y = x + dx, y + dy
                v, b = rows[u][6 + k], rows[u][9 + k]
                assert (rows[v][6 + b], rows[v][9 + b]) == (u, k)
                assert rows[v][12 + b] == -rows[u][12 + k]
                u, k = v, (b + 1) % 3
                while rows[u][12 + k] == -128:
                    k = (k + 1) % 3
                if (u, k) == start:
                    break
            assert (u, k) == start and x == y == 0 and area > 0 and area % 6 == 0
            assert sizes.setdefault(min(darts), area // 6) == area // 6
            for d in darts:
                assert sides.setdefault(d, min(darts)) == min(darts)
    faces = sorted(sizes)
    ports = {}
    for i in sorted({i for i, k in sides}):
        r = rows[i]
        v = np.zeros((3, len(faces)), int)
        for k in range(3):
            for s, d in [(1, (i, k)), (-1, (r[6 + k], r[9 + k]))]:
                if d in sides:
                    v[k, faces.index(sides[d])] += s
        ports[r[1]] = v
    return ports, np.array([sizes[f] for f in faces])


def measure(ports, owners, areas):
    # Multiply the one-write taps by 3 lcm(areas) for integer arithmetic.
    lcm = int(np.lcm.reduce(areas))
    taps = {}
    for x in owners[::2]:
        for y, v in ports.items():
            if x != y:
                k = (v * (lcm // areas)) @ ports[x].T
                if k.any():
                    taps[x, y] = k
    return taps, lcm


def recover(owners, taps):
    links = {}
    aliases = []
    for x in owners[::2]:
        hits = [[], [], []]
        for (a, b), matrix in taps.items():
            if a != x:
                continue
            z = np.sign(matrix)
            for k, row in enumerate(z):
                if sorted(row) == [-1, 1, 1]:
                    hits[row.tolist().index(-1)].append((b, k, z))
        for j, hit in enumerate(hits):
            if not hit:
                raise ValueError("Missing listener")
            if len(hit) > 1:
                aliases.append([x, j, len(hit)])
                continue
            ((b, k, z),) = hit
            if b not in owners:
                continue
            align = [None] * 3
            for d in range(3):
                if d == j:
                    align[d] = k
                else:
                    (align[d],) = np.flatnonzero(z[:, d] == 0).tolist()
            assert sorted(align) == [0, 1, 2]
            links[x, b] = (j, align)
    axes = list(range(3))
    counts = [[0, 0, 0]]
    frames = [axes]
    for i, (x, y) in enumerate(zip(owners, owners[1:])):
        j, forward = links[(x, y) if i % 2 == 0 else (y, x)]
        if i % 2:
            step, transfer = forward[j], forward
        else:
            step, transfer = j, [forward.index(k) for k in range(3)]
        u = counts[-1].copy()
        u[axes[step]] += (-1) ** i
        counts.append(u)
        axes = [axes[k] for k in transfer]
        frames.append(axes)
    return np.array(counts), frames, aliases


def squares(counts, gram):
    out = {}
    for i, j in combinations(range(6), 2):
        d = counts[i] - counts[j]
        total = int(d @ gram @ d)
        unit = int(gram[0, 0])
        assert total % unit == 0
        out[f"{i + 1}{j + 1}"] = total // unit
    return out


def entry(raw, source):
    homes = source["owners"]
    p, a = chart(raw, homes)
    taps, lcm = measure(p, homes, a)
    u, frames, aliases = recover(homes, taps)
    self_grams = [(p[n] * (lcm // a)) @ p[n].T for n in homes]
    gram = self_grams[-1]
    assert np.array_equal(gram, (3 * np.eye(3) - 1) * lcm)
    d = squares(u[:, frames[-1]], gram)

    def sq(i, j):
        return d.get(f"{min(i, j)}{max(i, j)}", 0)

    h = [2 * sq(i, 3) + 2 * sq(i, 4) - sq(3, 4) for i in range(1, 7)]
    # Rival calibration at 2 rather than 6. Compare 23,34,45 length squares.
    h2 = self_grams[1]
    v = np.diff(u[:, frames[1]], axis=0)[1:4]
    lengths = np.diag(v @ h2 @ v.T).tolist()
    return dict(
        owners=homes,
        areas=sorted(a.tolist()),
        listeners=len(p),
        squares=d,
        midpoint_fourths=h,
        ambiguous=aliases,
        denominator=3 * lcm,
        alternate_squared_numerators=lengths,
        self_numerators=[k.tolist() for k in self_grams],
        taps=[[x, y, *v.ravel().tolist()] for (x, y), v in sorted(taps.items())],
    )


def report(root=None):
    data = json.loads(IN.read_bytes())
    rows = samples(data, root) if root else json.loads(OUT.read_bytes())["rows"]
    digest = sha256(
        json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()
    assert digest == PIN, digest
    entries = {r["entry"]: entry(rows[r["entry"]], r) for r in data["sources"]}
    return dict(
        manifest=data["manifest"], sample_sha256=digest, entries=entries, rows=rows
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--mounted", action="store_true")
    print(
        json.dumps(
            report(ROOT if parser.parse_args().mounted else None), separators=(",", ":")
        )
    )
