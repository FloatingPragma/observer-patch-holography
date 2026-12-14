"""Recover both sides of the measured seams on the registered c2 field."""

import argparse
from collections import deque
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
import json
from math import lcm
from pathlib import Path

import numpy as np

from . import inputs, light

OUT = Path(__file__).with_suffix(".json")
STOP = 21
RADIUS = 10


def edge(u, v):
    return (u, v) if u < v else (v, u)


def seeds(trial):
    a, b = trial["source"]["offsets"]
    (f,) = [ring for ring in trial["faces"] if a in ring and b in ring]
    return [tuple(trial["receiver"]["offsets"]), *zip(f, f[1:] + f[:1], strict=True)]


def chart(trial, read, turn=1, radius=RADIUS):
    """Grow from all drive and detector seams simultaneously. Each signed
    neighbour list is in native cyclic slot order, negative for abstention."""
    visited = set()
    queue = deque()
    for u, v in seeds(trial):
        assert v in read(u) and u in read(v)
        queue.extend(((u, v, 0), (v, u, 0)))
    result = []
    while queue:
        u, v, d = queue.popleft()
        if (u, v) in visited:
            continue
        boundary = {}
        component = [(u, v)]
        count = 0
        while component:
            a, b = component.pop()
            if (a, b) in visited:
                continue
            visited.add((a, b))
            count += 1
            assert a in read(b) or -a in read(b)
            joined = a in read(b)
            assert (b if joined else -b) in read(a)
            i = read(b).index(a if joined else -a)
            component.append((b, abs(read(b)[(i + turn) % 3])))
            if not joined:
                component.append((b, a))
                continue
            key = edge(a, b)
            boundary[key] = boundary.get(key, 0) + (1 if a < b else -1)
            if d < radius:
                queue.append((b, a, d + 1))
        result.append((count, {e: c for e, c in boundary.items() if c}))
    return result


def mounted(root):
    """Read a bounded subset of the pinned chart, checking mutual slots."""
    raw = (root / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == inputs.PIN
    n = json.loads(raw)["owners"]

    def table(name, dtype, *dims):
        return np.memmap(root / "material" / name, dtype, mode="r", shape=(n, *dims))

    keys = table("keys.u64", "<u8")
    g = table("neighbors.u32", "<u4", 3)
    rev = table("reverse.u8", "u1", 3)
    core = table("core-mask.u8", "u1")
    rows = table("rows.u8", "u1", 48)
    electric = table("electric.i8", "i1", 8)
    idx = {}
    keep = {}
    halo = []

    def read(u):
        if u in keep:
            return keep[u]
        i = idx[u]
        assert 0 <= i < n and int(keys[i]) == u and rows[i, 47] == 1, (
            u,
            i,
            core[i],
            rows[i, 47],
            len(keep),
        )
        links = []
        for k in range(3):
            j = int(g[i, k])
            s = int(rev[i, k])
            assert j < n and s < 3 and g[j, s] == i and rev[j, s] == k
            v = int(keys[j])
            assert v > 0 and idx.setdefault(v, j) == j
            dec = int(rows[i, 4 + k]) >> 4
            assert dec in (0, 1, 3) and dec == int(rows[j, 4 + s]) >> 4
            links.append(v if dec != 3 else -v)
        assert len(set(map(abs, links))) == 3
        keep[u] = links
        if not core[i]:
            halo.append(u)
        return links

    for t in inputs.load()["light"]:
        for where in ("source", "receiver"):
            arm = t[where]
            for u, i, s, q, target in zip(
                arm["offsets"],
                arm["rows"],
                arm["slots"],
                arm["primary"],
                reversed(arm["offsets"]),
                strict=True,
            ):
                assert idx.setdefault(u, i) == i and int(electric[i, s]) == q
                assert read(u)[s] == target
        # Expand along the specified bypass before inspecting its contacts.
        a, b = t["source"]["offsets"]
        (f,) = [ring for ring in t["faces"] if a in ring and b in ring]
        for shift in range(6):
            read(f[(f.index(a) + shift) % 6])
        for u, pair in t["stock"].items():
            i = idx[int(u)]
            assert [int(rows[i, 1]), int(electric[i, 6])] == pair
        chart(t, read)
    return [[u, *keep[u]] for u in sorted(keep)], sorted(halo)


@lru_cache(maxsize=1)
def tables():
    return {u: links for u, *links in json.loads(OUT.read_bytes())["rows"]}


def faces(trial):
    return chart(trial, tables().__getitem__)


def drive(t):
    """Difference from direct. Both arms start with the measured source write."""
    x, y = t["source"]["offsets"]
    q = t["source"]["primary"][0]
    original = (x, y, q)
    if not q:
        return [original], []
    room = light.shape(t)
    _, path, via, _ = light.prepare(t, room)
    links = list(zip(path[:-1], path[1:], strict=True))
    schedule = []
    for (u, v), shot in zip(links + links[-2::-1], via, strict=True):
        flow = int(shot.sum()) * (1 if u < v else -1)
        assert np.array_equal(shot, light.pulse(room, u, v, flow))
        schedule.append((u, v, flow))
    return [original], [original, *schedule]


def evolve(chart0, receiver, writes):
    """Exact electric means. Initial displacement precedes the first exchange."""
    order = {e: i for i, e in enumerate(sorted({e for _, col in chart0 for e in col}))}
    common = lcm(*(n for n, _ in chart0))
    loops = [
        (2 * (common // n), [(order[e], v) for e, v in col.items()])
        for n, col in chart0
    ]
    electric = [0] * len(order)
    magnetic = [0] * len(loops)
    series = []
    scale = 1
    u, v = receiver
    j = order[edge(u, v)]

    def kick(step):
        a, b, q = writes[step]
        electric[order[edge(a, b)]] += scale * q * (1 if a < b else -1)

    kick(0)
    for k in range(1, STOP + 1):
        if k < len(writes):
            kick(k)
        after = [3 * common * x for x in electric]
        for i, (weight, col) in enumerate(loops):
            B = common * magnetic[i] - weight * sum(c * electric[s] for s, c in col)
            magnetic[i] = 3 * B
            for s, c in col:
                after[s] += c * B
        electric = after
        scale *= 3 * common
        series.append(F(electric[j] * (1 if u < v else -1), scale))
    return series


def patch(trial, full):
    """Recover the published ten columns inside the sampled chart."""
    ten = []
    for ring in trial["faces"]:
        assert len(ring) == 6
        keys = {edge(i, j) for i, j in zip(ring, ring[1:] + ring[:1], strict=True)}
        (f,) = [c for c in full if c[0] == 6 and set(c[1]) == keys]
        ten.append(f)
    source = edge(*trial["source"]["offsets"])
    (absent,) = [f for f in full if source in f[1] and f not in ten]
    assert sum(source in c for _, c in ten) == 1
    return ten, absent


def trial_record(t, full):
    sharp, bypass = drive(t)
    u, v = t["receiver"]["offsets"]
    ten, other = patch(t, full)
    declared = evolve(full, (u, v), sharp)
    before = evolve(ten, (u, v), sharp)
    restored = evolve([*ten, other], (u, v), sharp)

    def change(vals):
        return next(
            (
                k
                for k, (x, y) in enumerate(zip(declared, vals, strict=True), 1)
                if x != y
            ),
            None,
        )

    return dict(
        kind=t["kind"],
        source=t["source"]["offsets"],
        receiver=[u, v],
        face_count=len(full),
        other_source_darts=other[0],
        first_changed_from_ten=change(before),
        first_changed_from_eleven=change(restored),
        sharp=list(map(str, declared)),
        ten=list(map(str, before)),
        eleven=list(map(str, restored)),
        bypass=list(map(str, evolve(full, (u, v), bypass)[8:])) if bypass else [],
    )


def report(rows, halo):
    fixture = inputs.load()
    data = {u: slots for u, *slots in rows}
    trials = []
    required = set()
    for trial in fixture["light"]:
        seen = set()

        def read(u):
            seen.add(u)
            return data[u]

        full = chart(trial, read)
        required.update(seen)
        trials.append(
            dict(
                **trial_record(trial, full),
                rows=len(seen),
                halo_rows=len(seen.intersection(halo)),
            )
        )
    assert required == data.keys()
    return dict(
        manifest_sha256=inputs.PIN,
        run=fixture["run"],
        seed=fixture["seed"],
        release=fixture["release"],
        inputs_sha256=sha256((inputs.HERE / "inputs.json").read_bytes()).hexdigest(),
        stops=STOP,
        face_radius=RADIUS,
        trials=trials,
        halo=halo,
        rows=rows,
    )


def emit(data):
    # Keep the large table legible, with one signed neighbour row per line.
    data = data.copy()
    rows = data.pop("rows")
    return (
        json.dumps(data, indent=2)[:-2]
        + ',\n  "rows": [\n    '
        + ",\n    ".join(json.dumps(row, separators=(",", ":")) for row in rows)
        + "\n  ]\n}"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mounted",
        type=Path,
        help="level202-r13952 directory containing manifest.json",
    )
    option = parser.parse_args().mounted
    if option:
        chart_rows, halo = mounted(option)
    else:
        prior = json.loads(OUT.read_bytes())
        chart_rows, halo = prior["rows"], prior["halo"]
    print(emit(report(chart_rows, halo)))
