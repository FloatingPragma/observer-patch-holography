"""Exact local charge-work balance on the two paired-work field preparations."""

from collections import defaultdict
from fractions import Fraction as F
import json
from pathlib import Path

from . import paired_work as pw

OUT = Path(__file__).with_suffix(".json")


def add(e, edge, amount):
    e[edge] += amount
    e[edge[::-1]] -= amount


def survey():
    data, registration = pw.rail_work.survey()
    rail = pw.rail_flux.Chart(
        {i: row for i, *row in json.loads(pw.rail_flux.OUT.read_text())["adjacency"]}
    )
    home = data["homes"]
    slots = pw.rail_work.rm.indices(data)
    faces = {}
    for edge in ("BK", "DL", "BC"):
        u, v = (home[x] for x in edge)
        for a, b in ((u, v), (v, u)):
            k = slots[a, rail.rows[a].index(b)]
            i = rail.face(a, b)
            assert data["areas"][k] == rail.area[i]
            index = faces.setdefault(k, i)
            assert index == i
    assert set(faces) == {3, 6, 7, 8}
    # Both free writes need at most two extra face layers at these cuts.
    fringe = set(faces.values())
    for _ in range(2):
        fringe = {rail.face(v, u) for i in fringe for u, v in rail.boundary[i]}
    return rail, faces, home, registration


def step(rail, state):
    e, z = state
    zz = [
        z[i] - sum(e[d] for d in bd) / (9 * rail.area[i])
        for i, bd in enumerate(rail.boundary)
    ]
    ee = e.copy()
    for i, bd in enumerate(rail.boundary):
        for d in bd:
            add(ee, d, zz[i])
    return ee, zz


def history(panel, book=True):
    rail, faces, home, reg = survey()
    tree = [(home[pw.ORDER[i]], home[pw.ORDER[j]]) for i, j, *_ in reg["edges"]]
    tree.append((home["G"], 1597177765))
    e = defaultdict(F)
    for edge, value in zip(tree, [1, 3, 0, 1, -2, -1, -1, 0, 3, 0, -1], strict=True):
        add(e, edge, value)
    for a, b, n in pw.LOOPS[panel]:
        for d in rail.boundary[rail.face(a, b)]:
            add(e, d, n)
    trace = [(e, [F(0)] * len(rail.area))]
    for sign in (1, -1):
        before, z = step(rail, trace[-1])
        trace.append((before, z))
        after = before.copy()
        if book:
            add(after, (home["B"], home["K"]), sign * 3)
            add(after, (home["D"], home["L"]), -sign * 3)
        trace.append((after, z))
    return rail, faces, trace


def density(rail, i, state):
    e, z = state
    return 9 * rail.area[i] * z[i] ** 2 + sum(
        e[d] ** 2 / 2 - z[i] * e[d] for d in rail.boundary[i]
    )


def outward(d, i, k, start, end):
    e, _ = start
    ee, zz = end
    return (e[d] + ee[d]) * (zz[i] + zz[k]) / 2


def cut(rail, region, trace):
    storage = sum(
        density(rail, i, trace[-1]) - density(rail, i, trace[0]) for i in region
    )
    border = [
        (d, i, twin)
        for i in region
        for d in rail.boundary[i]
        if (twin := rail.index[d[::-1]]) not in region
    ]
    flows = [
        sum(outward(*edge, trace[t], trace[t + 1]) for edge in border) for t in (0, 2)
    ]
    return (storage, *flows, storage + sum(flows))


def relative(trace):
    e0, _ = trace[0]
    return [({d: e[d] - e0[d] for d in e}, z) for e, z in trace]


def difference(on, off):
    return [
        ({d: e[d] - f[d] for d in e}, [u - v for u, v in zip(z, w, strict=True)])
        for (e, z), (f, w) in zip(on, off, strict=True)
    ]


def repair(rail, region, readings):
    e0, z0 = readings[0]
    _, z1 = readings[1]
    _, z2 = readings[3]
    return sum(
        (z0[i] + 2 * z1[i] + z2[i])
        * (9 * rail.area[i] * (z1[i] - z0[i]) + sum(e0[d] for d in rail.boundary[i]))
        for i in region
    )


def report():
    results = {}
    for panel in pw.LOOPS:
        rail, faces, trace = history(panel)
        core = {faces[k] for k in (3, 7, 8)}
        rows = {}
        for key, region in (
            ("3", {faces[3]}),
            ("7", {faces[7]}),
            ("8", {faces[8]}),
            ("core", core),
            ("extended", set(faces.values())),
        ):
            rows[key] = list(map(str, cut(rail, region, trace)))
        z1, z2 = trace[1][1], trace[3][1]
        split = {
            name: str(
                2 * F(rows[str(k)][-1])
                - 3 * (z1[faces[k]] + z1[faces[7]] - z2[faces[k]] - z2[faces[7]])
            )
            for name, k in (("BK", 3), ("DL", 8))
        }
        rel = relative(trace)
        naive = cut(rail, core, rel)[-1]
        parked = history(panel, False)[2]
        pulse = cut(rail, core, difference(trace, parked))[-1]
        results[panel] = dict(
            cuts=rows,
            by_link=split,
            relative=str(naive),
            bias=str(repair(rail, core, rel)),
            pulse=str(pulse),
        )
    return dict(
        columns=["stored_change", "out_first", "out_second", "work"],
        units="1/108",
        panels=results,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
