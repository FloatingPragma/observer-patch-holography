"""Later opening and loop reports inside the common contact future."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from .. import records
from ..quiet import ambiguous
from ..relay import loops

HERE = Path(__file__).parent
ROOT = ambiguous.ROOTS["quiet"]
PANELS = ("slot", "version", "slot_outside", "version_outside")


def exchange(bits, table, mesh):
    a, b = mesh.pair.T
    i = (table[a] == b[:, None]).argmax(1)
    j = (table[b] == a[:, None]).argmax(1)
    next_slot = np.zeros(mesh.n, int)
    while next_slot.min() < 3:
        ready = (next_slot[a] == i) & (next_slot[b] == j)
        if not ready.any():
            raise ValueError("inconsistent contacts")
        left, right = a[ready], b[ready]
        bits[left] = bits[right] = bits[left] | bits[right]
        next_slot[left] += 1
        next_slot[right] += 1


def reach(mesh, peers, slots, ring, r, h):
    # Row i is a meter at t = r+1+i. At i=1, t-2 is the release
    # itself. No home has all the marks then. Inputs are one-based labels.
    initial = np.zeros(mesh.n, int)
    initial[ring] = 1 << np.arange(len(ring))
    full = (1 << len(ring)) - 1
    rapid, slow = initial.copy(), initial.copy()
    slot = np.zeros((h, mesh.n), bool)
    version = np.zeros_like(slot)
    for i in range(2, h):
        exchange(rapid, slots[r + i - 2], mesh)
        slow |= np.bitwise_or.reduce(slow[peers], axis=1)
        slot[i] = rapid == full
        version[i] = slow == full
    if np.any(version & ~slot):
        raise ValueError("lost version path")
    return slot, version


def supports(mesh, faces, future):
    corner = np.ones((mesh.corners, len(future)), bool)
    for side in faces.T:
        np.logical_and.at(corner, side, future.T)
    edge = future[:, mesh.pair].all(2)
    return corner.T, edge


def selections(mesh, info, slots, r, ring, h):
    slot, version = reach(mesh, np.array(info["neighbors"]), slots, ring, r, h)
    remote = ~np.isin(np.arange(mesh.n), ring)
    faces = np.array(info["faces"])
    return {
        k: supports(mesh, faces, f)
        for k, f in zip(PANELS, (slot, version, slot & remote, version & remote))
    }


def score(info, tape, launch, h):
    chart, d, f, u, paths = loops.hide(info, tape, launch, horizon=h)
    r = u + 1
    mesh = loops.reader.layout(chart)
    masks = selections(mesh, chart, tape["lab"], r, launch["ring"], h)
    take = slice(r, r + h)
    y = tape["rate"][take], (tape["lo"][take] + tape["hi"][take]) / 2
    report = {}
    for panel, (corners, edges) in masks.items():
        coverage = 4 * corners.sum(1) + edges.sum(1)
        report[panel] = dict(values=int(coverage.sum()), by_label=coverage.tolist())
    for key, contrast in (
        ("actual", d),
        ("rounded", np.nextafter(d, np.copysign(np.inf, d))),
    ):
        a, b = [loops.predict(chart, contrast, f, u, p) for p in paths]
        for panel, index in masks.items():
            if not report[panel]["values"]:
                continue
            estimate = loops.score(y, a, b, index)
            assert estimate.get("values") == report[panel]["values"]
            report[panel][key] = estimate
    return report


def flag(x, truth):
    a, b = x["actual"], x["rounded"]
    return (
        abs(a["score"] - b["score"]) > 0.1
        or (a["score"] >= 0) != (b["score"] >= 0)
        or (abs(a["score"]) >= 5) != (abs(b["score"]) >= 5)
        or min(a["tail_" + truth], b["tail_" + truth]) < 0.01 / 168
    )


def evaluate(job):
    name, info, tape = job
    _, candidates = ambiguous.launches(info, tape)
    rows = []
    for launch in candidates:
        r = launch["write"]
        h = min(20, info["passes"] - r)
        panels = score(info, tape, launch, h) if h else {}
        truth = ambiguous.read.truth(info, tape, launch)
        for d in panels.values():
            if d["values"]:
                d["flagged"] = flag(d, truth)
        rows.append(
            dict(
                write=r, corner=launch["corner"], horizon=h, truth=truth, panels=panels
            )
        )
    return name, rows


def totals(cases):
    summary = {}
    for p in PANELS:
        pairs = [
            (x["panels"][p], x["truth"])
            for rows in cases.values()
            for x in rows
            if x["horizon"]
        ]
        kept = [(d, t) for d, t in pairs if d["values"]]
        good = [(d["actual"], t) for d, t in kept if not d["flagged"]]
        s = [a["score"] * (1 if t == "a" else -1) for a, t in good]
        summary[p] = dict(
            readable=len(kept),
            flagged=len(kept) - len(good),
            correct=sum(v > 0 for v in s),
            strong=sum(v >= 5 for v in s),
            expected=sum(a["gap"] >= 10 for a, t in good),
        )
    return summary


def run():
    with ProcessPoolExecutor(max_workers=3) as pool:
        cases = dict(pool.map(evaluate, records.cases(ROOT)))
    assert (
        len(cases) == 12
        and sum(bool(x["horizon"]) for rows in cases.values() for x in rows) == 42
    )
    return dict(
        manifest=records.booking.digest(ROOT / "manifest.json"),
        cases=cases,
        summary=totals(cases),
    )


if __name__ == "__main__":
    data = run()
    (HERE / "read.json").write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
    print(json.dumps(data["summary"], indent=1))
