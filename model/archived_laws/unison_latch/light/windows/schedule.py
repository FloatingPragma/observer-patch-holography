"""Earliest common appointment times from the delivered orders alone."""

import json
from pathlib import Path

import numpy as np

from ....unison_loom import reader
from ....unison_reply import front, packet
from ..refinement import chart
from . import paths

OUT = Path(__file__).with_suffix(".json")
RHO = 0.995
TRIAL = 1.26
BUDGET = 4.65


def sites(info):
    """First the 120 side midpoints, then the 80 home centres."""
    edges, n = chart.bearings(info)
    faces = np.asarray(info["faces"])
    points = chart.unit(np.vstack((n[edges].sum(axis=1), n[faces].sum(axis=1))))
    p = np.column_stack((RHO * points, np.full(len(points), np.sqrt(1 - RHO**2))))
    lengths = 2 * np.arcsin(np.linalg.norm(p[:, None] - p[None, :], axis=-1) / 2)
    pairs = reader.layout(info).pair
    slot = np.full((len(faces), len(faces)), -1, dtype=int)
    for e, (a, b) in enumerate(pairs):
        if set(edges[e]) != set(faces[a]).intersection(faces[b]):
            raise ValueError("different contact order")
        slot[a, b] = slot[b, a] = e
    return lengths, slot


def solve(lengths, slot, visits):
    """Earliest within-period times in angular units, plus a critical chain."""
    count = len(slot)
    m = len(lengths) - count
    homes = np.arange(m, m + count)
    order = slot[np.arange(count)[:, None], visits]
    if (order < 0).any() or not (np.bincount(order.ravel(), minlength=m) == 2).all():
        raise ValueError("missing or invalid appointment")
    prev = homes.copy()
    earliest = np.zeros(len(lengths))
    parent = np.full(m, -1, int)
    for a, b in front._contacts(visits):
        e = slot[a, b]
        if parent[e] != -1:
            raise ValueError("repeated appointment")
        x, y = prev[a], prev[b]
        value, x0 = max((earliest[z] + lengths[z, e], z) for z in (x, y))
        earliest[e] = value
        parent[e] = x0
        prev[a] = prev[b] = e
    if (parent < 0).any():
        raise ValueError("missing appointment")
    back = earliest[prev] + lengths[prev, homes]
    dst = int(back.argmax())
    k = int(prev[dst])
    chain = []
    while k < m:
        chain.append(k)
        k = int(parent[k])

    # Verify every leg using the local itineraries, including both copies
    # of each rendezvous. Contrast with independent unsynchronized trips.
    route = np.column_stack((homes, order, homes))
    legs = lengths[route[:, :-1], route[:, 1:]]
    epochs = np.column_stack((np.zeros(count), earliest[order], back))
    waits = np.diff(epochs, axis=1) - legs
    if waits.min() < -1e-12:
        raise ValueError("travel exceeds assigned time")
    return dict(
        budget=float(back[dst]),
        independent=float(legs.sum(axis=1).max()),
        start=k - m,
        contacts=chain[::-1],
        finish=dst,
        earliest=earliest[:m],
        back=back,
    )


def report():
    controls = paths.controls()
    rows = []
    for seed, (info, tape, _) in controls.items():
        if info["level"] != 1 or len(tape["lab"]) != info["passes"]:
            raise ValueError("expected ordinary L1 history")
        lengths, slot = sites(info)
        for w, visits in enumerate(tape["lab"], 1):
            result = solve(lengths, slot, visits)
            result.pop("back")
            result.pop("earliest")
            rows.append(dict(seed=seed, write=w, **result))
    budgets = np.asarray([x["budget"] for x in rows])
    worst = rows[int(budgets.argmax())]
    if not np.all(budgets <= BUDGET):
        raise ValueError("proposed common budget insufficient")
    return dict(
        receipt=packet.digest(paths.W.paths("opening")[0]),
        rho=RHO,
        openings=len(controls),
        writes=len(rows),
        meetings=120 * len(rows),
        min_budget=float(budgets.min()),
        max_budget=worst["budget"],
        worst=[worst["seed"], worst["write"]],
        common_budget=BUDGET,
        trial=TRIAL,
        trial_passes=int((budgets <= TRIAL).sum()),
        independent_passes=sum(x["independent"] <= TRIAL for x in rows),
        schedules=rows,
    )


if __name__ == "__main__":
    data = report()
    if OUT.exists() and data != json.loads(OUT.read_bytes()):
        raise ValueError("changed schedule")
    if not OUT.exists():
        OUT.write_text(
            json.dumps(data, separators=(",", ":"), allow_nan=False).replace(
                '},{"seed":', '},\n{"seed":'
            )
            + "\n"
        )
    print({k: v for k, v in data.items() if k != "schedules"})
