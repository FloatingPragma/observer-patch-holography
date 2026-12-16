"""First unbooked contact on the four minimum-price neutral stars."""

import json
from math import hypot, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ... import dynamics as dyn
from ..row_04 import rail_tag as rt

OUT = Path(__file__).with_suffix(".json")


def hop(n):
    w = hypot(dyn.RATE, n / (2 * dyn.PHASE_DENOMINATOR))
    return (dyn.RATE * sin(w) / w) ** 2


def guide():
    ids, data = rt.inputs()
    edges = [(i, j) for i, j, *_ in sorted(data["edges"], key=lambda e: e[-1])]
    # Sharp A with three distinct colours. The tree has no compensating exterior.
    label = dict(zip(ids, (1, 5, 2, 0, 0, 0, 0, 3, 0, 0, 0), strict=True))
    E = [int(j == 1) - int(i == 1) for i, j in edges]
    s = dyn.Sector([(ids[i], ids[j]) for i, j in edges], label, E)
    assert not any(s.exterior)
    words = np.array(s.words)[:, [s.owners.index(i) for i in ids]]
    price = (np.array(s.fluxes) ** 2).sum(axis=1)
    # The induced occupied subgraph is a forest on four vertices.
    count = sum((words[:, i] != 0) & (words[:, j] != 0) for i, j in edges)
    return s, words, price, count < 3


def first(s, selected):
    """Restrict the actual matching to its invariant orbits, then exponentiate."""
    rows = selected
    for k in s.layers[0]:
        rows = np.union1d(rows, s.swaps[k, rows])
    eye = np.eye(len(rows))
    exchange = np.zeros_like(eye)
    for k in s.layers[0]:
        perm = np.searchsorted(rows, s.swaps[k, rows])
        assert np.array_equal(rows[perm], s.swaps[k, rows])
        exchange += dyn.RATE * (eye - eye[perm])
    u = expm(-1j * (exchange + np.diag(s.electric[rows])))
    return rows, u[:, np.searchsorted(rows, selected)], exchange


def report():
    s, words, price, split = guide()
    selected = np.flatnonzero(price == 3)
    rows, u, _ = first(s, selected)
    assert len(selected) == 24
    centres = np.argmax(words[selected] == 5, axis=1)
    ids, _ = rt.inputs()
    tab = {}
    for j, name in enumerate(rt.NAMES):
        if j not in centres:
            continue
        prob = abs(u[:, np.flatnonzero(centres == j)[0]]) ** 2
        tab[name] = dict(
            centre=ids[j],
            split=float(prob @ split[rows]),
            electric_gain=float(prob @ (price[rows] - 3) / dyn.PHASE_DENOMINATOR),
            prices={
                str(v): float(prob[price[rows] == v].sum())
                for v in np.unique(price[rows])
            },
        )
    return dict(
        min_price=int(min(price)),
        min_split=int(min(price[split])),
        charge_placements=len(words) // 6,
        leaf_hop=hop(1),
        centre_hop=hop(8),
        all_age_sum_floor=1 - sqrt(1 - hop(1)),
        stars=tab,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
