"""All conserved-price thresholds after one binary central intervention."""

import json

import numpy as np

from . import uniform as u

GUARD = 0.1
MASS_ERROR = 0.000203


def prefix_floor(price, change, guard=GUARD):
    """Lower bound for every nonempty proper initial set, allowing price ties."""
    idx = np.argsort(price)
    p, a = price[idx], change[idx]
    # If the last nominal line is inside, every line is inside.
    if p[-1] - p[-2] <= 2 * guard:
        raise ValueError("terminal price gap not certified")
    floors = []
    for k, x in enumerate(p[:-1]):
        j = np.searchsorted(p, x - 2 * guard, side="left")
        # k is the highest nominal index included. Nearby lines can reorder.
        floors.append(a[:j].sum() + np.minimum(0, a[j:k]).sum() + a[k])
    return min(floors)


def trial(g, companion):
    keep = g.data[0][:, 9] == companion
    ids = np.repeat(keep, 5)
    steps = [
        (g.layer(layer)[ids][:, ids], g.generator(layer)[ids][:, ids])
        for layer in u.split_cost.LAYERS
    ]
    a, b, c, d = [gate for gate, _ in steps]
    v = u.bounds(d @ c @ b @ a)
    split = u.split_cost.split(g, companion)[ids]
    weights = (abs(split.conj().T @ v) ** 2).mean(0)
    price = np.zeros(len(v))
    x = v
    for gate, h in steps:
        price += (x.conj() * (h @ x)).sum(0).real
        x = gate @ x
    positive = np.repeat(g.data[0][keep, 4] == 1, 5)
    flip = np.where(positive, -1, 1)
    before = abs(v.conj().T @ v) ** 2 @ weights
    after = abs(v.conj().T @ (flip[:, None] * v)) ** 2 @ weights
    assert max(abs(before.sum() - 1), abs(after.sum() - 1)) < 1e-10
    change = after - before
    p = np.sort(price)
    floor = prefix_floor(price, change)
    assert floor > MASS_ERROR
    return {
        "lines": len(price),
        "least_gap": u.record(np.diff(p).min()),
        "top_gap": u.record(p[-1] - p[-2]),
        "nominal_prefix_min": u.record(change[np.argsort(price)].cumsum()[:-1].min()),
        "guarded_floor": int(np.floor(u.UNIT * floor)),
        "flip_shift": u.record(price @ change),
        "copy_shift": u.record(price @ change / 2),
        "line_total_variation": u.record(np.abs(change).sum() / 2),
    }


def report():
    reg = u.chart()
    u.profile.register(dict(reg, active=list(map(list, u.split_cost.LAYERS))))
    u.radii(reg["holders"])
    g = u.profile.source.guide(False)
    u.embedding(g)
    return {
        "homes": reg["holders"],
        "manifest": reg["manifest"],
        "draws": u.DRAWS,
        "width": u.WIDTH,
        "unit": u.UNIT,
        "guard": u.record(GUARD),
        "prefix_error": u.record(MASS_ERROR),
        "N": trial(g, 4),
        "P": trial(g, 5),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
