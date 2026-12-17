"""One electric bit tests both low-price lines without reading their price."""

import json

import numpy as np

from ..row_13.colour_guard import WORDS
from . import uniform as u

STOPS = (1, 5, 9, 13, 17)
MINIMUM = {4: 0.2883, 5: 0.2437}
COLUMNS = (
    "price",
    "centre",
    "shell1",
    "shell2",
    "shell3",
    "rim",
    "tags",
    "cut_rise",
    "centre_rise",
)


def rise(v, bit, price):
    """Conserved-price change on each sweep line after a phase flip."""
    reversal = 1 - 2 * np.repeat(bit, 5)
    transition = abs(v.conj().T @ (reversal[:, None] * v)) ** 2
    assert max(abs(transition.sum(0) - 1)) < 1e-10
    return transition.T @ price - price


def envelopes(loss, selected, stats, threshold):
    """One common mixture and a loss threshold, with finite delay allowances."""
    other = np.arange(len(loss)) != selected
    gap = loss[selected] - loss[other]
    assert min(gap) > 0.028
    budget = loss[selected] - threshold + 0.000121
    assert 0 < budget < 0.00055
    diff = (stats[other] - stats[selected]) / gap[:, None]
    # Price per sweep, charge in units of e, then tag and price changes.
    err = np.array(
        [0.0031, 0.00013, 0.00025, 0.00025, 0.00025, 0.00025, 0.00013, 0.013, 0.013]
    )
    bottom = stats[selected] + budget * np.minimum(0, diff.min(0)) - err
    top = stats[selected] + budget * np.maximum(0, diff.max(0)) + err
    return {
        "minimum_loss": u.record(threshold),
        "other_weight_cap": int(np.ceil(u.UNIT * budget / min(gap))),
        "lower": np.floor(bottom * u.UNIT).astype(int).tolist(),
        "upper": np.ceil(top * u.UNIT).astype(int).tolist(),
    }


def trial(g, frame, companion, radii):
    keep = g.data[0][:, 9] == companion
    ids = np.repeat(keep, 5)
    steps = [
        (g.layer(k)[ids][:, ids], g.generator(k)[ids][:, ids])
        for k in u.split_cost.LAYERS
    ]
    a, b, c, d = [gate for gate, _ in steps]
    v = u.bounds(d @ c @ b @ a)
    cuts = g.data[3][keep, :9]
    q = np.diff(cuts, axis=1, prepend=0)
    assert np.all(cuts[:, 8] == (0 if companion == 4 else 3))
    parity = (cuts[:, 2] - cuts[:, 8]) % 2 == 0
    yes = np.repeat(parity, 5)
    p = (abs(v[yes]) ** 2).sum(0)
    price = np.zeros(len(v))
    x = v
    for gate, h in steps:
        price += (x.conj() * (h @ x)).sum(0).real
        x = gate @ x
        assert max(abs((abs(x[yes]) ** 2).sum(0) - p)) < 1e-9
    selected = price.argmin()
    other = np.arange(len(v)) != selected
    x = (1 - 2 * yes[:, None]) * v
    record = {}
    for t in range(1, STOPS[-1] + 1):
        x = steps[(t - 1) % 4][0] @ x
        if t in STOPS:
            loss = p - (abs(x[yes]) ** 2).sum(0)
            record[str(t)] = u.record(np.array([loss[selected], max(loss[other])]))
    # The maximum loss, the minimum price and the maximum cut rise must agree.
    cut_rise = rise(v, parity, price)
    centre_rise = rise(v, q[:, 4] > 0, price)
    assert selected == loss.argmax() == cut_rise.argmax()
    colours = v.reshape(252, 5, -1)
    radial = (abs(colours) ** 2).sum(1).T @ (q @ np.eye(5)[radii]) / 3
    # Conditional on the balanced word inventory, each matched pair has a different colour.
    grouped = ((q > 0).reshape(252, 3, 3).sum(2) == 2).all(1)
    paired = (WORDS[:, ::2] == WORDS[:, 1::2]).all(1)
    hits = np.einsum("rc,lct->lrt", frame[paired], colours[grouped], optimize=True)
    tags = (abs(hits) ** 2).sum((0, 1))
    stats = np.column_stack([price, radial, tags, cut_rise, centre_rise])
    flat = u.split_cost.split(g, companion)[ids]
    flat_weights = (abs(flat.conj().T @ v) ** 2).mean(0)
    return {
        "target": u.record(stats[selected]),
        "before": u.record(p[selected]),
        "next_price": u.record(price[other].min()),
        "next_cut_rise": u.record(cut_rise[other].max()),
        "mean_price": u.record(price.mean()),
        "flat_loss": u.record(flat_weights @ loss),
        "at_stop": record,
        **envelopes(loss, selected, stats, MINIMUM[companion]),
    }


def report():
    reg = u.chart()
    u.profile.register(dict(reg, active=list(map(list, u.split_cost.LAYERS))))
    r = u.radii(reg["holders"])
    g = u.profile.source.guide(False)
    frame = u.embedding(g)
    return {
        "manifest": reg["manifest"],
        "homes": reg["holders"],
        "unit": u.UNIT,
        "width": u.WIDTH,
        "draws": u.DRAWS,
        "columns": list(COLUMNS),
        "N": trial(g, frame, 4, r),
        "P": trial(g, frame, 5, r),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
