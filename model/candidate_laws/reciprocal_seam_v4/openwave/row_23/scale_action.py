"""Infer a frozen-link quadratic action from sharp trimer rates and test a held pitch."""

from itertools import pairwise
import json
from math import acos, cos, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm, toeplitz
from scipy.optimize import brentq

from ..rest_reference import spatial_gap as guide

OUT = Path(__file__).with_suffix(".json")
WAVES = {
    "balanced": np.array([1, -1, -1, 1, 1, -1, -1]),
    "insert": np.array([1, -1, -1, 1, 1, -1, 1]),
    "uniform": np.array([1, -1, 1, -1, 1, -1, 1]),
}


def source():
    data = json.loads(guide.INPUT.read_bytes())
    assert data["manifest"] == guide.PIN and data["packet_sha256"] == guide.SOURCE
    return next(x for x in data["sources"] if x["entry"] == 1235)


def apparatus(src, row, control="native"):
    sector, ix = guide.guide(src, row)
    order = [sector.edges.index(e) for e in pairwise(src["path"][-8:])]
    flux = np.asarray(sector.fluxes)[np.ix_(ix, order)]
    x = WAVES[row["pattern"]]
    assert np.array_equal(flux[0], (row["f"] + 1.5) * x - 1.5)
    assert np.array_equal(np.diff(flux, axis=0), 3 * np.eye(7))
    # Extra prices on all seven readings, including frozen links. Controls only.
    if control == "neighbours":
        change = 0.3 * (flux[:, 1:] * flux[:, :-1]).sum(axis=1) / 108
    elif control == "hidden":
        change = 0.3 * (flux[:, 1] - flux[:, 2]) * (flux[:, 3] - flux[:, 4]) / 108
    else:
        assert control == "native"
        change = np.zeros(8)

    def h(active):
        return sector._generator(active)[np.ix_(ix, ix)] + np.diag(change)

    singles = [h([k]) for k in order]
    full = [h(layer) for layer in sector.layers]
    return singles, full


def rates(src, row, control):
    singles, full = apparatus(src, row, control)
    # In an isolated trimer the later endpoint initially waits on a sharp seat.
    trimer = []
    for i in range(6):
        block = slice(i, i + 3)
        a, b = (expm(-1j * h[block, block]) for h in singles[i : i + 2])
        trimer.append([abs((a @ b @ a)[0, 0]) ** 2, abs((b @ a @ b)[2, 2]) ** 2])
    hop = [abs(expm(-1j * h)[i + 1, i]) ** 2 for i, h in enumerate(singles)]
    a, b = (expm(-1j * h) for h in full)
    return dict(
        hop=hop,
        left=[v[0] for v in trimer],
        right=[v[1] for v in trimer],
        fifth=abs((a @ b @ a @ b @ a)[4, 4]) ** 2,
    )


def angle(p, q, rate):
    r = 1 - p
    return acos((r * r + p * p * (1 - q) - rate) / (2 * r * p * sqrt(1 - q)))


def decode(record):
    """Read seven one-hop and eight terminal probabilities. No pattern or price input."""
    p = record["hop"]
    left = [angle(p[i], p[i + 1], record["left"][i]) for i in range(2)]
    right = [angle(p[i + 1], p[i], v) for i, v in enumerate(record["right"])]

    def terms(t, hop):
        w = acos(sqrt(1 - hop) * cos(t))
        b = w * sqrt(1 - hop) * sin(t) / sin(w)
        return b, w * sqrt(hop) / sin(w)

    # At fixed transfer u = b - theta is a contraction in h = 2(b + theta).
    u = np.zeros(7)
    for _ in range(24):
        common = (left[1] + right[0] + u[0] - u[2]) / 2
        h = np.r_[left[0] - common - u[1], common - np.array(right) - u[:-1]]

        def root(hop, value):
            return brentq(
                lambda t: 2 * (terms(t, hop)[0] + t) - value, -1.5, 1.5, xtol=1e-15
            )

        theta = np.array([root(hop, v) for hop, v in zip(p, h, strict=True)])
        b, g = np.array([terms(t, hop) for t, hop in zip(theta, p, strict=True)]).T
        if max(abs(b - theta - u)) < 1e-14:
            return b, g, common
        u = b - theta
    raise ValueError("unresolved inverse")


def fifth(detuning, g, fee):
    """Sharp held charge forecast, retaining waits at both ends."""
    price = np.r_[0, 2 * np.cumsum(detuning)]
    a, b = [np.diag(price) for _ in range(2)]
    for j in range(7):
        layer = (a, b)[j % 2]
        layer[j : j + 2, j : j + 2] += [[g + fee, -g], [-g, g + fee]]
    a, b = expm(-1j * a), expm(-1j * b)
    return abs((a @ b @ a @ b @ a)[4, 4]) ** 2


def calibrate(records):
    b, g, common = decode(records["balanced_-1"])
    change = decode(records["insert_-1"])[0] - b
    kernel = toeplitz(change[::-1] / 3)
    centre = b - 1.5 * kernel @ WAVES["balanced"]
    return kernel, centre, g[0], common - g[0]


def study(src, control):
    records = {
        f"{row['pattern']}_{row['f']}": rates(src, row, control)
        for row in src["settings"]
    }
    kernel, centre, g, fee = calibrate(records)
    held = {}
    for key, row in records.items():
        name, field = key.split("_")
        detuning = centre + 3 * (int(field) + 1.5) * kernel @ WAVES[name]
        observed = decode(row)[0]
        held[key] = dict(
            predicted=fifth(detuning, g, fee),
            observed=row["fifth"],
            max_gradient_error=max(abs(2 * (detuning - observed))),
        )
    response = {}
    for name, x in WAVES.items():
        for f in (-1, 0):
            plus, minus = [decode(records[f"{name}_{i}"])[0] for i in (f, -3 - f)]
            y = (plus - minus) / (6 * (f + 1.5))
            response[f"{name}_{f}"] = dict(
                column=y.tolist(),
                central=x[1:5] @ y[1:5] / 4,
                relative=x[1:5] @ y[1:5] / (4 * g),
            )
    return dict(
        records=records,
        kernel=kernel[0].tolist(),
        centre=centre.tolist(),
        exchange=g,
        fee=fee,
        held=held,
        response=response,
    )


def report():
    src = source()
    return dict(
        manifest=guide.PIN,
        packet=guide.SOURCE,
        holders=src["path"][-8:],
        controls={
            control: study(src, control)
            for control in ("native", "neighbours", "hidden")
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
