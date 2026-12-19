"""Conditional volume bounds from two regular extensions of each fitted angular sky."""

import json
import numpy as np

from . import impulse, sky, angular

N = 16384


def volume(coef, floor, power):
    """Return ratios to Euclidean volume at the same assumed radar label."""
    assert 0 < floor <= coef[0] < 1
    # Lower endpoint at the left boundary of each radial cell, upper at right.
    u = np.linspace(0, 1, N + 1)
    m = 1 + u**power * (coef[0] - 1)
    qmin = 1 + u**power * (floor - 1)
    var = sum(
        np.sum(coef[j * j : (j + 1) ** 2] ** 2) * u ** (2 * (j + power))
        for j in range(1, 5)
    )
    low = 1 / m
    high = low + var / (m * m * qmin)
    shell = np.diff(u**3)
    return [float(shell @ low[:-1] - 1e-9), float(shell @ high[1:] + 1e-9)]


def extend(row):
    c = np.array(row["coeff"])
    floor, top = sky.positive(c)
    assert floor > 0 and top < 1
    return dict(
        mean=c[0],
        bounds=[floor, top],
        area=[1 / c[0], 1 / floor],
        smooth=volume(c, floor, 2),
        thin=volume(c, floor, 32),
        centre_Rkk=6 * (c[0] - 1) / angular.chart(3)[-1]["r0"] ** 2,
    )


def run():
    raw = json.loads((impulse.HERE / "sampling.json").read_bytes())
    angles = json.loads((impulse.HERE / "angular.json").read_bytes())
    out = {}
    for key, window in raw["cases"].items():
        if not key.startswith("L3"):
            continue
        profiles = {k: extend(row["parity"]) for k, row in window.items()}
        early = profiles["2-8"]["smooth"]
        late = profiles["65+"]
        report = angles["cases"][key]
        last = report["windows"]["65+"]
        first = report["first"]
        sigma = angles["panels"]["L3"]["chart"]["se"]
        lower = [first[2] - first[i] - angles["z"] * sigma * np.sqrt(2) for i in [0, 1]]
        lower.append(first[2] - last["B"] - angles["z"] * np.hypot(sigma, last["se"]))
        out[key] = dict(
            profiles=profiles,
            rise_min=late["smooth"][0] / early[1],
            fall_max=late["thin"][1] / early[0],
            cone_difference_low=lower,
        )
    return dict(radial_cells=N, cases=out)


if __name__ == "__main__":
    (impulse.HERE / "ball.json").write_text(
        json.dumps(run(), indent=1, allow_nan=False) + "\n"
    )
