"""Conformal clock forecasts from measured neutral signs on three rays."""

import json
from math import acosh, cosh, sqrt
from pathlib import Path

import numpy as np

from . import pair_chart as h

OUT = Path(__file__).with_suffix(".json")
DIRECTIONS = {"x": h.r.X, "y": h.r.Y, "z": h.r.Z, "twin": h.r.ALT}


def launch(axis, radius, m=0.5):
    """Known mixture with one uniform slot. The field is hidden and independent."""
    k = m * (np.eye(2) + radius * axis) / 2
    rho = h.r.Q @ k @ h.r.Q.T + (1 - m) * h.r.pure(h.r.S)
    return rho / 2, rho / 2


def norm(x):
    return sqrt(x[0] ** 2 - x[1:] @ x[1:])


def distance(x, y):
    return acosh((x[0] * y[0] - x[1:] @ y[1:]) / (norm(x) * norm(y)))


def echo(d, rates):
    """C→A→C and both orientations of the long baseline A↔B."""
    c, a, b = rates
    times = [2 * d * c, 4 * d * a, 4 * d * b]
    return dict(
        relative=[a / c, b / c],
        echoes=times,
        score=times[0] * (1 / times[1] + 1 / times[2]),
    )


def read(data, pair, arms):
    stops = h.STOPS[pair]
    matrix = h.calibration(data, pair, stops)
    rates = np.stack([h.rates(data, pair, stops, a) for a in arms])
    split = np.linalg.solve(matrix, rates.T).T.reshape(-1, 2, 4)
    xyz = split.sum(axis=1)
    c, a, b = xyz
    contacts = [
        [x[0] - np.linalg.norm(x[1:]), x[0] + np.linalg.norm(x[1:])] for x in (a, b)
    ]
    d = distance(a, b) / 2
    return dict(
        signs=rates.tolist(),
        coordinates=xyz.tolist(),
        contacts=contacts,
        half_baseline=d,
        from_c=[distance(c, x) for x in (a, b)],
        predicted_score=cosh(d),
        inverse_error_gain=float(np.linalg.norm(np.linalg.inv(matrix), np.inf)),
    )


def report():
    digest = h.sha256(h.MANIFEST.read_bytes()).hexdigest()
    if digest != h.r.v.o.ci.g.PIN:
        raise ValueError("unverified slice")
    key, homes = h.r.v.find(h.r.md.GROUP)
    data = [h.taps(key, f) for f in (0, -1)]
    rows = {}
    center = h.rates(data, "24", (5,), launch(h.r.X, 0))[0]
    for name, axis in {**DIRECTIONS, "shift": h.r.X}.items():
        radii = (1 / 3, 0, 0.6) if name == "shift" else (0, 0.6, -0.6)
        arms = [launch(axis, y) for y in radii]
        pairs = {p: read(data, p, arms) for p in h.STOPS}
        held = [h.rates(data, "24", (5,), a)[0] for a in arms]
        x = np.array(pairs["02"]["coordinates"])
        d = pairs["02"]["half_baseline"]
        lengths = np.array([norm(y) for y in x])
        rows[name] = dict(
            pairs=pairs,
            sign24=held,
            forecasts={
                "trace": echo(d, lengths / x[:, 0]),
                "write5": echo(d, lengths / held * (2 * center)),
                "uniform_clocks": echo(d, np.ones(3)),
                "cubic": echo(
                    d, lengths / (x[:, 0] * (1 + 0.5 * (x[:, 1] / x[:, 0]) ** 3))
                ),
                "launch02": echo(d, lengths / (x[:, 0] + x[:, 3])),
            },
        )
    # Freeze the write-five detector on the three signed axes. Test an unused orientation.
    c = rows["x"]["sign24"][0]
    v = np.array(
        [(rows[i]["sign24"][1] - rows[i]["sign24"][2]) / (1.2 * c) for i in "xyz"]
    )
    delta = 0.6 * (v[0] + v[1]) / sqrt(2)
    return dict(
        group=h.r.md.GROUP,
        homes=homes.tolist(),
        manifest_sha256=digest,
        normalized_write5=v.tolist(),
        normalized_determinant=1 - v @ v,
        twin_sign24_prediction=[c, c * (1 + delta), c * (1 - delta)],
        rows=rows,
        measured_echo=None,
        measured_proper_clock_ratio=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
