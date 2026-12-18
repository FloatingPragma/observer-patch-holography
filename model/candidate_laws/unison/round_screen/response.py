"""Two separate retarded response measurements. The quiet-state step is conditional."""

import json
from pathlib import Path
import numpy as np
from scipy.special import eval_legendre
from scipy.optimize import minimize_scalar

from . import bands, geometry, latitude, receive, series


def fit(data, position, training=64):
    age = np.arange(1, len(data) + 1) - (0 if position else 0.5)
    basis = np.sin if position else np.cos
    if len(data) <= training:
        raise ValueError("no held ages")

    def measure(theta):
        x = basis(age * theta)
        a = x[:training]
        return x * (a @ data[:training]) / (a @ a), (a @ data[:training]) / (a @ a)

    def loss(theta):
        return np.linalg.norm((measure(theta)[0] - data)[:training]) ** 2

    grid = np.linspace(0.00001, np.pi - 0.00001, 2049)
    best = int(np.argmin([loss(t) for t in grid]))
    if best in (0, len(grid) - 1):
        raise ValueError("unresolved line")
    theta = minimize_scalar(
        loss,
        bounds=(grid[best - 1], grid[best + 1]),
        method="bounded",
        options={"xatol": 1e-12},
    ).x
    signal, amp = measure(theta)

    def err(s):
        return float(np.linalg.norm((signal - data)[s]) / np.linalg.norm(data[s]))

    return float(theta), float(amp), err(slice(training)), err(slice(training, None))


def read(log, tape, offset):
    surface = geometry.chart(log["faces"])
    source = log["faces"][0][0]
    bundle = tape["rate"][offset:]
    F = bundle[0, source, 3]
    if F <= 0:
        raise ValueError("no initial launch")
    x = surface.xyz @ surface.xyz[source]
    angles = np.array([eval_legendre(ell, x) for ell in range(5)])
    project = angles * np.sqrt(surface.area / surface.area[source])
    factor = surface.radius / (bands.H * bands.SPEED)
    out = {}
    for name, channel in (("rate", 1), ("close", 2)):
        series_data = bundle[:, :, channel] @ project.T / F
        rows = []
        for ell, v in enumerate(series_data.T):
            t, a, early, late = fit(v, channel == 2)
            energy = t * factor
            ratio = (ell + 0.5) * a / energy if channel == 1 else (2 * ell + 1) * a
            rows.append(
                dict(energy=energy, amplitude=a, power=ratio, early=early, late=late)
            )
        out[name] = rows
    return out


def line(data, name, order):
    weights = np.array([d["power"] for d in data[name]])
    frequency = np.array([d["energy"] for d in data[name]])
    # Deterministic product of fitted amplitudes on one experiment.
    # No replication or error reduction is claimed.
    modes, coupling, profile, _ = latitude._table(order)
    strength = weights[modes].prod(axis=1)
    damping = np.exp(-frequency[modes].sum(axis=1))
    return strength @ coupling, (strength * damping) @ coupling @ profile


def audit(log, tape, offset):
    r = read(log, tape, offset)
    ell = np.array(latitude.LINES)[:, 1]
    n = np.array(latitude.LINES)[:, 0]
    gain = (n + 1) * (n + 2) - ell * (ell + 1)
    for tag, one, two in [("forward", "rate", "close"), ("reverse", "close", "rate")]:
        a, depth1 = line(r, one, 2)
        b, depth2 = line(r, two, 4)
        r[tag] = dict(
            square=a.tolist(),
            fourth=b.tolist(),
            ratio=(b / (a * gain)).tolist(),
            depth=(depth1 + depth2).tolist(),
        )
    return r


def run():
    rows = {}
    for key in [1804, 2804, 3804, "series"]:
        log, tape, receipt = receive.both(key)
        r = audit(log, tape, series.OFFSET if key == "series" else 0)
        rows[key] = dict(receipts=receipt, **r)
    return rows


if __name__ == "__main__":
    r = run()
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(r, indent=2, allow_nan=False) + "\n"
    )
    for key, d in r.items():
        print(key)
        for name in ("rate", "close"):
            print(
                name,
                np.round([v["power"] for v in d[name]], 4),
                max(v["late"] for v in d[name]),
            )
        for tag in ["forward", "reverse"]:
            print(tag, np.round(d[tag]["ratio"], 3), np.round(d[tag]["depth"], 3))
