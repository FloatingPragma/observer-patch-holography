"""Uniform entropy bound and finite controls on the signed beam."""

import json
from hashlib import sha256
from math import log1p, pi, sqrt
from pathlib import Path

import numpy as np

from . import thermal_path as source

OUT = Path(__file__).with_suffix(".json")


def energies(arm):
    """Canonical energy and volume term of each displacement in a flat ball."""
    x, weights = np.polynomial.legendre.leggauss(5)
    r = arm["flat_radius"]
    speed = arm["flat_speed"]
    lam = sqrt((1 - speed) / (1 + speed))
    z = arm["one_mode"]["centre_value"] - lam * r * x
    u = r * r * (1 - x * x)
    waves = np.array([z, (1 - z * z) / 2, (1 + z * z) / 2])
    grads = lam * np.array([np.ones_like(z), -z, z])
    return pi**2 * ((u * u * grads**2 / 2 + u * waves**2) @ weights)


def soften(n, t):
    return np.sqrt(n / (n + abs(t) ** (1 / 3)))


def size_bound(k, t):
    return 2 * k * abs(t) ** (2 / 3)


def panel(arm):
    costs = energies(arm)
    total = float(sum(costs))
    mode = source.panel(arm)
    n, power = mode["occupation"], mode["power"]
    rows = []
    for t in (1e-3, 1e-9, 1e-15):
        b = size_bound(total, t)
        if b > 0.5:
            raise ValueError("outside uniform bound")
        fraction = float(soften(n, t) ** 2)
        rows.append(
            dict(
                step=t,
                whitened_bound=b,
                relative_entropy_per_step_bound=b * b / (2 * t),
                projected_fraction=fraction,
                projected_modular_slope=fraction * power * log1p(1 / n),
            )
        )
    tail = mode["higher_bands"][-1]
    return dict(
        speed=arm["speed"],
        costs=costs.tolist(),
        slope=float(costs @ [1, 1, -1]),
        band16_linear_radius=tail["radius"],
        band16_softened_fraction=float(soften(tail["occupation"], 0.125) ** 2),
        band16_control_bound=size_bound(total, 0.125),
        trials=rows,
    )


def report():
    raw = source.SOURCE.read_bytes()
    data = json.loads(raw)
    return dict(
        scope="Uniform bound for thermal restrictions of the supplied scalar diamond. Single bands use their own finite basis.",
        group=data["group"],
        manifest_sha256=data["manifest_sha256"],
        beam_sha256=sha256(raw).hexdigest(),
        arms=[panel(arm) for arm in data["arms"]],
        measured_area=None,
        physical_preparation=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
