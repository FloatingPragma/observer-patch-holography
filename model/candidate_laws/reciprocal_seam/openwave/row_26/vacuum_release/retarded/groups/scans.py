"""Isolated reciprocal-seam energy scans before a neutral group is driven or released."""

import argparse
from math import exp, pi, sqrt
from pathlib import Path
import json

import numpy as np

from ......electric import swap_term
from .....receipts import matches
from ...boundary import HEIGHT, KAPPA, images

HERE = Path(__file__).resolve().parent
PORTS = (5, 1, 2, 3)
UPPER = 4
ORDERS = {
    "unit": [(-1, 1 / 2), (1, 1 / 2)],
    "control": [(0, 2 / 3), (-2, 1 / 6), (2, 1 / 6)],
}
ANGLES = np.arange(4) * pi / 3
U = np.column_stack((np.cos(np.arange(6) * pi / 3), np.sin(np.arange(6) * pi / 3)))
V = (U + np.roll(U, -1, axis=0)) / 3
SCALE = 10**12


def readout(z, f1, f2):
    """Sum the six odd probabilities and read the one-hop uniform port."""
    work = 0.0
    uniform = 0.0
    for j in range(6):
        a, b, c = z[j - 1], z[j], z[(j + 1) % 6]
        work += (abs(a) ** 2 + abs(b) ** 2 - 2 * f1 * (a.conjugate() * b).real) / 2
        # At corner j two inward paths interfere, and the outward
        # endpoint has one parent. Trace over the common electric record.
        uniform += (
            abs(a) ** 2 + abs(c) ** 2 + 2 * f2 * (a.conjugate() * c).real + abs(b) ** 2
        ) / 9
    return np.array([work, uniform])


def ring(stock, orders, k1, k2):
    swap = swap_term(UPPER, stock)
    assert (swap.left, swap.right) == (stock, UPPER)
    q = swap.flux
    f1, f2 = [exp(-q * q * k / (4 * KAPPA)) for k in (k1, k2)]
    record = np.zeros((2, 4))
    kick = np.zeros((3, 4))
    for winding, weight in orders:
        z = np.exp(1j * winding * np.arange(6) * pi / 3) / sqrt(6)
        for site in range(6):
            for index, theta in enumerate(ANGLES):
                y = z.copy()
                y[site] *= np.exp(1j * q * theta)
                record[:, index] += weight * readout(y, f1, f2) / 6
        for i, axis in enumerate(U[:3]):
            for j, k in enumerate((0, pi, -pi, 2 * pi)):
                y = z * np.exp(1j * k * (V @ axis))
                kick[i, j] += weight * readout(y, f1, f2)[0]
    return dict(
        rim=np.rint(SCALE * record[0]).astype(int).tolist(),
        port=np.rint(SCALE * record[1]).astype(int).tolist(),
        kicks=np.rint(SCALE * kick).astype(int).tolist(),
    )


def curvature(bins):
    a, b, c, d = bins
    return (43 * a - 48 * b - 16 * c + 21 * d) / (6 * SCALE)


def weigh(row):
    """Only isolated mean counters enter the inference."""
    kicks = np.array(row["kicks"])
    assert np.all(kicks[:, 1] == kicks[:, 2])
    response = kicks[:, 3] - kicks[:, 0]
    assert response[0] > 0 and np.all(response == response[0])
    return (
        float(8 * SCALE / response[0]),
        -3 * curvature(row["rim"]),
        -13.5 * curvature(row["port"]),
    )


def group(records):
    m, a, b = np.array([weigh(row) for row in records]).T
    mass = sum(m)
    weights = m / mass
    return dict(
        mass=round(float(mass), 10),
        fractions=np.round(weights, 11).tolist(),
        source=round(float(sum(a)), 10),
        receiver=round(float(weights @ b), 10),
    )


def calculate():
    k1, _, _, k2, _ = images(576)[0]
    gamma = 1.5
    speed = sqrt(gamma) / 3
    K = HEIGHT / (4 * pi * KAPPA * gamma**1.5)
    data = {}
    for label, orders in ORDERS.items():
        records = [ring(stock, orders, k1, k2) for stock in PORTS]
        total = group(records)
        data[label] = dict(
            counters=records,
            inertias=[round(weigh(r)[0], 10) for r in records],
            **total,
        )
    pairs = []
    for n_source, n_probe in ((1, 1), (2, 1), (1, 2), (2, 3)):
        for name, probe in data.items():
            source = data["unit"]
            source_mass = n_source * source["mass"]
            # Read the combined released centroid from the repeated records.
            receiver = group(probe["counters"] * n_probe)
            strength = group(source["counters"] * n_source)["source"]
            coefficient = pi * K * K * strength * receiver["receiver"] / (128 * speed)
            pairs.append(
                dict(
                    source_copies=n_source,
                    receiver_copies=n_probe,
                    receiver=name,
                    source_mass=round(source_mass, 9),
                    receiver_mass=receiver["mass"],
                    inward=round(coefficient, 16),
                    per_source_mass=round(coefficient / source_mass, 18),
                )
            )
    return dict(
        scale=SCALE,
        stocks=list(PORTS),
        flat_k1=round(float(k1), 12),
        flat_k2=round(float(k2), 12),
        groups=data,
        predictions=pairs,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    if not __debug__:
        raise RuntimeError("Replays require assertions")
    data = calculate()
    if p.parse_args().verify:
        assert matches(HERE / "scans.json", data)
        print("Neutral group energy and recoil scans verified.")
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
