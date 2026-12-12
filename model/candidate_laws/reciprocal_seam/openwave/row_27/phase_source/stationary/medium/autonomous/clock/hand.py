"""Does changing the strengths of two transition lines shift the clock at B?"""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from .. import response as a

HERE = Path(__file__).resolve().parent
X, Y = (a.S + 1) / 2, (a.S - 1) / 2
A = (1 - 1 / a.S) / 2
DELAYS = np.array(list(product([0, 1], repeat=3))) @ (np.pi / np.array([X, Y, X + Y]))
PHASE = np.pi * np.array([0.5, -0.5, 0.25, -0.25])
TIME = np.arange(8)
STEP = 0.01


def filter_pair(v):
    for angle in (X, Y):
        v = v[:-2] + v[2:] - 2 * np.cos(angle) * v[1:-1]
    return v


def pulses():
    h, _, _, _, labels = a.measure.local()
    q = labels - 1
    cost, u = np.linalg.eigh(h)

    # All 90 amplitudes and the actual three charge bins.
    def read(angle, rate):
        bank = []
        for sign in (-1, 1):
            tagged = np.exp(1j * sign * angle * q) * u[:, 0]
            delayed = (np.exp(-1j * np.outer(DELAYS, cost)) * (tagged @ u)) @ u.T
            kicked = delayed[:, None, :] * np.exp(1j * np.outer(PHASE, q))[None]
            wave = (
                (kicked @ u)[:, :, None, :] * np.exp(-1j * np.outer(TIME * rate, cost))
            ) @ u.T
            bank.append((abs(wave) ** 2).mean(axis=0) @ np.eye(3)[labels])
        return (bank[0] + bank[1]) / 2

    return read


def impulse(counts):
    plus, minus, half, other = counts @ np.array([-1, 0, 1])
    return (1 - np.sqrt(2)) * (plus - minus) / 2 + half - other


def lines(theta):
    lam = 1 - np.cos(theta)
    p = A * np.sin(theta) ** 2
    r = A * (1 - A) * lam**2
    return np.array([2 * A * (1 - 2 * p - r), 2 * (1 - A) * (p - r)])


def data():
    read = pulses()
    values = {}
    raw = {}
    basis = np.sin(np.outer(TIME, [X, Y]))
    for tag, theta in [("ground", 0), ("third", np.pi / 3), ("quarter", np.pi / 2)]:
        counts = read(theta, 1)
        np.testing.assert_allclose(counts.sum(axis=-1), 1, atol=4e-14, rtol=0)
        z = impulse(counts)
        fit = np.linalg.solve(basis[1:3], z[1:3])
        np.testing.assert_allclose(fit, lines(theta), atol=1e-12, rtol=0)
        np.testing.assert_allclose(basis @ fit, z, atol=1e-12, rtol=0)
        raw[tag] = z
        row = dict(
            counts=counts.tolist(),
            impulse=z.tolist(),
            fit=fit.tolist(),
            error=float(np.max(abs(z[3:] - basis[3:] @ fit))),
        )
        if tag in ("ground", "third"):
            high = impulse(read(theta, 1 + STEP))
            low = impulse(read(theta, 1 - STEP))
            shifted = (high - low) / (2 * STEP)
            slope = filter_pair(shifted)
            derivative = (TIME[:, None] * np.cos(np.outer(TIME, [X, Y]))) @ (
                fit * [X, Y]
            )
            row["control"] = dict(
                plus=high.tolist(),
                minus=low.tolist(),
                filter=slope.tolist(),
                limit=filter_pair(derivative).tolist(),
            )
        values[tag] = row
    response = -3 * raw["ground"] + 4 * raw["third"] - raw["quarter"]
    analytic = 4 * A * ((1 - A) * basis[:, 1] - 2 * A * basis[:, 0])
    np.testing.assert_allclose(response, analytic, atol=1e-12, rtol=0)
    return dict(
        X=X,
        Y=Y,
        a=A,
        phase=PHASE.tolist(),
        delay=DELAYS.tolist(),
        step=STEP,
        readings=values,
        transfer=response.tolist(),
        filter=filter_pair(response).tolist(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = data()
    if args.verify:
        a.g.verify(result, json.loads((HERE / "readings.json").read_text()))
        print("Verified impulse strengths, held times and the rate-change controls.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
