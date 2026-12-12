"""Identical colour markers. Compare one impulse with a continuing drive."""

import argparse
import json
from pathlib import Path
from itertools import product
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.clock_pair.measure import (
    COEFF,
    RADII,
    U,
    C,
    grids,
    opening,
    potential,
    propagate,
    window,
    check,
)

HERE = Path(__file__).resolve().parent


def cross(E, r):
    a, p = opening(0, 1)
    return (
        p
        @ np.array([[potential(E, x, y + 3 * r * U[1]) for y in a] for x in a])
        @ p.T
        / 54
    )


def stream(X, local, F, D, Y, wait=None, correction=True):
    # Centres (0,1) and (R,R+1) along direction one. A single impulse at
    # preparation (wait=None), or all slots through fixed wait.
    n = np.arange(len(D))[:, None]
    s = 0 if wait is None else wait - n
    T = n if wait is None else wait
    traces = np.zeros((len(n), len(RADII), 2))
    for a, b, sign in product(range(2), range(2), (-1, 1)):
        j = 1 + b - a
        # Receiver spectator C is inner, i.e. order - at 1 and + at 0.
        u = X[j, :, 1, 0] + X[2 - b - a, :, 1, 0] + (2 * b - 1) * X[2 - b - a, :, 1, 1]
        v = X[j, :, 0, 1] + X[b + a, :, 0, 1] + sign * X[b + a, :, 1, 1]
        if not correction:
            u = u + local[1 - a, a] + sign * local[1, 1]
        d = D[:, :, j]
        y = Y[:, :, j]
        alpha = 2 * s * u
        beta = 2 * T * v
        # One half for the source contact and one half for its other order.
        traces[:, :, b] += (
            -2
            * F**2
            * np.sin(16 * y)
            * (
                np.sinh(16 * d) * np.cos(alpha) * np.cos(beta)
                + np.cosh(16 * d) * np.sin(alpha) * np.sin(beta)
            )
            / 4
        )
    return traces


def data():
    E, _, _, G = grids(1024)
    positions = (RADII[:, None] + [-1, 0, 1]).reshape(-1, 1) * U[1]
    F, _, (D, Y) = propagate(G, positions, 392, single=True)
    local = cross(E, 1)
    X = np.array([[cross(E, r + i) for r in RADII] for i in (-1, 0, 1)])
    args = (X, local, F, *(z[:, :, 0, 0].reshape(len(z), -1, 3) for z in (D, Y)))
    streams = stream(*args)
    weights = np.array([1.0, -1.0]) / 32
    accel = streams @ weights
    assert not np.any(accel[:16])
    rows = []
    for T in [334, 392]:
        w = window((T - np.arange(len(D))) * C / 64)
        drive = stream(*args, T, False)
        corrected = stream(*args, T)
        for i, r in enumerate(RADII):
            amounts = w @ streams[:, i]
            a = amounts @ weights
            pred = -COEFF * F**2 / (128 * r * r)
            rows.append(
                dict(
                    wait=T,
                    R=int(r),
                    near=amounts[0],
                    far=amounts[1],
                    acceleration=a,
                    prediction=pred,
                    ratio=a / pred,
                    reversed=amounts @ (-weights),
                    continuing=w @ drive[:, i] @ weights,
                    refocused=w @ corrected[:, i] @ weights,
                )
            )
    return dict(gap=F, isolated_cross=local.tolist(), rows=rows, by_lag=accel.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    result = data()
    if parser.parse_args().verify:
        check(result, json.loads((HERE / "twins.json").read_text()))
        print("Verified the two-marker comparison.")
    else:
        print(json.dumps(result, indent=2))
