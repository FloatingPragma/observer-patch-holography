"""Predict each opening average without seeing it. Use the prior electric readings."""

from itertools import chain
import json
from math import log, sqrt

import numpy as np

from . import forecast, read, settle

ALPHA = 0.01 / 60


def sequence(y, j, h, q):
    # Columns of the experiment differ only in which measured inputs
    # are available after the correction on each active write.
    steps = np.stack([j + h, j, h, np.zeros_like(j)])
    pred = np.zeros_like(steps)
    eye = np.eye(y.shape[1])
    p = np.zeros_like(q)
    power = 0.0
    for i in range(len(y) - 1):
        inverse = np.linalg.inv(p + 3 * eye)
        gain = p @ inverse
        error = y[i] - pred[:, i]
        pred[:, i + 1] = pred[:, i] + error @ gain.T + steps[:, i]
        p = (eye - gain) @ p + q
        innovation = y[i + 1] - pred[0, i + 1]
        power += innovation @ np.linalg.solve(p + 3 * eye, innovation)
    return pred, power


def comparison(y, pred):
    names = ("both", "no_loop", "no_transfer", "neither", "zero")
    values = np.concatenate([pred, np.zeros_like(pred[:1])])[:, 1:]
    loss = np.sum((values - y[None, 1:]) ** 2, axis=(1, 2))
    diff = loss - loss[0]
    var = 12 * np.sum((values - values[0]) ** 2, axis=(1, 2))
    lower = diff - var / 24 - 12 * log(1 / ALPHA)
    return dict(
        observations=y[1:].size,
        rms={k: sqrt(v / y[1:].size) for k, v in zip(names, loss, strict=True)},
        tests={
            k: dict(
                advantage=float(diff[i]),
                variance=float(var[i]),
                lower=float(lower[i]),
                improved=bool(lower[i] > 0),
            )
            for i, k in enumerate(names)
            if i
        },
    )


def inputs(head, t):
    mesh, _, _, a, _, x = read.arrangements(head, t["lab"])
    c = read.circuits(mesh)[1]
    kind, rank, _, p = list(read.bands(c))[-1]
    if (kind, rank) != ("weighted", 5):
        raise ValueError("different projection")
    j = (x - a) @ p
    y = (t["lo"] + t["hi"]) @ p / 2
    return y, j, *forecast.measured(t, c, p)


def score(head, t):
    y, j, h, q = inputs(head, t)
    if len(y) < 8:
        return dict(writes=len(y))
    pred, power = sequence(y, j, h, q)
    control = read.test(power, y[1:].size)
    control["reject"] = control["tail"] < ALPHA
    return dict(
        writes=len(y),
        unshrunk=comparison(y, pred),
        half=comparison(y, pred / 2),
        innovation=control,
        free_wave=read.cover(y, read.drive(j), alpha=ALPHA),
    )


def report():
    older = settle.verified(settle.FUTURE, settle.RESERVED, settle.reserve_pin())
    fresh = settle.verified(settle.FILTER, settle.CHECKS, settle.filter_pin())
    return {k: score(h, t) for k, h, t in chain(settle.records(), older, fresh)}


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
