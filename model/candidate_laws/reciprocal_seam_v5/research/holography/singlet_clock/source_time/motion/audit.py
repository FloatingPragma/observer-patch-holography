"""Open the separate fixed-list records and compare the two kicks on each input."""

import json
from pathlib import Path

import numpy as np

from . import reader

HERE = Path(__file__).resolve().parent
WINDOWS = {202: (5, 11), 4: (30, 60)}


def read(level, label):
    return json.loads((HERE / f"L{level}_{label}.json").read_bytes())


def opening(data, *, shuffled=False, resolution=None):
    raw = data["scan"]
    return reader.resolve(raw["calibration"], raw["reference"],
                          raw["unpaired" if shuffled else "joint"],
                          data["n"], resolution=resolution)


def velocity(mean, errors, seats):
    x = np.arange(len(mean), dtype=float)
    x -= x.mean()
    w = (seats-1)*x/(x @ x)
    return w @ mean, abs(w) @ errors + 1e-10


def slopes(result, level, seats):
    """The first launch moves freely. In the standing launches alternate the kick."""
    first, last = WINDOWS[level]
    value, radius = result.window(first, last)
    rates, bounds = velocity(value, radius, seats)
    for vx, error in zip(rates.reshape(-1, 19), bounds.reshape(-1, 19), strict=True):
        shape = (2, 2, 2, 2)  # line, magnitude, sign, mark
        speed, e = vx[:18].reshape(9, 2), error[:18].reshape(9, 2)
        step = np.array([.1, .2])[None, :, None]
        response = np.diff(speed[1:].reshape(shape), axis=2)[:, :, 0]/step
        uncertainty = e[1:].reshape(shape).sum(axis=2)/step
        yield speed[0], e[0], response, uncertainty


def fixed(level, result):
    audit = read(level, "audit")
    first, last = WINDOWS[level]
    v, e = result.window(first, last)
    target = np.array(audit["held"])[first-1:last]/audit["copies"]
    return np.abs(v-target) > e+reader.allowance(audit["copies"])


if __name__ == "__main__":
    for level in WINDOWS:
        with_key = read(level, "audit")
        seats = len(with_key["tree"]["path"]["homes"])
        for word in ("01", "0001011"):
            raw = read(level, word)
            result = opening(raw)
            print(level, word, fixed(level, result).sum(),
                  fixed(level, opening(raw, shuffled=True)).sum())
            for field, row in zip(with_key["fields"], slopes(result, level, seats), strict=True):
                v, e, recoil, width = row
                print(field, "velocity", v.round(5), "radius", e.round(6))
                print("response, radius", np.stack((recoil, width), axis=-1).round(5))
