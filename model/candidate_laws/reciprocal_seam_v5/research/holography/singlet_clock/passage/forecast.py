"""Infer a complex response from opposite pairs and predict other receivers."""

import json

import numpy as np

from . import leading as b
from .transfer import HERE

# 2 offsets x 2 instruments x 4 phases x 20 sources x 9 homes.
HALF = np.sqrt(np.log(2*2880/.01)/(2*b.N))+1e-9
RADIUS = 2*np.sqrt(2)*HALF


def contrast(counts):
    a, b1, c, d = np.asarray(counts, dtype=float)/b.N
    return (a-c)-1j*(b1-d)


def predict(calibration, near):
    """Use one announced source across all homes and only the nearest home thereafter."""
    start = calibration[0]
    if abs(start) <= RADIUS:
        raise ValueError("The reference contrast is unresolved")
    ratio = calibration[1:]/start
    upper = RADIUS*(1+abs(ratio))/(abs(start)-RADIUS)
    center = near[:, None]*ratio
    radius = (abs(near[:, None])+RADIUS)*upper+RADIUS*abs(ratio)
    return center, radius


def score(row):
    trial, copied = np.array(row["counts"])[:, :, :, :, 0]
    z = contrast(trial)
    control = contrast(copied)
    x, radius = predict(z[0], z[1:, 0])
    error = abs(x-z[1:, 1:])
    return dict(distance=abs(z), control=abs(control), errors=error, limits=radius+RADIUS)


if __name__ == "__main__":
    for data in json.loads((HERE / "phase.json").read_bytes())["runs"]:
        s = score(data)
        print("radius", RADIUS, "copied", s["control"].max())
        print("far", s["distance"][:, -1].min(), s["distance"][:, -1].max())
        print("worst", (s["errors"]/s["limits"]).max())
        print("far error", s["errors"][:, -1].max(), "budget", s["limits"][:, -1].max())
