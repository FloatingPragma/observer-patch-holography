"""Prepare the four signed, constant-volume strains at two resolutions before acquiring records."""

import numpy as np
from polar_scan import F, frame, model
from scan import MATCH, PAIR, coordinates
from surface import edge_lengths, surface

T = F(1, 3)
K = 1
ORIG = frame(T, K)
CENTER, GAIN, RHO, FREQ = model(T, K)
REF = coordinates(ORIG["u"], ORIG["v"])
P0 = np.prod(1 + float(RHO) * PAIR[:, MATCH], axis=1) / 4096
g = np.where(MATCH, *map(float, GAIN))
c = np.where(MATCH, *map(float, CENTER))


def prepare(name, step):
    p = coordinates(ORIG["u"] + float(GAIN[0]) * step, ORIG["v"])
    if name == "local":
        p[0] += float(GAIN[0]) * step / 5 * REF[0] / np.linalg.norm(REF[0])
    if name == "scale":
        p = REF * (1 + step / 20)
    else:
        p *= (ORIG["V"] / surface(p)[1]) ** (1 / 3)
    lens = edge_lengths(p)
    delta = (lens - c) / g - float(RHO) * MATCH
    word = P0 + PAIR @ delta / 4096
    assert np.min(word) > 0 and np.max(abs((word @ PAIR) * g + c - lens)) < 1e-12
    return word, p


def arms():
    yield "ordinary", 0.0
    for name in ("split", "local", "scale"):
        for step in (-1 / 32, 1 / 32, -1 / 64, 1 / 64):
            yield name, step


if __name__ == "__main__":
    H0 = -(P0 @ np.log(P0))
    for name, step in arms():
        w, p = prepare(name, step)
        A, V = surface(p)
        S = -(w @ np.log(w))
        print(
            name,
            step,
            A - ORIG["A"],
            S - H0,
            S - H0 + ORIG["price"] * (A - ORIG["A"]),
            V - ORIG["V"],
        )
