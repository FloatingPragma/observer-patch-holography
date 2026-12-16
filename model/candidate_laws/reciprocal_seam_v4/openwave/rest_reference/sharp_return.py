"""Infer a guide's relative line spacing from one holder's terminal returns."""

from itertools import combinations, product
import json
from math import acos, atan2, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import blind_gap as b
from .directional_kick import rates

OUT = Path(__file__).with_suffix(".json")
# Odd-seat price relative to even seats, in order 1,3,5,7. One common
# price and the overall sign drop out of the first six return probabilities.
SIGNS = {2: (1, 1, 1, 1), 4: (1, -1, 1, -1), 6: (1, -1, 1, 1)}
EPS = 1e-8


def calibration(n, strength):
    """Calculate returns and interior bands from the allowed local gates."""
    h = np.zeros(8)
    h[1::2] = np.array(SIGNS[n]) * strength / 108
    layers = []
    for j0 in (0, 1):
        g = np.diag(h)
        for i in range(j0, 7, 2):
            g[i : i + 2, i : i + 2] += pi / 4 * np.array([[1, -1], [-1, 1]])
        layers.append(expm(-1j * g))
    state = np.eye(8)[4]
    readings = []
    for i in range(6):
        state = layers[i % 2] @ state
        readings.append(float(abs(state[4]) ** 2))
    # Apply the tested continuation to one interior cell, with no beat input.
    m = (layers[1] @ layers[0])[1 : n + 1] @ b.repeat(n)
    return dict(n=n, strength=strength, returns=readings, gap=b.gap(m))


def bank():
    return [calibration(n, strength) for n, strength in product(SIGNS, (3, 9))]


def predict(rate, menu, stop=5, eps=EPS):
    possible = [
        item for item in menu if abs(item["returns"][stop - 1] - rate) <= eps + 1e-12
    ]
    if len(possible) != 1:
        raise ValueError("unresolved or outside the calibration")
    return possible[0]


def invert(r, s):
    """Two continuous probabilities, with equal transfers and a short branch."""
    p = 1 - sqrt(r)
    a2 = ((1 - p * p) ** 2 - s) / (8 * p * (1 - p))
    a = sqrt(a2)
    cosine = p + a
    result = dict(transfer=p, cosine=cosine)
    if cosine < 1:
        delta = acos(cosine)
        result.update(
            half_gap=delta,
            inverse_curvature=sin(delta) / p,
            plus=(r + p * p - 2 * p * a) / 2,
            opposite=(r + p * p + 2 * p * a) / 2,
        )
    return result


def run(src, arm, menu):
    guide = b.sg.guide(src, arm)
    sharp = np.eye(8)[4]
    returns = [float(rates(guide, sharp, n)[4]) for n in range(1, 7)]
    fifth = predict(returns[4], menu)
    sixth = predict(returns[5], menu, 6)
    assert fifth == sixth
    raw = invert(returns[1], returns[3])
    mark = float(rates(guide, (sharp + np.eye(8)[2]) / sqrt(2), 2)[4])
    # Only here compare the reserved ports and identify the panel.
    a, c, x, y = arm["ports"]
    held = abs(atan2(x - y, a - c))
    return dict(
        group=src["group"],
        entry=src["entry"],
        holder=src["path"][-4],
        key=f"{arm['pattern']}_{arm['f']}",
        rates=returns,
        phase_check=mark,
        direct=raw,
        period=fifth["n"],
        strength=fifth["strength"],
        gap=fifth["gap"],
        held=held,
        error=abs(held - fifth["gap"]),
    )


def report():
    data = json.loads(b.sg.INPUT.read_bytes())
    assert data["manifest"] == b.sg.PIN and data["packet_sha256"] == b.sg.SOURCE
    menu = bank()
    distances = [
        min(
            abs(left["returns"][i] - r["returns"][i])
            for left, r in combinations(menu, 2)
        )
        for i in range(6)
    ]
    tests = [run(s, q, menu) for s in data["sources"] for q in s["settings"]]
    return dict(
        manifest=b.sg.PIN,
        packet=b.sg.SOURCE,
        menu=menu,
        minimum_separation=distances,
        tests=tests,
    )


if __name__ == "__main__":
    result = report()
    OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(result["minimum_separation"], max(t["error"] for t in result["tests"]))
