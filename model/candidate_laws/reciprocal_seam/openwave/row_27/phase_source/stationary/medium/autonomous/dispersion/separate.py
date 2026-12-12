"""Separate a common path delay from two unknown line strengths using the stored packet."""

from pathlib import Path
from fractions import Fraction as Q
from math import comb
import argparse
import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.autonomous.flight import (
    packet,
)

HERE = Path(__file__).resolve().parent
BANDS = (("0.10", "0.04"), ("0.17", "0.055"))
LO, HI = Q("1.68676"), Q("1.68677")


def bounds(band, gap, group, terms=32):
    # Positive series for the two detector weights. The normalized even
    # moments of the base envelope are (1/2)_j / (23/2)_j.
    c, d = map(Q, band)
    lo, hi = gap
    q = ((c + d) / lo) ** 2
    assert q < 1
    moments = [Q(1)]
    for j in range(terms):
        moments.append(moments[-1] * Q(2 * j + 1, 2 * j + 23))

    def moment(n):
        return sum(
            comb(2 * n, 2 * j) * d ** (2 * j) * c ** (2 * n - 2 * j) * moments[j]
            for j in range(n + 1)
        )

    weights = [
        (2 * n + 1) * moment(n) if group else moment(n + 1) / moment(1)
        for n in range(terms)
    ]

    def partial(g):
        return sum(w / g ** (2 * n) for n, w in enumerate(weights))

    tail = q**terms / (1 - q)
    if group:
        tail *= 2 * terms + 1 + 2 * q / (1 - q)
    return partial(hi), partial(lo) + tail


def certificate():
    gaps = [((LO + h) / 2, (HI + h) / 2) for h in (1, -1)]
    rows = [
        [bounds(band, g, group) for g in gaps]
        for band, group in ((BANDS[0], False), (BANDS[1], False), (BANDS[0], True))
    ]

    def minus(a, b):
        return a[0] - b[1], a[1] - b[0]

    def times(a, b):
        assert min(*a, *b) > 0
        return a[0] * b[0], a[1] * b[1]

    (a, b), (c, d) = [
        [minus(u, v) for u, v in zip(row, rows[0], strict=True)] for row in rows[1:]
    ]
    return minus(times(a, d), times(b, c))


def instrument(band, lines):
    t, w = np.polynomial.legendre.leggauss(96)
    z = (t * float(band[1]) + float(band[0])) ** 2
    w *= (1 - t * t) ** 10
    w /= w.sum()
    angle = [1.0] + [w @ (z / (1 - z / g**2)) / (w @ z) for g in lines]
    time = [1.0] + [w @ ((1 + z / g**2) / (1 - z / g**2) ** 2) for g in lines]
    return angle, time


def separate(matrix, readings):
    values = np.linalg.solve(matrix[:3], readings[:3])
    return dict(
        observed=readings.tolist(),
        common=values[0],
        lines=values[1:].tolist(),
        predicted=matrix[3] @ values,
        error=matrix[3] @ values - readings[3],
    )


def run():
    obj = json.loads((packet.HERE / "traces.json").read_text())
    s = packet.r.S
    assert float(LO) < s < float(HI)
    lines = [(s + 1) / 2, (s - 1) / 2]
    mat = np.vstack([instrument(b, lines) for b in BANDS])[[0, 2, 1, 3]]
    out = {}
    for key in ("source", "with_imaginary", "imaginary"):
        obs = []
        for band, trial in zip(BANDS, obj["tests"], strict=True):
            assert tuple(map(float, band)) == (trial["centre"], trial["width"])
            r = trial["retarded"][key]
            obs.extend([-obj["beta"] / obj["speed"] * r["angle"], r["clock"]])
        data = np.array(obs)[[0, 2, 1, 3]]
        out[key] = separate(mat, data)
        out[key + "_control"] = separate(mat, data + 1e-5)
    return dict(
        lines=lines,
        matrix=mat.tolist(),
        determinant=np.linalg.det(mat[:3]),
        bounds=list(map(float, certificate())),
        amplification=sum(abs(np.linalg.inv(mat[:3])[0])),
        records=out,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    result = run()
    if p.parse_args().verify:
        packet.r.g.verify(result, json.loads((HERE / "readings.json").read_text()))
        print("Verified separation and predicted arrival on the second band.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
