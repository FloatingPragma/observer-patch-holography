"""Compare a common delay against a line ratio obtained from local sector probabilities."""

from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import argparse
import json

import numpy as np

from .. import separate as d

HERE = Path(__file__).resolve().parent
CLOCK = HERE.parents[1] / "clock" / "readings.json"


def transfer(readings):
    """Use only scores at the first two nonzero times in the charge experiment."""

    def response(tag):
        p = np.array(readings[tag]["counts"])[:, 1:3]
        a, b, c, e = p[..., 2] - p[..., 0]
        return (1 - np.sqrt(2)) * (a - b) / 2 + c - e

    return -3 * response("ground") + 4 * response("third") - response("quarter")


def minus(a, b):
    return a[0] - b[1], a[1] - b[0]


def times(a, b):
    values = [u * v for u in a for v in b]
    return min(values), max(values)


def ratio(a, b):
    assert b[0] > 0
    return times(a, (1 / b[1], 1 / b[0]))


def sine(g):
    x = sum(g) / 2
    y = sum((-1) ** i * x ** (2 * i + 1) / factorial(2 * i + 1) for i in range(12))
    # Terms decrease from i=1 onward. Extend using the Lipschitz bound.
    e = (g[1] - g[0]) / 2 + x**25 / factorial(25)
    return y - e, y + e


def certificate(samples):
    """Allow the independent gap interval and 1e-6 TV per input charge histogram."""
    gaps = [((d.LO + i) / 2, (d.HI + i) / 2) for i in (1, -1)]
    x, y = gaps
    sx, sy = map(sine, gaps)
    tx, ty = [sine((2 * g[0], 2 * g[1])) for g in gaps]
    err = Q(4, 100000)
    a, b = [(Q(float(u)) - err, Q(float(u)) + err) for u in samples]
    det = minus(times(sx, ty), times(tx, sy))
    assert det[0] > 0
    # r = -(k_X/X)/(k_Y/Y), cancelling the common determinant.
    r = ratio(
        times(y, minus(times(sy, b), times(ty, a))),
        times(x, minus(times(sx, b), times(tx, a))),
    )

    def shape(band, group):
        return minus(d.bounds(band, y, group), times(r, d.bounds(band, x, group)))

    u, v = [shape(band, True) for band in d.BANDS]
    diff = minus(v, u)
    alpha = ratio(u, diff)
    return dict(clock_det=det, ratio=r, difference=diff, alpha=alpha)


def solve(m, y):
    # d + amplitude*m. Only the first two readings set the parameters.
    weight = m[0] / (m[1] - m[0])
    common = y[0] + weight * (y[0] - y[1])
    amplitude = (y[1] - y[0]) / (m[1] - m[0])
    predictions = common + amplitude * m[2:]
    return dict(
        common=common,
        amplitude=amplitude,
        held=predictions.tolist(),
        errors=(predictions - y[2:]).tolist(),
    )


def run():
    clock = json.loads(CLOCK.read_bytes())
    split = json.loads((d.packet.HERE / "traces.json").read_bytes())
    gaps = np.array([clock["X"], clock["Y"]])
    assert d.LO < sum(gaps) < d.HI and abs(gaps[0] - gaps[1] - 1) < 1e-14
    z = transfer(clock["readings"])
    k = np.linalg.solve(np.sin(np.outer([1, 2], gaps)), z)
    cx, cy = k / gaps
    r = -cx / cy
    # Arrival 1, arrival 2, scaled turn 1, scaled turn 2.
    matrix = np.vstack([d.instrument(b, gaps) for b in d.BANDS])[[1, 3, 0, 2]]
    m = matrix[:, 2] - r * matrix[:, 1]
    boxes = certificate(z)
    alpha = m[0] / (m[1] - m[0])
    lo, hi = map(float, boxes["alpha"])
    assert 0 < lo < alpha < hi
    records = {}
    for key in ("source", "with_imaginary", "imaginary"):
        obs = []
        for b, trial in zip(d.BANDS, split["tests"], strict=True):
            assert tuple(map(float, b)) == (trial["centre"], trial["width"])
            s = trial["retarded"][key]
            obs.extend([s["clock"], -split["beta"] * s["angle"] / split["speed"]])
        y = np.array(obs)[[0, 2, 1, 3]]
        order = [0, 2, 1, 3]
        records[key] = dict(
            observed=y.tolist(),
            arrival_fit=solve(m, y),
            first_band_fit=solve(m[order], y[order]),
            control=solve(m, y + 1e-5),
            calibration_error=max(alpha - lo, hi - alpha) * abs(y[1] - y[0]),
        )
    return dict(
        samples=z.tolist(),
        lines=k.tolist(),
        ratio=r,
        shape=m.tolist(),
        bounds={key: list(map(float, pair)) for key, pair in boxes.items()},
        weights=[1 + alpha, -alpha],
        amplification=1 + 2 * alpha,
        records=records,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    result = run()
    if p.parse_args().verify:
        d.packet.r.g.verify(result, json.loads((HERE / "readings.json").read_text()))
        print(
            "Verified calibrated line ratio, separated delay and held packet readings."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
