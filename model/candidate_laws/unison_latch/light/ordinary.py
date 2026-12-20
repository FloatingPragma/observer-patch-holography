"""A single delivered record, read without its closes, signs or loop reports."""

from pathlib import Path
import json
from math import sqrt

import numpy as np

from ...chime import ports
from ...unison_loom import reader
from ...unison_reply import packet, front
from .. import acquire
from . import read

OUTPUT = Path(__file__).with_suffix(".json")
TOL = 1e-9
HOME = read.SOURCE


def inputs(i, t, rho):
    """Return travel bins and inputs. The first offers are part of the delivery."""
    n, m = read.placement(i)
    angle, _ = read.polar(n, rho)
    bins = np.ceil(angle[HOME] / read.SPEED).astype(int)
    f = front._gains(m, front._words(i), t["lab"])
    opening = np.array([t[c][0] for c in ("lo", "hi")])
    here = np.column_stack((t["lo"][:, HOME], t["hi"][:, HOME]))
    return m, bins, opening, f, here


def cone(bins, w, mode):
    """w is the active write of the target, counted from one."""
    if mode == "alone":
        return bins == 0
    if mode == "inner":
        return (bins == 0) | (bins < w)
    if mode == "chart":
        return bins <= w
    raise ValueError(mode)


def predict(m, bins, opening, f, here, w, mode):
    """Only the chart-admitted inputs enter the conditional transfer calculation."""
    allowed = cone(bins, w, mode)
    x, z = (
        (opening[0, allowed] + opening[1, allowed]) / 2,
        (opening[0, allowed] - opening[1, allowed]) / 2,
    )
    turn = np.zeros(len(bins))
    turn[allowed] = z * np.sqrt((1 + 1 / (x * x + z * z)) / 3)
    link = reader.pulses(ports.H[m.port], turn)
    momentum = np.zeros_like(link)
    for j in range(w):
        incoming = momentum[HOME, :3, :3].trace().imag
        allowed = cone(bins, w - j - 1, mode)
        gains = np.zeros(len(bins))
        gains[allowed] = f[j, allowed]
        _, B = reader.loops_and_gradient(m, link)
        momentum += gains[:, None, None] * reader.Y - B / 3
        if j + 1 < w:
            link = link @ reader.drift(momentum)
    # The supplied outgoing radial response, with no inversion of a close.
    lo, hi = here[w - 1]
    x = (lo + hi) / 2 - incoming
    z = (lo - hi) / 2
    g = f[w - 1, HOME]
    ratio = sqrt(
        1 + (1 + 2 * abs(incoming) - g * g - 2 * incoming * g) / (x * x + z * z)
    )
    return float(momentum[HOME, :3, :3].trace().imag + x * ratio)


def report():
    rows = []
    openings = 0
    for arm, _, (i, t, h) in acquire.load("fit"):
        if arm[-1] is not None:
            continue
        openings += 1
        if not len(h):
            continue
        data = inputs(i, t, read.RHO)
        surface = inputs(i, t, 1.0)
        np.testing.assert_array_equal(data[1], surface[1])
        for w in range(1, len(h) + 1):
            forecast = {k: predict(*data, w, k) for k in ("chart", "inner", "alone")}
            measured = float(t["close"][w - 1, HOME])
            rows.append(dict(opening=arm[3], write=w, observed=measured, **forecast))
    scores = {}
    for k in ("chart", "inner", "alone"):
        errors = np.array([abs(r[k] - r["observed"]) for r in rows])
        scores[k] = dict(
            hits=int(np.sum(errors <= TOL)),
            max_abs=float(errors.max()),
            median_abs=float(np.median(errors)),
        )
    return dict(
        receipt=packet.digest(acquire.paths("fit")[0]),
        openings=openings,
        tolerance=TOL,
        scores=scores,
        records=rows,
    )


if __name__ == "__main__":
    data = report()
    print(data["scores"])
    OUTPUT.write_text(json.dumps(data, allow_nan=False, indent=2) + "\n")
