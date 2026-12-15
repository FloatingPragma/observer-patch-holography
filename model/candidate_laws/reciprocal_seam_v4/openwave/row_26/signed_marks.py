"""Two independent v4 releases with a common hidden preparation sign."""

from functools import cache
from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from . import compact_current as p

guide = p.guide
OUT = Path(__file__).with_suffix(".json")
MARKS = np.array([1, 2, 3, 5, 6, 7]) / 8
BASE = 960
GRIDS = (BASE, 1280, 2560, 5120, 10240)
ORIGIN = 1 / 8


@cache
def blank(rate=guide.RATE):
    """Recorded signs on the two prepared paths, in sweep units."""
    tapes = guide.tapes(guide.HORIZON, rate)
    return guide.ordered(tapes)


def gram(a, b, ordered):
    lag = np.subtract.outer(a, b)
    z = ordered[np.abs(lag)]
    return np.where(lag < 0, z.conj(), z)


def shape(width, n, shift=0.0):
    """Sample a smooth primitive at the marked sweeps."""
    k = int(round(width * n))
    centre = int(round((p.M0 + shift - ORIGIN) * n))
    indices = np.arange(-k, k + 1)
    return centre + indices, np.array([p.jet(i / n, width)[0] for i in indices])


def launch(indices, weights, stops, ordered):
    """Charge-preserving preparation. Return the mean of one random signed tap pair."""
    scale = sqrt(pi) * weights
    norm = float(np.vdot(scale, gram(indices, indices, ordered) @ scale).real)
    empty = 1 / (1 + norm)
    mean = (2 * empty / sqrt(8)) * (gram(stops, indices, ordered) @ scale).imag
    return empty, mean


def probabilities(empty, means):
    # Two fresh pairs with a shared sign. At independent signs both means vanish.
    return dict(blank_chance=empty, agree=(1 + means**2) / 2)


def read(n, empty, agree):
    """Recover squared displacement from probabilities, without knowing the launch."""
    return (2 * agree - 1) * (2 * n * n / pi) / empty**2


def trials(width, n, shift=0, ordered=None):
    if ordered is None:
        ordered = blank()
    idx, g = shape(width, n, shift)
    stops = np.arange(idx[0] - 1, idx[-1] + 2)
    empty, means = launch(idx, g, stops, ordered)
    return stops, probabilities(empty, means)


def single():
    """One labelled insertion. There is no smooth envelope to reconstruct."""
    centre = 8
    scans = []
    for phase in (1, 1j):
        for freeze in (False, True):
            stops = np.arange(17)
            empty, means = launch(
                np.array([centre]),
                np.array([phase / sqrt(pi)]),
                stops,
                blank(0 if freeze else guide.RATE),
            )
            scans.append(
                dict(
                    quadrature="imaginary" if phase == 1 else "real",
                    frozen=freeze,
                    empty=empty,
                    agree=probabilities(empty, means)["agree"].round(14).tolist(),
                )
            )
    return scans


def report():
    rows = []
    for w in p.WIDTHS:
        for n in GRIDS:
            t, d = trials(w, n)
            h2 = read(n, d["blank_chance"], d["agree"])
            path, tap = guide.geometry(max(guide.HORIZON, int(3 * n / 4)))
            rows.append(
                dict(
                    width=w,
                    sweeps_per_unit=n,
                    holders_per_path=path,
                    first_tap=tap,
                    first_stop=int(t[0]),
                    last_stop=int(t[-1]),
                    empty=d["blank_chance"],
                    peak_contrast=float(max(d["agree"]) - 0.5),
                    agreement=d["agree"].round(15).tolist(),
                    flat_cost=float(pi * h2.sum() / n),
                )
            )
    return dict(
        guide_sha256=sha256(guide.OUT.read_bytes()).hexdigest(),
        scope="Prepared equal-charge guides. Extra coherent launches and one shared hidden sign.",
        single_holders=guide.geometry(guide.HORIZON)[0],
        single_tap_origin=guide.geometry(guide.HORIZON)[1],
        local_writes_per_sweep=2,
        single=single(),
        pulses=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
