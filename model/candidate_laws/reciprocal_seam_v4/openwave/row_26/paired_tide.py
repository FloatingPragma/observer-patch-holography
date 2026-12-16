"""Two pairs of fixed central clock marks on the same reference section."""

import json
from math import pi
from pathlib import Path

import numpy as np

from . import mark_tail as tail
from . import signed_marks as marks

OUT = Path(__file__).with_suffix(".json")
N = 160
WIDTH = 1 / 80
CENTRES = (-1 / 32, 0, 1 / 32)
APPOINTMENTS = ((3 / 8, 5 / 8), (5 / 16, 3 / 4))


def source(n, delta):
    stops, rec = marks.trials(WIDTH, n, shift=delta)
    labels = marks.ORIGIN + stops / n
    cost = marks.read(n, rec["blank_chance"], rec["agree"])
    return {"energy": float(pi / n * (labels @ cost)), "empty": rec["blank_chance"]}


def kernels(path, half, offsets):
    """Read both probe kernels using the symmetric sector and single pilots."""
    shared = tail.arm(path, half, offsets, shared=True)
    g = marks.guide.read(marks.guide.tapes(2 * half))[:, path]

    def lag(n):
        return np.where(n < 0, g[abs(n)].conj(), g[abs(n)])

    i, j = offsets[:, None], offsets[None, :]
    vacuum = lag(i - half) * lag(-half - j)
    wedge = lag(i - j) * lag(2 * half) - lag(i + half) * lag(half - j)
    return {"third": (shared - vacuum + wedge) / 2, "shared": shared}


def panel(a, b, empty):
    """All three centres at fixed clock labels. No translated detector."""
    early, late = [int(N * (t - marks.ORIGIN)) for t in (a, b)]
    half = (late - early) // 2
    middle = early + half
    idx, g = marks.shape(WIDTH, N)
    use = g != 0
    offsets = np.concatenate([idx[use] - middle + int(N * d) for d in CENTRES])
    assert max(abs(offsets)) < half and middle + half == late
    weights = np.kron(np.eye(len(CENTRES)), g[use])
    e, d = [kernels(path, half, offsets) for path in (0, 1)]
    blank = marks.blank()[late - early]
    ans = {}
    for name in e:
        loaded = pi * (weights @ (e[name] * d[name]) @ weights.T).diagonal()
        slope = loaded - (1 / empty - 1) * blank
        ans[name] = {
            "unit_imag_change": (empty * slope.imag).tolist(),
            "z_slope": (4 * N**2 * a * b * slope.imag).tolist(),
        }
    return {"stops": [early, late], "radius": (b - a) / (b + a), **ans}


def cross_ratio(z):
    """Held late/early response divided by initial late/early response."""
    return float(z[1, -1] * z[0, 0] / (z[1, 0] * z[0, -1]))


def invert(z_first, spacing):
    """Conditional clock and length responses, including source strength."""
    a = 5 * spacing / 8
    return a, z_first / 60 - a


def report():
    shots = [source(N, d) for d in CENTRES]
    records = [panel(a, b, shots[1]["empty"]) for a, b in APPOINTMENTS]
    checks = {}
    for name in ("third", "shared"):
        z = np.array([row[name]["z_slope"] for row in records])
        checks[name] = {
            "held_over_first": (z[1] / z[0]).tolist(),
            "cross_ratio": cross_ratio(z),
        }
    return dict(
        scope="Simulated bare current responses. Clock labels supplied. No physical rims measured.",
        sweeps_per_unit=N,
        centre_labels=[0.5 + d for d in CENTRES],
        source=shots,
        pairs=records,
        checks=checks,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
