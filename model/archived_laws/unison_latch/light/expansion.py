"""Alternative continuations of measured arrival bins. No stress used as input."""

from math import sin, pi, exp, expm1
from pathlib import Path
import json
import numpy as np
from ...unison_reply import packet
from . import acquire, read
from .replica import acquire as other

OUTPUT = Path(__file__).with_suffix(".json")


def integrated(t, H):
    return read.SPEED * t if H == 0 else -read.SPEED * expm1(-H * t) / H


def geometry(info):
    n, _ = read.placement(info)
    angles, _ = read.polar(n, read.RHO)
    return angles


def collect(archive):
    (_, _, (i, t, _)), *rows = archive.load()
    angles = geometry(i)
    data = []
    for (edge, sign), _, (_, u, _) in rows:
        onset = read.first(u["close"], t["close"], read.LEVELS[0])
        for k, b in enumerate(onset):
            if k != edge:
                data.append((edge, k, angles[edge, k], b))
    return np.array(data)


def fit(data):
    t = data[:, 3]
    angle = data[:, 2]
    low = float(np.max(angle / t))
    multi = t > 1
    high = float(np.min(angle[multi] / (t[multi] - 1)))
    runs = []
    for H in (-0.01, 0.0, 0.01):
        times = np.array([integrated(k, H) for k in range(1, 4)])
        predicted = np.searchsorted(times, angle, side="left") + 1
        runs.append(
            dict(
                H=H,
                conformal_gaps=times.tolist(),
                errors=int(np.count_nonzero(t != predicted)),
                volume_ratio=exp(9 * H),
                G00_at_launch=3 * (H**2 + read.SPEED**2),
                Gii_at_launch=-3 * H**2 - read.SPEED**2,
                comoving_redshift_after_three=expm1(3 * H),
            )
        )
    return dict(count=len(data), static_interval=[low, high], curved_examples=runs)


def report():
    first = collect(acquire)
    second = collect(other)
    local = first[first[:, 1] == read.SOURCE]
    # Two disjoint angular timing comparisons in the local trace.
    one = local[local[:, 0] == 2]
    three = local[local[:, 0] == 19]
    if not (
        np.all(one[:, 3] == 1)
        and np.all(three[:, 3] == 3)
        and len(one) == len(three) == 2
    ):
        raise ValueError("missing local contrast")
    return dict(
        receipts=[packet.digest(a.paths("response")[0]) for a in (acquire, other)],
        primary=fit(first),
        at8=fit(local),
        repeat=fit(second),
        round_class_curvature_bounds=[(pi / 5) ** 2, (2 * pi / 5) ** 2],
        flat_radius_lower=1 / sin(2 * pi / 5),
        flat_radius_upper=1,
    )


if __name__ == "__main__":
    OUTPUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
