"""Metric controls on the certified event chart. No stress or clock data are fitted."""

from hashlib import sha256
import json
from math import isqrt, pi
from pathlib import Path
from scipy.integrate import quad

HERE = Path(__file__).parent


def segment_upper(a, b):
    """Integer ceiling in grid units, for a future timelike segment."""
    dt, *dx = [p - q for p, q in zip(b, a, strict=True)]
    s = dt**2 - sum(v * v for v in dx)
    if dt <= 0 or s <= 0:
        raise ValueError("not a timelike chain")
    return isqrt(s - 1) + 1


def clock(chart):
    scale = chart["grid"]
    points = chart["coordinates"]
    if chart["observer"] != 397 or chart["total"] != len(points) + 850:
        raise ValueError("wrong chart")
    if not all(
        -50 * scale < t < 900 * scale and sum(v * v for v in x) < (60 * scale) ** 2
        for t, *x in points
    ):
        raise ValueError("outside metric domain")
    start, mid, end = [[t * scale, 0, 0, 0] for t in (53, 54, 55)]
    swaps = points[-8:]
    if chart["bounds"][-8:] != [[53, 54]] + [[53, 55]] * 6 + [[54, 55]]:
        raise ValueError("wrong crossing brackets")
    for t, *x in swaps[1:-1]:
        if (t - mid[0]) ** 2 >= sum(v * v for v in x):
            raise ValueError("expected spacelike crossing")
    resident = points[chart["events"].index([54, 441])]
    chain = [start, *swaps[:2], resident, *swaps[2:], end]
    ceiling = [segment_upper(a, b) for a, b in zip(chain, chain[1:])]
    return dict(
        nominal_ticks=2,
        grid=scale,
        max_durations_grid=ceiling,
        upper_ticks=sum(ceiling) / scale,
        min_shortfall_ticks=(2 * scale - sum(ceiling)) / scale,
    )


def section(eps, t, radius):
    k = eps * (2 - t / 1000)
    f = 1 + k * radius**2
    v, err = quad(lambda s: 4 * pi * s**2 / (1 + k * s**2) ** 3, 0, radius)
    return dict(
        t=t,
        radius=radius,
        area_ratio=1 / f**2,
        volume_ratio=v / (4 * pi * radius**3 / 3),
        integral_error_estimate=err,
        central_ricci_scalar=36 * k,
        central_einstein_00=12 * k,
        outward_relative_acceleration_per_length=2 * k,
    )


def report():
    blob = (HERE / "route.json").read_bytes()
    certificate = json.loads((HERE / "verified.json").read_bytes())["verified"]["route"]
    if sha256(blob).hexdigest() != certificate["certificate_sha256"]:
        raise ValueError("different route")
    return dict(
        chart=certificate["certificate_sha256"],
        traveller=clock(json.loads(blob)),
        examples=[
            dict(epsilon=e, predictions=[section(e, t, 30) for t in (100, 800)])
            for e in (0, 1e-5, 2e-5)
        ],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
