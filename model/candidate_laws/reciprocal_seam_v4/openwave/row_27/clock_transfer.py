"""Conditional tests on three ordered sends and two station clocks."""

import json
from math import acosh, cosh, exp, fsum, log1p, pi, prod, sinh, tanh
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")


def transfer(a, b):
    """Ratio of successive receiver-to-sender slopes."""
    x, y, z = a
    u, v, w = b
    if not (x < y < z and u < v < w):
        raise ValueError("Ordered sends and receptions required")
    return (v - u) * (z - y) / ((w - v) * (y - x))


def receive(a, d):
    """Receiver proper readings up to an offset, in units of the diamond radius."""
    if d <= 0 or not all(-1 < t < 1 for t in a):
        raise ValueError("Separate stations and interior sends required")
    return [log1p(t * tanh(d)) / sinh(d) for t in a]


def gates(d, delta, tol):
    if not (d > delta >= 0 and 0 <= tol < 1):
        raise ValueError("Invalid uncertainty")
    a = (-0.8, 0.0, 0.8)
    scale = ((1 + tol) / (1 - tol)) ** 2
    return {
        "static_upper": scale,
        "flat_lower": transfer(a, receive(a, d - delta)) / scale,
    }


def lapse(x, stations, eps):
    b = exp(-x * x) * prod((x * x - r * r) ** 2 for r in stations)
    return exp(eps * b) / cosh(x)


def volume(d, eps, n=4096):
    """Illustrative midpoint sum in R^3 units, holding both station radii fixed."""

    def shell(x):
        return lapse(x, (0, d), eps) ** 3 * sinh(x) ** 2

    return 4 * pi * d / n * fsum(shell(d * (i + 0.5) / n) for i in range(n))


def report():
    source = json.loads(OUT.with_name("conformal_echo.json").read_bytes())
    names = source["comparison"]
    d = acosh(source["settings"]["_".join(names)]["collision"])
    p = source["conditional"]
    a = (-0.8, 0.0, 0.8)
    b = receive(a, d)
    delta, tol = p["distance_tolerance"], p["relative_interval_tolerance"]
    return dict(
        group=source["group"],
        manifest_sha256=source["manifest_sha256"],
        comparison=names,
        conditional=dict(
            optical_distance=d,
            distance_tolerance=delta,
            relative_gap_error=tol,
            sends_over_L=list(a),
            flat_receipts_over_L=b,
            flat_ratio=transfer(a, b),
            static_ratio=1,
            **gates(d, delta, tol),
            stationary=[
                dict(
                    epsilon=e,
                    rate=lapse(d, (0, d), e),
                    volume_over_R_cubed=volume(d, e),
                )
                for e in (0, 1)
            ],
        ),
        measured_timestamps=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
