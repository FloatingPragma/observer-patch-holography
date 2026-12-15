"""From a fixed emitter to every shorter stop. Conditional spherical controls only."""

from hashlib import sha256
import json
from math import atanh, cos, pi, sin
from pathlib import Path

from scipy.optimize import brentq

from . import angular_release as ray, release_count as clock

OUT = Path(__file__).with_suffix(".json")
STOPS = ((0.20, 0.25, 0.30, 0.35), (0.35, 0.40, 0.45, 0.50))


def prefix(u, r, z, k):
    return (1 - r * r) * z + (r * r - u * u) * k


def envelope(left, right, q0, q1, error0, error1, lipschitz):
    """D on a closed sub-band. Input errors on Q. Lipschitz in reciprocal radius."""
    width = 1 / left - 1 / right
    value = (q1 - q0) / width
    return value, (error0 + error1) / width + lipschitz * width / 2


def optical(stops, kind, s=0.5, step=1e-5):
    """Read all prefixes on the same outward track in each supplied geometry."""
    u, v = stops[0], stops[-1]

    def shot(t):
        end, observe, _ = ray.flight(u, v, s, t, kind)

        def cut(r):
            if r == v:
                return end
            return brentq(lambda phi: observe(phi)[0] - r, 0, end, xtol=1e-15)

        return [ray.record(cut(r), observe, 24) for r in stops[1:]]

    return [
        ray.changes(u, r, a, b, step)
        for r, a, b in zip(stops[1:], shot(step), shot(-step), strict=True)
    ]


def bump(x):
    """Perturbation of N² and F by 2t times this function, inside the gap."""
    return sin(10 * pi * (x - 0.25)) ** 4 if 0.25 < x < 0.35 else 0.0


def counts(u, r, kind):
    def exterior(x):
        return (-1 / x + (bump(x) if kind == "bump" else 0)) / (1 - x * x)

    if kind == "wave":
        return clock.response(
            u, r, lambda x: 0.12 + sin(9 * x), lambda x: 0.7 * cos(6 * x)
        )
    if kind in ("exterior", "bump"):
        return clock.response(u, r, exterior, exterior)
    raise ValueError(kind)


def panel(stops):
    u, v = stops[0], stops[-1]
    table = []
    for kind in ("exterior", "wave"):
        for r, light in zip(stops[1:], optical(stops, kind), strict=True):
            event = counts(u, r, kind)
            row = dict(
                r=r,
                control=kind,
                light=prefix(u, r, light["z"], light["k"]),
                clock_count=prefix(u, r, event["z"], event["k"]),
            )
            if kind == "exterior":
                other = counts(u, r, "bump")
                row.update(
                    unit_target=1 / u - 1 / r,
                    modified=prefix(u, r, other["z"], other["k"]),
                )
            table.append(row)
    return dict(
        u=u, v=v, blank_time=ray.flight(u, v, 0.5, 0, "fixed")[2], prefixes=table
    )


def report():
    return dict(
        scope="Independent geometric controls. Unit response for normalization only.",
        conditional_receipts={
            source.name: sha256(source.read_bytes()).hexdigest()
            for source in (ray.OUT, clock.OUT)
        },
        minimum_blank_flight=atanh(0.50) - atanh(0.20),
        panels=[panel(stops) for stops in STOPS],
        measured_response=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
