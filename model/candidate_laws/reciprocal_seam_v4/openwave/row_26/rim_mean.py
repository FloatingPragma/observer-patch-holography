"""Conditional thresholds in entropy units for one fixed-radius clock lottery."""

from fractions import Fraction
import json
from math import log, pi, sqrt
from pathlib import Path

from . import two_units as source

OUT = Path(__file__).with_suffix(".json")
R = 0.5


def q(r):
    return sqrt(1 - r * r)


def weight(r):
    return (1 - 2 * r * r) / (q(r) * R * q(R))


def inward(dz, clock):
    """Clock and mean inward acceleration both scaled by independent eta."""
    return R * q(R) / (1 - q(R)) * (clock - dz / (4 * pi * q(R) ** 2))


def report():
    data = json.loads(source.OUT.read_bytes())
    assert data["manifest_sha256"] == source.n.reg.DIGEST
    unit = float(Fraction(data["unit"]))
    table = {}
    for base in (2, 3):
        for sign in (1, -1):
            dz = sign * log(base) * unit
            clock = dz / (4 * pi * q(R) ** 2)
            table[f"{sign:+d} log {base}"] = dict(
                dZ=dz,
                eta_spatial_moment=-R * dz / (8 * pi * q(R)),
                eta_clock_zero_inward=clock,
                eta_inward_at_zero_clock=inward(dz, 0),
            )
    return dict(
        scope="Conditional first variations at either triple. No proper clock data.",
        release=data["release"],
        manifest_sha256=data["manifest_sha256"],
        radius=R,
        clock_gain=R * q(R) / (1 - q(R)),
        targets=table,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
