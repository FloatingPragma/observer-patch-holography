"""Flat comparison geometries on the same five-beacon observer records."""

from hashlib import sha256
import json
from math import acos, asin, atan2, ceil, cos, degrees, dist, pi, radians, sin
from pathlib import Path

from . import centre_beacons as b

OUT = Path(__file__).with_suffix(".json")
# Retrospective witnesses only.
RANGES_TWICE = [3.7, 3.1, 3.1, 3.9, 3.1]
HEIGHT_ANGLES = [10, 22, 49, 37, 57]
XY8 = [[7, -14], [10, -7], [13, 0], [14, 5], [10, 7]]


def lower_limits(half_azimuth, clock_upper):
    """Each radial round trip is longer than 3."""
    x = 2 * clock_upper / 6
    theta = 2 * asin(x)
    if not theta < 2 * half_azimuth < pi / 2:
        raise ValueError("Need resolved azimuthal separation above the spatial bound")
    return dict(
        maximum_spatial_separation=degrees(theta),
        minimum_absolute_mean_elevation=degrees(acos(x / sin(half_azimuth))),
        minimum_each_absolute_elevation=degrees(
            acos(sin(theta) / sin(2 * half_azimuth))
        ),
    )


def run():
    raw = b.OUT.read_bytes()
    receipt = json.loads(raw)
    xyz = {b.CENTRE: [0.0, 0.0, 0.0]}
    plane = {b.CENTRE: [0, 0]}
    for site, t, e, p in zip(
        receipt["beacons"], RANGES_TWICE, HEIGHT_ANGLES, XY8, strict=True
    ):
        phi, el = radians(site["degrees"]), radians(e)
        xyz[site["face"]] = [
            t / 2 * cos(el) * cos(phi),
            t / 2 * cos(el) * sin(phi),
            t / 2 * sin(el),
        ]
        plane[site["face"]] = p
    pairs = []
    for pair in receipt["pairs"]:
        i, j = pair["ports"]
        t = 2 * dist(xyz[i], xyz[j])
        d2 = sum((a - c) ** 2 for a, c in zip(plane[i], plane[j], strict=True))
        n = pair["both_counts"]
        assert ceil(t) == n
        assert 16 * (n - 1) ** 2 < d2 < 16 * n * n
        pairs.append(
            dict(
                ports=[i, j],
                measured_both=n,
                example_duration=t,
                margin=min(n - t, t + 1 - n),
                planar_16_times_duration_squared=d2,
            )
        )
    assert any(p["ports"] == [47, 7] and p["measured_both"] == 2 for p in pairs)
    return dict(
        source=receipt["source"],
        receipt_sha256=sha256(raw).hexdigest(),
        scope="Two retrospective geometries, neither independently surveyed",
        faces=[v["face"] for v in receipt["beacons"]],
        supplied_elevation_degrees=HEIGHT_ANGLES,
        supplied_double_range=RANGES_TWICE,
        alternative_positions_times_eight=XY8,
        alternative_bearings=[degrees(atan2(y, x)) for x, y in XY8],
        comparisons=pairs,
        if_azimuths_are_calibrated_in_degrees=lower_limits(pi / 6 - 0.000073, 65 / 63),
        measured_elevation=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
