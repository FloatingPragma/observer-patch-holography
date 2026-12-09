"""Bound the radial release profile from clock and bearing records in the dust control."""
from fractions import Fraction
from hashlib import sha256
from math import ceil, floor, inf, nextafter
from pathlib import Path
import json

from mpmath.ctx_iv import MPIntervalContext

iv = MPIntervalContext()
iv.dps = 45
INPUT = Path(__file__).resolve().parents[2] / "row_26/tagged_mass_response/annular_survey/readings.json"
DIGEST = "319a8a93104d5f701a754688eb488eb7b1d3057c5c0f63f58ed6d1471cb5b9b0"


def bounds(x):
    scale = 10**8
    return [floor(Fraction(nextafter(float(x.a), -inf))*scale)/scale,
            ceil(Fraction(nextafter(float(x.b), inf))*scale)/scale]


def spacing(stamps):
    a, b = stamps
    if not (type(a) is type(b) is int and b > a + 2):
        raise ValueError("Two resolved local marks are required")
    return iv.mpf([b-a-2, b-a+2])


def station(row):
    fw, rv = row["forward"], row["reverse"]
    f = spacing(fw["received_bins"])/spacing(fw["emitted_bins"])
    r = spacing(rv["emitted_bins"])/spacing(rv["received_bins"])
    lo, hi = max(f.a, r.a), min(f.b, r.b)
    if lo > hi:
        raise ValueError("Incompatible reciprocal clocks")
    k = iv.mpf([lo, hi])
    def sine(mark):
        theta = iv.mpf(str(mark["receiver_bearing_radians"])) + iv.mpf(["-1e-8", "1e-8"])
        if theta.a <= 0 or theta.b >= (iv.pi/2).a:
            raise ValueError("Use the registered acute bearings")
        return iv.sin(theta)
    radius = 8*k*sine(rv)/sine(fw)
    return spacing(row["radial_bins"])/2**21, k, radius


def run():
    if not __debug__:
        raise RuntimeError("Run the scientific checks with assertions enabled")
    if sha256(INPUT.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Unexpected annular clock and bearing record")
    survey = json.loads(INPUT.read_bytes())
    assert survey["clock_bin"] == 2**-20 and survey["inner_areal_radius_standard"] == 8
    outputs = {}
    for arm, block in survey["arms"].items():
        points = {row["station"]: station(row) for row in block["records"]}
        points[0] = iv.mpf(0), iv.mpf(1), iv.mpf(8)
        # Use the regularly spaced inner survey and the outermost resolved station.
        marks = [0, 2, 4, 6, 8, 10, 12, 14, 32]
        all_strips = {p: [] for p in range(4)}
        for a, b in zip(marks, marks[1:]):
            x1, k1, r1 = points[a]
            x2, k2, r2 = points[b]
            assert x1.b < x2.a and r1.b < r2.a
            inward = iv.ln(k2/k1)/(x2-x1)
            for p in all_strips:
                # Every point of the monotonically ranged strip lies in this interval.
                all_strips[p].append(inward * iv.mpf([r1.a,r2.b])**p)
        report = {}
        for power, strips in all_strips.items():
            lower = max(x.a for x in strips)
            upper = min(x.b for x in strips)
            report[str(power)] = dict(compatible=bool(lower<=upper),
                                      max_lower=bounds(lower)[0], min_upper=bounds(upper)[1])
        if arm == "blank":
            assert all(all(v.a <= 0 <= v.b for v in strips) for strips in all_strips.values())
        else:
            assert not report["0"]["compatible"] and not report["1"]["compatible"]
            assert report["2"]["compatible"] and not report["3"]["compatible"]
            mu = iv.mpf(1)/12 if arm == "ordinary" else iv.mpf(19)/132
            gain = mu/iv.sqrt(1-2*mu/8)
            assert all(v.a < gain.a and gain.b < v.b for v in all_strips[2])
        D, k, _ = points[32]
        outputs[arm] = {"mean_signed_radar_acceleration":bounds(-iv.ln(k)/D),
                        "power_tests":report}
    return outputs


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
