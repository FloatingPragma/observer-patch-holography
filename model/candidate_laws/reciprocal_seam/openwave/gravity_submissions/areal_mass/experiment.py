"""Enclose spherical curvature from stationary clock, echo and bearing records."""
import json
import sys
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

# Reuse the existing calibration for the same archive and the same observers.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from radar_release.experiment import DIGEST, INPUT, bounds, iv, station

STATIONS = (0, 2, 4, 6, 8, 10, 12, 14, 32)


def hull(a, b):
    return iv.mpf([min(a.a, b.a), max(a.b, b.b)])


def enclose(left, right):
    x1, k1, r1 = left
    x2, k2, r2 = right
    if x1.b >= x2.a or r1.b >= r2.a or min(k1.a, k2.a) <= 0:
        raise ValueError("The radar and area differences must resolve an ordered strip")
    length = (x2 - x1) * hull(k1, k2)
    area_slope = (r2 - r1) / length
    radius = hull(r1, r2)
    defect = 1 - area_slope**2
    return radius * defect / 2, defect / radius**2


def analytic_controls():
    # X is radar range. N=1+X/10. R=8+s*(X+X^2/20), hence dR/dl=s.
    # The two static metrics give identical clock ratios and round-trip ranges.
    def point(x, s):
        x = iv.mpf(x)
        return x, 1 + x/10, 8 + s*(x+x**2/20)
    for s in (iv.mpf(1), iv.mpf('0.8')):
        mass, curvature = enclose(point(0, s), point(1, s))
        if s == 1:
            assert mass.a < 0 < mass.b and curvature.a < 0 < curvature.b
        else:
            assert mass.a > 0 and curvature.a > 0
            middle_radius = point('0.5', s)[2]
            exact = middle_radius * (1 - s**2)/2
            assert mass.a <= exact.a and exact.b <= mass.b


def run():
    if not __debug__:
        raise RuntimeError("Run the physical comparisons with assertions enabled")
    payload = INPUT.read_bytes()
    if sha256(payload).hexdigest() != DIGEST:
        raise ValueError("Unexpected dust survey")
    survey = json.loads(payload)
    assert survey['clock_bin'] == 2**-20 and survey['inner_areal_radius_standard'] == 8
    analytic_controls()
    outputs = {}
    # The source predictions enter only after the measurements have been reduced.
    expected = {"blank": iv.mpf(0), "ordinary": iv.mpf(1)/12, "held": iv.mpf(19)/132}
    for arm, block in survey["arms"].items():
        points = {row["station"]: station(row) for row in block["records"]}
        points[0] = iv.mpf(0), iv.mpf(1), iv.mpf(8)
        strips = [enclose(points[i], points[j]) for i, j in pairwise(STATIONS)]
        mass = iv.mpf([max(m.a for m, _ in strips), min(m.b for m, _ in strips)])
        assert mass.a <= expected[arm].a and expected[arm].b <= mass.b
        for other, value in expected.items():
            assert (other == arm) == bool(mass.a <= value.a and value.b <= mass.b)
        for m, curvature in strips:
            if arm == "blank":
                assert m.a < 0 < m.b and curvature.a < 0 < curvature.b
            else:
                assert m.a > 0 and curvature.a > 0
        outputs[arm] = {
            "constant_mass_length_outer_interval": bounds(mass),
            "witness_per_strip": [
                {"stations": [i, j], "mass_length": bounds(m), "angular_sectional_curvature": bounds(k)}
                for (i, j), (m, k) in zip(pairwise(STATIONS), strips)
            ],
        }
    return {"archive_sha256": DIGEST, "arms": outputs}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
