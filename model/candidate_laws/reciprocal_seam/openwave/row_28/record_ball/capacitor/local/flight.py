"""Predict tagged flights for two compatible radial readings with equal clocks."""

from hashlib import sha256
import json
from math import radians, sin, sqrt

from scipy.integrate import quad

from . import read


ANGLES = [*range(2, 11), 15, 30]


def flights(record):
    lam = record["radius_ratio"]
    a = record["inner_radius_over_half_time"]
    f = record["F_inner"]
    mu = record["twice_mass_over_inner_radius"]
    k = record["Lambda_times_half_time_squared"] * a**2 / 3
    peak = min(lam, max(1.0, 1.5*mu))

    def potential(x):
        return ((1 - mu/x)/x**2 - k)/f

    def time(x):
        return a / (sqrt(f) * x**2 * potential(x))

    radial = quad(time, 1, lam, points=[peak])[0]
    assert abs(radial-1) < 1e-8
    predictions = []
    for degrees in ANGLES:
        sine2 = sin(radians(degrees))**2
        ratio = None
        if sine2 * potential(peak) < 1:
            def delay(x):
                return time(x) / sqrt(1 - sine2*potential(x))

            ratio = quad(delay, 1, lam, points=[peak])[0] / radial
        predictions.append(dict(launch_degrees=degrees, reaches_plate=ratio is not None,
                                time_ratio=ratio))
    return dict(critical_degrees=record["critical_angle"], predictions=predictions)


def experiment():
    receipt = (read.HERE / "record.json").read_bytes()
    source = json.loads(receipt)
    assert source == read.read()
    args = (source["free_return_count"], 1/12, 1/3, 1,
            sqrt(7/6))
    case = read.compare(*args)
    assert read.rounded(case) == source["equal_clocks"]
    return read.rounded(dict(
        source_sha256=sha256(receipt).hexdigest(),
        manifest_sha256=source["manifest_sha256"], measured_angular_flights=False,
        calibration_degrees=ANGLES[:9], held_degrees=ANGLES[9:],
        flat=flights(case["regular"]), curved=flights(case["with_fixed_radius_ratio"]),
    ))


if __name__ == "__main__":
    print(json.dumps(experiment(), indent=2))
