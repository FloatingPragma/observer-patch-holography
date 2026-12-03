"""Bound the area at a matched proper volume using two independent shell-volume readings.

Use one geodesic rest slice in each preparation, proper radial distance r and
V'(r)=A(r). In the numerical fixtures V and A are divided by the common 4π.
There is no Reciprocal Seam measurement of these input proper volumes here.
"""

import argparse
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def area_bound(v_minus, v_plus, h, minus_error, plus_error, second_derivative_bound,
               centering_error=0):
    """Return estimate and absolute error for simultaneous bounds at exact proper offsets ±h.

    The secant is the average of A on [r-h,r+h]. The constant term of its
    Taylor expansion is A(r); the linear term integrates to zero and the
    average of the absolute quadratic remainder is at most B*h²/6.
    """
    if h <= 0 or min(minus_error, plus_error, second_derivative_bound, centering_error) < 0:
        raise ValueError("The shell needs positive half-width and nonnegative error bounds")
    estimate = (v_plus - v_minus) / (2*h)
    radius = (minus_error + plus_error) / (2*h) + second_derivative_bound*h*h/6
    return estimate, radius + centering_error


def center_allowance(volume_mismatch, area_floor, first_derivative_bound):
    """Convert a residual in matching the target volume into an additional area error.

    The radial window must reach the target sphere. Throughout the path to
    it V' = A ≥ area_floor > 0 and |A'| ≤ the independently supplied bound.
    """
    if area_floor <= 0 or min(volume_mismatch, first_derivative_bound) < 0:
        raise ValueError("The matched target needs a positive area floor and bounded errors")
    return volume_mismatch * first_derivative_bound / area_floor


def as_strings(values):
    return [str(v) for v in values]


def volume(r, strength):
    return r**3/3 + strength*r**5*(r*r - 4)


def area(r, strength):
    return r*r + strength*(7*r**6 - 20*r**4)


def positive_control():
    # In an ultrastatic metric dr² + A(r)dΩ², these are normalized proper
    # areas and volumes. A/r² = 1 + k*(7*r⁴-20*r²) ≥ 1 - 100*k/7 > 0.
    r, h, error = F(2), F(1, 8), F(1, 4096)
    strength = F(1, 1024)
    edge = F(9, 4)
    assert 1-100*strength/7 > 0 and r+h < edge and r-h > F(7, 4)
    # This analytic bound on |A''| is independent of the endpoint readouts.
    assert 2 + strength*(210*edge**4 + 240*edge**2) < 9
    # Independent simple bounds on the same window, for optional targeting error.
    assert F(7, 4)**2*(1-100*strength/7) > 2
    assert 2*edge + strength*(42*edge**5 + 80*edge**3) < 8
    centering = center_allowance(error, F(2), F(8))
    panels = {}
    values = []
    for name, k, b, errors in (("reference", F(0), F(2), (error, -error)),
                                ("source", strength, F(9), (-error, error))):
        true = [volume(r-h, k), volume(r+h, k)]
        observed = [v+offset for v, offset in zip(true, errors, strict=True)]
        estimate, bound = area_bound(*observed, h, error, error, b, centering)
        target = area(r, k)
        assert volume(r, k) == F(8, 3) and abs(estimate-target) <= bound
        # The secant depends affinely on both readings; corners cover the closed error box.
        for sign_lo, sign_hi in product((-1, 1), repeat=2):
            trial, budget = area_bound(true[0]+sign_lo*error, true[1]+sign_hi*error, h,
                                       error, error, b)
            assert abs(trial-target) <= budget
        panels[name] = {"volume_reads_at_minus_and_plus": as_strings(observed),
                        "bound_on_A_second_derivative": str(b),
                        "area_estimate": str(estimate), "area_error_bound": str(bound),
                        "known_control_area_at_target": str(target)}
        values.append((estimate, bound, target))
    (blank, blank_error, blank_truth), (source, source_error, source_truth) = values
    contrast, budget = source-blank, source_error+blank_error
    actual = source_truth-blank_truth
    assert 0 < contrast-budget <= actual <= contrast+budget
    return {
        "control_family": "V/(4pi)=r^3/3 + k*r^5*(r^2-4), k=0 in reference, 1/1024 in source",
        "target_V_over_4pi": str(F(8, 3)), "center_r": str(r), "half_width": str(h),
        "simultaneous_absolute_endpoint_volume_error": str(error),
        "per_arm_target_volume_mismatch_allowance": str(error),
        "independent_local_area_floor_and_slope_ceiling": ["2", "8"],
        "per_arm_area_error_from_targeting": str(centering), "panels": panels,
        "source_minus_reference_estimate": str(contrast), "contrast_error_bound": str(budget),
        "certified_contrast_interval": as_strings([contrast-budget, contrast+budget]),
        "true_control_contrast": str(actual),
    }


def center_only_control():
    # On disjoint windows set H_i=a_i*(r-R_i)*(1-t²)^4, t=(r-R_i)/b.
    # Its zero extension is C³. V=r³/3+sum(H_i) has positive derivative
    # (the normalized area), equals the reference volume at each R_i, and
    # describes regular round metrics with identical radial distances.
    centers = tuple(map(F, (1, 2, 3)))
    b = F(1, 4)
    amplitudes = (F(1, 64), F(-1, 32), F(1, 16))
    assert min(y-x for x, y in zip(centers, centers[1:])) > 2*b
    # |H_i'| = |a_i*(1-t²)^3*(1-9t²)| ≤ 8|a_i| on its support.
    assert (min(centers)-b)**2 > 8*max(abs(a) for a in amplitudes)
    volumes, areas = [], []
    for r in centers:
        h, dh = F(0), F(0)
        for center, a in zip(centers, amplitudes, strict=True):
            t = (r-center)/b
            if abs(t) < 1:
                h += a*(r-center)*(1-t*t)**4
                dh += a*(1-t*t)**3*(1-9*t*t)
        volumes.append((r**3/3+h)/(r**3/3))
        areas.append((r*r+dh)/(r*r))
    assert volumes == [1, 1, 1] and areas == [F(65, 64), F(127, 128), F(145, 144)]
    return {"proper_radii": as_strings(centers), "disjoint_window_half_width": str(b),
            "amplitudes": as_strings(amplitudes), "volume_ratios": as_strings(volumes),
            "area_ratios": as_strings(areas)}


def run():
    return {
        "construction": "Finite instrument calibration on round ultrastatic control metrics. Lengths use a common proper radial ruler. Areas and volumes in the fixtures are divided by 4pi.",
        "scope": "The inference uses proper volumes measured independently of the entropy, the candidate energy and the area inferred here. The bounds assume V'=A in the declared proper radial coordinate, simultaneous input intervals, and independent derivative bounds. Native occupied-site counts, arrival volumes and clock exposures have no established calibration as these inputs.",
        "estimator": "Ahat=(V_plus-V_minus)/(2h), with area error <= (e_minus+e_plus)/(2h) + B*h^2/6 for |A''|<=B. The uncertainty on the source-minus-reference area is at most the sum of the two area error bounds. A centering budget |V(center)-V_target| times sup|A'|/inf A is added per arm. Include a proper-ruler error in the volume error at either endpoint via sup A times its radial error.",
        "bound_derivation": "The secant is the average of A on the proper shell. The odd Taylor term integrates to zero. A pointwise remainder bounded by B*t^2/2 contributes at most B*h^2/6 to the average. The triangle inequality gives the endpoint and subtraction terms for the entire simultaneous error box. An area floor converts target-volume mismatch to displacement, and the slope bound converts that displacement to area uncertainty.",
        "required_observer_records": "On each declared rest slice register one center, the same target proper volume, and two independently calibrated enclosed proper volumes at proper offsets -h and +h. Require nested geodesic balls through the target in a regular radial chart. Measure or establish the derivative and radial-ruler bounds independently of the contrast. Source and reference may have different central proper radii at the same target volume.",
        "calibration": positive_control(), "center_volumes_alone": center_only_control(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    report = json.dumps(run(), indent=2) + "\n"
    if parser.parse_args().verify:
        if report != (HERE / "shell-volume.json").read_text():
            raise ValueError("Shell-volume receipt differs")
        print("Verified shell-volume bounds, matched-volume contrast and three-radius control.")
    else:
        print(report, end="")
