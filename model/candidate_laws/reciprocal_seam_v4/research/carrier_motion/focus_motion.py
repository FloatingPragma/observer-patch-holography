"""Check the frozen launch-blind forecasts and the limits of a point reading."""

import json
from itertools import product
from math import exp, sqrt

import numpy as np

from . import focus_reading as b
from . import focus_source as src
from . import joined_motion as joint
from . import joined_range as r
from .registration import HERE, digest

DATA = HERE / "focus_checks.json"
PIN = "e3bf5c24a40310fd1156e0090bbea0e19bb33e435a0c7fea0d2693c8603f5133"
PAIR_ERROR = 2.2e-7
SITE_ERROR = 0.00024
PRECISION = 1e-10


def risk():
    # A missed mark contributes a fair sign. Each site or clock event is
    # a Bernoulli outcome. No independence across questions is required.
    return sum(
        2 * n * exp(-count * (tol - PRECISION) ** 2 / 2)
        for n, count, tol in [
            (100, 2**26, src.PILOT_ERROR),
            (374, 2**48, b.EPS),
            (136, 2**51, PAIR_ERROR),
            (1224, 2**29, 2 * SITE_ERROR),
            (690, 2**28, 0.0006),
        ]
    )


def extra_stations(measured, panel):
    d = np.asarray(panel["station_means"])
    e = np.asarray(panel["input_error"])
    factors = np.asarray(panel["station_gains"])
    point = np.asarray(panel["point"])
    largest = 0.0
    geometric = 0.0
    count = 0
    for i, readings in enumerate(measured):
        assert set(readings) == set(r.NAMES) - set(panel["anchors"])
        g = panel["idle"][i]
        for name, n in readings.items():
            j = r.NAMES.index(name)
            y = b.signed(n) / g
            observed = 8 * (1 - y)
            err = abs(observed - d[i, j])
            limit = e[i] * factors[j] + 8 * b.EPS * (1 + abs(y)) / (g - b.EPS)
            assert err < limit < 0.0021
            largest = max(largest, float(err))
            if point[i]:
                v = np.array(panel["positions"][i]) - panel["stations"][j]
                geometric = max(geometric, float(abs(observed - v @ v)))
            count += 1
    assert count == 80
    return {"max_difference": largest, "max_point_difference": geometric}


def coordinates(panel):
    d = src.matrix()
    ref = joint.points(d, "BACF", d)
    u, v = joint.align(np.asarray(panel["stations"]), ref)
    x = np.asarray(panel["positions"]) @ u + v
    speed = np.asarray(panel["velocities"]) @ u
    coeff = x @ np.linalg.inv(np.linalg.cholesky(r.GRAM))
    return x, speed, coeff, u, v


def planes(control, panel, coeff):
    # Give B the label zero. The four affinely independent stations
    # B,A,C,F admit seven non-constant assignments to two parallel planes.
    patterns = np.asarray(list(product((0, 1), repeat=3))[1:])
    values = patterns @ coeff[2]
    gap = float(np.minimum(abs(values), abs(1 - values)).min())
    tol = sqrt(3 / (1 - 2 * r.Q)) * panel["point_error"][2]
    assert gap > 0.040 and tol < 0.010
    p = np.asarray(panel["idle"])
    heights = (1 + np.array([b.signed(n) for n in control["planes"]]) / p) / 2
    assert np.max(abs(heights - coeff.sum(axis=1))) < 0.001
    assert heights[2] > 1.30 and heights[6] < -0.17
    scrambled = control["scrambled_first_moving"]
    ref = b.signed(scrambled["*"])
    assert ref > 0.066
    z = (1 + b.signed(scrambled["planes"]) / ref) / 2
    m = np.array([8 * (1 - b.signed(scrambled[l]) / ref) for l in r.NAMES])
    d = src.matrix()
    x = joint.points(d, panel["anchors"], m[None, :])[0]
    rho = float(m[r.NAMES.index(panel["anchors"][0])] - x @ x)
    assert 0.62 < z < 0.63 and rho > 1.11
    return {
        "normalized_levels": heights.tolist(),
        "minimum_binary_gap": gap,
        "assignment_error": tol,
        "dephased_level": z,
        "dephased_excess": rho,
    }


def pairs(held, panels):
    n = held["pair_trials"]
    assert n == 2**51 and len(held["pair_products"]) == 136
    y = np.array([b.signed(z, n) for z in held["pair_products"]])
    left, right = (np.array(panels[k]["idle"]) for k in "CD")
    ref = np.array([left[i] * right[j] for i, j in b.PAIRS])
    err = np.array([b.EPS * (left[i] + right[j] + b.EPS) for i, j in b.PAIRS])
    data = 8 * (1 - 5 * y / ref)
    limit = (40 * PAIR_ERROR + abs(8 - data) * err) / (ref - err)
    assert max(limit) < 0.006
    report = {}
    for detector, p in panels.items():
        x = np.array(p["positions"])
        pe = np.array(p["point_error"])
        rh = np.array(p["excess_bound"])
        delta = abs(data - p["pairs"])
        diff = []
        for idx, (i, j) in enumerate(b.PAIRS):
            length = np.linalg.norm(x[i] - x[j])
            tol = (pe[i] + pe[j]) * (2 * length + pe[i] + pe[j])
            assert delta[idx] < limit[idx] + rh[i] + rh[j] + tol
            if p["point"][i] and p["point"][j]:
                discrepancy = abs(data[idx] - length**2)
                assert discrepancy < limit[idx] + tol + 2e-8
                diff.append(discrepancy)
        assert len(diff) == 120
        report[detector] = {"all": float(max(delta)), "point_only": float(max(diff))}
    control = b.PAIRS.index((14, 14))
    assert data[control] - limit[control] > 0.09
    return {
        "observed": data.tolist(),
        "largest_error_bound": float(limit.max()),
        "detuned_self": float(data[control]),
        "max_differences": report,
    }


def validate(panel, receiver, held):
    x, velocity, c, u, v = coordinates(panel)
    # The affine rank of endpoint pairs is invariant under the invertible
    # map from endpoints to position and displacement per common interval.
    z = x[:14].reshape(7, 6)
    least = float(np.linalg.svd(z[1:] - z[0], compute_uv=False)[-1])
    error = sqrt(12) * 2 * max(panel["point_error"])
    assert least > 0.1787 and error < 0.0127
    assert held["sighting_trials"] == 2**29
    sites = np.asarray(held["sightings"]) / held["sighting_trials"]
    assert sites.shape == (8, 17, 9) and np.all(sites.sum(axis=2) == 1)
    discrepancies = abs(sites - np.array(panel["predicted_sightings"]) / b.SCALE)
    ceilings = np.asarray(panel["sighting_bounds"]) + SITE_ERROR + 1e-8
    assert np.all(discrepancies.max(axis=(1, 2)) < ceilings)
    return {
        "frame_matrix": u.tolist(),
        "translation": v.tolist(),
        "common_positions": x.tolist(),
        "common_velocities": velocity.tolist(),
        "basis_coefficients": c.tolist(),
        "least_endpoint_singular": least,
        "perturbation_limit": error,
        "five_other_stations": extra_stations(held["other"][receiver], panel),
        "control": planes(held["controls"][receiver], panel, c),
        "sighting_max_difference": float(discrepancies.max()),
        "sighting_max_limit": float(ceilings.max()),
    }


def run():
    plan = json.loads(b.PLAN.read_bytes())
    held = json.loads(DATA.read_bytes())
    assert digest(b.PLAN) == held["forecast_sha256"] == PIN
    assert plan["manifest_sha256"] == held["manifest_sha256"]
    assert plan["program_sha256"] == held["program_sha256"] == digest(src.PROGRAM)
    assert plan["signs_sha256"] == digest(b.RAW)
    assert plan["pilot_sha256"] == digest(src.PILOT)
    assert plan["prior_clock_sha256"] == digest(b.CLOCK)
    assert plan["ruler_sha256"] == digest(r.PLAN)
    assert plan["schedule_sha256"] == digest(HERE / "end_map.json")
    assert plan["pair_indices"] == [list(z) for z in b.PAIRS]
    assert risk() < 1.6e-18
    listeners = plan["listeners"]
    survey = {k: validate(listeners[k], k, held) for k in "CD"}
    offsets = {}
    for key in ("common_positions", "common_velocities"):
        x, y = [np.asarray(survey[side][key]) for side in "CD"]
        length = 14 if key == "common_positions" else 7
        differences = np.linalg.norm(x[:length] - y[:length], axis=1)
        bound = "point_error" if length == 14 else "velocity_bound"
        limits = np.asarray([listeners[side][bound] for side in "CD"]).sum(axis=0)
        assert np.all(differences < limits[:length])
        offsets[key] = float(differences.max())
    return {
        "manifest_sha256": plan["manifest_sha256"],
        "forecast_sha256": PIN,
        "held_sha256": digest(DATA),
        "conditional_sampling_bound": risk(),
        "readers": survey,
        "largest_differences": offsets,
        "paired": pairs(held, listeners),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
