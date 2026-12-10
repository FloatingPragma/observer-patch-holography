"""Finite detector-error bounds for one surface light receiver."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np

from ..forced_step import forced_step as archives

HERE = Path(__file__).resolve().parent
RER = HERE.parents[5]
ETA = 1e-6
LEVEL = 4
SOURCES = 32
RECEIPT = HERE / "readings.json"


def round_reading(x):
    return round(float(x), 6)


def degrees_between(a, b):
    return math.degrees(math.atan2(abs(a[0] * b[1] - a[1] * b[0]), float(a @ b)))


def receiver_frame(chart, sky, seams):
    vertical = sky.owner[0]
    sides = sky.face[chart.plus[seams]] - sky.face[chart.minus[seams]]
    tangent = sides - (sides @ vertical)[:, None] * vertical
    east = tangent[0] / np.linalg.norm(tangent[0])
    north = tangent[1] - (tangent[1] @ east) * east
    assert np.linalg.norm(north) > 0.1 * np.linalg.norm(tangent[1])
    north /= np.linalg.norm(north)
    frame = np.stack([east, north], axis=1)
    operator = tangent @ frame
    u, singular, vt = np.linalg.svd(operator, full_matrices=False)
    assert singular[-1] > 0.01 * singular[0]
    inverse = (vt.T / singular) @ u.T
    return frame, inverse, singular


def receiver_coordinates(e, b):
    energy = np.sum(e * e, axis=1)
    mean_e = (e[:-1] + e[1:]) / 2
    mean_b = b[1:].mean(axis=1)[:, None]
    flux = np.cumsum(mean_e * mean_b, axis=0)
    return energy, np.vstack([np.zeros(3), flux]), mean_e, mean_b


def first_half(energy):
    return int(np.flatnonzero(energy >= 0.5 * energy.max())[0])


def observe(e, b, inverse):
    energy, flux, _, _ = receiver_coordinates(e, b)
    peak = int(energy.argmax())
    direction = inverse @ flux[peak]
    if not np.linalg.norm(direction):
        return None
    return first_half(energy), peak, direction


def bounds(e, b, inverse, least_singular):
    _, flux, mean_e, mean_b = receiver_coordinates(e, b)
    energy_lo = np.sum(np.maximum(abs(e) - ETA, 0.0) ** 2, axis=1)
    energy_hi = np.sum((abs(e) + ETA) ** 2, axis=1)
    earliest = int(np.flatnonzero(energy_hi >= 0.5 * energy_lo.max())[0])
    by = np.flatnonzero(energy_lo >= 0.5 * energy_hi.max())
    latest = int(by[0]) if by.size else len(e) - 1
    candidates = np.flatnonzero(energy_hi >= energy_lo.max())
    # Each sample of the two means has error <= ETA even if all errors are correlated.
    component_err = ETA * (abs(mean_e) + abs(mean_b) + ETA)
    accum_error = np.vstack([np.zeros(3), np.cumsum(component_err, axis=0)])
    nominal_tick, peak, nominal = observe(e, b, inverse)
    cone = 0.0
    for p in candidates:
        v = inverse @ flux[p]
        size = np.linalg.norm(v)
        radius = np.linalg.norm(accum_error[p]) / least_singular
        if radius >= size:
            cone = 180.0
            break
        cone = max(cone, degrees_between(v, nominal) + math.degrees(math.asin(radius / size)))
    return nominal_tick, peak, nominal, earliest, latest, min(180.0, cone), len(candidates)


def acquire(ldc):
    folder = ldc / "science/sphere_light"
    sys.path.insert(0, str(folder))
    import light
    import chart as charts

    raw = subprocess.check_output(["node", str(folder / "export_wiring.mjs"), str(LEVEL)])
    wiring = charts.load_wiring(raw)
    for name, expected in zip(("peers", "back", "enrolled"), archives.archive(LEVEL)):
        np.testing.assert_array_equal(wiring[name], expected)
    chart = charts.build(wiring)
    _, matrix, area = light.operators(chart)
    sky = light.light_sky(chart, matrix, area)
    _, seams, _ = chart.outward(0)
    assert len(seams) == 3 and not chart.bridge[seams].any()
    corners = chart.face[:3]
    frame, inverse, singular = receiver_frame(chart, sky, seams)
    v = sky.owner[0]
    angles = np.arctan2(np.linalg.norm(np.cross(sky.face, v), axis=1), sky.face @ v)
    distinct = {}
    for owner, face in enumerate(chart.face[::3]):
        if chart.member[owner] and 0.35 <= angles[face] <= 2.40:
            distinct.setdefault(int(face), owner)
    choices = np.array(list(distinct))[np.rint(np.linspace(0, len(distinct) - 1, SOURCES)).astype(int)]
    assert len(set(choices)) == SOURCES
    kicks, centre = light.gaussian_schedule(6)
    limit = math.ceil(math.pi * sky.radius_ticks) + centre
    stepper = light.Stepper(chart)
    electric = np.zeros((chart.S, SOURCES))
    magnetic = np.zeros((chart.F, SOURCES))
    local_e = np.zeros((limit + 1, 3, SOURCES))
    local_b = np.zeros_like(local_e)
    for tick in range(1, limit + 1):
        if tick <= len(kicks):
            magnetic[choices, np.arange(SOURCES)] += kicks[tick - 1]
        stepper.step(electric, magnetic)
        local_e[tick] = electric[seams]
        local_b[tick] = magnetic[corners]
    assert observe(np.zeros_like(local_e[:, :, 0]), np.zeros_like(local_b[:, :, 0]), inverse) is None

    rows, labels, estimates = [], [], []
    rng = np.random.default_rng(20261210)
    for i, face in enumerate(choices):
        e, b = local_e[:, :, i], local_b[:, :, i]
        the_time, peak, estimate, lower, upper, cone, peaks = bounds(e, b, inverse, singular[-1])
        for _ in range(4):
            perturbed = observe(e + rng.choice([-ETA, ETA], e.shape),
                                b + rng.choice([-ETA, ETA], b.shape), inverse)
            assert perturbed is not None and lower <= perturbed[0] <= upper
            assert degrees_between(estimate, perturbed[2]) <= cone + 1e-9
        target = sky.face[face] @ frame
        error = degrees_between(estimate, target)
        labels.append(target)
        estimates.append(estimate)
        rows.append({"owner": distinct[int(face)], "face": int(face),
                     "chart_angle_rad": round_reading(angles[face]),
                     "range_angle_rad": round_reading((the_time - centre) / sky.radius_ticks),
                     "arrival_tick": the_time, "arrival_enclosure": [lower, upper], "peak_tick": peak,
                     "possible_peak_count_bound": peaks,
                     "bearing_deg": round_reading(math.degrees(math.atan2(estimate[1], estimate[0]))),
                     "chart_bearing_deg": round_reading(math.degrees(math.atan2(target[1], target[0]))),
                     "bearing_error_deg": round_reading(error),
                     "detector_half_angle_bound_deg": math.ceil(cone * 1e6) / 1e6})
    range_errors = [abs(r["range_angle_rad"] / r["chart_angle_rad"] - 1) for r in rows]
    wrong = [degrees_between(v, labels[(i + 1) % len(labels)]) for i, v in enumerate(estimates)]
    return {"release": "20261203-electric-seams-v1", "seed": 2026120113, "level": LEVEL, "observer": 0,
            "release_manifest_sha256": hashlib.sha256((RER / archives.RUNS / "manifest.json").read_bytes()).hexdigest(),
            "archive_sha256": hashlib.sha256((RER / archives.RUNS / f"level{LEVEL}-seed2026120113.npz").read_bytes()).hexdigest(),
            "owners_of_component": chart.V, "source_count": len(rows), "window_last": limit, "launch_centre": centre,
            "radius_over_c_ticks": round_reading(sky.radius_ticks), "seams": seams.tolist(),
            "corners": corners.tolist(), "frame_singular_values": [round_reading(x) for x in singular],
            "absolute_raw_error": ETA, "median_abs_bearing_error_deg": round_reading(np.median([r["bearing_error_deg"] for r in rows])),
            "median_rel_range_error": round_reading(np.median(range_errors)),
            "largest_detector_half_angle_deg": max(r["detector_half_angle_bound_deg"] for r in rows),
            "largest_arrival_enclosure_width": max(r["arrival_enclosure"][1] - r["arrival_enclosure"][0] for r in rows),
            "wrong_label_median_abs_bearing_error_deg": round_reading(np.median(wrong)), "sources": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path, default=RER.parent / "large-defect-collider")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    out = acquire(args.ldc.resolve())
    if args.write:
        RECEIPT.write_text(json.dumps(out, indent=2) + "\n")
    elif out != json.loads(RECEIPT.read_text()):
        raise ValueError("Replay differs from the frozen receipt")
    print({k: v for k, v in out.items() if k != "sources"})


if __name__ == "__main__":
    main()
