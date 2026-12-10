"""Predict a held cap reading after the signed boundary reports arrive at observer 0."""

import argparse
from fractions import Fraction
import json
from math import acos, ceil, cos, floor, pi, sqrt
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.stats import norm

from . import measure

HERE = Path(__file__).resolve().parent


def route(chart, receipts, source, home=0):
    path = [home]
    while path[-1] != source:
        at = path[-1]
        word = int(receipts[at, source])
        assert word != 65535 and (word & 3) < 3 and chart.enrolled[at, word & 3]
        supplier = int(chart.peers[at, word & 3])
        assert (int(receipts[supplier, source]) >> 4) + 1 == (word >> 4)
        path.append(supplier)
    return list(reversed(path))


def multiply(x, y):
    values = [a * b for a in x for b in y]
    return min(values), max(values)


def minus(x, y):
    return x[0] - y[1], x[1] - y[0]


def calibrated_angles(labels):
    result = []
    for line in labels:
        initial = line["owner_signed_raw_means"][0]
        err = line["raw_mean_radius"]
        ratios = multiply(
            line["fourth_Qbar_read"], [1 / (initial + err), 1 / (initial - err)]
        )
        low, high = line["field_radians_per_record"]
        branch = floor(4 * low / pi)
        assert branch == floor(4 * high / pi) and branch in (0, 1)
        interval = (acos(ratios[1]), acos(ratios[0]))
        if branch == 1:
            interval = (2 * pi - interval[1], 2 * pi - interval[0])
        result.append((max(low, interval[0] / 4), min(high, interval[1] / 4)))
    assert all(lo <= hi for lo, hi in result)
    return result


def cosine_range(n, angle):
    lo, hi = n * angle[0], n * angle[1]
    values = [cos(lo), cos(hi)] + [
        (-1) ** k for k in range(ceil(lo / pi), floor(hi / pi) + 1)
    ]
    return min(values), max(values)


def predict_ranges(y, j, angles, n):
    # lambda = 2(1-cos theta)/h², inferred from the calibrated local seam record.
    lam = [(18 * (1 - cos(a)), 18 * (1 - cos(b))) for a, b in angles]
    delta = minus(lam[1], lam[0])
    first = multiply(minus(multiply(lam[1], y), j), [1 / delta[1], 1 / delta[0]])
    second = minus(y, first)
    low = multiply(first, cosine_range(n, angles[0]))
    high = multiply(second, cosine_range(n, angles[1]))
    return [low[0] + high[0], low[1] + high[1]]


def collect(ports, samples):
    # Fresh signed-value packet relay on the validated routes. No sender's
    # sample is available at observer 0 until its actual comparison hop count.
    active = list(range(len(ports)))
    delivered = {}
    for t in range(100):
        next_active = []
        for idx in active:
            route = ports[idx]["route_to_observer_0"]
            assert route[t] >= 0
            if t + 1 == len(route):
                assert route[t] == 0
                delivered[idx] = samples[idx]
            else:
                next_active.append(idx)
        active = next_active
        if not active:
            return delivered, t
    raise AssertionError("The rim did not report in the acquisition window")


def run(ldc):
    folder = ldc / "science/sphere_light"
    sys.path[:0] = [str(folder), str(ldc / "science/sphere_vacuum")]
    import chart as charts
    import light
    import vacuum

    w = charts.load_wiring(
        subprocess.check_output(["node", str(folder / "export_wiring.mjs"), "1"])
    )
    chart = charts.build(w)
    arm = json.loads((HERE / "readings.json").read_text())
    archive = (
        measure.mount.RER
        / measure.mount.archives.RUNS
        / f"level1-seed{measure.mount.SEED}.npz"
    )
    with np.load(archive) as stored:
        receipts = stored["first_receipts"]
        np.testing.assert_array_equal(w["peers"], stored["neighbors"])
    c = chart.C.toarray().astype(int)
    f, g = arm["cap_faces"]
    seam = arm["seam"]
    assert c[seam, f] == 1 and c[seam, g] == -1 and chart.seam_a[seam] == 0
    K = c.T @ c
    weight = [
        Fraction(6 * int(K[f, j]), int(chart.area6[f]))
        - Fraction(6 * int(K[g, j]), int(chart.area6[g]))
        for j in range(chart.F)
    ]
    assert sum(weight) == 0
    ports = []
    for j in range(chart.F):
        if not weight[j] or j in (f, g):
            continue
        choices = []
        for m in np.flatnonzero((c[:, j] != 0) & ((c[:, f] != 0) | (c[:, g] != 0))):
            incident = f if c[m, f] else g
            for a in [int(chart.seam_a[m]), int(chart.seam_b[m])]:
                path = route(chart, receipts, a)
                choices.append((len(path), int(m), a, incident, path))
        _, m, a, incident, path = min(choices)
        sense = int(c[m, j]) * (1 if a == chart.seam_a[m] else -1)
        ports.append(
            dict(
                exterior_face=j,
                cap_face=incident,
                seam=m,
                reporter=a,
                outward_to_exterior_difference=sense,
                route_to_observer_0=path,
                circulation_coefficient=str(weight[j]),
            )
        )
    first_at = max(len(p["route_to_observer_0"]) - 1 for p in ports)
    target_n = first_at + 4
    vac = vacuum.Vacuum(chart.C.T @ chart.C, chart.area())
    field = light.Stepper(chart)
    rawcov = vac.raw_covariance()[: chart.F, : chart.F]
    rng = np.random.default_rng(289329)
    copies = 2**20
    # 3 trials, at most 2(27)+20 component estimates in each. Also cover the
    # endpoint calibration bounds in measure.py if the inferences are joined.
    z = norm.ppf(1 - 0.001 / 500)

    def sample(e, which, end):
        direction = 1 if chart.seam_a[which] == end else -1
        error = sqrt(float(c[which] @ rawcov @ c[which]) / copies)
        return float(rng.normal(e[which] * direction, error)), z * error

    local = vac.U / vac.s[:, None]
    selected = local[:, [0, -1]]
    selected = selected / (c[seam] @ selected)
    lam = vac.w[[0, -1]]
    theta = 2 * np.arcsin(float(measure.H) * np.sqrt(lam) / 2)
    angles = calibrated_angles(arm["tones"])
    cases = []
    for amplitudes in [(2.25, 0.75), (-0.5, 3.5), (0.0, 0.0)]:
        q = selected @ amplitudes
        e = c @ q
        b = np.zeros(chart.F)
        y, err_y = sample(e, seam, 0)
        j = -float(weight[g]) * y
        coeff_y = -float(weight[g])
        err_j = 0.0
        raw = []
        emitted = [sample(e, p["seam"], p["reporter"]) for p in ports]
        packets, t_complete = collect(ports, emitted)
        assert t_complete == first_at
        for idx, port in enumerate(ports):
            r, radius = packets[idx]
            d = r * port["outward_to_exterior_difference"]
            coeff = float(weight[port["exterior_face"]])
            if port["cap_face"] == g:
                d -= y
                coeff_y -= coeff
            j += coeff * d
            err_j += abs(coeff) * radius
            raw.append([r, radius])
        err_j += abs(coeff_y) * err_y
        forecast = predict_ranges(
            [y - err_y, y + err_y], [j - err_j, j + err_j], angles, target_n
        )
        for n in range(1, target_n + 1):
            prev_e = e.copy()
            field.step(e, b)
        held_a, ra = sample(prev_e, seam, 0)
        held_b, rb = sample(e, seam, 0)
        held = (held_a + held_b) / 2
        er = (ra + rb) / 2
        exact = float(np.asarray(amplitudes) @ np.cos(target_n * theta))
        assert forecast[0] <= exact <= forecast[1] and abs(held - exact) <= er
        cases.append(
            dict(
                undisclosed_launch_amplitudes=list(amplitudes),
                home_initial_mean=y,
                boundary_means_and_radii_in_port_order=raw,
                initial_circulation=j,
                initial_circulation_radius=err_j,
                predicted=forecast,
                held=[held - er, held + er],
            )
        )
    assert (
        cases[1]["held"][1] < cases[0]["held"][0]
        or cases[1]["held"][0] > cases[0]["held"][1]
    )

    # Exact mask controls: kick any one exterior face, keeping the whole initial
    # cap and all remaining boundary reporters unchanged. The very next local
    # reading changes by the stated exact rational. Check both signs for every mask.
    counterexamples = []
    for p in ports:
        j = p["exterior_face"]
        other = [r["seam"] for r in ports if r != p]
        for sign in (-1, 1):
            e = c[:, j].astype(float) * sign
            assert e[seam] == 0 and not np.any(e[other])
            b = np.zeros(chart.F)
            field.step(e, b)
            delta = -(measure.H**2) * weight[j] * sign / 2
            assert abs(e[seam] / 2 - float(delta)) < 1e-13
        counterexamples.append(
            {
                "masked_face": j,
                "next_midpoint_for_unit_circulation": str(
                    -(measure.H**2) * weight[j] / 2
                ),
            }
        )
    return dict(
        release=arm["release"],
        manifest_sha256=arm["manifest_sha256"],
        archive_sha256=arm["archive_sha256"],
        cap_faces=[f, g],
        sender=0,
        first_complete_report=first_at,
        held_record=target_n,
        ports=ports,
        calibrated_input="two surveyed standing modes, zero initial flux; calibration angles and the held-mixture seam means only",
        calibrated_angle_intervals=angles,
        shots_per_seam=copies,
        mask_controls=counterexamples,
        held_trials=cases,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--ldc", type=Path, default=measure.mount.RER.parent / "large-defect-collider"
    )
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    result = run(args.ldc.resolve())
    name = HERE / "rim.json"
    if args.write:
        name.write_text(json.dumps(result, indent=2) + "\n")
    else:
        measure.verify(result, json.loads(name.read_text()))
    print(
        len(result["ports"]),
        result["first_complete_report"],
        result["held_record"],
        [(case["predicted"], case["held"]) for case in result["held_trials"]],
    )
