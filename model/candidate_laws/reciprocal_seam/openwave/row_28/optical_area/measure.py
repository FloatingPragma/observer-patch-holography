"""Infer relative optical face weights from electric seam receipts and test an aperture ruler."""

import argparse
from functools import reduce
import hashlib
import json
from itertools import combinations
import math
from operator import or_
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import shortest_path
import sympy as sp

from ...row_21.optical_distance import boundary, measure as ruler

HERE = Path(__file__).resolve().parent
QUANTUM = 1e-6
HOME = 1  # Observer 0's other live face is 0. Face 1 has three unsaturated layers.


def pulse(stepper, chart, faces, sign):
    loop = chart.C[:, faces].toarray()
    electric = sign * loop
    magnetic = np.zeros((chart.F, len(faces)))
    stepper.step(electric, magnetic)
    return np.rint((electric - sign * loop) / QUANTUM).astype(int)


def design(incidence, faces):
    cross = incidence.T @ incidence[:, faces]
    return -np.einsum("ef,fj->ejf", incidence, cross).reshape(-1, incidence.shape[1])


def infer(chart, stepper):
    """Reader takes endpoint deltas, unit loop orders and signed incidence only."""
    incidence = chart.C.toarray()
    # A face absent from the supports of all launches has a zero design column.
    # Select the first covering set by cardinality and address, using topology alone.
    gram = incidence.T @ incidence
    cover = [sum(1 << int(i) for i in np.flatnonzero(column)) for column in gram.T]
    fit = next(
        group
        for n in range(1, 5)
        for group in combinations(range(chart.F), n)
        if reduce(or_, (cover[j] for j in group)) == (1 << chart.F) - 1
    )
    assert fit == (0, 8, 11, 24)
    fit = np.array(fit)
    held = np.array(sorted(set(range(chart.F)) - set(fit)))
    observations = pulse(stepper, chart, fit, 1)
    negative = pulse(stepper, chart, fit, -1)
    np.testing.assert_array_equal(negative, -observations)
    assert not pulse(stepper, chart, held, 0).any()
    matrix = design(incidence, fit)
    # Frozen independent seam/launch addresses from the incidence design alone.
    rows = [
        162,
        4,
        319,
        81,
        122,
        20,
        104,
        258,
        130,
        36,
        303,
        138,
        92,
        184,
        230,
        247,
        405,
        410,
        76,
        339,
        418,
        180,
        307,
        221,
        386,
        255,
        72,
    ]
    minor = sp.Matrix(matrix[rows].astype(int))
    determinant = minor.det()
    assert determinant == 44789760
    inverse = minor.inv()
    divisions = inverse @ sp.Matrix(observations.ravel()[rows])
    weights = np.array([float(x / 10**6) for x in divisions])
    norm = max(sum(abs(x) for x in inverse.row(i)) for i in range(chart.F))
    assert norm == sp.Rational(37, 6)
    error = float(norm) * (QUANTUM / 2) + 1e-12
    assert np.all(weights > error)
    tests = pulse(stepper, chart, held, 1)
    check = design(incidence, held)
    residual = np.abs(check @ weights - tests.ravel() * QUANTUM)
    uncertainty = np.sum(np.abs(check), axis=1) * error + QUANTUM / 2
    assert np.all(residual <= uncertainty)
    uniform_design = matrix.sum(axis=1)
    uniform = (uniform_design @ (observations.ravel() * QUANTUM)) / (
        uniform_design @ uniform_design
    )
    uniform_disagreement = np.max(
        abs(check.sum(axis=1) * uniform - tests.ravel() * QUANTUM)
    )
    # A single pair of equal-magnitude incidences with disjoint quantisation bins
    # also rules out every uniform weight, independently of how uniform is fitted.
    held_sums = abs(check.sum(axis=1))
    one = np.flatnonzero(held_sums == 1)
    magnitudes = abs(tests.ravel()[one])
    extremes = [int(one[np.argmin(magnitudes)]), int(one[np.argmax(magnitudes)])]
    assert np.ptp(magnitudes) > 1
    calibrated = 1 / weights
    figures = {
        "fit_faces": fit.tolist(),
        "held_faces": held.tolist(),
        "endpoint_record_orientation": "from seam_a toward seam_b; opposite outward end negates the reading",
        "fit_change_in_counter_divisions_seams_by_launch": observations.tolist(),
        "held_change_in_counter_divisions_seams_by_launch": tests.tolist(),
        "seam_endpoints": np.column_stack((chart.seam_a, chart.seam_b)).tolist(),
        "signed_loops_by_face": [
            [[int(e), int(incidence[e, f])] for e in np.flatnonzero(incidence[:, f])]
            for f in range(chart.F)
        ],
        "inverse_weights_in_h_squared_units": weights.round(10).tolist(),
        "absolute_weight_error_upper": math.ceil(error * 1e12) / 1e12,
        "training_scalar_indices": rows,
        "integer_minor_determinant": int(determinant),
        "exact_inverse_infinity_norm": str(norm),
        "held_readings": tests.size,
        "fit_rank": chart.F,
        "division": QUANTUM,
        "max_held_error": round(float(residual.max()), 10),
        "uniform_best_fit_max_held_error": round(float(uniform_disagreement), 8),
        "uniform_unit_coefficient_witnesses": [
            {
                "receiving_seam": i // len(held),
                "emitting_face": int(held[i % len(held)]),
                "absolute_counter_divisions": int(abs(tests.ravel()[i])),
            }
            for i in extremes
        ],
    }
    return calibrated, weights, error, figures


def share_interval(weights, error, members):
    lo, hi = 1 / (weights + error), 1 / (weights - error)
    low = lo[members].sum() / (lo[members].sum() + hi[~members].sum())
    high = hi[members].sum() / (hi[members].sum() + lo[~members].sum())
    return [math.floor(low * 1e8) / 1e8, math.ceil(high * 1e8) / 1e8]


def forecast(ranges, transform, k):
    bounds = [[transform(x) for x in r] for r in ranges]
    z, cal, target = bounds[0], bounds[1], bounds[k]
    # Relative to the finite aperture at the origin. A single scale is set by
    # two elapsed propagation ticks at layer 1. Use outward interval arithmetic.
    low = 2 * (target[0] - z[1]) / (cal[1] - z[0])
    high = 2 * (target[1] - z[0]) / (cal[0] - z[1])
    return [math.floor(low * 1e4) / 1e4, math.ceil(high * 1e4) / 1e4]


def reread_echo(rec, panels, home, target, weights, weight_error, step):
    """Decode both trigger dates from outward reports using only optical weight bounds."""
    stamps = {}
    for face in (target, home):
        accum = 0.0
        first = None
        signs = np.array(
            [port["boundary_orientation"] for port in panels[face]["ports"]]
        )
        for row in rec["outward_samples"]:
            if row["face"] != face:
                continue
            active, parked = np.asarray(row["outward_active_and_parked"]).T
            delta = active if face == target else active - parked
            accum -= float(signs @ delta) / step
            n = row["stamp"]
            # Target has no drive before reception. The two home drives cancel.
            launch = rec["launch"] if face == target else rec["reply_at"]
            if launch is None or n <= launch:
                continue
            x = rec["sign"] * accum * weights[face]
            e = abs(accum) * weight_error + 1e-13
            if x - e >= float(ruler.FLOOR):
                first = n
                break
            assert x + e < float(ruler.FLOOR), (
                "Trigger ambiguous at the measured area resolution"
            )
        stamps[str(face)] = first
    assert stamps[str(target)] == rec["remote_field_stamp"]
    assert stamps[str(home)] == rec["home_echo_field_stamp"]
    return stamps


def run(ldc, release_manifest):
    folder = ldc / "science/sphere_light"
    sys.path.insert(0, str(folder))
    import chart as charts
    import light

    wiring = charts.load_wiring(
        subprocess.check_output(["node", str(folder / "export_wiring.mjs"), "1"])
    )
    mounts = ruler.mounts
    for key, original in zip(("peers", "back", "enrolled"), mounts.archives.archive(1)):
        np.testing.assert_array_equal(wiring[key], original)
    chart = charts.build(wiring)
    stepper = light.Stepper(chart)
    areas, weights, error, readings = infer(chart, stepper)
    # The chart area enters only this independent end-to-end check and the
    # separately commissioned native face radar (whose trigger also uses it).
    registered = chart.area6 / chart.area6.sum()
    np.testing.assert_allclose(areas / areas.sum(), registered, rtol=5e-5)
    assert HOME in chart.face.reshape(-1, 3)[0]
    neighbors = (chart.C.T @ chart.C).toarray() < 0
    layers = shortest_path(neighbors, directed=False, unweighted=True)[HOME]
    assert np.isfinite(layers).all()
    lookup = json.loads((ruler.HERE / "readings.json").read_text())[
        "face_distance_ruler"
    ]
    root = mounts.RER / mounts.archives.RUNS
    path = root / f"level1-seed{mounts.SEED}.npz"
    with np.load(path, allow_pickle=False) as data:
        receipts = data["first_receipts"].astype(int)

    def panel(face, host):
        ports = boundary.reporters(chart, host, face, receipts, False)
        return {
            "host": host,
            "ports": ports,
            "latency": max(len(p["relay_path"]) - 1 for p in ports),
        }

    ranges, shells = [], []
    for k in range(int(layers.max())):  # full aperture has no rim
        member = layers <= k
        ranges.append(share_interval(weights, error, member))
        entry = {
            "layer": k,
            "faces": np.flatnonzero(member).tolist(),
            "share_interval": ranges[-1],
        }
        if k:
            target = next(
                int(f)
                for f in np.flatnonzero(layers == k)
                if lookup["owner_for_each_face"][f] != 0
            )
            host = lookup["owner_for_each_face"][target]
            panels = {HOME: panel(HOME, 0), target: panel(target, host)}
            cases = []
            for sign, wait, reply in ((1, 0, True), (-1, 3, True), (1, 0, False)):
                rec = boundary.trial(
                    chart,
                    stepper,
                    panels,
                    HOME,
                    target,
                    start=3,
                    sign=sign,
                    wait=wait,
                    reply=reply,
                    save=True,
                )
                rec["trigger_stamps_from_measured_weights"] = reread_echo(
                    rec, panels, HOME, target, weights, error, stepper.h
                )
                if sign != 1 or not reply:
                    rec.pop("outward_samples")
                if reply:
                    corrected = (
                        rec["home_host_read"]
                        - rec["launch"]
                        - sum(p["latency"] for p in panels.values())
                        - wait
                        - 2
                    )
                    assert corrected == 2 * k
                    rec["corrected_round_trip"] = corrected
                else:
                    assert rec["home_host_read"] is None
                cases.append(rec)
            entry.update(
                target_face=target,
                answering_observer=host,
                report_panels={str(f): p for f, p in panels.items()},
                radar=cases,
            )
        shells.append(entry)
    for k in range(2, len(shells)):
        shells[k]["flat_round_trip_interval"] = forecast(ranges, math.sqrt, k)
        shells[k]["static_round_trip_interval"] = forecast(
            ranges, lambda s: math.atanh(math.sqrt(s)), k
        )
    level_digest = hashlib.sha256(release_manifest.read_bytes()).hexdigest()
    assert (
        level_digest
        == "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
    )
    return {
        "release": "20261203-electric-seams-v1",
        "level": 1,
        "seed": mounts.SEED,
        "level_release_manifest_sha256": level_digest,
        "rer_run_index_sha256": hashlib.sha256(
            (root / "manifest.json").read_bytes()
        ).hexdigest(),
        "archive_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "source_sha256": {
            f: hashlib.sha256((folder / f).read_bytes()).hexdigest()
            for f in ("chart.py", "light.py", "export_wiring.mjs")
        },
        "emitter": 0,
        "emitting_face": HOME,
        "source_clock": "one field comparison per commissioned clock tick",
        "electric_readings": readings,
        "oriented_nested_apertures": shells,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--ldc", type=Path, default=ruler.mounts.RER.parent / "large-defect-collider"
    )
    parser.add_argument(
        "--level-manifest",
        type=Path,
        default=Path(
            "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level1/manifest.json"
        ),
    )
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.ldc.resolve(), args.level_manifest)
    out = HERE / "readings.json"
    if args.write:
        out.write_text(json.dumps(result, indent=2) + "\n")
    elif json.loads(out.read_text()) != result:
        raise SystemExit("Optical area receipt differs")
    print(
        [
            (
                s["layer"],
                s["share_interval"],
                s.get("flat_round_trip_interval"),
                s.get("static_round_trip_interval"),
            )
            for s in result["oriented_nested_apertures"]
        ]
    )
