"""Recover optical weights in the presence of a pulse-sensitive material current."""

import argparse
from collections import deque
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import expm
import sympy as sp

from ...row_02.closed_field_work import measure as work
from ...row_28.optical_area import measure as survey

HERE = Path(__file__).resolve().parent
SHOTS = 2**17
SEED = 2026121106
DIVISIONS = 10**6
TRAIN = [0, 8, 11, 24]
TAIL = 0.01


def balanced_field(chart, incidence, seam):
    """Carry each reference third to the charged station along a shortest enrolled path."""
    graph = [[] for _ in range(chart.owners)]
    for j, (a, b) in enumerate(zip(chart.seam_a, chart.seam_b)):
        if j != seam:
            graph[int(a)].append((int(b), j))
            graph[int(b)].append((int(a), j))
    parent = {10: None}
    queue = deque([10])
    while queue:
        end = queue.popleft()
        for neighbor, edge in sorted(graph[end]):
            if neighbor not in parent:
                parent[neighbor] = (end, edge)
                queue.append(neighbor)
    E = np.zeros(chart.S, dtype=int)
    for owner in (75, 76, 77):
        while owner != 10:
            end, edge = parent[owner]
            E[edge] += int(incidence[owner, edge])
            owner = end
    expected = np.zeros(chart.owners, dtype=int)
    expected[[75, 76, 77]] = 1
    expected[10] = -3
    np.testing.assert_array_equal(incidence @ E, expected)
    assert E[seam] == 0
    return E


def exchange_probability(field, jump):
    """Use the local dressed swap and the commissioned electric dwell in contact units."""
    detuning = ((field + jump) ** 2 - field**2) / 18
    frequency = math.hypot(1, detuning)
    p = (math.sin(math.pi * frequency / 2) / frequency) ** 2
    ham = np.array([[0, -0.5], [-0.5, detuning]])
    assert abs(p - abs(expm(-1j * math.pi * ham)[1, 0]) ** 2) < 1e-13
    return p


def after(step, E):
    result = E.astype(float).copy()
    step.step(result, np.zeros(step.C.shape[1]))
    return np.rint(result * DIVISIONS).astype(np.int64)


def geometry(ldc, mount):
    sys.path.insert(0, str(ldc / "science/sphere_light"))
    from chart import build
    from light import Stepper

    wiring, event = work.source(mount)
    chart = build(wiring)
    C = chart.C.toarray().astype(int)
    D = np.zeros((chart.owners, chart.S), int)
    D[chart.seam_a, np.arange(chart.S)] = 1
    D[chart.seam_b, np.arange(chart.S)] = -1
    assert not np.any(D @ C)
    seam = int(np.flatnonzero((chart.seam_a == 10) & (chart.seam_b == 13)).item())
    face = int(np.flatnonzero(C[seam])[-1])
    remote = next(
        j
        for j in np.flatnonzero(C[:, face])
        if not {int(chart.seam_a[j]), int(chart.seam_b[j])} & {10, 13}
    )
    return chart, C, D, seam, face, int(remote), event, Stepper


def assay(chart, C, D, seam, face, remote, step, source, inverse, rows):
    jump = 3 if source == 10 else -3
    E = balanced_field(chart, D, seam)
    if source == 13:
        E[seam] += 3
    kick = np.zeros(chart.S, int)
    kick[seam] = jump
    parked = after(step, E)
    kernel = after(step, E + kick) - parked
    signs = np.sign(D[10]).astype(int)
    assert np.count_nonzero(signs) == 3
    rng = np.random.default_rng(SEED + source)
    # Zero, each single loop, then a prechosen reversed and double-strength launch.
    probes = [np.zeros(chart.S, int), *C.T, -C[:, face], 2 * C[:, face]]
    raw, observed, custody, held_counts, contacts, totals = [], [], [], [], [], []
    for loop in probes:
        p = exchange_probability(int(E[seam] + loop[seam]), jump)
        n, held = rng.binomial(SHOTS, p, size=2)
        stopped = after(step, E + loop)
        crossed = after(step, E + loop + kick)
        total = (SHOTS - n) * stopped + n * crossed
        # Both signed endpoint readings of each seam carry the same information.
        # The three outward counters at 10 determine the transported stock count.
        inferred = round(
            float(signs @ total - SHOTS * DIVISIONS * (D[10] @ E)) / (DIVISIONS * jump)
        )
        assert inferred == n
        y = total / (SHOTS * DIVISIONS) - parked / DIVISIONS - loop
        totals.append(total)
        raw.append(y)
        observed.append(y - inferred / SHOTS * kernel / DIVISIONS)
        custody.append(inferred)
        held_counts.append(int(held))
        contacts.append(total[signs.nonzero()].tolist())

    fitted = np.array(observed)[[f + 1 for f in TRAIN]].T.ravel()[rows]
    weights = inverse @ fitted
    # Each individual field value is rounded within half a division. Subtracting
    # parked and calibration records costs at most two divisions in total.
    weight_error = (37 / 6) * 2 / DIVISIONS + 1e-12
    check = [f for f in range(chart.F) if f not in TRAIN]
    check_design = survey.design(C, check)
    corrections = np.array(observed)[[j + 1 for j in check]].T.ravel()
    difference = np.abs(check_design @ weights - corrections)
    external = np.repeat(signs == 0, len(check))
    assert np.all(
        difference <= abs(check_design).sum(axis=1) * weight_error + 2 / DIVISIONS
    )
    # Held test on a receiver disjoint from the source. Infer its material
    # outcome fraction from this single optical counter; keep the three local
    # divergence reports and independent stock outcomes out of that inference.
    k = kernel[remote] / DIVISIONS
    assert abs(k) > 0.1
    forecast = []
    samples_per_arm = len(probes)
    # 4 banks (2 physical placements, optical and local material), 30 launches.
    # The injected area control reuses the same draws in its two paired branches.
    radius = math.sqrt(math.log(2 * 4 * samples_per_arm / TAIL) / (2 * SHOTS))
    for n in (len(probes) - 2, len(probes) - 1):
        loop = probes[n]
        row = -C[remote] * (C.T @ loop)
        inferred = float((raw[n][remote] - row @ weights) / k)
        err = (abs(row).sum() * weight_error + 2 / DIVISIONS) / abs(k)
        material = held_counts[n] / SHOTS
        assert abs(inferred - material) <= err + radius
        expected = exchange_probability(int(E[seam] + loop[seam]), jump)
        assert abs(inferred - expected) <= err + radius
        forecast.append(
            {
                "loop_multiplier": int(-1 if n == len(probes) - 2 else 2),
                "receiver_mean_minus_parked_and_launch": round(
                    float(raw[n][remote]), 9
                ),
                "receiver_inferred_probability": [
                    round(inferred - err - radius - 1e-9, 9),
                    round(inferred + err + radius + 1e-9, 9),
                ],
                "prospective_independent_count_fraction": [
                    math.floor((inferred - err - 2 * radius) * 1e9) / 1e9,
                    math.ceil((inferred + err + 2 * radius) * 1e9) / 1e9,
                ],
                "stock_outcomes_in_independent_bank": held_counts[n],
            }
        )
    f = face + 1
    uncancelled = raw[f] - raw[0]
    divergence = float(D[10] @ uncancelled)
    # For every face-weight vector, any purely closed-loop correction has zero
    # divergence. Test this on the raw tagged-minus-blank signal at the source.
    assert abs(divergence - jump * (custody[f] - custody[0]) / SHOTS) < 3 / DIVISIONS
    assert abs(divergence) > 0.1
    return (
        {
            "source_owner": source,
            "field_thirds_at_source_seam": int(E[seam]),
            "parked_counter_divisions": parked.tolist(),
            "forced_minus_parked_counter_divisions": kernel.tolist(),
            "calibration_transfer_signed_thirds_at_remote": round(k, 8),
            "cutsummed_transport_counts_blank_faces_reverse_double": custody,
            "three_incident_edges_at_10": np.flatnonzero(signs).tolist(),
            "outward_orientation_at_10": signs[signs != 0].tolist(),
            "incident_counter_totals_blank_faces_reverse_double": contacts,
            "initial_source_counter_thirds": E.tolist(),
            "initial_squared_field_over_two": int(E @ E) / 2,
            "training_counter_totals_at_frozen_indices": np.array(totals)[
                [j + 1 for j in TRAIN]
            ]
            .T.ravel()[rows]
            .tolist(),
            "held_faces": check,
            "held_counters_by_face_then_seam": np.array(totals)[
                [j + 1 for j in check]
            ].tolist(),
            "training_corrected_readings_at_frozen_indices": fitted.round(12).tolist(),
            "optical_weights_h2_over_area": weights.round(12).tolist(),
            "weight_error_upper": math.ceil(weight_error * 1e11) / 1e11,
            "single_loop_blank_subtracted_divergence_at_10": round(divergence, 9),
            "retained_scalar_count": len(difference),
            "held_scalar_count_outside_material_cut": int(external.sum()),
            "max_held_abs_residual": round(float(difference.max()), 10),
            "two_remote_forecasts": forecast,
        },
        weights,
        weight_error,
    )


def run(ldc, mount):
    chart, C, D, seam, face, remote, event, constructor = geometry(ldc, mount)
    original = json.loads((survey.HERE / "readings.json").read_text())
    rows = original["electric_readings"]["training_scalar_indices"]
    mat = sp.Matrix(survey.design(C, TRAIN)[rows].astype(int))
    inv = mat.inv()
    assert mat.det() == 44789760 and max(
        sum(abs(x) for x in inv.row(i)) for i in range(chart.F)
    ) == sp.Rational(37, 6)
    inverse = np.asarray(inv, float)
    records = []
    estimates = []
    for source, planted in ((10, False), (13, False), (10, True)):
        step = constructor(chart)
        if planted:
            step.area = step.area.copy()
            step.area[face] *= 1.25
            step.gain = step.h / step.area
        data, weights, err = assay(
            chart, C, D, seam, face, remote, step, source, inverse, rows
        )
        assert np.max(np.abs(weights - step.h**2 / step.area)) <= err
        data["area_gain_control"] = planted
        records.append(data)
        estimates.append(weights)
    first, second, control = estimates
    assert np.max(abs(first - second)) <= 2 * err
    assert control[face] + err < first[face] - err
    # A_i = h²/w_i. Compare at common h; no SI scale or spatial depth is used.
    rmin = (first - err) / (second + err)
    rmax = (first + err) / (second - err)
    change = max(np.max(1 - rmin), np.max(rmax - 1))
    source_energy_change = (
        records[1]["initial_squared_field_over_two"]
        - records[0]["initial_squared_field_over_two"]
    )
    assert source_energy_change == 4.5
    interval = [
        (first[face] - err) / (control[face] + err),
        (first[face] + err) / (control[face] - err),
    ]
    assert interval[0] <= 1.25 <= interval[1]
    return {
        "release": event["release"],
        "level": 1,
        "level_manifest_sha256": event["manifest_sha256"],
        "archive_sha256": event["archive_sha256"],
        "owners_and_birth": event["birth"],
        "source_seam": seam,
        "changed_face_in_control": face,
        "held_receiver_seam_and_endpoints": [
            remote,
            int(chart.seam_a[remote]),
            int(chart.seam_b[remote]),
        ],
        "shots_per_bank": SHOTS,
        "rng_seed_plus_source_owner": SEED,
        "training_faces": TRAIN,
        "training_seam_by_launch_flat_indices": rows,
        "initial_field_change_in_E_squared_over_two": source_energy_change,
        "same_chart_max_abs_fractional_area_difference_upper": math.ceil(change * 1e8)
        / 1e8,
        "planted_area_ratio_interval": [
            math.floor(interval[0] * 1e7) / 1e7,
            math.ceil(interval[1] * 1e7) / 1e7,
        ],
        "records": records,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--ldc",
        type=Path,
        default=survey.ruler.mounts.RER.parent / "large-defect-collider",
    )
    parser.add_argument("--archive", type=Path, default=work.MOUNT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    readings = run(args.ldc.resolve(), args.archive)
    dest = HERE / "readings.json"
    if args.write:
        dest.write_text(json.dumps(readings, indent=2) + "\n")
    elif readings != json.loads(dest.read_text()):
        raise SystemExit("Charge and optical survey records differ")
    print(
        readings["same_chart_max_abs_fractional_area_difference_upper"],
        readings["planted_area_ratio_interval"],
    )
