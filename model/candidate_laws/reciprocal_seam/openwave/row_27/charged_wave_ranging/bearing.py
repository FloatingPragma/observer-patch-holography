"""Two local electric ports at observer 33 resolve a clocked return against two beacons."""

import argparse
from hashlib import sha256
import json
from math import asin, atan2, ceil, degrees, floor, hypot, sqrt
from pathlib import Path

import numpy as np

from . import acquire as wave


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "bearings.json"


def direction(columns, reading):
    """Enclose the two coefficients and their angle, including calibration rounding."""
    matrix = np.asarray(columns, dtype=float).T
    if np.linalg.det(matrix) == 0:
        raise ValueError("Both beacons give the same local direction")
    inverse = np.linalg.inv(matrix)
    norm = np.linalg.norm(inverse, ord=np.inf)
    if 2 * norm >= 1:
        raise ValueError("Two distinguishable beacon readings are required")
    xy = inverse @ reading
    # Each difference of rounded counters costs one division per entry.
    # (A+dA)(x+dx)=y+dy, with ||dA||_inf <=2 and ||dy||_inf <=1.
    radius = norm * (1 + 2 * max(abs(xy))) / (1 - 2 * norm) + 1e-12
    angle = degrees(atan2(xy[1], xy[0]))
    magnitude = hypot(*xy)
    if magnitude <= sqrt(2) * radius:
        raise ValueError("The calibrated counts admit an undefined bearing")
    spread = sqrt(2) * radius / magnitude
    half_angle = degrees(asin(spread))

    def outward(center, error):
        return [floor((center - error) * 1e6) / 1e6, ceil((center + error) * 1e6) / 1e6]

    return {
        "beacon_coefficients": [outward(x, radius) for x in xy],
        "instrument_degrees": outward(angle, half_angle),
    }


def local_pair(E, seams, signs):
    return (np.rint(wave.UNIT * E[seams]).astype(np.int64) * signs[:, None]).tolist()


def quiet(step, C, seams, signs, amplitudes, age):
    E = np.zeros((C.shape[0], 2))
    b = np.zeros((C.shape[1], 2))
    launch = C[:, [0, 2]] @ np.array(amplitudes)
    for t in range(age):
        wave.drive(E[:, 1], launch, t, 1)
        step.step(E, b)
    return local_pair(E, seams, signs)


def paired_at_mark(step, C, seams, signs, initial, row, primary_trace):
    """Repeat the marked trial and reread the saved primary-port pair at every visit."""
    reverse = row["orientation"] == "reverse"
    arrival = row["events"][3 if reverse else 1]
    reply = row["events"][2]
    left = 1 if reverse else 0
    home_face, away_face = (16, 1) if reverse else (1, 16)
    E = np.repeat(initial[:, None], 3, axis=1).astype(float)
    b = np.zeros((C.shape[1], 3))
    pair = None
    for t in range(len(primary_trace)):
        reports = local_pair(E[:, left:left + 2], seams, signs)
        if reports[0] != primary_trace[t]:
            raise ValueError("The second pickup belongs to a different optical trial")
        if arrival == t:
            pair = reports
        wave.drive(E[:, 1:], C[:, home_face, None], t, row["polarity"])
        if reply is not None:
            wave.drive(E[:, 2], C[:, away_face], t - reply, -row["polarity"])
            if row["delayed"] and t == reply + 1:
                continue
        step.step(E, b)
    return pair


def differences(pairs):
    return [marked - blank for blank, marked in pairs]


def determinant_interval(first, second):
    """Signed area of two port responses, each measured to one counter division."""
    a, b = first
    c, d = second
    determinant = a*d - b*c
    # Four linear terms and the two products of rounding errors.
    error = abs(a) + abs(b) + abs(c) + abs(d) + 2
    return [determinant - error, determinant + error]


def acquire(ldc, archive):
    records = json.loads(wave.RECEIPT.read_bytes())
    wave.verify(records)
    chart, C, D, seam, face, _, event, stepper = wave.pinned_geometry(ldc, archive)
    assert event["manifest_sha256"] == records["level_manifest_sha256"]
    assert event["archive_sha256"] == records["archive_sha256"]
    optical = wave.outward_readers(chart)
    extra = int(np.flatnonzero((chart.seam_a == 13) & (chart.seam_b == 33)).item())
    seams = [optical[1], extra]
    signs = D[33, seams]
    assert signs.tolist() == [1, -1]
    # At detector 0, on every closed launch and every subsequent curl update,
    # the isolated tree edge has zero response and the other ports are opposite.
    at_zero = C[np.flatnonzero(D[0])]
    assert not np.any(at_zero[0]) and np.array_equal(at_zero[1], -at_zero[2])
    assert np.any(C[np.flatnonzero(D[0]), 0]) and np.any(C[np.flatnonzero(D[18]), 2])
    native = stepper(chart)
    altered = stepper(chart, area_rule="unit")
    relative_age = next(r["events"][1] for r in records["trials"] if r["orientation"] == "forward")
    references = {label: quiet(native, C, seams, signs, xy, relative_age) for label, xy in (
        ("owner_0_face_0", [1, 0]), ("owner_18_face_2", [0, 1]), ("held_mixture", [2, -1])
    )}
    arms = []
    for n, row in enumerate(records["trials"]):
        if row["source_tag"] != 1:
            continue
        source = row["source"]
        initial = wave.survey.balanced_field(chart, D, seam) + C[:, face]
        initial[seam] += 3 * int(source == 13)
        initial[seam] += int(row["crossed"]) * (3 if source == 10 else -3)
        reverse = row["orientation"] == "reverse"
        trace = records["paired_counter_traces"][row["home_trace" if reverse else "target_trace"]]
        step = native if row["law"] == "native" else altered
        pair = paired_at_mark(step, C, seams, signs, initial, row, trace)
        arms.append({"wave_trial": n, "local_counter_pairs": pair})
        # The changed law gives no mark with the native signature. Commission
        # a pilot on that separate law and ask whether its own return is rotated.
        if reverse and row["law"] == "unit_area" and source == 13:
            cal = [wave.calibrate(altered, C, optical, i) for i in (0, 1)]
            events, _, replies, _ = wave.trial(altered, C, optical, initial, cal, 1, 0, 1, False, True)
            changed_pair = paired_at_mark(altered, C, seams, signs, initial, dict(row, events=events), replies)
            changed = {
                "wave_trial": n, "events_on_recommissioned_receiver": events,
                "receiver_calibration": cal[0]["signature"],
                "primary_return_counter_pairs": replies, "local_counter_pairs": changed_pair,
            }
    encoded = json.dumps(records, separators=(",", ":"), sort_keys=True).encode()
    return {
        "level_manifest_sha256": event["manifest_sha256"], "archive_sha256": event["archive_sha256"],
        "wave_canonical_json_sha256": sha256(encoded).hexdigest(),
        "receiver": 33, "outward_peers": [74, 13], "beacon_comparison_age": relative_age,
        "receiver_0_closed_launch_rank": int(np.linalg.matrix_rank(at_zero)),
        "beacon_counter_pairs": references, "marked_trials": arms,
        "recommissioned_unit_area_control": changed,
    }


def analyze(data, waves, clocks):
    encoded = json.dumps(waves, separators=(",", ":"), sort_keys=True).encode()
    digest = sha256(encoded).hexdigest()
    if digest != data["wave_canonical_json_sha256"] or digest != clocks["inputs"]["optical_records_canonical_json_sha256"]:
        raise ValueError("The orientations and material clocks refer to different marks")
    if data["level_manifest_sha256"] != waves["level_manifest_sha256"] or data["archive_sha256"] != waves["archive_sha256"]:
        raise ValueError("The native sphere does not match the optical calibration")
    emitter, receiver = waves["hosts"]
    # The second port looks back toward the alternate charged stock at 13.
    chart = json.loads((wave.optical_area.HERE / "readings.json").read_bytes())["electric_readings"]
    endpoints = chart["seam_endpoints"]
    second_peer = endpoints[waves["source_seam"]][1]
    emitter_seams = [e for e, ends in enumerate(endpoints) if emitter["owner"] in ends]
    at_emitter = [[dict(loop).get(e, 0) for e in emitter_seams] for loop in chart["signed_loops_by_face"]]
    calibration_ages = {r["events"][1] - r["events"][0] for r in waves["trials"]
                        if r["orientation"] == "forward" and r["law"] == "native"}
    if (data["receiver"] != receiver["owner"] or data["outward_peers"] != [receiver["outward_peer"], second_peer]
        or sorted([receiver["owner"], second_peer]) not in endpoints
        or data["receiver_0_closed_launch_rank"] != np.linalg.matrix_rank(at_emitter)
        or {data["beacon_comparison_age"]} != calibration_ages):
        raise ValueError("The bearing receipt has a different receiver, aperture or recognition age")
    eligible = [n for n, r in enumerate(waves["trials"]) if r["source_tag"] == 1]
    if [r["wave_trial"] for r in data["marked_trials"]] != eligible:
        raise ValueError("Every eligible signed wave trial must be retained")
    references = data["beacon_counter_pairs"]
    cols = [differences(references[k]) for k in ("owner_0_face_0", "owner_18_face_2")]
    determinant = cols[0][0] * cols[1][1] - cols[1][0] * cols[0][1]
    mixture = direction(cols, differences(references["held_mixture"]))
    for (lo, hi), value in zip(mixture["beacon_coefficients"], (2, -1), strict=True):
        assert lo <= value <= hi
    arms = [(waves["trials"][r["wave_trial"]], r["local_counter_pairs"]) for r in data["marked_trials"]]
    ref = next(p for r, p in arms if r["source"] == 10 and not r["crossed"]
               and r["orientation"] == "forward" and r["wait"] == 0
               and not r["delayed"] and r["reply_enabled"] and r["law"] == "native" and r["polarity"] == 1)
    forecast = differences(ref)
    max_error, present, absent = 0, 0, 0
    source_13_return = {}
    native_events = []
    for row, reading in arms:
        reverse = row["orientation"] == "reverse"
        mark = row["events"][3 if reverse else 1]
        if mark is None:
            assert reading is None
            absent += 1
            continue
        assert reading is not None
        trace = waves["paired_counter_traces"][row["home_trace" if reverse else "target_trace"]]
        assert reading[0] == trace[mark]
        sign = row["polarity"] * (-1 if reverse else 1)
        measured = differences(reading)
        discrepancy = max(abs(a - sign * p) for a, p in zip(measured, forecast, strict=True))
        # Two rounded counters in the reference and in this test interval.
        assert discrepancy <= 2
        max_error = max(max_error, discrepancy)
        present += 1
        if (reverse and row["source"] == 13 and row["law"] == "native" and row["reply_enabled"]
            and row["polarity"] == 1 and not row["delayed"] and row["wait"] == 0):
            crossed = row["crossed"]
            assert crossed not in source_13_return
            source_13_return[crossed] = measured
            native_events.append(row["events"])
    assert set(source_13_return) == {False, True}
    angles = [direction(cols, response)["instrument_degrees"] for response in source_13_return.values()]
    return_interval = [min(i[0] for i in angles), max(i[1] for i in angles)]
    changed = data["recommissioned_unit_area_control"]
    original = waves["trials"][changed["wave_trial"]]
    assert (original["law"], original["source"], original["orientation"], original["events"][3]) == (
        "unit_area", 13, "reverse", None
    )
    # The forward unit-area call from the other source placement records the
    # same emitter and primary pickup independently of this reverse echo.
    pilot_trial = next(r for r in waves["trials"]
                       if r["law"] == "unit_area" and r["orientation"] == "forward"
                       and r["source"] == 10 and r["source_tag"] == 1 and not r["crossed"])
    pilot = differences(waves["paired_counter_traces"][pilot_trial["target_trace"]])
    onset = next(t for t, value in enumerate(pilot) if abs(value) >= 10)
    signature = pilot[onset:onset + wave.WINDOW]
    if (len(changed["receiver_calibration"]) != wave.WINDOW
            or not wave.recognizes(changed["receiver_calibration"], signature, 1)):
        raise ValueError("The changed-law signature disagrees with the independent forward pilot")
    readings = differences(changed["primary_return_counter_pairs"])
    assert all(events == changed["events_on_recommissioned_receiver"] for events in native_events)
    reply = changed["events_on_recommissioned_receiver"][2]
    expected = [0] * reply + [-x for x in pilot[:len(pilot) - reply]]
    if len(readings) != len(expected) or any(abs(x - y) > wave.MARGIN for x, y in zip(readings, expected)):
        raise ValueError("The changed-law return disagrees with the independent forward pilot")
    changed_return = next((t for t in range(len(readings))
                           if wave.recognizes(readings[:t + 1], signature, -1)), None)
    assert changed_return == changed["events_on_recommissioned_receiver"][3]
    assert changed["local_counter_pairs"][0] == changed["primary_return_counter_pairs"][changed_return]
    altered_response = differences(changed["local_counter_pairs"])
    altered = direction(cols, altered_response)
    # A scalar change of source amplitude, including reversal of polarity,
    # preserves collinearity in the original two-port records at fixed phase.
    det_intervals = {
        "crossed" if crossed else "parked": determinant_interval(response, altered_response)
        for crossed, response in source_13_return.items()
    }
    assert all(lo > 0 or hi < 0 for lo, hi in det_intervals.values())
    a, b = altered["instrument_degrees"]
    assert a > return_interval[1] or b < return_interval[0]
    joined_clock = clocks["comparison"]["panels"]["source_13"]["reverse_trials"]["reverse_prompt"]
    return {
        "beacon_determinant_divisions_squared": determinant,
        "held_mixture": mixture, "reference_face_1_call_divisions": forecast,
        "predicted_opposite_return": direction(cols, [-p for p in forecast]),
        "max_test_error_divisions": max_error, "marked_readings_including_reference": present,
        "absent_readings": absent,
        "source_13_prompt_return_on_both_branches": {
            "instrument_degrees": return_interval, "observer_33_elapsed_phase": joined_clock["held_B_phase"],
        },
        "recommissioned_unit_area_return": altered,
        "native_vs_unit_area_determinant_intervals_in_squared_divisions": det_intervals,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if bool(args.ldc) != bool(args.archive) or (args.write and not args.ldc):
        parser.error("Use --ldc and --archive together to acquire fresh probes")
    deposited = json.loads(RECEIPT.read_bytes()) if not args.write else {}
    data = acquire(args.ldc.resolve(), args.archive.resolve()) if args.ldc else dict(deposited)
    waves = json.loads(wave.RECEIPT.read_bytes())
    wave.verify(waves)
    clocks = json.loads((HERE / "clocks.json").read_bytes())
    from .clock_reader import assess

    assert clocks["comparison"] == assess(clocks["clock_records"])
    data["comparison"] = analyze(data, waves, clocks)
    if args.write:
        RECEIPT.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    elif data != deposited:
        raise SystemExit("Local bearings differ from the deposited detector comparisons")


if __name__ == "__main__":
    main()
