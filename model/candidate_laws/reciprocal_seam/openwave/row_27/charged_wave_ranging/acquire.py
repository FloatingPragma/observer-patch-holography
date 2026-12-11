"""Time a signed two-symbol field call and its locally triggered reply on charged copies."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

import numpy as np

from ...row_26.charged_area_survey import measure as survey
from ...row_28.optical_area import measure as optical_area

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "wave-records.json"
UNIT = survey.DIVISIONS
APPOINTMENTS = 24
WINDOW = 3
MARGIN = 2  # one rounded difference versus one rounded calibration difference
HOSTS = ((0, 3, 1), (33, 74, 16))  # host, outward peer, commissioned launch face
PIN = {
    "chart.py": "e7618db6212496e389b8352f61e2d0efadc8f529148687348c99cf1047787b7f",
    "light.py": "83de7597c8430b83ea5b318255454fcf602e94d2fa5b7fe1d8b3213a2d7644df",
}


def outward_readers(chart):
    indices = []
    for host, peer, face in HOSTS:
        j = int(np.flatnonzero((chart.seam_a == host) & (chart.seam_b == peer)).item())
        assert chart.C[j, face] != 0
        indices.append(j)
    return indices


def counter(E, seam):
    return np.rint(UNIT * E[seam]).astype(np.int64)


def drive(E, loop, age, polarity):
    """Commission a closed circulation and the opposite circulation one update later."""
    if age in (0, 1):
        E += (1 if age == 0 else -1) * polarity * loop


def emit(E, loop, seam, age, polarity, t, records):
    """Keep the radiator's own before/after port reading for each signed write."""
    if age in (0, 1):
        before = int(counter(E[:, 0], seam))
        drive(E, loop[:, None], age, polarity)
        records.append([t, before, int(counter(E[:, 0], seam))])


def calibrate(step, C, seam, i):
    """A separate pilot on quiet material fixes the receiver's three-symbol signature."""
    E = np.zeros(C.shape[0])
    b = np.zeros(C.shape[1])
    trace = [0]
    for age in range(APPOINTMENTS):
        drive(E, C[:, HOSTS[i][2]], age, 1)
        step.step(E, b)
        trace.append(int(counter(E, seam[1 - i])))
    offset = next(t for t, value in enumerate(trace) if abs(value) >= 10)
    signature = trace[offset : offset + WINDOW]
    assert len(signature) == WINDOW and max(map(abs, signature)) > 10 * MARGIN
    return {"quiet_pilot": trace, "signature": signature}


def recognizes(samples, signature, sign):
    if len(samples) < len(signature):
        return False
    return all(
        abs(measured - sign * reference) <= MARGIN
        for measured, reference in zip(samples[-len(signature) :], signature)
    )


def trial(step, C, seam, start, cal, i, wait, polarity, delayed, reply_enabled):
    """Copies 0, 1, 2 carry silence, call only, and the same call with an authorized reply."""
    home, target = i, 1 - i
    E = np.repeat(start[:, None], 3, axis=1).astype(float)
    b = np.zeros((C.shape[1], 3))
    samples = [[], []]
    target_pairs, home_pairs = [], []
    emission = {"call": [], "reply": []}
    heard = reply = returned = None
    for t in range(APPOINTMENTS + 1):
        target_read = counter(E, seam[target])[:2]
        home_read = counter(E, seam[home])[1:]
        target_pairs.append(target_read.tolist())
        home_pairs.append(home_read.tolist())
        samples[0].append(int(target_read[1] - target_read[0]))
        samples[1].append(int(home_read[1] - home_read[0]))
        if heard is None and recognizes(samples[0], cal[home]["signature"], polarity):
            heard = t
        if heard is not None and t == heard + wait and reply_enabled:
            reply = t
        if reply is not None and returned is None:
            if recognizes(samples[1], cal[target]["signature"], -polarity):
                returned = t
        if t == APPOINTMENTS:
            break
        emit(E[:, 1:], C[:, HOSTS[home][2]], seam[home], t, polarity, t, emission["call"])
        if reply is not None:
            emit(E[:, 2:], C[:, HOSTS[target][2]], seam[target], t - reply,
                 -polarity, t, emission["reply"])
            # Symbol one has propagated. Symbol two is deposited on time at
            # the radiator. Withhold this next propagation on all three copies.
            if delayed and t == reply + 1:
                continue
        step.step(E, b)
    return [0, heard, reply, returned], target_pairs, home_pairs, emission


def registered_cases(tag, crossed):
    """Orientation, wait, polarity, delayed step, reply permission and field law."""
    for direction, waits in (("forward", (0, 3, 1)), ("reverse", (0, 2))):
        for wait in waits:
            yield direction, wait, 1, False, True, "native"
        if tag and direction == "reverse":
            for wait in waits:
                yield direction, wait, 1, True, True, "native"
        if tag and not crossed:
            yield direction, 0, -1, False, True, "native"
            yield direction, 0, 1, False, False, "native"
            yield direction, 0, 1, False, True, "unit_area"


def pinned_geometry(ldc, archive):
    """Load the registered sphere using the two field modules named in the receipt."""
    ldc = ldc.resolve()
    for name, digest in PIN.items():
        path = ldc / "science/sphere_light" / name
        if sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest() != digest:
            raise ValueError(f"Unrecognized Collider {name}")
        cached = sys.modules.get(path.stem)
        if cached is not None and Path(getattr(cached, "__file__", "") or "").resolve() != path:
            raise ValueError(f"Another {name} is loaded; replay the pinned checkout in a fresh process")
    return survey.geometry(ldc, archive)


def run(ldc, archive):
    chart, C, D, s, face, _, event, stepper = pinned_geometry(ldc, archive)
    seam = outward_readers(chart)
    standard = stepper(chart)
    changed = stepper(chart, area_rule="unit")
    cal = [calibrate(standard, C, seam, i) for i in (0, 1)]
    source_record = json.loads((survey.HERE / "readings.json").read_bytes())
    assert (source_record["source_seam"], source_record["changed_face_in_control"]) == (s, face)
    assert event["archive_sha256"] == source_record["archive_sha256"]
    assert event["manifest_sha256"] == source_record["level_manifest_sha256"]
    fore, preparations, trials, custody = [], [], [], []

    def trace_number(values):
        if values not in fore:
            fore.append(values)
        return fore.index(values)

    for source in (10, 13):
        jump = 3 if source == 10 else -3
        base = survey.balanced_field(chart, D, s)
        if source == 13:
            base[s] += 3
        earlier = next(r for r in source_record["records"]
                       if r["source_owner"] == source and not r["area_gain_control"])
        np.testing.assert_array_equal(base, earlier["initial_source_counter_thirds"])
        for tag in (0, 1):
            before = base + tag * C[:, face]
            p = survey.exchange_probability(int(before[s]), jump)
            assert 0 < p < 1
            custody.append({
                "source": source, "source_tag": tag, "shots": source_record["shots_per_bank"],
                "source_survey_crossed_count":
                    earlier["cutsummed_transport_counts_blank_faces_reverse_double"][face + 1 if tag else 0],
            })
            for crossed in (False, True):
                initial = before.copy()
                initial[s] += crossed * jump
                ports = np.flatnonzero(D[10])
                preparations.append({
                    "source": source, "source_tag": tag, "crossed": crossed,
                    "probability": round(p if crossed else 1 - p, 12),
                    "outward_at_10_before": (before[ports] * D[10, ports]).tolist(),
                    "outward_at_10_after": (initial[ports] * D[10, ports]).tolist(),
                })
                for direction, wait, sign, delayed, enabled, law in registered_cases(tag, crossed):
                    events, outward, inward, emission = trial(
                        changed if law == "unit_area" else standard, C, seam, initial, cal,
                        int(direction == "reverse"), wait, sign, delayed, enabled,
                    )
                    trials.append({
                        "source": source, "source_tag": tag, "crossed": crossed,
                        "orientation": direction, "wait": wait,
                        "polarity": sign, "delayed": delayed, "reply_enabled": enabled,
                        "law": law, "events": events, "emission_local_counters": emission,
                        "target_trace": trace_number(outward), "home_trace": trace_number(inward),
                    })
    return {
        "release": event["release"], "level": 1, "birth": event["birth"],
        "level_manifest_sha256": event["manifest_sha256"], "archive_sha256": event["archive_sha256"],
        "collider_lf_sha256": PIN, "source_seam": s, "source_face": face,
        "hosts": [{"owner": h, "outward_peer": peer, "face": f, "seam": j,
                   "unit_loop_outward_thirds": int(C[j, f])}
                  for (h, peer, f), j in zip(HOSTS, seam)],
        "counter_divisions_per_third": UNIT, "signature_tolerance_divisions": MARGIN,
        "appointments_after_emission": APPOINTMENTS, "directional_calibrations": cal,
        "source_survey_custody": custody,
        "source_preparations": preparations, "trials": trials, "paired_counter_traces": fore,
    }


def verify(records):
    """Reconstruct every mark from paired counters; test the rest of the signed waveform."""
    fields = ("source", "source_tag", "crossed", "orientation", "wait", "polarity",
              "delayed", "reply_enabled", "law")
    booked = {(source, tag, crossed, *case)
              for source in (10, 13) for tag in (0, 1) for crossed in (False, True)
              for case in registered_cases(tag, crossed)}
    delivered = [tuple(row[key] for key in fields) for row in records["trials"]]
    if len(delivered) != len(booked) or set(delivered) != booked:
        raise ValueError("The ranging receipt must contain each registered trial exactly once")
    cal = records["directional_calibrations"]
    optical = json.loads((optical_area.HERE / "readings.json").read_bytes())
    verify_preparations(records, optical)
    verify_quiet_pilots(records, optical["electric_readings"])
    traces = np.array(records["paired_counter_traces"])
    normal, paused = {}, {}
    for row in records["trials"]:
        i = int(row["orientation"] == "reverse")
        sign = row["polarity"]
        outward, inward = (
            np.diff(traces[row[key]], axis=1).ravel() for key in ("target_trace", "home_trace")
        )
        heard, returned = (
            next((t for t in range(len(values))
                  if recognizes(values[: t + 1], cal[side]["signature"], s)), None)
            for values, side, s in ((outward, i, sign), (inward, 1 - i, -sign))
        )
        reply = heard + row["wait"] if heard is not None and row["reply_enabled"] else None
        assert row["events"] == [0, heard, reply, returned]
        # The two home copies receive identical inputs until the first reply write.
        if np.any(inward[:reply]) or (reply is None and returned is not None):
            raise ValueError("Home copies disagree before a reply was written")
        for label, t0, side, s in (("call", 0, i, sign), ("reply", reply, 1 - i, -sign)):
            writes = row["emission_local_counters"][label]
            weight = s * records["hosts"][side]["unit_loop_outward_thirds"] * UNIT
            assert [(t, after - before) for t, before, after in writes] == (
                [] if t0 is None else [(t0, weight), (t0 + 1, -weight)]
            )
        expected_out = sign * np.array(cal[i]["quiet_pilot"])
        if row["law"] == "unit_area":
            assert max(abs(outward - expected_out)) > 100 * MARGIN
            assert heard is None
            continue
        if row["delayed"]:
            expected_out = np.insert(expected_out, reply + 2, expected_out[reply + 1])[:-1]
        assert max(abs(outward - expected_out)) <= MARGIN
        assert heard is not None
        expected_in = np.zeros(len(inward), dtype=np.int64)
        if row["reply_enabled"]:
            assert returned is not None
            expected_in[reply:] = -sign * np.array(cal[1 - i]["quiet_pilot"][: len(inward) - reply])
            if row["delayed"]:
                expected_in = np.insert(expected_in, reply + 2, expected_in[reply + 1])[:-1]
        else:
            assert returned is None
        assert max(abs(inward - expected_in)) <= MARGIN
        key = (row["source"], row["source_tag"], row["crossed"], i, row["wait"])
        if sign == 1 and row["reply_enabled"]:
            (paused if row["delayed"] else normal)[key] = row
    for key, delayed in paused.items():
        ordinary = normal[key]
        assert ordinary["emission_local_counters"] == delayed["emission_local_counters"]
        assert ordinary["events"][:3] == delayed["events"][:3]
        assert ordinary["events"][3] + 1 == delayed["events"][3]


def verify_preparations(records, optical):
    """Bind the source tags, measured transfers and port calibrations to the surveys."""
    earlier = json.loads((survey.HERE / "readings.json").read_bytes())
    source_seam, face = earlier["source_seam"], earlier["changed_face_in_control"]
    for key in ("release", "level", "archive_sha256"):
        assert records[key] == earlier[key] == optical[key]
    assert records["level_manifest_sha256"] == earlier["level_manifest_sha256"] == optical["level_release_manifest_sha256"]
    assert records["birth"] == earlier["owners_and_birth"]
    assert (records["source_seam"], records["source_face"]) == (source_seam, face)
    assert records["collider_lf_sha256"] == PIN
    assert (records["counter_divisions_per_third"], records["signature_tolerance_divisions"],
            records["appointments_after_emission"]) == (UNIT, MARGIN, APPOINTMENTS)
    assert [(h["owner"], h["outward_peer"], h["face"]) for h in records["hosts"]] == list(HOSTS)
    loop = dict(optical["electric_readings"]["signed_loops_by_face"][face])
    expected_preparations, expected_counts = [], []
    for arm in earlier["records"]:
        if arm["area_gain_control"]:
            continue
        owner = arm["source_owner"]
        jump = 3 if owner == 10 else -3
        base = arm["initial_source_counter_thirds"]
        ports = arm["three_incident_edges_at_10"]
        signs = arm["outward_orientation_at_10"]
        for tag in (0, 1):
            crossed_count = arm["cutsummed_transport_counts_blank_faces_reverse_double"][face + 1 if tag else 0]
            expected_counts.append((owner, tag, earlier["shots_per_bank"], crossed_count))
            p = survey.exchange_probability(base[source_seam] + tag * loop[source_seam], jump)
            before = [(base[j] + tag * loop.get(j, 0)) * sign for j, sign in zip(ports, signs, strict=True)]
            crossing_port = ports.index(source_seam)
            for crossed in (False, True):
                after = before.copy()
                if crossed:
                    after[crossing_port] += signs[crossing_port] * jump
                expected_preparations.append((owner, tag, crossed, round(p if crossed else 1 - p, 12), before, after))
    assert sorted(expected_counts) == sorted(
        (r["source"], r["source_tag"], r["shots"], r["source_survey_crossed_count"])
        for r in records["source_survey_custody"])
    assert sorted(expected_preparations) == sorted(
        (r["source"], r["source_tag"], r["crossed"], r["probability"], r["outward_at_10_before"], r["outward_at_10_after"])
        for r in records["source_preparations"])


def verify_quiet_pilots(records, earlier):
    """Predict both complete transfers from the independent one-step electric survey."""
    loops = earlier["signed_loops_by_face"]
    seams = earlier["seam_endpoints"]
    err = Fraction(str(earlier["absolute_weight_error_upper"]))
    weights = []
    # h = 1/3 and A = n/6 on this chart. Each electric interval admits
    # a unique corner count n. This inversion uses the chart's integer premise.
    for estimate in earlier["inverse_weights_in_h_squared_units"]:
        w = Fraction(str(estimate))
        low = math.ceil(Fraction(2, 3) / (w + err))
        high = math.floor(Fraction(2, 3) / (w - err))
        assert low == high and low > 0
        weights.append(Fraction(2, 3 * low))
    for i, host in enumerate(records["hosts"]):
        destination = records["hosts"][1 - i]
        assert seams[destination["seam"]] == [destination["owner"], destination["outward_peer"]]
        loop = dict(loops[host["face"]])
        assert loop[host["seam"]] == host["unit_loop_outward_thirds"]
        previous = [0] * len(seams)
        current = previous.copy()
        previous_drive = previous.copy()
        prediction = [0]
        for t in range(APPOINTMENTS):
            drive_sign = (1, -1)[t] if t < 2 else 0
            pulse = [drive_sign * loop.get(j, 0) for j in range(len(seams))]
            prepared = [x + u for x, u in zip(current, pulse)]
            # Eliminate every magnetic variable. With K = C diag(w) C^T,
            # E' = 2E - E_last + u - u_last - K(E+u).
            following = [y + x - last - old
                         for y, x, last, old in zip(prepared, current, previous, previous_drive)]
            for entries, weight in zip(loops, weights, strict=True):
                turn = weight * sum(sign * prepared[j] for j, sign in entries)
                for j, sign in entries:
                    following[j] -= sign * turn
            prediction.append(round(UNIT * following[destination["seam"]]))
            previous, current, previous_drive = current, following, pulse
        assert prediction == records["directional_calibrations"][i]["quiet_pilot"]
        first = next(t for t, value in enumerate(prediction) if abs(value) >= 10)
        assert prediction[first : first + WINDOW] == records["directional_calibrations"][i]["signature"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.ldc is None and args.archive is None and not args.write:
        records = json.loads(RECEIPT.read_bytes())
        verify(records)
        print(f"{len(records['trials'])} deposited ranging trials verified")
        return
    if args.ldc is None or args.archive is None:
        parser.error("Live acquisition requires both --ldc and --archive")
    records = run(args.ldc.resolve(), args.archive.resolve())
    verify(records)
    if args.write:
        # Each line contains a complete trial, preparation, or pair of detector series.
        pieces = []
        for key, value in records.items():
            if key in ("trials", "source_preparations", "paired_counter_traces"):
                body = "[\n    " + ",\n    ".join(map(json.dumps, value)) + "\n  ]"
            else:
                body = json.dumps(value)
            pieces.append(f"  {json.dumps(key)}: {body}")
        RECEIPT.write_text("{\n" + ",\n".join(pieces) + "\n}\n", encoding="utf-8")
    else:
        assert json.loads(RECEIPT.read_bytes()) == records
    print(f"{len(records['trials'])} charged ranging trials verified")


if __name__ == "__main__":
    main()
