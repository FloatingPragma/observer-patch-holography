"""Split the optical weights with a calibrated face pulse and an electric receiver.

Writing q = hb gives q' = q - diag(h²/A) CᵀE and E' = E + Cq'. For fixed
initial E,q, all electric inputs and readouts are identical under h -> s h,
A -> s² A, b -> b/s. Induction also covers clocks and feedback driven by the
same electric records. A fixed magnetic drive m adds h m to q and breaks this
equivalence. A source allowed to change its drive to m/s restores it.
"""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent
WAVE = HERE.parents[1]
SURVEY = WAVE / "row_26/charged_area_survey/readings.json"
CHART = WAVE / "row_28/optical_area/readings.json"
RECEIPT = HERE / "magnetic-readings.json"
SHOTS = 2**17
DIVISIONS = 10**6
SEED = 271301
FACE, SOURCE_SEAM, RECEIVER = 8, 18, 50
BOOKINGS = {"blank": (0, 0), "loop": (1, 0), "magnet": (0, 1), "reverse": (0, -1)}


def digest(path):
    return sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def acquire(ldc, archive):
    import numpy as np

    from ...row_26.charged_area_survey import measure as survey
    from .acquire import PIN, pinned_geometry

    optical = json.loads(CHART.read_text())
    assert all(optical["source_sha256"][name] == digest for name, digest in PIN.items())
    chart, C, D, seam, face, remote, event, Stepper = pinned_geometry(ldc, archive)
    assert (face, seam, remote) == (FACE, SOURCE_SEAM, RECEIVER)
    incident = np.flatnonzero(D[10])
    results = {}
    for name, owner, scale, gain in (
        ("source_10", 10, 1, 1),
        ("source_13", 13, 1, 1),
        ("source_13_rescaled_field", 13, 2, 1),
        ("source_13_changed_pickup", 13, 1, 1.25),
    ):
        step = Stepper(chart)
        # This changed field has exactly the same stability bound on h^2 C^T C/A.
        step.h *= scale
        step.area = step.area * scale**2
        step.bound /= scale**2
        step.gain = step.h / step.area
        start = survey.balanced_field(chart, D, seam)
        if owner == 13:
            start[seam] += 3
        jump = 3 if owner == 10 else -3
        rng = np.random.default_rng(SEED + owner)
        arms = {}
        history = sha256()
        for booking, (electric_mark, magnetic_mark) in BOOKINGS.items():
            initial = start + electric_mark * C[:, face]
            p = survey.exchange_probability(int(initial[seam]), jump)
            crossed = rng.binomial(SHOTS, p)
            total = np.zeros(len(incident) + 2, dtype=np.int64)
            # Read the face after the drive and before either material outcome evolves.
            prepared_face = np.zeros(chart.F)
            prepared_face[face] += magnetic_mark
            pickup_before = round(DIVISIONS * gain * prepared_face[face])
            for transported, count in ((False, SHOTS - crossed), (True, crossed)):
                E = initial.astype(float)
                E[seam] += jump * int(transported)
                b = prepared_face.copy()
                step.step(E, b)
                readings = [*E[incident], E[remote], gain * b[face]]
                total += count * np.rint(DIVISIONS * np.array(readings)).astype(np.int64)
                if magnetic_mark == 0:
                    for _ in range(32):
                        # Every electric seam, every appointment, on each material outcome.
                        history.update(np.rint(DIVISIONS * E).astype("<i8").tobytes())
                        step.step(E, b)
            arms[booking] = {
                "three_electric_counters_at_10": total[:-2].tolist(),
                "electric_counter_at_33_toward_74": int(total[-2]),
                "face_pickup_after": int(total[-1]),
                "face_pickup_before_divisions": pickup_before,
            }
        results[name] = {
            "owner": owner,
            "electric_history_sha256": history.hexdigest(),
            "arms": arms,
        }
    return {
        "release": event["release"],
        "level_1_manifest_sha256": event["manifest_sha256"],
        "archive_sha256": event["archive_sha256"],
        "charged_survey_lf_sha256": digest(SURVEY),
        "optical_chart_lf_sha256": digest(CHART),
        "shots": SHOTS,
        "divisions_per_unit": DIVISIONS,
        "face": FACE,
        "source_seam": SOURCE_SEAM,
        "receiver": [33, 74],
        "banks": results,
    }


def around(point, radius):
    return point - radius, point + radius


def quotient(numerator, denominator):
    assert min(numerator) > 0 and min(denominator) > 0
    return numerator[0] / denominator[1], numerator[1] / denominator[0]


def bounds(interval):
    """Outward decimal endpoints of an exact rational interval."""
    scale = 10**10
    return [math.floor(interval[0] * scale) / scale, math.ceil(interval[1] * scale) / scale]


def decode(bank, stock, loop, endpoints):
    """Read the actual transport on each bank and solve using only apparatus records."""
    owner = bank["owner"]
    jump = 3 if owner == 10 else -3
    cuts = stock["three_incident_edges_at_10"]
    signs = stock["outward_orientation_at_10"]
    source_field = stock["initial_source_counter_thirds"]
    start = sum(sign * source_field[edge] for edge, sign in zip(cuts, signs, strict=True))
    unit = F(1, DIVISIONS)
    counts = {}
    for key, arm in bank["arms"].items():
        cut = sum(sign * q for sign, q in zip(signs, arm["three_electric_counters_at_10"], strict=True))
        value = (cut * unit - SHOTS * start) / jump
        error = len(cuts) * SHOTS * unit / (2 * abs(jump))
        assert error < F(1, 2) and abs(value - round(value)) <= error
        counts[key] = round(value)
        assert 0 <= counts[key] <= SHOTS
    arms = bank["arms"]

    def delta(key, instrument):
        return (arms[key][instrument] - arms["blank"][instrument]) * unit / SHOTS

    def transfer(key):
        return F(counts[key] - counts["blank"], SHOTS)

    # This kernel is the separate forced-minus-parked calibration at 33--74.
    # The source records and the pulse-minus-blank each cost at most one division.
    kernel = stock["forced_minus_parked_counter_divisions"][RECEIVER] * unit
    assert endpoints[SOURCE_SEAM] == [10, 13] and endpoints[RECEIVER] == [33, 74]
    h = {}
    for key in ("magnet", "reverse"):
        signed_mark = BOOKINGS[key][1] * loop[RECEIVER]
        corrected = delta(key, "electric_counter_at_33_toward_74") - transfer(key) * kernel
        h[key] = around(corrected / signed_mark, (1 + abs(transfer(key))) * unit / abs(signed_mark))

    # The pickup is calibrated with the positive face mark before the first step.
    # The electric loop gives an independent reading of h/A_face in those units.
    before = {key: arm["face_pickup_before_divisions"] for key, arm in arms.items()}
    # A zero input must round to zero. The two signed unit readings each
    # locate the same positive pickup gain to half a counter division.
    assert before["blank"] == before["loop"] == 0, "Unexpected pickup before a zero magnetic drive"
    assert before["magnet"] > 0 and abs(before["magnet"] + before["reverse"]) <= 1, (
        "The signed preparations have no common pickup calibration"
    )
    gain = around((before["magnet"] - before["blank"]) * unit, unit)
    curl = sum(sign**2 for sign in loop.values()) + jump * loop[SOURCE_SEAM] * transfer("loop")
    assert curl > 0
    pickup_over_curl = around(-delta("loop", "face_pickup_after") / curl, unit / curl)
    faraday = quotient(pickup_over_curl, gain)
    weights = [
        around(F(str(w)), F(str(stock["weight_error_upper"])) + F(1, 10**12))
        for w in stock["optical_weights_h2_over_area"]
    ]
    h_from_loop = quotient(weights[FACE], faraday)
    intervals = (h["magnet"], h["reverse"], h_from_loop)
    assert max(lo for lo, _ in intervals) <= min(hi for _, hi in intervals), (
        "The three field-step estimates have no common value"
    )
    return h["magnet"], weights, {
        "cut_transport_counts": counts,
        "h_from_face_pulse": bounds(h["magnet"]),
        "h_from_reversed_face_pulse": bounds(h["reverse"]),
        "pickup_gain": bounds(gain),
        "h_over_A_from_electric_loop": bounds(faraday),
        "h_from_pickup_and_electric_weight": bounds(h_from_loop),
    }


def analyze(data):
    assert data["charged_survey_lf_sha256"] == digest(SURVEY)
    assert data["optical_chart_lf_sha256"] == digest(CHART)
    survey, chart = (json.loads(path.read_text()) for path in (SURVEY, CHART))
    assert data["level_1_manifest_sha256"] == survey["level_manifest_sha256"]
    assert data["level_1_manifest_sha256"] == chart["level_release_manifest_sha256"]
    assert data["archive_sha256"] == survey["archive_sha256"] == chart["archive_sha256"]
    assert data["release"] == survey["release"] == chart["release"]
    assert (data["shots"], data["divisions_per_unit"]) == (SHOTS, DIVISIONS)
    assert (data["face"], data["source_seam"], data["receiver"]) == (FACE, SOURCE_SEAM, [33, 74])
    chart = chart["electric_readings"]
    loop = dict(chart["signed_loops_by_face"][FACE])
    stocks = {
        record["source_owner"]: record for record in survey["records"]
        if not record["area_gain_control"]
    }
    banks = data["banks"]
    expected_owners = {
        "source_10": 10, "source_13": 13,
        "source_13_rescaled_field": 13, "source_13_changed_pickup": 13,
    }
    assert {name: bank["owner"] for name, bank in banks.items()} == expected_owners
    assert all(bank["arms"].keys() == BOOKINGS.keys() for bank in banks.values())
    assert {banks[name]["electric_history_sha256"] for name in banks if name.startswith("source_13")} == {
        banks["source_13"]["electric_history_sha256"]
    }
    estimates = {}
    result = {}
    for name, bank in banks.items():
        h, weights, report = decode(bank, stocks[bank["owner"]], loop, chart["seam_endpoints"])
        estimates[name] = h, weights
        result[name] = report
    href, wref = estimates["source_10"]
    for name, (h, weights) in estimates.items():
        if name == "source_10":
            continue
        ratio = quotient(h, href)
        areas = [
            quotient((ratio[0]**2 * a[0], ratio[1]**2 * a[1]), b)
            for a, b in zip(wref, weights, strict=True)
        ]
        result[name]["field_step_ratio_to_source_10"] = bounds(ratio)
        result[name]["envelope_of_all_27_area_ratios_to_source_10"] = bounds(
            (min(a[0] for a in areas), max(a[1] for a in areas))
        )
        result[name]["faces_consistent_with_unit_area_ratio"] = sum(lo <= 1 <= hi for lo, hi in areas)
        result[name]["faces_consistent_with_quadrupled_area"] = sum(lo <= 4 <= hi for lo, hi in areas)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if bool(args.ldc) != bool(args.archive) or (args.write and not args.ldc):
        parser.error("supply both --ldc and --archive for acquisition")
    if args.ldc:
        reading = acquire(args.ldc.resolve(), args.archive.resolve())
        reading["inference"] = analyze(reading)
        if args.write:
            RECEIPT.write_text(json.dumps(reading, indent=2) + "\n", encoding="utf-8")
        else:
            assert reading == json.loads(RECEIPT.read_text()), "magnetic replay differs"
    else:
        reading = json.loads(RECEIPT.read_text())
        assert reading["inference"] == analyze(reading), "magnetic inference differs"
    for bank, result in reading["inference"].items():
        print(bank, result["h_from_face_pulse"], result.get("envelope_of_all_27_area_ratios_to_source_10"))
