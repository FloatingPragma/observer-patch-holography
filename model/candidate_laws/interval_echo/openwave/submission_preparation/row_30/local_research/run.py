"""Replay independent time, ruler, and spatial records on the new development prisms."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys
from time import monotonic

import numpy as np

HERE = Path(__file__).resolve().parent
RER = next(
    candidate
    for parent in HERE.parents
    for candidate in (parent, parent / "reverse-engineering-reality")
    if (candidate / "model/candidate_laws/interval_echo").is_dir()
)
sys.path[:0] = [str(HERE.parent), str(RER)]

from local_research import acquisition as acq, guard_error, material  # noqa: E402

RAW = HERE / "counts.npz"
SOURCE = HERE / "source_audit.json"
RESULT = HERE / "records.json"


def acquire():
    arrays = {}
    audit = {}
    for arm in acq.arms():
        counts, audit[arm.key] = acq.acquire_arm(arm)
        arrays.update({f"{arm.key}|{name}": values for name, values in counts.items()})
    return arrays, audit


def unpack(arrays, audit):
    arms = acq.arms()
    raw = {arm.key: {} for arm in arms}
    comparisons = 0
    for key, array in arrays.items():
        arm, channel = key.split("|", 1)
        raw[arm][channel] = array
        if channel != "scout":
            comparisons += array.size // array.shape[-1]
    assert comparisons <= acq.FAMILY
    rows = {arm.key: acq.read_arm(arm, raw[arm.key], audit[arm.key]) for arm in arms}
    return rows, comparisons


def json_safe(thing):
    if isinstance(thing, acq.Span):
        return thing.bounds()
    if isinstance(thing, dict):
        return {key: json_safe(value) for key, value in thing.items()}
    if isinstance(thing, (list, tuple)):
        return [json_safe(value) for value in thing]
    return thing


def final_calibrations(rows):
    calibrated = acq.arms()
    ref_records = rows["critical_80"]
    past = ref_records["bench"]
    modes = ref_records["lines"]
    assert sorted(modes) == [4, 5]
    v0, held = [material.critical_weight(modes[k], past) for k in (4, 5)]
    assert v0.intersects(held) and v0.intersects(past["a"].sine().square())
    critical_time = past["time"]
    limit_mass = material.fixed(float(acq.BASE_MU)) / critical_time
    speed = v0 / critical_time.square()
    models = {}
    for arm in calibrated[1:]:
        bench = rows[arm.key]["bench"]
        assert bench["a"].intersects(past["a"])
        oper = models[arm.key] = material.material(bench, past, v0, arm.scale)
        assert (
            oper["macro_gap"].lo
            <= float((acq.terms.A - arm.link_angle) * arm.scale)
            <= oper["macro_gap"].hi
        )
    return models, past, v0, held, speed, limit_mass


def reevaluate(rows, comparisons):
    models, past, v0, held_weight, speed, limit = final_calibrations(rows)
    reports = {}
    highlights = {}
    for arm in acq.arms()[1:]:
        name = arm.key
        row = rows[name]
        physics = models[name]
        replays = []
        for rank, record in row["lines"].items():
            numbers = material.compare(
                record, row["bench"], physics, arm.dimers, speed, limit, past["time"]
            )
            numbers.update(rank_in_full_temporal_scout=rank)
            if name == "reduced_unlike_320":
                native = material.exact_frequency(record["q"], models["ramp_320"])
                numbers["rejects_native_forecast_on_same_calendar"] = not record[
                    "omega"
                ].intersects(native)
            replays.append(numbers)
        low = [
            line
            for line in replays
            if 0.15 <= line["macro_k"][0] and line["macro_k"][1] <= 0.5
        ]
        outer = [line for line in replays if 0.75 <= line["macro_k"][0]]
        highlights[name] = {
            "counted": len(replays),
            "refused": len(row["refusals"]),
            "below_0.50": len(low),
            "above_0.75": len(outer),
            "directly_negative_after_linear_correction": sum(
                r["directly_resolved_negative_residue"] for r in replays
            ),
            "low_reject_frequency_tangent": sum(
                r["rejects_parabolic_tangent"] for r in low
            ),
            "reject_naive_dirichlet_in_wavelength": sum(
                r["boundary"]["naive_dirichlet_excluded_in_wavelength"] for r in replays
            ),
            "reject_naive_dirichlet_in_frequency": sum(
                r["boundary"]["naive_dirichlet_excluded_in_frequency"] for r in replays
            ),
            "reject_exact_limit_no_drift": sum(
                r["rejects_exact_limit_at_selected_macro_k"] for r in replays
            ),
            "reject_unchanged_critical_speed_at_current_gap": sum(
                r["rejects_critical_speed_at_independently_measured_current_gap"]
                for r in replays
            ),
        }
        assert not row["refusals"] and len(low) >= 5 and len(outer) >= 1
        assert all(
            r["fits_exact_finite_relation"] and r["fits_second_order_enclosure"]
            for r in replays
        )
        assert all(
            r["boundary"]["q_dirichlet_minus_fringe"][0]
            <= r["boundary"]["universal_q_shift_upper"]
            and r["boundary"]["q_dirichlet_minus_fringe"][1] >= 0
            for r in replays
        )
        assert highlights[name]["reject_naive_dirichlet_in_wavelength"] > 0
        if name.startswith("ramp"):
            assert all(r["fits_finite_approach_to_common_limit"] for r in replays)
        elif name == "reduced_unlike_320":
            assert all(r["rejects_native_forecast_on_same_calendar"] for r in replays)
            assert row["bench"]["time"].intersects(rows["ramp_320"]["bench"]["time"])
        reports[name] = {
            "dimers": arm.dimers,
            "scale": arm.scale,
            "complete_held_lines": replays,
            "bench": json_safe(row["bench"]),
            "refusals": row["refusals"],
            "enrollment_ranks": list(arm.ranks),
            "complete_scout_peak_tags": row["scout_tags"],
            "isolated_macro_gap_frequency": physics["mass"].bounds(),
            "isolated_L_times_angle_gap": physics["macro_gap"].bounds(),
            "exact_operand_macro_angle_gap": str(
                (acq.terms.A - arm.link_angle) * arm.scale
            ),
        }
    alternate = (models["oscillating_320"]["mass"], models["oscillating_768"]["mass"])
    assert alternate[0].hi < alternate[1].lo
    assert all(not limit.intersects(w) for w in alternate)
    # A larger wavelength is read as a fringe and clock pair on both sizes.
    assert all(highlights[name]["below_0.50"] >= 5 for name in ("ramp_320", "ramp_768"))
    return {
        "kind": "development calculations with simulated native observer records",
        "complete_count_archive_sha256": (
            sha256(RAW.read_bytes()).hexdigest() if RAW.exists() else None
        ),
        "calibration_held_sign_family": {
            "statistical_failure_upper": acq.ALPHA,
            "held_comparisons": comparisons,
            "shots_per_held_sign_read": acq.HELD,
        },
        "critical_reference_80": json_safe(rows["critical_80"]),
        "reference_wave_and_held_independent_weight": [
            v0.bounds(),
            held_weight.bounds(),
        ],
        "reference_common_speed": speed.root().bounds(),
        "limiting_macro_rest_frequency": limit.bounds(),
        "bounded_alternating_gap_frequencies": [a.bounds() for a in alternate],
        "complete_panels": reports,
        "highlights": highlights,
        "guard_controls": guard_error.controls(),
    }


def negative(rows):
    model, _, _, _, _, _ = final_calibrations(rows)
    name = "ramp_768"
    arm = next(arm for arm in acq.arms() if arm.key == name)
    row = rows[name]
    sample = row["lines"][8]["q"]
    actual = material.boundary_read(sample, row["bench"], model[name], arm.dimers)
    planted = acq.Span.about(actual["dirichlet_q"], 1e-8)
    try:
        material.boundary_read(planted, row["bench"], model[name], arm.dimers)
    except acq.reader.Refused as exc:
        assert "resolve one rank" in str(exc)
    else:
        raise ValueError("The nominal length shortcut acquired an invalid native rank")
    print(
        "Shifted spatial records following the nominal length rule fail the open-end phase comparison."
    )


def calculate():
    with np.load(RAW, allow_pickle=False) as bank:
        arrays = dict(bank)
    source = json.loads(SOURCE.read_bytes())
    rows, trials = unpack(arrays, source)
    result = reevaluate(rows, trials)
    result["raw_array_count_digest"] = acq.predecessor.source_hash({"prism": arrays})
    return result, rows, source


def render(value):
    return json.dumps(value, indent=2, allow_nan=False) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument(
        "--write",
        action="store_true",
        help="Acquire new development archives when none exist",
    )
    options.add_argument(
        "--freeze-result",
        action="store_true",
        help="Create a receipt from already archived counts",
    )
    options.add_argument(
        "--negative",
        action="store_true",
        help="Check a scientific falsifier against the existing counts",
    )
    options.add_argument(
        "--reacquire",
        action="store_true",
        help="Regenerate all raw outcome banks and compare",
    )
    args = parser.parse_args()
    start = monotonic()
    if args.write:
        assert not RAW.exists() and not SOURCE.exists() and not RESULT.exists()
        arrays, receipts = acquire()
        with RAW.open("xb") as out:
            np.savez_compressed(out, **arrays)
        with SOURCE.open("x") as out:
            out.write(render(receipts))
    result, rows, prior = calculate()
    if args.write or args.freeze_result:
        with RESULT.open("x") as out:
            out.write(render(result))
    else:
        assert RESULT.read_text() == render(result)
    if args.reacquire:
        arrays, source = acquire()
        assert source == prior
        assert (
            acq.predecessor.source_hash({"prism": arrays})
            == result["raw_array_count_digest"]
        )
    if args.negative:
        negative(rows)
    for arm, record in result["highlights"].items():
        print(arm, record)
    print("Raw count digest", result["raw_array_count_digest"])
    print(f"Seconds {monotonic()-start:.3f}")


if __name__ == "__main__":
    main()
