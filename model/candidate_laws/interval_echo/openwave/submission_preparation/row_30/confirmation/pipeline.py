"""Acquire on the native process and compare independently decoded observer records."""

from hashlib import sha256
from math import cos, sin

import numpy as np

from model.candidate_laws.interval_echo.openwave.row_30_native_wall.clocked_guard import (
    acquire as local,
    read,
    refinement,
)
from . import finite_source as source, reader, terms

Span = read.Span


def sign_counts(expectation, shots, rng):
    x = np.asarray(expectation)
    assert np.max(abs(x)) <= 1
    return rng.multinomial(shots, (1 + x[..., None] * terms.SIGNS) / 4)


def audit_open_action(arm):
    n = 8
    spectrum = source.Spectrum(n, terms.A, arm.link_angle)
    projectors = [spectrum.projector(j, np.arange(2 * n)) for j in range(n)]
    rotation = local.recurrence.heisenberg(n, float(terms.A), float(arm.link_angle))
    np.testing.assert_allclose(sum(projectors), np.eye(2 * n), atol=2e-14, rtol=0)
    symmetric = sum(
        cos(phase) * p for phase, p in zip(spectrum.nominal, projectors, strict=True)
    )
    np.testing.assert_allclose(
        symmetric, (rotation + rotation.T) / 2, atol=2e-14, rtol=0
    )


def local_banks(arm, rngs, spectrum):
    _, rails, degrees = refinement.prism(arm.dimers)
    panel = local.Panel(
        arm.dimers, arm.kind, float(arm.duty), float(arm.coefficient), ()
    )
    a, b = map(float, (terms.A, arm.link_angle))
    rotation = local.recurrence.heisenberg(arm.dimers, a, b)
    local.column_audit(degrees, panel, rotation)
    audit_open_action(arm)
    source_pairs = local.paired_rows(degrees, panel)
    pressure = np.array((cos(a), -sin(a), cos(b), sin(b)))
    np.testing.assert_allclose(
        source_pairs @ terms.SIGNS, pressure, atol=terms.BENCH_ERROR, rtol=0
    )
    native_clocks = local.clock_rows(degrees, panel)
    expectations = np.array(
        [[cos(dwell), -sin(dwell)] for _, _, dwell in local.preparation(panel.duty)]
    )
    np.testing.assert_allclose(
        native_clocks @ terms.SIGNS, expectations, atol=terms.BENCH_ERROR, rtol=0
    )
    middle = 2 * (arm.dimers // 2)
    handoff = np.stack(
        (rotation[middle + 2 : middle + 4, middle : middle + 2], np.zeros((2, 2)))
    )
    return {
        "scout": sign_counts(
            source.scout_means(spectrum), terms.SCOUT_SHOTS, rngs["scout"]
        ).astype(np.uint32),
        "ruler": local.ruler_rows(rails, degrees, rngs["ruler"]),
        "clock": rngs["clock"].multinomial(terms.HELD_SHOTS, native_clocks),
        "coupling": rngs["coupling"].multinomial(terms.HELD_SHOTS, source_pairs),
        "handoff": sign_counts(handoff, terms.HELD_SHOTS, rngs["handoff"]),
    }


def local_line(spectrum, tag, target, rngs):
    n = spectrum.n
    phase = spectrum.modes[target].phase
    weights = [
        source.filtered_weight(phase, center) for center in source.grid_centers(tag)
    ]
    means = [source.center(w / n, 2**-44) for w in weights]
    tape = {"centering": sign_counts(means, terms.HELD_SHOTS, rngs["centering"])}
    try:
        grid = reader.center_index(tape["centering"], n)
        lag = reader.exponent_lag(tag)
    except reader.Refused as exc:
        return tape, str(exc)
    weight = weights[grid]
    time = [
        source.center(value, 2**-44)
        for value in (weight / n, weight * source.iv.cos(lag * phase) / n)
    ]
    frame = source.center(weight, 2**-44) * spectrum.projector(
        target, terms.sender_columns(n)
    )
    tape["time"] = sign_counts(time, terms.HELD_SHOTS, rngs["time"])
    for bank in ("even", "odd"):
        tape[bank] = sign_counts(frame, terms.HELD_SHOTS, rngs[bank])
    return tape, None


def acquire_arm(arm):
    rngs = {name: np.random.default_rng(arm.seed(name)) for name in terms.BANKS}
    spectrum = source.Spectrum(arm.dimers, terms.A, arm.link_angle)
    bank = local_banks(arm, rngs, spectrum)
    try:
        calibration = reader.bench(bank)
        _, tags = reader.select_scout(bank["scout"], calibration, arm)
    except reader.Refused as exc:
        return bank, {
            "arm_refusal": str(exc),
            "refusals": {},
            "unmatched_source_poles_in_scout_band": None,
        }
    failures = {}
    targets = set()
    for rank, tag in tags:
        target = spectrum.isolate(tag)
        if target is None or target in targets:
            failures[str(rank)] = "Source isolation failed or repeated a pole"
            continue
        targets.add(target)
        tape, reason = local_line(spectrum, tag, target, rngs)
        bank.update({f"line_{rank}_{key}": counts for key, counts in tape.items()})
        if reason is not None:
            failures[str(rank)] = reason
    if arm.kind == "reference":
        missed = None
    else:
        lo, hi = reader.scout_band(calibration, arm)
        opportunities = {
            i
            for i in range(arm.dimers)
            if spectrum.low[i] >= lo and spectrum.high[i] <= hi
        }
        missed = len(opportunities - targets)
    return bank, {"refusals": failures, "unmatched_source_poles_in_scout_band": missed}


def source_hash(banks):
    key = sha256()
    for arm, bank in sorted(banks.items()):
        key.update(arm.encode("ascii"))
        for label, matrix in sorted(bank.items()):
            key.update(label.encode("ascii"))
            key.update(np.array(matrix.shape, dtype="<u8").tobytes())
            key.update(matrix.astype("<u8").tobytes())
    return key.hexdigest()


def observer_read(arm, bank, notices):
    reader.require("arm_refusal" not in notices, notices.get("arm_refusal", ""))
    off = source.off_line_allowance()
    calibrated = reader.bench(bank)
    observed, tags = reader.select_scout(bank["scout"], calibrated, arm)
    rows, refusals = {}, notices["refusals"].copy()
    for rank, tag in tags:
        if str(rank) in refusals:
            continue
        try:
            tapes = {
                key: bank[f"line_{rank}_{key}"]
                for key in ("centering", "time", "even", "odd")
            }
            rows[rank] = reader.line_read(
                tapes, arm.dimers, tag, calibrated["clock"], off
            )
        except reader.Refused as exc:
            refusals[str(rank)] = str(exc)
    return dict(
        calibrated,
        lines=rows,
        all_scout_peak_tags=observed.tolist(),
        selected_ranks=[rank for rank, _ in tags],
        refusals=refusals,
        unmatched_source_poles_in_scout_band=notices[
            "unmatched_source_poles_in_scout_band"
        ],
    )


def predicted(line, row, v0, anchors):
    t = row["clock"]
    a, b = row["angles"]
    a0, b0 = anchors["angles"]
    d = a - b
    v = v0 * (a.sine() * b.sine()) / (a0.sine() * b0.sine())
    g = Span(d.lo / sin(d.lo), d.hi / sin(d.hi))
    c_sq = v * g / t.square()
    return read.within_window(line, d, c_sq, t, v)


def serialize_observed(line, scale):
    return {
        "ordinary_macro_k": line["k"].scale(scale).bounds(),
        "macro_frequency": line["omega"].scale(scale).bounds(),
        "phase_per_period": line["theta"].bounds(),
        "centering_index": line["grid_index"],
        "spatial_banks": [span.scale(scale).bounds() for span in line["spatial_banks"]],
    }


def common_comparison(line, scale, ref_speed, ref_gap, correction):
    k, omega = (line[key].scale(scale) for key in ("k", "omega"))
    drift_t, drift_m, drift_c = refinement.bounds(scale)
    shell = ref_gap.square() + ref_speed.square() * k.square()
    residual = omega.square() - shell
    allowance = drift_m + drift_c * k.hi**2 + correction * scale**2
    return {
        "residual": residual.bounds(),
        "allowance": allowance,
        "maximum_clock_drift": drift_t,
        "corrected": residual.intersects(Span(-allowance, allowance)),
        "uncorrected": residual.intersects(Span(0, 0)),
    }


def analyze(arms, banks, notices):
    counted = sum(
        x.size // x.shape[-1]
        for arm_bank in banks.values()
        for name, x in arm_bank.items()
        if name != "scout"
    )
    reader.require(
        counted < terms.FAMILY_LIMIT, "The simultaneous count family was exceeded"
    )
    observed = {
        arm.key: observer_read(arm, banks[arm.key], notices[arm.key]) for arm in arms
    }
    anchors = observed[arms[0].key]
    reader.require(set(anchors["lines"]) == {4, 5}, "Reference lines were not resolved")
    v0, vind = (
        reader.speed_weight(anchors["lines"][rank], anchors["angles"])
        for rank in (4, 5)
    )
    reader.require(
        v0.intersects(vind), "Held critical line missed the independent speed"
    )
    ref_speed = v0.root() / anchors["clock"]
    mu_windows = {}
    for arm in arms[1:3]:
        a, b = observed[arm.key]["angles"]
        mu_windows[arm.scale] = (a - b).scale(arm.scale)
    mu = Span(
        max(x.lo for x in mu_windows.values()), min(x.hi for x in mu_windows.values())
    )
    reader.require(
        mu.lo <= float(terms.MU) <= mu.hi, "Isolated macro gaps miss the declared scale"
    )
    ref_gap = mu / anchors["clock"]
    records = {}
    for arm in arms:
        row = observed[arm.key]
        report = {
            "arm": arm.kind,
            "scale": arm.scale,
            "dimers": arm.dimers,
            "isolated_angles": [v.bounds() for v in row["angles"]],
            "clock": row["clock"].bounds(),
            "transport_lower": row["transport_lower"],
            "smallest_ruler_open_minus_shuttered": row["ruler_minimum"],
            "verified_ruler_contacts": row["counted_contacts"],
            "all_scout_peak_tags": row["all_scout_peak_tags"],
            "selected_ranks": row["selected_ranks"],
            "refusals": row["refusals"],
            "unmatched_source_poles_in_scout_band": row[
                "unmatched_source_poles_in_scout_band"
            ],
            "lines": {},
        }
        records[arm.key] = report
        native = next(
            (
                observed[p.key]
                for p in arms
                if p.scale == arm.scale and p.kind == "native"
            ),
            None,
        )
        for rank, line in row["lines"].items():
            values = serialize_observed(line, arm.scale)
            report["lines"][str(rank)] = values
            if arm.kind == "reference":
                values["squared_material_weight"] = reader.speed_weight(
                    line, row["angles"]
                ).bounds()
                continue
            k = line["k"].scale(arm.scale)
            own = predicted(line, row, v0, anchors)
            expected_native = predicted(line, native, v0, anchors)
            values.update(
                in_low=reader.contains_window(k, terms.LOW),
                in_outer=reader.contains_window(k, terms.OUTER),
                own_prediction=own,
                native_prediction=expected_native,
            )
            if arm.kind == "native":
                values["common"] = common_comparison(
                    line,
                    arm.scale,
                    ref_speed,
                    ref_gap,
                    own["finite_fourth_order_bound"],
                )
        if arm.kind != "reference":
            a, b = row["angles"]
            report["macro_gap"] = ((a - b).scale(arm.scale) / row["clock"]).bounds()
    result = {
        "development": arms[0].development,
        "signed_banks_counted": counted,
        "confidence_family_error": terms.ALPHA,
        "measured_reference_speed": ref_speed.bounds(),
        "independent_reference_macro_gap": ref_gap.bounds(),
        "source_off_line_allowance": source.off_line_allowance(),
        "raw_count_sha256": source_hash(banks),
        "arms": records,
    }
    result["gates"] = science_gates(result)
    return result


def science_gates(result):
    results = result["arms"].values()
    native_gaps = {
        row["scale"]: Span(*row["macro_gap"])
        for row in results
        if row["arm"] == "native"
    }
    gates = {}
    for key, row in result["arms"].items():
        if row["arm"] == "reference":
            gates[key] = {"held_reference": True}
            continue
        lines = row["lines"].values()
        low = [line for line in lines if line["in_low"]]
        outer = [line for line in lines if line["in_outer"]]
        own = all(line["own_prediction"]["exact_native_test"] for line in lines)
        if row["arm"] == "native":
            gate = {
                "low_lines": len(low),
                "outer_lines": len(outer),
                "own_prediction_for_every_resolved": own,
                "every_low_has_finite_common": all(
                    line["common"]["corrected"] for line in low
                ),
                "low_exclude_uncorrected_common": sum(
                    not line["common"]["uncorrected"] for line in low
                ),
                "low_reject_tangent": sum(
                    not line["own_prediction"]["parabolic_tangent_test"] for line in low
                ),
            }
            gate["passes"] = (
                len(low) >= 5
                and len(outer) >= 2
                and own
                and gate["every_low_has_finite_common"]
                and gate["low_reject_tangent"] >= 2
            )
        else:
            misses = sum(
                not line["native_prediction"]["exact_native_test"] for line in low
            )
            separate = not Span(*row["macro_gap"]).intersects(native_gaps[row["scale"]])
            gate = {
                "low_lines": len(low),
                "outer_lines": len(outer),
                "own_prediction_for_every_resolved": own,
                "misses_native_on_low_lines": misses,
                "macro_gap_separates": separate,
                "passes": misses >= 5
                and own
                and separate
                and row["transport_lower"] > 0.01,
            }
        gates[key] = gate
    return gates


def acquire(arms):
    banks, notices = {}, {}
    for arm in arms:
        banks[arm.key], notices[arm.key] = acquire_arm(arm)
    return banks, notices
