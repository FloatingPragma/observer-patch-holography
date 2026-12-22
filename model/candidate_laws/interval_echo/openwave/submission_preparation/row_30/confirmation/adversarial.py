"""Planted detector controls and matched lawful alternatives on exposed material."""

from math import asin, cos, pi, sin, sqrt

import numpy as np

from . import finite_source as source, pipeline, reader, terms


def fictitious_counts(expectation):
    """Use deterministic complete tallies for a deliberately planted detector control."""
    expected = np.asarray(expectation)
    agreeing = np.rint(terms.HELD_SHOTS * (1 + expected) / 2).astype(np.int64)
    opposed = terms.HELD_SHOTS - agreeing
    return np.stack(
        (agreeing // 2, opposed // 2, opposed - opposed // 2, agreeing - agreeing // 2),
        axis=-1,
    )


def planted_frame(n, q):
    sites = np.arange(n)
    profile = np.sin(sites * q + 0.3)
    gauge = np.where(sites % 2 == 0, 1, -1)
    reading = profile * gauge
    return fictitious_counts(
        0.1 * np.outer(reading.repeat(2), reading[terms.sender_columns(n) // 2])
    )


def independent_guard_branches(degrees):
    # The wait is fixed by local stock restoration. Additional native whole
    # private rotations change elapsed time while leaving the native effect.
    verify = pipeline.local.verify
    evidence = {}
    for duty in (0.5, 0.75):
        _, active, wait, _ = pipeline.local.energy_audit.calendar(duty)
        pulse = pipeline.local.native_layer(degrees, 1, active / 4, float(terms.C))
        swap = verify.native_layer(degrees, 0, pi)
        expected = pipeline.local.echoed_layer(degrees, duty, float(terms.C))
        selected, _ = verify.inventory(degrees)
        private_turn = 2 * pi / verify.private(5, 2)
        trials = []
        for turns in (0, 1, 3):
            hold = wait + turns * private_turn
            elementary = verify.private_wait(degrees, hold)[:, None] * pulse
            branch = elementary @ elementary
            compiled = swap @ branch @ swap @ branch
            error = float(np.linalg.norm((compiled - expected)[:, selected], ord=2))
            assert error < 3e-13
            trials.append(
                {
                    "extra_native_wait_turns": turns,
                    "same_operator_error": error,
                    "extra_elapsed_exchange_time": 4 * turns * private_turn,
                }
            )
        evidence[str(duty)] = trials
    return evidence


def run():
    n, q = 45, 0.31
    a, b, period = 0.125, 0.08, 6.8
    theta = 2 * asin(sqrt(sin((a - b) / 2) ** 2 + sin(a) * sin(b) * sin(q / 2) ** 2))
    initial = float(theta - 2 * pi / terms.TIMER)
    phase = source.iv.mpf(theta)
    weights = [
        source.center(source.filtered_weight(phase, probe), 2**-44)
        for probe in source.grid_centers(initial)
    ]
    assert weights[terms.GRID // 2] < 1e-20
    selected = reader.center_index(fictitious_counts(np.array(weights) / n), n)
    assert weights[selected] > 0.15 and selected != terms.GRID // 2
    lag = reader.exponent_lag(initial)
    anchor = weights[selected] / n
    spatial = planted_frame(n, q)
    planted = {
        "centering": fictitious_counts(np.array(weights) / n),
        "time": fictitious_counts([anchor, anchor * cos(lag * theta)]),
        "even": spatial,
        "odd": spatial,
    }
    ref = reader.Span(period, period)
    decoded = reader.line_read(planted, n, initial, ref, source.off_line_allowance())
    assert decoded["k"].lo < q < decoded["k"].hi
    assert decoded["theta"].lo < theta < decoded["theta"].hi
    v = sin(a) * sin(b)
    d = a - b
    test_arguments = (
        reader.Span(d, d),
        reader.Span(v * d / sin(d) / period**2, v * d / sin(d) / period**2),
        ref,
        reader.Span(v, v),
    )
    assert pipeline.read.within_window(decoded, *test_arguments)["exact_native_test"]
    time_forgery = dict(
        planted, time=fictitious_counts([anchor, anchor * cos(lag * (theta + 7e-6))])
    )
    decoded_shift = reader.line_read(
        time_forgery, n, initial, ref, source.off_line_allowance()
    )
    assert not pipeline.read.within_window(decoded_shift, *test_arguments)[
        "exact_native_test"
    ]
    alternative = pi / 4 - q
    assert abs(cos(8 * q) - cos(8 * alternative)) < 1e-15
    try:
        reader.line_read(
            dict(planted, odd=planted_frame(n, alternative)),
            n,
            initial,
            ref,
            source.off_line_allowance(),
        )
    except reader.Refused as exc:
        assert "spatial banks disagree" in str(exc)
    else:
        raise AssertionError("The eight-dimer alias crossed the nearest-neighbor gate")

    # The working guard is a real source condition. Direct passive exchange and
    # a wrong private phase leave positive inventory defects on the same prism.
    _, _, degrees = pipeline.refinement.prism(n)
    a, inter, _, _ = pipeline.local.energy_audit.calendar(1)
    guard = pipeline.local.verify.check_panel(degrees[:6], a, inter)
    leakage = {
        key: max(values)
        for key, values in guard["dimer_amount_change_by_sharp_input"].items()
    }
    assert leakage["native_echo"] < 1e-24
    assert leakage["passive_link"] > 0 and leakage["same_calendar_half_phase"] > 0
    return {
        "fixed_raw_fejer_zero": weights[terms.GRID // 2],
        "new_zero_hold_grid_selected_weight": weights[selected],
        "planted_ordinary_wave_number": q,
        "rejected_phase_shift_within_original_scout_tag": 7e-6,
        "rejected_equal_eight_dimer_cosine_alias": alternative,
        "paired_native_guard_on_exposed_prism": leakage,
        "native_wait_branches_survive": independent_guard_branches(degrees[:6]),
    }
