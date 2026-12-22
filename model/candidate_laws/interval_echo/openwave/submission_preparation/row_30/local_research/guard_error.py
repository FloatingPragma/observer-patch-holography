"""Matched amount-retention and phase-drift controls on the actual native link."""

from math import pi

import numpy as np

from . import acquisition as acq


def inspect(arm):
    local = acq.predecessor.local
    verify = local.verify
    _, _, degrees = acq.predecessor.refinement.prism(arm.dimers)
    short = degrees[:6]
    selected, _ = verify.inventory(short)
    _, inter, wait, _ = local.energy_audit.calendar(float(arm.duty))
    swap = verify.native_layer(short, 0, pi)
    reference_piece = verify.guard_piece(short, inter / 2)[0]
    reference = swap @ reference_piece @ swap @ reference_piece
    columns = reference[:, selected]
    full_odd = verify.native_layer(short, 1, inter / 4)
    reports = []
    for delta in (0.0, 2**-8, 2**-16, 2**-24):
        operating_wait = wait + delta / verify.private(5, 2)
        # Shift only private-reference energy for the same elapsed appointment.
        # The changed rotation retains the native sign/routing of every pulse.
        modified = verify.private_wait(short, operating_wait)[:, None] * full_odd
        part = modified @ modified
        compared = swap @ part @ swap @ part
        estimated = compared[:, selected]
        phase = np.vdot(columns, estimated)
        err = float(
            np.linalg.norm(estimated * phase.conjugate() / abs(phase) - columns, 2)
        )
        loss = float(np.max(np.sum(abs(estimated[~selected]) ** 2, axis=0)))
        reports.append(
            {
                "private_phase_perturbation_radians": delta,
                "calculated_admitted_operator_difference_up_to_global_phase": err,
                "maximum_amount_rejection_over_every_sharp_start": loss,
            }
        )
    assert reports[0]["maximum_amount_rejection_over_every_sharp_start"] < 1e-30
    assert 0 < reports[-1]["maximum_amount_rejection_over_every_sharp_start"] < 1e-14
    assert (
        reports[-1]["calculated_admitted_operator_difference_up_to_global_phase"]
        > 1e-11
    )
    support = degrees.count(5)
    expected_periods = 512 + 2 * acq.terms.TIMER / 3
    hold_score_budget = acq.confidence(acq.HELD) + acq.SOURCE_ERROR
    period_error_budget = hold_score_budget / (2 * expected_periods)
    return {
        "actual_rails_in_large_guide": 2 * arm.dimers,
        "degree_five_native_rails": support,
        "sufficient_single_period_operator_error": period_error_budget,
        "sufficient_absolute_private_phase_error_per_degree_five_rail": period_error_budget
        / (4 * support),
        "admitted_input_comparisons_on_actual_three_dimer_prefix": reports,
    }


def controls():
    return {arm.key: inspect(arm) for arm in acq.arms()[1:3]}
