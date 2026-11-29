"""Native one-mode and vacuum witness for the same emitted excitation."""

from hashlib import sha256
from math import pi, sqrt

import numpy as np

from ....row_09_neutral.critical_emission import emitter, mode_reader
from ....row_09_neutral.critical_emission.apparatus import aperture
from ....row_09_neutral.critical_emission.charge_open_tag import measure as charge
from ... import schedule
from .. import recurrence, verify
from . import calendar


def source_pulse(board, rails, degrees, pins):
    duration, wait = calendar.pin_for_phase(pi)
    _, _, gate = calendar.local_echo(duration)
    # Columns in which the degree-five reference holds a double.
    on_reference = [2, 3]
    np.testing.assert_allclose(
        gate[np.ix_(on_reference, on_reference)],
        gate[2, 2] * np.diag([1, -1]),
        atol=calendar.TOLERANCE,
        rtol=0,
    )
    # The first following degree-six dimer supplies the independent packet.
    bath_site = next(i for i, d in enumerate(degrees[2::2], start=1) if d == 6)
    bath_rail = rails[2 * bath_site]
    packet_pin = min(k for k in board.neighbours[bath_rail]
                     if board.degree[k] == 5 and k not in rails and k not in pins)
    return {
        "parent_pulse_rail_and_fixed_double": [rails[0], pins[0]],
        "packet_pulse_rail_and_fixed_double": [bath_rail, packet_pin],
        "packet_site": bath_site,
        "isolated_return_dwell": duration,
        "each_private_phase_wait": wait,
        "physical_elapsed_time": duration + 2 * wait,
    }


def start_covariance(stock, kind, packet_site):
    if kind != "packet":
        return emitter.launch(stock, kind)
    # A local Z multiplies just the later string operators by minus one.
    read_sign = np.ones(2 * stock.n)
    read_sign[2 * packet_site + 1 :] = -1
    return stock.c * np.outer(read_sign, read_sign)


def orientation_parity(covariance):
    # Wick's theorem gives product of the independently readable X values.
    # A Pfaffian sign can be computed by elimination on the real covariance.
    work = covariance.copy()
    sign = 1
    for i in range(0, len(work), 2):
        j = i + 1 + int(np.argmax(abs(work[i, i + 1 :])))
        if j != i + 1:
            work[[i + 1, j], :] = work[[j, i + 1], :]
            work[:, [i + 1, j]] = work[:, [j, i + 1]]
            sign = -sign
        value = work[i, i + 1]
        assert abs(value) > 1e-9
        sign *= np.sign(value)
        x, y = work[i, i + 2 :].copy(), work[i + 1, i + 2 :].copy()
        work[i + 2 :, i + 2 :] += (np.outer(y, x) - np.outer(x, y)) / value
    return int(sign)


def analyzer(g, rails, degrees, board):
    """Bind the vacuum read to native holds and every local binary column."""
    reader, vacuum, holds = mode_reader.analyzer(g)
    assert int(np.prod(vacuum)) == orientation_parity(g.c) == 1
    running = sha256()
    reverse_running = sha256()
    complete_time, reverse_time = 0.0, 0.0
    max_defect = 0.0
    cumulative_error, inverse_error = 0.0, 0.0
    intradimer_count = sum(i % 2 == 0 for i, _ in holds)
    inverse = np.eye(len(reader))
    for i, elapsed in reversed(holds):
        i, elapsed = int(i), float(elapsed)
        assert rails[i + 1] in board.neighbours[rails[i]]
        rate = calendar.ORDERING if i % 2 else -1
        reverse_dwell = (-elapsed) % (2 * pi / abs(rate))
        for dwell, receipt in ((elapsed, running), (reverse_dwell, reverse_running)):
            total, residual = gate_check(degrees, i, dwell)
            receipt.update(f"{rails[i]} {rails[i+1]} {dwell.hex()}\n".encode("ascii"))
            max_defect = max(max_defect, residual)
            if receipt is running:
                complete_time += total
                cumulative_error += residual + 2e-13
            else:
                reverse_time += total
                inverse_error += residual + 2e-13
        schedule.rotate_pairs(inverse, np.array([i]), rate * reverse_dwell)
    restored = inverse @ reader
    np.testing.assert_allclose(restored, np.eye(len(reader)), atol=calendar.TOLERANCE, rtol=0)
    assert max_defect < calendar.TOLERANCE
    alternatives = {}
    for indices in ((), (0,), (1,), (0, 1)):
        stock = g.c
        ref = vacuum.copy()
        for index in indices:
            stock = emitter.reflected(stock, g.modes[:, index].real)
            ref[index] *= -1
        read = reader @ stock @ reader.T
        bits = np.diag(read[::2, 1::2])
        np.testing.assert_allclose(bits, ref, atol=calendar.TOLERANCE, rtol=0)
        alternatives[str(list(indices))] = ref.tolist()
    return {
        "compiled_native_holds_in_reverse_listing_sha256": running.hexdigest(),
        "compiled_positive_time_inverse_holds_sha256": reverse_running.hexdigest(),
        "intradimer_hold_count": intradimer_count,
        "interdimer_echo_hold_count": len(holds) - intradimer_count,
        "detector_duration": complete_time,
        "inverse_duration": reverse_time,
        "inverse_frame_error": float(np.max(abs(restored - np.eye(len(reader))))),
        "max_native_column_defect": max_defect,
        "forward_operator_rounding_allowance": cumulative_error,
        "inverse_operator_rounding_allowance": inverse_error,
        "planted_mode_and_vacuum_exchange_words": alternatives,
        "vacuum_exchange_word": vacuum.tolist(),
        "terminal_complete_vacuum_parity": int(np.prod(vacuum)),
    }


def gate_check(degrees, i, dwell):
    """Verify the native columns for one calibrated Givens rotation."""
    if i % 2 == 0:
        a, b = degrees[i : i + 2]
        assert a == b
        full = verify.native_layer((a, b), 0, dwell)
        ideal = np.cos(dwell / 2) * np.eye(2) + 1j * np.sin(dwell / 2) * recurrence.X
        scalar = np.exp(-1j * dwell * (calendar.ORDERING + verify.private(a, 2)))
        residual = max(np.linalg.norm(full[1:3, 1:3] - scalar * ideal, ord=2),
                       np.linalg.norm(full[[0, 3], 1:3], ord=2))
        return dwell, float(residual)
    # The two local swaps compensate both unpaired rail phases exactly.
    group = degrees[i - 1 : i + 3]
    piece, wait, _ = verify.guard_piece(group, dwell / 2)
    swap = verify.native_layer(group, 0, pi)
    operation = swap @ piece @ swap @ piece
    accept, words = verify.inventory(group)
    compared = words[accept, 1] != words[accept, 2]
    ideal = np.exp(-1j * calendar.ORDERING * dwell * compared)
    kept = operation[np.ix_(accept, accept)]
    scalar = kept[0, 0] / ideal[0]
    residual = (np.linalg.norm(kept - scalar * np.diag(ideal), ord=2) +
                np.linalg.norm(operation[np.ix_(~accept, accept)], ord=2))
    return dwell + 4 * wait + 2 * pi, float(residual)


def vacuum_record(read_guide, emitter_kind, covariance, parent_probability,
                  label, cutoff, clock, survival, opening_error, analyzer_error):
    if covariance is None:
        before = 0.0
    else:
        before = parent_probability * emitter.three_exits(
            covariance, clock, emitter_kind == "sham"
        )[0]
    ann = read_guide.receiver * aperture(label - read_guide.phi, charge.CLOCK_LABELS)
    light = read_guide.phi < cutoff
    bright = float(np.linalg.norm(ann[~light]))
    parity_error = opening_error + analyzer_error
    branch_error = parity_error + sqrt(parent_probability) * (1 - survival)
    accepted = charge.overlap_interval(before, branch_error)
    reject_amplitude = sqrt(parent_probability) * bright + branch_error
    low = charge.overlap_interval(before, reject_amplitude) if light.any() else [0, 0]
    return {
        "untouched_one_excitation_clock_then_vacuum_weight": float(before),
        "physically_opened_zero_charge_clock_vacuum_interval": accepted,
        "isolated_single_light_mode_tag_interval": low,
        "outside_light_single_mode_annihilator_norm": bright,
        "no_light_single_mode_physical_vacuum_tag_upper": reject_amplitude**2,
        "even_input_parity_injection_vacuum_tag_upper":
            parity_error**2 if emitter_kind == "sham" else None,
    }
