"""Book a single native word on both directions, with and without a place record."""

import numpy as np

from ...observer_atlas.smart_batch.records import radius
from ..matched_native_flight import measure as matched

check = matched.check
SHOTS = 2**26


def shared_word(loop):
    """Restrict the native plus instruments to one mark and identical vacancies."""
    size = len(loop)
    clear = np.eye(6)[:, 0]
    projectors = []
    for j in range(size):
        k = (j + 1) % size
        edge = sorted((loop[j], loop[k]))
        rotation = matched.native.formation.rotation(*edge, 0)
        check(rotation, np.eye(6))
        for marked in np.eye(6)[3:]:
            first = np.outer(marked, clear)
            second = first.T
            for wave in (first, second):
                booked = rotation @ ((wave + wave.T) / 2) @ rotation.T
                check(booked, (first + second) / 2)
        clear_pair = np.outer(clear, clear)
        check(rotation @ clear_pair @ rotation.T, clear_pair)
        projection = np.eye(size)
        projection[np.ix_([j, k], [j, k])] = 0.5
        check(projection @ projection, projection)
        projectors.append(projection)
    return projectors + projectors[::-1]


def outcomes(prepared, program, copied):
    """Each route record keeps the first refused sign or the terminal detector."""
    if copied:
        carry = abs(prepared) ** 2
        advance = [p**2 for p in program]
    else:
        carry = prepared
        advance = program
    losses = []
    last = 1.0
    for step in advance:
        carry = step @ carry
        weight = float(carry.sum() if copied else np.vdot(carry, carry).real)
        assert weight <= last + matched.TOL
        losses.append(max(0.0, last - weight))
        last = weight
    return losses, carry


def draw(rng, probabilities):
    proportions = np.array(probabilities).clip(0)
    check(proportions.sum(), 1)
    proportions[proportions.argmax()] += 1 - proportions.sum()
    return rng.multinomial(SHOTS, proportions).tolist()


def compare(rng, loop, clock, program):
    size = len(loop)
    period = len(program)
    localized = np.eye(size)[0]
    pulse_reads = {}
    for name, copied in (("coherent", False), ("address_copied", True)):
        stops, arrived = outcomes(localized, program, copied)
        terminal = arrived if copied else abs(arrived) ** 2
        counts = draw(rng, [*stops, *terminal])
        assert all(counts[period + i] > 0 for i in (1, size - 1))
        pulse_reads[name] = counts

    reports = {}
    for hold in (1, 2):
        winding = {}
        for k in matched.WINDINGS:
            ray = np.exp(2j * np.pi * k * np.arange(size) / size) / np.sqrt(size)
            losses, result = outcomes(ray, program * hold, False)
            weight = np.vdot(result, result).real
            overlap = np.vdot(ray, result)
            # The palindromic program is A* A. Its positive power has a
            # nonnegative real diagonal in every terminal Fourier basis.
            check(overlap.imag, 0)
            assert overlap.real > 0
            return_to_clock = clock**hold * overlap
            xy = []
            for signal in (return_to_clock.real, return_to_clock.imag):
                terminal = 0.25 * (1 + weight + 2 * np.array([1, -1]) * signal)
                raw = draw(rng, [*np.array(losses) / 2, *terminal])
                xy.append({"clock_counts": raw[-2:], "first_minus": raw[:-2]})
            phase = matched.phase(*xy)
            assert (
                abs(np.angle(np.exp(1j * (phase[0] - hold * np.angle(clock)))))
                <= phase[1]
            )
            winding[k] = {"clock": xy, "phase": phase}
        clock_zero, e_zero = winding[0]["phase"]
        gaps = {}
        for k in (1, 2):
            clockwise, e_right = winding[k]["phase"]
            reverse, e_left = winding[-k]["phase"]
            point = -np.angle(np.exp(1j * (clockwise + reverse - 2 * clock_zero))) / (
                2 * hold
            )
            error = (e_right + e_left + 2 * e_zero) / (2 * hold)
            gaps[k] = [float(point - error), float(point + error)]
            assert gaps[k][0] <= 0 <= gaps[k][1]
        reports[hold] = {"winding": winding, "even_gap": gaps}

    p_test = 2 * np.pi / size
    phased = np.exp(1j * p_test * np.arange(size)) / np.sqrt(size)
    gates = {}
    for name, copied in (("coherent", False), ("address_copied", True)):
        for k, incoming in ((0, np.ones(size) / np.sqrt(size)), (1, phased)):
            stops, arrived = outcomes(incoming, program, copied)
            passed = float(arrived.sum() if copied else np.vdot(arrived, arrived).real)
            raw = draw(rng, [*stops, passed])
            p = raw[-1] / SHOTS
            band = radius(SHOTS)
            gates[f"{name}/{k}"] = {
                "counts": raw,
                "interval": [max(0, p - band), min(1, p + band)],
            }
    assert gates["coherent/0"]["interval"][0] > gates["coherent/1"]["interval"][1]
    bounds = [gates[f"address_copied/{k}"]["interval"] for k in (0, 1)]
    assert max(b[0] for b in bounds) <= min(b[1] for b in bounds)
    return {
        "clock_and_sign_records": reports,
        "localized_counts_minus_then_terminal_port": pulse_reads,
        "sign_gate_comparison": gates,
    }
