"""Return retained marked and clear material on two archived native lanes."""

from itertools import permutations, product
from math import pi, sqrt

import numpy as np
from scipy.optimize import brentq

from ..parallel_native_band import transport

IDENTITY = transport.IDENTITY
TOL = transport.TOL
STEP_SLOTS = ((0, 1), (1, 2), (2, 1), (1, 0))
COLORS = tuple(permutations(range(3)))
COLOR_GRID = np.array(COLORS)
CORNER_PHASES = pi * np.array(tuple(product((0, 1), repeat=3)))


def clear_frame(hosts):
    """Commission the three actual retained clear rays once, before the loop."""
    a, b, c = hosts
    b = transport.orientation(b, (a,), True) @ b
    c = transport.orientation(c, (a, b), True) @ c
    frame = np.column_stack((a, b, c))
    np.testing.assert_allclose(frame.T @ frame, IDENTITY, atol=TOL, rtol=0)
    return frame


def exchanged_colors(slots):
    left, right = slots
    order = list(range(3))
    order[left], order[right] = right, left
    return np.array([COLORS.index(tuple(row[order])) for row in COLOR_GRID])


def swap_mean(wave, swapped):
    return float(np.vdot(wave, wave[swapped]).real)


def balance(wave, target, swapped):
    """Choose a clear-only plate from the past tape, using the empty reference."""
    before = swap_mean(wave, swapped)
    if abs(before) <= TOL:
        return np.zeros(3), wave, before, before

    def phase_wave(angles):
        return wave * np.exp(1j * angles[COLOR_GRID[:, target]])

    # A pair and its swapped pair differ in the target color. Their phase
    # products cancel when averaged over independent signs for those colors.
    scores = np.array([swap_mean(phase_wave(angles), swapped) for angles in CORNER_PHASES])
    np.testing.assert_allclose(scores.mean(), 0., atol=TOL, rtol=0)
    low, high = int(scores.argmin()), int(scores.argmax())
    assert scores[low] < 0 < scores[high]
    start = CORNER_PHASES[low]
    direction = CORNER_PHASES[high] - start
    at = brentq(lambda t: swap_mean(phase_wave(start + t * direction), swapped), 0., 1., xtol=1e-15)
    angles = start + at * direction
    shifted = phase_wave(angles)
    after = swap_mean(shifted, swapped)
    assert abs(after) <= TOL
    return angles, shifted, before, after


def color_wave(coefficients, clear):
    color = np.zeros((3, 3, 3), dtype=complex)
    color[tuple(COLOR_GRID.T)] = coefficients
    for site in range(3):
        color = transport.apply_at(color, clear, site)
    return color


def remove_clear_turns(wave, clear_turn, slots):
    inverse = transport.sector_turn(clear_turn.conj().T, IDENTITY)
    for site in slots:
        wave = transport.apply_at(wave, inverse, site)
    return wave


def lane_program(path, hosts, lane, sign):
    clear_frame_ = clear_frame(hosts)
    clear = np.pad(clear_frame_, ((0, 3), (0, 0)))
    code = np.pad(IDENTITY, ((3, 0), (0, 0)))
    empty = np.einsum("a,b,c->abc", *clear.T)
    occupied = np.einsum("ai,b,c->abci", code, clear[:, 1], clear[:, 2])
    coefficients = np.eye(len(COLORS), dtype=complex)[0]
    np.testing.assert_allclose(empty, color_wave(coefficients, clear), atol=TOL, rtol=0)
    parity = 1 if sign == "+" else -1
    marked_frame = IDENTITY.copy()
    returns = [marked_frame]
    records = []
    for stage, slots in enumerate(STEP_SLOTS * 2, 1):
        source, target = slots
        swapped = exchanged_colors(slots)
        angles, shifted, before, after = balance(coefficients, target, swapped)
        if stage == 3:
            np.testing.assert_allclose(before, parity, atol=TOL, rtol=0)

        phase = (clear_frame_ * np.exp(1j * angles)[None, :]) @ clear_frame_.T
        plate = transport.sector_turn(phase, IDENTITY)
        edge = tuple(sorted((path[source], path[target])))
        if edge not in transport.gateway.recoil.law.LABELLING:
            raise ValueError("Both routed layers must use native seams")
        clear_turn, marked_turn = transport.gateway.endpoint_turns(edge, sign)

        empty = transport.apply_at(empty, plate, target)
        np.testing.assert_allclose(empty, color_wave(shifted, clear), atol=TOL, rtol=0)
        empty = transport.native_contact(empty, slots, edge, sign)
        np.testing.assert_allclose(np.vdot(empty, empty), .5, atol=TOL, rtol=0)
        empty = sqrt(2) * remove_clear_turns(empty, clear_turn, slots)
        coefficients = (shifted + parity * shifted[swapped]) / sqrt(2)
        np.testing.assert_allclose(empty, color_wave(coefficients, clear), atol=TOL, rtol=0)

        occupied = transport.apply_at(occupied, plate, target)
        offered = transport.native_contact(occupied, slots, edge, sign)
        stayed = transport.marked_at(offered, source)
        moved = transport.marked_at(offered, target)
        np.testing.assert_allclose(offered, stayed + moved, atol=TOL, rtol=0)
        np.testing.assert_allclose(marked_turn.imag, 0., atol=TOL, rtol=0)
        marked_frame = marked_turn.real @ marked_frame
        for branch, site in ((stayed, source), (moved, target)):
            weight = transport.marked_weight(branch, site, marked_frame)
            np.testing.assert_allclose(weight, .25, atol=TOL, rtol=0)
        occupied = 2 * remove_clear_turns(moved, clear_turn, slots)

        records.append({"stage": stage, "lane": lane, "phases": angles.tolist(),
                        "before": before, "after": after})
        if stage % len(STEP_SLOTS) == 0:
            returns.append(marked_frame)
    np.testing.assert_allclose(returns[2], returns[1] @ returns[1], atol=TOL, rtol=0)
    return np.array(returns), records


def program(paths, hosts, sign):
    """Repeat the same selected native sign on every contact of a closed route.

    Returns are ordered by stop (input, one loop, two loops), then lane.
    Calibrations are ordered by booking and then lane. Each clear phase
    plate is set from the known empty reference and past signs alone.
    """
    hosts = np.asarray(hosts, dtype=float)
    if len(paths) != 2 or any(len(set(path)) != 3 for path in paths) or hosts.shape != (2, 3, 3):
        raise ValueError("Two paths with three distinct local ports and their clear triplets are required")
    if sign not in ("+", "-", "++", "--"):
        raise ValueError("The selected sign must be the same on both lanes")
    np.testing.assert_allclose(np.linalg.norm(hosts, axis=-1), 1., atol=TOL, rtol=0)
    left, right = (lane_program(path, lane_hosts, lane, sign[0])
                   for lane, (path, lane_hosts) in enumerate(zip(paths, hosts, strict=True)))
    returns = np.stack((left[0], right[0]), axis=1)
    calibrations = [entry for both in zip(left[1], right[1], strict=True) for entry in both]
    return returns, calibrations
