"""Authenticated two-rail comparison words, physical endpoints and receiver meetings."""

from itertools import pairwise

import numpy as np

from model.executable_model import federation
from ...row_22.colour_clock import farthest_path

SPEEDS = {"home": (0, 1), "east": (3, 5), "west": (-3, 5), "slow_east": (1, 3), "slow_west": (-1, 3)}
HORIZON = 48
BANK = 12
STARTS = 2**12


def geodesic():
    board = federation(2)
    path = farthest_path(board)
    if len(path) != 65 or any(b not in board.neighbours[a] for a, b in pairwise(path)):
        raise ValueError("registered 320-cell route changed")
    return path


def position(frame, time):
    distance, cycle = SPEEDS[frame]
    # Reflect the staircase exactly when changing its direction.
    return (1 if distance >= 0 else -1) * (time * abs(distance) // cycle)


def meetings(frame, event):
    """Find directed null paths to the event by intersecting the actual itinerary."""
    t, x = event
    cycle = SPEEDS[frame][1]
    eligible = (
        range(-HORIZON, HORIZON + 1, cycle)
        if HORIZON % cycle == 0
        else range(-(HORIZON // cycle) * cycle, (HORIZON // cycle) * cycle + 1, cycle)
    )
    hits = []
    for direction in (1, -1):
        matches = [k for k in eligible if x - position(frame, k) == direction * (t - k)]
        if len(matches) != 1:
            raise ValueError(f"unreadable event {event} from {frame} in direction {direction}")
        hits.append(matches[0])
    return tuple(hits)


def positions_between(left, right):
    if left == right:
        return [left]
    direction = 1 if right > left else -1
    return list(range(left, right + direction, direction))


def decode_rails(zero_minus, one_minus):
    """Decode only the published signs, retaining ambiguous or blank words as erasures."""
    return np.select(
        ((zero_minus > 0) & (one_minus == 0), (zero_minus == 0) & (one_minus > 0)), (0, 1), default=-1
    )


def light_route(frame, event):
    u, v = meetings(frame, event)
    launch, returned = sorted((u, v))
    left = positions_between(position(frame, launch), event[1])
    right = positions_between(event[1], position(frame, returned))
    if len(left) - 1 != event[0] - launch or len(right) - 1 != returned - event[0]:
        raise ArithmeticError("light path length and physical meeting disagree")
    return u, v, left, right


def pass_word(bits, valid, points, rng, *, cut=False, raw=False):
    """One live bank on each next contact, with a positive/zero rail for each payload."""
    # Born weight of the antisymmetric SWAP projector on the two supplied stocks.
    ref, orth = np.eye(6)[:2]
    p_minus = (1 - abs(np.vdot(ref, orth)) ** 2) / 2
    steps = []
    for a, b in pairwise(points):
        if a == b:  # A local retained word does not need a transmission.
            continue
        if abs(b - a) != 1:
            raise ValueError("a relay attempted to skip a directed native seam")
        active = np.flatnonzero(valid)
        crosses = rng.binomial(BANK, 0 if cut else p_minus, len(active))
        zero_rail = np.where(bits[active] == 0, crosses, 0)
        one_rail = np.where(bits[active] == 1, crosses, 0)
        decoded = decode_rails(zero_rail, one_rail)
        erased = decoded == -1
        table = [
            [int(np.sum(erased & (bits[active] == bit))), int(np.sum(~erased & (bits[active] == bit)))]
            for bit in (0, 1)
        ]
        row = {"from_to": [a, b], "erasures_and_receipts_by_bit": table}
        if raw:
            row["cross_minus_counts_on_bright_rail"] = np.bincount(crosses, minlength=BANK + 1).tolist()
        steps.append(row)
        bits[active[~erased]] = decoded[~erased]
        valid[active[erased]] = False
    return steps


def echoes(event, frames, rng, *, source=None, observers=None, cut=False, raw=False):
    """Every chart meets the same private-tagged station event on shared trial numbers."""
    keys, mirror = source if source is not None else (rng.integers(0, 2, STARTS), np.ones(STARTS, bool))
    complete = np.ones(STARTS, bool)
    panels = {}
    for frame in frames:
        challenge = rng.integers(0, 2, STARTS)
        message = challenge.copy()
        u, v, outgoing, returning = light_route(frame, event)
        hold = np.ones(STARTS, bool) if observers is None else observers[frame][min(u, v)].copy()
        available = int(hold.sum())
        out = pass_word(message, hold, outgoing, rng, cut=cut, raw=raw)
        arrived = hold.copy()
        hold &= mirror
        answered = int(hold.sum())
        reply = message ^ keys
        back = pass_word(reply, hold, returning, rng, cut=cut, raw=raw)
        if observers is not None:
            hold &= observers[frame][max(u, v)]
        # Codes are 0 or 1 for the recovered tag, 2 for an erased round trip.
        decoded = np.where(hold, challenge ^ reply, 2)
        joint = np.bincount(3 * keys + decoded, minlength=6).reshape(2, 3)
        panels[frame] = {
            "u_post": u,
            "v_post": v,
            "ordered_emission_bounce_receipt": [min(u, v), event[0], max(u, v)],
            "out": out,
            "back": back,
            "observer_at_emission": available,
            "arrived_at_event": int(arrived.sum()),
            "available_replies": answered,
            "true_key_by_response_including_erasure": joint.tolist(),
        }
        complete &= hold
    return {"event_time_position": event, "panels": panels, "all_chart_keys": int(complete.sum())}


def carry_token(frame, start, stop, rng, *, offset=0):
    """A separate named bit travels along the designated observer or rod worldline."""
    bits = rng.integers(0, 2, STARTS)
    valid = np.ones(STARTS, bool)
    positions = [position(frame, t) + offset for t in range(start, stop + 1)]
    history, steps = {start: valid.copy()}, []
    for time, edge in enumerate(pairwise(positions), start + 1):
        steps.extend(pass_word(bits, valid, edge, rng))
        history[time] = valid.copy()
    record = {
        "bounds": [start, stop],
        "positions": positions,
        "steps": steps,
        "valid": int(valid.sum()),
        "starts": STARTS,
        "enrolled_tokens_by_bit": np.bincount(bits, minlength=2).tolist(),
    }
    return record, bits, history
