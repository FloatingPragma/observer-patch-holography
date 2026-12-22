"""Local material time and interval arithmetic in signed radar coordinates."""

import math
from functools import cache

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...clock_readout import angle_read
from ...row_02.acquisition import analyzers, histogram, mode_frame, projector
from .rail import HORIZON, position

SHOTS = 2**27
COMPARISONS = 32768
ZERO = (0.0, 0.0)


def plus(a, b):
    return a[0] + b[0], a[1] + b[1]


def minus(a, b):
    return a[0] - b[1], a[1] - b[0]


def times(a, b):
    corners = [x * y for x in a for y in b]
    return min(corners), max(corners)


def divide(a, b):
    if b[0] <= 0:
        raise ValueError("unresolved positive denominator")
    return times(a, (1 / b[1], 1 / b[0]))


def intersects(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def midpoint(a):
    return sum(a) / 2


@cache
def meter(edge, s, on):
    axial, circular = mode_frame(edge, 0, s)
    source = projector((axial + circular) / math.sqrt(2))
    finish = law.channel(law.seam_kraus(edge, s if on else 0.0), source)
    return {
        k: [law.probability(finish, effect) for effect in analyzers(axial, circular, k)] for k in ("X", "Y")
    }


def hand_bank(frame, mode, path, s, low, high, rng):
    raw = []
    for t in range(low + 1, high + 1):
        station = path[len(path) // 2 + position(frame, t)]
        label = station % 12
        edge = next(e if e[0] == label else e[::-1] for e in law.LABELLING if label in e)
        on = mode != "four_in_five" or frame not in ("east", "west") or t % 5 != 0
        banks = {k: histogram(rng, p, SHOTS) for k, p in meter(edge, s, on).items()}
        raw.append(
            {
                "site": station,
                "clock_edge": edge,
                "active": on,
                "counts": {k: b["draws"] for k, b in banks.items()},
            }
        )
    return {"bounds": [low, high], "increments": raw}


def stamps(record):
    low, high = record["bounds"]
    if not low <= 0 <= high or high - low != len(record["increments"]):
        raise ValueError("incomplete clock prefix")
    increments = {
        k: angle_read({q: {"draws": c} for q, c in row["counts"].items()}, COMPARISONS)
        for k, row in enumerate(record["increments"], start=low + 1)
    }
    measured = {0: ZERO}
    for t in range(1, high + 1):
        measured[t] = plus(measured[t - 1], increments[t])
    for t in range(-1, low - 1, -1):
        measured[t] = minus(measured[t + 1], increments[t + 1])
    return measured


def read_event(hand, panel):
    """Decode an accepted two-way tag using the clocks and directed hop receipts alone."""
    sent, reflected, returned = panel["ordered_emission_bounce_receipt"]
    counts = np.asarray(panel["true_key_by_response_including_erasure"])
    if counts[0, 1] or counts[1, 0] or counts[0, 0] + counts[1, 1] == 0:
        raise ValueError("the two-way word does not identify this event")
    out, back = panel["out"], panel["back"]
    if len(out) != reflected - sent or len(back) != returned - reflected:
        raise ValueError("relay receipts do not span the clock appointments")
    if sent == returned:
        return hand[sent], hand[sent]
    links = [row["from_to"] for row in (*out, *back)]
    if any(left[1] != right[0] for left, right in zip(links, links[1:])):
        raise ValueError("disconnected directed relay receipts")
    direction = links[0][1] - links[0][0] if out else links[0][0] - links[0][1]
    if abs(direction) != 1 or any(
        row["from_to"][1] - row["from_to"][0] != sign
        for leg, sign in ((out, direction), (back, -direction))
        for row in leg
    ):
        raise ValueError("radar pulse reversed inside a leg")
    if direction > 0:
        return hand[sent], hand[returned]
    return hand[returned], hand[sent]


def radar_time(uv):
    return times((0.5, 0.5), plus(*uv))


def radar_position(uv):
    u, v = uv
    return times((0.5, 0.5), minus(v, u))


def clock_span(path, s, frame, mode, bounds, rng):
    low, high = min(0, *bounds), max(0, *bounds)
    if low < -HORIZON or high > HORIZON:
        raise ValueError("clock duration outside the registered calendar")
    return hand_bank(frame, mode, path, s, low, high, rng)
