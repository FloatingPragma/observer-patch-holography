"""What reaches observers outside a changed six-home region on Hinge Votes?"""

import numpy as np
from flint import arb, fmpq as Q
from ..hinge_ratio.phase import templates
from . import relay


def spread(x):
    return max(x) - min(x)


def ball(values):
    return np.array([arb(v, relay.EPS) for v in values], dtype=object)


def strength(z):
    # Three times the orthogonal projection square.
    diff = z - np.roll(z, 1)
    return sum(diff * diff)


def coefficient(s):
    return 2 / (3 + 2 * s * s)


def possibilities(one, two):
    """No clock, original launch, address or label goes into the comparison."""
    first = arb(one, 2 * relay.EPS)
    if not first > 0:
        raise ValueError("No reference signal")
    ratio = arb(two, 2 * relay.EPS) / first
    return [
        delta
        for delta, b in ((1, 2), (-1, 3))
        if ratio.contains(coefficient(1 + Q(delta, 3 * b * b)))
    ]


def calibrate(first):
    """The first incoming group away from the altered corner."""
    b = int(abs(first[0, 0]))
    signs = first[0] / b
    if b not in (2, 3) or np.any(first != first[:1]) or np.any(abs(signs) != 1):
        raise ValueError("Unresolved launch")
    return b, signs


def clock(first, second, alarm):
    """The caller supplies the first contrast record with its position hidden."""
    b, signs = calibrate(first)
    earlier = np.array(
        [Q(int((5 * v + Q(1, 2)).floor()), 5) for v in second[0]], dtype=object
    )
    if np.any(abs(second - earlier) > relay.EPS):
        raise ValueError("Corrupt calibration")
    factor = Q(2, b)
    quiet = templates(2 * signs, earlier * factor, 16) / factor
    unchanged = [k for k in range(3) if spread(alarm[:, k]) <= 2 * relay.EPS]
    if len(unchanged) != 2:
        raise ValueError("Expected one changed lane")
    return [
        j
        for j, row in enumerate(quiet, 1)
        if j >= 3 and np.all(abs(alarm[:, unchanged] - row[unchanged]) <= relay.EPS)
    ]


def next_spread(first, arrival, position):
    """At the front q is uniform here. The other incident words are still quiet."""
    b, signs = calibrate(first)
    second = 2 - signs * sum(signs) * Q(4, 5)
    quiet = templates(2 * signs, second, 16)[position - 1] * Q(b, 2)
    [k] = [k for k in range(3) if spread(arrival[:, k]) > 2 * relay.EPS]
    other = [j for j in range(3) if j != k]
    if np.any(abs(arrival[:, other] - quiet[other]) > relay.EPS):
        raise ValueError("Changed background")
    x = ball(arrival[:, k])
    s = 1 + (sum(x * x) - 3 * quiet[k] ** 2) / (15 * b * b)
    incident = arb(spread(arrival[:, k]), 2 * relay.EPS)
    return coefficient(s) * incident, incident * Q(2, 5), s


def edge_counts(incoming):
    """Three times the difference square on each received lane."""
    return ((incoming - np.roll(incoming, 1, axis=-2)) ** 2).sum(axis=-2)


def balances(s, seen):
    # All words here are received. The first launch is read at the peer.
    charge = edge_counts(seen)
    sent = charge[:, s.across, s.back]
    first = 5 * sent[0, :, 0]
    if np.any(sent[0] != sent[0, :, :1]):
        raise ValueError("Launch disagreement")
    return first, charge, first + (charge - sent).sum(axis=-1).cumsum(axis=0)


def boundary(s, homes, charge, initial):
    """Read the outgoing and incoming records only on the boundary of this set."""
    inside = np.zeros(len(s.homes), dtype=bool)
    inside[homes] = True
    h, k = np.nonzero(inside[:, None] & ~inside[s.across])
    outward = charge[:, s.across[h, k], s.back[h, k]]
    inward = charge[:, h, k]
    return initial + (inward - outward).sum(axis=1).cumsum(), outward
