"""Exact marked-sector position transfer on complete native comparison histories."""

from functools import cache
from hashlib import sha256
from itertools import product
import math

import numpy as np

from model.executable_model.carrier import federation
from model.experiments.mamenas_visser_formation.deep import schedule
from ..native_record.routing import owner_ring

CUTS = {"launch": 0, "first": 1, "second": 2, "forward": 34, "reverse": 68}


def examined_edges(grouping):
    return (np.concatenate([item[2] for item in grouping]),
            np.concatenate([item[3] for item in grouping]))


@cache
def transport(level):
    board = federation(level)
    owners = owner_ring(board, 8 << level)
    n = len(owners)
    rails = np.array([[12 * j, 12 * j + 1] for j in owners])
    groups, _ = schedule(board)
    inside, gateway = groups[:-1], groups[-1]
    calendar = inside + [gateway] * 4 + list(reversed(inside)) + [gateway] * 4
    if calendar[0][0][:2] != (0, 1):
        raise ValueError("the two launch rails must meet the actual first comparison")
    # A column conditions on the discovered owner; both terminal rail records
    # have probability 1/2. The mark always occupies exactly one physical site.
    counts = np.zeros((board.n, n), dtype=object)
    counts[rails[:, 0], np.arange(n)] = 1
    counts[rails[:, 1], np.arange(n)] = 1
    denominator = 2
    result = {}
    for t, group in enumerate(calendar, start=1):
        if t > 1:
            a, b = examined_edges(group)
            if len(np.unique(np.r_[a, b])) != 2 * len(a):
                raise ValueError("a simultaneous comparison group has repeated endpoints")
            combined = counts[a] + counts[b]
            counts *= 2
            counts[a] = combined
            counts[b] = combined
            denominator *= 2
        if t in CUTS.values():
            if any(v != denominator for v in counts.sum(axis=0)):
                raise ValueError("a marked-sector trajectory disappeared")
            result[t] = (counts.copy(), denominator)
    return board, owners, rails, result


def kernel_hash(counts, denominator):
    nbytes = (denominator.bit_length() + 7) // 8
    header = f"{counts.shape[0]}x{counts.shape[1]}/{denominator}\n".encode()
    digest = sha256(header)
    for value in counts.flat:
        digest.update(int(value).to_bytes(nbytes, "little"))
    return digest.hexdigest()


def reported_phase(rails, arrivals, winding):
    n = len(rails)
    q = 2 * math.pi * winding / n
    positions = (arrivals[rails[:, 0]] + arrivals[rails[:, 1]]) / n
    phases = np.exp(1j * q * np.arange(n))
    return float(positions.sum()), np.vdot(phases, positions @ phases)


def discovery(n, phi, changed):
    """Self-minus flags, AB sign, and recorded side of the discovered sector."""
    result = []
    self_minus = (1 / (2 * n)) * (1 - 1 / (2 * n))
    for aa, bb, sign, rail in product((0, 1), (0, 1), (1, -1), (0, 1)):
        self_prob = math.prod(self_minus if bit else 1 - self_minus for bit in (aa, bb))
        response = (2 * rail - 1) * math.sin(phi) if changed else math.cos(phi)
        result.append(self_prob * (1 + sign * response) / 4)
    return result
