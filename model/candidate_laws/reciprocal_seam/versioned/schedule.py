"""Replay a finite, precomputed packet assignment at each proved optimum."""

import numpy as np
from scipy.optimize import linear_sum_assignment

from .capacity import ABSENT


class CapacityExceeded(ValueError):
    """Some requested origin has no free position on an eligible ingress."""


def execute_schedule(peers, loads, receipts, capacity, *, preserve_ingress):
    """Use the archive as a timetable. Read packet values only from sender memory."""
    n = len(loads)
    if capacity < 0:
        raise ValueError("negative capacity")
    received = np.full((n, n), ABSENT, dtype=np.uint16)
    owners = np.arange(n)
    received[owners, owners] = loads * 4 + 3
    expected_times = np.where(receipts == ABSENT, -1, (receipts >> 4).astype(np.int32))
    for version in range(1, int(expected_times.max()) + 1):
        for owner in owners:
            requests = np.flatnonzero(expected_times[owner] == version)
            if not len(requests):
                continue
            slots = np.flatnonzero(peers[owner] >= 0)
            held = received[peers[owner, slots, None], requests]
            eligible = (held != ABSENT) & ((held >> 4) < version)
            if preserve_ingress:
                eligible &= slots[:, None] == (receipts[owner, requests] & 3)
            # Each physical slot has capacity interchangeable packet positions.
            positions = np.repeat(slots, capacity)
            allowed = np.repeat(eligible.T, capacity, axis=1)
            packets, assigned = linear_sum_assignment(~allowed)
            if len(packets) != len(requests) or not np.all(allowed[packets, assigned]):
                raise CapacityExceeded(f"packet capacity {capacity} exhausted at {owner}, version {version}")
            chosen = positions[assigned]
            origins = requests[packets]
            payload = received[peers[owner, chosen], origins] & 12
            received[owner, origins] = version * 16 + payload + chosen
    if preserve_ingress:
        match = np.array_equal(received, receipts)
    else:
        match = (np.array_equal(received == ABSENT, receipts == ABSENT)
                 and np.array_equal(received >> 2, receipts >> 2))
    if not match:
        raise ValueError("transport did not reproduce the requested first readings")
    return int(np.count_nonzero(received != receipts))
