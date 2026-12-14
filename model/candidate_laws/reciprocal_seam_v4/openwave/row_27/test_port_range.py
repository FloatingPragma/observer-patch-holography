"""Independent native launch thresholds and contact-clock invariance."""

from fractions import Fraction as F
from itertools import product
import json

import numpy as np

from . import crossed_echo as e
from ..row_26.test_contact_clock import native

DATA = json.loads(e.OUT.read_bytes())


def test_consecutive_launch_phases():
    """All four distances from both origins, no relay or earlier stop."""
    turns = native()
    rho = e.inputs()["R"]
    f = turns[1] @ turns[0]
    assert abs(f @ rho @ f.conj().T - rho).max() < 1e-13
    for age in (0, 1):
        for side, sender in enumerate((0, 4)):
            diff = e.r.replace(rho, sender, e.TAG - e.r.MIXED)
            for elapsed in range(1, 6):
                u = turns[(age + elapsed - 1) % 2]
                diff = u @ diff @ u.conj().T
                for d in range(1, 5):
                    receiver = abs(sender - d)
                    contrast = diff.diagonal()[e.HIT[receiver]].real.sum()
                    first = d + (age != side)
                    if elapsed < first:
                        assert abs(contrast) < 1e-13
                    if elapsed == first:
                        rates = DATA["trials"]["R"][side][d - 1]
                        measured = (rates[1][0] - rates[0][0]) / e.UNIT
                        assert measured > 0.04145 and abs(contrast - measured) < 1.1e-10
        rho = turns[age] @ rho @ turns[age].conj().T


def test_three_and_four_count_constraints():
    # At two opposite three-count misses the middle epoch and rate cancel.
    # One chain starts at 291(0), the other at 480(1).
    for offset, t0, t4 in product((F(-1, 4), 0, F(1, 3)), (F(4, 5), 1), (1, F(6, 5))):
        first = offset + 3 * t4
        second = 6 * t0 - offset - 3 * t4
        assert first + second == 6 * t0
        assert (4 * t0 - offset - t4) + (offset + 7 * t4 - 4 * t0) == 6 * t4
    assert (6 - F(57, 10)) / 8 == F(3, 80) > F(36, 1000)
    # Only opening-to-opening comparisons. At equal epochs and rates, all
    # tested launch gaps below four are odd. Opposite-end gaps above are at
    # least five. The actual fourth record is independently positive.
    for n in range(1, 16, 2):
        assert (n >= 4) == (n >= 4 * F(7, 8))
    # For one common gap-to-time calibration, both one-count directions
    # cross an active pair, and neither crosses it one visit later.
    for t0, t1, beta in product((F(5, 6), 1), (F(7, 6), 1), (0, F(1, 8))):
        active = (beta + t1, t0 - beta)
        idle = (beta + 2 * t1 - t0, 2 * t0 - beta - t1)
        assert max(idle) >= sum(idle) / 2 == sum(active) / 2 >= min(active)


def test_hidden_storage_keeps_the_controlled_gate():
    # Full complex operator equality, retaining a controlled phase between
    # the no-operation arm and the exchange arm. No measurement or cloning
    # during transfer. The check uses the same positive pulse in both charts.
    from scipy.linalg import expm

    swap = np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()]
    p = (np.eye(9) - swap) / 2
    h = 8 * np.pi * p / 2
    for z in (F(1, 100), F(3, 4)):
        active = F(1, 8)
        buffer = (1 - active - z) / 2
        assert buffer >= 0 and 2 * buffer + z + active == 1
        # Fixed gate rate throughout its exposure. The coherent identity
        # ports and straight flights can have one common colour frequency.
        for rate in (0.0, 0.327):
            out = np.exp(-1j * rate * float(z / 2 + buffer)) * np.eye(9)
            flight = out @ expm(-1j * float(active) * (h + rate * np.eye(9))) @ out
            assert (
                abs(flight - np.exp(-1j * rate) * (np.eye(9) - (1 + 1j) * p)).max()
                < 2e-14
            )
