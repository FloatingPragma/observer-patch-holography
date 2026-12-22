"""Sufficient budgets for Arc and a binning replay of the original active reports."""

from fractions import Fraction
from math import isqrt

import numpy as np

from ..capacity.bound import ceilroot, exponent, upper
from . import law, receive, transit

CAP = 256
RANGE = 1 << 20
DIGITS = 12
BITS = (2 * RANGE * 2**DIGITS + 1).bit_length()  # includes both tails


def bounds(T, edges, pulse):
    """Quadrature and pointer bounds at every ideal partial layer, see MEMORY.md."""
    F = 6 * T * ceilroot(edges) + pulse
    U = 14 + 9 * T
    return 11 * F, 3 * F, 183 + 2 * T, 8 * U, 8 * U + 3


def budget(*, tracked=False):
    """Integer comparisons for all load paths through the cap on levels 0 to 3."""
    assert law.H == law.S == 1 / 3 and law.PULSE == 2**18
    edges, corners = 1920, 642
    reports = CAP * (3 * edges + 3 * corners)
    gates = reports + 1
    mx, mp, vx, vp, vr = bounds(CAP, edges, law.PULSE)
    shift = 0 if tracked else ceilroot(mx * mx + mp * mp)
    qubits = 22 if tracked else 44
    d = 1 << qubits
    b = min(256, exponent(isqrt(d) - shift, vx + vp + 1))
    trace = Fraction(2 * corners, 1 << min(256, d)) + Fraction(6 * gates, 1 << (b // 2))
    t = min(256, exponent(RANGE - mp, vr))
    tail = Fraction(2 * reports, 1 << t)
    assert trace < Fraction(1, 2**32) and tail < Fraction(1, 2**64)
    return dict(
        qubits=qubits,
        report_bits=BITS,
        gates=gates,
        pointers=reports,
        # One binary drive entry per site and pass for the specified pulse protocol.
        payload_bits=reports * BITS + gates + CAP * corners + 1,
        trace_upper=upper(trace),
        tail_upper=upper(tail),
        finite_reset_or_tail_upper=upper(trace / 2 + tail),
    )


def replay(level, seed):
    """Check the bins on actual reports without claiming to run the cutoff gates."""
    log, tape, _ = receive.both(seed)
    assert level == log["level"]
    T = log["passes"]
    if T > CAP:
        return dict(seed=seed, passes=T, timeout=True)
    J = receive.loads(log, tape)
    drive = tape["rate"][:, :, 3]
    target = np.zeros_like(drive)
    source = log["faces"][0][0]
    if T and level == 3:
        target[0, source] = law.PULSE
    np.testing.assert_array_equal(drive, target)
    y = (tape["lo"] + tape["hi"]) / 2
    contrast = (tape["lo"] - tape["hi"]) * (np.sqrt(law.S) / 2)
    columns = (y, contrast, tape["close"], tape["rate"][:, :, :3])
    tails = sum(int(np.count_nonzero((a < -RANGE) | (a >= RANGE))) for a in columns)
    reports = sum(a.size for a in columns)
    gates = reports - J.size + int(np.count_nonzero(J)) + int(np.count_nonzero(drive))
    centers = []
    for a in columns:
        idx = np.floor(a * 2**DIGITS)
        centers.append(
            (np.clip(idx, -RANGE * 2**DIGITS, RANGE * 2**DIGITS - 1) + 0.5) / 2**DIGITS
        )
    yc, dc, _, rates = centers
    offset = dc / np.sqrt(law.S)
    np.testing.assert_array_equal(yc + offset > yc - offset, tape["lo"] > tape["hi"])
    changed = stations = 0
    if level == 3:
        rounded = tape["rate"].copy()
        rounded[:, :, :3] = rates
        raw = transit.read_times(tape, source)
        binned = transit.read_times({"rate": rounded}, source)
        stations = len(raw)
        changed = sum(raw[i]["write"] != binned[i]["write"] for i in raw)
    return dict(
        seed=seed,
        passes=T,
        timeout=False,
        gates=gates,
        pointers=reports,
        payload_bits=reports * BITS + gates + drive.size + 1,
        tails=tails,
        stations=stations,
        changed_rate_crest_writes=changed,
    )


if __name__ == "__main__":
    import json

    print(
        json.dumps(
            dict(
                direct=budget(),
                tracked=budget(tracked=True),
                paths=[replay(*run) for run in law.RUNS],
            ),
            indent=2,
        )
    )
