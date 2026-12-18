"""Finite budget and crossing replay for the active five-reply series only."""

import json
from fractions import Fraction
from math import floor, isqrt
from pathlib import Path

import numpy as np

from ..capacity.bound import ceilroot, exponent, upper
from . import law, radar, receive, series
from .arc_memory import CAP, DIGITS, bounds

E, N = 1920, 642
QUBITS = 54
RADIUS = 1 << 25
FINE = 48


def bits(digits):
    return (2 * RADIUS * 2**digits + 1).bit_length()


def payload(passes, reports, gates):
    fine_reports = 4 * passes
    return (
        (reports - fine_reports) * bits(DIGITS)
        + fine_reports * bits(FINE)
        + gates
        + 3 * N * passes
        + 1
    )


def budget():
    """All discrete load paths on the same enrollment, through 256 commits."""
    assert law.S == law.H == 1 / 3 and len(set(series.SEND)) == len(series.SEND) == 5
    shots = len(series.SEND)
    pulse = abs(law.PULSE) + 2 * shots * (abs(radar.OUT) + abs(radar.BACK))
    reports = CAP * (3 * E + 3 * N)
    gates = reports + 1 + 4 * shots
    mx, mp, vx, vp, vr = bounds(CAP, E, pulse)
    d = 1 << QUBITS
    shift = ceilroot(mx**2 + mp**2)
    b = min(384, exponent(isqrt(d) - shift, vx + vp + 1))
    t = min(384, exponent(RADIUS - mp, vr))
    schedules = (CAP + 1) ** shots
    trace = schedules * (
        Fraction(2 * N, 1 << min(384, d)) + Fraction(6 * gates, 1 << (b // 2))
    )
    tails = schedules * Fraction(2 * reports, 1 << t)
    # First differing decision in a coupled pair of ideal policies.
    crossing = Fraction(2 * CAP, 1 << FINE)
    tv = trace / 2 + tails + crossing
    return dict(
        qubits_per_corner=QUBITS,
        schedules_upper=schedules,
        drive_norm_sum_upper=pulse,
        pointer_bits=bits(DIGITS),
        trigger_bits=bits(FINE),
        gates=gates,
        pointers=reports,
        payload_bits=payload(CAP, reports, gates),
        binned_policy_trace_upper=upper(trace),
        ideal_tail_upper=upper(tails),
        finite_reset_or_tail_upper=upper(trace / 2 + tails),
        analog_policy_record_tv_upper=upper(tv),
    )


def center(x):
    """Exact fine midpoint, with two tail codes represented by ±R."""
    if x < -RADIUS:
        return -RADIUS
    if x >= RADIUS:
        return RADIUS
    index = floor(x * (1 << FINE))
    return Fraction(2 * index + 1, 1 << (FINE + 1))


def crossings(first, second, name, threshold, *, binned):
    """Filter archived binary64 dyadics exactly, before taking a difference."""
    pilot = [Fraction(float(v)) for v in series.template(name)]
    hits, margins = [], []
    for n, (u, v) in enumerate(zip(first, second, strict=True), 1):
        x, y = Fraction(float(u)), Fraction(float(v))
        if binned:
            x, y = center(x), center(y)
        predicted = sum(pilot[n - c - 1] for c in hits if n - c <= len(pilot))
        gap = abs(x - y - predicted) - threshold
        if gap >= 0:
            hits.append(n)
        margins.append(abs(gap))
    return hits, float(min(margins))


def replay():
    """Recheck delivered ideal reports. No cutoff gates are simulated here."""
    log, tape, home = receive.load(series.SEED, folder=series.DIRECTORY)
    relay = receive.load(series.SEED, radar.B, folder=series.DIRECTORY)[2]
    saved = json.loads(Path(series.__file__).with_suffix(".json").read_text())["active"]
    assert home["active_sha256"] == relay["active_sha256"]
    assert saved["receipts"] == dict(home=home, relay=relay)
    T = log["passes"]
    assert log["level"] == 3 and T == saved["passes"] <= CAP
    gains = receive.loads(log, tape)
    clock, a, d = log["faces"][0]
    b, c = log["faces"][radar.B][:2]
    assert len({clock, a, d, b, c}) == 5
    rate, drive = tape["rate"][:, :, 1], tape["rate"][:, :, 3]
    assert rate.shape == (T, N) and gains.shape == (T, E)
    result = {}
    for key, name, i, j, threshold in (
        ("receive", "rx", b, c, radar.TRIGGER),
        ("back", "tx", a, d, radar.RETURN),
    ):
        args = rate[:, i], rate[:, j], name, threshold
        raw, margin = crossings(*args, binned=False)
        hits, _ = crossings(*args, binned=True)
        assert saved[key] == raw == hits
        result[key] = hits
        result[key + "_min_margin"] = margin

    # A crossing on commit n can only cause a drive in the next row.
    expected = np.zeros_like(drive)
    if series.OFFSET < T:
        expected[series.OFFSET, clock] = law.PULSE
    for age in series.SEND:
        k = series.OFFSET + age
        if k < T:
            expected[k, a], expected[k, d] = radar.OUT, -radar.OUT
    for hit in result["receive"][: len(series.SEND)]:
        if hit < T:
            expected[hit, b], expected[hit, c] = radar.BACK, -radar.BACK
    np.testing.assert_array_equal(drive, expected)

    y = (tape["lo"] + tape["hi"]) / 2
    split = (tape["lo"] - tape["hi"]) * (np.sqrt(law.S) / 2)
    np.testing.assert_array_equal(
        np.floor(split * 2**DIGITS) >= 0, tape["lo"] > tape["hi"]
    )
    columns = (y, split, tape["close"], tape["rate"][:, :, :3])
    assert all(np.isfinite(col).all() for col in columns)
    tails = sum(
        int(np.count_nonzero((col < -RADIUS) | (col >= RADIUS))) for col in columns
    )
    reports = sum(col.size for col in columns)
    gates = (
        reports
        - gains.size
        + int(np.count_nonzero(gains))
        + int(np.count_nonzero(drive))
    )
    return dict(
        seed=series.SEED,
        passes=T,
        active_sha256=home["active_sha256"],
        tails=tails,
        pointers=reports,
        gates=gates,
        payload_bits=payload(T, reports, gates),
        **result,
    )


if __name__ == "__main__":
    print(json.dumps(dict(budget=budget(), active=replay()), indent=2))
