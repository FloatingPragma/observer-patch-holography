"""Decode observer counts without access to the finite source eigenphases or profiles."""

from math import acos, asin, atan2, floor, hypot, log, pi, sin, sqrt

import numpy as np
from scipy.signal import find_peaks

from model.candidate_laws.interval_echo.openwave.row_30_native_wall.clocked_guard import (
    read,
)
from . import terms

Span = read.Span


class Refused(ValueError):
    """An acquisition cannot resolve the stated comparison."""


def require(condition, reason):
    if not condition:
        raise Refused(reason)


def verify_count_bank(counts, shots):
    require(counts.shape[-1] in (2, 4), "Incomplete outcome alphabet")
    require(
        np.issubdtype(counts.dtype, np.integer) and np.min(counts) >= 0, "Invalid count"
    )
    require(
        np.all(counts.sum(axis=-1) == shots), "Incorrect original-start denominator"
    )


def score(pairs):
    return (pairs.astype(np.int64) @ terms.SIGNS) / pairs.sum(axis=-1)


def confidence(shots):
    return sqrt(2 * log(2 * terms.FAMILY_LIMIT / terms.ALPHA) / shots)


def bench_phase(pair, reverse=False):
    x, y = score(pair)
    if reverse:
        y = -y
    error = confidence(terms.HELD_SHOTS) + terms.BENCH_ERROR
    require(hypot(x, y) > 2 * error, "Local phase bench had no contrast")
    return Span.about(atan2(y, x), asin(sqrt(2) * error / hypot(x, y)))


def bench(bank):
    for name, shots in (
        ("coupling", terms.HELD_SHOTS),
        ("clock", terms.HELD_SHOTS),
        ("ruler", terms.RULER_SHOTS),
        ("handoff", terms.HELD_SHOTS),
    ):
        verify_count_bank(bank[name], shots)
    a = bench_phase(bank["coupling"][:2], reverse=True)
    b = bench_phase(bank["coupling"][2:])
    phases = tuple(bench_phase(row, reverse=True) for row in bank["clock"])
    time = Span(0, 0)
    for count, phase in zip((1, 4, 4, 8), phases, strict=True):
        time = time + phase.scale(count)
    require(a.lo > 0 and b.lo > 0 and time.lo > 6, "Invalid independent phase or clock")
    arrivals = bank["ruler"][:, :, 1] / terms.RULER_SHOTS
    ruler_minimum = float(np.min(arrivals[:, 0] - arrivals[:, 1]))
    require(
        ruler_minimum > confidence(terms.RULER_SHOTS), "Native ruler did not transfer"
    )
    handoff = score(bank["handoff"])
    allowance = confidence(terms.HELD_SHOTS) + terms.BENCH_ERROR
    transport = float(np.max(abs(handoff[0])) - allowance)
    require(transport > 0.01, "The moving arm lost the observed handoff")
    require(np.max(abs(handoff[1])) <= allowance, "A closed handoff was detected")
    return {
        "angles": (a, b),
        "clock": time,
        "transport_lower": transport,
        "ruler_minimum": ruler_minimum,
        "counted_contacts": len(arrivals),
    }


def scout(counts, n):
    verify_count_bank(counts, terms.SCOUT_SHOTS)
    require(counts.shape == (terms.SCOUT_STEPS, 4), "Wrong scout appointments")
    window = np.hanning(len(counts))
    size = 16 * len(counts)
    spectrum = 2 * abs(np.fft.rfft(score(counts) * window, n=size)) / window.sum()
    peaks, _ = find_peaks(spectrum, height=0.30 / n, prominence=0.25 / n)
    peaks = peaks[(peaks > 8) & (peaks < size * terms.SCOUT_STEP * 0.28 / (2 * pi))]
    left, middle, right = np.log(spectrum[np.array([peaks - 1, peaks, peaks + 1])])
    indices = peaks + (left - right) / (2 * (left + right - 2 * middle))
    return indices * 2 * pi / (size * terms.SCOUT_STEP)


def scout_band(calibration, arm):
    a, b = calibration["angles"]
    gap = a - b
    return max(0.0, gap.lo + 0.0002 / arm.scale), min(0.25, gap.hi + 0.08 / arm.scale)


def select_scout(bank, calibration, arm):
    phases = scout(bank, arm.dimers)
    if arm.kind == "reference":
        require(len(phases) >= 5, "Both independent reference lines are required")
        selected = [(rank, phases[rank - 1]) for rank in (4, 5)]
    else:
        lo, hi = scout_band(calibration, arm)
        selected = [
            (rank, tag) for rank, tag in enumerate(phases, start=1) if lo <= tag <= hi
        ]
    return phases, selected


def center_index(counts, n):
    verify_count_bank(counts, terms.HELD_SHOTS)
    require(counts.shape == (terms.GRID, 4), "Incomplete centering grid")
    expectations = score(counts)
    selected = int(np.argmax(expectations))
    require(
        expectations[selected] - confidence(terms.HELD_SHOTS) > 0.08 / n,
        "The independent centering scan has inadequate isolated contrast",
    )
    return selected


def interval_acos(ratio, width, divisor):
    require(
        ratio - width < 1 and ratio + width > -1,
        "Phase ratio is outside the cosine domain",
    )
    return Span(
        acos(min(1.0, ratio + width)) / divisor,
        acos(max(-1.0, ratio - width)) / divisor,
    )


def exponent_lag(tag):
    lag = floor(pi / (2 * tag))
    if not pi / 4 < lag * (tag - float(terms.TAG_HALF_WIDTH)):
        raise Refused("The lowered time branch is unresolved")
    if not lag * (tag + float(terms.TAG_HALF_WIDTH)) < 3 * pi / 4:
        raise Refused("The upper time branch is unresolved")
    return lag


def clock_phase(counts, lag, tag, off):
    verify_count_bank(counts, terms.HELD_SHOTS)
    spread = confidence(terms.HELD_SHOTS) + terms.SIGNED_SOURCE_ERROR
    radius = float(terms.TAG_HALF_WIDTH)
    early, later = [Span.about(mean, spread) for mean in score(counts)]
    require(early.lo > 0, "The independent time bank has zero anchor")
    quotient = later / early
    uncertainty = (quotient.hi - quotient.lo) / 2 + 2 * off / early.lo
    phase = interval_acos((quotient.hi + quotient.lo) / 2, uncertainty, lag)
    require(
        phase.intersects(Span(tag - radius, tag + radius)),
        "Held phase missed its isolated scout tag",
    )
    return phase


def spatial_stencil(raw, n, parity, stride, off):
    verify_count_bank(raw, terms.HELD_SHOTS)
    require(raw.shape == (2 * n, 16, 4), "Spatial output has incomplete quadratures")
    gauge = np.where(np.arange(n) % 2 == 0, 1, -1)
    frame = score(raw).reshape(n, 2, 16) * gauge[:, None, None]
    frame *= gauge[terms.sender_columns(n) // 2]
    sites = np.arange(stride, n - stride)
    sites = sites[sites % 2 == parity]
    x = frame[sites]
    y = (frame[sites - stride] + frame[sites + stride]) / 2
    norm = float(np.sum(x**2))
    require(norm > 1 / (512 * n), "The interior spatial contrast is unresolved")
    error = confidence(terms.HELD_SHOTS) + terms.SIGNED_SOURCE_ERROR + off
    ratio = float(np.sum(x * y) / norm)
    width = 2 * error * float(np.sum(abs(x))) / norm + read.ROUNDING
    return interval_acos(ratio, width, stride)


def line_read(tapes, n, tag, time, off):
    pick = center_index(tapes["centering"], n)
    theta = clock_phase(tapes["time"], exponent_lag(tag), tag, off)
    readings = []
    for parity, key in enumerate(("even", "odd")):
        broad = spatial_stencil(tapes[key], n, parity, 1, off)
        if broad.hi < pi / 8:
            sharp = spatial_stencil(tapes[key], n, parity, 8, off)
            require(
                broad.intersects(sharp),
                "Eight-dimer alias has the wrong nearest-neighbor phase",
            )
            readings.append(sharp)
        else:
            readings.append(broad)
    left, right = readings
    require(left.intersects(right), "Separate even and odd spatial banks disagree")
    q = Span(max(left.lo, right.lo), min(left.hi, right.hi))
    require(q.lo > 0, "Ordinary spatial wave number is unresolved")
    return {
        "k": q,
        "omega": theta / time,
        "theta": theta,
        "grid_index": pick,
        "spatial_banks": readings,
    }


def speed_weight(line, angles):
    delta = angles[0] - angles[1]
    require(
        delta.lo <= 0 <= delta.hi, "The independent critical rotation gap is nonzero"
    )
    unknown_gap = max(-delta.lo, delta.hi)
    numerator = line["theta"].half().sine().square() - Span(
        0, sin(unknown_gap / 2) ** 2
    )
    return numerator / line["k"].half().sine().square()


def contains_window(k, limits):
    return limits[0] <= k.lo <= k.hi <= limits[1]
