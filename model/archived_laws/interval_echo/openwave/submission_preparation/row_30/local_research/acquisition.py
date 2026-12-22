"""Independent time and spatial counts on new development prism guides."""

from dataclasses import dataclass
from fractions import Fraction
from math import acos, asin, atan2, cos, hypot, log, pi, sin, sqrt

import numpy as np

from confirmation import finite_source as source, pipeline as predecessor, reader, terms

Span = reader.Span
HELD = 2**56
ALPHA = 0.01
FAMILY = 2**25
SOURCE_ERROR = terms.SIGNED_SOURCE_ERROR
BASE_MU = Fraction(1, 16)
SHORT = (4, 5, 6, 7, 8, 9, 10, 12, 14, 16)
LONG = (6, 8, 10, 12, 14, 16, 18, 21, 24, 27)
COLUMNS = 6


@dataclass(frozen=True)
class Arm:
    key: str
    scale: int
    dimers: int
    scheduled_macro_gap: Fraction
    ranks: tuple
    index: int
    coefficient: Fraction = terms.C

    @property
    def duty(self):
        return 1 - self.scheduled_macro_gap / (self.scale * terms.A)

    @property
    def link_angle(self):
        return terms.A * self.duty * self.coefficient / terms.C

    @property
    def stride(self):
        return max(4, 2 * self.scale)


def arms():
    def scheduled(scale):
        return BASE_MU * (1 + Fraction(1, 4 * (scale + 1)))

    return (
        Arm("critical_80", 1, 80, Fraction(0), (4, 5), 0),
        Arm("ramp_320", 5, 320, scheduled(5), SHORT, 1),
        Arm("ramp_768", 8, 768, scheduled(8), LONG, 2),
        Arm("oscillating_320", 5, 320, Fraction(1, 20), SHORT, 3),
        Arm("oscillating_768", 8, 768, Fraction(3, 40), LONG, 4),
        Arm(
            "reduced_unlike_320",
            5,
            320,
            scheduled(5),
            SHORT,
            5,
            terms.C * Fraction(3, 4),
        ),
    )


def confidence(trials):
    return sqrt(2 * log(2 * FAMILY / ALPHA) / trials)


def signs(counts):
    reader.verify_count_bank(counts, HELD)
    return (counts.astype(np.int64) @ terms.SIGNS) / HELD


def rng(arm, bank):
    return np.random.default_rng(18307480 + 10000 * arm.index + bank)


def scout_mean(spectrum):
    phases = spectrum.nominal
    assert len(phases) <= 768 and np.max(phases) < 0.25
    values = np.empty(terms.SCOUT_STEPS)
    for begin in range(0, len(values), 1024):
        steps = terms.SCOUT_STEP * np.arange(begin, min(begin + 1024, len(values)))
        values[begin : begin + len(steps)] = source.reduced_cosine(
            steps[:, None] * phases
        ).mean(axis=1)
    # Extends the existing signed-source budget. A sum of 768 finite
    # binary64 terms and the small polynomial evaluate below the same 2^-40 pad.
    assert 5 * 2**-35 + 2**-40 < SOURCE_ERROR
    return np.clip(values, -1, 1)


def geometry(arm):
    sites = np.arange(1, 4)
    return np.array(
        [2 * (j * arm.dimers // 7) + basis for j in sites for basis in (0, 1)]
    )


def spatial_appointments(arm, parity):
    stride = arm.stride
    # Even stride and preserved parity allow a shared recurrences stencil.
    first = stride + parity
    last = (arm.dimers - 1 - stride - first) // 2
    release = first + 2 * (np.arange(16) * last // 15)
    assert len(set(release)) == 16
    return release[:, None] + np.array((0, -1, 1, -stride, stride))


def calibrating_counts(arm, spectrum):
    local = predecessor.local
    _, ports, degrees = predecessor.refinement.prism(arm.dimers)
    panel = local.Panel(
        arm.dimers, arm.key, float(arm.duty), float(arm.coefficient), ()
    )
    a, b = map(float, (terms.A, arm.link_angle))
    rotation = local.recurrence.heisenberg(arm.dimers, a, b)
    local.column_audit(degrees, panel, rotation)
    predecessor.audit_open_action(arm)
    raw_angles = local.paired_rows(degrees, panel)
    np.testing.assert_allclose(
        raw_angles @ terms.SIGNS,
        [cos(a), -sin(a), cos(b), sin(b)],
        atol=terms.BENCH_ERROR,
        rtol=0,
    )
    raw_clocks = local.clock_rows(degrees, panel)
    expected = np.array(
        [[cos(dwell), -sin(dwell)] for _, _, dwell in local.preparation(panel.duty)]
    )
    np.testing.assert_allclose(
        raw_clocks @ terms.SIGNS, expected, atol=terms.BENCH_ERROR, rtol=0
    )
    center = 2 * (arm.dimers // 2)
    transfer = np.stack(
        (rotation[center + 2 : center + 4, center : center + 2], np.zeros((2, 2)))
    )
    draw = predecessor.sign_counts
    return {
        "angles": rng(arm, 0).multinomial(HELD, raw_angles),
        "clock": rng(arm, 1).multinomial(HELD, raw_clocks),
        "ruler": local.ruler_rows(ports, degrees, rng(arm, 2)),
        "handoff": draw(transfer, HELD, rng(arm, 3)),
        "scout": draw(scout_mean(spectrum), terms.SCOUT_SHOTS, rng(arm, 4)).astype(
            np.uint32
        ),
    }


def packet(arm, spectrum, rank, raw_tag, mode):
    phase = spectrum.modes[mode].phase
    weights = [
        source.filtered_weight(phase, center) for center in source.grid_centers(raw_tag)
    ]
    means = [source.center(weight / arm.dimers, 2**-44) for weight in weights]
    rng_shift = 100 * rank
    draw = predecessor.sign_counts
    raw = {"centering": draw(means, HELD, rng(arm, rng_shift + 5))}
    selected = int(np.argmax(signs(raw["centering"])))
    if signs(raw["centering"])[selected] - confidence(HELD) <= 0.08 / arm.dimers:
        return raw, "The independent centering bank has insufficient weight"
    lag = reader.exponent_lag(raw_tag)
    weight = weights[selected]
    ideal_time = [
        source.center(y, 2**-44)
        for y in (weight / arm.dimers, weight * source.iv.cos(lag * phase) / arm.dimers)
    ]
    raw["time"] = draw(ideal_time, HELD, rng(arm, rng_shift + 6))
    frame = source.center(weight, 2**-44) * spectrum.projector(mode, geometry(arm))
    frame = frame.reshape(arm.dimers, 2, COLUMNS)
    for parity, key in enumerate(("even", "odd")):
        raw[key] = draw(
            frame[spatial_appointments(arm, parity)],
            HELD,
            rng(arm, rng_shift + 7 + parity),
        )
    return raw, None


def acquire_arm(arm):
    spectrum = source.Spectrum(arm.dimers, terms.A, arm.link_angle)
    counts = calibrating_counts(arm, spectrum)
    tags = reader.scout(counts["scout"], arm.dimers)
    used = set()
    refusals = {}
    for rank in arm.ranks:
        if rank > len(tags):
            refusals[str(rank)] = "The indicated temporal scout ordinal is absent"
            continue
        tag = tags[rank - 1]
        mode = spectrum.isolate(tag)
        if mode is None or mode in used:
            refusals[str(rank)] = (
                "The finite source cannot isolate a unique phase in this tag"
            )
            continue
        used.add(mode)
        try:
            selected, why = packet(arm, spectrum, rank, tag, mode)
        except reader.Refused as exc:
            refusals[str(rank)] = str(exc)
            continue
        for name, raw in selected.items():
            counts[f"{rank}_{name}"] = raw
        if why is not None:
            refusals[str(rank)] = why
    return counts, refusals


def phase_pair(pair, reverse=False):
    x, y = signs(pair)
    error = confidence(HELD) + terms.BENCH_ERROR
    reader.require(hypot(x, y) > 2 * error, "Isolated sign bench loses contrast")
    return Span.about(
        atan2(-y if reverse else y, x), asin(sqrt(2) * error / hypot(x, y))
    )


def calibration(counts, arm):
    a = phase_pair(counts["angles"][:2], reverse=True)
    b = phase_pair(counts["angles"][2:])
    time = Span(0, 0)
    for count, coincident in zip((1, 4, 4, 8), counts["clock"], strict=True):
        time += phase_pair(coincident, reverse=True).scale(count)
    ruler = counts["ruler"]
    reader.verify_count_bank(ruler, terms.RULER_SHOTS)
    reader.require(
        ruler.shape == (2 * arm.dimers - 1, 2, 2), "Incomplete contact ruler"
    )
    minimum = np.min((ruler[:, 0, 1] - ruler[:, 1, 1]) / terms.RULER_SHOTS)
    reader.require(
        minimum > confidence(terms.RULER_SHOTS), "Closed and working ruler overlap"
    )
    response = signs(counts["handoff"])
    error = confidence(HELD) + terms.BENCH_ERROR
    transfer = np.max(abs(response[0])) - error
    reader.require(
        transfer > 0.01 and np.max(abs(response[1])) <= error,
        "Motion or closed control fails",
    )
    return {
        "a": a,
        "b": b,
        "time": time,
        "transport_lower": float(transfer),
        "ruler_minimum": float(minimum),
    }


def time_read(time, tag):
    lag = reader.exponent_lag(tag)
    uncertainty = confidence(HELD) + SOURCE_ERROR
    early, later = [Span.about(item, uncertainty) for item in signs(time)]
    reader.require(
        early.lo > 0, "Timing bank has no positive recorded initial contrast"
    )
    ratio = later / early
    blur = 2 * source.off_line_allowance() / early.lo
    lo, hi = ratio.lo - blur, ratio.hi + blur
    reader.require(lo < 1 and hi > -1, "Temporal read does not give a cosine")
    phase = Span(acos(min(1, hi)) / lag, acos(max(-1, lo)) / lag)
    reader.require(
        phase.intersects(Span.about(tag, float(terms.TAG_HALF_WIDTH))),
        "Held time misses raw tag",
    )
    return phase


def spatial_reads(counts, arm, parity):
    coordinates = spatial_appointments(arm, parity)
    expect = signs(counts)
    receiver = np.where(coordinates % 2 == 0, 1, -1)
    origin = np.where((geometry(arm) // 2) % 2 == 0, 1, -1)
    expect *= receiver[:, :, None, None] * origin
    x = expect[:, 0]
    norm = np.sum(x**2)
    reader.require(norm > 0, "Spatial source has no recorded amplitude")
    error = confidence(HELD) + SOURCE_ERROR + source.off_line_allowance()
    p = 2 * error * np.sum(abs(x)) / norm
    readings = []
    for j, stride in enumerate((1, arm.stride)):
        near = (expect[:, 1 + 2 * j] + expect[:, 2 + 2 * j]) / 2
        ratio = float(np.sum(x * near) / norm)
        span = Span.about(ratio, p)
        reader.require(
            span.lo < 1 and span.hi > -1, "Spatial ratio does not give a cosine"
        )
        readings.append(
            Span(acos(min(1, span.hi)) / stride, acos(max(-1, span.lo)) / stride)
        )
    near, wide = readings
    reader.require(
        near.hi < pi / arm.stride and wide.lo > 0 and near.intersects(wide),
        "Nearest stencils do not resolve the wide-stencil alias",
    )
    return wide


def read_arm(arm, counts, refused):
    tags = reader.scout(counts["scout"], arm.dimers)
    bench = calibration(counts, arm)
    lines = {}
    refused = refused.copy()
    for rank in arm.ranks:
        if str(rank) in refused:
            continue
        try:
            phase = time_read(counts[f"{rank}_time"], tags[rank - 1])
            even = spatial_reads(counts[f"{rank}_even"], arm, 0)
            odd = spatial_reads(counts[f"{rank}_odd"], arm, 1)
            reader.require(
                even.intersects(odd), "Independent spatial banks do not intersect"
            )
            q = Span(max(even.lo, odd.lo), min(even.hi, odd.hi))
            lines[rank] = {
                "q": q,
                "phase": phase,
                "omega": (phase / bench["time"]).scale(arm.scale),
                "separate_q": (even.bounds(), odd.bounds()),
            }
        except reader.Refused as exc:
            refused[str(rank)] = str(exc)
    return {
        "bench": bench,
        "scout_tags": tags.tolist(),
        "refusals": refused,
        "lines": lines,
    }
