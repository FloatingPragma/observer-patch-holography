"""Independently audit the exposed 180-dimer prism counts and model bounds."""

from decimal import Decimal, localcontext
from hashlib import sha256
import json
from math import acos, asin, atan, cos, log, pi, sin, sqrt, tan
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks


HERE = Path(__file__).resolve().parent
DIMERS = 180
SCALE = 2
RANKS = (6, 8, 10, 12)
SHOT_COUNT = 2**48
SCOUT_COUNT = 2**14
RULER_COUNT = 2**30
TIMING_TAPS = 2**20
TIMING_LAG = 16
ISOLATION = 0.00035
SOURCE_ALLOWANCE = 5e-14
ROUNDING = 2e-13
FAMILY = 40_000
ALPHA = 0.01
ANGLE = 1 / 8
UNLIKE = 65 / 2
DUTY = 3 / 4
COMMON_GAP = 1 / 16
WINDOW = 0.50


def signed_count(words):
    plus, unlike_first, unlike_second, minus = np.moveaxis(
        words.astype(np.int64), -1, 0
    )
    return (plus + minus) - (unlike_first + unlike_second)


def confidence():
    return sqrt(2 * log(2 * FAMILY / ALPHA) / SHOT_COUNT)


def spectral_allowances():
    bright = (TIMING_TAPS * sin(ISOLATION / 2)) ** -4
    evolution = (2 * TIMING_TAPS / 3 + TIMING_LAG) * SOURCE_ALLOWANCE
    return bright, evolution


def counted_tags(words):
    assert words.shape == (2**16, 4)
    moments = signed_count(words) / SCOUT_COUNT
    window = np.hanning(len(moments))
    size = 16 * len(window)
    heights = 2 * np.abs(np.fft.rfft(window * moments, n=size)) / window.sum()
    peaks, _ = find_peaks(heights, height=0.30 / DIMERS, prominence=0.25 / DIMERS)
    peaks = peaks[(peaks > 8) & (peaks * 2 * pi / size < 0.28)]
    values = np.log(heights[peaks[:, None] + np.array((-1, 0, 1))])
    offsets = (values[:, 0] - values[:, 2]) / (
        2 * (values[:, 0] + values[:, 2] - 2 * values[:, 1])
    )
    return [
        (p + offset) * 2 * pi / size for p, offset in zip(peaks, offsets, strict=True)
    ]


def clock_period(duty):
    active = ANGLE * duty / UNLIKE
    private, exchange = 32, 1 / 2
    half_split = sqrt((private / 2) ** 2 + exchange**2)
    argument = atan(private * tan(half_split * active / 4) / (2 * half_split))
    return ANGLE + active + 4 * (pi - 2 * argument) / private + 2 * pi


def rotation(b):
    intra = np.eye(2 * DIMERS)
    inter = intra.copy()
    for layer, start, angle in ((intra, 0, -ANGLE), (inter, 1, b)):
        for i in range(start, 2 * DIMERS - 1, 2):
            layer[i : i + 2, i : i + 2] = [
                [cos(angle), sin(angle)],
                [-sin(angle), cos(angle)],
            ]
    return inter @ intra


def spatial_phase(words, stride, parity):
    """Use integer products before dividing the adjacent spatial moments."""
    assert words.shape == (2 * DIMERS, 6, 4)
    moments = signed_count(words).astype(object).reshape(DIMERS, 2, 6)
    moments *= ((-1) ** np.arange(DIMERS)).reshape(DIMERS, 1, 1)
    sender = (DIMERS // 5, DIMERS // 3, DIMERS // 2)
    moments *= (-1) ** np.repeat(sender, 2)
    sites = [j for j in range(stride, DIMERS - stride) if j % 2 == parity]
    present = moments[sites].ravel()
    neighbors = (
        moments[np.asarray(sites) - stride] + moments[np.asarray(sites) + stride]
    ).ravel()
    squared = sum(x * x for x in present)
    numerator = sum(x * y for x, y in zip(present, neighbors, strict=True))
    assert squared > 0
    with localcontext() as context:
        context.prec = 60
        ratio = Decimal(numerator) / (2 * Decimal(squared))
        radius_scale = Decimal(SHOT_COUNT * sum(abs(x) for x in present)) / Decimal(
            squared
        )
    bright, evolution = spectral_allowances()
    allowance = 2 * (confidence() + bright + evolution) * float(radius_scale) + ROUNDING
    ratio = float(ratio)
    assert ratio + allowance > -1 and ratio - allowance < 1
    return (
        acos(min(1, ratio + allowance)) / stride,
        acos(max(-1, ratio - allowance)) / stride,
    )


def temporal_phase(words, tag):
    bright, evolution = spectral_allowances()
    half_width = confidence() + evolution + ROUNDING
    first, later = signed_count(words) / SHOT_COUNT
    low_first, high_first = first - half_width, first + half_width
    assert low_first > 0
    ratios = [
        (later + pad) / early
        for pad in (-half_width, half_width)
        for early in (low_first, high_first)
    ]
    noise = 2 * bright / low_first
    lo = acos(min(1, max(ratios) + noise)) / TIMING_LAG
    hi = acos(max(-1, min(ratios) - noise)) / TIMING_LAG
    assert 0 < TIMING_LAG * (tag - ISOLATION / 2)
    assert TIMING_LAG * (tag + ISOLATION / 2) < pi
    assert tag - ISOLATION / 2 < lo <= hi < tag + ISOLATION / 2
    return lo, hi


def contained(value, interval):
    return interval[0] <= value <= interval[1]


def overlap(a, b):
    return a[0] <= b[1] and b[0] <= a[1]


def finite_forecast(calibration, macro_k):
    (a_lo, a_hi), (b_lo, b_hi) = calibration["angles"]
    t_lo, t_hi = calibration["clock"]
    z_lo = (
        sin((a_lo - b_hi) / 2) ** 2
        + sin(a_lo) * sin(b_lo) * sin(macro_k[0] / (2 * SCALE)) ** 2
    )
    z_hi = (
        sin((a_hi - b_lo) / 2) ** 2
        + sin(a_hi) * sin(b_hi) * sin(macro_k[1] / (2 * SCALE)) ** 2
    )
    return SCALE * 2 * asin(sqrt(z_lo)) / t_hi, SCALE * 2 * asin(sqrt(z_hi)) / t_lo


def coefficient_drift():
    critical = clock_period(1)
    gap = COMMON_GAP / SCALE
    rho = ((ANGLE / UNLIKE) / 8) ** 2
    clock_error = (gap / UNLIKE) * rho / (1 - rho)
    mass_error = 2 * COMMON_GAP**2 * clock_error / critical**3
    speed_error = (
        sin(ANGLE) * gap + sin(ANGLE) ** 2 * gap**2 / (6 - gap**2)
    ) / critical**2 + 2 * sin(ANGLE) ** 2 * clock_error / critical**3
    return mass_error, speed_error


def fourth_order_bound(q, gap, w, time):
    z0 = sin(gap / 2) ** 2
    z = z0 + w * sin(q / 2) ** 2
    return (
        (SCALE / time) ** 2 * q**4 * (w / (12 * (1 - z0)) + w**2 / (8 * (1 - z) ** 2))
    )


def common_remainder(q, theta, b, time):
    critical = clock_period(1)
    macro_k = SCALE * q
    omega = SCALE * theta / time
    mass_error, speed_error = coefficient_drift()
    fourth_order = fourth_order_bound(q, ANGLE - b, sin(ANGLE) * sin(b), time)
    reference = (COMMON_GAP / critical) ** 2 + (sin(ANGLE) * macro_k / critical) ** 2
    return abs(
        omega**2 - reference
    ), mass_error + speed_error * macro_k**2 + fourth_order


def audit_envelope(observed, speed, native):
    low_k, high_k = observed["macro_k"]
    low_w, high_w = observed["macro_omega"]
    mass = COMMON_GAP / clock_period(1)
    residual = (
        low_w**2 - mass**2 - (speed[1] * high_k) ** 2,
        high_w**2 - mass**2 - (speed[0] * low_k) ** 2,
    )
    np.testing.assert_allclose(
        residual, observed["common_residual"], rtol=0, atol=3e-15
    )
    (_, a_hi), (b_lo, b_hi) = native["angles"]
    mass_error, speed_error = coefficient_drift()
    allowed = (
        mass_error
        + speed_error * high_k**2
        + fourth_order_bound(
            high_k / SCALE, a_hi - b_lo, sin(a_hi) * sin(b_hi), native["clock"][0]
        )
    )
    assert abs(allowed - observed["finite_prism_allowance"]) < 3e-15
    assert observed["meets_finite_common_bound"] == overlap(
        residual, (-allowed, allowed)
    )
    assert observed["uncorrected_common"] == contained(0, residual)


def audit_case(data, name, coefficient, all_cases, speed):
    row = all_cases[name]
    time = clock_period(DUTY)
    b = ANGLE * DUTY * coefficient
    assert contained(time, row["clock"])
    assert contained(ANGLE, row["angles"][0]) and contained(b, row["angles"][1])
    r = rotation(b)
    hermitian = (r + r.T) / 2
    eigenvalues, vectors = np.linalg.eigh(hermitian)
    phases = np.arccos(eigenvalues)
    stagger = np.repeat((-1.0) ** np.arange(DIMERS), 2)
    tags = counted_tags(data[f"{name}_{DIMERS}_scout"])
    source_start = DIMERS
    handoff = signed_count(data[f"{name}_{DIMERS}_handoff"]) / SHOT_COUNT
    np.testing.assert_allclose(
        handoff[0],
        r[source_start + 2 : source_start + 4, source_start : source_start + 2],
        rtol=0,
        atol=confidence(),
    )
    assert np.max(np.abs(handoff[1])) < confidence()
    assert abs(np.max(np.abs(handoff[0])) - confidence() - row["motion_lower"]) < 1e-13

    errors = []
    native_count = out_of_window = 0
    for i, (rank, observed) in enumerate(zip(RANKS, row["lines"], strict=True)):
        assert rank == observed["scout_rank"]
        tag = tags[rank - 1]
        theta = float(phases[np.argmin(abs(phases - tag))])
        paired = abs(phases - theta) < 1e-10
        assert paired.sum() == 2 and abs(theta - tag) < ISOLATION / 2
        assert np.min(abs(phases[~paired] - tag)) > ISOLATION
        q = acos((cos(theta) - cos(ANGLE) * cos(b)) / (sin(ANGLE) * sin(b)))
        vectors_with_sign = (vectors[:, paired] * stagger[:, None]).reshape(
            DIMERS, 2, 2
        )
        for stride in (1, 8):
            shifted = (
                vectors_with_sign[: -2 * stride] + vectors_with_sign[2 * stride :]
            ) / 2
            central = cos(stride * q) * vectors_with_sign[stride:-stride]
            errors.append(float(np.max(np.abs(shifted - central))))
        for j, key in enumerate(("space", "space_check")):
            words = data[f"{name}_{DIMERS}_{key}"][i]
            coarse = spatial_phase(words, 1, j)
            fine = spatial_phase(words, 8, j)
            assert coarse[1] < pi / 8 and overlap(coarse, fine) and fine[0] > 0
            assert contained(q, fine)
            np.testing.assert_allclose(
                np.asarray(fine) * SCALE,
                observed["separate_spatial_banks"][j],
                rtol=0,
                atol=4e-13,
            )
        assert contained(SCALE * q, observed["macro_k"])
        assert contained(SCALE * theta / time, observed["macro_omega"])
        assert contained(theta, temporal_phase(data[f"{name}_{DIMERS}_time"][i], tag))

        own = finite_forecast(row, observed["macro_k"])
        native = finite_forecast(all_cases["mass"], observed["macro_k"])
        assert overlap(own, observed["macro_omega"])
        np.testing.assert_allclose(
            own, observed["own_macro_forecast"], rtol=0, atol=4e-13
        )
        np.testing.assert_allclose(
            native, observed["native_macro_forecast"], rtol=0, atol=4e-13
        )
        native_match = overlap(native, observed["macro_omega"])
        assert native_match == observed["meets_native"] == (name == "mass")
        assert observed["inside_long_wave_window"] == (observed["macro_k"][1] <= WINDOW)
        audit_envelope(observed, speed, all_cases["mass"])
        if name == "mass":
            remainder, bound = common_remainder(q, theta, b, time)
            assert remainder <= bound
            assert observed["meets_finite_common_bound"]
        else:
            assert not observed["meets_finite_common_bound"]
        assert not observed["uncorrected_common"]
        native_count += native_match
        out_of_window += not observed["inside_long_wave_window"]

    maximum = max(errors)
    assert maximum < 1e-11
    return maximum, native_count, out_of_window


def main():
    saved = json.loads((HERE / "prism_lines.json").read_bytes())
    protocol = HERE / "PRISM_READOUT.md"
    assert saved["protocol_sha256"] == sha256(protocol.read_bytes()).hexdigest()
    observed = json.loads((HERE / "refinement.json").read_bytes())
    speed = observed["reference_speed_independent_count_interval"]
    assert contained(sin(ANGLE) / clock_period(1), speed)
    with np.load(HERE / "prism_counts.npz", allow_pickle=False) as data:
        held = 0
        for key in data.files:
            array = data[key]
            shots = (
                RULER_COUNT
                if key == "ruler"
                else SCOUT_COUNT
                if key.endswith("_scout")
                else SHOT_COUNT
            )
            np.testing.assert_array_equal(array.sum(axis=-1), shots)
            assert array.min() >= 0
            if not key.endswith("_scout"):
                held += array.size // array.shape[-1]
        assert held == saved["held_sign_and_ruler_comparisons"]
        # Ref-speed dependencies: both 45-dimer rank-4 spatial banks and
        # its two time, eight clock and four angle records.
        reference_rows = 2 * 45 * 2 * 6 + 2 + 8 + 4
        assert held + reference_rows < FAMILY
        ruler = data["ruler"][:, :, 1] / RULER_COUNT
        assert ruler.shape == (2 * DIMERS - 1, 2)
        ruler_radius = sqrt(2 * log(2 * FAMILY / ALPHA) / RULER_COUNT)
        assert np.min(ruler[:, 0] - ruler[:, 1]) > ruler_radius
        for arm, coefficient in (("mass", 1.0), ("reduced_unlike", 0.75)):
            error, native, outside = audit_case(
                data, arm, coefficient, saved["cases"], speed
            )
            print(
                f"{arm}: maximum stencil residual {error:.3g}, "
                f"{native}/4 native forecast overlaps, {outside} outside k ≤ 0.50"
            )
    print(f"Count-family maximum {held + reference_rows} < {FAMILY}")


if __name__ == "__main__":
    main()
