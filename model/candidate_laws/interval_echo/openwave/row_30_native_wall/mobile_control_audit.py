"""Independently decode the mobile-control bands and compare their squared secants."""

from fractions import Fraction
from hashlib import sha256
import json
from math import acos, asin, atan2, ceil, floor, hypot, log, pi, sin, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
LOG_TAIL = log(2 * 8192 / 0.01)
PREPARATIONS = 2**42
NUMERICAL_PAD = 1e-11


def fraction_band(clicks, total, pad):
    assert 0 <= clicks <= total and total > 0
    p = clicks / total
    width = sqrt(2 * p * LOG_TAIL / total) + 4 * LOG_TAIL / total + pad
    return max(0, p - width), min(1, p + width)


def validate_counts(row, length):
    assert len(row) == length and all(type(q) is int and q >= 0 for q in row)
    assert sum(row) == PREPARATIONS


def recorded_phase(pairs, padding, length):
    assert len(pairs) == 9
    prior = None
    for bank, expected in zip(pairs, (2.0**i for i in range(-4, 5)), strict=True):
        observed_phase, side_error = [], []
        t = bank["t"]
        assert t == expected
        for quadrature in bank["counts"]:
            validate_counts(quadrature, length)
            plus, minus = quadrature[:2]
            admitted = plus + minus
            center = plus / admitted
            lo, hi = fraction_band(plus, admitted, padding(t))
            observed_phase.append(2 * center - 1)
            side_error.append(2 * max(center - lo, hi - center))
        assert len(observed_phase) == 2
        phase = atan2(observed_phase[1], observed_phase[0])
        width = asin(hypot(*side_error) / hypot(*observed_phase))
        current = phase - width, phase + width
        if prior is None:
            prior = current[0] / t, current[1] / t
            continue
        # Enumerate possible windings from overlap rather than selecting the
        # winding closest to a computed line or a fitted dispersion.
        first = ceil((t * prior[0] - current[1]) / (2 * pi))
        last = floor((t * prior[1] - current[0]) / (2 * pi))
        assert first == last
        prior = (
            max(prior[0], (current[0] + 2 * pi * first) / t),
            min(prior[1], (current[1] + 2 * pi * first) / t),
        )
        assert prior[0] < prior[1]
    return prior


def recorded_wavelength(banks, pad):
    assert len(banks) == 2
    lo = hi = 0.0
    for row in banks:
        validate_counts(row, 6)
        count = sum(row[:3])
        positive = fraction_band(row[0], count, pad)
        negative = fraction_band(row[1], count, pad)
        lo += (positive[0] - negative[1]) / 2
        hi += (positive[1] - negative[0]) / 2
    assert -1 < lo < hi < 1
    return pi - acos(lo) - NUMERICAL_PAD, pi - acos(hi) + NUMERICAL_PAD


def profile_error(fringe, terminal):
    # This is a descriptive held-bank residual at the directly read phase
    # center. The terminal bank supplies neither q nor its orientation.
    cosine = sum((p[0] - p[1]) / sum(p[:3]) for p in fringe) / 2
    assert -1 < cosine < 1
    q = pi - acos(cosine)
    positions = terminal[:-3]
    expected = [sin(q * j) ** 2 for j in range(1, len(positions) + 1)]
    observed_total, expected_total = sum(positions), sum(expected)
    return max(
        abs(p / observed_total - v / expected_total)
        for p, v in zip(positions, expected, strict=True)
    )


def first_endpoints(arms):
    """Require a positive disjoint squared-wave span using the literal decimals."""
    k, w = arms
    return tuple(Fraction(str(q)) ** 2 for q in k), tuple(
        Fraction(str(q)) ** 2 for q in w
    )


def secant(a, b):
    x0, y0 = first_endpoints(a)
    x1, y1 = first_endpoints(b)
    a0, a1 = x1[0] - x0[1], x1[1] - x0[0]
    b0, b1 = y1[0] - y0[1], y1[1] - y0[0]
    assert a0 > 0 and b0 > 0
    return b0 / a1, b1 / a0


def subtract(a, b):
    return a[0] - b[1], a[1] - b[0]


def product(a, b):
    corners = [x * y for x in a for y in b]
    return min(corners), max(corners)


def shifted_determinant(bands):
    # Any one shifted shell gives D_i² + 2(w_0+h)D_i = c²X_i
    # for D_i = w_i-w_0 and X_i = k_i²-k_0². The 3x3 determinant must vanish.
    last = len(bands) - 1
    start_x = first_endpoints(bands[0])[0]
    start_w = tuple(Fraction(str(u)) for u in bands[0][1])
    rows = []
    for i in (last // 3, 2 * last // 3, last):
        x = subtract(first_endpoints(bands[i])[0], start_x)
        w = subtract(tuple(Fraction(str(u)) for u in bands[i][1]), start_w)
        assert w[0] > 0
        rows.append((x, w, tuple(u**2 for u in w)))
    a, b, c = rows
    one = product(a[0], subtract(product(b[1], c[2]), product(b[2], c[1])))
    two = product(a[1], subtract(product(b[0], c[2]), product(b[2], c[0])))
    three = product(a[2], subtract(product(b[0], c[1]), product(b[1], c[0])))
    difference = subtract(one, two)
    return difference[0] + three[0], difference[1] + three[1]


def agreement(saved, actual):
    assert all(abs(a - b) < 3e-11 for a, b in zip(saved, actual, strict=True))


def band_times():
    bench = json.loads((HERE / "long_wave.json").read_text())["bench"]
    clock = recorded_phase(bench["clock"]["count_banks"], lambda _: 4 * 5e-9, 3)
    rate = clock[0] - 2e-8, clock[1] + 2e-8
    agreement(bench["clock"]["phase_frequency_interval"], rate)
    return rate


def check():
    archive = json.loads((HERE / "mobile_control.json").read_text())
    assert archive["terminal_originals"] == PREPARATIONS
    for label, expected in archive["bound_sources"].items():
        assert sha256((HERE / label).read_bytes()).hexdigest() == expected
    clock = band_times()
    assert [(v["dimers"], v["release"]) for v in archive["arms"]] == [
        (18, "native"),
        (18, "wall_count_held"),
        (20, "native"),
        (20, "wall_count_held"),
    ]
    for arm in archive["arms"]:
        decoded, raw = arm["decoded"], arm["complete_banks"]["lines"]
        assert len(decoded) == arm["dimers"] + 1
        bands = []
        profiles = []
        for expected, measured in zip(decoded, raw, strict=True):
            p = measured["proof_allowances"]
            f = recorded_phase(
                measured["clock_counts"],
                lambda t: p["clock_probability"] + t * p["frequency"] / 2,
                4,
            )
            region = min(x / y for x in f for y in clock), max(
                x / y for x in f for y in clock
            )
            q = recorded_wavelength(
                measured["spatial_counts"], p["spatial_probability"]
            )
            agreement(expected["q"], q)
            agreement(expected["frequency"], region)
            # The sharper check has a separate complete terminal-address bank.
            terminal = measured["held_sharp_addresses"]
            validate_counts(terminal, arm["dimers"] + 4)
            for index, endpoint in zip(
                (0, -4), expected["terminal_wall_probabilities"], strict=True
            ):
                agreement(
                    endpoint,
                    fraction_band(
                        terminal[index], sum(terminal[:-3]), p["spatial_probability"]
                    ),
                )
            bands.append((expected["q"], expected["frequency"]))
            profiles.append(profile_error(measured["spatial_counts"], terminal))
        # The middle and highest lines test the exact relation well beyond the
        # locally enrolled long-wave interval, without fitting a gap or speed.
        a, b, c = (bands[i] for i in (0, len(bands) // 2, -1))
        left = secant(a, b)
        right = secant(b, c)
        assert right[1] < left[0]
        determinant = shifted_determinant(bands)
        assert determinant[0] > 0
        print(
            arm["dimers"],
            arm["release"],
            "incompatible squared secants",
            [float(q) for q in left],
            [float(q) for q in right],
            "held profile max deviations at the read phase",
            max(profiles[:3]),
            max(profiles),
            "shift-independent determinant",
            [float(q) for q in determinant],
        )


if __name__ == "__main__":
    check()
