"""Which affine optical interval fits a projective current and one split?

The prepared colour records and G reference have distinct launches.
The two timing patterns are designed controls on the colour guide.
"""

import json
from fractions import Fraction as F
from itertools import combinations
from math import comb, log, sqrt

import numpy as np
from flint import arb, ctx

from . import rail_lag
from .registration import HERE, digest

GUIDE = rail_lag.guide
PAIRS = list(combinations(range(4), 2))
ERROR = 0.0021
SCHEDULES = ((550, 165, 33), (462, 231, 55))
LAM = F(189, 325)


def rate_bounds(clock):
    # Common increments on the fixed unwrapped G-reference mode.
    lo = max(F(str(a)) / i for i, (a, b) in enumerate(clock["consensus"]) if i)
    hi = min(F(str(b)) / i for i, (a, b) in enumerate(clock["consensus"]) if i)
    with ctx.workprec(160):
        a = arb(lo.numerator) / lo.denominator - arb("1e-12")
        b = arb(hi.numerator) / hi.denominator + arb("1e-12")
        t = 6 * arb.pi()
        r = (-t * b).exp()
        s = (-t * a).exp()
        assert arb(3) / 17 < arb(".17739446") < r < s < arb(".17830506") < arb(5) / 28
        assert r < arb(8) / 45 < s
        assert (1 + s) ** 2 / s < arb("7.8") < (1 + r) ** 2 / r
        assert 1 / (1 + s + s * s) > arb(".82637") and 1 / (1 + r + r * r) < arb(
            ".82723"
        )
    assert 17 * 5 - 3 * 28 == 1
    # Exact integer progression would require denominator at least 17+28.
    minimal = [45 * 45, 45 * 8, 8 * 8]
    assert sum(minimal) == 2449
    assert all(
        abs(F(m, 4) - n) <= F(1, 4) for m, n in zip(minimal, (506, 90, 16), strict=True)
    )
    return {
        "geometric_ratio": [0.17739446, 0.17830506],
        "expanding_first_fraction": [0.82637, 0.82723],
        "neighbour_fractions": ["3/17", "5/28"],
        "minimum_exact_drops_in_integer_sweeps": minimal,
        "nearby_with_quarter_sweep_tolerance": [506, 90, 16],
    }


def c_from_split(x, y, z):
    """x is the interior X, y is the last X, z is the affine fraction."""
    if not (0 < y < x < 1 and 0 < z < 1):
        raise ValueError("Need ordered interior coordinates")
    Z = z / (1 - z) * (x - y) / (1 - x)
    if Z < y or Z > 1:
        raise ValueError("Split is outside the interval-clock family")
    if Z == y:
        return Z, float("inf")
    return Z, (1 - Z) / (Z - y)


def exponential(magnitudes):
    D = sqrt(
        magnitudes[0, 1] * magnitudes[2, 3] / (magnitudes[0, 2] * magnitudes[1, 3])
    )
    Dlo = D * (1 - ERROR) / (1 + ERROR) - 1e-9
    Dhi = D * (1 + ERROR) / (1 - ERROR) + 1e-9
    assert Dlo > 4

    def root(v):
        return 2 / (v - 2 + sqrt(v * (v - 4)))

    lo = root(Dhi)
    hi = root(Dlo)
    return D, Dlo, Dhi, lo, hi


def prompt_split(magnitudes, standards):
    """Single relative gain anchor. Uses neither signed lag nor aperture index."""
    _, _, _, lo, hi = exponential(magnitudes)
    raw = (
        sqrt(magnitudes[1, 3] / magnitudes[0, 1])
        * (standards[0] / standards[1]) ** 0.25
    )
    # Allow the same conservative relative error on all four inputs.
    e = ((1 + ERROR) / (1 - ERROR)) ** 0.75
    a, b = raw / e, raw * e
    zl, zh = a * lo * (1 + lo), b * hi * (1 + hi)
    assert hi**3 < zl < zh < 1
    return {
        "first_fraction": [a / (1 + a) - 1e-8, b / (1 + b) + 1e-8],
        "c_interval": [(1 - zh) / (zh - lo**3) - 1e-8, (1 - zl) / (zl - hi**3) + 1e-8],
    }


def infer(magnitudes, split_profiles):
    # No sweep indices, attenuation settings or hidden 12 reading are inputs.
    a = rail_lag.lag(*split_profiles[0])
    m = rail_lag.lag(*split_profiles[1])
    if not (0 < a < m):
        raise ValueError("Signed split does not follow the reference")
    z = a / m
    D, Dlo, Dhi, lo, hi = exponential(magnitudes)
    Zlo = a / (m - a) * lo * (1 + lo)
    Zhi = a / (m - a) * hi * (1 + hi)
    assert hi**3 < Zlo < Zhi < 1
    c0 = (1 - Zhi) / (Zhi - lo**3)
    c1 = (1 - Zlo) / (Zlo - hi**3)

    def middle(v):
        return m * v * z / (1 + (v - 1) * z) - a

    small, large = middle(Dlo), middle(Dhi)
    assert round(small) == round(large)
    predicted = round(small)

    # Endpoints in units of the total measured split.
    def outer(l, h):
        return [float(l) - 1e-8, float(h) + 1e-8]

    tiplo = (1 + c0 * lo**3) / (1 - lo**3)
    tiphi = (1 + c1 * hi**3) / (1 - hi**3)
    return {
        "split": [a, m],
        "D": float(D),
        "D_interval": outer(Dlo, Dhi),
        "r_interval": outer(lo, hi),
        "kappa_times_step": outer(-log(hi), -log(lo)),
        "c_interval": outer(c0, c1),
        "normalized_initial_expansion": outer((1 - c1) / (1 + c1), (1 - c0) / (1 + c0)),
        "future_tip_over_span": outer(tiplo, tiphi),
        "past_endpoint_over_span": outer(-tiphi / c0, -tiplo / c1),
        "held_sweeps_interval": outer(small, large),
        "predicted_12": predicted,
    }


def calibrated(guide):
    data = GUIDE.tapes(guide["maximum_sweeps"])
    ref = guide["sampled_sweeps"]
    np.testing.assert_allclose(data[ref], guide["sign_plus_X_Y"], atol=6e-15, rtol=0)
    signs = GUIDE.read(data)
    same = GUIDE.ordered(data)
    # The error bound covers every common lag from 32 to 769, independent
    # of either schedule. Compare the exact binomial expression separately.
    theory = []
    ea = 4 * rail_lag.EPS
    eb = 4 * sqrt(2) * rail_lag.EPS
    for n in range(31, 771):
        k = n // 2
        A = comb(2 * k, k) / 4**k / sqrt(2)
        B = A / (n + (1 if n % 2 else -1))
        assert abs(abs(signs[n, 0]) - A) < 1e-12
        assert abs(abs(signs[n, 1]) - B) < 1e-12
        theory.append((A * B, A * eb + B * ea + ea * eb))
    a, e = np.asarray(theory).T
    ages = np.arange(32, 770)
    smooth = (a[:-2] + 2 * a[1:-1] + a[2:]) / 4
    errors = (e[:-2] + 2 * e[1:-1] + e[2:]) / 4
    f = np.pi * ages**2
    bound = float(max(abs(f * smooth - 1) + f * errors))
    measured = abs(GUIDE.smooth(same, ages))
    assert max(abs(measured - smooth)) < 1e-12
    assert bound < 0.00204 < ERROR
    return signs, same, bound


def control(case, signs, raw):
    a, b, c = SCHEDULES[case]
    dates = (0, a, a + b, a + b + c)
    m = dates[-1]
    assert F((a + b) * (b + c), a * c) == F(39, 5)
    other = SCHEDULES[0]
    base = [F(z, m) for z in (0, other[0], other[0] + other[1], m)]
    den = [1 + (LAM - 1) * x for x in base]
    if case:
        assert [LAM * x / y for x, y in zip(base, den, strict=True)] == [
            F(z, m) for z in dates
        ]
    gain = [(LAM / y) ** 2 if case else LAM for y in den]
    assert max(gain) <= 1

    def multiplier(i, j):
        return sqrt(float(gain[i] * gain[j]))

    def read(i, j):
        return tuple(signs[dates[j] - dates[i]] * multiplier(i, j))

    def current(i, j):
        n = dates[j] - dates[i]
        return float(abs(GUIDE.smooth(raw, n)) * float(gain[i] * gain[j]))

    for i, j in PAIRS:
        assert (
            gain[i] * gain[j] / (dates[j] - dates[i]) ** 2
            == LAM**2 / (m * (base[j] - base[i])) ** 2
        )
    # Measure just the four magnitudes and the two signed profiles first.
    measured = {ij: current(*ij) for ij in ((0, 1), (2, 3), (0, 2), (1, 3))}
    standards = [float(abs(raw[0]) * float(gain[i] ** 2)) for i in (0, 3)]
    prompt = prompt_split(measured, standards)
    fit = infer(measured, [read(0, 1), read(0, 3)])
    assert prompt["first_fraction"][0] < a / m < prompt["first_fraction"][1]
    for branch in (prompt, fit):
        x, y = branch["c_interval"]
        assert (0 < x < y < 1) if case == 0 else (1 < x < y)
    residual = (
        fit["D"]
        - 1
        - sqrt(current(0, 1) * current(2, 3) / (current(0, 3) * current(1, 2)))
    )
    actual = rail_lag.lag(*read(1, 2))
    assert actual == fit["predicted_12"] == b
    assert abs(residual) < 0.0011
    assert fit["D_interval"][0] < 7.8 < fit["D_interval"][1]
    return {
        "gaps": list(SCHEDULES[case]),
        "gain": [str(x) for x in gain],
        "smoothed_magnitudes": [current(i, j) for i, j in PAIRS],
        "profile_split": fit,
        "zero_lag_standards": standards,
        "independent_prompt_split": prompt,
        "chord_residual_over_outer_terms": float(residual),
        "held_12": actual,
    }


def make():
    files = [HERE / "rail_clock.json", HERE / "rail_lag.json", GUIDE.OUT]
    clock, lag, guide = [json.loads(p.read_bytes()) for p in files]
    assert lag["guide_sha256"] == digest(files[-1])
    assert lag["probability_tolerance"] == rail_lag.EPS
    assert (
        clock["source"]["manifest_sha256"]
        == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    assert all(digest(HERE / name) == v for name, v in clock["inputs"].items())
    signs, raw, bound = calibrated(guide)
    controls = [control(i, signs, raw) for i in range(2)]
    dis = max(
        abs(x / y - 1)
        for x, y in zip(
            *(case["smoothed_magnitudes"] for case in controls), strict=True
        )
    )
    assert dis < 0.003
    return {
        "source": clock["source"],
        "independent_guide": lag["source"],
        "inputs": {p.name: digest(p) for p in files},
        "scope": "2a and conditional 2b. G modular dates and the guide terminal signs use different preparations. Two controls selected for equal projective ratio. No observed coincidence or proper duration.",
        "G_sampling_failure_upper": clock["failure_upper"],
        "G_intervals": rate_bounds(clock),
        "uniform_smoothed_error_including_sign_tolerance": bound,
        "inference_allowance": ERROR,
        "largest_ratio_discrepancy": dis,
        "controls": controls,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
