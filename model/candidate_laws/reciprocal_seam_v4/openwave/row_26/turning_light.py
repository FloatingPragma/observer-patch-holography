"""Infer a spatial integral from light on a static annulus, with a clock cross-check."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import acosh, cosh, exp, log, pi, sqrt, tanh
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq

from . import interior_stress, local_pull, same_interior, strength_sweep

OUT = Path(__file__).with_suffix(".json")


def rays(u, kind):
    """Return synthetic observer data. No radial mass profile enters the estimator."""
    if kind == "flat":
        u = 0.0
    y0 = sqrt(1 - 2 * u)
    a = log(7 / 4)

    def metric(x):
        if kind == "vacuum":
            y = sqrt(1 - 2 * u / x)
            return y, y / y0, u / (x - 2 * u)
        if kind == "matched":
            t = min(log(x), a)
            k = u / (1 - 2 * u)
            return y0, exp(k * t * (1 - t / (2 * a))), k * (1 - t / a)
        if kind == "constant" or kind == "flat":
            return y0, 1, 0
        if kind == "clock_control":
            # Spatial vacuum profile, changed clock rates and no radial pull.
            return sqrt(1 - 2 * u / x), 1, 0
        raise ValueError(kind)

    z = metric(2)[1]
    q = z / 2

    def read(b):
        # w = sqrt(b² + v²) removes the singularity at the turn.
        def term(v, power):
            w = sqrt(b * b + v * v)
            x = brentq(lambda t: t * z / (2 * metric(t)[1]) - w, 1.0, 2.0, xtol=1e-14)
            y, _, g = metric(x)
            return (b / (w * w)) ** power / (y * (1 - g))

        end = sqrt(1 - b * b)
        kink = (7 / 4) * z / (2 * metric(7 / 4)[1])
        breaks = [sqrt(kink * kink - b * b)] if kind == "matched" and b < kink else []
        return tuple(
            2
            * quad(term, 0, end, args=(p,), points=breaks, epsabs=1e-11, epsrel=1e-11)[
                0
            ]
            for p in (1, 0)
        )

    return q, read


def estimate(q, read):
    """One launch distribution. T is the one-way flight between the two outer stations in units of outer radius/c."""
    import numpy as np

    if not 0 < q < 1:
        raise ValueError("no turning interval")
    top = acosh(1 / q)
    # Quadratic substitution at the outer boundary. Split the known control kink.
    kink = acosh(7 / (8 * q)) if q < 7 / 8 else 0
    grid = [0.0, sqrt(top - kink), sqrt(top)]
    nodes, weights = np.polynomial.legendre.leggauss(36)
    p = r = 0.0
    samples = []
    for lo, hi in zip(grid, grid[1:]):
        if hi == lo:
            continue
        for node, weight in zip(nodes, weights, strict=True):
            t = lo + (hi - lo) * (1 + float(node)) / 2
            s = top - t * t
            b = q * cosh(s)
            angle, time = read(b)
            scale = float(weight) * (hi - lo) * t / pi
            p += scale * angle
            r += scale * time * (1 - s * tanh(s)) / b
            samples.append([b, angle, time])
    return dict(
        grazing_sine=q,
        angle_integral=p,
        time_integral=r,
        normalized_radius=r / p,
        branch_score=log(2 * q) - 0.7 * (p - log(2)),
        launch_count=len(samples),
        example_sine_sweep_time_over_outer_radius=samples[len(samples) // 2],
    )


def threshold(source):
    """At full strength launch inward from L=1.9 to 2.1 flat radii."""
    row = source["conditional"]["full_strength_clock"]
    a, b = F("1.9"), F("2.1")
    strong, weak = F(str(row["zero_mu_above"])), F(str(row["unit_mu_below"]))
    assert strong == F(".339264") and weak == F(".133")
    assert 3 * strong > 1 and a > F("1.5")
    v = strong / b
    strong_min2 = 27 * v * v * (1 - 2 * v)
    assert 3 * weak < F(".986")
    weak_max2 = (1 - 2 * weak / a) / (a * a * (1 - 2 * weak))
    assert strong_min2 > F(".68") ** 2 and weak_max2 < F(".58") ** 2
    return dict(
        outer_radius_in_flat_radii=[float(a), float(b)],
        allowed_sine=[0.58, 0.68],
        zero_threshold_above=sqrt(float(strong_min2)),
        unit_threshold_below=sqrt(float(weak_max2)),
        zero_prediction="inner detection first",
        unit_prediction="outer return first",
        detected_event=None,
    )


def finite_angle():
    """Composite trapezoids of a monotone angular sweep, including setting error."""
    bins = 4096
    assert 1 + 1.4**2 / 2 + 1.4**4 / 24 > 1 / 0.49
    cap = F("1.4") / (2 * bins) + F("1.4") * F(".0002") / F("3.14")
    log_error = F(".0004")
    assert log_error + F(".7") * cap < F(".0006")
    return dict(
        intervals=bins,
        angle_error_per_node=0.0002,
        integral_uncertainty=float(cap),
        log_q_error=float(log_error),
        score_error_below=0.0006,
    )


def margins(low, high):
    """Rational sensitivity budgets, independent of the illustrations."""
    y = F(".98")
    assert 1 - 2 * high > y * y
    assert F(69, 100) < 2 * (F(1, 3) + F(1, 81) + F(1, 1215))
    # log(7/4)<.56 by the positive exponential series
    t = F(".56")
    assert 1 + t + t**2 / 2 + t**3 / 6 + t**4 / 24 > F(7, 4)
    vacuum = low * (F(1, 2) - F(".7") / (y * (1 + y)))
    other = low * (F(".56") / (2 * y * y) - F(".7") * F(".69"))
    assert vacuum > F(".0009") and other < F("-.0012")
    delta = F(1, 2000000)
    m = 6 * delta
    assert 1 - 2 * (high + m) > y * y
    ratio2 = (1 - F(4, 3) * (low + m)) / (1 - 2 * low)
    z = F("1.0022")
    assert ratio2 > z * z
    angle = (low - m / 3) / 6 + (z - 1) / 3
    assert angle > F(".00182")
    point = local_pull.estimates(low, high, 2 * delta)
    return dict(
        vacuum_score_above=float(vacuum),
        both_tension_scores_below=float(other),
        allowed_integral_excess=float(delta),
        mass_change_through_1p5=float(m),
        held_interval_ratio_above=float(z),
        held_bend_above_rad=float(angle),
        with_integrated_pressure_limits=point,
    )


def run():
    files = [interior_stress.OUT, local_pull.OUT, same_interior.OUT, strength_sweep.OUT]
    src, bound, alt, source = [json.loads(p.read_bytes()) for p in files]
    assert src["source"] == bound["source"] == alt["source"] == source["source"]
    lo, hi = map(lambda x: F(str(x)), bound["conditional_u"])
    u = src["synthetic"]["GM_over_R"]
    assert lo < u < hi
    data = {}
    for kind in ["flat", "vacuum", "matched", "constant", "clock_control"]:
        obs = estimate(*rays(u, kind))
        assert abs(obs["normalized_radius"] - 1) < 1e-9
        data[kind] = obs
    return dict(
        source=src["source"],
        inputs={p.name: sha256(p.read_bytes()).hexdigest() for p in files},
        conditional_u=bound["conditional_u"],
        conditional=margins(lo, hi),
        finite_angular_test=finite_angle(),
        full_strength=threshold(source),
        synthetic_u=u,
        synthetic=data,
        measured_angular_integral=None,
        measured_clock_ratio=None,
        measured_release=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
