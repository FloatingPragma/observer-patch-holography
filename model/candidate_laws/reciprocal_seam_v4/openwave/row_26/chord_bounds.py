"""Rational shell enclosures from radial returns, a triangle and a clock ratio."""

from fractions import Fraction as F
import json
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
EPS = F(1, 10**9)
ANGLES = (F(1, 2500), F(1, 250), F(1, 25))


def chord(loop, returns, loop_error, return_errors):
    """Chord on the shell midway between the two actual optical radii."""
    a, b = returns
    if min(loop_error, *return_errors) < 0:
        raise ValueError("Negative timing uncertainty")
    estimate = loop - (a + b) / 2
    error = loop_error + max(return_errors) + abs(a - b) / 2
    if estimate + error <= 0:
        raise ValueError("No positive chord")
    return max(0, estimate - error), estimate + error


def radius(times, angle, lapse, K):
    """Outer enclosure. Lower-bound the sine by its cubic Taylor polynomial."""
    c, d = times
    a, b = angle
    n, m = lapse
    if not (0 <= c <= d and 0 < a <= b and 0 < n <= m and K >= 0):
        raise ValueError("Invalid chord, angle, lapse or optical derivative bound")
    # Use only the first three radians of the planar comparison if needed.
    t = min(a, F(3) / K) if K else a
    return n * c / b, m * d / (t * (1 - (K * t) ** 2 / 24))


def sine(x):
    """Small nonnegative angles only. Alternating bounds through order seven."""
    if not 0 <= x <= 1:
        raise ValueError("Outside the calibration range")
    high = x - x**3 / 6 + x**5 / 120
    return high - x**7 / 5040, high


def controls(theta):
    # Unit optical radius a=1, N=1. Compare Euclidean space with a round
    # spatial three-sphere of curvature radius 100, both with K=1.
    lo, hi = sine(theta / 2)
    r, s = sine(F(1, 100))
    z = hi * s
    assert z < F(1, 2)
    flat = 2 * lo, 2 * hi
    sphere = 200 * lo * r, 200 * z * (1 + z**2)

    def enclosing(times):
        # Worst over all allowed measured values AND their reported intervals.
        # The true radial returns agree. See the triangle error argument.
        return radius(
            (times[0] - 4 * EPS, times[1] + 4 * EPS),
            (theta - 2 * EPS, theta + 2 * EPS),
            (1 - 2 * EPS, 1 + 2 * EPS),
            1,
        )

    low, high = enclosing(flat), enclosing(sphere)
    return dict(
        theta=theta,
        flat_chord=flat,
        round_chord=sphere,
        flat_radius=low,
        round_radius=high,
        separated=high[1] < low[0],
    )


def receipt():
    # Round outwards in trillionths. No floating-point comparison.
    scale = 10**12

    def pack(value):
        if isinstance(value, tuple):
            a, b = value
            return [a * scale // 1, -(-b * scale // 1)]
        return str(value) if isinstance(value, F) else value

    trials = [{k: pack(v) for k, v in controls(t).items()} for t in ANGLES]
    # N(a)=1+b a² at a=1 on the same flat optical ball.
    gains = [F(0), F(1, 100)]
    return dict(
        scope="Synthetic geometric controls only",
        radial_returns=[2, 2],
        optical_slope_bound=1,
        absolute_error=str(EPS),
        interval_scale=scale,
        tests=trials,
        equal_optical_metric=dict(
            lapse_at_shell=[str(1 + b) for b in gains],
            proper_radii=[str(1 + b) for b in gains],
            proper_radial_distances=[str(1 + b / 3) for b in gains],
            proper_areas_over_4pi=[str((1 + b) ** 2) for b in gains],
        ),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
