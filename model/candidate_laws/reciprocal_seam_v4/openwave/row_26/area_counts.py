"""Predict a fixed-volume area test on the prepared beam. No geometric data fitted."""

from hashlib import sha256
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.special import zeta

from . import current_ball as ball, matched_count

BEAM = Path(__file__).with_name("null_beam.json")
COUNT = 12 * zeta(3) / pi**2
COST = ball.LIMIT / COUNT


def tail_weights(mean, stop):
    """Derivatives of P(count >= k), k=1,...,stop, in the thermal mean."""
    k = np.arange(1, stop + 1)
    return k * (mean / (1 + mean)) ** (k - 1) / (1 + mean) ** 2


def area_change(mean, levels):
    """Expected change of a surveyed quantity per unit shift in one mode.

    levels[k] is the independently estimated reference conditional mean
    given clipped count k. Assumes no change within that conditional law.
    """
    return float(tail_weights(mean, len(levels) - 1) @ np.diff(levels))


def aperture(level, order=12):
    """Slopes per R^4 lambda^2. The scalar and longitudinal bins are paired."""
    _, n, scalar, gradient, stop = ball.mode_data(level, order)
    stop = stop.astype(int)
    joint = scalar + gradient
    if not np.all(joint > 0):
        raise ArithmeticError("expected a positive combined response in every bin")
    beta = np.log1p(1 / n)
    above = np.exp(-stop * beta)
    weight = 1 - above * (1 + stop / (1 + n))
    last = stop * above / (n * (1 + n))
    clicks = float(joint @ weight)
    # The last answer pools all higher counts. Its log step is -log N.
    entropy = float(joint @ (beta * weight - np.log1p(n) * last))
    asymmetry = float(np.abs(scalar - gradient) @ weight / (2 * clicks))
    return {
        "bins": len(n),
        "largest_overflow": int(stop.max()),
        "scalar_bins_of_negative_sign": int((scalar < 0).sum()),
        "counts": clicks,
        "entropy": entropy,
        "required_mean_loss": entropy / clicks,
        "channel_difference_multiplier": asymmetry,
        "residual_ignoring_overflow": -float(joint @ (np.log1p(n) * last)),
        "fixed_area_residual": entropy,
        "one_bit_loss_residual": entropy - log(2) * clicks,
        "one_bit_added_residual": entropy + log(2) * clicks,
    }


def click_test():
    """A different instrument. Observe the matched pulse before splitting bins."""
    m = matched_count.continuum()
    n = m["vacuum_mean"]
    gain = m["gain"]
    gap = gain * (1 + n) ** 2
    return {
        "reference_click_probability": n / (1 + n),
        "gap_empty_minus_click_nats": gap,
        "reference_nonnegative_mean_floor": gap / (1 + n),
        "required_count_covariance": -gain * n * (1 + n),
        "one_bit_fraction": log(2) / gap,
        "required_gap_finite_filter": {
            str(j): ball.LIMIT / matched_count.finite(j)["click_slope"]
            for j in (4, 6, 8, 10)
        },
    }


def report():
    raw = BEAM.read_bytes()
    beam = json.loads(raw)
    panels = {str(j): aperture(j) for j in (4, 6, 8)}
    views = []
    for arm in beam["arms"]:
        w = arm["speed"] / sqrt(1 - beam["radius"] ** 2)
        scale = arm["flat_radius"] ** 4 * (1 - w) / (1 + w)
        views.append(
            {
                "speed": arm["speed"],
                "count_slope": COUNT * scale,
                "required_eta_area_slope": -COST * COUNT * scale,
                "level_8_count_slope": panels["8"]["counts"] * scale,
                "level_8_required_eta_area_slope": -panels["8"]["entropy"] * scale,
            }
        )
    return {
        "scope": "Conditional predictions for a scalar number detector on a prepared beam. No physical area measurement.",
        "source_sha256": sha256(raw).hexdigest(),
        "group": beam["group"],
        "manifest_sha256": beam["manifest_sha256"],
        "per_unit_R4_lambda2": panels,
        "continuum": {
            "count_slope": COUNT,
            "entropy_slope": ball.LIMIT,
            "required_mean_loss_nats": COST,
            "required_mean_loss_bits": COST / log(2),
            "constant_rank_ratio_residual_per_count": {
                str(rank): COST - log(rank) for rank in (2, 36, 37)
            },
        },
        "views": views,
        "matched_click": click_test(),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
