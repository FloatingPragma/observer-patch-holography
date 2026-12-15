"""One phase-preserving gradient mode for the signed scalar beam."""

from hashlib import sha256
import json
from math import log1p, pi
from pathlib import Path

import numpy as np
from scipy.special import zeta

from . import current_ball as ball

OUT = Path(__file__).with_suffix(".json")
BEAM = OUT.with_name("null_beam.json")


def statistics(a, d, n):
    """Number and thresholded readouts per unit R^4 lambda^2."""
    kappa = d / a
    count = a**2 / d
    return {
        "A": float(a),
        "D": float(d),
        "gain": float(kappa),
        "vacuum_mean": float(n),
        "vacuum_variance": float(n * (1 + n)),
        "count_slope": float(count),
        "click_slope": float(count / (1 + n) ** 2),
        "calibrated_count_variance": float(kappa**2 * n * (1 + n)),
        "calibrated_click_variance": float(kappa**2 * n * (1 + n) ** 2),
        "mode_entropy_slope": float(log1p(1 / n) * count),
    }


def finite(level, order=12):
    _, n, scalar, grad, _ = ball.mode_data(level, order)
    beta = np.log1p(1 / n)
    v = np.sqrt(grad)
    a = (beta * v) @ v
    d = (beta * v) @ (beta * v)
    u = beta * v / np.sqrt(d)
    stats = statistics(a, d, (u * u) @ n)
    stats.update(
        bins=len(v),
        scalar_residual=float(beta @ scalar),
        raw_joint=float(beta @ (scalar + grad)),
        coherent_score=float(stats["gain"] * (u @ v) ** 2),
        dephased_score=float(stats["gain"] * ((u * u) @ grad)),
        dephased_fraction_bound=float(8 * pi * 2.0**-level / (3 * a)),
    )
    return stats


def continuum():
    a = 8 * pi**2 / 15
    d = 8 * zeta(3) + 40 * zeta(5) / pi**2
    dn = 4 * (zeta(2) - zeta(3)) + 20 * (zeta(4) - zeta(5)) / pi**2
    return statistics(a, d, dn / d)


def report():
    raw = BEAM.read_bytes()
    source = json.loads(raw)
    limit = continuum()
    views = []
    for arm in source["arms"]:
        w = arm["flat_speed"]
        scale = arm["flat_radius"] ** 4 * (1 - w) / (1 + w)
        count = limit["count_slope"] * scale
        views.append(
            dict(
                speed=arm["speed"],
                count_slope=count,
                click_slope=limit["click_slope"] * scale,
                calibrated_score=limit["gain"] * count,
                mode_entropy_slope=limit["mode_entropy_slope"] * scale,
            )
        )
    return dict(
        scope="Conditional single oscillator on the effective scalar field. Variances are per blank observation.",
        beam_sha256=sha256(raw).hexdigest(),
        group=source["group"],
        manifest_sha256=source["manifest_sha256"],
        per_unit_R4_lambda2={str(j): finite(j) for j in (4, 6, 8, 10)},
        continuum=limit,
        views=views,
        measured_area=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
