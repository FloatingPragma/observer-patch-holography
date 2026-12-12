"""Two-scale limit of the scalar and the lower-band recoil near a cone."""

from math import exp
from ..boundary import G, KAPPA, images
from ..clock_gradient.gradient import waves
from .band import TAGS


def smooth():
    moment = waves()
    A, D = moment["moment0"], moment["moment1"]
    single = images(768)[0][0]
    rows = {}
    for name, q, load in TAGS:
        alpha = q * q / (4 * KAPPA)
        t = exp(-alpha * single)
        h = alpha * G / 4
        rest = 1.5 + 24 * load**2 - 1.5 * t
        B = t / 4
        slope = 1.5 * t * h * D
        rows[name] = dict(
            flat_hop=t,
            h=h,
            rest=rest,
            radial_mobility=B,
            phase_slope=slope,
            acceleration=B * slope,
            log_phase_slope=slope / rest,
            log_gap_slope=-h * D,
            log_radial_mobility_slope=-h * (D + A / 2),
            log_transverse_mobility_slope=-h * (D - A / 2),
            speed_squared=rest * B,
        )
    return dict(flat_cost=single, A=A, D=D, angular_ratio=6 / 5, limits=rows)
