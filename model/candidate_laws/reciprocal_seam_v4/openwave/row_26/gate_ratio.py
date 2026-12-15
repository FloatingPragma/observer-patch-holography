"""A return tested against two received tags. All times and strengths are conditional."""

from math import atanh, log
from pathlib import Path
import json

from scipy.integrate import quad
from . import shell_cone as s

U, W, V = s.U, s.W, s.V
OUT = Path(__file__).with_suffix(".json")


def clock(r):
    # First log change in short-return coefficient for a fraction of a received interval.
    dx = atanh(r) - atanh(W)
    return 2 * (2 * log(r * s.q(W) / (W * s.q(r))) - s.C(W) * (dx - r + W)) / r


def xgoal(r):
    # Signed range change at FIXED AREAL radius, per unit T.
    return r * (clock(r) / 2 - s.C(W) + s.C(r))


def p(r):
    return 1 / (r * r * s.q(r) ** 3)


def raised(r):
    return r**3 * p(r)


def area(f, a, b):
    return quad(f, a, b, epsabs=2e-13, epsrel=2e-13)[0]


P = area(p, U, W)
Q = area(raised, U, V)


def gap(r):
    return area(p, U, min(W, r)) / P - area(raised, U, r) / Q


def blind():
    # Increase m, with zero overall volume residual. Keep the same optical cone.
    c = area(lambda y: y * raised(y), U, V) / Q

    def mu(y):
        return y - c

    def k(r):
        return r / s.q(r) * s.integrate(lambda y: p(y) * mu(y), r)

    def force(r):
        # n_residual=−K/r, K'=(p μ)*r/q+K/(rh).
        nprime = -mu(r) / (r * r * s.h(r) ** 2) - k(r) / s.h(r)
        return r * r * (2 * mu(r) / s.h(r) + s.h(r) * nprime)

    return c, k, force


def report():
    c, k, force = blind()
    return dict(
        scope="Static pulse comparisons. Targets per unit T, not v4 return measurements.",
        shell_weight=Q,
        inner_weight=P,
        tilt_translation=s.q(U) / (U * P),
        max_log_clock_error_multiplier=area(lambda y: 1 / (2 * y * s.q(y)), U, W) / P,
        inner_quarter_gap=gap((U + W) / 2),
        outer_quarter_gap=gap((V + W) / 2),
        readings=[
            dict(r=r, log_gate=clock(r), signed_radar=xgoal(r)) for r in [U, W, V]
        ],
        blind=dict(
            centre=c,
            inner_excess=k(U),
            outer_excess=k(V),
            release_error=[force(r) for r in (U, W, V)],
        ),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
