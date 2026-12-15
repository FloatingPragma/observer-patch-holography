"""Remove angular selection from the cone survey. Predict its two clock profiles."""

from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from . import angular_caps as cap
from . import one_threshold as survey

U, W, V = survey.U, survey.W, survey.V
OUT = Path(__file__).with_suffix(".json")


def ring(d, x, y):
    """Relative density of cos separation y after tilt cosine x, averaged in azimuth."""
    a = 1 - x * y
    v = (1 - x * x) * (1 - y * y) / 2
    return d * (1, a, a * a + v, a**3 + 3 * a * v)[d - 1] / 2 ** (d - 1)


def selectors():
    measures = []
    for d in range(1, 5):

        def rate(z, d=d):
            return (ring(d, 1 / sqrt(3), z) + ring(d, -1 / sqrt(3), z)) / 2

        measures.append([rate(1), quad(rate, 0.5, 1)[0] / 2, quad(rate, -1, 1)[0] / 2])
    pct = cap.equal_volume()
    # p_1 fixes the uncorrected leading short-time probability on a fixed rim.
    p0 = cap.BASE * cap.SPLIT
    shift = (
        cap.u.STRENGTH * (113 * cap.UNIT[0, :] - 75 * cap.UNIT[1, :]) * cap.SPLIT / 188
    )
    return dict(
        scope="Selector from spin directions. Physical addresses are an additional premise.",
        release=cap.n.reg.RELEASE,
        manifest_sha256=cap.n.reg.DIGEST,
        untilted_forward=list(map(int, [1, 0, 0, 0])),
        balanced_forward_quarter_total=measures,
        fixed_rim_p1=str(p0[0]),
        drive_dp1=str(shift[0]),
        naive_area_log_slope=float(-shift[0] / p0[0]),
        cap_area_change=pct["da"],
    )


def h(r):
    return 1 - r * r


def q(r):
    return sqrt(h(r))


def C(r):
    return 1 / (r * h(r))


def integrate(f, r):
    return quad(f, W, r, epsabs=1e-12, epsrel=1e-12)[0]


def profiles(m, n):
    """Generate observables from a proposed metric response. Use signed radar range."""

    def signals(r):
        j = integrate(lambda y: (C(y) * m(y) - n(y)) / h(y), r)
        return 2 * h(r) * j / r, n(r) + r * j

    return signals


def observe(r, signals):
    """Use only the two fractional timing changes, without differentiating data."""
    e, b = signals(r)

    def iv(y):
        c, d = signals(y)
        return y * y * (d - c) / q(y)

    volume = r**3 * e / (2 * q(r)) + integrate(iv, r)

    def ia(y):
        return y * (1 + y * y) * signals(y)[0] / h(y) ** 3

    newton = b / h(r) + r * r * e / (2 * h(r) ** 2) - integrate(ia, r)
    return volume, newton


def targets(r):
    return 1 / q(r) - 1 / q(W), integrate(lambda x: 1 / (x * h(x)) ** 2, r)


def report():
    raw = survey.source.OUT.read_bytes()
    ts = [row["energy_from_stress"] / 4 for row in json.loads(raw)["predictions"]]

    def one(x):
        return 1.0

    def shift(x):
        return C(W) - C(x)

    def bump(x):
        return ((x - W) / (V - W)) ** 2

    # Changing only the lapse leaves the volume prediction unchanged.
    # A change of m compensated in n' preserves the predicted release.
    def compensate(x):
        return shift(x) - integrate(lambda y: 2 * bump(y) / h(y) ** 2, x)

    rr = []
    for r in (U, V):
        measured = profiles(one, shift)
        e, b = measured(r)
        goal = np.array(targets(r))
        var = observe(r, profiles(one, lambda x: shift(x) + bump(x)))
        alt = observe(r, profiles(lambda y: 1 + bump(y), compensate))
        rr.append(
            dict(
                r=r,
                log_early_per_T=e,
                log_spacing_per_T=b,
                signed_volume_over_4pi_and_newton_per_T=goal.tolist(),
                reconstructed=list(observe(r, measured)),
                lapse_residual=(np.array(var) - goal).tolist(),
                spatial_residual=(np.array(alt) - goal).tolist(),
            )
        )
    return dict(
        selector=selectors(),
        scope="Conditional stationary pulse in the common unit horizon chart. No physical echoes supplied.",
        pulse_sha256=sha256(raw).hexdigest(),
        eta_times_T=ts,
        endpoints=rr,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
