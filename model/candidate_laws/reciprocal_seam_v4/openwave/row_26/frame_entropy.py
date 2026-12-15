"""A measured two-mode action frame fixes an entropy slope and a weight term."""

import json
from math import exp, log
from pathlib import Path
import numpy as np
from scipy.special import entr, rel_entr

from . import response_ranges as r, neutral_collision as n
from ..rest_reference.eligible import require

OUT = Path(__file__).with_suffix(".json")
WEIGHT = 2 / 3


def price(sharp):
    """From the three recurring sharp excesses with the established phase symmetry."""
    first, second, third = sharp
    z = np.sqrt(3) * (first - second) * (1 + 1j) / 2
    return np.array([[first + second - third / 2, z], [z.conjugate(), 1.5 * third]])


def minimum(p, m=WEIGHT):
    """Hold the total two-mode probability fixed, minimize action/sqrt(det K)."""
    if not 0 < m < 1 or np.linalg.eigvalsh(p).min() <= 0:
        raise ValueError("positive price and interior weight required")
    j = np.linalg.inv(p)
    return j * m / np.trace(j).real


def collision_spectrum(rho):
    """Use raw sign comparisons on fresh copies. The order-sensitive pilot is omitted."""
    a, b, x, _ = n.modes(n.single(rho))
    j = n.imaginary_product(n.collision(rho, rho))
    det = a * b - x**2 - j / 2
    m = a + b
    gap = np.sqrt(max(0, m * m - 4 * det))
    return np.array([(m + gap) / 2, (m - gap) / 2, 1 - m])


def calibrated(p, m=WEIGHT):
    k = minimum(p, m)
    rho = r.Q @ k @ r.Q.T + (1 - m) * r.pure(r.S)
    x, y, w = collision_spectrum(rho)
    a, b = np.linalg.eigvalsh(p)
    require(0 < a < b and min(x, y, w) > 0, "two distinct prices, full support")
    beta = log(x / y) / (b - a)
    c = log(w / x) - beta * a
    require(abs(a * x - b * y) < 1e-12, "collision calibration")
    return np.array([x, y, w]), beta, c


def round10(x):
    return round(float(x), 10)


def panel(key, f):
    response = r.md.meter(key, f)
    sharp = response.diagonal().real
    p = price(sharp)
    require(abs(p - r.Q.T @ response @ r.Q) < 1e-10, "three sharp means")
    ab, u = np.linalg.eigh(p)
    x, beta, c = calibrated(p)
    mstar = 1 / (1 + exp(-c) * (1 - WEIGHT) / WEIGHT)
    require(abs(calibrated(p, mstar)[2]) < 1e-10, "zero weight correction")
    ref_cost = ab @ x[:2]
    # A separate finite-duration detector checks alignment before the entropy test.
    delayed = r.Q.T @ r.md.response(key, f)["delayed"] @ r.Q
    k0 = minimum(p)
    flip = WEIGHT * np.eye(2) - k0
    held = np.array([np.trace(delayed @ state).real for state in [k0, flip]])
    require(abs(held - [ref_cost, ab @ x[1::-1]]) < r.md.PAD, "alignment test")
    # Test the reference on settings from a different determination, the two-sweep charge reports.
    _, arms = r.read(key, f)
    residuals = []
    for k in arms.values():
        prob = np.diag(u.conj().T @ k @ u).real
        y = np.append(prob, 1 - prob.sum())
        require(min(y) > -1e-10, "probability")
        y = np.clip(y, 0, 1)
        delta = entr(y).sum() - entr(x).sum()
        kl = rel_entr(y, x).sum()
        pred = beta * (ab @ y[:2] - ref_cost) + c * (x[2] - y[2])
        residuals.append(delta + kl - pred)
    require(max(map(abs, residuals)) < 1e-10, "finite entropy accounting")
    # The measured reference is not identified by having the right spectrum alone.
    other = x[:2][::-1]
    require(
        abs(np.log(other[0] / other[1]) / (ab[1] - ab[0]) + beta) < 1e-10,
        "reverse control",
    )
    return dict(
        sharp=np.round(sharp, 10).tolist(),
        price=np.round(ab, 10).tolist(),
        reference=np.round(x, 10).tolist(),
        minimum_cost=round10(ref_cost),
        delayed_aligned_reversed=np.round(held, 10).tolist(),
        delayed_allowance=r.md.PAD,
        collision_distance=round10(log(x[0] / x[1]) / 2),
        beta=round10(beta),
        central_coefficient=round10(c),
        weight_for_zero_coefficient=round10(mstar),
        required_edge_ratio_if_cancelled=round10(exp(-c)),
        equal_action_direction=np.round(
            [1, -ab[0] / ab[1], ab[0] / ab[1] - 1], 10
        ).tolist(),
        equal_action_entropy_slope=round10(c * (1 - ab[0] / ab[1])),
        checks=len(residuals),
        finite_identity_error_below=1e-10,
    )


def report():
    key, homes = r.v.find(r.md.GROUP)
    return dict(
        group=r.md.GROUP,
        manifest_sha256=r.v.o.ci.g.PIN,
        homes=homes.tolist(),
        field_settings={str(f): panel(key, f) for f in r.v.FIELDS},
        supplied_weight=WEIGHT,
        mechanical_reference_selected_by_free_release=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
