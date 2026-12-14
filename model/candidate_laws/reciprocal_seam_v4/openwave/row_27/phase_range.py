"""Synthetic shared-phase controls and exact annulus bounds from half echoes."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..row_26 import phase_volume as phase

OUT = Path(__file__).with_suffix(".json")
LAMBDA = F(2, 5)


def point(w, h, dz_dy):
    """Reconstruct one shell. Rate y uses the independently calibrated rim clock."""
    dz_dy = np.asarray(dz_dy, dtype=float)
    if dz_dy.shape != (3,) or not np.isfinite(dz_dy).all() or np.any(dz_dy <= 0):
        raise ValueError("three finite positive outward phase rates required")
    scale, a, s = phase.invert(w, h)
    r = np.asarray(h) / (a * dz_dy)
    if np.ptp(r) > 1e-10 * max(r):
        raise ValueError("inconsistent radius across bands")
    return dict(rc=scale, a=a, shift=s, radius=r.tolist(), dV_over_4pi_dy=r[0] ** 2 / a)


def shell(w, x):
    # Fixed clock conversion. All three phases agree for the two spatial profiles.
    c_inv = 1 + float(LAMBDA) * x**2 * (1 - x**2)
    a = 1 - 0.06 * (1 - x**2)
    s = 0.012 * (1 - x**2)
    q = phase.interval(w, a, s)
    h = x * q
    return dict(
        coordinate=x,
        angular=h.tolist(),
        radial_per_dx=q.tolist(),
        null_per_dx=a * c_inv,
        recovered=point(w, h, q / (a * c_inv)),
        reused_phase_delay=point(w, h, q / a),
    )


def bounds(echo):
    """Rim radius 1, a=1, evenly spaced radial phase coordinate, monotone r,H."""
    n = len(echo)
    if n == 0 or min(echo) <= 0:
        raise ValueError("strictly ordered echo ranges required")
    # On shell j the target radius equals H dy/dx, H in [j/n,(j+1)/n].
    # Bound each endpoint with the neighbouring shell's mean dy/dx.
    lo = [F(0)] + [j * dy for j, dy in enumerate(echo[:-1])]
    hi = [min(F(1), (j + 1) * echo[j]) for j in range(1, n)] + [F(1)]
    if any(left > right for left, right in zip(lo, hi, strict=True)):
        raise ValueError("cannot bound monotone radius")

    def volume(rs):
        return 3 * sum(r * r * dy for r, dy in zip(rs, echo, strict=True))

    return volume(lo), volume(hi)


def finite(lam, n):
    """Forward exact rational half echoes and independent analytic volume."""

    def y(x):
        return x + lam * (x**3 / 3 - x**5 / 5)

    echo = [y(F(j + 1, n)) - y(F(j, n)) for j in range(n)]
    # B = 3 integral x^2 (1 + lam (x^2 - x^4))^3 dx.
    cube = np.polynomial.polynomial.polypow([F(1), F(0), lam, F(0), -lam], 3)
    shape = 3 * sum(t / (j + 3) for j, t in enumerate(cube))
    assert isinstance(shape, F)
    lower, upper = bounds(echo)
    return dict(
        lam=str(lam),
        shells=n,
        total=str(sum(echo)),
        shape=str(shape),
        interval=[str(lower), str(upper)],
        approximate=list(map(float, (lower, shape, upper))),
    )


def read():
    data = json.loads(phase.OUT.read_bytes())
    w = np.array(data["local"]["dephased"]["pairs"])[:4, 1]
    return dict(
        chart=data["chart"],
        frequencies=w.tolist(),
        synthetic_varying_lapse=[shell(w, x) for x in (0.25, 0.5, 0.75, 1.0)],
        synthetic_unit_lapse=[finite(lam, 64) for lam in (F(0), LAMBDA)],
        observed_v4_null_echo=None,
        calibration_sha256=sha256(phase.OUT.read_bytes()).hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
