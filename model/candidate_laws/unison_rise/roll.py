"""One local optical commit for the homogeneous scalar in Rise."""

from math import isfinite, sqrt

SUBSTEPS = 32
STOP = sqrt(8.0)


def _force(q):
    return q * (3.0 * (q * q) ** 2 - 1.0) * 0.25


def step(q, p, du):
    """Advance q, q' and the integral of q² on one complete optical interval.

    Halted intervals contribute zero. STOP is an absorbing service marker.
    Repairs can continue independently. The step length is local calibration.
    """
    q, p, du = float(q), float(p), float(du)
    if not (0.0 < du <= 0.5 and q > 0.0 and isfinite(q) and isfinite(p)):
        raise ValueError("expected finite positive q, finite p and 0 < du <= 1/2")
    h = du / SUBSTEPS
    if q >= STOP or abs(p) * h > 3.0:
        return STOP, 0.0, 0.0, True
    area = 0.0
    for _ in range(SUBSTEPS):
        k1 = _force(q)
        b, v = q + h * p / 2, p + h * k1 / 2
        k2 = _force(b)
        c, w = q + h * v / 2, p + h * k2 / 2
        k3 = _force(c)
        d, z = q + h * w, p + h * k3
        k4 = _force(d)
        area += h * (q * q + 2 * (b * b + c * c) + d * d) / 6
        q += h * (p + 2 * (v + w) + z) / 6
        p += h * (k1 + 2 * (k2 + k3) + k4) / 6
        if not 0.0 < q < STOP:
            return STOP, 0.0, 0.0, True
    return q, p, area, False
