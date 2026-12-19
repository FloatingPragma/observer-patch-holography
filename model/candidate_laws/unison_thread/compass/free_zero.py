"""Retrospective test of a constant dipole norm with an arbitrary static zero."""

from math import exp, factorial, fsum, log, sqrt
import json

import numpy as np
from scipy.stats import chi2

from . import archive, late

KEYS = ("L3-1573001", "L3-1573002", "L3-1573003")
PIN = "8dcf416698fe93af2d938599accfc012ab9019d8794f3337b3346d41c2071fbc"
ALPHA = 0.00025
TILT = 2.5
DELTA = 0.1
GUARD = 1e-6
TERMS = 15


def contrasts(x):
    """One four-dimensional temporal subspace, selected from the loads only."""
    z = x - x.mean(0)
    design = np.column_stack((np.ones(len(x)), z, np.sum(z * z, axis=1)))
    if np.linalg.matrix_rank(design) != 5:
        raise ValueError("rank-deficient design")
    c = np.linalg.qr(design)[0][:, 1:]
    if np.max(abs(c.T @ c - np.eye(4))) > 1e-10 or np.max(abs(c.sum(0))) > 1e-10:
        raise ArithmeticError("invalid contrasts")
    return c


def sphere_lower(u):
    """Positive partial sum of the spherical average in four dimensions."""
    return fsum(
        (u * u / 4) ** k / (factorial(k) * factorial(k + 1)) for k in range(TERMS)
    )


def tail(z, leverage):
    """The tilt must be in the domain for every direction. Otherwise return one."""
    ratio = 6 * leverage * TILT / sqrt(54)
    if ratio >= 1:
        return 1.0
    exponent = TILT**2 / (2 * (1 - ratio)) - log(sphere_lower(TILT * z))
    return exp(min(0.0, exponent))


def certify(matrix, n, leverage, upper, delta=DELTA, guard=GUARD):
    """Uniform lower bound over the entire offset space, without fitting a centre."""
    if min(delta, guard, leverage, upper) < 0 or n < 5:
        raise ValueError("invalid envelope")
    b = sqrt(3 * chi2.isf(ALPHA, 3) / n) + guard
    h0 = 54 + 12 * (upper + guard + delta + b * b)
    diagonal = (1 + b * sqrt(12 / h0)) * np.array([h0, 12, 12, 12])
    smallest = np.linalg.svd(matrix / np.sqrt(diagonal), compute_uv=False)[-1]
    certified = max(0.0, float(smallest) - guard)
    # Confirm the same inequality in the unscaled coordinates.
    residual = matrix.T @ matrix - certified**2 * np.diag(diagonal)
    if np.linalg.eigvalsh(residual)[0] < -1e-8:
        raise ArithmeticError("failed matrix lower bound")
    z = max(0.0, certified - sqrt(n) * delta / (2 * sqrt(54)))
    p = tail(z, leverage + guard)
    family = min(1.0, len(KEYS) * (p + 2 * ALPHA))
    return dict(
        delta=delta,
        guard=guard,
        cost_range=delta / 12,
        mean_radius=b,
        singular_lower=certified,
        z=z,
        noise_tail=p,
        family=family,
        below_one_percent=family < 0.01,
    )


def check(x, y):
    """Compute the centre-free statistic and its two nuisance bounds."""
    if (
        x.shape != y.shape
        or x.ndim != 2
        or x.shape[1] != 3
        or not (np.isfinite(x).all() and np.isfinite(y).all())
    ):
        raise ValueError("expected three finite components at each close")
    n = len(y)
    c = contrasts(x)
    u = y - y.mean(0)
    m = c.T @ np.column_stack((np.sum(u * u, axis=1), -2 * u))
    leverage = float(np.linalg.norm(c, axis=1).max())
    # The original interval is in cost units. Here we need mean squared norm.
    upper = 12 * late.interval(np.sum(u * u), 3 * (n - 1), n)["upper"]
    args = (m, n, leverage, upper)
    return dict(
        n=n,
        first=late.FIRST,
        last=late.FIRST + n - 1,
        leverage=leverage,
        centered_power_upper=upper,
        gram=(m.T @ m).tolist(),
        main=certify(*args),
        range_checks=[certify(*args, delta=d) for d in (0.0, 0.05, 0.2, 0.25, 0.5)],
        guard_checks=[certify(*args, guard=g) for g in (0.0, 1e-4)],
    )


def report(root=late.ROOT):
    header = root / "hashes.json"
    if archive.digest(header) != PIN or late.FIRST != 22 or late.TAIL != ALPHA:
        raise ValueError("different late export or calibration")
    meta = json.loads(header.read_bytes())
    bookings = archive.cases()
    if (
        meta["plan"] != archive.digest(late.HERE / "LATE_PLAN.md")
        or meta["view"] != archive.digest(archive.ROOT / "hashes.json")
        or tuple(k for k in bookings if k.startswith("L3")) != KEYS
        or list(meta["reports"]) != [k + ".npz" for k in KEYS]
    ):
        raise ValueError("different source")
    result = {}
    for key in KEYS:
        booking = bookings[key]
        left, right = booking["seals"]
        file = root / (key + ".npz")
        if (
            archive.digest(file) != meta["reports"][file.name]
            or (left["receiver"], right["receiver"]) != (0, 1279)
            or left["active_sha256"] != right["active_sha256"]
            or left["last_repair"] != booking["writes"]
            or right["last_repair"] != booking["writes"]
        ):
            raise ValueError("changed measurements or receivers")
        with np.load(file) as source:
            if source["meters"].shape != (booking["writes"] - late.FIRST, 3):
                raise ValueError("incomplete window")
            result[key] = check(source["signal"], source["meters"])
    return dict(
        late_export=PIN,
        view=meta["view"],
        plan=meta["plan"],
        alpha=ALPHA,
        tilt=TILT,
        terms=TERMS,
        starts=result,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
