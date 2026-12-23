"""Bounds for a continuum of equally spaced log spectra on one ordered port pair."""

from flint import arb, ctx
import numpy as np
from scipy.optimize import minimize_scalar

from ..law import dot, unit_axes


def coefficients(i, j):
    """Return each of the twelve probabilities on all three eigenprojectors."""
    axes = unit_axes()
    norm = dot(axes[0], axes[0])
    t = dot(axes[i], axes[j]) / norm
    c = (1 + t) / 2
    if not c > 0:
        raise ValueError("forbidden pair")
    s = (36 * c + (1 - c) * (1 - c)).sqrt()
    high = (9 + c + s) / 8
    low = (9 + c - s) / 8
    total = 1 + high + low
    table = []
    for a in axes:
        left, right = dot(axes[i], a) / norm, dot(axes[j], a) / norm
        actual = (1 + left / 3) * (1 + right / 3) / (12 * (1 + t / 27))
        axial = left + right
        # A bisector component may vanish. Use a polynomial even on
        # enclosures straddling zero, independently of the power branch.
        mid = (1 - axial * axial / (4 * c)) / 8
        plus = (total * actual - mid - low * (arb(1) / 4 - mid)) / (high - low)
        minus = arb(1) / 4 - mid - plus
        table.append((plus, mid, minus, actual))
    return high, low, table


def positive(coeff):
    """A sufficient test for positive values on the closed unit interval."""
    a, b, c = coeff
    if not (a > 0 and a + b + c > 0):
        return False
    if c <= 0 or b >= 0 or b + 2 * c <= 0:
        return True
    return 4 * a * c - b * b > 0


def profile(i, j, counts):
    """Enclose inf log L(actual)/L(equally spaced) with a quadratic minorant."""
    with ctx.workprec(192):
        high, low, items = coefficients(i, j)
        if i == j:
            raise ValueError("equal inputs already give an arithmetic spectrum")
        k = np.asarray(counts)
        if (
            k.shape != (12,)
            or k.min() < 0
            or k.sum() == 0
            or not np.issubdtype(k.dtype, np.integer)
        ):
            raise ValueError("invalid input counts")
        point = np.array(items, dtype=float)

        def guess(z):
            rates = (point[:, :3] @ [1, z, z * z]) / (1 + z + z * z)
            return k @ (np.log(point[:, 3]) - np.log(rates))

        fit = minimize_scalar(
            guess, bounds=(0, 1), method="bounded", options={"xatol": 1e-12}
        )
        centre = int(np.clip(round(fit.x * 10**10), 1, 10**10))
        z = arb(centre) / 10**10

        def tangent(anchor):
            bound = arb(0)
            coef = [arb(0), arb(0), arb(0)]
            for n, (a, b, c, p) in zip(counts, items, strict=True):
                r = (a + b * anchor + c * anchor * anchor) / (
                    1 + anchor + anchor * anchor
                )
                if not (r > 0 and p > 0):
                    raise ArithmeticError("unresolved probability")
                bound += int(n) * (p / r).log()
                for h, f in enumerate((a, b, c)):
                    coef[h] += int(n) * (f / r - 1)
            return bound, coef

        # A global likelihood tangent can overestimate the maximum far
        # from z. Certify the same lower bound with local tangents there.
        bound, _ = tangent(z)
        upper = float(bound) + 1e-8
        lower = float(bound - arb(1) / 10**6) - 1e-8
        if not (bound < upper and bound > lower):
            raise ArithmeticError("rounding loss")
        work = [(arb(0), arb(1), z, 0)]
        while work:
            left, right, anchor, depth = work.pop()
            base, coef = tangent(anchor)
            a, b, c = [base - lower - q for q in coef]
            width = right - left
            if positive(
                (
                    a + b * left + c * left * left,
                    (b + 2 * c * left) * width,
                    c * width * width,
                )
            ):
                continue
            if depth >= 30:
                raise ArithmeticError("no global bound")
            mid = (left + right) / 2
            work.extend(
                [
                    (left, mid, (left + mid) / 2, depth + 1),
                    (mid, right, (mid + right) / 2, depth + 1),
                ]
            )
        return dict(
            centre=centre,
            log_lower=lower,
            log_upper=upper,
            high=float(high.log()),
            low=float(-low.log()),
        )
