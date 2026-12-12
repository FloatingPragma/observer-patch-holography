"""Bound two optical readings from orbital intervals with no profile or amplitude fit."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import accumulate
import json
from math import isclose, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from ...experiments.modular_shell_response import rings
from ...experiments.shared_source_closure.deep_curves import ACCELERATION, DEEP

HERE = Path(__file__).resolve().parent
MAS_RAD = 180 * 3600000 / pi
C_KMS = 299792.458


def fraction(b, r):
    """Area of two polar caps divided by area of the spherical shell."""
    if b >= r:
        return 1.0
    z = float((b / r) ** 2)
    return z / (1 + sqrt(1 - z))


def intervals(rows):
    bounds = {}
    for r, v, error, baryons in rows:
        if not (r > 0 and error >= 0 and 0 < ACCELERATION * baryons / r < DEEP):
            continue
        lo = max(0, r * (max(0, v - error) ** 2 - baryons))
        hi = r * ((v + error) ** 2 - baryons)
        old = bounds.get(r, (lo, hi))
        bounds[r] = max(lo, old[0]), min(hi, old[1])
    return [(r, *bounds[r]) for r in sorted(bounds)]


def forecast(bounds, b, c):
    """m is G times the excess mass, in kpc (km/s)^2."""
    radii, lo, hi = zip(*bounds, strict=True)
    if not (0 < b < c == radii[-1] and b in radii):
        raise ValueError("Both aperture radii must be observed, outer at the final ring")
    prefix = list(accumulate(lo, max))
    cap = list(accumulate(reversed(hi), min))[::-1]
    for r, least, most in zip(radii, prefix, hi, strict=True):
        if least > most:
            return dict(infeasible_by_kpc=float(r), required_at_least=float(least),
                        allowed_at_most=float(most))

    # Absolute deflection. The kernel decreases, so take the cumulative
    # minimum mass profile and deposit each increase at the outer edge.
    inner = np.array([fraction(b, r) for r in radii])
    low = inner @ np.diff([0.0, *map(float, prefix)])

    # Sheet-free contrast. On (r_{j-1},r_j] the maximum kernel is its
    # left limit. Beyond c every positive increment only reduces the result.
    ratio = float(b**2 / c**2)
    left = np.array([fraction(b, r) - ratio for r in (Q(), *radii[:-1])])
    if any(np.diff(left) > 1e-14):
        raise ValueError("Interior kernel must be nonincreasing")
    # Fix the final mass x. Abel summation gives nonnegative coefficients
    # on all earlier cumulative masses. Raise them to min(x, suffix upper).
    # The remaining continuous piecewise-affine objective takes its maximum
    # at an endpoint or a break of this envelope.
    candidates = {prefix[-1], hi[-1], *(v for v in cap if prefix[-1] <= v <= hi[-1])}
    high = max(left @ np.diff([0.0, *(float(min(x, v)) for v in cap)])
               for x in candidates)

    # Independent primal check on shell increments, including zero. HiGHS
    # handles the sign change of the last coefficient without the envelope.
    cumulative = np.tri(len(bounds))
    A = np.vstack([cumulative, -cumulative])
    rhs = np.array([*hi, *(-v for v in lo)], dtype=float)
    for cost, optimum in ((inner, low), (-left, -high)):
        fit = linprog(cost, A_ub=A, b_ub=rhs, method="highs")
        if not fit.success or not isclose(fit.fun, optimum, abs_tol=1e-7, rel_tol=1e-11):
            raise ArithmeticError("Optimized shell bound differs")

    to_mas = 4 * MAS_RAD / (C_KMS**2 * float(b))
    return dict(absolute_inner_lower_mas=round(float(low) * to_mas, 9),
                sheet_free_upper_mas=round(float(high) * to_mas, 9))


def run():
    folder, records = rings.catalogue()
    results = []
    for entry in rings.read()["galaxies"]:
        name = entry["name"]
        b, c = (Q(str(value)) for value in entry["radii_kpc"])
        bounds = intervals(records[name])
        pred = forecast(bounds, b, c)
        results.append(dict(name=name, impacts_kpc=[float(b), float(c)],
                            deep_rings=len(bounds), **pred))
    ok = [r for r in results if "sheet_free_upper_mas" in r]
    return dict(
        inputs={file: sha256((folder / file).read_bytes()).hexdigest()
                for file in ("table1.dat", "table2.dat")},
        reading="residual physical bend at b minus b/c times residual physical bend at c",
        intervals="one quoted speed uncertainty at fixed catalogue geometry and baryons",
        scope="nonnegative spherical extra source, weak metric, negligible slip",
        selected=len(results), jointly_feasible=len(ok),
        forced_negative=sum(r["sheet_free_upper_mas"] < 0 for r in ok), forecasts=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = json.dumps(run(), indent=2) + "\n"
    if args.verify:
        if data != (HERE / "optical.json").read_text():
            raise ValueError("Forecasts differ")
        print("Verified the optical forecasts and shell programs")
    else:
        print(data, end="")
