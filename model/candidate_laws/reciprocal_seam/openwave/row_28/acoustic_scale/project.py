"""Project the DESI mean-vector region onto the acoustic scale and clock readings."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
sys.path[:0] = [str(ROOT), str(ROOT / "code/cosmology/level202_screen")]
from level202_bao import BAO_FILES, C_KM_S, PLANCK_H0, RD, postdictions, predicted_distance_ratios, read_bao

MANIFEST = HERE.parents[2] / "runs/level202-r7904/manifest.json"
DIGEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
SAVED = HERE / "projection.json"
YEARS = 315576000
MPC_KM = 3.0856775814913673e19
PAD = 2e-8  # Absolute dimensionless distance, including composite Simpson remainder.


def shapes(z, names, fractions):
    """Unit-scale distances for the fixed DESI layout. Each row is one dust fraction."""
    if not (np.all((0 <= fractions) & (fractions <= 1)) and 0 < min(z) <= max(z) <= 2.33):
        raise ValueError("Outside quadrature domain")
    radial = 1 / np.sqrt(1 + np.outer(fractions, (1 + z)**3 - 1))
    f = radial.copy()
    weights = np.full(513, 2.)
    weights[1::2] = 4
    weights[[0, -1]] = 1
    for i, (redshift, kind) in enumerate(zip(z, names, strict=True)):
        if kind == "DH_over_rs":
            continue
        grid = np.linspace(0, redshift, 513)
        integrand = 1 / np.sqrt(1 + np.outer(fractions, (1 + grid)**3 - 1))
        dm = (integrand * weights).sum(axis=1) * (redshift / 1536)
        if kind == "DM_over_rs":
            f[:, i] = dm
        elif kind == "DV_over_rs" and redshift == 0.295:
            f[:, i] = np.cbrt(redshift * radial[:, i] * dm**2)
        else:
            raise ValueError("Unexpected distance type or redshift")
    return f


def project(z, names, y, covariance, depth=16):
    """Cover Ω in [0,1]. Exclude an interval only by an outer norm bound."""
    if len(y) != 13 or names[0] != "DV_over_rs" or not np.array_equal(covariance, covariance.T):
        raise ValueError("Expected the complete distance likelihood")
    w = np.linalg.inv(np.linalg.cholesky(covariance))
    radius = np.sqrt(chi2.ppf(0.95, len(y)))
    # Lower bound on the first shape from the dust-only radial integrand.
    cap = (y[0] + radius * np.sqrt(covariance[0, 0])) * (1 + z[0])**1.5 / z[0] + 1e-8
    if cap <= 0:
        return None
    data = w @ y

    def scale_limits(f, tolerance):
        # For u = W f, split the residual along u and perpendicular to it.
        u = f @ w.T
        norm2 = (u*u).sum(axis=1)
        best = (u @ data) / norm2
        residual = data - best[:, None]*u
        margin = tolerance**2 - (residual**2).sum(axis=1)
        half = np.sqrt(np.maximum(0, margin) / norm2)
        lo, hi = best - half, best + half
        return (margin >= 0) & (tolerance > 0) & (hi > 0), lo, hi

    cells = np.arange(1)
    for n in range(depth + 1):
        step = 2.**-n
        a = cells * step
        b = a + step
        fa, fb = shapes(z, names, a), shapes(z, names, b)
        mid = (fa + fb) / 2
        # Positive coordinates decrease with Ω. Whiten only after enclosing them.
        error = (np.abs(fa - fb) / 2 + PAD) @ abs(w).T
        slack = cap * np.linalg.norm(error, axis=1) + 1e-8
        ok, low, high = scale_limits(mid, radius + slack)
        if not ok.any():
            return None
        if n < depth:
            cells = (2*cells[ok, None] + np.arange(2)).ravel()
    if min(low[ok]) <= 0:
        raise ArithmeticError("Positive acoustic scale unresolved")
    outer = np.array([[min(a[ok]), max(b[ok])],
                      [min(C_KM_S * np.sqrt(1-b[ok]) / high[ok]),
                       max(C_KM_S * np.sqrt(1-a[ok]) / low[ok])]])
    # Concrete points just inside the ellipsoid. Check with adaptive quadrature.
    inner_error = cap * np.linalg.norm(abs(w) @ np.full(len(y), PAD)) + 1e-7
    good, lower, upper = scale_limits(fa, radius - inner_error)
    if not good.any():
        raise ArithmeticError("Increase subdivision to resolve the intersection")
    m = a[good]
    x, v = lower[good], upper[good]
    p = C_KM_S * np.sqrt(1-m)
    points = []
    for i, scale in [(0, (x+v)/2), (-1, (x+v)/2),
                     (np.argmin(p/v), v), (np.argmax(p/x), x)]:
        pred = predicted_distance_ratios(z, names, m[i], C_KM_S / scale[i])
        r = pred - y
        q = r @ np.linalg.solve(covariance, r)
        if not (0 < scale[i] < cap and q <= radius**2):
            raise ArithmeticError("Witness outside region")
        points.append([m[i], p[i]/scale[i], q])
    inner = np.array([[points[0][0], points[1][0]], [points[2][1], points[3][1]]])
    gaps = (inner-outer)*[1, -1]
    if (gaps < 0).any() or (gaps > np.array([[0.001], [5.]])).any():
        raise ArithmeticError(f"Insufficient enclosure {gaps}")
    return {"fraction_bounds": outer[0], "product_km_s": outer[1],
            "witnesses_fraction_product_chi2": points, "dyadic_depth": depth,
            "intervals_retained": int(ok.sum()), "chi2_ceiling": radius**2}


def clock(matter, rate, z):
    """First derivative in cm/s scaled to a ten-year receiver baseline."""
    x = 1 + z
    return C_KM_S * 1e5 * YEARS * rate / MPC_KM * (
        1 - np.sqrt(1 + matter * (x**3 - 1)) / x) / np.sqrt(1 - matter)


def report():
    if sha256(MANIFEST.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Archive context changed")
    z, names, original, alternative = read_bao()
    screen = postdictions()
    rate = float(screen["conditional_vacuum"]["H_Lambda_km_s_Mpc"])
    benchmark = PLANCK_H0 * np.sqrt(1 - 0.3153)
    out = {"likelihood_sha256": BAO_FILES, "archive_context_sha256": DIGEST,
           "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
           "scope": "Retrospective flat dust plus vacuum. The two DESI reductions overlap."}
    for label, (y, cov) in [("DR2", original), ("replacement", alternative)]:
        record = project(z, names, y, cov)
        if record is None:
            raise ArithmeticError(f"No compatible history for {label}")
        fractions = record["fraction_bounds"][::-1]
        record["acceleration_transition_z"] = np.cbrt(2*(1-fractions)/fractions)-1
        for branch, h in [("screen", rate), ("Planck_reference", benchmark)]:
            record[branch] = {
                "fixed_vacuum_rate_km_s_Mpc": h,
                "ruler_Mpc": record["product_km_s"]/h,
                "linear_drift_cm_s_per_decade": {
                    str(redshift): clock(fractions, h, redshift) for redshift in (0.934, 2.33, 4)}}
        out[label] = record

    # These generated means test the numerical inference, without sampling.
    plant = 0.3125
    predicted = predicted_distance_ratios(z, names, plant, rate*RD/np.sqrt(1-plant))
    scaled = predicted_distance_ratios(z, names, plant, benchmark*(RD*rate/benchmark)/np.sqrt(1-plant))
    np.testing.assert_allclose(predicted, scaled, rtol=1e-14)
    check = project(z, names, predicted, original[1])
    if check is None or not all(check[key][0] < value < check[key][1] for key, value in
                                [("fraction_bounds", plant), ("product_km_s", rate*RD)]):
        raise ArithmeticError("Lost injected sky")
    broken = predicted.copy()
    broken[0] *= 1.5
    if project(z, names, broken, original[1]) is not None:
        raise ArithmeticError("Failed to reject planted inconsistency")
    out["controls"] = {"planted_fraction": plant, "planted_product_km_s": rate*RD,
                       "planted_recovered": True, "reciprocal_rescaling_agrees": True,
                       "increased_lowest_distance_by_half_rejected": True}
    return out


def canonical(obj):
    if isinstance(obj, dict):
        return {k: canonical(v) for k, v in obj.items()}
    if isinstance(obj, (np.ndarray, list)):
        return [canonical(v) for v in obj]
    if isinstance(obj, float):
        return round(float(obj), 8)
    return obj


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    result = json.dumps(canonical(report()), indent=2, allow_nan=False) + "\n"
    if args.create:
        with SAVED.open("x") as f:
            f.write(result)
    elif result != SAVED.read_text():
        raise SystemExit("Saved comparison differs")
    print(result)
