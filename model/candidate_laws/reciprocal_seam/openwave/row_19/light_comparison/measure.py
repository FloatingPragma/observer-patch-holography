"""Test compact-source acceleration laws on weighted KiDS lensing records."""

import argparse
from hashlib import sha256
from itertools import product
import json
from math import exp, isclose, pi, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
RAR = HERE.parents[5] / "code/cosmology/rar_deep_regime"
DATA = RAR / "compensation/trail_profile/inputs.json"
LENSES = RAR / "receipts/lensing_profile.json"
HORIZON = HERE.parent / "active_profile/horizon.json"
GUARDS = HERE.parent / "active_profile/receipt.json"
PINS = {
    DATA: "1a0deb194905b2a2f7cc3d40d7df38db5b14c7a18211f13301f6c08fd90d64e8",
    LENSES: "a4e6bc74ec6fd736151a35180f20cd626615b4130a1b1d4de53ff52b52766bbd",
    HORIZON: "39bbe4db436619729ac77ec6c48bb320094e488f6cad7550351a6c41abdcf9e8",
}
# Mistele et al. 2024, Table 2, All (50 < R < 300 kpc).
# log10 effective baryon mass in solar units, Vflat and statistical error in km/s.
TABLE2 = [
    (10.10, 137.3, 11.5),
    (10.66, 182.1, 10.8),
    (10.96, 204.7, 8.2),
    (11.29, 260.2, 6.2),
]
EDGES = [9.0, 10.5, 10.8, 11.1, 11.5]
GM = 4.300917270e-6 * 1e11  # kpc (km/s)^2 for 10^11 solar masses
ACC = 3.085677581491367e13  # 1 m/s^2 in (km/s)^2/kpc


def read(path, pin):
    data = path.read_bytes()
    if sha256(data).hexdigest() != pin:
        raise ValueError(f"Input digest mismatch for {path}")
    return json.loads(data)


def weights(errors):
    w = [s**-2 for s in errors]
    return [v / sum(w) for v in w]


def dot(w, a):
    return sum(x * y for x, y in zip(w, a, strict=True))


def bisect_rising(f, lo, hi):
    """Inverse at zero of a monotone increasing function, clipped to a box."""
    if f(lo) >= 0:
        return lo
    if f(hi) <= 0:
        return hi
    for _ in range(48):
        mid = (lo + hi) / 2
        if f(mid) >= 0:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


def coefficients(r, a0, screened, lo, hi):
    """t = sqrt(M / 10^11 M_sun). Bound the mean squared speed at mean t."""
    A, B = GM / r, sqrt(GM * ACC * a0)
    if screened and (not B or A * hi / B > 0.42):
        raise ValueError("Outside the proved exponential interval")

    def D(t):
        return A * t + B * (exp(-((A * t / B) ** 2)) if screened else 1.0)

    # t D(t) is convex. Its chord bounds the second moment from above.
    # D(t) is concave. Its chord, multiplied by t, is a convex lower bound.
    p, q = D(lo), D(hi)
    slope = (q - p) / (hi - lo)
    return (p - lo * slope, slope), ((hi * q - lo * p) / (hi - lo), lo * hi * slope)


def value_slope(coeff, upper, x):
    """Value and derivative at x = sqrt(mean t)."""
    c, d = coeff
    if upper:
        y = sqrt(c * x * x - d)
        return y, c * x / y
    root = sqrt(c + d * x * x)
    return x * root, (c + 2 * d * x * x) / root


def support(coeffs, upper, left, right, mean_x, w, weight_box):
    """One common supporting slope eliminates the unknown radial mass moments."""
    sign = -1 if upper else 1

    def at_slope(m):
        return [
            bisect_rising(lambda x: sign * value_slope(c, upper, x)[1] - m, left, right)
            for c in coeffs
        ]

    low = min(sign * value_slope(c, upper, left)[1] for c in coeffs)
    high = max(sign * value_slope(c, upper, right)[1] for c in coeffs)
    m = bisect_rising(lambda s: dot(w, at_slope(s)) - mean_x, low, high)
    # For any m, sign*v >= m*x + min_y(sign*f(y) - m*y).
    intercepts = [
        sign * value_slope(c, upper, x)[0] - m * x
        for c, x in zip(coeffs, at_slope(m), strict=True)
    ]
    return sign * (m * mean_x + min(dot(v, intercepts) for v in weight_box))


def radial_limits(a0, screened, radii, left, right, xlo, xhi, w):
    """Separate attainable speed bounds for each radius at printed weights."""
    B = sqrt(GM * ACC * a0)
    out = []
    for r, weight in zip(radii, w, strict=True):
        # Every other radius can have its own positive lens mixture.
        low = max(left, (xlo - (1 - weight) * right) / weight)
        high = min(right, (xhi - (1 - weight) * left) / weight)
        f = exp(-((GM * low**2 / (r * B)) ** 2)) if screened else 1.0
        bottom = low * sqrt(GM * low**2 / r + B * f)
        upper = coefficients(r, a0, screened, left * left, right * right)[1]
        out.append([bottom, value_slope(upper, True, high)[0]])
    return out


def predict(a0, screened, j, radii, w, weight_box, dex=0.0, radial=False):
    left, right = [10 ** ((m + dex - 11) / 4) for m in EDGES[j : j + 2]]
    xlo, xhi = [10 ** ((TABLE2[j][0] + dex - 11 + e) / 4) for e in (-0.005, 0.005)]
    if not left <= xlo <= xhi <= right:
        raise ValueError("Effective mass falls outside the lens bin")
    coeff = [coefficients(r, a0, screened, left * left, right * right) for r in radii]
    lo = support([c[0] for c in coeff], False, left, right, xlo, w, weight_box)
    hi = support([c[1] for c in coeff], True, left, right, xhi, w, weight_box)
    prediction = {"mean_kms": [lo, hi]}
    if radial:
        prediction["individual_radius_kms"] = radial_limits(
            a0, screened, radii, left, right, xlo, xhi, w
        )
    return prediction


def necessary_envelope(j, radii, w, variants, target, dex):
    """Invert a ceiling. A lower bound on the largest required excess, in SI."""

    # In units of 10^-10 m/s², bracket the target with the unsuppressed curve.
    def gap(a):
        levels = [10 ** ((m + dex - 11) / 4) for m in EDGES[j : j + 2]]
        left, right = levels
        xhi = 10 ** ((TABLE2[j][0] + dex - 11 + 0.005) / 4)
        upper = [
            coefficients(r, a * 1e-10, False, left * left, right * right)[1]
            for r in radii
        ]
        return support(upper, True, left, right, xhi, w, variants) - target

    if gap(16.0) < 0:
        raise ArithmeticError("Insufficient upper bracket")
    return 1e-10 * bisect_rising(gap, 0.0, 16.0)


def run():
    data, lens, horizon = [read(path, pin) for path, pin in PINS.items()]
    guards = read(GUARDS, horizon["source_sha256"])
    thermal = horizon["thermal"]
    ds = thermal["horizon_acceleration_m_s2"]
    sign_max = thermal["cases"]["only_charge_the_sign"]["upper_acceleration_m_s2"]
    if not isclose(ds / 32, sign_max, rel_tol=1e-10) or not isclose(
        ds, 299792458**2 / thermal["radius_m"], rel_tol=1e-10
    ):
        raise ValueError("Inconsistent horizon calibration")
    sparc = lens["fitted_sparc_a0_m_s2"]
    bootstrap = lens["sparc_cluster_bootstrap_95pct_m_s2"]
    models = {
        "baryons": (0.0, False),
        "guard_ceiling": (sign_max, False),
        "rotation": (sparc, False),
        "horizon_ratio": (ds / (2 * pi), False),
        "horizon_ratio_exponential": (ds / (2 * pi), True),
    }
    rows = [d for d in data["rows"] if 50 < d["radius_kpc"] < 300]
    radii = [d["radius_kpc"] for d in rows]
    if radii != [62.71, 85.24, 115.88, 157.52, 214.12, 291.07]:
        raise ValueError("Incomplete radial records")
    groups = []
    for j, (log_mass, v, sigma) in enumerate(TABLE2):
        speeds, stat, syst = zip(*(d["velocity_stat_sys"][j] for d in rows))
        w = weights(stat)
        variants = [
            weights([s + e for s, e in zip(stat, errors, strict=True)])
            for errors in product((-0.005, 0.005), repeat=len(w))
        ]
        if abs(dot(w, speeds) - v) > 0.05:
            raise ValueError("Table 1 weighting fails to reproduce Table 2")
        bias = max(dot(u, syst) for u in variants) + 0.005
        forecasts = {}
        for name, (a, screened) in models.items():
            p = predict(a, screened, j, radii, w, variants, radial=True)
            p["mass_shift_pm_0.1dex_kms"] = [
                predict(a, screened, j, radii, w, variants, dex)["mean_kms"][k]
                for k, dex in enumerate((-0.1, 0.1))
            ]
            # Allow the lowest printed speed, largest statistical error and
            # coherently adverse deprojection error. This is a sensitivity ratio.
            p["shortfall_in_stat_errors"] = (v - 0.05 - bias - p["mean_kms"][1]) / (
                sigma + 0.05
            )
            if name == "rotation":
                p["mass_shift_and_bootstrap_kms"] = [
                    predict(bootstrap[k], False, j, radii, w, variants, dex)[
                        "mean_kms"
                    ][k]
                    for k, dex in enumerate((-0.1, 0.1))
                ]
            forecasts[name] = p
        floor = v - 0.05 - bias - 2 * (sigma + 0.05)
        floors = {
            str(dex): necessary_envelope(j, radii, w, variants, floor, dex)
            for dex in (0.0, 0.1)
        }
        groups.append(
            dict(
                bin_log_mass=EDGES[j : j + 2],
                effective_log_mass=log_mass,
                measured_mean_kms=v,
                statistical_error_kms=sigma,
                mean_from_table1_kms=dot(w, speeds),
                adverse_deprojection_kms=bias,
                two_error_floor_kms=floor,
                necessary_envelope_m_s2_by_mass_shift_dex=floors,
                models=forecasts,
            )
        )
    return dict(
        inputs_sha256={str(p.relative_to(HERE.parents[5])): d for p, d in PINS.items()},
        release=guards["release"],
        manifest_sha256=guards["manifest_sha256"],
        primary_KiDS_table_sha256=data["sha256"],
        accelerations_m_s2={k: v[0] for k, v in models.items()},
        rotation_bootstrap_limits_m_s2=bootstrap,
        radius_kpc=radii,
        stacks=groups,
    )


def rounded(x):
    if isinstance(x, float):
        return float(f"{x:.11g}")
    if isinstance(x, list):
        return [rounded(v) for v in x]
    if isinstance(x, dict):
        return {k: rounded(v) for k, v in x.items()}
    return x


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = HERE / "results.json"
    result = rounded(run())
    if args.write:
        receipt.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif result != json.loads(receipt.read_text()):
        raise SystemExit("Mismatch with archived lensing comparison")
    print(
        "Reproduced the four KiDS stacks at six radii."
        if not args.write
        else "Wrote results."
    )
