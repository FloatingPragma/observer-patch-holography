"""Compare six radial BAO readings without supplying a matter fraction or sound ruler."""

import argparse
import json
from itertools import combinations
from math import sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from level202_bao import BAO_FILES, C_KM_S, SOURCES, read_bao
from level202_chronometers import MPC_KM, screen_report

OUTPUT = Path(__file__).with_name("runtime") / "radial_ruler.json"


def line_region(x, lower, upper):
    """Vertices for positive intercept and slope in lower <= a+b*x <= upper."""
    matrix = np.column_stack((np.ones_like(x), x))
    normals = np.vstack((matrix, -matrix, -np.eye(2)))
    limits = np.r_[upper, -lower, 0, 0]
    vertices = []
    for i, j in combinations(range(len(limits)), 2):
        pair = normals[[i, j]]
        if abs(np.linalg.det(pair)) < 1e-12:
            continue
        crossing = np.linalg.solve(pair, limits[[i, j]])
        if np.all(normals @ crossing <= limits + 1e-14):
            vertices.append(crossing)
    # Independently check feasibility and both intercept extrema by linear programming.
    lp = [
        linprog([sign, 0], A_ub=normals, b_ub=limits, bounds=(0, None))
        for sign in (1, -1)
    ]
    if not vertices:
        if not all(result.status == 2 for result in lp):
            raise ArithmeticError("Disagreement about existence of a permitted line")
        return []
    ends = [min(v[0] for v in vertices), max(v[0] for v in vertices)]
    if not all(
        result.success and abs(result.x[0] - a) < 1e-11 for result, a in zip(lp, ends)
    ):
        raise ArithmeticError("Independent linear programs disagree on the intercept")
    return vertices


def radial_test(z, readings, errors, vacuum_rate):
    x = (1 + z) ** 3
    critical = norm.isf(0.05 / (2 * len(z)))
    lower_r = np.nextafter(readings - critical * errors, -np.inf)
    upper_r = np.nextafter(readings + critical * errors, np.inf)
    if np.any(lower_r <= 0) or np.any(np.diff(x) <= 0):
        raise ValueError("Expected positive radial bands in increasing redshift order")
    lower, upper = 1 / upper_r**2, 1 / lower_r**2
    picks = np.array([0, -1])
    held = []
    for i in range(1, len(z) - 1):
        t = (x[i] - x[0]) / (x[-1] - x[0])
        weights = np.array([1 - t, t])
        predicted = 1 / sqrt(weights @ (1 / readings[picks] ** 2))
        forecast = [1 / sqrt(weights @ upper[picks]), 1 / sqrt(weights @ lower[picks])]
        held.append(
            dict(
                z=z[i],
                radial_observed=readings[i],
                radial_forecast=predicted,
                forecast_band=forecast,
                observation_band=[lower_r[i], upper_r[i]],
                intervals_intersect=bool(
                    lower_r[i] <= forecast[1] and forecast[0] <= upper_r[i]
                ),
            )
        )
    vertices = line_region(x, lower, upper)
    if not vertices:
        raise ValueError(
            "No common affine expansion history inside the six distance bands"
        )
    a = [max(0.0, min(v[0] for v in vertices)), max(v[0] for v in vertices)]
    product = [C_KM_S * sqrt(v) for v in a]
    return dict(
        z=z.tolist(),
        observed=readings.tolist(),
        marginal_sigma=errors.tolist(),
        gaussian_simultaneous_multiplier=critical,
        four_interior_readings=held,
        positive_intercept_slope_vertices=[v.tolist() for v in vertices],
        H_vacuum_times_rd_km_s=product,
        conditional_rd_Mpc=[p / vacuum_rate for p in product],
    )


def run():
    z, names, dr2, replacement = read_bao()
    selected = np.flatnonzero(names == "DH_over_rs")
    h = float(screen_report()["level202"]["H_dS_s_minus_1"]) * MPC_KM

    def evaluate(data):
        mean, cov = data
        return radial_test(
            z[selected], mean[selected], np.diag(cov)[selected] ** 0.5, h
        )

    main = evaluate(dr2)
    changed = evaluate(replacement)
    # A common change of distance units leaves the interpolation residuals in
    # units of their errors unchanged and divides the inferred ruler by that factor.
    scaled = evaluate((2 * dr2[0], 4 * dr2[1]))
    if not np.allclose(
        np.array(scaled["conditional_rd_Mpc"]) * 2, main["conditional_rd_Mpc"]
    ):
        raise ArithmeticError("Acoustic scale transformation failed")
    x = (1 + z[selected]) ** 3
    injected = 1 / np.sqrt(0.0007 + 0.00025 * x)
    errors = np.asarray(main["marginal_sigma"])
    bands = main["gaussian_simultaneous_multiplier"] * errors

    def compatible(values):
        return bool(
            line_region(x, 1 / (values + bands) ** 2, 1 / (values - bands) ** 2)
        )

    if not compatible(injected):
        raise ArithmeticError("A common matter and vacuum history was excluded")
    warped = injected.copy()
    warped[2] *= 1.20
    if compatible(warped):
        raise ArithmeticError(
            "A localized 20 percent change at z=0.934 went undetected"
        )
    return dict(
        DESI_source=SOURCES["DR2_distance_release"],
        input_sha256=BAO_FILES,
        replacement_source=SOURCES["DR2_full_shape_Lyman_alpha"],
        assumptions="Published Gaussian marginal errors, a common comoving ruler, usual radial redshift-distance relation, and H squared affine in (1+z) cubed with nonnegative coefficients. The last interval also assumes the conditional Level 202 vacuum calibration.",
        H_vacuum_level202_km_s_Mpc=h,
        DESI_DR2=main,
        alternative_forest=changed,
        controls=dict(
            common_distance_dilation=2,
            changed_radial_redshift=float(z[selected[2]]),
            fractional_increase=0.20,
            exact_line_accepted=True,
            altered_reading_rejected=True,
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    report = run()
    if args.verify:

        def compare(stored, computed):
            if isinstance(computed, dict):
                if stored.keys() != computed.keys():
                    raise ValueError("Receipt fields changed")
                for key in computed:
                    compare(stored[key], computed[key])
            elif isinstance(computed, list):
                for left, right in zip(stored, computed, strict=True):
                    compare(left, right)
            elif isinstance(computed, (float, np.floating)):
                np.testing.assert_allclose(stored, computed, rtol=1e-10, atol=1e-13)
            elif stored != computed:
                raise ValueError("Receipt and replay differ")

        compare(json.loads(OUTPUT.read_text()), report)
    else:
        OUTPUT.write_text(json.dumps(report, indent=2) + "\n")
    print(report["DESI_DR2"]["conditional_rd_Mpc"])
