"""Tests of two explicit extrapolations, using the original SPARC and DESI data."""

from collections import defaultdict
import numpy as np
import sympy as sp
from scipy.optimize import linprog
from scipy.stats import chi2
from common import RER, digest, result

SPARC = RER / "code/cosmology/rar_deep_regime/data"
DESI = RER / "code/cosmology/paid_trail_bao"
EXPECTED = {
    "table1.dat": "86771a7f9f7af768ba7932dc57c6a9d81de16a287d98f4cd49bd2b4fb2a42c5c",
    "table2.dat": "7d027e515441c6b4ebbf6aadee0327e6ad81156c4e8b151af2f6d62cb44c3962",
}


def contradiction(rows, extra, numeric_col, numeric_low, numeric_high):
    """Reconstruct an exact Farkas certificate in the catalogue's decimal units."""
    count = len(rows)
    D = np.vstack([-numeric_col, numeric_col, -np.eye(4)])
    rhs = np.r_[-numeric_low, numeric_high, np.zeros(4)]
    dual = linprog(
        rhs,
        A_eq=np.vstack([D.T, np.ones(len(D))]),
        b_eq=[0, 0, 0, 0, 1],
        bounds=(0, None),
        method="highs-ds",
    )
    assert dual.success and dual.fun < 0
    indices = np.flatnonzero(dual.x > 1e-9)
    columns = []
    bounds = []
    keys = []
    for index in indices:
        if index >= 2 * count:
            key = int(index - 2 * count)
            coefficients = [-int(j == key) for j in range(4)]
            bound = 0
            label = f"nonnegative coefficient {key}"
        else:
            ring = int(index % count)
            radius, velocity, error, gas, disk, bulge = map(sp.Rational, rows[ring])
            upper = index >= count
            sign = 1 if upper else -1
            coefficients = [
                sign * v
                for v in (
                    gas * abs(gas),
                    disk * abs(disk),
                    bulge * abs(bulge),
                    radius**2,
                )
            ]
            bound = (
                (velocity + 5 * error + extra) ** 2
                if upper
                else -(max(0, velocity - 5 * error - extra) ** 2)
            )
            label = f"ring {ring} {'upper' if upper else 'lower'}"
        columns.append(coefficients)
        bounds.append(bound)
        keys.append(label)
    M = sp.Matrix(columns).T.col_join(sp.ones(1, len(columns)))
    sol = list(sp.linsolve((M, sp.Matrix([0, 0, 0, 0, 1]))))
    assert len(sol) == 1 and all(w > 0 for w in sol[0])
    impossible = sum(a * b for a, b in zip(bounds, sol[0]))
    assert impossible < 0
    return dict(
        inequalities=keys,
        weights=[str(x) for x in sol[0]],
        negative_rhs=str(impossible),
    )


def sparc():
    assert all(digest(SPARC / name) == v for name, v in EXPECTED.items())
    included = {
        r[:11].strip()
        for r in (SPARC / "table1.dat").read_text().splitlines()
        if int(r[112:115]) <= 2 and float(r[30:34]) >= 30
    }
    galaxies = defaultdict(list)
    for row in (SPARC / "table2.dat").read_text().splitlines():
        fields = row.split()
        if fields[0] in included:
            galaxies[fields[0]].append(fields[2:8])
    assert included == set(galaxies)
    results = []
    for name, rows in sorted(galaxies.items()):
        r, v, err, gas, disk, bulge = np.array(rows, dtype=float).T
        col = np.stack(
            [gas * abs(gas), disk * abs(disk), bulge * abs(bulge), r * r], axis=1
        )
        baseline = col[:, :3] @ [1, 0.5, 0.7]
        attempts = []
        for extra in (0, 5):
            low = np.maximum(0, v - 5 * err - extra) ** 2
            high = (v + 5 * err + extra) ** 2
            lower_each = (low - baseline) / r**2
            upper_each = (high - baseline) / r**2
            lower = max(0.0, max(lower_each))
            upper = min(upper_each)
            x = linprog(
                np.zeros(4),
                A_ub=np.vstack([-col, col]),
                b_ub=np.r_[-low, high],
                bounds=(0, None),
                method="highs",
            )
            assert x.status in (0, 2)
            if x.success:
                assert np.max(np.maximum(low - col @ x.x, col @ x.x - high)) < 1e-5
            attempts.append(
                dict(
                    extra_km_s=extra,
                    fixed_baryons_feasible=bool(lower <= upper),
                    uniform_amplitude_bounds=[float(lower), float(upper)],
                    limiting_radii_kpc=[
                        float(r[lower_each.argmax()]),
                        float(r[upper_each.argmin()]),
                    ],
                    floating_all_three_feasible=bool(x.success),
                )
            )
            if not x.success:
                attempts[-1]["rational_contradiction"] = contradiction(
                    rows, extra, col, low, high
                )
        results.append(dict(galaxy=name, rings=len(rows), tests=attempts))
    return dict(
        source_sha256=EXPECTED,
        galaxies=len(galaxies),
        rings=sum(len(v) for v in galaxies.values()),
        selection="Q=1 or 2, inclination >=30 deg, all published rings, distances and inclinations at catalogue values.",
        model="v^2 = gas|gas| + .5 disk|disk| + .7 bulge|bulge| + A r^2, A>=0 independently by galaxy. Free-template check floats the three nonnegative baryon coefficients.",
        conflicts=[
            dict(
                extra_km_s=x,
                fixed=sum(not g["tests"][k]["fixed_baryons_feasible"] for g in results),
                free=sum(
                    not g["tests"][k]["floating_all_three_feasible"] for g in results
                ),
            )
            for k, x in enumerate((0, 5))
        ],
        individual=results,
    )


def desi():
    base = "desi_gaussian_bao_ALL_GCcomb_"
    mean_file = DESI / (base + "mean.txt")
    cov_file = DESI / (base + "cov.txt")
    assert (
        digest(mean_file)
        == "9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585"
    )
    assert (
        digest(cov_file)
        == "252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509"
    )
    # Same published 13-variable Gaussian release as the project comparison.
    raw = np.loadtxt(mean_file, dtype=str, skiprows=1)
    cov = np.loadtxt(cov_file)
    z = raw[:, 0].astype(float)
    y = raw[:, 1].astype(float)
    typ = raw[:, 2]
    zs = sorted(set(z[typ == "DM_over_rs"]))
    A = np.zeros((len(zs), len(z)))
    for i, redshift in enumerate(zs):
        ratio = 2 * ((1 + redshift) ** 1.5 - (1 + redshift))
        A[i, (z == redshift) & (typ == "DM_over_rs")] = 1
        A[i, (z == redshift) & (typ == "DH_over_rs")] = -ratio
    assert A.shape == (6, 13) and np.all((A != 0).sum(axis=1) == 2)
    diff = A @ y
    covariance = A @ cov @ A.T
    statistic = float(diff @ np.linalg.solve(covariance, diff))
    return dict(
        redshifts=zs,
        calibration_free_contrasts=diff.tolist(),
        errors=np.sqrt(np.diag(covariance)).tolist(),
        chi_squared=statistic,
        dof=6,
        gaussian_tail=float(chi2.sf(statistic, 6)),
        source_sha256={p.name: digest(p) for p in (mean_file, cov_file)},
        hypothesis="Spatially flat pressureless FLRW with zero Lambda and negligible radiation. Gaussian joint BAO likelihood, six linear contrasts of D_M/r_d and D_H/r_d.",
    )


if __name__ == "__main__":
    result("astronomy", dict(uniform_density=sparc(), pressureless_comparison=desi()))
