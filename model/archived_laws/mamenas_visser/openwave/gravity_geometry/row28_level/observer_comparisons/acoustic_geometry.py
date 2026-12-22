"""Test an emitter-only spectral change using the early CMB covariance and the BAO ruler."""

import argparse
from functools import lru_cache
import json
import math
import os
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
import camb
import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import brentq, least_squares

from readouts import ALL, C_KMS, KIND, SN_B, SN_SIG, VAC, Y, Z, chol, geom_z

HERE = Path(__file__).resolve().parent
# DESI DR2 II, equations 35--36, in the published order. theta_* is in radians.
MEAN = np.array([0.01041, 0.02223, 0.14208])
COV = 1.0e-9 * np.array(
    [
        [0.006621, 0.12444, -1.1929],
        [0.12444, 21.344, -94.001],
        [-1.1929, -94.001, 1488.4],
    ]
)
EARLY_CHOL = np.linalg.cholesky(COV)
DEFAULT = dict(wb=0.02223, wbc=0.14208, vac=VAC, b=1.0)
BOUNDS = dict(wb=(0.019, 0.025), wbc=(0.08, 0.22), vac=(45, 70), b=(0.9, 1.08))


def bg(h0, wb, wc):
    p = camb.CAMBparams()
    p.set_cosmology(
        H0=h0,
        ombh2=wb,
        omch2=wc,
        mnu=0.06,
        nnu=3.044,
        TCMB=2.7255,
        num_massive_neutrinos=1,
        omk=0,
        bbn_predictor="PArthENoPE_880.2_standard.dat",
    )
    return camb.get_background(p)


@lru_cache(maxsize=1)
def radiation_neutrinos():
    # Their present physical density is fixed by temperature and neutrino mass.
    ref = bg(67.36, 0.02237, 0.1200)
    return (67.36 / 100) ** 2 * sum(
        ref.get_Omega(k) for k in ("photon", "neutrino", "nu")
    )


@lru_cache(maxsize=128)
def background(wb, wbc, vac):
    h0 = 100 * math.sqrt((vac / 100) ** 2 + wbc + radiation_neutrinos())
    result = bg(h0, wb, wbc - wb)
    assert abs(h0 * math.sqrt(result.get_Omega("de")) - vac) < 2.0e-7
    return h0, result, result.get_derived_params()


def predictions(wb, wbc, vac, b):
    h0, r, derived = background(wb, wbc, vac)
    s, inv = np.unique(Z, return_inverse=True)
    z = geom_z(s, b)
    rd = derived["rdrag"]
    dm = r.comoving_radial_distance(z, tol=1.0e-9) / rd
    dh = C_KMS * b * (1 + s) ** (b - 1) / (rd * r.hubble_parameter(z))
    dv = np.cbrt(s * dm**2 * dh)
    distances = np.select(
        [KIND == "DM_over_rs", KIND == "DH_over_rs", KIND == "DV_over_rs"],
        [dm[inv], dh[inv], dv[inv]],
        default=np.nan,
    )
    early = np.array([derived["thetastar"] / 100, wb, wbc])
    return (
        distances,
        early,
        dict(
            H0=float(h0),
            rdrag_Mpc=rd,
            rstar_Mpc=derived["rstar"],
            zstar=derived["zstar"],
            theta_star_rad=early[0],
        ),
    )


def residual_parts(p, abundances):
    distances, early, obs = predictions(**p)
    external = (
        np.array([(p["wb"] - 0.02218) / 0.00055])
        if abundances
        else solve_triangular(EARLY_CHOL, early - MEAN, lower=True)
    )
    return (
        solve_triangular(chol(ALL), distances - Y, lower=True),
        external,
        obs,
    )


def fit(names, fixed=None, sn=False, abundances=False):
    base = {**DEFAULT, **(fixed or {})}

    def params(x):
        return {**base, **dict(zip(names, x, strict=True))}

    def res(x):
        p = params(x)
        d, e, _ = residual_parts(p, abundances)
        return np.r_[d, e, (p["b"] - SN_B) / SN_SIG] if sn else np.r_[d, e]

    optimize = least_squares(
        res,
        [base[k] for k in names],
        bounds=np.array([BOUNDS[k] for k in names]).T,
        x_scale="jac",
        diff_step=2.0e-5,
        ftol=3.0e-9,
        xtol=3.0e-9,
        gtol=3.0e-9,
    )
    assert optimize.success and not any(optimize.active_mask)
    p = params(optimize.x)
    d, e, obs = residual_parts(p, abundances)
    return dict(
        parameters=p,
        observables=obs,
        bao_chi2=float(d @ d),
        external_chi2=float(e @ e),
        total_chi2=float(optimize.fun @ optimize.fun),
        dof=len(optimize.fun) - len(names),
    )


def exponent_interval(best, sn):
    def at(b):
        result = fit(("wb", "wbc"), fixed={**best["parameters"], "b": b}, sn=sn)
        return result["total_chi2"] - best["total_chi2"] - 1.0

    mid = best["parameters"]["b"]
    return [
        brentq(at, mid - 0.04, mid, xtol=2.0e-6),
        brentq(at, mid, mid + 0.04, xtol=2.0e-6),
    ]


def analyze():
    fixed = fit(("wb", "wbc"))
    free_vac = fit(("wb", "wbc", "vac"))
    remap = fit(("wb", "wbc", "b"))
    joint = fit(("wb", "wbc", "b"), sn=True)
    for point, sn in [(remap, False), (joint, True)]:
        point["b_profile_68"] = exponent_interval(point, sn)
        point["stretch_ratio_at_s1"] = 2 ** (point["parameters"]["b"] - 1)
    return dict(
        camb_version=camb.__version__,
        mean=MEAN.tolist(),
        covariance=COV.tolist(),
        fixed_level=fixed,
        free_vacuum=free_vac,
        fixed_level_free_exponent=remap,
        fixed_level_free_exponent_plus_DES_width=joint,
        BAO_and_primordial_abundances=dict(
            prior_wb=[0.02218, 0.00055],
            fixed_level=fit(("wb", "wbc"), abundances=True),
            fixed_level_with_compressed_CMB_exponent=fit(
                ("wb", "wbc"), fixed={"b": remap["parameters"]["b"]}, abundances=True
            ),
            fixed_level_free_exponent=fit(("wb", "wbc", "b"), abundances=True),
        ),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    out = json.loads(
        json.dumps(analyze()), parse_float=lambda s: float(f"{float(s):.8g}")
    )
    dest = HERE / "acoustic-geometry.json"
    if args.write:
        dest.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    elif json.loads(dest.read_text()) != out:
        raise ValueError("The acoustic geometry comparison changed")
    print(
        "Verified CAMB acoustic geometry on CMB, abundance, BAO and supernova comparisons."
    )
