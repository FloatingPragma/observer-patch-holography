"""Positive history witnesses with the parent source and released ACT/CAMB inputs."""

import argparse
from hashlib import sha256
import importlib.util
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from .. import measure as parent
from . import projection

HERE = Path(__file__).resolve().parent
CENTERS = np.array([0.006, 0.025])
COEFFICIENTS = np.array([7.70205e-8, 1.601137e-7])


def covariance_distance(y, predicted, C):
    residual = y - predicted
    return float(residual @ np.linalg.solve(C, residual))


def history_models(cert, full_prediction):
    models = json.loads((parent.HERE / "results.json").read_text())["models"]
    om = parent.OMEGA_M / parent.H**2
    orr = parent.OMEGA_R / parent.H**2
    vacuum = 1 - om - orr
    umax = np.log1p(parent.ZSTAR)
    solution = solve_ivp(
        lambda u, _: [
            parent.C
            / (100 * parent.H)
            * np.exp(u)
            / np.sqrt(om * np.exp(3 * u) + orr * np.exp(4 * u) + vacuum)
        ],
        [0, umax],
        [0.0],
        dense_output=True,
        rtol=1e-12,
        atol=1e-10,
    )
    assert solution.success
    us = np.linspace(0, umax, 65537)
    chi = solution.sol(us)[0]
    last = float(solution.sol(umax)[0])

    def z_of_chi(distance):
        return np.expm1(np.interp(distance, chi, us))

    gain = (1.5 * parent.OMEGA_M * 100**2 / parent.C**2) ** 2
    x = np.geomspace(np.exp(-0.5) / CENTERS.max(), np.exp(0.5) / CENTERS.min(), 65537)
    f = projection.intensity(x, CENTERS, COEFFICIENTS)
    out = {}
    for name, record in models.items():
        L = record["side_mpc"]
        radius = L * x
        redshift = z_of_chi(radius)
        g2 = f / (
            record["unwindowed_total_power_mpc3"]
            * gain
            * L
            * (1 + redshift) ** 2
            * (1 - radius / last) ** 2
        )
        peak = int(np.argmax(g2))
        claim = cert["finite_support_and_multiplier_bounds"][name]
        support = []
        for theta in CENTERS:
            low = L * np.exp(-0.5) / theta
            high = L * np.exp(0.5) / theta
            density = record["finite_source_diagnostics"][
                "active_pool_number_density_mpc_minus3"
            ]
            support.append(
                dict(
                    theta=float(theta),
                    chi_mpc=[float(low), float(high)],
                    redshift=[float(z_of_chi(low)), float(z_of_chi(high))],
                    expected_active_template_pools_in_full_shell=float(
                        4 * np.pi / 3 * (high**3 - low**3) * density
                    ),
                )
            )
        out[name] = dict(
            side_mpc=L,
            history=dict(
                core_peak_g=float(np.sqrt(g2[peak])),
                peak_redshift=float(redshift[peak]),
                core_g_upper_from_rational_enclosures=float(
                    math.sqrt(claim["witness_growth_squared_upper"])
                ),
                fixed_mean_nonnegative_density_admitted=claim[
                    "witness_preserves_fixed_mean_nonnegative_density"
                ],
                radial_bumps=support,
                formula="g_core(chi)^2=f(chi/L)/[P0 A_grav^2 L (1+z)^2 (1-chi/chi_star)^2]",
                normalization_extension="g^2=(1-epsilon) a(chi)^2+epsilon+g_core^2; a=(1-(chi/r_anchor)^2)^2 on 0<=chi<=r_anchor, zero outside; epsilon=10^-120, r_anchor=L*10^-9. Bump and anchor supports are disjoint.",
            ),
            bounded_fixed_mean=dict(
                admitted=claim["witness_preserves_fixed_mean_nonnegative_density"],
                predicted=full_prediction
                if claim["witness_preserves_fixed_mean_nonnegative_density"]
                else None,
                prediction_absolute_error_upper_from_positive_extension=claim[
                    "normalization_extension_band_difference_upper"
                ],
                interpretation="The listed ten-band vector is the core witness; the positive g(0)=1 extension has the separately bounded negligible perturbation.",
            ),
            parent_diagnostics=record["finite_source_diagnostics"],
        )
    return out, last


def run():
    y, B, C, official_data = parent.load_data()
    live = (B > 0).any(0)
    ells = np.arange(B.shape[1])
    active_ell = ells[live]
    node, weight = np.polynomial.legendre.leggauss(96)
    t = 0.5 * node
    weight *= 0.5
    weight *= projection.bump(t)
    assert abs(weight.sum() - 1) < 1e-13
    table = parent.window_table(128)
    unbinned = np.zeros_like(ells, dtype=float)
    components = []
    for theta, a in zip(CENTERS, COEFFICIENTS, strict=True):
        q = (active_ell[:, None] + 0.5) * theta * np.exp(-t)[None, :]
        power = np.interp(q, *table, right=0) @ weight
        component = np.zeros_like(unbinned)
        component[live] = a * power
        unbinned += component
        components.append((B @ component).tolist())
    limber = B @ unbinned
    coarse, cm = projection.full_sphere(763, CENTERS, COEFFICIENTS)
    fine, fm = projection.full_sphere(
        763,
        CENTERS,
        COEFFICIENTS,
        radial=96,
        separation=96,
        angular=768,
        orientation=192,
        overlap_points=8193,
    )
    full = B[:, :764] @ fine
    coarse_bin = B[:, :764] @ coarse
    cert = json.loads((HERE / "certificate.json").read_text())
    histories, last = history_models(cert, full.tolist())
    raw = np.loadtxt(parent.HERE / "data/cosmo2017_10K_acc3_lenspotentialCls.dat")
    fid = np.zeros_like(unbinned)
    ii = raw[:, 0].astype(int)
    valid = ii < len(fid)
    fid[ii[valid]] = raw[valid, 5] * 2 * np.pi / 4
    reference = parent.fit_amplitude(y, np.linalg.inv(C), B @ fid)
    spec = importlib.util.spec_from_file_location(
        "released_act_lensing", parent.HERE / "data/act_dr6_lenslike.py"
    )
    official = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(official)
    full_curve = np.zeros_like(unbinned)
    full_curve[:764] = fine
    qofficial = -2 * official.generic_lnlike(
        official_data,
        ells,
        full_curve,
        ells,
        np.zeros_like(unbinned),
        np.zeros_like(unbinned),
        np.zeros_like(unbinned),
        np.zeros_like(unbinned),
        trim_lmax=len(ells) - 2,
    )
    qfull = covariance_distance(y, full, C)
    assert math.isclose(qofficial, qfull, rel_tol=2e-13, abs_tol=1e-11)
    assert qfull < 19
    parent_manifest = parent.HERE / "MANIFEST.sha256"
    bindings = [
        Path(__file__),
        HERE / "projection.py",
        HERE / "certify.py",
        HERE / "PROTOCOL.md",
        HERE / "PROOF.md",
        parent.HERE / "measure.py",
        parent.HERE / "results.json",
        parent.HERE / "provenance.json",
        HERE / "certificate.json",
    ]
    return dict(
        scope="Retrospective positive-history compatibility and conditional mean-vector certificates; no native astronomical formation law or alternate-sky likelihood is demonstrated.",
        sha256={
            str(p.relative_to(parent.ROOT)): sha256(p.read_bytes()).hexdigest()
            for p in bindings
        },
        parent_manifest_sha256=sha256(parent_manifest.read_bytes()).hexdigest(),
        ACT=dict(
            observed=y.tolist(),
            effective_covariance=C.tolist(),
            centers=(B @ ells).tolist(),
            threshold=19,
            covariance_scope="Published lens-only Gaussian compression; source-specific reconstruction and non-Gaussian sampling covariance are not supplied.",
        ),
        controls=dict(
            released_CAMB_reference=reference,
            released_CAMB_reference_fixed=dict(
                predicted=(B @ fid).tolist(),
                covariance_distance=covariance_distance(y, B @ fid, C),
            ),
        ),
        representatives=dict(
            two_bump=dict(
                angular_centers=CENTERS.tolist(),
                coefficients=COEFFICIENTS.tolist(),
                log_half_width=0.5,
                amplitude_origin="Selected after examining ACT; this is a compatibility witness, not an independent OPH prediction.",
                limber=dict(
                    predicted=limber.tolist(),
                    covariance_distance=covariance_distance(y, limber, C),
                    component_predicted=components,
                ),
                full_spherical=dict(
                    predicted=full.tolist(),
                    covariance_distance=qfull,
                    official_minus_two_loglike=float(qofficial),
                    method="Direct double-radial/angular covariance projection of the specified stationary isotropic compact-covariance field; retains unequal-time cross terms and does not invoke Limber.",
                    configuration=fm,
                ),
                numerical_checks=dict(
                    coarse=cm,
                    max_relative_band_refinement=float(
                        np.max(abs(full - coarse_bin) / full)
                    ),
                    max_relative_limber_difference=float(
                        np.max(abs(full - limber) / full)
                    ),
                ),
            )
        ),
        models=histories,
        chi_star_mpc=last,
        conclusion="A fixed-growth wrong-shape result does not exclude arbitrary positive growth. Atomic/64 admits this bounded fixed-mean core, subject to its source history and parent physical/covariance limitations. The exact high-redshift-only continuum certificate is expressly a Limber statement.",
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    out = run()
    path = HERE / "results.json"
    if args.write:
        path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    else:
        assert json.loads(path.read_text()) == out
    print(
        "Full spherical positive-history witness Q=",
        out["representatives"]["two_bump"]["full_spherical"]["covariance_distance"],
        "; fixed-mean atomic/64 admitted=",
        out["models"]["atomic/64"]["bounded_fixed_mean"]["admitted"],
    )


if __name__ == "__main__":
    main()
