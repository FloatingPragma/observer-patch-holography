"""Open the astronomical comparison only after freezing the native results."""

import argparse
import json
import sys

import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares
from predict import HERE, digest, record

SKY = HERE.parent / "row28_level" / "observer_comparisons"
sys.path.insert(0, str(SKY))
import acoustic_geometry as acoustic  # noqa: E402
from readouts import C, KIND, VAC, Y, Z  # noqa: E402


def angular_floor():
    # If durations trace the scale factor, Q>=1 implies z_geom>=s.
    # Relax the native model by allowing each positive angular excess its own
    # unconstrained value; radial and isotropic BAO are dropped. In flat space
    # D_M increases, so the best possible angular residual is its positive part.
    angular = KIND == "DM_over_rs"
    covariance = C[np.ix_(angular, angular)]
    assert np.array_equal(covariance, np.diag(np.diag(covariance)))
    sigma = np.sqrt(np.diag(covariance))

    def pieces(x):
        dist, early, _ = acoustic.predictions(*x, VAC, 1.0)
        return (
            np.maximum(dist[angular] - Y[angular], 0) / sigma,
            solve_triangular(acoustic.EARLY_CHOL, early - acoustic.MEAN, lower=True),
        )

    sol = least_squares(
        lambda x: np.concatenate(pieces(x)),
        acoustic.MEAN[1:],
        bounds=np.array([acoustic.BOUNDS[k] for k in ("wb", "wbc")]).T,
        x_scale="jac",
        diff_step=2e-5,
        ftol=3e-10,
        xtol=3e-10,
        gtol=3e-10,
    )
    assert sol.success and not any(sol.active_mask)
    angular_residual, cmb = pieces(sol.x)
    return dict(
        redshifts=Z[angular].tolist(),
        relaxed_angular_residual=angular_residual.tolist(),
        compressed_CMB_residual=cmb.tolist(),
        wb_wbc=sol.x.tolist(),
        numerical_minimum_chi2=float(sol.fun @ sol.fun),
    )


def run():
    inputs = [
        HERE / k
        for k in (
            "native-predictions.json",
            "detector-records.json",
            "environment-predictions.json",
            "environment-detectors.json",
            "tagged-records.json",
            "shared-lines.json",
            "whole-period.json",
        )
    ]
    chain = SKY / "cmb-reweight.json"
    inputs.append(chain)
    full = json.loads(chain.read_text())[
        "level_conditioned_by_HLambda_kernel_km_s_Mpc"
    ]["0.025"]["BAO_and_full_CMB"]
    band = full["interval_95"]
    held = json.loads(inputs[1].read_text())["panels"]["L2_1_near_one"][
        "counts_inference"
    ]
    sky = [(1 + s) ** (b - 1) for s in held["s_99"] for b in band]
    assert max(sky) < 1 < held["Q_99"][0]
    whole = json.loads((HERE / "whole-period.json").read_text())
    full_sky = [
        stretch ** (b - 1)
        for stretch in whole["period_stretch"]["limits"]
        for b in band
    ]
    assert max(full_sky) < 1 < whole["Q"]["limits"][0]
    return dict(
        inputs_sha256={f.name: digest(f) for f in inputs},
        b_best=full["best"],
        b95=band,
        Q_at_s1=full["ratio_at_s1"],
        Q_range_over_held_s_and_sky_b=[min(sky), max(sky)],
        held_99=held,
        full_period_held_Q=whole["Q"],
        Q_range_over_full_period_and_sky_b=[min(full_sky), max(full_sky)],
        compressed_CMB_and_six_angular_BAO_lower_envelope=angular_floor(),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    record("sky-comparison.json", run(), cli.parse_args().write)
    print(
        "Verified the separate astronomical exponent comparison and the angular-distance lower envelope."
    )
