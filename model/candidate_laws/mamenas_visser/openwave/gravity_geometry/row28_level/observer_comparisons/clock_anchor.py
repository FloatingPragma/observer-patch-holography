"""Compare the level-202 and CMB-calibrated backgrounds against acoustic data."""

import argparse
from hashlib import file_digest
import json
from pathlib import Path

import camb
from scipy.linalg import solve_triangular
from scipy.optimize import brentq

from acoustic_geometry import background, predictions
from readouts import ALL, COV, MEAN, VAC, Y, chol


RECEIPT = Path(__file__).with_name("clock-anchor.json")
PLANCK_TABLE = (
    "https://wiki.cosmos.esa.int/planck-legacy-archive/images/6/6f/Result_table_2018_68pc_v2.pdf"
)
BAO_SOURCE = "https://arxiv.org/abs/2503.14738"
ACOUSTIC_ANGLE = 0.0104110
ANGLE_ERROR = 0.0000031
OMEGA_B = 0.02237
OMEGA_C = 0.1200


def sha256(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def score(vacuum_rate):
    distances, _, observed = predictions(OMEGA_B, OMEGA_B + OMEGA_C, vacuum_rate, b=1.0)
    held_residual = solve_triangular(chol(ALL), distances - Y, lower=True)
    return {
        "H_Lambda_km_s_Mpc": vacuum_rate,
        "observables": observed,
        "held_BAO_predictions": distances.tolist(),
        "held_BAO_chi2": float(held_residual @ held_residual),
    }


def calibrate(angle):
    def angle_residual(vacuum_rate):
        _, _, early = background(OMEGA_B, OMEGA_B + OMEGA_C, vacuum_rate)
        return early["thetastar"] / 100 - angle

    vacuum_rate = brentq(angle_residual, 50, 61, xtol=1e-7)
    result = score(vacuum_rate)
    if abs(result["observables"]["theta_star_rad"] - angle) > 1e-10:
        raise ArithmeticError("The fitted rate missed its acoustic angle")
    return {"input_theta_star_rad": angle, **result}


def analyze():
    fixed_level = score(VAC)
    angle_residual = fixed_level["observables"]["theta_star_rad"] - ACOUSTIC_ANGLE
    return {
        "camb_version": camb.__version__,
        "anchor": {
            "source": PLANCK_TABLE,
            "likelihood": "Planck TT,TE,EE+lowE+lensing, base flat LambdaCDM",
            "theta_star_rad": ACOUSTIC_ANGLE,
            "theta_star_error_rad": ANGLE_ERROR,
            "fitted_parameter": "H_Lambda_km_s_Mpc",
        },
        "supplied_background": {
            "omega_b": OMEGA_B,
            "omega_cdm": OMEGA_C,
            "spectral_redshift_exponent": 1.0,
            "background_runner": "acoustic_geometry.background",
        },
        "held_BAO": {
            "source": BAO_SOURCE,
            "observations": len(ALL),
            "mean_sha256": sha256(MEAN),
            "covariance_sha256": sha256(COV),
        },
        "fixed_level_202": {
            **fixed_level,
            "vacuum_rate_source": "../results.json, grid[L=202]",
            "theta_star_residual_in_reported_errors": angle_residual / ANGLE_ERROR,
        },
        "central": calibrate(ACOUSTIC_ANGLE),
        "lower_angle": calibrate(ACOUSTIC_ANGLE - ANGLE_ERROR),
        "upper_angle": calibrate(ACOUSTIC_ANGLE + ANGLE_ERROR),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = json.loads(json.dumps(analyze()), parse_float=lambda value: float(f"{float(value):.8g}"))
    if args.write:
        RECEIPT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    elif report != json.loads(RECEIPT.read_text()):
        raise ValueError("The acoustic clock anchor comparison changed")
    print("Verified the fixed level-202 and fitted acoustic comparisons.")


if __name__ == "__main__":
    main()
