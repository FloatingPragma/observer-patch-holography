"""Exact checks of feasible full-vector and radial-projection controls."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import study


def inverse(matrix):
    n = len(matrix)
    columns = [study.solve(matrix, [int(i == j) for i in range(n)]) for j in range(n)]
    return list(map(list, zip(*columns, strict=True)))


def quadratic_enclosure(lower, upper, indices):
    c = [[study.COV[i][j] for j in indices] for i in indices]
    ci = inverse(c)
    center = [(lower[i] + upper[i]) / 2 - study.Y[i] for i in indices]
    error = [(upper[i] - lower[i]) / 2 for i in indices]
    dual = [sum(v * x for v, x in zip(row, center, strict=True)) for row in ci]
    base = sum(a * b for a, b in zip(center, dual, strict=True))
    reserve = 2 * sum(abs(a) * b for a, b in zip(dual, error, strict=True))
    reserve += sum(
        abs(ci[i][j]) * error[i] * error[j]
        for i in range(len(indices))
        for j in range(len(indices))
    )
    return base - reserve, base + reserve


def bracket(value):
    f = float(value)
    if F(f) == value:
        return f, f
    return float(study.down(f)), float(study.up(f))


def check_point(label, theta, h, ruler_gain, cap=None):
    pairs = [bracket(x) for x in theta]
    low = np.array([x[0] for x in pairs])
    high = np.array([x[1] for x in pairs])
    lo, hi = study.distances(low, high)
    predicted_low = [ruler_gain * F(float(x)) for x in lo]
    predicted_high = [ruler_gain * F(float(x)) for x in hi]
    full = quadratic_enclosure(predicted_low, predicted_high, list(range(13)))
    radial_indices = [i for i, kind in enumerate(study.KINDS) if kind == "DH_over_rs"]
    radial = quadratic_enclosure(predicted_low, predicted_high, radial_indices)
    m, k, r = theta
    vacuum = 1 - m - k - r
    assert m > 0 and k >= 0 and r > 0 and vacuum >= 0 and h > 0 and ruler_gain > 0
    clocks = []
    for z, mean, stat, syst in study.prior.CLOCKS:
        zl = F(z)
        a = study.shape(zl)
        h2 = 10000 * h * h * (1 + sum(t * s for t, s in zip(theta, a, strict=True)))
        low_h, high_h = study.edges(
            mean, str(study.Decimal(stat) ** 2 + study.Decimal(syst) ** 2), study.AGE_K
        )
        assert low_h**2 <= h2 <= high_h**2
        clocks.append(
            {
                "z": float(zl),
                "H_km_s_Mpc": float(h2) ** 0.5,
                "lower": float(low_h),
                "upper": float(high_h),
            }
        )
    baryon = F(".02383") if cap is not None else F(".02235")
    neutrino = F(".003") if cap is not None else F(".00064")
    extra = m * h * h - baryon - neutrino
    assert (
        0 < baryon <= study.BARYON
        and 0 <= neutrino <= study.NEUTRINO
        and extra > 0
        and r * h * h <= study.RADIATION
    )
    ratio = extra / baryon
    if cap is None:
        assert full[1] < study.QMAX
    else:
        assert ratio <= cap and radial[1] < study.QMAX and full[0] > study.QMAX
    return {
        "label": label,
        "normalized_parameters": [str(x) for x in theta],
        "h": str(h),
        "ruler_gain_c_over_H0rd": str(ruler_gain),
        "ruler_Mpc": str(F("299792.458") / (100 * h * ruler_gain)),
        "physical_densities": {
            "matter": str(m * h * h),
            "curvature": str(k * h * h),
            "vacuum": str(vacuum * h * h),
            "radiation": str(r * h * h),
            "baryon": str(baryon),
            "neutrino": str(neutrino),
            "extra_cold": str(extra),
        },
        "extra_cold_per_baryon": str(ratio),
        "ages": clocks,
        "predicted_vector_lower": [str(x) for x in predicted_low],
        "predicted_vector_upper": [str(x) for x in predicted_high],
        "full_13_coordinate_Q_interval": [float(x) for x in full],
        "radial_projection_Q_interval": [float(x) for x in radial],
        "full_Q_upper_exact": str(full[1]),
        "radial_Q_upper_exact": str(radial[1]),
    }


def calibrated_radial_gain(theta):
    lo, hi = study.distances(np.array(theta, float), np.array(theta, float))
    center = (lo + hi) / 2
    idx = np.array(study.KINDS) == "DH_over_rs"
    f = center[idx]
    y = study.YF[idx]
    cov = np.array(study.COV, float)[np.ix_(idx, idx)]
    iv = np.linalg.inv(cov)
    gain = float((f @ iv @ y) / (f @ iv @ f))
    # A rational witness retains the calibration explicitly.
    return F(round(gain * 10**8), 10**8)


def run():
    reference = check_point(
        "high-source full-vector positive control",
        [F(".3"), F(0), F(".000042") / F(".7") ** 2],
        F(".7"),
        F("299792.458") / (70 * 145),
    )
    theta = [F(".186"), F(".64"), F(".0002")]
    radial = check_point(
        "same-region radial projection admits the11/32 source cap",
        theta,
        F(".432"),
        calibrated_radial_gain(theta),
        F(11, 32),
    )
    return {
        "full_vector_positive_control": reference,
        "radial_projection_control": radial,
        "interpretation": "A radial projection uses the marginal6x6 covariance and the SAME ellipsoid threshold25, not a separately chosen6-dimensional threshold or a conditional precision submatrix. Its accepted cap witness fails the full13-coordinate region. Ruler calibration of that witness is retrospective and not an OPH ruler prediction.",
        "sha256": {
            str(Path(p).name): sha256(Path(p).read_bytes()).hexdigest()
            for p in [__file__, study.__file__]
        },
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    out = run()
    path = Path(__file__).with_name("witnesses.json")
    if args.write:
        path.write_text(json.dumps(out, indent=2) + "\n")
    else:
        assert out == json.loads(path.read_text())
    for name in ["full_vector_positive_control", "radial_projection_control"]:
        row = out[name]
        print(
            name,
            "fullQ",
            row["full_13_coordinate_Q_interval"],
            "radialQ",
            row["radial_projection_Q_interval"],
            "extra/baryon",
            float(F(row["extra_cold_per_baryon"])),
        )


if __name__ == "__main__":
    main()
