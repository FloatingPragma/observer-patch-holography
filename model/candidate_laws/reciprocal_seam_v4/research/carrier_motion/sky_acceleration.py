"""Observable tests of coasting in Pantheon+ and DESI DR2. External targets."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np

RELEASE = "https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/7fc680548d1ea9fe6ee983a89d8b5635bb5784a8/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/Pantheon%2BSH0ES"
TABLE = "1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8"
COV = "abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc"


def read(table, covariance):
    if (
        sha256(table.read_bytes()).hexdigest() != TABLE
        or sha256(covariance.read_bytes()).hexdigest() != COV
    ):
        raise ValueError("Expected the pinned Pantheon+ table and STAT+SYS covariance")
    data = np.genfromtxt(
        table,
        names=True,
        dtype=None,
        encoding="utf-8",
        usecols=("CID", "zHD", "zHEL", "m_b_corr", "IS_CALIBRATOR"),
    )
    n = len(data)
    v = np.fromstring(covariance.read_text(), sep=" ")
    if v[0] != n or len(v) != n * n + 1:
        raise ValueError("Different covariance dimension")
    c = v[1:].reshape(n, n)
    if np.max(abs(c - c.T)) > 3.01e-8 or min(c.diagonal()) <= 0:
        raise ValueError("Invalid covariance")
    # Slight asymmetry in the release. The antisymmetric part cancels in w^T C w.
    return data, (c + c.T) / 2


def compare(data, cov, lower=0.023, equal=False):
    z = data["zHD"]
    use = data["IS_CALIBRATOR"] == 0
    near = use & (lower <= z) & (z < 0.1)
    far = use & (0.3 <= z) & (z < 0.8)
    idx = near | far
    x = np.log1p(z[idx])
    c = cov[np.ix_(idx, idx)]
    weights = np.ones(len(x)) if equal else 1 / c.diagonal()
    a, b = [weights * mask[idx] for mask in (near, far)]
    w = b / sum(b) - a / sum(a)
    model = 5 * np.log10((1 + data["zHEL"][idx]) * x)
    residual = data["m_b_corr"][idx] - model
    delta = w @ residual
    sigma = np.sqrt(w @ c @ w)
    # Synthetic candles on exactly the selected redshifts, same weighting.
    checks = {}
    for name, distance in (
        ("matter_only", -2 * np.expm1(-x / 2)),
        ("coasting", x),
        ("constant_H", np.expm1(x)),
    ):
        checks[name] = float(w @ (5 * np.log10(distance / x)))
    assert abs(sum(w)) < 1e-12 and abs(w @ (residual + 3.0) - delta) < 1e-11
    assert checks["matter_only"] < checks["coasting"] == 0 < checks["constant_H"]
    return {
        "near": [lower, 0.1],
        "far": [0.3, 0.8],
        "weights": "equal" if equal else "inverse diagonal variance",
        "light_curves": [int(s.sum()) for s in (near, far)],
        "unique_ids": [len(set(data["CID"][s])) for s in (near, far)],
        "difference_mag": round(float(delta), 8),
        "sigma_mag": round(float(sigma), 8),
        "geometric_ratio": round(float(10 ** (delta / 5)), 8),
        "controls_mag": {k: round(v, 8) for k, v in checks.items()},
    }


def ruler():
    folder = Path(__file__).resolve().parents[5] / "code/cosmology/paid_trail_bao"
    mean, cov = [
        folder / f"desi_gaussian_bao_ALL_GCcomb_{s}.txt" for s in ("mean", "cov")
    ]
    hashes = [sha256(p.read_bytes()).hexdigest() for p in (mean, cov)]
    if hashes != [
        "9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585",
        "252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509",
    ]:
        raise ValueError("Expected DESI DR2 all-tracer vector and covariance")
    z, d = np.loadtxt(mean, usecols=(0, 1), unpack=True)
    kinds = np.loadtxt(mean, usecols=2, dtype=str, skiprows=1)
    c = np.loadtxt(cov)
    assert kinds[0] == "DV_over_rs" and z[0] == min(z)
    # DV^3 = DM^2 z DH. Normalize by the exact coasting factors at low z.
    low = np.zeros_like(z)
    low[0] = ((1 + z[0]) / (z[0] * np.log1p(z[0]) ** 2)) ** (1 / 3)

    def estimate(w):
        return [round(float(v), 8) for v in (w @ d, np.sqrt(w @ c @ w))]

    radial = []
    for j in np.flatnonzero(kinds == "DH_over_rs"):
        w = np.zeros_like(z)
        w[j] = 1 + z[j]
        radial.append(
            {
                "z": float(z[j]),
                "normalized_DH": estimate(w),
                "minus_low": estimate(w - low),
            }
        )
    return {
        "scope": "DESI DR2 Gaussian compression. Common comoving ruler and flat FLRW. Values and marginal standard errors. All contrasts share the low point.",
        "release": "https://github.com/CobayaSampler/bao_data/tree/b7b8a36e9bccb063081f811f323cada21ab5fbdd/desi_bao_dr2",
        "mean_cov_sha256": hashes,
        "low_z": float(z[0]),
        "normalized_DV": estimate(low),
        "radial": radial,
    }


def make(table, covariance):
    data, c = read(table, covariance)
    return {
        "scope": "External target. Flat FLRW, transparent propagation and stable standardized luminosities. Conditional errors from the released covariance at fixed corrected redshifts and weights.",
        "table_url": RELEASE + ".dat",
        "table_sha256": TABLE,
        "covariance_url": RELEASE + "_STAT%2BSYS.cov",
        "covariance_sha256": COV,
        "light_curves": len(data),
        "primary": compare(data, c),
        "higher_near_cut": compare(data, c, lower=0.05),
        "equal_weight": compare(data, c, equal=True),
        "DESI_DR2": ruler(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path, required=True)
    parser.add_argument("--cov", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(make(args.table, args.cov), indent=1, allow_nan=False))
