"""Sound-horizon-free BAO inequalities for every everywhere nonaccelerating flat history."""

import math
import numpy as np
from scipy.stats import norm, beta
from astronomy import DESI, desi
from common import result

MOCKS = 2**19
SEED = 280028


def run():
    hashes = desi()["source_sha256"]
    raw = np.loadtxt(
        DESI / "desi_gaussian_bao_ALL_GCcomb_mean.txt", dtype=str, skiprows=1
    )
    cov = np.loadtxt(DESI / "desi_gaussian_bao_ALL_GCcomb_cov.txt")
    z, measured, kind = raw[:, 0].astype(float), raw[:, 1].astype(float), raw[:, 2]
    coords = np.eye(len(measured))
    redshifts = sorted(set(z[kind == "DM_over_rs"]))
    dx = {0.0: np.zeros(len(z))}
    h = {}
    for u in redshifts:
        dx[u] = coords[(z == u) & (kind == "DM_over_rs")][0]
        h[u] = (1 + u) * coords[(z == u) & (kind == "DH_over_rs")][0]
    contrasts, labels = [], []
    for j, b in enumerate(redshifts):
        for a in [0.0, *redshifts[:j]]:
            loggap = math.log((1 + b) / (1 + a))
            delta = dx[b] - dx[a]
            contrasts.append(delta - loggap * h[b])
            labels.append([a, b, "lower integral bound"])
            if a:
                contrasts.extend([loggap * h[a] - delta, h[a] - h[b]])
                labels.extend(
                    [[a, b, "upper integral bound"], [a, b, "endpoint monotonicity"]]
                )
    mat = np.stack(contrasts)
    assert mat.shape == (51, 13)
    # A constant (1+z) DH makes all inequalities equalities and attains the
    # worst-case tail for the maximum of the standardized violations.
    coast = np.zeros(len(z))
    for i, (zz, k) in enumerate(zip(z, kind)):
        if k == "DH_over_rs":
            coast[i] = 1 / (1 + zz)
        elif k == "DM_over_rs":
            coast[i] = math.log1p(zz)
    np.testing.assert_allclose(mat @ coast, 0, atol=5e-16)
    errors = np.sqrt(np.diag(mat @ cov @ mat.T))
    rows = mat / errors[:, None]
    signed = -rows @ measured
    statistic = float(max(signed))
    rng = np.random.default_rng(SEED)
    factor = rows @ np.linalg.cholesky(cov)
    exceed = 0
    for _ in range(MOCKS // 4096):
        draws = rng.standard_normal((4096, len(z)))
        exceed += int(np.count_nonzero(np.max(draws @ factor.T, axis=1) >= statistic))
    lo = 0.0 if not exceed else beta.ppf(0.005, exceed, MOCKS - exceed + 1)
    hi = 1.0 if exceed == MOCKS else beta.ppf(0.995, exceed + 1, MOCKS - exceed)
    return dict(
        source_sha256=hashes,
        covariance_used=True,
        redshifts=redshifts,
        seed=SEED,
        constraints=[
            dict(
                interval=item[:2],
                observable=item[2],
                value=float(a),
                standard_error=float(b),
                violation_in_sigma=float(s),
            )
            for item, a, b, s in zip(labels, mat @ measured, errors, signed)
        ],
        worst=labels[int(np.argmax(signed))],
        statistic=statistic,
        simultaneous_bonferroni_upper_tail=min(1.0, len(labels) * norm.sf(statistic)),
        simultaneous_tail_mc=dict(
            exceed=exceed,
            draws=MOCKS,
            estimate=exceed / MOCKS,
            exact_binomial_99=[lo, hi],
        ),
    )


if __name__ == "__main__":
    result("expansion-shape", run())
