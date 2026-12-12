"""Keep the measured posterior correlations in the common-area comparison."""

import gzip
from hashlib import sha256
from io import BytesIO
from math import pi
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from model import cosmology as calibration  # noqa: E402

PINS = {
    "CMB": "a8e660eddee2a4936f13d7cf357cfc5b6af52e541a4851bd1c80066b56df2f5c",
    "joint": "808d1180e0a9d504ae4b7be1307024b86e6db81229234a7a7a881ebaf35d5a1c",
    "ACT": "bdce36ce611c33dccd5c913c0bf8608a6bcb35d2482d19834fd7e062b2a4e606",
}
CUTS = {"CMB": (0, 30, 50), "joint": (0, 30, 50), "ACT": (50, 60, 70)}


def targets():
    prediction = calibration.postdictions(matter_fraction=None)
    area = float(calibration.PIXEL_AREA)
    if prediction["level"] != 202:
        raise ValueError("Changed reference level")
    n = 20 * 4**202
    lp = float(calibration.PLANCK_LENGTH)
    h = float(prediction["conditional_vacuum"]["H_Lambda_km_s_Mpc"])
    vacuum = (h / 100)**2
    tilt = 1 - area / 48
    # Independent evaluation after cancellation of the common area.
    product = pi * (float(calibration.C * calibration.MPC) / (1e5 * lp))**2 / (12 * n)
    np.testing.assert_allclose(product, (1 - tilt) * vacuum, rtol=1e-14, atol=0)
    pc = 1.630968209403959  # Canonical comparison coordinate of the older tilt templates.
    return dict(level=202, cells=str(n), P=area, P_C=pc, lp_m=lp, ns=tilt, ns_C=1 - pc / 48,
                H_Lambda=h, omega_Lambda=vacuum, omega_Lambda_C=vacuum * area / pc,
                Lambda_per_m2=12 * pi / (n * area * lp**2), product=product)


def chains(label):
    with gzip.open(HERE / (label + ".txt.gz"), "rb") as fp:
        plain = fp.read()
    if sha256(plain).hexdigest() != PINS[label]:
        raise ValueError(f"Unexpected projection digest for {label}")
    x = np.loadtxt(BytesIO(plain))
    if (x.shape[1] != {"ACT": 5, "CMB": 7, "joint": 8}[label] or not np.all(np.isfinite(x)) or np.any(x[:, 1:] <= 0)
            or np.any(x[:, 1] != np.floor(x[:, 1])) or np.any(x[:, 4] >= 1)
            or not np.array_equal(np.unique(x[:, 0]), np.arange(1, 5))):
        raise ValueError(f"Unexpected columns for {label}")
    return [x[x[:, 0] == k] for k in range(1, 5)]


def sample(tables, drop):
    kept = [a[len(a) * drop // 100:] for a in tables]
    cid, w, ns, h0, de = np.vstack(kept)[:, :5].T
    # Retain the reported dark energy density. 1 - Omega_m would include radiation.
    return cid, w, ns, h0, (h0 / 100)**2 * de


def moments(x, w):
    mean = np.average(x, weights=w)
    return mean, np.sqrt(np.average((x - mean)**2, weights=w))


def one(x, w, target):
    mu, sd = moments(x, w)
    order = np.argsort(x)
    cuts = np.searchsorted(w[order].cumsum(), w.sum() * np.array([.025, .16, .5, .84, .975]))
    return dict(mean=mu, sd=sd, q025_q16_median_q84_q975=x[order[cuts]].tolist(),
                offset_in_sd=(target - mu) / sd, weight_at_or_below=int(w[x <= target].sum()),
                fraction_at_or_below=w[x <= target].sum() / w.sum())


def scores(sample, target, detail=False):
    _, w, ns, h0, v = sample
    mu_s, std_s = moments(ns, w)
    mu_v, std_v = moments(v, w)
    u = np.stack((ns - mu_s, v - mu_v), axis=1)
    cov = u.T @ (w[:, None] * u) / w.sum()
    rho = cov[0, 1] / (std_s * std_v)
    displacement = np.array([target["ns"] - mu_s, target["omega_Lambda"] - mu_v])
    d2 = displacement @ np.linalg.solve(cov, displacement)
    a, b = displacement / [std_s, std_v]
    np.testing.assert_allclose(d2, (a*a + b*b - 2*rho*a*b) / (1 - rho*rho), rtol=1e-10)
    ratio = (1 - ns) * v / target["product"]
    result = dict(rows=len(w), weight=int(w.sum()), ns=mu_s, omega_Lambda=mu_v, ns_offset=a,
                  vacuum_offset=b, product_ratio=moments(ratio, w)[0], distance_squared=d2)
    if not detail:
        return result
    result.update(ns=one(ns, w, target["ns"]), omega_Lambda=one(v, w, target["omega_Lambda"]),
                  H0_mean_sd=list(moments(h0, w)), H_Lambda=one(100 * np.sqrt(v), w, target["H_Lambda"]),
                  product_ratio=one(ratio, w, 1), correlation=rho, covariance=cov.tolist(),
                  at_P_C_weight_below_ns=int(w[ns <= target["ns_C"]].sum()),
                  at_P_C_weight_below_vacuum=int(w[v <= target["omega_Lambda_C"]].sum()))
    # Reference ellipses summarize a distribution. Check their actual enclosed weight.
    radius2 = np.einsum("ij,ji->i", u, np.linalg.solve(cov, u.T))
    result["ellipse_weight"] = {str(p): np.average(radius2 <= -2 * np.log(1 - p), weights=w)
                                for p in (.68, .95)}
    return result


def analyse():
    target = targets()
    groups = {}
    for label, cuts in CUTS.items():
        data = chains(label)
        main = sample(data, cuts[0])
        primary = scores(main, target, detail=True)
        if label == "ACT":
            if primary["weight"] != 508985 or primary["at_P_C_weight_below_ns"] != 3114:
                raise ValueError("Does not reproduce the independent ACT marginal")
        groups[label] = dict(projection_sha256=PINS[label], discarded_percent=cuts[0], primary=primary,
                             sensitivity={str(k): scores(sample(data, k), target) for k in cuts[1:]},
                             omit_one={str(i + 1): scores(sample(data[:i] + data[i+1:], cuts[0]), target)
                                       for i in range(4)})
    return dict(target=target, groups=groups)
