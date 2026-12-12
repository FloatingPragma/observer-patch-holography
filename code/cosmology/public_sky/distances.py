"""Check how the released 13 DESI BAO distances select among the public CMB draws."""

from hashlib import sha256

import numpy as np
from scipy.linalg import solve_triangular

from posteriors import HERE, chains, moments, targets

DATA = HERE.parent / "paid_trail_bao"
SOURCE = "https://github.com/CobayaSampler/bao_data/tree/b7b8a36e9bccb063081f811f323cada21ab5fbdd/desi_bao_dr2"
HASHES = {
    "mean": "9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585",
    "cov": "252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509",
}


def survey():
    files = {}
    for k, pin in HASHES.items():
        path = DATA / f"desi_gaussian_bao_ALL_GCcomb_{k}.txt"
        if sha256(path.read_bytes()).hexdigest() != pin:
            raise ValueError(f"Changed survey {k}")
        files[k] = path
    z, y = np.loadtxt(files["mean"], usecols=(0, 1), unpack=True)
    which = np.loadtxt(files["mean"], dtype=str, skiprows=1, usecols=(2,))
    cov = np.loadtxt(files["cov"])
    np.testing.assert_allclose(cov, cov.T)
    if len(z) != 13 or cov.shape != (13, 13):
        raise ValueError("Different DESI vector")
    return z, y, which, cov


def distances(z, which, h0, matter, vacuum, ruler, points=16):
    """Flat low-z conversion. Treat the residual energy fraction as radiation."""
    node, weights = np.polynomial.legendre.leggauss(points)
    if np.any(1 - matter - vacuum < -1e-7):
        raise ValueError("Negative radiation fraction")
    radiation = np.maximum(1 - matter - vacuum, 0)
    scale = 299792.458 / (h0 * ruler)
    values = {}
    for redshift in np.unique(z):
        def inverse(u):
            return (vacuum + matter*(1 + u)**3 + radiation*(1 + u)**4)**(-.5)
        dh = scale * inverse(redshift)
        dm = scale * redshift / 2 * sum(w*inverse(redshift*(1+x)/2) for x, w in zip(node, weights))
        values[redshift] = {"DM_over_rs": dm, "DH_over_rs": dh, "DV_over_rs": (redshift*dh*dm**2)**(1/3)}
    return np.stack([values[t][kind] for t, kind in zip(z, which, strict=True)], axis=-1)


def chi(cov, diff):
    whitened = solve_triangular(np.linalg.cholesky(cov), diff.T, lower=True)
    return (whitened**2).sum(axis=0)


def baseline(z, y, which, c):
    """Fixed-shape scale check, with exactly the same dust fraction and ruler."""
    om, rd = .3153, 147.05
    answer = {}
    for label, h in [("reference", 67.4), ("screen", targets()["H_Lambda"] / np.sqrt(1 - om))]:
        pred = distances(z, which, h, om, 1 - om, rd)
        a = np.linalg.solve(c, pred)
        gain = y @ a / (pred @ a)
        answer[label] = dict(H0=h, fixed_chi2=chi(c, y-pred), best_ruler_Mpc=rd/gain,
                             free_ruler_chi2=chi(c, y-gain*pred), prediction=pred.tolist())
    left, right = answer.values()
    np.testing.assert_allclose(left["free_ruler_chi2"], right["free_ruler_chi2"], rtol=1e-12)
    return dict(dust_fraction=om, ruler_Mpc=rd, **answer)


def analyse():
    z, y, which, c = survey()
    cmb, joint = (np.vstack(chains(k)) for k in ("CMB", "joint"))
    _, w, ns, h0, de, m, rd = cmb.T
    v = de * (h0/100)**2
    pred = distances(z, which, h0, m, de, rd)
    np.testing.assert_allclose(pred[::97], distances(z, which, h0[::97], m[::97], de[::97], rd[::97], 32),
                               atol=2e-11, rtol=0)
    # Validate the low-z expression on different draws with the published BAO chi-square column.
    _, jw, _, jh, jd, jm, jr, published = joint.T
    audit = chi(c, distances(z, which, jh, jm, jd, jr) - y)
    error = audit - published

    def weighted(mask):
        d = pred[:, mask] - y[mask]
        loss = chi(c[np.ix_(mask, mask)], d)
        importance = w * np.exp(-.5*(loss-loss.min()))
        return dict(entries=int(mask.sum()), ns_mean_sd=list(moments(ns, importance)),
                    omega_Lambda_mean_sd=list(moments(v, importance)), H0_mean_sd=list(moments(h0, importance)),
                    inverse_concentration=importance.sum()**2 / (importance @ importance),
                    largest_normalized_weight=importance.max()/importance.sum())

    return dict(source=SOURCE, sha256=HASHES, fixed_dust_comparison=baseline(z, y, which, c),
                joint_chi2_audit=dict(n=len(jw), mean_residual=np.average(error, weights=jw),
                                      rms=np.sqrt(np.average(error**2, weights=jw)),
                                      max_abs=np.max(np.abs(error)), max_centered=np.max(np.abs(error - error.mean()))),
                all_distances=weighted(z > 0),
                single_type={k: weighted(which == k) for k in np.unique(which)},
                leave_one_redshift_out={str(t): weighted(z != t) for t in np.unique(z)})
