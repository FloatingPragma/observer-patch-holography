"""Tests for variation with address and direction in a three-mode survey."""
import numpy as np
from scipy.stats import chi2

from ...unison_loom import balance, carrier


def features(C, xyz):
    """Constant, three position components and five even directional components."""
    def unit(v):
        return v/np.linalg.norm(v, axis=1, keepdims=True)

    a, b = np.where(C)[1].reshape(-1, 2).T
    v = unit(xyz)
    n = unit(v[a]+v[b])
    x, y, z = unit(v[b]-v[a]).T
    return np.column_stack((np.ones(len(n)), n, x*x-z*z, y*y-z*z, x*y, x*z, y*z))


def survey(info):
    c, _ = carrier.oriented(info)
    return features(c, carrier.spatial(c)[0])


def project(features, guide, residual, C, K, kick):
    """Linear observations conditional on an independent guide at the stated kick."""
    W = guide[None, :, :]*features.T[:, None, :]
    score = np.einsum('ite,te->i', W, residual)
    field = np.einsum('ite,jte->ij', W, K@W)
    loop = (W@C).reshape(len(W), -1)
    return score, field+3*balance.ALPHA*kick*kick*(loop@loop.T)


def summarize(panels):
    """Remove the shared scalar direction before each spatial test."""
    def test(value, covariance):
        z = np.linalg.solve(np.linalg.cholesky(covariance), value)
        return dict(df=len(z), square=float(z@z), tail=float(chi2.sf(z@z, len(z))))

    results = []
    for group in zip(*panels, strict=True):
        u, H = [np.sum(col, axis=0) for col in zip(*group, strict=True)]
        w = H[1:, 0]/H[0, 0]
        v = u[1:]-w*u[0]
        Q = H[1:, 1:]-np.outer(w, H[0, 1:])
        results.append(dict(position=test(v[:3], Q[:3,:3]),
                            direction=test(v[3:], Q[3:,3:]),
                            joint=test(v, Q)))
    return results
