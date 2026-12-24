"""Remove the shared first-contact response before comparing the two readings."""

from functools import lru_cache

from flint import ctx
import numpy as np
from scipy.stats import chi2, norm

from . import moments, panel, response, spectrum


def calibration(grid):
    """Return detector-by-source cross moments, interleaving the two entries per ring."""
    incidence = abs(response.circuits(grid).turn.sign().toarray())
    lengths = incidence.sum(axis=1)
    ends, edges = np.nonzero(incidence)
    pairs = ends[np.argsort(edges)].reshape(-1, 2)
    row = np.column_stack((1/lengths, -1/(np.sqrt(12.)*lengths**2)))
    n = grid.corners
    matrix = np.zeros((n, 2, n, 2))
    with ctx.workprec(128):
        rays = moments.projectors()

        @lru_cache(maxsize=None)
        def blocks(word):
            local = [moments.response(word, p)[1:] for p in rays]
            common = [moments.shared(word, p) for p in rays]
            return np.array(local, float), np.array(common, float)

        for sites, ids, _ in grid.rings:
            for i, contacts in zip(sites, ids, strict=True):
                own, common = blocks(tuple(grid.port[contacts]))
                matrix[i, :, i, :] = own
                for k, e in enumerate(contacts):
                    j = pairs[e].sum()-i
                    matrix[i, :, j, :] = np.outer(common[:, k], row[j])
    return matrix.reshape(2*n, 2*n)


def weights(raw, inverse):
    """Four contrasts on the measured traces with their full joint error covariance."""
    count, corners, _ = raw.shape
    x = response.columns(raw).reshape(count, corners, 2)
    blocks = inverse.reshape(corners, 2, 2*corners)
    # First index of each contrast labels the input. Second labels the dual reading.
    w = np.einsum('nci,cjr->ijnr', x, blocks, optimize=True).reshape(4, -1)/(count*corners)
    return w, 3*w@w.T


def coefficients(w, y):
    measurements = np.swapaxes(y, 0, 1).reshape(panel.WIDTH, -1)
    return measurements@w.T


def mixed(values, cov):
    # Both mixed terms share the same detector readings on each report.
    pair = values[:, 1:3]
    whitened = np.linalg.solve(np.linalg.cholesky(cov[1:3, 1:3]), pair.T)
    score = float(np.sum(whitened**2))
    return dict(score=score, df=pair.size, tail=float(chi2.sf(score, pair.size)))


def later(values, cov):
    white = np.linalg.solve(np.linalg.cholesky(cov), values.T).T
    return dict(values=values.tolist(), mixed=mixed(values[1:], cov),
                common=response.rank_test(white, 2))


def analyse(grid, raw, original, aligned):
    matrix = calibration(grid)
    inv = np.linalg.inv(matrix)
    np.testing.assert_allclose(inv@matrix, np.eye(len(inv)), atol=1.e-12, rtol=0.)
    w, cov = weights(raw, inv)
    if np.linalg.matrix_rank(cov) < 4:
        return dict(status='deficient')
    before = coefficients(w, original)
    after = coefficients(w, aligned)
    np.testing.assert_allclose(before[0], after[0], atol=1.e-12, rtol=0.)
    scores = before[0, ::3]/np.sqrt(cov.diagonal()[::3])
    return dict(status='graded', dimension=len(inv), inverse_norm=float(np.linalg.norm(inv, np.inf)),
                covariance=cov.tolist(), positive=norm.sf(scores).tolist(),
                mixed=mixed(before[:1], cov), original=later(before, cov), aligned=later(after, cov),
                spectrum=dict(original=spectrum.analyse(w, original, cov, before),
                              aligned=spectrum.analyse(w, aligned, cov, after)))
