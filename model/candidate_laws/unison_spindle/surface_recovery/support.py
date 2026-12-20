"""Identify the signed support of a force balance with noise on both instruments."""

import numpy as np
from scipy.stats import chi2


def variances(width):
    i = np.arange(1, width+1)
    w = np.minimum(i, width+1-i)
    return 6+1.5*np.sum(np.diff(w)**2), (39/25)*np.sum(w**2)


def operator(rows, degree_bound=.4):
    """Sufficient lower scores against an absent or oppositely signed term."""
    g, t, _, n, width = rows
    vx, vz = variances(width)
    length = np.sqrt(np.diag(g))
    size = length/np.sqrt(vz)-np.sqrt(n)
    cross = np.abs(g)
    np.fill_diagonal(cross, 0)
    cost = degree_bound*np.sort(cross, axis=1)[:, -2:].sum(axis=1)
    sigma = np.sqrt(vx+2*vz*degree_bound**2)
    score = (np.abs(t)-cost[:, None])/(length*sigma)[:, None]
    signs = np.where((score > 6) & (size[:, None] > 6), np.sign(t), 0).astype(int)
    return signs, float(size.min()), float(np.sort(score, axis=0)[-2].min())


def ellipses(g, t, square, q, vx, vz):
    """For one contact, cover every two-term support including zero coefficients."""
    low = np.diag(g)-q*vz
    i, j = np.triu_indices(len(g), 1)
    x, y, b = low[i], low[j], g[i, j]
    det = x*y-b**2
    if np.min(np.minimum(x, y)-np.abs(b)) <= 0:
        raise ValueError('need a bounded coefficient region for each pair')
    a = (y*t[i]-b*t[j])/det
    c = (x*t[j]-b*t[i])/det
    radius = q*vx-square+t[i]*a+t[j]*c
    keep = radius >= 0
    if not np.any(keep):
        raise ValueError('all pairs rejected')
    return tuple(v[keep] for v in (i, j, x, y, b, det, a, c, radius))


def certify(rows):
    """Drop the gain bound. Keep both signs and the zero-term alternatives in the test."""
    g, t, sums, n, width = rows
    vx, vz = variances(width)
    q = chi2.isf(1.e-6, n)
    measured = np.diag(g)
    size = np.sqrt(measured/vz)-np.sqrt(n)
    signs = np.zeros_like(t, dtype=int)
    counts, scores, coarse = [], [], []
    for e, square in enumerate(sums):
        u = t[:, e]
        i, j, x, y, b, det, a, c, radius = ellipses(g, u, square, q, vx, vz)
        counts.append(len(i))
        # Bound the coefficient norm over each surviving ellipse.
        lower = np.minimum(x, y)-np.abs(b)
        cap = np.hypot(a, c)+np.sqrt(radius/lower)
        for h in np.argsort(np.abs(u))[-2:]:
            rho = g[h].copy()
            rho[h] = 0.
            p, r = rho[i], rho[j]
            dual = (y*p*p+x*r*r-2*b*p*r)/det
            price = np.abs(p*a+r*c)+np.sqrt(radius*dual)
            coarse.append(((abs(u[h])-price)/np.sqrt(measured[h]*(vx+vz*cap**2))).min())
            # The projection conditions on h. Its error belongs in neither
            # the other coefficients' price nor their noise variance.
            others = np.where(i == h, abs(c)+np.sqrt(radius*x/det), cap)
            others = np.where(j == h, abs(a)+np.sqrt(radius*y/det), others)
            statistic = (abs(u[h])-price)/np.sqrt(measured[h]*(vx+vz*others**2))
            scores.append(statistic.min())
            if size[h] > 6 and statistic.min() > 5.75:
                signs[h, e] = int(np.sign(u[h]))
    return signs, dict(single_pair=int(np.count_nonzero(np.array(counts) == 1)),
                       most_pairs=max(counts), smallest_score=float(min(scores)),
                       coarse_min=float(min(coarse)), coarse_pass=int((np.array(coarse) > 5.75).sum()),
                       smallest_norm_excess=float(size.min()),
                       total_terms=int(np.count_nonzero(signs)))
