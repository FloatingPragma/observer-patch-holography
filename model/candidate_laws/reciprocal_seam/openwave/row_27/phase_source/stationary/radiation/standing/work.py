"""Total conserved work including the cutoff and zero-flux correction."""

import numpy as np
from . import modes as m


def total(period, r, np_=m.NP, na=m.NA):
    """Expected work for radial waves and the common value of all three controls."""
    assert 2 * r + 3 < period and na % 6 == 0
    lam, w, _, k = m.modes(np_, na)
    n = period**2 - (1 + 3 * r * (r + 1))
    # Representatives (i,j) for each orbit of six points, excluding the centre.
    i, j = np.tril_indices(r)
    i = r - i
    # Ordered inside and outside pairs on the boundary in the same sector.
    v = np.arange(r)
    a, b = np.tile(r - v, 2), np.tile(v, 2)
    e = np.r_[np.zeros(r, int), np.ones(r, int)]
    A, B = np.r_[a + e, r + 1], np.r_[b + 1 - e, -1]
    a, b = np.r_[a, r], np.r_[b, 0]
    edges = 6 * len(a)
    # Angular controls transform by a double angle. Within an orbit each
    # contributes half its squared two-component norm and has zero cross term.
    orbit = np.array([[6.0, 0.0, 0.0], [6.0, 3.0, 3.0]])
    az = k[:, :, 0]
    weights = np.stack((np.ones_like(az), m.angular(az, 1) - 1, m.angular(az, 2) - 1))
    weights = weights[:, :, : na // 2] * (2 / na)
    result = np.zeros(2)
    u = np.arange(-1, r + 2)[:, None]
    for idx, (ev, prob) in enumerate(zip(lam, w, strict=True)):
        x, y = k[idx, : na // 2].T
        # cos(i*x+j*y) for the whole wedge in two matrix products.
        h = np.vstack((np.cos(u * y).T, -np.sin(u * y).T))
        q = np.hstack((np.cos(u * x), np.sin(u * x)))
        W = np.tile(weights[:, idx], (1, 2))
        values = (q[None] * W[:, None, :]) @ h
        inside = values[:, i + 1, j + 1]
        left = values[:, a + 1, b + 1]
        right = values[:, A + 1, B + 1]
        norm = 1 + orbit @ np.einsum("ij,ij->i", inside, inside)
        outside = -(1 + 6 * inside[0].sum()) / n
        # Sum of gradient squares of the zero-extended cropped eigenfunction.
        grad = ev * norm + orbit @ np.einsum("ij,ij->i", left, right)
        magnetic = grad + edges * outside**2 - 12 * left[0].sum() * outside
        result += prob * (
            norm + n * outside**2 - magnetic / 36 + (1 / ev - 1 / 36) * grad
        )
    return result * m.H / (2 * m.KAPPA)
