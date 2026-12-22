"""Read relative rates from two return measurements at each home."""

import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import eigsh, spsolve

from ....conversion import times
from ....reader import Band
from ..timing.invert import flight_tick
from ..timing.reader import local_advance, ratio


def return_ratio(odd_y, even_loss, error):
    """Same-home tilt and escape. Each preparation uses its own local tick."""
    # The squared-arcsine stencil returns twice the loss coefficient.
    mixing = local_advance(odd_y, error)
    speed = flight_tick([1-v for v in even_loss], error, 1.)
    relative = ratio(speed, mixing)
    return times(relative, relative)


def relative(changed, baseline):
    return [ratio(s, b) for s, b in zip(changed, baseline, strict=True)]


def infer_mixing(routing, total, readings):
    """All homes, one preparation. The eigenvector only proposes a positive witness."""
    n = len(readings)
    if n < 2 or routing.shape != (n, n) or any(r.low <= 0 for r in readings):
        raise ValueError("Unresolved mixing comparison")
    w = diags(total) @ routing
    if (np.max(abs((w-w.T).data), initial=0.) > 1e-10
            or not np.all(w.data >= 0) or not np.all(w.sum(axis=1).A1 > 0)):
        raise ValueError("Need reciprocal contacts")
    lo, hi = np.array([tuple(r) for r in readings]).T
    scale = np.sqrt(2/(lo+hi))
    d = diags(scale)
    _, vectors = eigsh(d @ w @ d, k=1, which="LA", v0=np.ones(n), tol=1e-12)
    v = scale*abs(vectors[:, 0])
    if not np.all(v > 0):
        raise ValueError("No positive witness")
    a = (w @ v)/v
    return Band(float(np.sqrt(np.min(a/hi)))-1e-10,
                float(np.sqrt(np.max(a/lo)))+1e-10)


def network(t, spins):
    """Normalized contact strengths. The diagonal Wilson contribution stays local."""
    n = t.shape[0]//spins
    a = csr_matrix(t).tocoo()
    x, y = a.row//spins, a.col//spins
    mask = x != y
    w = csr_matrix((abs(a.data[mask])**2/spins, (x[mask], y[mask])), shape=(n, n))
    w.eliminate_zeros()
    total = np.asarray(w.sum(axis=1)).ravel()
    if not np.all(total > 0):
        raise ValueError("No outgoing comparison")
    return (diags(1/total) @ w).tocsr(), total


def reconstruct(p, reports):
    """Fix home 0 as the unit. Predict its ratio without reading it."""
    n = p.shape[0]
    if (p.shape != (n, n) or n < 2 or len(reports) != n-1 or not np.isfinite(p.data).all() or
            not all(r.low > 0 for r in reports) or np.any(p.data < 0)
            or not np.all(abs(p.sum(axis=1).A1-1) < 1e-12)):
        raise ValueError("Need one comparison per other home and positive routing")
    interior = p[1:, 1:]
    rhs = p[1:, 0].toarray().ravel()
    lo = diags([r.low for r in reports])-interior
    hi = diags([r.high for r in reports])-interior
    # Certify the signs of both residuals. A strict positive supersolution
    # makes the comparison matrices inverse-positive even with measurement error.
    margin = 1e-11
    upper = spsolve(lo, rhs+margin)
    lower = spsolve(hi, rhs-margin)
    if not (np.all(lower > 0) and np.all(upper >= lower)
            and np.all(lo @ upper-rhs >= margin/2)
            and np.all(hi @ lower-rhs <= -margin/2)):
        raise ValueError("Relative rates unresolved")
    rates = [Band(1., 1.)] + [Band(float(x), float(y)) for x, y in zip(lower, upper, strict=True)]
    held = Band(float((p[0] @ np.r_[1., lower])[0])-1e-13,
                float((p[0] @ np.r_[1., upper])[0])+1e-13)
    return rates, held
