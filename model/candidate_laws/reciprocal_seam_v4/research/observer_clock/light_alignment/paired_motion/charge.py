"""Lowest mobile columns and measured work curvature on paired reports."""

import numpy as np
from scipy.linalg import eigvalsh
from scipy.sparse import coo_matrix, diags, eye
from scipy.sparse.linalg import eigsh, expm_multiply, splu

from ..... import dynamics


PITCH = 1/8
DIRECTION = np.array([1., 2., -2.])/3


def rates(data, mode):
    p = data.arrival
    if mode == "relay":
        return dynamics.RATE*np.where(data.count == 1, p*(1-p), p*p)
    if mode == "equal":
        return np.full(len(data.edges), dynamics.RATE*p*p)
    if mode == "single":
        return dynamics.RATE*p*(1-p)*(data.count == 1)
    raise ValueError("Unknown motion")


def kinetic(data, weights):
    n = len(data.reports)
    i, j = data.edges.T
    adjacency = coo_matrix((weights, (i, j)), shape=(n, n)).tocsr()
    adjacency += adjacency.T
    return (diags(adjacency.sum(axis=1).A1)-adjacency).tocsr()


def curvature(data, weights, v, points):
    i, j = data.edges.T
    delta = points[i]-points[j]
    return delta.T @ ((2*weights*v[i]*v[j])[:, None]*delta)


def prepare(h):
    """Propose the lowest line, check its bill and obtain a positive lower witness."""
    n = h.shape[0]
    _, proposal = eigsh(h, k=1, which="SA", v0=np.ones(n), tol=1e-12)
    v = abs(proposal[:, 0])
    v /= np.linalg.norm(v)
    e = float(v @ (h @ v))
    residual = float(np.linalg.norm(h @ v-e*v))
    shift = e-1e-7
    z = splu((h-shift*eye(n)).tocsc(), permc_spec="MMD_AT_PLUS_A").solve(np.ones(n))
    if (min(z) <= 0 or min(h @ z-shift*z) < .99 or residual > 1e-10
            or not np.isfinite(z).all()):
        raise ValueError("Unresolved stationary line")
    return v, dict(price=e, floor=shift, residual=residual, overlap=float(v.sum()**2/n),
                   participation=float(1/(v**2 @ v**2)))


def recoil(data, weights, h, v, k):
    """Use a separate optical decoder for the withheld direction and position."""
    x = data.optics @ DIRECTION
    x -= x @ (v*v)
    value = float(DIRECTION @ k @ DIRECTION)
    q = PITCH
    high = value*q*q/2
    low = high*(1-q*q/12)
    psi = v*np.exp(1j*q*x)
    measured = float(np.vdot(psi, h @ psi).real-v @ (h @ v))
    if not low-1e-11 <= measured <= high+1e-11:
        raise ValueError("Mixed work outside the predicted interval")
    opposite = psi.conj()
    both = expm_multiply(-1j*h, np.column_stack((psi, opposite)))
    move = x @ abs(both)**2
    return dict(direction=value, lower=low, upper=high, work=measured,
                signed_motion=float((move[0]-move[1])/2))


def compare(data, weights, lap, neutral, price):
    h = lap+diags(price)
    v, output = prepare(h)
    k = curvature(data, weights, v, data.positions)
    ratios = eigvalsh(k, neutral)
    return dict(**output, static=float(price @ (v**2)), moving=float(v @ (lap @ v)),
                tensor=k.tolist(), ratios=ratios.tolist(),
                error=float((ratios[-1]-ratios[0])/(ratios[-1]+ratios[0])),
                mixed=recoil(data, weights, h, v, k))
