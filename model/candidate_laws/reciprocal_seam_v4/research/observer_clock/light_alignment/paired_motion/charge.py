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


def recoil(data, h, v, k, direction=DIRECTION, phase=None):
    """Use a separate optical decoder for the withheld direction and position."""
    x = data.optics @ direction
    x -= x @ (v*v)
    value = float(direction @ k @ direction)
    q = PITCH
    high = value*q*q/2
    low = high*(1-q*q/12)
    psi = v*(np.exp(1j*q*x) if phase is None else phase)
    measured = float(np.vdot(psi, h @ psi).real-v @ (h @ v))
    if not low-1e-11 <= measured <= high+1e-11:
        raise ValueError("Mixed work outside the predicted interval")
    opposite = psi.conj()
    both = expm_multiply(-1j*h, np.column_stack((psi, opposite)))
    move = x @ abs(both)**2
    return dict(direction=value, lower=low, upper=high, work=measured,
                signed_motion=float((move[0]-move[1])/2),
                along=(data.optics.T @ (abs(both[:, 0])**2-abs(both[:, 1])**2)/2).tolist())


def scalar(k, reference):
    ratios = eigvalsh(k, reference)
    error = (ratios[-1]-ratios[0])/(ratios[-1]+ratios[0])
    return dict(ratios=ratios.tolist(), error=float(error))


def local_reference(data, weights, v, k):
    i, j = data.edges.T
    delta = data.optics[i]-data.optics[j]
    reference = delta.T @ ((weights*(v[i]**2+v[j]**2))[:, None]*delta)
    missing = delta.T @ ((weights*(v[i]-v[j])**2)[:, None]*delta)
    np.testing.assert_allclose(reference-missing, k, atol=1e-9, rtol=0)
    return dict(**scalar(k, reference), tensor=reference.tolist(), lost=missing.tolist())


def compare(data, weights, lap, neutral, price, signals=None, home=None):
    h = lap+diags(price)
    v, output = prepare(h)
    k = curvature(data, weights, v, data.positions)
    local = local_reference(data, weights, v, k)
    if signals is not None:
        from . import clock, echo
        left, right = echo.phases(data, echo.JOINT)
        output["echo"] = recoil(data, h, v, k, echo.JOINT, left*right)
        u, y, z = echo.JOINT
        omit = np.array([u, (y-z)/2, (z-y)/2])
        output["omit"] = recoil(data, h, v, k, omit, left)
        output["clock"] = clock.response(h, v, data.optics, output["price"], k,
                                         np.array(local["tensor"]), left*right, PITCH, echo.JOINT)
        clock.moving_reference(output["clock"], signals, v, k, neutral)
        clock.coherent(output["clock"], lap, price, v*v, data.optics)
    if home is not None:
        from . import reader
        output["reading"] = reader.read(data, weights, price, v, h, home)
    return dict(**output, static=float(price @ (v**2)), moving=float(v @ (lap @ v)),
                tensor=k.tolist(), **scalar(k, neutral),
                local=local, mixed=recoil(data, h, v, k))
