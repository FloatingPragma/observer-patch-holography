"""One free count between two spatial charge phases on the full reflecting chart."""

from math import comb, factorial

import numpy as np
from scipy.sparse import eye, bmat
from scipy.sparse.linalg import expm_multiply

from .. import supply, transport

PITCH = 1/4
MIXED = np.array([1., 2., -2.])/3
DIRECTIONS = np.vstack((np.eye(3), MIXED))
ORDER = 20


def reversal(q):
    """Rail interchange with opposite sign, together with a swap of the copies."""
    n = q.shape[0]//4
    switch = eye(4*n, format="csr")
    f = switch[np.arange(4*n).reshape(2, 2, n)[:, ::-1].ravel()]
    return bmat([[None, -f], [f, None]], format="csr")


def ends(ports):
    """Constant on B. Opposite signs between copies on A. Neither separates the tags."""
    n = len(ports.reports)
    plane = np.ones(2*n)/np.sqrt(2*n)
    source = np.kron(np.eye(2), plane[:, None])
    odd = plane.copy()
    odd[n:] *= -1
    detector = np.kron(np.eye(2), odd[:, None])
    return np.vstack((0*source, source)), np.vstack((detector, 0*detector))


def apply(h, v):
    """Count once. The norm bound in the experiment is below 1.2."""
    wave = term = v
    for j in range(1, ORDER+1):
        term = (-1j/j)*(h @ term)
        wave = wave+term
    return wave


def matrix(ports, h, k, evolve=apply):
    source, detector = ends(ports)
    phase = np.tile(np.exp(1j*(ports.positions @ k)), 8)[:, None]
    both = np.hstack((phase, phase, phase.conj(), phase.conj()))
    output = both.conj()*evolve(h, both*np.tile(source, (1, 2)))
    return detector.conj().T @ (output[:, :2]-output[:, 2:])/2


def observed(ports, vector=True, audit=False):
    m = supply.price((-2, -1))[1]
    if np.hypot(m, ports.limit) > 1.2:
        raise ValueError("Check spectral range")
    q = ports.operator(coherent=vector)
    h = transport.hamiltonian(q, (-m, m))
    swap = reversal(q)
    if np.max(np.abs(h @ swap+swap @ h)) > 1e-14:
        raise ValueError("Cannot reverse the free count by scalar switches")
    full, half = [np.array([matrix(ports, h, p*v) for v in DIRECTIONS])
                  for p in (PITCH, PITCH/2)]
    if audit:
        direct = matrix(ports, h, PITCH*MIXED, lambda a, b: expm_multiply(-1j*a, b))
        np.testing.assert_allclose(full[-1], direct, rtol=0, atol=2e-13)
    # A real path combination with the same norm budget as either pulse.
    result = dict(full=full, half=half, slope=(8*half-full)/9)
    for row in result.values():
        np.testing.assert_allclose(row[:, 1, 1], -row[:, 0, 0].conj(), rtol=0, atol=2e-13)
        np.testing.assert_allclose(row[:, 1, 0], row[:, 0, 1].conj(), rtol=0, atol=2e-13)
    return result


def error(ports):
    """Bounds for the spatial derivatives on any unit direction, reflections included."""
    d = ports.directions
    c = np.linalg.eigvalsh(d.T @ (ports.weights[:, None]*d))[-1]
    first = np.sqrt(c*ports.limit)/2
    bounds = [1.]
    for j in range(1, 6):
        bounds.append(sum(comb(j-1, r-1)*bounds[j-r]*(first if r == 1 else c/2)
                          for r in range(1, j+1)))
    if 15*np.arcsin(PITCH*first) >= np.pi/2:
        raise ValueError("The fifteen-count comparison folds")
    return dict(first=first, fifth=bounds[5],
                slope=(8*(PITCH/2)**5+PITCH**5)*bounds[5]/(9*factorial(5)),
                taylor=1.2**(ORDER+1)/factorial(ORDER+1))
