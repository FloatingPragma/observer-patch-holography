"""One charged stock on a cubic graph. Each undirected edge costs the same."""

from functools import lru_cache
from math import pi, sqrt

import numpy as np
from scipy import sparse

from ...dynamics import RATE
from ..electric_source.source import charge
from ..port_motion import ports, switch

SIZE = 16
WIDTH = 32
STEPS = 20
SEATS = 48
BITS = tuple(range(5))


@lru_cache(maxsize=4)
def contacts(q):
    """The angular contact exchanges home and tip within each bank."""
    links = ports.links(q)
    blocks = []
    for u in switch.matchings(links):
        m = np.block([[0*u, -u.conj().T], [-u, 0*u]])
        blocks.append(np.kron(np.eye(2), m))
    return tuple(blocks)


def lanes(side, k, *, reverse=False, parked=False, stock=5):
    """Resolve the single central link in each address. k labels the input wave."""
    eye = np.eye(SEATS)
    if parked:
        return np.array([eye]*16+[-eye]*16)
    z = np.diag(np.repeat([1., -1.], 12))
    phase = np.exp(2j*pi*k/SIZE)
    if side not in (0, 1) or stock not in (1, 2, 3, 5):
        raise ValueError("Choose a receiver and charged single")
    result = [np.diag(np.repeat([1., -1.], 24))]*5+list(contacts(charge((-1)**side*stock)))
    for f in (1., -phase):
        gate = np.block([[0*z, f.conjugate()*z], [f*z, 0*z]])
        result.extend([gate]*4+[-gate if reverse else gate])
    return np.array(result+[eye]*6+[-eye]*6)


def mix(bit):
    """The bare signed edges have entries of modulus one."""
    low = np.arange(WIDTH)
    a = low[(low & (1 << bit)) == 0]
    b = a+(1 << bit)
    m = np.zeros((WIDTH, WIDTH))
    m[a, a] = m[b, a] = m[a, b] = 1
    m[b, b] = -1
    return m


def rim(q, pole=0):
    """Five active transport phases in their order around one bearing."""
    n = ports.bearings()
    a = ports.links(q)
    ids = np.flatnonzero(a[pole])
    v = n[ids[0]]-n[pole]*(n[pole] @ n[ids[0]])
    angle = np.arctan2(n[ids] @ np.cross(n[pole], v), n[ids] @ v)
    path = ids[np.argsort(angle)]
    return a[np.roll(path, -1), path]


def edges(gates, twist=None, *, path=None):
    """Forward blocks from hand j to j+1. The reverse is the adjoint."""
    if path is not None:
        if twist is not None or len(path) != 5 or max(abs(abs(path)-1)) > 1e-14:
            raise ValueError("Require five unit links in place of a seam phase")
    else:
        if twist is None:
            twist = 1j
        if abs(abs(twist)-1) > 1e-14:
            raise ValueError("Expected a unit seam phase")
    single = sparse.eye(WIDTH*SEATS, format="csr")
    for j, bit in enumerate(BITS+BITS[::-1]):
        yield sparse.kron(mix(bit), sparse.eye(SEATS), format="csr")
        if j == 4:
            gate = sparse.block_diag([sparse.csr_matrix(u) for u in gates], format="csr")
            yield gate if path is None else path[j]*gate
        elif j == 9:
            sign = np.where(np.arange(WIDTH*SEATS) < SEATS, 1., -1.)
            yield sparse.diags((twist if path is None else 1.)*sign, format="csr")
        else:
            yield path[j]*single if path is not None and j < 5 else single


def generator(blocks):
    """No hand momentum or selected charge line enters the full generator."""
    rows = [[None]*STEPS for _ in range(STEPS)]
    for j, u in enumerate(blocks):
        rows[(j+1) % STEPS][j] = u
    forward = sparse.bmat(rows, format="csr")
    return RATE*(3*sparse.eye(forward.shape[0])-forward-forward.getH())


def ring(turn):
    """Fold all forward unitaries into one boundary condition."""
    u = np.diag([sqrt(2) if j % 2 == 0 else 1. for j in range(STEPS-1)], -1)
    u = u.astype(complex)
    u[0, -1] = turn
    return RATE*(3*np.eye(STEPS)-u-u.conj().T)


def branches(gates, y, twist=1j):
    """Resolve the launch via the actual coherent return, including both senses."""
    launch = np.vstack((y, np.zeros_like(y)))
    value, basis = np.linalg.eigh(gates.mean(axis=0))
    projected = basis.conj().T @ launch
    prob = np.sum(abs(projected)**2, axis=1)
    if abs(prob.sum()-1) > 1e-12 or np.max(abs(value)) >= 1:
        raise ValueError("Invalid launch or degenerate return")
    for x, w, v, output in zip(value, prob, basis.T, projected, strict=True):
        if w == 0:
            continue
        for sign in (-1, 1):
            turn = twist*(x+sign*1j*sqrt(1-x*x))
            yield w/2, turn, np.outer(v, output)/2


def direct(blocks, launch, counts):
    """Independent propagation on all 30,720 vertices of a single wave."""
    h = generator(blocks)
    x = np.zeros(h.shape[0], complex)
    x[:24] = launch
    return sparse.linalg.expm_multiply(-1j*counts*h, x)


def dark(gates, *, twist):
    """Find a launch-invisible mode by subtracting two identical bank lanes."""
    if not np.array_equal(gates[0], gates[1]):
        raise ValueError("Missing duplicate lane")
    w = np.zeros((WIDTH, SEATS), complex)
    w[0, 24] = 1/sqrt(2)
    w[1, 24] = -1/sqrt(2)
    for bit in BITS[::-1]:
        w = mix(bit) @ w/sqrt(2)
    columns = [w.ravel()]
    for j, step in enumerate(edges(gates, twist)):
        columns.append(step @ columns[-1]/(sqrt(2) if j % 2 == 0 else 1.))
    if np.linalg.norm(columns[-1]-twist*columns[0]) > 1e-12:
        raise ValueError("Wrong boundary condition")
    a = np.linalg.eigh(ring(twist))[1][:, 0]
    return (a[:, None]*columns[:-1]).ravel()
