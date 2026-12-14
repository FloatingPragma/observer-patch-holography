"""Ordinary one-count v4 releases with an occupied and a parked reference."""

from functools import reduce
from itertools import product
from math import sqrt

import numpy as np
from scipy.linalg import block_diag, expm

from ... import cell, delivery
from ...dynamics import PHASE_DENOMINATOR, RATE, Sector

I = np.eye(2)
X = I[::-1]
Z = np.diag([1., -1.])
EVEN = np.array([1., 1.])/sqrt(2)
ODD = np.array([1., -1.])/sqrt(2)


def arm(label=5, f=0, n=1):
    """The occupied tip receives the link write even on the doubly filled word."""
    if label not in cell.LABELS or n not in (0, 1, 2):
        raise ValueError("Choose zero, one or two of the same single")
    q = int(cell.Q[label-1])
    return Sector([(0, 1)], {0: label if n else 0, 1: label if n == 2 else 0},
                  [f-(n == 2)*q])


def powers(s, t):
    """Run the actual disjoint release on every column of its word basis."""
    return np.column_stack([s.evolve(t, v) for v in np.eye(len(s.words))])


def product_sum(matrices):
    def join(a, b):
        return np.kron(a, np.eye(len(b)))+np.kron(np.eye(len(a)), b)
    return reduce(join, matrices)


def block(label, f, hand, n, *, t=1, flag=True):
    """Encode the one-link word together with neutral records. Return the whole map."""
    if hand not in (1, -1):
        raise ValueError("Unknown cable sign")
    q = int(cell.Q[label-1])
    field = f if hand > 0 else q-f
    s = arm(label, field, n)
    neutral = arm(4)
    copies = (n if hand > 0 else 0) + int(n == 2 and flag)
    flags = reduce(np.kron, [ODD]*copies+[EVEN]*(3-copies))
    code = Z if hand < 0 and n == 1 else np.eye(len(s.words))
    encode = np.kron(code, flags[:, None])
    h = product_sum([s.hamiltonian]+[neutral.hamiltonian]*3)
    v = powers(neutral, t)
    u = reduce(np.kron, [powers(s, t), v, v, v])
    # Charge all idle fields and the same number of parked stocks in either branch.
    idle = field*field/PHASE_DENOMINATOR+n*2*RATE
    physical = encode.conj().T @ h @ encode
    work = physical-idle*np.eye(len(code))
    out = u @ encode
    read = encode.conj().T @ out
    leak = max(np.linalg.norm(out-encode @ read), np.linalg.norm(h @ encode-encode @ physical))
    return work, np.exp(1j*t*idle)*read, float(leak)


def single(label=5, f=0, t=1):
    u = [block(label, f, hand, 1, t=t)[1] for hand in (1, -1)]
    return block_diag(*u)


def target(label, f):
    return arm(label, f).hamiltonian-I*f*f/PHASE_DENOMINATOR


def certify(label, f):
    m = target(label, f)
    errors = []
    for hand, n in product((1, -1), range(3)):
        price, u, leak = block(label, f, hand, n)
        a = hand*(m if n == 1 else np.array([[np.trace(m) if n else 0.]]))
        errors.append(max(leak, np.linalg.norm(a-price), np.linalg.norm(expm(-1j*a)-u)))
    missing, wrong, _ = block(label, f, 1, 2, flag=False)
    return dict(label=label, field=f, residual=float(max(errors)),
                double_error=float(np.trace(m)-missing[0, 0].real),
                double_phase_error=float(abs(wrong[0, 0]-np.exp(-1j*np.trace(m)))))


def reference(t):
    """Include the four held stocks. Keep both terminals and every live neutral flag."""
    stay, arrive, residuals = [], [], []
    for j in cell.LABELS:
        _, flux = cell.reference(j)
        _, u, leak = block(j, 0, 1, 1, t=t)
        a, b = u[:, 0]*np.exp(-1j*t*np.dot(flux, flux)/PHASE_DENOMINATOR)
        stay.append(a)
        arrive.append(b)
        residuals.append(leak)
    return np.array([stay, arrive]), max(residuals)


def panel():
    """Filter with the parent calibration, irrespective of how well the new output matches."""
    (stay, arrive), leak = reference(2)
    a, b = cell.route(2)
    p = float(min(abs(b)**2))
    clean = arrive*np.sqrt(p)/b
    settings, trials = delivery.operator_state_tables()
    blades = np.array([np.array(y, complex) for _, y in cell.probe_blades()])
    raw = trials @ np.asarray(settings)[:, None]
    corrected = np.asarray(settings).conj().transpose(0, 2, 1)[:, None] @ raw
    exact = np.stack([delivery.detect(x, clean, blades) for x in (raw, corrected)], axis=-1)
    return dict(records=exact.size, residual=float(np.max(abs(exact-p*delivery.parent()))),
                unfiltered=float(np.linalg.norm(np.r_[stay-a, arrive-b])),
                leak=leak, joint=delivery.strengths(exact[delivery.CHART]),
                success=p, refused=float(np.mean(abs(arrive)**2)-p),
                missed=float(np.mean(abs(stay)**2)))
