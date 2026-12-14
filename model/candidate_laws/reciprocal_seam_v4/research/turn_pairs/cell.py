"""Compare the five reference columns with a transferred zero-pitch address."""

import numpy as np
from scipy.linalg import expm

from ... import cell
from ...dynamics import PHASE_DENOMINATOR, RATE
from . import law


def columns(t, *, dress_held=True):
    """Use one charged array above its reference for every lower in the word."""
    h = law.operator((0.,)*3)
    v = law.light(finite=True)[:, 0]
    h = h[:len(v), :len(v)]
    out = []
    leaks = []
    for label, q in zip(cell.LABELS, cell.Q, strict=True):
        _, cost = cell.reference(label)
        live = RATE*np.array([[1., -1.], [-1., 1.]])
        live += np.diag([0, q*q/PHASE_DENOMINATOR])
        live += np.eye(2)*np.dot(cost, cost)/PHASE_DENOMINATOR
        # The lower moves between two arrays, or sits in the held reference.
        # All other negative columns keep their common phase.
        if label == 5:
            both = np.kron(live, np.eye(len(v)))+np.kron(np.eye(2), h)
            y = (expm(-1j*t*both) @ np.r_[v, 0*v]).reshape(2, -1)
        else:
            held = expm(-1j*t*h) @ v if dress_held else v
            y = np.outer(expm(-1j*t*live)[:, 0], held)
        amplitude = y @ v.conj()
        leaks.append(float(np.linalg.norm(y-np.outer(amplitude, v))))
        out.append(amplitude)
    return np.array(out).T, max(leaks)


def audit():
    rows = []
    for t in (1, 2):
        a, leaked = columns(t)
        b, _ = columns(t, dress_held=False)
        old = cell.route(t)
        phase = np.vdot(old, a)/np.vdot(old, old)
        rows.append(dict(count=t, phase=[float(phase.real), float(phase.imag)],
                         error=float(np.max(abs(a-phase*old))), leakage=leaked,
                         mismatched=float(np.linalg.norm(b-phase*old)),
                         without_hold_bell=float(abs(np.vdot(old, b)/5)**2)))
    return rows
