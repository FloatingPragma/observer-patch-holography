"""Close the five-input comparison on matched address registers, including misses."""

import numpy as np
from scipy.linalg import expm

from ... import cell, delivery
from ...dynamics import PHASE_DENOMINATOR, RATE
from . import contact


def columns(t, sort=True, *, price=contact.price, second=None):
    """Price each held reference and transport the full address on the live contact."""
    def propagate(material, route):
        def combined(setting):
            m = setting(material)
            return np.kron(route, np.eye(len(m)))+np.kron(np.eye(len(route)), m)

        h = combined(price)
        if second is None:
            return expm(-1j*t*h)[:, 0]
        start = expm(-.5j*t*h)[:, 0]
        return expm(-.5j*t*combined(second)) @ start

    waves = {i: propagate(i, np.zeros((1, 1))) for i in cell.LABELS}
    active = []
    orders = []
    errors = []
    for i, charge in zip(cell.LABELS, cell.Q, strict=True):
        tail, f = cell.reference(i)
        x = RATE*np.array([[1., -1.], [-1., 1.]])
        x += (np.diag([0, charge**2])+np.eye(2)*np.dot(f, f))/PHASE_DENOMINATOR
        y = propagate(i, x).reshape(2, -1)
        z = y @ waves[i].conj()
        errors.append(float(np.linalg.norm(y-np.outer(z, waves[i]))))
        active.append(z)
        orders.append(sorted((i, *tail)) if sort else (i, *tail))
    gram = np.array([[np.prod([np.vdot(waves[i], waves[j]) for i, j in zip(a, b, strict=True)])
                      for b in orders] for a in orders])
    return np.array(active).T, gram, max(errors)


def table(sort=True, *, price=contact.price, second=None):
    """Use the original conclusive filter and the actual address overlaps."""
    (stay, arrival), gram, residual = columns(2, sort, price=price, second=second)
    base = cell.route(2)[1]
    p = float(min(abs(base)**2))
    clean = arrival*np.sqrt(p)/base
    e, u = np.linalg.eigh(gram)
    settings, trials = delivery.operator_state_tables()
    blades = np.array([np.array(b, complex) for _, b in cell.probe_blades()])
    raw = trials @ np.asarray(settings)[:, None]
    corrected = np.asarray(settings).conj().transpose(0, 2, 1)[:, None] @ raw
    reference = delivery.parent()
    panel = np.zeros_like(reference)
    for weight, vector in zip(e, u.T, strict=True):
        if weight > 1e-12:
            received = clean*vector.conj()*np.sqrt(weight)
            for arm, t in enumerate((raw, corrected)):
                panel[..., arm] += delivery.detect(t, received, blades)
    return dict(checked=int(panel.size), success=p, leakage=residual,
                bell=float(np.mean(gram).real), ranks=delivery.strengths(panel[delivery.CHART]),
                maximum=float(np.max(abs(panel-p*reference))),
                refused=float(np.mean(abs(arrival)**2)-p), missed=float(np.mean(abs(stay)**2)))
