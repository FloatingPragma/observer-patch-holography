"""First-hit renewal of the nine triplet coordinates. No fitting by sender."""

from functools import lru_cache

import numpy as np

from ... import candidate as law
from ..radar import generate
from .reader import SOURCE, arms, contacts, senders


def lift(u):
    return np.kron(u, u.conj())


def instruments(b):
    home = int(arms(b)[0])
    sim = generate.opening(home)
    if sorted(map(sorted, sim.mesh.pair.tolist())) != [
        list(e) for e in zip(*np.where(np.triu(contacts())), strict=True)
    ]:
        raise ValueError("The pair graph differs")
    filters = []
    for extra in (0, 1):
        sim.reserve2[home] = 7 - extra
        sim.reserve2[b] = 6 + extra
        sim.check()
        p, (r, w) = sim.readiness_amplitudes(sim.store_levels(b))
        filters.append((float(p[3]), lift(np.diag(r[:3])), lift(np.diag(w[:3]))))
    kernels = {}
    for index, pair in enumerate(sim.mesh.pair.tolist()):
        if b in pair:
            port = int(sim.mesh.port[index])
            kernels[sum(pair) - b] = (
                sum(lift(law.pulse(port, s * np.pi / 6)[:3, :3]) for s in (-1, 1)) / 2
            )
    return filters, kernels


def calibration():
    filters, _ = instruments(SOURCE)
    return filters[0][0], filters[1][0]


def section(i):
    return slice(9 * i, 9 * (i + 1))


@lru_cache(maxsize=3)
def system(b, control):
    """I minus the full one-offer map in weights out of 1200."""
    filters, quiet = instruments(b)
    prior = np.diag(np.exp(-law.BETA * np.array([0.0, 1.0, 1.0])))
    prior /= prior.trace()
    ident = np.eye(9, dtype=complex)
    d, q = calibration()
    if control:
        # The alternative has fresh independent gates of the same block mean.
        avg = 3 / (np.exp(3 / 16) + 2 * np.exp(2 / 16))
        replace = prior.reshape(-1, 1) * np.eye(3).reshape(1, -1)
    A = np.zeros((180, 180), complex)
    for h in range(20):
        x = section(h)
        _, ready, wait = filters[int(h == b)]
        if control:
            prob = avg * (q / d if h == b else 1)
            ready, wait = prob * replace, (1 - prob) * replace
        A[x, x] += 165 * (ident - ready - wait)
        if not control:
            for j, turn in quiet.items():
                A[x, x] += 26 * (q if h == j else d) * (ident - turn) @ ready
        for j in arms(h):
            move = 2 * d * q * ident
            if h == b:
                move = 2 * d * ready
            elif j == b:
                move = 2 * q * ready
            A[x, x] += move
            A[section(j), x] -= move
    pi = np.tile(prior.ravel(), 20) / 20
    trace = np.tile(np.eye(3).ravel(), 20)
    np.testing.assert_allclose(trace @ A, 0, atol=2e-12)
    np.testing.assert_allclose(A @ pi, 0, atol=2e-12)
    return A, prior.ravel()


@lru_cache(maxsize=3)
def bulk(b, control):
    A, initial = system(b, control)
    lift_zero = np.outer(np.tile(initial, 20) / 20, np.tile(np.eye(3).ravel(), 20))
    return np.linalg.inv(A + lift_zero) - lift_zero


def occupied(a, b=SOURCE, control=False, grounded=False):
    """All pre-receipt weights for each launch. The boundary absorbs all hand states."""
    if a not in senders(b):
        raise ValueError("The sender must have three upper contacts")
    A, initial = system(b, control)
    X = np.zeros((180, 3))
    for k, i in enumerate(arms(a)):
        X[section(i), k] = initial
    s = section(a)
    if grounded:
        keep = np.delete(np.arange(180), s)
        U = np.zeros_like(X, dtype=complex)
        U[keep] = np.linalg.solve(A[np.ix_(keep, keep)], X[keep])
    else:
        Z = bulk(b, control)
        # Subtract the unknown density at first return. Its trace is one.
        stationary = np.tile(initial, 20)[:, None]
        tr = np.eye(3).reshape(1, -1)
        local = np.block([[Z[s, s], -initial[:, None]], [tr, np.zeros((1, 1))]])
        rhs = np.vstack([Z[s] @ X, np.ones((1, 3))])
        y = np.linalg.solve(local, rhs)
        U = Z @ X - Z[:, s] @ y[:9] + stationary @ y[9:]
        np.testing.assert_allclose(U[s], 0, atol=4e-14)
        U[s] = 0
    return U


def observed(a, b=SOURCE, control=False, grounded=False):
    """Return port table, sender ticks and holding questions by receiver."""
    d, q = calibration()
    U = occupied(a, b, control, grounded).reshape(20, 3, 3, 3)
    weights = U.trace(axis1=1, axis2=2).T
    if np.max(abs(weights.imag)) > 2e-13:
        raise ArithmeticError("Complex clock total")
    w = weights.real
    return 2 * d * q * w[:, arms(a)], 165 * d * w.sum(axis=1), 165 * w
