"""Subnormalized local record and equal-prior terminal decisions."""
import numpy as np


def blocks(live, failures):
    v = live[:12]
    weights = np.r_[failures, np.vdot(live[12:], live[12:]).real]
    rho = np.outer(v, v.conj())
    check_record(rho, weights)
    return rho, weights


def check_record(rho, weights):
    if (rho.shape != (12, 12) or weights.ndim != 1
            or not np.isfinite(rho).all() or not np.isfinite(weights).all()
            or np.min(weights) < -1e-13):
        raise ValueError("invalid local record")
    np.testing.assert_allclose(rho.trace().real + weights.sum(), 1, atol=1e-12, rtol=0)


def scores(left, right):
    r0, w0 = left
    r1, w1 = right
    check_record(r0, w0)
    check_record(r1, w1)
    if w0.shape != w1.shape:
        raise ValueError("different timeout alphabets")
    delta = r0 - r1
    eig, vec = np.linalg.eigh(delta)
    # The null eigenspace can receive either answer. Remove numerical nulls.
    pos = vec[:, eig > 1e-14]
    effect = pos @ pos.conj().T
    flags = abs(w0 - w1).sum()
    pq = .5 + .25 * (flags + abs(eig).sum())
    attained = .5 * (np.maximum(w0, w1).sum() + r1.trace().real
                     + np.trace(effect @ delta).real)
    np.testing.assert_allclose(attained, pq, atol=1e-13, rtol=0)
    pc = .5 + .25 * (flags + abs(delta.diagonal()).sum())
    pub = .5 * (1 + delta[1, 1].real)
    if pub > pc + 1e-13 or pc > pq + 1e-13 or pq > 1 + 1e-13:
        raise ValueError("reader ordering")
    return dict(published=float(pub), classical=float(pc), quantum=float(pq)), effect
