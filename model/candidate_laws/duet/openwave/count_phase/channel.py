"""Check the reduced response on the original law, separately from the reader."""

from functools import lru_cache
from math import comb, pi

import numpy as np

from ... import candidate as law


@lru_cache(maxsize=2)
def filters(halves):
    sim = law.ExponentialRepair(np.ones(20, int), *law.graph())
    sim.reserve2.fill(halves)
    sim.energy2 = sim.total()
    sim.check()
    return sim.readiness_amplitudes(sim.store_levels(0))[1]


@lru_cache(maxsize=2)
def repeat(halves):
    """Sum any number of failed joint offers before a successful transfer."""
    r, w = filters(halves)

    def kernel(a, b):
        x = np.kron(a[:3], b)
        return np.outer(x, x.conj())

    fail = kernel(r, w) + kernel(w, r) + kernel(w, w)
    assert np.max(abs(fail)) < 1
    return kernel(r, r) / (1 - fail)


@lru_cache(maxsize=4)
def turn(s, h):
    # Tensor order follows the sign and the displaced single, in that order.
    # After an outward move the writing on 0--4 is -s. On the way back
    # the displaced hand moves to the larger endpoint, taking the link.
    port = int(law.graph()[0].port[4])
    incoming = -s if h == 4 else 0
    link = np.exp(1j * incoming * np.array([1 / 3] * 3 + [-1 / 2] * 2) / 3)
    u = law.pulse(port, -s * pi / 6)[:3, :3] * link[0].conjugate()
    v = link[:, None] * law.pulse(port, s * pi / 6)
    return np.kron(u, v)


@lru_cache(maxsize=2)
def meter(h):
    # Sum all work answers followed by all phase answers at the new single.
    base = law.basis(h)
    ops = []
    for level in law.LEVELS:
        work = np.sqrt((1 - law.STRENGTH) / 3 + law.STRENGTH * (law.GROUP == level))
        for column in base.T:
            op = np.outer(column, column.conj()) * work
            ops.append(np.kron(np.eye(3), op))
    return np.array(ops)


def dagger(x):
    return x.conj().swapaxes(-2, -1)


def apply(ops, x):
    return np.sum(ops @ x @ dagger(ops), axis=0)


@lru_cache(maxsize=2)
def exposure(s):
    # Before the delay carry both hands, including their classical correlations.
    rho = np.zeros((15, 15), complex)
    rho[4, 4] = 1
    for h in (0, 4, 0):
        op = turn(s, h)
        rho = apply(meter(h), op @ (repeat(6 if h else 7) * rho) @ dagger(op))
    # Terminal strict tag 0 or 3 sums to the ground effect on the triplet.
    # The final axial turn and all retries preserve this effect in mean.
    out = np.diag(np.repeat([1.0, 0.0, 0.0], 5))
    for h in (4, 0, 4)[::-1]:
        op = turn(s, h)
        out = repeat(6 if h else 7).conj() * (
            dagger(op) @ apply(dagger(meter(h)), out) @ op
        )
    assert abs(np.trace(rho) - 1) < 1e-12
    assert np.linalg.eigvalsh(rho).min() > -1e-12
    assert (
        np.linalg.eigvalsh(out).min() > -1e-12
        and np.linalg.eigvalsh(out).max() <= 1 + 1e-12
    )
    return rho, out


def probabilities(s, n, k):
    """Unconditional probabilities of K=k and of K=k with the later ground tag."""
    rho, out = exposure(s)
    r, w = filters(6)
    d = np.repeat((r[:3] ** k) * (w[:3] ** (n - k)), 5)
    y = float(comb(n, k)) * rho * np.outer(d, d.conj())
    return float(np.trace(y).real), float(np.trace(out @ y).real)


def reduced(s):
    """Compress the native preparation and terminal effect to two blocks."""
    rho, out = exposure(s)
    r, w = filters(6)
    index = np.repeat([0, 1, 1], 5)
    split = np.eye(2)[index]
    weights = np.diag(rho).real @ split
    # Trace(out D rho D*) = d* C d with C_ij = out_ij rho_ji.
    c = split.T @ (out * rho.T) @ split
    norm = c / np.sqrt(np.outer(weights, weights))
    assert (
        np.linalg.eigvalsh(norm).min() >= -1e-12
        and np.linalg.eigvalsh(norm).max() <= 1 + 1e-12
    )
    coeff = [
        np.trace(norm).real / 2,
        (norm[1, 1] - norm[0, 0]).real / 2,
        norm[0, 1].real,
        norm[0, 1].imag,
    ]
    return (
        np.array([abs(r[0]) ** 2, abs(r[1]) ** 2, weights[1]]),
        np.array(coeff),
        float(np.angle(r[0] / r[1])),
    )
