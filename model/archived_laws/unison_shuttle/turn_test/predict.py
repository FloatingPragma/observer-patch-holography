"""Clock predictions from received local slots, contact words and opening differences."""

import numpy as np

from ...chime import ports
from ...unison_loom import reader, connection
from ...unison_spindle import clock
from ...unison_spindle.law import STEP
from ..current.read import layers
from ..cycles.paths import arrangements


def early(mesh, left, right):
    """Serve first-ready contacts for the cross-check."""
    a, b = mesh.pair.T
    count = np.zeros(mesh.n, int)
    while count.min() < 3:
        ix = np.flatnonzero((count[a] == left) & (count[b] == right))
        if not len(ix):
            raise ValueError("order cycle")
        yield ix
        count[a[ix]] += 1
        count[b[ix]] += 1


def turn(mesh, delta, native):
    angle = np.sqrt(reader.S) * delta / 2
    if native:
        c = np.expm1(1j * angle)[:, None, None]
        return np.eye(5) + c * ports.P[mesh.port] + c.conj() * ports.Q[mesh.port]
    return reader.pulses(ports.H[mesh.port], angle)


def drift(mesh, field, links, E, central, gain, native):
    # Models are full, its matched central factor, a separate constrained
    # solution, fixed opening (for amplitude bounds) and projective alias.
    u, matched, constrained, opening, _ = links
    if native:
        u, E = field.step(u, E, gain)
        G = field.force(constrained)
    else:
        E = (
            E
            + gain[:, None, None] * reader.Y
            - reader.H * reader.loops_and_gradient(mesh, u)[1]
        )
        u = u @ reader.drift(E)
        G = reader.loops_and_gradient(mesh, constrained)[1]
    central = central + gain - reader.H * connection.central(G)
    values = np.stack([connection.central(E), central])
    if native:
        phase = np.exp(reader.H * values[:, :, None, None] * reader.Y.diagonal())
        cm = np.stack([matched, constrained]) * phase
    else:
        cm = np.stack(
            [
                w @ reader.drift(d[:, None, None] * reader.Y)
                for w, d in zip((matched, constrained), values)
            ]
        )
    alias = u * np.exp(2j * np.pi / 5)
    return np.stack((u, cm[0], cm[1], opening, alias)), E, central


def forecast(info, slots, differences, native=True):
    mesh, L, R, a, b, x = arrangements(info, slots)
    field = connection.Mesh(info)
    np.testing.assert_array_equal(field.ends, mesh.pair)
    h = np.tile(reader.RESET[None, None, :, None], (5, mesh.n, 1, 1))
    T = len(differences)
    mask = np.zeros((T, mesh.n), bool)
    moved = np.zeros_like(mask)
    turns = early if native else layers
    values = []
    for t, d in enumerate(differences):
        pulse = turn(mesh, d, native)
        if t == 0:
            links = np.repeat(pulse[None], 5, axis=0)
            E = np.zeros_like(pulse)
            central = np.zeros(len(E))
        gain = x[t] - a[t]
        swap = (gain != 0) & ((a[t] + b[t]) % 2 == 1)
        mask[t, mesh.pair[gain != 0].ravel()] = True
        moved[t, mesh.pair[swap].ravel()] = True
        if native:
            h = STEP @ h
        else:
            fixed = clock.AXIS @ h[:, :, :3]
            h[:, :, :3] = fixed + (h[:, :, :3] - fixed) * np.exp(-1j * clock.LOW)
            h[:, :, 3:] *= np.exp(-1j * clock.LOW * clock.RHO)
        for ids in turns(mesh, L[t], R[t]):
            i, j = mesh.pair[ids].T
            h[:, i] = pulse[ids] @ h[:, i]
            h[:, j] = reader.adjoint(pulse[ids]) @ h[:, j]
            e = ids[swap[ids]]
            if len(e):
                i, j = mesh.pair[e].T
                h[:, i], h[:, j] = (
                    reader.adjoint(links[:, e]) @ h[:, j],
                    links[:, e] @ h[:, i],
                )
        ask = np.flatnonzero(mask[t])
        p = abs(h[:, ask, 0, 0] + np.where(ask % 2, -1j, 1) * h[:, ask, 3, 0]) ** 2 / 2
        # Static opening links determine the block amplitudes for any central drift.
        left, right = abs(h[3, ask, 0, 0]), abs(h[3, ask, 3, 0])
        lo, hi = (left - right) ** 2 / 2, (left + right) ** 2 / 2
        if np.any(p[1:3] < lo - 1.0e-9) or np.any(p[1:3] > hi + 1.0e-9):
            raise ArithmeticError("outside central phase bound")
        q = np.clip(p[0], lo, hi)
        values.append(np.stack([*p[:3], q, p[4], lo, hi], axis=1))
        h[:, ask] = reader.RESET[:, None]
        if t + 1 < T:
            links, E, central = drift(mesh, field, links, E, central, gain, native)
    return np.concatenate(values), mask, moved[mask]
