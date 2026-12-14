"""Identify the same measured column under spatial turns and changes of material."""

import numpy as np
from scipy.linalg import block_diag, expm

from ...dynamics import RATE, Sector
from ..charged_words.words import group
from ..electric_frame import baseline, exchange
from . import graph, meter, source


def representation():
    """Recover the spatial character from a prepared lower and an independent turn."""
    w = group()
    x, _ = source.prepare()
    y = graph.generator(w.first, left=True) @ x
    y -= np.vdot(x, y)*x
    u = np.column_stack((x, y/np.linalg.norm(y)))
    losses, chars, signs = [], [], []
    for j in range(len(w.table)):
        z = graph.generator(j, left=True) @ u
        d = u.conj().T @ z
        losses.append(np.linalg.norm(z-u @ d))
        chars.append(abs(np.trace(d)**2-1-np.trace(w.charts[j][:3, :3])))
        signs.append(abs(np.linalg.det(d)-1))
    j = graph.primitive()
    return dict(words=len(w.table), outside=float(max(losses)), character=float(max(chars)),
                determinant=float(max(signs)), weak=float(np.trace(w.charts[j][3:, 3:]).real),
                spatial=float(np.trace(u.conj().T @ graph.generator(j, left=True) @ u).real))


def neutral(f=0, t=4):
    """Swap material with an upper while the address stays at one end."""
    s = Sector([(0, 1)], {0: 5, 1: 4}, [f])
    x, _ = source.prepare()
    v = np.r_[x, 0*x]
    pulse = expm(-1j*np.kron(s.hamiltonian, graph.I))
    field = np.kron(np.diag(s.electric), graph.I)
    hold = field+block_diag(graph.price(label=5), graph.price(label=4))
    z = pulse @ expm(-1j*t*hold) @ pulse @ v
    bare = expm(-1j*s.hamiltonian)
    b = bare @ np.diag(np.exp(-1j*t*np.array(s.electric))) @ bare
    return dict(upper=float(np.linalg.norm(z[graph.N:])**2), bare=float(abs(b[1, 0])**2))


def reverse(label):
    """Same edges, measuring the other port of every comparison."""
    m = np.zeros_like(graph.I, complex)
    for i, j, a in graph.links(label=label):
        x = graph.I[:, i]+a*graph.I[:, j]
        m += RATE*np.outer(x, x.conj())
    return m


def comparison(sort=True, echo=False):
    """Retain the four held stocks as well as the mobile one."""
    return baseline.table(sort, price=lambda j: graph.price(label=j), second=reverse if echo else None)


def schedule(backward=False):
    """Expose each ring edge once in three disjoint layers, then the bridge."""
    p, _ = graph.contacts()
    waiting = set(range(graph.N))
    layers = [np.zeros(graph.I.shape, complex) for _ in range(3)]
    while waiting:
        j = min(waiting)
        for layer in (0, 1, 0, 1, 2):
            waiting.remove(j)
            i = int(np.argmax(abs(p[:, j])))
            x = graph.I[:, j]-p[i, j]*graph.I[:, i]
            layers[layer] += RATE*np.outer(x, x)
            j = i
    layers.append(graph.pieces()[1])
    if not np.allclose(sum(layers), graph.price(), rtol=0, atol=1e-14):
        raise ValueError("A layer changed the integrated price")
    if backward:
        layers.reverse()
    x, _ = source.prepare()
    y = x
    bills = []
    for h in layers:
        if np.linalg.norm(h @ h-2*RATE*h) > 1e-10:
            raise ValueError("Overlapping addresses in one layer")
        bills.append(float(np.vdot(y, h @ y).real))
        y = expm(-1j*h) @ y
    z = np.vdot(x, y)
    return dict(bills=bills, returned=float(abs(z)**2), phase=float(-np.angle(z)),
                final=float(np.vdot(y, graph.price() @ y).real))


def audit():
    return dict(spin=representation(), neutral=neutral(), donors=exchange.donors(),
                layers=[schedule(), schedule(True)],
                shifted=[meter.exposure(0, 2, hole, offset=1/36) for hole in (False, True)],
                complete=comparison(), unsorted=comparison(False), echo=comparison(False, True))
