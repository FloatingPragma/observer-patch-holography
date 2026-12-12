"""Calibrated field histories for two controlled local writes, no emitter message."""

import numpy as np
from ....row_04.quantum_flight import launch
from .....electric import CHARGE_THIRDS, swap_term


def exposures(field, case):
    """Return actual forward/reverse programs and the short trip in the receiver frame."""
    _, starter, route, *_ = case
    forward = [a for a, b in route]
    assert forward[0] == starter
    programs = []
    # Source is a lower weak stock. Receiver carries a single colour.
    for stock in (5, 1):
        arm = []
        for path in (forward, [starter] + forward[:0:-1]):
            edges = list(zip(path, path[1:] + path[:1])) + [
                (path[j], path[j + 1]) for j in range(4, 0, -1)
            ]
            arm.append(simulate(field, edges, stock, 7))
        echo = simulate(field, [(starter, forward[1]), (forward[1], starter)], stock, 1)
        programs.append([np.array(arm), np.array([echo, np.zeros_like(echo)])])
    return dict(owners=forward, launch=programs[0], read=programs[1])


def simulate(field, edges, stock, spacing):
    """Every exchange and every step. Single-route phases use their own idle standard."""
    starter = edges[0][0]
    stocks = dict.fromkeys(range(80), 0)
    stocks[starter] = stock
    initial = stocks.copy()
    inc = []
    for a, b in edges:
        swap = swap_term(stocks[a], stocks[b])
        pulse = np.zeros(len(field.edges))
        i = field.edges.index(tuple(sorted((a, b))))
        pulse[i] = (1 if a < b else -1) * swap.flux
        assert swap.flux == CHARGE_THIRDS[swap.left] - CHARGE_THIRDS[stocks[a]]
        inc.append(pulse)
        stocks[a], stocks[b] = swap.left, swap.right
    assert stocks == initial
    e, phi = np.zeros(len(field.edges)), np.zeros(len(field.area))
    alpha = np.zeros_like(field.phase)
    for j in launch.old.spaced(inc, spacing):
        e += j
        phi -= launch.H * (field.c.T @ e)
        e += launch.H * field.c @ (phi / field.area)
        alpha = field.phase * (alpha + field.write @ j)
    np.testing.assert_allclose(2 * field.field @ alpha.real, e, atol=1e-12, rtol=0)
    return alpha


def predict(x, d, b):
    """Input partial transpose of the Gram matrix. Rows (a,i), columns (b,j)."""
    k = len(b)
    y = (x[:, None, :] + b).reshape(2 * k, -1)
    g = y.conj() @ y.T
    u = np.diag(g).real
    p = (x.conj() @ b.T).imag.ravel()
    q = np.tile(np.exp(2j * (d.conj() @ b.T).imag), (1, 2))
    q[1, k:] *= -1
    moments = (
        np.exp(g - (u[:, None] + u[None, :]) / 2 + 1j * (p[None, :] - p[:, None]))
        * (q.conj().T @ q)
        / 2
    )
    return moments.reshape(2, k, 2, k).transpose(2, 1, 0, 3).reshape(2 * k, 2 * k)


def choose(g, k):
    """Use idle and k consecutive appointments chosen from 0,...,127."""
    i = np.arange(1, 130 - k)
    a = np.column_stack([np.zeros_like(i)] + [i + j for j in range(k)])
    pair = np.column_stack((a, a + 129))
    vals = np.linalg.eigvalsh(g[pair[:, :, None], pair[:, None, :]])[:, 0]
    pos = int(np.argmin(vals))
    return [pos, round(float(vals[pos]), 10), int(np.count_nonzero(vals < 0))], a[pos]


def detector(x, d, b):
    """Sum the two controller histories incoherently after evaluating each port."""
    n = len(b)
    values = np.zeros((6, n, n), complex)
    # Six calibrated input preparations. For each, calculate the two sign means
    # from the overlaps left when the emitter and all field modes go unread.
    states = np.array([[1, 0], [0, 1], [1, 1], [1, -1], [1, 1j], [1, -1j]], complex)
    states[2:] /= np.sqrt(2)
    for r in range(2):
        e = x + d[r]
        phase = (x.conj() @ d[r]).imag[:, None] + (e.conj() @ b.T).imag
        terms = (states * [1, (-1) ** r])[:, :, None] * np.exp(1j * phase) / np.sqrt(2)
        z = (e[:, None, :] + b).reshape(2 * n, -1)
        ov = z.conj() @ z.T
        a = np.diag(ov).real
        gram = np.exp(ov - (a[:, None] + a[None, :]) / 2).reshape(2, n, 2, n)
        values += np.einsum("vai,aibj,vbj->vij", terms.conj(), gram, terms)
    np.testing.assert_allclose(
        np.diagonal(values, axis1=1, axis2=2), 1, atol=1e-12, rtol=0
    )
    assert np.max(abs(values)) < 1 + 1e-12
    return values


def reconstruct(v):
    """Use phase-reversed preparation pairs to supply the two off-diagonal blocks."""
    z0, z1, xp, xm, yp, ym = v
    np.testing.assert_allclose(xp + xm, z0 + z1, atol=1.0e-12, rtol=0)
    np.testing.assert_allclose(yp + ym, z0 + z1, atol=1.0e-12, rtol=0)
    return np.block(
        [[z0, (xp - xm + 1j * (yp - ym)) / 2], [(xp - xm - 1j * (yp - ym)) / 2, z1]]
    )
