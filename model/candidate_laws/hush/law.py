"""The Hush law on a complete sphere, run until it is settled.

One round of the law serves every contact once (the fair repair of `matter`), takes
one step of the screen field (the step of the screen paper, h = 1/3) and lets every
corner's bank of blank qubits listen for one step (`memory`). Every tau rounds the
banks are sealed and replaced.

A sphere is settled when (1) every load is 1, so no contact can change anything,
(2) the field's quantum state is within a set tolerance of the law's fixed point,
and (3) the field's mean displacement left by the seam writes is below the same
tolerance in units of the quiet fluctuation of each mode. The static part of the seam
field, fixed by the charges through Gauss's law, is a record: both ends of every write
keep it, so observers subtract it.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse.linalg as spla

from . import matter, memory
from .sphere import H, Modes, modes, step_angle, vacuum_cov


@dataclass
class Settled:
    level: int
    seed: int
    c: float
    modes: Modes
    bank: memory.Bank
    G: np.ndarray  # steady covariance per mode right after a sealing
    rows: tuple  # dwell rows of the propagator
    lab0: np.ndarray
    lab: np.ndarray
    rest_round: int
    writes: matter.Writes
    E_static: np.ndarray  # longitudinal seam field of the final charges (a record)
    mean: np.ndarray  # (modes, 2) residual field mean at the settled round, units of x, p
    settled_round: int
    dwells_to_settle: int
    tol: float

    @property
    def theta(self):
        return step_angle(self.modes.w[1:])

    @property
    def w(self):
        return self.modes.w[1:]

    @property
    def e(self):
        return self.modes.e[:, 1:]


def static_field(S, E):
    """The part of a seam field with no circulation: E - C phi with C^T (E - C phi) = 0."""
    K = (S.C.T @ S.C).tocsc()
    rhs = S.C.T @ E
    # K is singular (constants); rhs has zero sum, so solve on the complement of constants
    phi = spla.lsqr(K, rhs, atol=1e-14, btol=1e-14, iter_lim=20000)[0]
    return E - S.C @ phi


def converge(w, B, rows, n_init=1.0, tol=1e-4, max_dwells=400):
    """Dwells from a hot product start (n_init quanta in every mode) until the covariance is
    within tol of the fixed point, in the relative norm of the quiet state."""
    P = memory.dwell_map(rows)
    R = np.stack([rows[0][:, 2:], rows[1][:, 2:]], 1)
    N = 0.5 * R @ np.swapaxes(R, 1, 2)
    xx, xp, pp = vacuum_cov(w)
    G0 = np.stack([np.stack([xx, xp], -1), np.stack([xp, pp], -1)], -2)
    G = (1 + 2 * n_init) * G0
    Gf = memory.fixed_point(w, B, rows=rows)
    inv0 = np.linalg.inv(G0)
    for k in range(max_dwells + 1):
        dev = np.abs(np.einsum("jab,jbc->jac", inv0, G - Gf)).max()
        if dev < tol:
            return k, Gf
        G = P @ G @ np.swapaxes(P, 1, 2) + N
    raise RuntimeError("no convergence")


def unique_modes(w, tol=1e-10):
    """Distinct eigenvalues (the icosahedral multiplets share one dwell map)."""
    order = np.argsort(w)
    ws = w[order]
    keys = np.concatenate([[0], np.cumsum(np.diff(ws) > tol * np.maximum(1, ws[1:]))])
    uniq = np.array([ws[keys == k].mean() for k in range(keys[-1] + 1)])
    inv = np.empty(len(w), np.int64)
    inv[order] = keys
    return uniq, inv


def kick_columns(wu, B, h=H):
    """Field part of the forward response to dx = 1 after r = 0..tau steps, with the
    registers blank at the kick: (modes, tau + 1, 2)."""
    m, n = len(wu), B.n
    out = np.empty((m, B.tau + 1, 2))
    x, p, Sr, Rr = np.ones(m), np.zeros(m), np.zeros((m, n)), np.zeros((m, n))
    out[:, 0, 0], out[:, 0, 1] = x, p
    for r in range(1, B.tau + 1):
        x, p, Sr, Rr = memory._step_state(x, p, Sr, Rr, wu, B, h)
        out[:, r, 0], out[:, r, 1] = x, p
    return out


def settle_sphere(level: int, seed: int, c: float = 256.0, Q: float = 1e4, tol: float = 1e-3,
                  charge_unit: float = 1.0):
    """Run the law on the level-L sphere from a balanced preparation and a hot field
    until it is settled. `charge_unit` is the seam write of one third of e in units of
    sqrt(kappa); larger values make the displacements harder to forget."""
    Mo = modes(level)
    S = Mo.sphere
    w, e = Mo.w[1:], Mo.e[:, 1:]
    th = step_angle(w)
    B = memory.bank(th[0], c=c, Q=Q)
    wu, inv = unique_modes(w)
    rows_u = memory.period_rows(wu, B)
    rows = (rows_u[0][inv], rows_u[1][inv])
    dwells, G = converge(w, B, rows, tol=tol)

    st = matter.settle(S, seed)
    rnd, seam, amount = st["writes"].arrays()
    E_static = static_field(S, st["E"])
    Ce = S.C @ e  # seams x modes: dx_j = amount * (C e_j)_s / w_j
    rest = st["rounds"]
    # Exact mean: a write at step t0 of a dwell reaches the next sealing through the
    # forward response over the remaining steps; fresh registers carry no mean, so
    # from sealing to sealing the field mean is multiplied by the dwell map.
    cols_u = kick_columns(wu, B)  # (unique, tau + 1, 2): field (x, p) after r steps from dx = 1
    P = memory.dwell_map(rows)
    v = np.zeros((len(w), 2))
    last = (rest // B.tau + 1) * B.tau  # the first sealing at or after rest
    for d in range(last // B.tau):
        v = np.einsum("jab,jb->ja", P, v)
        sel = (rnd >= d * B.tau) & (rnd < (d + 1) * B.tau)
        for r0 in np.unique(rnd[sel]):
            ss = sel & (rnd == r0)
            dx = charge_unit * (amount[ss] @ Ce[seam[ss]]) / w
            v += dx[:, None] * cols_u[inv, B.tau - (r0 - d * B.tau)]
    t = last
    xx, _, pp = vacuum_cov(w)
    k = 0
    while max(np.abs(v[:, 0] / np.sqrt(xx)).max(), np.abs(v[:, 1] / np.sqrt(pp)).max()) >= tol:
        v = np.einsum("jab,jb->ja", P, v)
        k += 1
        if k > 100000:
            raise RuntimeError("the mean is not forgotten")
    settled = max(t + k * B.tau, dwells * B.tau)
    return Settled(level, seed, c, Mo, B, G, rows, st["lab0"], st["lab"], rest, st["writes"],
                   E_static, v, settled, dwells, tol)
