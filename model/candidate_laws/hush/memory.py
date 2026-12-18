"""The memory of the Hush law: fresh blank qubits at every corner.

Every corner f keeps a bank of n blank qubits. Qubit r turns by the angle
Omega_r = (r - 1/2) * 2*pi/tau per step, so the bank covers the screen band
(0, pi/3] in steps of 2*pi/tau, and starts in its ground state |0>. While it dwells
it feels the corner's flux through

    H_int = gamma * sqrt(A_f) * b_f * X_r / sqrt(2),   X_r = |0><1| + |1><0|,

with one gain gamma for every qubit. Every tau steps the bank is sealed: its qubits
are kept as records and never act again, and fresh blanks take their place.

Evaluation. To first order in its excitation probability a qubit in |0> answers
like an oscillator in its ground state: X_r/sqrt(2) and the position of an
oscillator turning at Omega_r have the same response <X(t)X(0)>/2 = e^{-i Omega t}/2
and the same action on |0> to second order. They first differ where an oscillator
would hold two quanta. With oscillators the area weights make the bank decouple
along the field's modes, so the channel is computed mode by mode exactly
(`period_rows`, `fixed_point`). `register_occupation` returns the quanta that the
bank of one mode holds at sealing; a single qubit holds a share of order 1/corners
of them, which bounds the difference between the qubit law and its evaluation.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.linalg import solve_discrete_lyapunov

from .sphere import H, vacuum_cov

TOP = np.pi / 3 * 1.05  # just above the top of the screen band, 2 arcsin(h sqrt(9)/2) = pi/3


@dataclass(frozen=True)
class Bank:
    tau: int  # steps between sealings
    omega: np.ndarray  # step angles of the qubits
    gamma: float  # one gain for all

    @property
    def n(self):
        return len(self.omega)


def bank(theta1: float, c: float = 256.0, Q: float = 1e4, h: float = H) -> Bank:
    """The bank of the law on a sphere whose lowest tone turns by theta1 per step.

    Two settings. The dwell tau = ceil(c / theta1) sets the bank's resolution: c counts
    the dwell in units of the lowest period over 2*pi, and the residual excitation of the
    field falls as c grows. The gain gamma = sqrt(4 h / (Q tau)) sets how strongly the
    field is damped: every mode keeps the quality factor of about Q, so the field moves
    freely over many periods and settles within about Q / theta1 steps.
    """
    tau = int(np.ceil(c / theta1))
    delta = 2 * np.pi / tau
    n = int(np.ceil(TOP / delta)) + 1
    om = (np.arange(n) + 0.5) * delta
    return Bank(tau, om, float(np.sqrt(4 * h / (Q * tau))))


def _step_rows(vx, vp, vS, vR, w, B, h):
    """One step applied to rows (adjoint): v <- v M3 M2 M1, where M1 is the field step,
    M2 the coupling kick (x += gamma S, R -= gamma p) and M3 the turn of the registers."""
    c, s = np.cos(B.omega), np.sin(B.omega)
    vS, vR = c * vS - s * vR, s * vS + c * vR
    vp = vp - B.gamma * vR.sum(-1)
    vS = vS + B.gamma * vx[..., None]
    vx, vp = vx * (1 - h * h * w) - vp * h * w, vx * h + vp
    return vx, vp, vS, vR


def _step_state(x, p, S, R, w, B, h):
    """One step applied to state vectors (means or covariance columns): the field step,
    then the coupling kick, then the turn of the registers."""
    p = p - h * w * x
    x = x + h * p
    x = x + B.gamma * S.sum(-1)
    R = R - B.gamma * p[..., None]
    c, s = np.cos(B.omega), np.sin(B.omega)
    S, R = c * S + s * R, -s * S + c * R
    return x, p, S, R


def _unit_rows(m, n, k):
    vx, vp = np.zeros(m), np.zeros(m)
    (vx if k == 0 else vp)[:] = 1
    return [vx, vp, np.zeros((m, n)), np.zeros((m, n))]


def period_rows(w: np.ndarray, B: Bank, steps: int | None = None, h: float = H):
    """Rows of the propagator over `steps` (default one dwell) for the outputs x, p of
    each mode in terms of the inputs (x, p, S_1, R_1, ..., S_n, R_n).

    Returns rx, rp with shape (modes, 2 + 2n).
    """
    steps = B.tau if steps is None else steps
    m, n = len(w), B.n
    out = []
    for k in (0, 1):
        v = _unit_rows(m, n, k)
        for _ in range(steps):
            v = list(_step_rows(*v, w, B, h))
        row = np.empty((m, 2 + 2 * n))
        row[:, 0], row[:, 1] = v[0], v[1]
        row[:, 2::2], row[:, 3::2] = v[2], v[3]
        out.append(row)
    return out[0], out[1]


def fixed_point(w: np.ndarray, B: Bank, h: float = H, rows=None):
    """Covariance of every mode right after a sealing, in the law's steady state
    (units kappa = 1). Returns G with shape (modes, 2, 2) in (x, p)."""
    rx, rp = period_rows(w, B, h=h) if rows is None else rows
    P = np.stack([rx[:, :2], rp[:, :2]], 1)
    R = np.stack([rx[:, 2:], rp[:, 2:]], 1)
    N = 0.5 * R @ np.swapaxes(R, 1, 2)  # blank registers: <S^2> = <R^2> = 1/2
    G = np.empty((len(w), 2, 2))
    for j in range(len(w)):
        G[j] = solve_discrete_lyapunov(P[j], N[j])
    return G


def dwell_map(rows):
    """The 2x2 dwell map of every mode's field amplitude (the means after one dwell)."""
    rx, rp = rows
    return np.stack([rx[:, :2], rp[:, :2]], 1)


def contraction(w: np.ndarray, B: Bank, h: float = H, rows=None):
    """Largest modulus of the dwell map on each mode's amplitude: how fast the law forgets."""
    P = dwell_map(period_rows(w, B, h=h) if rows is None else rows)
    return np.abs(np.linalg.eigvals(P)).max(1)


def occupation(w: np.ndarray, G: np.ndarray, h: float = H):
    """Quanta above the quiet state, n = Tr(G0^-1 G)/4 - 1/2, and sqrt(det G) (1/2 when pure)."""
    xx, xp, pp = vacuum_cov(w, h)
    G0 = np.stack([np.stack([xx, xp], -1), np.stack([xp, pp], -1)], -2)
    n = np.einsum("jab,jba->j", np.linalg.inv(G0), G) / 4 - 0.5
    nu = np.sqrt(np.linalg.det(G))
    return n, nu


class Joint:
    """The joint Gaussian state of every field mode with its bank at a phase of the dwell.

    Holds, for each mode, the columns Gamma[:, x] and Gamma[:, p] of the symmetrized
    joint covariance `phase` steps after a sealing, in the law's steady state G.
    Two-time correlations of field readings follow from these columns and the rows of
    the propagator.
    """

    def __init__(self, w: np.ndarray, B: Bank, G: np.ndarray, phase: int, h: float = H):
        self.w, self.B, self.h, self.phase = w, B, h, phase
        m, n = len(w), B.n
        rows = period_rows(w, B, steps=phase, h=h)
        self.cols = []
        for k in (0, 1):
            row = rows[k]
            # Gamma(phase) e_k = M Gamma0 M^T e_k, and M^T e_k is the row of output k.
            x = np.einsum("jb,jb->j", G[:, 0, :], row[:, :2])
            p = np.einsum("jb,jb->j", G[:, 1, :], row[:, :2])
            S, R = 0.5 * row[:, 2::2], 0.5 * row[:, 3::2]
            for _ in range(phase):
                x, p, S, R = _step_state(x, p, S, R, w, B, h)
            self.cols.append((x, p, S, R))

    def field_cov(self):
        """(modes, 2, 2) field covariance at this phase."""
        (xx, px, _, _), (xp, pp, _, _) = self.cols
        return np.stack([np.stack([xx, xp], -1), np.stack([px, pp], -1)], -2)

    def two_time(self, steps, which: str = "x"):
        """Ordered correlations <y(t) z(0)> for y in {x, p} and z = `which`, at t = steps
        after this phase, as two (len(steps), modes) complex arrays (y = x, y = p).
        Symmetrized part plus i/2 times the commutator. Valid while no sealing intervenes."""
        steps = np.asarray(steps, int)
        assert steps.min() >= 0 and self.phase + steps.max() <= self.B.tau
        m, n = len(self.w), self.B.n
        col = self.cols[0 if which == "x" else 1]
        out = (np.empty((len(steps), m), complex), np.empty((len(steps), m), complex))
        rows = [_unit_rows(m, n, 0), _unit_rows(m, n, 1)]
        t = 0
        for idx in np.argsort(steps):
            while t < steps[idx]:
                rows = [list(_step_rows(*r, self.w, self.B, self.h)) for r in rows]
                t += 1
            for k in (0, 1):
                vx, vp, vS, vR = rows[k]
                sym = vx * col[0] + vp * col[1] + (vS * col[2]).sum(1) + (vR * col[3]).sum(1)
                # [a.X, x] = -i a_p and [a.X, p] = +i a_x for [x, p] = i.
                comm = -1j * vp if which == "x" else 1j * vx
                out[k][idx] = sym + 0.5 * comm
        return out


def mean_after(w: np.ndarray, B: Bank, kicks, steps: int, h: float = H):
    """Field means of every mode after `steps` steps from rest, with seam writes.

    `kicks` maps a step index to the (modes,) displacement of x applied before that
    step's field update. Registers start blank at every sealing (multiples of tau).
    Returns (x, p) after the last step.
    """
    m, n = len(w), B.n
    x, p, S, R = np.zeros(m), np.zeros(m), np.zeros((m, n)), np.zeros((m, n))
    for t in range(steps):
        if t % B.tau == 0:
            S[:], R[:] = 0, 0
        if t in kicks:
            x = x + kicks[t]
        x, p, S, R = _step_state(x, p, S, R, w, B, h)
    return x, p


def register_occupation(w: float, B: Bank, G: np.ndarray, h: float = H):
    """Quanta held by each mode register of one mode at the moment of sealing.

    Exact for the oscillator evaluation: propagates the joint covariance of the mode
    and its n registers over one dwell from G (+) I/2. Returns (n,) occupations
    <S^2 + R^2>/2 - 1/2.
    """
    n = B.n
    d = 2 + 2 * n
    M = np.empty((d, d))
    # one step as a matrix: apply the state map to the unit vectors
    for k in range(d):
        v = np.zeros(d)
        v[k] = 1
        x, p, S, R = _step_state(v[0:1], v[1:2], v[2::2][None], v[3::2][None], np.array([w]), B, h)
        M[0, k], M[1, k], M[2::2, k], M[3::2, k] = x[0], p[0], S[0], R[0]
    T = np.linalg.matrix_power(M, B.tau)
    Gam0 = np.zeros((d, d))
    Gam0[:2, :2] = G
    Gam0[2:, 2:] = 0.5 * np.eye(2 * n)
    Gam = T @ Gam0 @ T.T
    dg = np.diag(Gam)
    return (dg[2::2] + dg[3::2]) / 2 - 0.5
