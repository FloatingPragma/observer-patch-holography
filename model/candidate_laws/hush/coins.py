"""Design for a Hush coin detector and approximate sampling of pair averages.

Every corner X holds one coin. At every step the coin is a fresh blank qubit turned to
|+>, it couples to the corner's local field for one instant,

    U = exp(-i g sqrt(A_X) b_X sigma_z / 2),

and it is read sharply in sigma_y; the outcome o = +1 or -1 is written to the corner's
journal (a Lueders copy into a fresh blank). These coin outcomes are the only field
records of the law. The memory of `memory` removes the heat that the readings leave.

For the proposed instrument the Kraus operators are
K_o = exp(-i o pi/4) cos(g sqrt(A) b / 2 - o pi/4), so

  * P(o) = (1 + o <sin(g sqrt(A) b)>) / 2 = 1/2 in any state whose b is symmetric about
    zero: every coin of a settled sphere is a fair coin;
  * averaged over its outcome the reading is the random kick exp(+-i g sqrt(A) b / 2),
    a displacement of x_X by +-g / (2 sqrt(A_X)); on the field modes this is an
    uncorrelated noise with variance g^2/4 per mode and step in normalized units.
    A binary kick has characteristic function cos(a t), different from a Gaussian
    of variance a^2. The covariance calculation does not fix higher moments.
  * for two distinct readings we use the Gaussian approximation

        E[o_X o_Y] = exp(-g^2 (A_X V_X + A_Y V_Y) / 2) * sinh(g^2 sqrt(A_X A_Y) S_XY(t)),

    where S_XY(t) = Re <b_Y(t) b_X(0)> and V = Var(b) in the steady state including the
    kicks of all other readings. The commutator of the field drops out of this identity.

Records and observers. Observers know g and the corner areas (constants of the law) and
their own graph coordinates and step counts. From pairs of coin outcomes they estimate
E[o o']. The code below simulates summary estimates with independent Gaussian
errors. It does not draw a sequence of individual coin outcomes. The conversion
to S in sample also neglects the damping factor and variation within each bin.
"""

from __future__ import annotations

import numpy as np
from scipy.linalg import solve_discrete_lyapunov

from . import memory
from . import records as Rr
from .law import kick_columns, unique_modes
from .sphere import H, vacuum_cov

C0, V0 = np.sqrt(1.5), np.sqrt(3) / 2
SPEED = H * C0  # contacts per step
B_AMP = V0 * C0 / (4 * np.pi)  # S_bb(0, X) = -B_AMP / |X|^3 for the continuum field, kappa = 1


def coin_unit(s):
    """Per mode, sum over the steps of a dwell of the field response (x, p) at the next
    sealing to a unit kick of x at that step: U_j = sum_r c_r c_r^T, (modes, 2, 2)."""
    wu, inv = unique_modes(s.w)
    cols = kick_columns(wu, s.bank)  # (unique, tau + 1, 2)
    U = np.einsum("jra,jrb->jab", cols[:, 1:], cols[:, 1:])
    return U[inv]


def coin_fixed_point(s, g, U):
    """Steady covariance of every mode right after a sealing with coins of strength g."""
    rx, rp = s.rows
    P = np.stack([rx[:, :2], rp[:, :2]], 1)
    R = np.stack([rx[:, 2:], rp[:, 2:]], 1)
    N = 0.5 * R @ np.swapaxes(R, 1, 2) + (g * g / 4) * U
    G = np.empty((len(s.w), 2, 2))
    for j in range(len(s.w)):
        G[j] = solve_discrete_lyapunov(P[j], N[j])
    return G


def law_state(s, G):
    """records.State of the law at the sealing phase with steady covariance G."""
    wu, inv = unique_modes(s.w)
    first = np.array([np.flatnonzero(inv == k)[0] for k in range(len(wu))])
    J = memory.Joint(wu, s.bank, G[first], 0)

    def ordered(steps, which="x", y="x"):
        return J.two_time(steps, which)[0 if y == "x" else 1][:, inv]

    return Rr.State("law with coins", s.w, G, ordered, None)


def symmetric_pp(state, ts):
    """Re <p_j(t) p_j(0)> per mode and lag: (len(ts), modes)."""
    return state.ordered(np.asarray(ts), "p", y="p").real


def pair_table(state, E, A, ts, g):
    """Approximate coin-pair correlations on a set of corners: (len(ts), n, n), plus S and V."""
    C = symmetric_pp(state, ts)  # (T, modes)
    S = np.einsum("xj,tj,yj->txy", E, C, E)
    V = np.einsum("xj,j,xj->x", E, C[list(ts).index(0)] if 0 in list(ts) else symmetric_pp(state, [0])[0], E)
    sa = np.sqrt(A)
    damp = np.exp(-g * g * (A * V)[:, None] / 2 - g * g * (A * V)[None, :] / 2)
    c = damp[None] * np.sinh(g * g * sa[None, :, None] * sa[None, None, :] * S)
    return c, S, V


def draw_records(c, counts, rng):
    """Normal approximation to an estimate from `counts` independent pairs."""
    var = np.clip(1 - c * c, 0, None) / counts
    return c + rng.standard_normal(c.shape) * np.sqrt(var), np.sqrt(var)


# ---------------------------------------------------------------------------
# The observers' analyses of coin records on one patch
# ---------------------------------------------------------------------------


def patch_classes(patch):
    """Ordered corner pairs of the patch grouped by planar distance in the observers'
    graph coordinates; distance 0 is the same corner."""
    X = patch.X
    d2 = ((X[:, None, :] - X[None, :, :]) ** 2).sum(-1)
    key = np.round(d2, 6)
    vals = np.unique(key)
    return [(float(np.sqrt(v)), np.argwhere(key == v)) for v in vals]


def coin_campaign(state, patch, g, ts, dwells, rng, max_dist=None):
    """Coin-pair records on the patch, pooled by distance class and lag. Returns per class
    and lag the observers' estimate of E[o o'] with its error, the number of coin pairs
    behind it, and the expectation under the approximation."""
    S_ = patch.S
    A = S_.area[patch.corners]
    E = patch.e[patch.corners]
    c, S, V = pair_table(state, E, A, ts, g)
    tau = None
    out = []
    for d, pairs in patch_classes(patch):
        if max_dist is not None and d > max_dist:
            continue
        a, b = pairs[:, 0], pairs[:, 1]
        cbar = c[:, a, b].mean(1)
        sA = np.sqrt(A[a] * A[b]).mean()
        out.append(dict(dist=d, n_pairs=len(pairs), cbar=cbar, sA=sA))
    return out, V


def sample(classes, g, dwells, tau, rng):
    """Draw the observers' pooled estimates: each pair of corners meets tau times per dwell
    at every lag, so a class with n pairs holds n * tau * dwells coin pairs per lag."""
    recs = []
    for cl in classes:
        N = cl["n_pairs"] * tau * dwells
        est = cl["cbar"] + rng.standard_normal(cl["cbar"].shape) * np.sqrt((1 - cl["cbar"] ** 2) / N)
        Shat = np.arcsinh(est) / (g * g * cl["sA"])
        err = np.sqrt((1 - cl["cbar"] ** 2) / N) / (g * g * cl["sA"])
        recs.append(dict(dist=cl["dist"], n_pairs=cl["n_pairs"], N=N, S=Shat, err=err))
    return recs


def continuum_S(dist, T):
    """Symmetric b-b correlation of the continuum 2+1D field (kappa = 1) at planar distance
    dist (contacts) and elapsed field time T = h c0 r: -B_AMP (X^2 + 2T^2)/(X^2 - T^2)^{5/2}
    outside the light cone, zero inside."""
    X2, T2 = dist * dist, T * T
    out = np.zeros_like(T2, dtype=float)
    sp = X2 > T2
    out[sp] = -B_AMP * (X2 + 2 * T2[sp]) / (X2 - T2[sp]) ** 2.5
    return out
