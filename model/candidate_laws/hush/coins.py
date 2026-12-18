"""The coins of Hush: the law's field records, and the pair averages observers form from them.

Every corner X holds one coin. At every step of its own the coin is a fresh blank qubit
turned to |+>, it couples to the corner's local field for one instant,

    U = exp(-i g sqrt(A_X) b_X sigma_z / 2),

and it is read sharply; the outcome is copied into the corner's journal (a Lueders copy
into a fresh blank). A corner reads its coin in sigma_y after an even number of its own
coins (a field coin, outcome o) and in sigma_z after an odd number (a kick coin, outcome
s). These outcomes are the only field records of the law. The memory of `memory` removes
the heat that the coins leave.

In the Wigner representation, with lambda = g sqrt(A_X) / 2 and delta the displacement of
x_X by g / (2 sqrt(A_X)), one coin maps the field's Wigner function W to

  field coin, outcome o:  (W(z - delta) + W(z + delta)) / 4 + (o / 2) sin(g sqrt(A_X) b_X) W(z),
  kick coin,  outcome s:  W(z - s delta) / 2.

Hence, exactly:

  * P(o) = (1 + o <sin(g sqrt(A) b)>) / 2, which is 1/2 in every state whose b is symmetric
    about zero (every field coin of a settled sphere is a fair coin), and P(s) = 1/2 in
    every state (every kick coin is fair);
  * averaged over its outcome, every coin is the random kick +-delta. On the field modes
    this is an uncorrelated noise of variance g^2/4 per mode and step in normalized units;
  * for a field coin at X and a later field coin at Y,
        E[o_X o_Y] = F [chi(m - l_X) - chi(m + l_X)] / 2,
    and for a kick coin at X and a later field coin at Y,
        E[s_X o_Y] = sin(a) chi_Y(l_Y),   a = g^2 sqrt(A_X A_Y) Im <b_Y(t) b_X(0)>,
    with chi the characteristic function of the settled state, l the reading vectors, m
    the reading of Y carried back to the time of X and F the decoherence of Y's reading by
    the noise in between. The field-coin pairs see the symmetric part of the two-time
    function and the kick-coin pairs its commutator: together the coin journal records
    the ordered (Wightman) function <b_Y(t) b_X(0)>.

The binary kicks make chi a Gaussian times a product of cosines, cos(a_i) for every
earlier kick i, where a Gaussian of equal variance would give exp(-a_i^2/2). Evaluating
both pair averages with the Gaussian,

    E[o_X o_Y] = exp(-g^2 (A_X V_X + A_Y V_Y) / 2) sinh(g^2 sqrt(A_X A_Y) S_XY(t)),
    E[s_X o_Y] = exp(-g^2 A_Y V_Y / 2) sin(g^2 sqrt(A_X A_Y) D_XY(t)),

errs by at most (1.01/3) (k_X + k_Y)^2 + |a|^2 / 2 per average, where k_X = g^2 A_X times
the variance of b_X that the kicks contribute (`gaussian_error_bound`): from
|log cos a + a^2/2| <= 1.01 a^4 / 12 for |a| <= 0.1 and sum a_i^4 <= (sum a_i^2)^2.

Records and observers. Observers know g and the corner areas (constants of the law) and
their own graph coordinates and step counts. From pairs of coin outcomes they estimate
E[o o'] and E[s o']. The campaign code computes each pair average from the settled state
and adds the sampling error of the stated number of coin pairs (variance 1 - E^2 per
pair, pairs independent to O(g^2)). It does not draw individual coin outcomes; the tests
check the instrument identities on single modes in Fock space.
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


def wightman_pairs(state, E, A, ts, g):
    """Coin-pair averages on a set of corners under the Gaussian evaluation:
    field-coin pairs c_oo = E[o_X(0) o_Y(t)] and kick-then-field pairs c_so = E[s_X(0) o_Y(t)],
    each (len(ts), n, n), with S = Re <b_Y(t) b_X(0)>, D = Im <b_Y(t) b_X(0)> and V = Var b."""
    ts = np.asarray(ts)
    Wt = state.ordered(ts, "p", y="p")  # (T, modes): Re symmetric, Im half the response
    S = np.einsum("xj,tj,yj->txy", E, Wt.real, E)
    D = np.einsum("xj,tj,yj->txy", E, Wt.imag, E)
    V = np.einsum("xj,j,xj->x", E, state.ordered(np.array([0]), "p", y="p")[0].real, E)
    sa = np.sqrt(A)
    G2 = g * g * sa[None, :, None] * sa[None, None, :]
    dY = np.exp(-g * g * A * V / 2)
    c_oo = dY[None, :, None] * dY[None, None, :] * np.sinh(G2 * S)
    c_so = dY[None, None, :] * np.sin(G2 * D)
    return c_oo, c_so, S, D, V


def gaussian_error_bound(s, g, U, E, A, margin=1.1):
    """Bound on the error of the Gaussian evaluation of one coin-pair average on the
    corners (E, A): returns (bound, k_max, a_max) with k_X = g^2 A_X Var_kicks(b_X) and
    |a| <= g^2 sqrt(A_X V_X A_Y V_Y). `margin` covers the variation over the dwell phase,
    which the memory keeps below 1e-3 relative."""
    G1 = coin_fixed_point(s, g, U)
    G0 = coin_fixed_point(s, 0.0, U)
    vk = np.einsum("xj,j,xj->x", E, G1[:, 1, 1] - G0[:, 1, 1], E)
    V1 = np.einsum("xj,j,xj->x", E, G1[:, 1, 1], E)
    km = margin * g * g * float((A * np.abs(vk)).max())
    am = margin * g * g * float((A * V1).max())
    return (1.01 / 3) * (2 * km) ** 2 + am**2 / 2, km, am
