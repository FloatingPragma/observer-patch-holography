"""What observers on a settled Hush sphere record, and what they conclude from it.

Three layers, kept apart:

* `State` computes the law's quantum state and the exact Born distribution of any
  linear reading. It is used only to draw outcomes, never by an analysis.
* `read_*` draw records: every outcome is written into fresh blank qubits (a
  binned value), so each record is a finite word. Between runs the sphere settles
  again: the memory forgets a reading at the rate of `memory.contraction`.
* `analyse_*` see only the records and the observers' own patch coordinates and clocks.

Patch coordinates come from the oriented triangulation alone: a seed cell gets the
lattice points (0,0), (1,0), (0,1), and each neighbouring cell across a shared edge gets
the point a + b - c. No embedding coordinate of the simulator enters. A clock is the
count of the observer's own field steps.
"""

from __future__ import annotations

import numpy as np

from . import memory
from .sphere import H, step_angle, vacuum_cov

SQ3 = np.sqrt(3.0)


# ---------------------------------------------------------------------------
# patches from the graph
# ---------------------------------------------------------------------------


def face_patch(S, face: int):
    """Corners of one icosahedral face with integer lattice coordinates from the cells.

    Returns (corners, ij) with ij integer (corners, 2) and the planar positions
    X = i (1, 0) + j (1/2, sqrt3/2) in units of one contact.
    """
    cells = np.flatnonzero(S.icoface == face)
    inside = set(cells.tolist())
    c0 = int(cells[0])
    a, b, c = (int(v) for v in S.tri[c0])
    coord = {a: np.array([0, 0]), b: np.array([1, 0]), c: np.array([0, 1])}
    seen, stack = {c0}, [c0]
    while stack:
        i = stack.pop()
        t = [int(v) for v in S.tri[i]]
        for k in range(3):
            j = int(S.nb[i, k])
            if j not in inside or j in seen:
                continue
            x, y = t[k], t[(k + 1) % 3]
            z = t[(k + 2) % 3]
            w = next(int(v) for v in S.tri[j] if int(v) not in (x, y))
            new = coord[x] + coord[y] - coord[z]
            if w in coord:
                assert (coord[w] == new).all()
            coord[w] = new
            seen.add(j)
            stack.append(j)
    corners = np.array(sorted(coord))
    ij = np.array([coord[v] for v in corners])
    return corners, ij


def planar(ij):
    return np.stack([ij[:, 0] + 0.5 * ij[:, 1], (SQ3 / 2) * ij[:, 1]], 1)


# ---------------------------------------------------------------------------
# states (the law's, the exact quiet state and controls)
# ---------------------------------------------------------------------------


class State:
    """Field state per mode: equal-time covariance `cov` (modes, 2, 2), ordered two-time
    functions <x_j(t) x_j(0)> and the kick response d<x_j(t)>/dx_j(0).

    Use the constructors `law`, `quiet`, `frozen`, `markov`.
    """

    def __init__(self, kind, w, cov, ordered, response):
        self.kind, self.w, self.cov = kind, w, cov
        self.theta = step_angle(w)
        self.ordered, self.response = ordered, response


def _free_rows(w, steps, y="x"):
    """Row of the reading y (x or p) of the free step over each number of steps:
    (x(0) -> y(t), p(0) -> y(t)) per mode."""
    out = np.empty((len(steps), len(w), 2))
    vx, vp = (np.ones_like(w), np.zeros_like(w)) if y == "x" else (np.zeros_like(w), np.ones_like(w))
    t = 0
    for idx in np.argsort(steps):
        while t < steps[idx]:
            vx, vp = vx * (1 - H * H * w) - vp * H * w, vx * H + vp
            t += 1
        out[idx, :, 0], out[idx, :, 1] = vx, vp
    return out


def law(settled, phase):
    """The Hush steady state, `phase` steps after a sealing. Modes with one eigenvalue
    share one dwell map, so the joint propagation runs once per distinct eigenvalue."""
    from .law import unique_modes

    wu, inv = unique_modes(settled.w)
    first = np.array([np.flatnonzero(inv == k)[0] for k in range(len(wu))])
    Gu = settled.G[first]
    J = memory.Joint(wu, settled.bank, Gu, phase)

    def ordered(steps, which="x", y="x"):
        return J.two_time(steps, which)[0 if y == "x" else 1][:, inv]

    def response(steps, y="x"):
        """d y(t) / d x(0) for every mode: the reading y after a displacement of x."""
        out = np.empty((len(steps), len(wu)))
        rows = memory._unit_rows(len(wu), settled.bank.n, 0 if y == "x" else 1)
        t = 0
        for idx in np.argsort(steps):
            while t < steps[idx]:
                rows = list(memory._step_rows(*rows, wu, settled.bank, H))
                t += 1
            out[idx] = rows[0]
        return out[:, inv]

    return State("law", settled.w, J.field_cov()[inv], ordered, response)


def _from_cov(kind, w, G, damp=1.0):
    """A state whose field covariance G is carried by the free step, with an optional
    damping factor per step (memoryless partial swaps). Two-time functions by the
    regression rule, which is exact when the environment is fresh every step."""

    def ordered(steps, which="x", y="x"):
        R = _free_rows(w, steps, y)
        d = damp ** np.asarray(steps)[:, None]
        k = 0 if which == "x" else 1
        sym = R[..., 0] * G[:, 0, k] + R[..., 1] * G[:, 1, k]
        comm = -0.5j * R[..., 1] if which == "x" else 0.5j * R[..., 0]
        return d * (sym + comm)

    def response(steps, y="x"):
        return damp ** np.asarray(steps)[:, None] * _free_rows(w, steps, y)[..., 0]

    return State(kind, w, G, ordered, response)


def quiet(w):
    """The exact quiet state: ground state of Q, unchanged by the step."""
    xx, xp, pp = vacuum_cov(w)
    G = np.stack([np.stack([xx, xp], -1), np.stack([xp, pp], -1)], -2)
    return _from_cov("quiet", w, G)


def frozen(w, G0, phase):
    """Memory off: the field keeps the covariance it started with; read `phase` steps later."""
    R = _free_rows(w, np.array([phase]))[0]
    # covariance after `phase` steps of the free step: rows of x and p
    Rp = _free_p_rows(w, phase)
    M = np.stack([R, Rp], 1)  # (modes, 2, 2): new (x, p) from old (x, p)
    G = M @ G0 @ np.swapaxes(M, 1, 2)
    return _from_cov("frozen", w, G)


def _free_p_rows(w, steps):
    vx, vp = np.zeros_like(w), np.ones_like(w)
    for _ in range(steps):
        vx, vp = vx * (1 - H * H * w) - vp * H * w, vx * H + vp
    return np.stack([vx, vp], -1)


def blank_product(w):
    """The product state of blank local pairs (sqrt(A) phi_f, sqrt(A) b_f): 1/2 in every mode."""
    G = np.zeros((len(w), 2, 2))
    G[:, 0, 0] = G[:, 1, 1] = 0.5
    return G


def markov(w, eps):
    """Local white-noise control: every step each corner's pair is partly swapped (angle
    eps) with a fresh blank local pair. Its steady state, per mode."""
    from scipy.linalg import solve_discrete_lyapunov

    c = np.cos(eps)
    G = np.empty((len(w), 2, 2))
    for j, wj in enumerate(w):
        L = np.array([[1 - H * H * wj, H], [-H * wj, 1.0]])
        G[j] = solve_discrete_lyapunov(c * L, 0.5 * np.sin(eps) ** 2 * np.eye(2))
    return _from_cov("markov", w, G, damp=c)


# ---------------------------------------------------------------------------
# readings and their records
# ---------------------------------------------------------------------------


def mode_weights(e, U):
    """Coefficients of linear readings on the modes: (readings, modes)."""
    return U.T @ e


def equal_cov(state, cU):
    """Covariance of linear readings with mode coefficients cU (readings, modes)."""
    return (cU * state.cov[:, 0, 0]) @ cU.T


def read_equal(state, cU, n, rng, bin_frac=0.01):
    """n runs of a joint sharp reading of commuting linear readings, each written into
    fresh qubits as a bin index. Returns (bins (n, readings) int, bin width)."""
    K = equal_cov(state, cU)
    Lc = np.linalg.cholesky(K + 1e-15 * np.eye(len(K)) * np.trace(K) / len(K))
    width = bin_frac * np.sqrt(np.diag(K).min())
    y = rng.standard_normal((n, len(K))) @ Lc.T
    return np.round(y / width).astype(np.int64), width


def read_pair(state, c1, c2, t, n, rng, sigma=None, which="x"):
    """n runs: reading 2 at the observer's step 0 by a Gaussian meter of resolution
    sigma, reading 1 at step t. Returns the two recorded values (n, 2) and sigma.

    The joint law of sequential Gaussian meters on the law's Gaussian state is Gaussian
    with covariance equal to the symmetrized correlation; the first meter adds A^2/sigma^2
    to the variance of the second through its back-action."""
    C = state.ordered(np.array([t]), which)[0]
    S = float(np.real((c1 * c2 * C).sum()))
    A = float(np.imag((c1 * c2 * C).sum()))
    k = 0 if which == "x" else 1
    V1 = float((c1 * c1 * state.cov[:, 0, 0]).sum())
    V2 = float((c2 * c2 * state.cov[:, k, k]).sum())
    if sigma is None:
        sigma = max(np.sqrt(abs(A)), 0.05 * np.sqrt(V2))
    cov = np.array([[V2 + sigma**2, S], [S, V1 + sigma**2 + A**2 / sigma**2]])
    y = rng.multivariate_normal([0, 0], cov, size=n)
    return y, sigma


def read_kick(state, c1, cK, t, n, rng, kick=1.0, sigma=None):
    """n runs: a write displaces the field along mode coefficients cK by +kick or -kick
    (a fair coin, recorded), and reading 1 is taken t steps later with resolution sigma.
    Returns (signs (n,), values (n,))."""
    resp = state.response(np.array([t]))[0]
    shift = float((c1 * cK * resp).sum()) * kick
    V1 = float((c1 * c1 * state.cov[:, 0, 0]).sum())
    if sigma is None:
        sigma = 0.05 * np.sqrt(V1)
    sign = rng.integers(0, 2, n) * 2 - 1
    y = sign * shift + rng.standard_normal(n) * np.sqrt(V1 + sigma**2)
    return sign, y


# ---------------------------------------------------------------------------
# analyses on records only
# ---------------------------------------------------------------------------


def estimate_cov(bins, width, groups=32):
    """Covariance of recorded values with delete-a-group jackknife errors."""
    y = bins * width
    y = y - y.mean(0)
    n = len(y)
    K = y.T @ y / (n - 1)
    g = np.array_split(np.arange(n), groups)
    reps = []
    for idx in g:
        keep = np.setdiff1d(np.arange(n), idx)
        z = y[keep] - y[keep].mean(0)
        reps.append(z.T @ z / (len(z) - 1))
    reps = np.array(reps)
    err = np.sqrt((groups - 1) / groups * ((reps - reps.mean(0)) ** 2).sum(0))
    return K, err


def estimate_mean_product(y, groups=32):
    v = y[:, 0] * y[:, 1]
    g = np.array_split(np.arange(len(v)), groups)
    reps = np.array([np.delete(v, idx).mean() for idx in g])
    return v.mean(), np.sqrt((groups - 1) / groups * ((reps - reps.mean()) ** 2).sum())


def estimate_shift(sign, y, groups=32):
    v = sign * y
    g = np.array_split(np.arange(len(v)), groups)
    reps = np.array([np.delete(v, idx).mean() for idx in g])
    return v.mean(), np.sqrt((groups - 1) / groups * ((reps - reps.mean()) ** 2).sum())
