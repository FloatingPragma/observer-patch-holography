"""Experiments of observers on one patch of a settled Hush sphere, read from records.

Each experiment draws its records from a `records.State` (the law, or a control), and
each analysis uses the records with the observers' own lattice coordinates and step
counts only. Predictions from theory are written next to the readings, never into them.

1 · Substrate is the settled sphere itself (law.py). Everything here is 2a: named
observers on face 0 of the screen, their readings, clocks and records.
"""

from __future__ import annotations

import numpy as np

from . import records as R
from .sphere import H

C0, V0 = np.sqrt(1.5), np.sqrt(3) / 2
SPEED = H * C0  # contacts per step of the patch field in the continuum (screen paper)
AMP = V0 / (4 * np.pi * C0)  # <q q> at distance |X| (contacts) is AMP*kappa/|X| in the continuum


class Patch:
    """Observers on one icosahedral face: corners, graph coordinates and readings."""

    def __init__(self, settled, face=0):
        S = settled.modes.sphere
        self.S, self.e, self.w = S, settled.e, settled.w
        self.corners, self.ij = R.face_patch(S, face)
        self.X = R.planar(self.ij)
        centre = self.X.mean(0)
        self.o = int(np.argmin(((self.X - centre) ** 2).sum(1)))
        self.Xo = self.X - self.X[self.o]
        self.hop = (np.abs(self.ij - self.ij[self.o]).sum(1)
                    + np.abs((self.ij - self.ij[self.o]).sum(1))) // 2
        # the patch reaches its edge at this hop distance from the centre
        boundary = np.array([self._on_boundary(v) for v in self.corners])
        self.inradius = int(self.hop[boundary].min())
        edges = {}
        for s, (a, b) in enumerate(S.seam_corners):
            edges[(int(a), int(b))] = (s, 1.0)
            edges[(int(b), int(a))] = (s, -1.0)
        self.edges = edges

    def _on_boundary(self, v):
        cells = np.flatnonzero((self.S.tri == v).any(1))
        return len(set(self.S.icoface[cells].tolist())) > 1

    def coeff(self, weights):
        """Mode coefficients of the reading sum_X weights[X] phi_X (or b_X)."""
        return weights @ self.e[self.corners]

    def unit(self, k):
        u = np.zeros(len(self.corners))
        u[k] = 1
        return u

    def seam(self, k1, k2):
        """Seam index and sign so that sign * E_s = phi(k2) - phi(k1)."""
        return self.edges[(int(self.corners[k1]), int(self.corners[k2]))]

    def index(self, ij):
        hit = np.flatnonzero((self.ij == np.asarray(ij)).all(1))
        return int(hit[0]) if len(hit) else None


# ---------------------------------------------------------------------------
# E1 + E4: equal-time correlations and the metric
# ---------------------------------------------------------------------------


def e1_equal_time(state, patch, n_runs, rng, rmax=None):
    """Joint sharp readings of phi_X - phi_o for every corner within rmax hops."""
    rmax = patch.inradius if rmax is None else rmax
    sel = np.flatnonzero((patch.hop >= 1) & (patch.hop <= rmax))
    U = np.zeros((len(sel), len(patch.corners)))
    U[np.arange(len(sel)), sel] = 1
    U[:, patch.o] -= 1
    cU = U @ patch.e[patch.corners]
    bins, width = R.read_equal(state, cU, n_runs, rng)
    return dict(sel=sel, bins=bins, width=width)


def _design(patch, sel, g):
    X = patch.Xo[sel]
    pairs = [(a, b) for a in range(len(sel)) for b in range(a + 1, len(sel))]
    rows = []
    for a, b in pairs:
        rows.append(g(X[a] - X[b], sel[a], sel[b]) - g(X[a], sel[a], patch.o) - g(X[b], sel[b], patch.o))
    return np.array(pairs), np.array(rows)


def analyse_e1(rec, patch, rng, groups=32):
    """Fit three effective descriptions on half the pairs and test on the other half:
    2+1D (1/|X|, Euclidean), the contact count (1/hops) and 1+1D (-log|X|). Then the
    best power p of |X|^-p, and the amplitude against the 2+1D field with kappa = 1."""
    K, err = R.estimate_cov(rec["bins"], rec["width"], groups)
    sel = rec["sel"]
    ijo = patch.ij - patch.ij[patch.o]

    def hops(a, b):
        d = patch.ij[a] - patch.ij[b]
        return (abs(d[0]) + abs(d[1]) + abs(d[0] + d[1])) / 2

    models = {
        "2+1D Euclidean 1/|X|": lambda Z, a, b: 1 / np.linalg.norm(Z),
        "contact count 1/hops": lambda Z, a, b: 1 / hops(a, b),
        "1+1D -log|X|": lambda Z, a, b: -np.log(np.linalg.norm(Z)),
    }
    pairs = np.array([(a, b) for a in range(len(sel)) for b in range(a + 1, len(sel))])
    y = K[pairs[:, 0], pairs[:, 1]]
    s = err[pairs[:, 0], pairs[:, 1]]
    half = rng.permutation(len(pairs)) < len(pairs) // 2
    out = {}
    for name, g in models.items():
        _, x = _design(patch, sel, g)
        A = np.stack([x, np.ones_like(x)], 1)
        coef = np.linalg.lstsq(A[half] / s[half, None], y[half] / s[half], rcond=None)[0]
        res = (y[~half] - A[~half] @ coef) / s[~half]
        out[name] = dict(amplitude=float(coef[0]), chi2_per_pair_held_out=float((res**2).mean()),
                         n_held_out=int((~half).sum()))
    # power scan
    ps = np.linspace(0.2, 2.0, 91)
    chi = []
    for p in ps:
        _, x = _design(patch, sel, lambda Z, a, b, p=p: np.linalg.norm(Z) ** (-p))
        A = np.stack([x, np.ones_like(x)], 1)
        coef = np.linalg.lstsq(A / s[:, None], y / s, rcond=None)[0]
        chi.append((((y - A @ coef) / s) ** 2).sum())
    chi = np.array(chi)
    k = int(np.argmin(chi))
    ok = ps[chi <= chi[k] + 1]
    out["power"] = dict(best=float(ps[k]), interval=[float(ok.min()), float(ok.max())],
                        chi2_min_per_pair=float(chi[k] / len(y)))
    out["amplitude_2+1D_predicted_kappa1"] = float(AMP)
    out["pairs"] = int(len(pairs))
    return out


# ---------------------------------------------------------------------------
# E2: the light cone from writes
# ---------------------------------------------------------------------------


def e2_light_cone(state, patch, ts, n_runs, rng, eps=1.0):
    """A ring of writes around the centre corner o at the observers' step 0: amounts
    eps * (C A^-1 delta_o)_s on the six seams at o. The ring moves no charge (D C = 0), so
    it adds no static field; it displaces the corner field at o by eps. Readers: the seam
    field E_s = phi(b) - phi(a) on the seams along the six rays from o, at distance d =
    hop distance of the far end. Records per reader and step: (sign of the ring, reading)."""
    cK = patch.e[patch.corners[patch.o]] * eps  # x_j displacement of every mode
    rays = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
    readers = []
    for r in rays:
        for d in range(1, patch.inradius + 1):
            a = patch.index(patch.ij[patch.o] + np.multiply(r, d - 1))
            b = patch.index(patch.ij[patch.o] + np.multiply(r, d))
            if a is None or b is None:
                continue
            readers.append((r, d, patch.coeff(patch.unit(b) - patch.unit(a))))
    resp = state.response(np.asarray(ts))
    V = state.cov[:, 0, 0]
    out = []
    for r, d, c1 in readers:
        shifts = resp @ (c1 * cK)
        var = float((c1 * c1 * V).sum())
        sign = rng.integers(0, 2, (len(ts), n_runs)) * 2 - 1
        y = sign * shifts[:, None] + rng.standard_normal((len(ts), n_runs)) * np.sqrt(var * 1.0025)
        out.append(dict(ray=r, dist=d, sign=sign, y=y))
    return dict(ts=np.asarray(ts), readers=out)


def analyse_e2(rec, dmin=1):
    """Mean shift per unit ring, against step, per distance (rms over the six rays).
    Arrival = the step of the largest shift; front = the first step above five standard
    errors. Speeds are fitted as distance against step."""
    ts = rec["ts"]
    by = {}
    for rd in rec["readers"]:
        if rd["dist"] < dmin:
            continue
        v = rd["sign"] * rd["y"]
        by.setdefault(rd["dist"], []).append((v.mean(1), v.std(1) / np.sqrt(v.shape[1])))
    peak = {}
    for d, lst in sorted(by.items()):
        m = np.sqrt(np.mean([x[0] ** 2 for x in lst], 0))
        e = np.sqrt(np.mean([x[1] ** 2 for x in lst], 0))
        k = int(np.argmax(m))
        first = np.flatnonzero(m > 5 * e)
        half = np.flatnonzero(m >= 0.5 * m[k])
        peak[int(d)] = dict(step_of_peak=int(ts[k]),
                            first_step_above_5sigma=int(ts[first[0]]) if len(first) else None,
                            first_step_at_half_peak=int(ts[half[0]]),
                            peak=float(m[k]), err=float(e[k]))
    d = np.array(sorted(peak), float)
    out = dict(by_distance=peak, speed_predicted=float(SPEED))
    for key in ("step_of_peak", "first_step_above_5sigma", "first_step_at_half_peak"):
        t = np.array([peak[int(x)][key] if peak[int(x)][key] is not None else np.nan for x in d], float)
        ok = np.isfinite(t)
        if ok.sum() >= 2:
            A = np.stack([t[ok], np.ones(ok.sum())], 1)
            v, b = np.linalg.lstsq(A, d[ok], rcond=None)[0]
            out["speed_from_" + key] = float(v)
    return out


# ---------------------------------------------------------------------------
# E3: fluctuation against response, tone by tone
# ---------------------------------------------------------------------------


def e3_tones(state, patch, ts, n_pair, n_kick, rng, rho=None):
    """P = sum u b with a smooth zero-sum bump u, read at two steps. Records: pairs of
    Gaussian meter readings of P at step 0 and at step t, and P(t) after a kick
    exp(-i eps P) at step 0 (writes of amounts eps (C A^-1 u)_s, a charge-free ring
    pattern and a calibrated kicker). Returned are the records' sufficient statistics per
    step: means and standard errors of y0*yt and of sign*yk / (2 eps)."""
    rho = 0.6 * patch.inradius if rho is None else rho
    r2 = (patch.Xo**2).sum(1)
    u = np.exp(-r2 / (2 * rho**2))
    u -= u.mean()
    c = patch.coeff(u)
    ts = np.asarray(ts)
    C = state.ordered(ts, "p", y="p") @ (c * c)  # <P(t) P(0)>, used only to draw outcomes
    resp = state.response(ts, y="p") @ (c * c)
    VR = float((c * c * state.cov[:, 0, 0]).sum())
    VP = float((c * c * state.cov[:, 1, 1]).sum())
    S, A = C.real, C.imag
    eps = 0.1 * np.sqrt(VP)
    stats = np.empty((len(ts), 4))
    for k in range(len(ts)):
        sig = 0.3 * np.sqrt(VP)
        back = (A[k] / sig) ** 2 if k else 0.0
        cov = np.array([[VP + sig**2, S[k]], [S[k], VP + sig**2 + back]])
        z = rng.multivariate_normal([0, 0], cov, size=n_pair)
        prod = z[:, 0] * z[:, 1]
        sign = rng.integers(0, 2, n_kick) * 2 - 1
        yk = sign * eps * resp[k] + rng.standard_normal(n_kick) * np.sqrt(VP * 1.0025)
        sh = sign * yk / (2 * eps)
        stats[k] = prod.mean(), prod.std() / np.sqrt(n_pair), sh.mean(), sh.std() / np.sqrt(n_kick)
    return dict(ts=ts, stats=stats, VR=VR, VP=VP)


def analyse_e3(rec, n_bins=6):
    """Energy sign of one reading from its records. S(t) = mean(y0 yt) is the symmetric
    part of <P(t) P(0)>, even in t; A(t) = mean shift / (2 eps) is its response part, odd
    in t. Per mode of frequency nu with n quanta above the quiet state the ordered
    function carries weight (n + 1) at +nu and n at -nu. So, with a symmetric window, the
    spectral weight at negative frequency over that at positive frequency is n / (n + 1)
    in every band: 0 in the quiet state, positive in an excited one. Bands hold equal
    shares of the positive weight; errors propagate linearly from the per-step standard
    errors of the records."""
    ts = rec["ts"].astype(float)
    S, Se, A, Ae = rec["stats"].T
    dt = ts[1] - ts[0]
    T = ts[-1] + dt
    w = np.cos(np.pi * ts / (2 * T)) ** 2
    mult = np.where(ts == 0, 1.0, 2.0) * w  # both signs of t
    nus = np.linspace(np.pi / T, np.pi / dt, 4000)
    cs, sn = np.cos(np.outer(nus, ts)) * mult, np.sin(np.outer(nus, ts)) * mult
    Sc, As = cs @ S, sn @ A
    pos, neg = Sc - As, Sc + As  # windowed weight at +nu and at -nu
    cum = np.cumsum(np.clip(pos, 0, None))
    cum /= cum[-1]
    edges = np.searchsorted(cum, np.linspace(0, 1, n_bins + 1)[1:-1])
    groups = np.split(np.arange(len(nus)), edges)
    bands = []
    for g in groups:
        a_c, a_s = cs[g].sum(0), sn[g].sum(0)
        P_, N_ = a_c @ S - a_s @ A, a_c @ S + a_s @ A
        # var of P and N from independent per-step errors
        vS, vA = (a_c**2 * Se**2).sum(), (a_s**2 * Ae**2).sum()
        k = N_ / P_
        # d k = (dN P - N dP) / P^2 with dN = dS + dA, dP = dS - dA
        err = np.sqrt(vS * (P_ - N_) ** 2 + vA * (P_ + N_) ** 2) / P_**2
        bands.append(dict(nu_lo=float(nus[g[0]]), nu_hi=float(nus[g[-1]]), kappa=float(k), err=float(err),
                          excess_quanta=float(k / (1 - k))))
    return dict(bands=bands, kappa_all=float(neg.sum() / pos.sum()))


# ---------------------------------------------------------------------------
# E5: the two channels at equal time
# ---------------------------------------------------------------------------


def e5_two_channels(state, patch, n_runs, rng, sep=2, radius=1.5):
    """Two smeared readings at distance `sep` on the patch, each compared with the patch
    average (part (c) of the patch theorem). Records: their binned values."""
    a = patch.o
    b = patch.index(patch.ij[patch.o] + [sep, 0])
    avg = np.ones(len(patch.corners)) / len(patch.corners)

    def bump(k):
        d2 = ((patch.X - patch.X[k]) ** 2).sum(1)
        u = (d2 <= radius**2).astype(float)
        return u / u.sum() - avg

    cU = np.stack([patch.coeff(bump(a)), patch.coeff(bump(b))])
    bins, width = R.read_equal(state, cU, n_runs, rng)
    return dict(bins=bins, width=width, sep=sep)


def analyse_e5(rec, groups=32):
    y = rec["bins"] * rec["width"]
    y = y - y.mean(0)
    v = (y**2).mean(0)
    al = np.sqrt(2) * (y**2 - v)
    be = (4 * np.pi / np.sqrt(3)) * (y**4 - 6 * v * y**2 + 3 * v**2)
    Cxy = (y[:, 0] * y[:, 1]).mean()

    def jk(f):
        g = np.array_split(np.arange(len(y)), groups)
        reps = np.array([f(np.delete(np.arange(len(y)), idx)) for idx in g])
        return float(f(np.arange(len(y)))), float(np.sqrt((groups - 1) / groups * ((reps - reps.mean()) ** 2).sum()))

    aa = jk(lambda i: (al[i, 0] * al[i, 1]).mean() - 4 * (y[i, 0] * y[i, 1]).mean() ** 2)
    bb = jk(lambda i: (be[i, 0] * be[i, 1]).mean() - 128 * np.pi**2 * (y[i, 0] * y[i, 1]).mean() ** 4)
    ab = jk(lambda i: (al[i, 0] * be[i, 1]).mean())
    ba = jk(lambda i: (be[i, 0] * al[i, 1]).mean())
    k4 = jk(lambda i: ((y[i, 0] ** 4).mean() / (y[i, 0] ** 2).mean() ** 2) - 3)
    return dict(C=float(Cxy), alpha_alpha_minus_4C2=aa, beta_beta_minus_128pi2C4=bb,
                alpha_beta=ab, beta_alpha=ba, excess_kurtosis=k4,
                alpha_alpha_pred=float(4 * Cxy**2), beta_beta_pred=float(128 * np.pi**2 * Cxy**4))
