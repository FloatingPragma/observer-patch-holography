"""What the observers of one patch read from the coin journals of a settled Hush sphere.

Each corner's journal holds probe coins (outcome o, read in sigma_y) and kick coins
(outcome s, read in sigma_z), alternating with the corner's own count (`coins`). The
observers of patch 0 form smooth readings: Gaussian bumps of width rho (hops) around 19
centres, pooled over centre pairs at each planar distance d <= 3. From probe-coin pairs
at even lags they estimate the symmetric two-time function of the smooth field, from
kick-then-probe pairs at odd lags its commutator. They compare both with their effective
description, a 2+1D massless quantum field in its vacuum:

    S(d, T) = a_S P int k^2 e^{-k^2 rho^2} J0(k d) cos(k v T) dk,
    D(d, T) = -a_D P int k^2 e^{-k^2 rho^2} J0(k d) sin(k v T) dk,

with one speed v (hops per step) and two amplitudes. The quiet state has a_S = a_D; a
uniform occupation n gives a_S / a_D = 1 + 2n, a temperature Theta multiplies the
symmetric integrand by coth(k / 2 Theta). Speeds are also fitted per direction of the
centre pairs (three bins) and per half of the patch.

The analysis sees only pair averages. Each average is computed from the settled state
under the Gaussian evaluation (error below `coins.gaussian_error_bound`) and receives
the sampling error of N = D tau / 2 independent coin pairs per corner pair and lag,
where D counts dwells of tau steps. The same reading is applied to three other field
states read with the same coins: the exact quiet state, the state with the memory off
(10,000 free steps from blank registers) and a local damping of the same rate.

    python -m model.candidate_laws.hush.observers --level 3
"""

from __future__ import annotations

import argparse
import json

import numpy as np
from scipy.optimize import least_squares
from scipy.special import j0

from . import campaign as K
from . import coins, memory
from . import records as R
from .law import settle_sphere
from .sphere import H

SPEED = H * np.sqrt(1.5)
N_PER_G2 = 3751.5  # coin occupation per g^2 (uniform over modes; coins.coin_fixed_point)


def smooth_classes(P, rho, dmax=3.01):
    """Weight matrices of the pooled smooth readings, by kind ('all', 'dir0-2', 'half0-1')
    and planar distance between bump centres."""
    rc = max(1, P.inradius - 3)
    cen = np.flatnonzero(P.hop <= rc)
    Xc = P.X[cen]
    Ub = np.exp(-((P.X[None, :, :] - Xc[:, None, :]) ** 2).sum(-1) / (2 * rho**2))
    dv = Xc[None, :, :] - Xc[:, None, :]
    dc = np.sqrt((dv**2).sum(-1))
    ang = np.mod(np.arctan2(dv[..., 1], dv[..., 0]), np.pi)
    dists = np.unique(np.round(dc, 6))
    dists = dists[dists <= dmax]
    half = (Xc[:, 0] >= np.median(Xc[:, 0])).astype(int)
    out = {}

    def add(key, mask):
        pr = np.argwhere(mask)
        if len(pr):
            out[key] = (np.einsum("pi,pj->ij", Ub[pr[:, 0]], Ub[pr[:, 1]]) / len(pr), float(key[1]))

    for d in dists:
        m = np.isclose(dc, d)
        add(("all", d), m)
        if d > 0:
            for b in range(3):
                add((f"dir{b}", d), m & (ang >= b * np.pi / 3 - 1e-6) & (ang < (b + 1) * np.pi / 3 - 1e-6))
        for h in (0, 1):
            add((f"half{h}", d), m & (half[:, None] == h) & (half[None, :] == h))
    return out, len(cen)


class Templates:
    """Continuum quiet-state templates for smooth readings of width rho."""

    def __init__(self, rho):
        self.rho = rho
        self.k = np.linspace(0, 12 / rho, 4000)
        self.pref = np.sqrt(1.5) * (2 * np.pi * rho**2) ** 2 / (np.sqrt(3) / 2) / (4 * np.pi)

    def __call__(self, d, X, kind, theta=0.0):
        k = self.k
        f = k**2 * np.exp(-((k * self.rho) ** 2)) * j0(k * d)
        if kind == "cos":
            if theta > 0:
                f = f * np.where(k > 0, 1 / np.tanh(np.maximum(k / (2 * theta), 1e-9)), 0.0)
            return self.pref * np.trapezoid(f[None] * np.cos(np.outer(X, k)), k, axis=1)
        return -self.pref * np.trapezoid(f[None] * np.sin(np.outer(X, k)), k, axis=1)


def fit(obs, keys, classes, tm, ts, mode):
    """Joint fit of field-coin (even lags) and kick-coin (odd lags) readings.
    mode 'vac': (v, a_S, a_D); 'therm': (v, a_D, n_u, Theta)."""
    ev = ts % 2 == 0
    od = ~ev

    def resid(p):
        r = []
        for key in keys:
            mo, ms, er = obs[key]
            d = classes[key][1]
            if mode == "vac":
                v, aS, aD = p
                th, fac = 0.0, aS
            else:
                v, aD, nu, th = p
                fac = aD * (1 + 2 * nu)
            r.append((mo[ev] - fac * tm(d, v * ts[ev], "cos", th)) / er[ev])
            r.append((ms[od] - aD * tm(d, v * ts[od], "sin")) / er[od])
        return np.concatenate(r)

    if mode == "vac":
        p0, lo, hi = [0.4, 1, 1], [0.05, 0.01, 0.01], [2, 10, 10]
    else:
        p0, lo, hi = [0.4, 1, 0.01, 0.02], [0.05, 0.01, -0.4, 0], [2, 10, 5, 3]
    f = least_squares(resid, p0, bounds=(lo, hi))
    cov = np.linalg.pinv(f.jac.T @ f.jac)
    return f.x, np.sqrt(np.diag(cov)), float((f.fun**2).sum()), len(f.fun), cov


def campaign(s, g, U, rho=1.5, dwells=(1e11, 1e13), seed=7, max_lag=24):
    """The observers' readings of patch 0 for the law and three other states."""
    G = coins.coin_fixed_point(s, g, U)
    n, _ = memory.occupation(s.w, G)
    P = K.Patch(s, 0)
    A = P.S.area[P.corners]
    E = P.e[P.corners]
    bound, kmax, amax = coins.gaussian_error_bound(s, g, U, E, A)
    ts = np.arange(1, max_lag + 1)
    classes, n_cen = smooth_classes(P, rho)
    tm = Templates(rho)
    con = memory.contraction(s.w, s.bank, rows=s.rows)
    eps = float(np.arccos(con[0] ** (1 / s.bank.tau)))
    states = {"law": coins.law_state(s, G), "quiet": R.quiet(s.w),
              "memory off": R.frozen(s.w, R.blank_product(s.w), 10_000), "local damping": R.markov(s.w, eps)}
    out = dict(level=s.level, g=g, coin_occupation=dict(mean=float(n.mean()), min=float(n.min()), max=float(n.max())),
               rho=rho, centres=n_cen, gaussian_bound=bound, k_max=kmax, a_max=amax, speed_law=SPEED, tau=s.bank.tau,
               states={})
    rng = np.random.default_rng(seed)
    for name, st in states.items():
        c_oo, c_so, _, _, _ = coins.wightman_pairs(st, E, A, ts, g)
        mean = {key: (np.einsum("xy,txy->t", W, c_oo) / g**2, np.einsum("xy,txy->t", W, c_so) / g**2,
                      np.sqrt((W**2).sum())) for key, (W, d) in classes.items()}
        allk = [key for key in classes if key[0] == "all"]
        res = {}
        for D in dwells:
            N = D * s.bank.tau / 2
            obs = {key: (mo + rng.standard_normal(len(ts)) * w / np.sqrt(N) / g**2,
                         ms + rng.standard_normal(len(ts)) * w / np.sqrt(N) / g**2,
                         np.full(len(ts), w / np.sqrt(N) / g**2)) for key, (mo, ms, w) in mean.items()}
            x, e, chi, npt, cov = fit(obs, allk, classes, tm, ts, "vac")
            ratio = x[1] / x[2]
            rerr = ratio * np.sqrt(cov[1, 1] / x[1] ** 2 + cov[2, 2] / x[2] ** 2 - 2 * cov[1, 2] / (x[1] * x[2]))
            xt, et, chit, _, _ = fit(obs, allk, classes, tm, ts, "therm")
            dirs = [fit(obs, [k for k in classes if k[0] == f"dir{b}"], classes, tm, ts, "vac")[:2] for b in range(3)]
            halves = [fit(obs, [k for k in classes if k[0] == f"half{h}"], classes, tm, ts, "vac")[:2] for h in (0, 1)]
            res[f"{D:.0e}"] = dict(
                coin_pairs_per_corner_pair_and_lag=N, speed=x[0], speed_err=e[0], a_S=x[1], a_S_err=e[1],
                a_D=x[2], a_D_err=e[2], chi2_dof=chi / (npt - 3), occupation=(ratio - 1) / 2, occupation_err=rerr / 2,
                theta=xt[3], theta_err=et[3], uniform_part=xt[2], chi2_thermal=chit, chi2_quiet_shape=chi,
                speed_by_direction=[(float(a[0]), float(b[0])) for a, b in dirs],
                speed_by_half=[(float(a[0]), float(b[0])) for a, b in halves])
        out["states"][name] = res
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--level", type=int, default=3)
    ap.add_argument("--seed", type=int, default=None, help="preparation seed; default 1800 + level")
    ap.add_argument("--occupation", type=float, default=0.01, help="coin occupation n; g = sqrt(n / 3751.5)")
    ap.add_argument("--rho", type=float, default=1.5)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    s = settle_sphere(a.level, a.seed if a.seed is not None else 1800 + a.level)
    U = coins.coin_unit(s)
    g = float(np.sqrt(a.occupation / N_PER_G2))
    res = campaign(s, g, U, rho=a.rho)
    for name, r in res["states"].items():
        for D, x in r.items():
            print(f"{name:14s} D={D}: speed {x['speed']:.4f}+-{x['speed_err']:.4f} (law {SPEED:.4f}), a_S {x['a_S']:.4f}, "
                  f"a_D {x['a_D']:.4f}, occupation {x['occupation']:+.4f}+-{x['occupation_err']:.4f}, "
                  f"Theta {x['theta']:.4f}+-{x['theta_err']:.4f}, chi2/dof {x['chi2_dof']:.2f}")
    if a.out:
        json.dump(res, open(a.out, "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
