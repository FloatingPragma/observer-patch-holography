"""One-write disjoint-corner response to the last odd load comparisons."""
import argparse
import json
from pathlib import Path

import numpy as np

from ..unison import reader
from ..unison.round_screen import geometry, law
from . import counter, read

CAP = 256


def coefficients(chart, G, m2, d):
    link = d[chart.edges].mean(axis=1)
    root = np.sqrt(chart.area)
    potential = m2*d + (G.T @ (G @ (root*d))) / (4*root)
    return link, potential


def apply(G, coeff, x):
    a, v = coeff
    return G.T @ (a*(G @ x)) + v*x


def reported(G, m, coeff, edges, pins):
    a, v = coeff
    return G.T @ (a*edges) + v*pins/m


def balance(G, m, change, delta, gamma):
    """Factor the additional covariance. Uses only a fixed chart bound as target."""
    a, v = change
    covariance = (G.T * a**2) @ G + np.diag((v/m)**2)
    upper = delta**2 * (2*gamma + (m + gamma/(2*m))**2)
    scale = law.H**2 / (8*law.S)
    return np.linalg.cholesky(scale * (upper*np.eye(len(v)) - covariance))


def design(chart, G, coef, d, edges):
    """Columns are signed half-differences, one per eligible seam."""
    a, v = coef
    u = d[:, None] * G[edges].T
    H = -law.H**2/2 * (G.T @ (a[:, None]*(G @ u)) + v[:, None]*u)
    # Exclude every source endpoint and every common neighbour of its ends.
    # Each retained nonzero pair therefore touches just one end of that seam.
    adj = (G.T @ G) < 0
    src = chart.edges[edges]
    near = adj[:, src].sum(axis=2)
    mask = np.any(near == 1, axis=1) & ~np.any(near == 2, axis=1)
    mask[src.ravel()] = False
    H[~mask] = 0
    return H


def sample(H, signs, observation, simultaneous, raw):
    """Sufficient sums for a randomization score at any specified coefficient."""
    expected = H @ signs
    w = H.T @ observation
    b = H.T @ expected
    c = H.T @ simultaneous
    return dict(cross=float(signs @ w), scale=float(expected @ expected),
                expected_scale=float(np.sum(H*H)), raw_cross=float(raw @ expected),
                v0=float(w @ w), v1=float(w @ b), v2=float(b @ b),
                now_cross=float(signs @ c), now_v=float(c @ c))


def step(t, eligible, chart, G, m, gamma, d, coefs, rate, mean, close, pins,
         signs, flow):
    """Use only two consecutive writes and a predictor known before the signs."""
    h, s = law.H, law.S
    sigma = signs[t, eligible]
    D = d[t]
    coef = coefs[t]
    H = design(chart, G, coef, D, eligible)
    if not H.any():
        return None
    # Current opening reports do not use the contrast. Change the selected
    # load gains to their midpoints, including currently stationary outcomes.
    midpoint = flow[t].astype(float).copy()
    midpoint[eligible] -= sigma/2
    y, pin = mean[t], pins[t, :, 0]
    if t:
        y = (y + close[t-1])/2
        pin = (pin + pins[t-1, :, 1])/2
    opening = reported(G, m, coef, y, pin)
    p0 = G.T @ midpoint - h/2*opening
    if t:
        p0 += rate[t-1] - h/2*reported(G, m, coefs[t-1], y, pin)
    baseline = h*opening + h*h*apply(G, coef, D*p0)

    # The closing and next opening meters read the same positions. Their
    # independent difference supplies the noise needed for the variance match.
    change = tuple(v-u for u, v in zip(coef, coefs[t+1]))
    old, new = pins[t, :, 1], pins[t+1, :, 0]
    switch = h/2 * reported(G, m, change, (close[t]+mean[t+1])/2, (old+new)/2)
    factor = balance(G, m, change, 1/(2*counter.capacity(chart)), gamma)
    extra = factor @ (np.sqrt(s/2)*(old-new))
    raw = rate[t+1] - rate[t] - G.T @ flow[t+1]
    observed = raw + baseline + switch + extra
    active = np.flatnonzero(H.any(axis=0))
    pairs = np.argwhere(H != 0)
    k, j = map(int, pairs[0])
    local = G[eligible].T / 2
    local_weights = local.T @ (rate[t]-p0)
    local_target = local.T @ (local @ sigma)
    first = dict(write=t+1, edge=int(eligible[j]), corner=k,
                 source_corners=chart.edges[eligible[j]].tolist(),
                 sign=int(sigma[j]), half_difference=float(H[k,j]),
                 prediction=float((H @ sigma)[k]), observed=float(observed[k]))
    return dict(first=first, used=len(active), pairs=len(pairs), receivers=int(H.any(axis=1).sum()),
                local_cross=float(sigma @ local_weights), local_scale=float(sigma @ local_target),
                local_v0=float(local_weights @ local_weights),
                local_v1=float(local_weights @ local_target),
                local_v2=float(local_target @ local_target),
                **sample(H, sigma, observed, rate[t]-p0, raw))


def trial(folder):
    log, tape, _, receipts = read.receive(folder)
    if tape["rate"][:, :, 3].any():
        raise ValueError("unexpected launch")
    chart = geometry.chart(log["faces"])
    G, m2 = read.matrices(chart)
    gamma = np.diag(G.T @ G).max()
    full_rate = tape["rate"][:, :, 1]
    flow, odd, last = reader.verify(log, {**{k:tape[k] for k in ("lo", "hi", "close")},
                                         "rate": full_rate})
    rate = full_rate[:CAP]
    pins = tape["rate"][:CAP, :, [0, 2]]
    d = counter.replay(chart, rate)
    coefs = [coefficients(chart, G, m2, a) for a in d]
    signs = np.sign(tape["lo"]-tape["hi"])
    mean = (tape["lo"]+tape["hi"])/2
    active = (odd[:CAP] != 0) & last
    rows = []
    for t in range(len(rate)-1):
        eligible = np.flatnonzero(active[t])
        if len(eligible):
            r = step(t, eligible, chart, G, np.sqrt(m2), gamma, d, coefs, rate,
                     mean, tape["close"], pins, signs, flow)
            if r is not None:
                rows.append(r)
    return dict(key=folder.name, receipts=receipts, writes=len(rate),
                terminal_odd=int(active.sum()), with_next=int(active[:-1].sum()),
                windows=len(rows), used=sum(x["used"] for x in rows),
                pairs=sum(x["pairs"] for x in rows), receivers=sum(x["receivers"] for x in rows),
                first=rows[0]["first"] if rows else None, sums=totals(rows))


def totals(rows):
    return {k:sum(r[k] for r in rows)
            for k in ("cross","scale","expected_scale","raw_cross","v0","v1","v2","now_cross","now_v",
                      "local_cross","local_scale","local_v0","local_v1","local_v2")}


def log_e(x, v):
    """Unit normal mixture of sign bets. Two overlapping write parities."""
    return float(-0.5*np.log1p(2*v) + x*x/(2*(1+2*v)))


def summarize(a):
    def score(beta, prefix=""):
        x = a[prefix+"cross"] - beta*a[prefix+"scale"]
        v = a[prefix+"v0"] - 2*beta*a[prefix+"v1"] + beta**2*a[prefix+"v2"]
        return dict(beta=beta, difference=x, squared_weights=v, log_e=log_e(x, v))
    return dict(**a, apparent_gain=a["cross"]/a["scale"] if a["scale"] else None,
                tests=[score(b) for b in (-1, 0, 1)],
                local_tests=[score(b, "local_") for b in (-1, 0, 1)],
                simultaneous_log_e=log_e(a["now_cross"], a["now_v"]))


def audit(root,bookings=counter.FRESH):
    trials = [trial(Path(root)/f"L{level}-{seed}") for level, seed in bookings]
    return dict(trials=trials,
                totals={k:sum(t[k] for t in trials)
                        for k in ("writes","terminal_odd","with_next","windows","used","pairs","receivers")},
                result=summarize(totals([t["sums"] for t in trials])))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument('--repeat', action='store_true')
    args = p.parse_args()
    from .repeat import BOOKINGS
    print(json.dumps(audit(args.root, BOOKINGS if args.repeat else counter.FRESH),
                     indent=2, allow_nan=False))
