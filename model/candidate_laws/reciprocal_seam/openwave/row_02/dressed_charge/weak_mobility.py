"""Translate the entire lower angular tag with coherent address control."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
import json
from math import asin, cos, log, pi, sin, sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import repair_terms, swap_term
from . import weak_exchange as sweep, weak_pair as pair


w = pair.w
o = pair.passage.o
SITES = (o.H, o.A, o.B)
SOURCE = 1553752644
SEED = 79044661258034
N = 2**34
GROUP = 2**20
TRIALS = 2**42
P = 11*(1+7*sqrt(2)/10)/384
J = (72/145)*P/45
DURATION = sqrt(2)*pi/J
RADIUS = sqrt(log(8192/.01)/(2*TRIALS))+1e-9


def opening():
    """Reconstruct the initial compensated readings and the three charged stops."""
    pair.check_opening()
    sites, edges, *_ = o.layout()
    links = {frozenset((sites[i], sites[j])) for i, j in edges}
    a, b, h = o.A, o.B, o.H
    z, f, d = 1553752996, 1553752691, 1553752666
    fields = {(SOURCE, h): F(9, 2), (f, h): 12, (z, a): 18,
              (d, b): 12, (o.C, b): F(15, 2), (h, a): -F(3, 2), (a, b): -F(3, 2)}
    for path, flux in [((SOURCE, 1553752968, 1553753016, z), F(3, 2)),
                       ((o.C, o.X, o.Y, z), F(9, 2))]:
        for x, y in zip(path, path[1:]):
            fields[x, y] = flux
    if not {frozenset(e) for e in fields} <= links:
        raise ValueError("Missing address or return")
    charge = Counter({SOURCE: 6, f: 12, z: 12, d: 12, o.C: 12, a: -18, b: -18, h: -18})

    def check():
        div = Counter()
        for (x, y), v in fields.items():
            div[x] += v
            div[y] -= v
        if div != charge:
            raise ValueError("Wrong divergence")
        return sum(v*v for v in fields.values())/36

    first = check()
    terms = [t for t in repair_terms(6, 0, fields[SOURCE, h]) if t.right == 5]
    if sum(float(t.amplitude)**2 for t in terms) != .5:
        raise ValueError("Check both collars")
    fields[SOURCE, h] = terms[0].flux
    charge[SOURCE] += 3
    charge[h] -= 3
    loaded = check()
    for x, y in zip(SITES, SITES[1:]):
        fields[x, y] = swap_term(5, 0, fields[x, y]).flux
        charge[x] += 3
        charge[y] -= 3
        if check() != loaded:
            raise ValueError("Position-dependent link cost")
    return loaded-first


def reference():
    rays = np.array(w.ob.marker.frame_turns.identity.oriented_cell_frames()[0].evalf(), float).T
    rays /= np.linalg.norm(rays, axis=1, keepdims=True)
    return rays@rays[0]/2


def weights(gain):
    """Four equivalent combinations per pair of nonpolar axes."""
    adj = w.ob.marker.geometry()[0]
    active = np.flatnonzero(adj[0])
    partner = w.ob.chamber()[2]
    h = np.zeros((12, 12))
    for i in active:
        for j in active:
            value = 1 if i == j else (-5+(1-2*adj[i, j])*3*sqrt(5))/20
            h[np.ix_([i, partner[i]], [j, partner[j]])] = value
    return (1+gain*h)/144


@cache
def columns():
    """Return contact columns and the two local inventories at each mouth."""
    u = reference()
    h, c, z = w.chamber()
    lower = (c+(10*c-h@c)/sqrt(10))/60
    basis = np.linalg.eigh(lower)[1][:, -4:]
    raw = z@basis/sqrt(66)
    maps = {}
    for port in (0, 3, 8, 10):
        arrivals, _ = sweep.insertion(port, u)
        maps[port] = raw.T@arrivals/sqrt(2)
    single = (1+12*u*u)/24
    ref = np.column_stack([.5-single, single, single, .5-single])
    charged = []
    for x in range(12):
        at = np.array(w.WORDS)
        upper = raw[at[:, 0] == x]
        lower = raw[np.any(at[:, 1:] == x, axis=1)]
        a, b = upper.T@upper, lower.T@lower
        rest = (np.eye(4)-a-b)/9
        charged.append([4*rest, a, b, 5*rest])
    return maps, ref, np.array(charged)


def compression(gain=1., balance=True):
    """Project the single coherent reflection onto the three positions and four signs."""
    g = weights(gain)
    maps, r, c = columns()
    if np.min(g) < 0 or abs(g.sum()-1) > 1e-12:
        raise ValueError("Invalid address probabilities")
    rr = np.einsum("ij,il,jl", g, r, r)
    cr = np.einsum("ij,ilab,jl->ab", g, c, r)
    rc = np.einsum("ij,il,jlab->ab", g, r, c)
    out = np.zeros((3, 4, 3, 4))
    for x, (i, j) in enumerate(((3, 0), (8, 10))):
        out[x, :, x, :] += cr
        out[x+1, :, x+1, :] += rc
        out[(x+2) % 3, :, (x+2) % 3, :] += rr*np.eye(4)
        hop = maps[i]@g@maps[j].T
        out[x, :, x+1, :] += hop
        out[x+1, :, x, :] += hop.T
    out = out.reshape(12, 12)
    if balance:
        return (72*out+np.kron(np.diag([-1, 1, -1]), np.eye(4)))/145
    return out/2


def advance(m, t, steps):
    """All-success amplitude, evaluated without forming powers close to unity."""
    mu, v = np.linalg.eigh(m)
    a = t/(2*steps)
    log_radius = .5*np.log1p(-(1-mu**2)*sin(a)**2)
    phase = np.arctan2(mu*sin(a), cos(a))-a
    return (v*np.exp(steps*(log_radius+1j*phase)))@v.T


def launch():
    x = columns()[0][10][:, 10]
    return x/np.linalg.norm(x), float(x@x)/2


def packet(k):
    return np.array([1., sqrt(2), 1.])*np.exp(1j*k*np.arange(3))/2


def deliver(rng, start, duration, gain=1., balance=True, steps=N):
    m = compression(gain, balance)
    tag, weight = launch()
    psi = advance(m, duration, steps)@np.kron(start, tag)
    complete = psi.reshape(3, 4)
    probs = abs(complete@tag)**2
    different = np.linalg.norm(complete-np.outer(complete@tag, tag))**2
    prepared = int(rng.binomial(TRIALS, weight))
    counts = rng.multinomial(prepared, [*probs, different, 1-probs.sum()-different])
    return dict(prepared=prepared, counts=counts.tolist(),
                radius=sqrt(log(8192/.01)/(2*prepared))+1e-9)


def calibrate(rng):
    # Repeated odd versus even exposures on a neutral dimer, on its first rising arc.
    positive = int(rng.binomial(TRIALS, (1+sin(GROUP*DURATION/N))/2))
    bounds = [N/GROUP*asin(2*(positive/TRIALS+s*RADIUS)-1) for s in (-1, 1)]
    tag, rate = launch()
    m = compression()
    dials = []
    for k in (0, pi):
        psi = np.kron(packet(k), tag)
        odd = float(1-np.vdot(psi, m@psi).real)/2
        n = int(rng.binomial(TRIALS, rate))
        dials.append((n, int(rng.binomial(n, odd))))
    lo, hi = [hits/n for n, hits in dials]
    scale = (hi-lo)/2
    err = sum(sqrt(log(8192/.01)/(2*n))+1e-9 for n, _ in dials)/2
    phase = [(scale-err)*bounds[0], (scale+err)*bounds[1]]
    if not 0 < phase[0] < phase[1] < 2*pi:
        raise ArithmeticError("Unresolved rotation")
    amplitude = min(sin(t/2)**2 for t in phase)-bounds[1]**2/(8*N)
    return dict(clock=positive, duration=bounds, odd=dials,
                mobility=(scale-err, scale+err), endpoint_floor=max(0., amplitude)**2)


def run():
    field = opening()
    rng = np.random.default_rng(SEED)
    calibration = calibrate(rng)
    start = np.array([1., 0., 0.])
    banks = {}
    for name, changes in (("transfer", {}), ("half", dict(gain=.5)),
                          ("uniform", dict(gain=0.)), ("unbalanced", dict(balance=False)),
                          ("one_flag", dict(steps=1))):
        banks[name] = deliver(rng, start, DURATION, **changes)
    for k in (-1, 0, 1):
        banks[str(k)] = deliver(rng, packet(k*pi/2), DURATION/2, steps=N//2)
    return dict(seed=SEED, trials=TRIALS, field_change=str(field), steps=N,
                calibration=calibration, banks=banks)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
