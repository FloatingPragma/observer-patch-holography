"""Two matched, half-filled local references on the Level 202 strict contact."""

import argparse
from functools import cache
import json
from math import asin, atan2, log, pi, sqrt

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.electric import repair_terms
from . import gateway_pair as gp, orbital_passage as passage, weak_orbital as w

SEED = 79044661258011
TRIALS = 2**42
A, H = 1553752664, 1553752688
MOUTHS = (0, 3)
H_SUPPORT = ((H, 1, 1553752691, 2), (H, 10, 1553752644, 8))
WAITS = (1/24, 2.)
# Confidence accounting includes preparations and control banks.
TAIL = log(8192/.01)/2


def check_opening():
    row = gp.leads()[79044661257994]
    _, a, h, i, j = next(r for r in gp.GATES if r[0] == row["id"])
    if tuple(row["offsets"][:2]) != (A, H) or (a[i], h[j]) != MOUTHS:
        raise ValueError("Check the two ends of the strict contact")


def reference(x, excited=False):
    """The slow plane transverse to x, or the same fifth-turn bins higher up."""
    adj = w.ob.marker.geometry()[0]
    y, z = np.flatnonzero(adj[x])[:2]
    v = np.eye(12)[:, y]-np.eye(12)[:, z]
    odd = v-v[w.ob.chamber()[2]]
    u = odd+adj@odd/sqrt(5)
    if excited:
        u *= 2*adj[x]-1
    return u/np.linalg.norm(u)


def blank(u):
    return np.array([u[j]-u[i] for i, j in w.ob.WORDS])/sqrt(24)


def issued(x, r):
    """Remove a D or V, suppressing the symmetric spectator index.

    Use minority-first coordinates on both sides, up to a common sign.
    """
    lookup = dict(zip(w.ob.WORDS, r, strict=True))
    return np.array([lookup[i, k if j == x else j] if x in (j, k) else 0
                     for i, j, k in w.WORDS])/sqrt(2)


@cache
def lines(x, excited=False):
    r = blank(reference(x, excited))
    return r, w.select(issued(x, r))[2]


@cache
def gates(t):
    return expm(-.5j*t*w.ob.chamber()[0]), w.dwell(t)


@cache
def amplitude(x, excited, upper, t):
    """Overlap of two histories after the same filter. Independently evolve each."""
    r, pair = lines(x, excited)
    early = pair[upper]
    dwell_blank, dwell_tag = gates(t)
    late = w.select(issued(x, dwell_blank@r))[2][upper]
    norm = float(early@early)
    return norm, np.vdot(dwell_tag@early, late)/norm


@cache
def lower_control(x, t):
    """Same signed changes, but select a port vector in the weak doublet."""
    u = reference(x)
    v = np.array([2*u[i]-u[j]-u[k] for i, j, k in w.WORDS])
    v /= np.linalg.norm(v)
    r = blank(u)
    a = v@issued(x, r)
    b = v@issued(x, gates(t)[0]@r)
    # Each transposition carries v(u) to v(Su).
    k = (5*np.eye(12)-w.ob.marker.geometry()[0])/2
    return a*a, np.vdot(expm(-1j*t*k)@u, u)*b/a


def branch(contrast, current):
    """Count both coins of a given signed contrast and outgoing flux."""
    if contrast not in (-2, 2) or current not in (0, 3*contrast//2):
        raise ValueError("Impossible service")
    incoming = (6, 0) if contrast == 2 else (0, 6)
    return sum(float(term.amplitude)**2 for term in repair_terms(*incoming)
               if term.collar[1] == contrast and term.flux == current)


def fringe(t, gains, current=3, excited=False, upper=(0, 0), marked=False):
    if upper is None:
        data = [lower_control(x, g*t) for x, g in zip(MOUTHS, gains, strict=True)]
    else:
        data = [amplitude(x, excited, s, g*t)
                for x, g, s in zip(MOUTHS, gains, upper, strict=True)]
    (a, v), (b, z) = data
    p = a*b*branch(-2 if current < 0 else 2, current)
    return p, (0j if marked else v*z*np.exp(1j*t*current**2/36))


def sample(rng, probability, visibility, trials=TRIALS):
    """Separate trials per pointer phase. Keep every rejection."""
    counts = []
    for value in (visibility.real, visibility.imag):
        ok = int(rng.binomial(trials, probability))
        plus = int(rng.binomial(ok, np.clip((1+value)/2, 0, 1)))
        counts.append([trials-ok, ok-plus, plus])
    return counts


def angle(counts, trials=TRIALS):
    v = []
    err = 0.
    for lost, minus, plus in counts:
        n = plus+minus
        if min(lost, minus, plus) < 0 or n+lost != trials or not n:
            raise ValueError("Incomplete bank")
        v.append((plus-minus)/n)
        err += (2*sqrt(TAIL/n)+1e-9)**2
    z = complex(*v)
    if abs(z) <= sqrt(err):
        raise ValueError("No resolved coherence")
    return atan2(z.imag, z.real), asin(sqrt(err)/abs(z))


def ratio(a, b, tick):
    t, e = tick
    if not e < t:
        raise ValueError("Unresolved neutral clock")
    ends = [s/r for s in (a-b, a+b) for r in (t-e, t+e)]
    return min(ends), max(ends)


def price(history, clocks, trials=TRIALS):
    """Resolve the long phase with an unaliased first comparison."""
    c, d = (angle(row, trials) for row in clocks)
    if c[0]+c[1] >= pi/61:
        raise ValueError("Short clock can wrap")
    lo, hi = ratio(*angle(history[0], trials), c)
    y, radius = angle(history[1], trials)
    rough = [u*v for u in (lo, hi) for v in (d[0]-d[1], d[0]+d[1])]
    k = round(((max(rough)+min(rough))/2-y)/(2*pi))
    centre = y+2*pi*k
    if max(abs(x-centre) for x in rough)+radius >= pi:
        raise ValueError("Ambiguous long clock")
    a, b = ratio(centre, radius, d)
    if max(a, lo) > min(b, hi):
        raise ValueError("Incompatible waits")
    return a, b


def odd(rng, x, excited, upper):
    """Odd probability averaged over the 30 internal edges at one receiver."""
    r, pair = lines(x, excited)
    h2 = w.ob.chamber()[0]
    v = pair[upper]
    rates = (r@h2@r/60, v@w.chamber()[0]@v/(v@v)/60)
    before, after = [int(rng.binomial(TRIALS, q)) for q in rates]
    d = 30*(after-before)/TRIALS
    radius = 60*(sqrt(TAIL/TRIALS)+1.e-9)
    return dict(counts=[before, after], excess=(d-radius, d+radius))


def difference(x, y):
    return (x[0]-y[1], x[1]-y[0])


def run():
    check_opening()
    rng = np.random.default_rng(SEED)
    clocks = [sample(rng, 1., np.exp(1j*t)) for t in WAITS]
    data = {}
    choices = dict(parked=[(0, 0)], first=[(1, 0)], second=[(0, 1)],
                   both=[(1, 1)], reverse=[(1, 1), -3], neutral=[(1, 1), 0],
                   half=[(.5, .5)], mixed=[(1, 1), 3, False, (0, 1)],
                   excited=[(1, 1), 3, True], other=[(1, 1), 3, False, None])
    for key, args in choices.items():
        history = [sample(rng, *fringe(t, *args)) for t in WAITS]
        data[key] = dict(counts=history, cost=price(history, clocks))
    off = data["parked"]["cost"]
    excess = {k: difference(d["cost"], off) for k, d in data.items()
              if k not in ("neutral", "parked")}
    low, high = map(sum, zip(excess["first"], excess["second"], strict=True))
    detectors = {x: [odd(rng, x, excited, upper)
                     for excited, upper in [(False, 0), (False, 1), (True, 0)]]
                 for x in MOUTHS}
    return dict(seed=SEED, attempts_per_phase=TRIALS, clocks=clocks, data=data,
                corrected=excess, predicted_pair=(low, high), edges=detectors,
                marked=sample(rng, *fringe(2., (1, 1), marked=True)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-public", action="store_true")
    if parser.parse_args().verify_public:
        passage.verify_source(gp.fetch_public, H_SUPPORT)
    print(json.dumps(run(), allow_nan=False, indent=2))
