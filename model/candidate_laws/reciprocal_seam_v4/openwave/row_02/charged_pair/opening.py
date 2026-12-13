"""Weigh the response to a local strict write using charge counts and even ports."""

from itertools import pairwise
from math import log, sqrt

import numpy as np
from scipy.linalg import expm

from .....reciprocal_seam.electric import repair_terms
from ....research.free_records.box import cli
from ...row_30 import neutral_clock, waves
from .meter import bounds, iv

FIELDS = (-1, -2, 0, -3)
TRIALS = 2**30
SEED = 12391238
EPS = 1e-10
QUESTIONS = ("right", "out", "rest1", "rest2", "turn1", "turn2")


def source(s, order, f):
    """Both collar alternatives. No filter or choice of incoming wave."""
    link = s.edges.index(waves.PATH[4:6])
    start = np.zeros((2, 10, 9), complex)
    for t in repair_terms(0, 6, f+3):
        x = 4 if t.left == 5 else 5
        i = order[x, 4]
        assert s.fluxes[i][link] == t.flux
        assert tuple(s.words[i][s.owners.index(a)] for a in waves.PATH[4:6]) == (t.left, t.right)
        start[t.collar[0], x, 4] += float(t.amplitude)
    assert np.array_equal(start[0], start[1])
    assert np.vdot(start, start).real == 1
    return sqrt(2)*start[0].ravel()


def rates(visits, initial):
    """Six binary questions. The two terminal ports include every miss."""
    a, b = visits
    first = a @ initial
    one = b @ first
    two = b @ (a @ one)

    def even(v, z):
        amplitudes = v.reshape(5, 2, 9).sum(axis=(1, 2))
        return float(abs(np.vdot(z**np.arange(5), amplitudes))**2/90)

    return dict(
        right=float(np.linalg.norm(first.reshape(10, 9)[5])**2),
        out=float(np.linalg.norm(one.reshape(10, 9)[[3, 6]])**2),
        rest1=even(one, -1), rest2=even(two, -1),
        turn1=even(one, -1j), turn2=even(two, -1j),
    )


def interval(yes):
    """Invert the two Bernstein tails, simultaneously for all fields and banks."""
    if type(yes) is not int or not 0 <= yes <= TRIALS:
        raise ValueError("Invalid binary count")
    q = yes/TRIALS
    t = log(2*len(QUESTIONS)*len(FIELDS)/.01)/TRIALS
    b = 2*t/3
    lo = (sqrt(t/2+max(0., q-b))-sqrt(t/2))**2
    hi = (sqrt(t/2+q+b)+sqrt(t/2))**2
    band = iv.mpf([lo, hi]) + iv.mpf([-EPS, EPS])
    return iv.mpf([max(0, band.a), min(1, band.b)])


def local(right, out):
    """Infer positive inverse curvature without any frequency or field input."""
    if out.a <= 0 or right.a <= .5 <= right.b:
        raise ValueError("Unresolved charge response")
    r = (right-iv.mpf(".5"))/out
    h = r**2*out
    if h.b >= .5:
        raise ValueError("Outside the short branch")
    sine = 2*iv.sqrt(h*(1-h))
    return dict(detuning_over_exchange=bounds(r), inertia=bounds(sine/out),
                rest1=bounds(sine**2/45), rest2=bounds(4*(1-2*h)**2*sine**2/45),
                turn_ratio=bounds((1-2*h-out)**2))


def terminal(rest1, turn1, turn2):
    """Independent scale using no charge counts. Both angles on (0, pi/2)."""
    if rest1.a <= 0 or 45*rest1.b >= 1 or turn1.a <= 0 or turn2.a <= 0:
        raise ValueError("Unresolved interference")
    sine = iv.sqrt(45*rest1)
    cosine = iv.sqrt(1-45*rest1)
    transfer = cosine-iv.sqrt(turn2/(4*turn1))
    if transfer.a <= 0:
        raise ValueError("Unresolved transfer")
    return dict(half_gap=bounds(iv.atan2(sine, cosine)), transfer=bounds(transfer),
                inertia=bounds(sine/transfer))


def decode(counts):
    if set(counts) != set(QUESTIONS):
        raise ValueError("Need all six questions")
    c = {k: interval(v) for k, v in counts.items()}
    prediction = local(c["right"], c["out"])
    inferred = terminal(c["rest1"], c["turn1"], c["turn2"])
    checks = dict(rest1=bounds(c["rest1"]), rest2=bounds(c["rest2"]),
                  turn_ratio=bounds(c["turn2"]/(4*c["turn1"])))
    for key, (x, y) in checks.items():
        low, high = prediction[key]
        if x > high or y < low:
            raise ValueError("Inconsistent terminal reading at "+key)
    return dict(charge=prediction, even=inferred, checks=checks)


def panel(links, f, rng):
    s, order, _, _ = neutral_clock.sectors(links, f)
    visits = neutral_clock.layers(s, order)
    start = source(s, order, f)
    probs = rates(visits, start)
    counts = {key: int(rng.binomial(TRIALS, round(probs[key], 12))) for key in QUESTIONS}
    # Keep the electric term, tree and labels. Halve only the exchange.
    flat = order.ravel()
    changed = [expm(-.5j*(s._generator(layer)+np.diag(s.electric))[np.ix_(flat, flat)])
               for layer in s.layers]
    # An unread sharp record of which way the lower went removes interference.
    copies = [rates(visits, np.eye(len(start))[j]) for j in np.flatnonzero(start)]
    marked = {key: sum(c[key] for c in copies)/2 for key in QUESTIONS}
    return dict(field=f, rates=probs, counts=counts, measured=decode(counts),
                half_exchange=rates(changed, start), marked=marked)


def read(mounted=False):
    links = waves.wiring(mounted)
    rng = np.random.default_rng(SEED)
    return dict(release=waves.step.s.RELEASE, manifest_sha256=waves.step.PIN,
                archive_sha256=waves.step.DIGEST, seed=waves.step.s.SEED, level=4,
                holders=list(waves.PATH), priorities=[links[e] for e in pairwise(waves.PATH)],
                source=list(waves.PATH[4:6]), counts_per_sweep=2,
                trials=TRIALS, sampling_seed=SEED, probability_allowance=EPS,
                panels=[panel(links, f, rng) for f in FIELDS], electron_rest_energy=None)


if __name__ == "__main__":
    cli(read, __file__)
