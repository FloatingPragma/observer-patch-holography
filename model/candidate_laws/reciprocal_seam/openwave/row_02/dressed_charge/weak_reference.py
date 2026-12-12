"""Weigh two identical angular tags drawn from one measured four-chamber reference."""

from collections import Counter
from functools import cache
from itertools import permutations
import json
from math import sqrt

import numpy as np

from . import weak_star as t

p, w, o = t.z.p, t.w, t.o
SITES = (o.A, o.B, o.H, t.Z)
DONORS = (o.C, 1553752691)
ORDER = tuple(permutations(range(4)))
TURN = np.array([0, 5, 6, 3, 2, 11, 8, 1, 9, 4, 7, 10])
SEED = 79044661258059
SHOTS = 2**59


def sign(order):
    return (-1)**sum(x > y for i, x in enumerate(order) for y in order[i+1:])


def reference(odd):
    """Average even orders and read the parity of one transposition."""
    state = np.array([sign(x) == 1 for x in ORDER], dtype=float)/12
    swapped = state[[ORDER.index((b, a, c, d)) for a, b, c, d in ORDER]]
    return (state+(-1 if odd else 1)*swapped)/2


def electric(sources, occupied):
    """Leaf-to-hub and external-to-leaf fluxes, in thirds."""
    if len(occupied) != sources or len(set(occupied)) != sources:
        raise ValueError("Check charge count")
    if not set(occupied) <= set(range(4)) or sources not in (0, 1, 2):
        raise ValueError("Check placement")
    links = set(p.passage.GATES+p.H_SUPPORT)
    if not {(o.A, 8, o.B, 10), (o.A, 0, o.H, 3), (o.A, 2, t.Z, 1),
            (o.B, 3, o.C, 0), (o.H, 1, DONORS[1], 2),
            (o.B, 1, 1553752666, 2), (o.H, 10, 1553752644, 8)} <= links:
        raise ValueError("Check booking")
    charges = Counter()
    fields = {}
    for i, leaf in enumerate(SITES[1:], 1):
        issued = i <= sources
        fields[leaf, o.A] = (3 if i < 3 else -3)+3*(issued-(i in occupied))
        if i < 3:
            fields[DONORS[i-1], leaf] = -3+3*issued
            fields[(1553752666, 1553752644)[i-1], leaf] = 9
    for (a, b), value in fields.items():
        charges[a] += value
        charges[b] -= value
    expected = {site: -3-3*(i in occupied) for i, site in enumerate(SITES)}
    expected.update({site: -3*int(i >= sources) for i, site in enumerate(DONORS)})
    expected.update({1553752666: 9, 1553752644: 9})
    if charges != expected:
        raise ValueError("Unbalanced electric return")
    return fields


def price(sources, occupied):
    return sum(x*x for x in electric(sources, occupied).values())/36


@cache
def slow():
    """Three mutually orthogonal slow modes at one contact."""
    u = p.reference(0)
    if not any(np.array_equal(a, TURN) for a in t.weak_turn.group()[0]):
        raise ValueError("Improper chamber rotation")
    v = u[TURN]-(u@u[TURN])*u
    v /= np.linalg.norm(v)
    # Twice the slow projector applied to port zero.
    adj = w.ob.marker.geometry()[0]
    a = np.eye(12)[0]-np.eye(12)[w.ob.chamber()[2][0]]
    axis = (a+adj@a/sqrt(5))/2
    return np.array([(u+v)/sqrt(2), (u-v)/sqrt(2), axis])


@cache
def tag():
    """One and the same outgoing angular direction at B and H."""
    x = w.select(w.source(0, p.reference(0)))[2][0]
    return x/np.linalg.norm(x)


@cache
def branch(turns):
    """A local success amplitude on each blank. Sum the two identical coin laws."""
    chart = np.arange(12)
    for _ in range(turns):
        chart = chart[np.argsort(TURN)]
    amplitude = [tag()@w.select(w.source(0, u[chart]))[2][0] for u in slow()]
    # The fourth incoming word contains D alone, hence cannot give ULL.
    return np.array([*amplitude, 0.])*sqrt(p.branch(-2, -3))/12


def launch(sources, turns=1, odd=True, copied=False):
    """Probability from the ordered blank, including both reference flags."""
    if sources not in (1, 2):
        raise ValueError("Unknown source")
    rows = (branch(0), branch(turns))[:sources]
    out = Counter()
    for perm, value in zip(ORDER, reference(odd), strict=True):
        for i, row in enumerate(rows, 1):
            value *= row[perm[i]]
        key = perm if copied else perm[:1]+perm[sources+1:]
        out[key] += value
    return float(sum(a*a for a in out.values()))


def clock(tau, n, gain=1):
    """Late versus early use of the same services, with both donors retained."""
    dwell = gain*tau
    # The supplied D and the returned U are uniform at all exposures.
    early = tag()@p.gates(dwell)[1]@tag()
    u = p.blank(p.reference(0))
    late = u@p.gates(dwell)[0]@u
    field = price(n, tuple(range(1, n+1)))-price(0, ())
    return (late*early.conjugate())**n*np.exp(1j*tau*field)


def clocks(rng):
    standard = [p.sample(rng, 1., np.exp(1j*tau), SHOTS) for tau in p.WAITS]
    rows = {}
    for n in (1, 2):
        for gain in (0, 1):
            probe = [p.sample(rng, launch(n), clock(tau, n, gain), SHOTS)
                     for tau in p.WAITS]
            rows[f"{n}-{gain}"] = dict(history=probe, price=p.price(probe, standard, SHOTS))
    for n in (1, 2):
        a, b = rows[f"{n}-1"]["price"]
        c, d = rows[f"{n}-0"]["price"]
        rows[f"{n}-1"]["corrected"] = [a-d, b-c]
    return dict(standard=standard, rows=rows)


def run():
    rng = np.random.default_rng(SEED)
    flags = rng.multinomial(2**30, [11/12, 1/24, 1/24])
    counts = {}
    for turns in range(3):
        for label, odd, copied in (("odd", True, False), ("even", False, False),
                                   ("marked", True, True)):
            rate = launch(2, turns, odd, copied)
            hits = int(rng.binomial(SHOTS, rate))
            counts[f"{turns}-{label}"] = [SHOTS-hits, hits]
    return dict(seed=SEED, trials=SHOTS, flags=flags.tolist(), launches=counts,
                clock=clocks(rng))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
