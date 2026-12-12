"""Two zero preparations on a single link, including the complementary product."""

from fractions import Fraction
from functools import cache
import json
from math import comb, sqrt

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from . import weak_electric as meter

z = meter.q.z
p = z.p
w = z.w
SEED = 79044661258027
TRIALS = 2**51
PAIRS = (("direct", "direct"), ("vector", "vector"), ("zero", "zero"),
         ("line", "zero"), ("zero", "line"), ("line", "vector"), ("line", "line"))


def support():
    """Each endpoint's two monitors have a reserve D and V, apart from the source."""
    p.check_opening()
    o = meter.crossing.o
    booking = p.passage.GATES+p.H_SUPPORT
    observers = ((p.A, 2, 1553752996, 1), (p.A, 8, o.B, 10), *p.H_SUPPORT)
    if not set(observers) <= set(booking):
        raise ValueError("Monitor booking")
    # At each end the first monitor sends six thirds and the second sends twelve.
    # The second receives six from an external colour store.
    sites, edges, *_ = o.layout()
    for x, y in ((o.C, o.B), (1553752968, 1553752644)):
        if tuple(sorted((sites.index(x), sites.index(y)))) not in edges:
            raise ValueError("Missing colour supply")
    for colours, doubles, target in ((9, 1, 6), (6, 0, 6), (0, 6, -18)):
        if colours+doubles > 12 or sum(meter.CHARGE_THIRDS[i] for i in
                                      [1, 2, 3]*(colours//3)+[6]*doubles) != target:
            raise ValueError("Unbalanced stock")
    return observers


def bias():
    """A closed circulation avoids the first voltage reference at each chamber."""
    o = meter.crossing.o
    path = (p.A, p.H, 1553752644, 1553752968, 1553753016,
            1553752996, o.Y, o.X, o.C, o.B, p.A)
    sites, edges, *_ = o.layout()
    incidence = {x: 0 for x in sites}
    for x, y in zip(path, path[1:]):
        if tuple(sorted((sites.index(x), sites.index(y)))) not in edges:
            raise ValueError("Missing circulation contact")
        incidence[x] += 1
        incidence[y] -= 1
    if any(incidence.values()):
        raise ValueError("Unbalanced circulation")
    return Fraction(3, 2)


def singlet(rng, copied):
    """Retain the two final orders coherently, with a record of each earlier order."""
    f = bias()
    events = z.repair_terms(0, 6, f)
    charges = (f, f-3)
    weights = np.zeros(2)
    for coin in (0, 1):
        col = np.zeros(2)
        for t in events:
            if t.collar == (coin, -2):
                k = charges.index(t.flux)
                if (t.left, t.right) != ((4, 5), (5, 4))[k]:
                    raise ValueError("Wrong orientation")
                col[k] = t.amplitude
        # The two complementary arms enter with the same product phase.
        for j, sign in enumerate((1, -1)):
            weights[j] += (col@col if copied else (col[0]+sign*col[1])**2)/2
    if weights.sum() != 1:
        raise ValueError("Incomplete final order")
    count = int(rng.binomial(TRIALS, 2*yield_pair("line", "line")))
    plus = int(rng.binomial(count, weights[0]))
    return dict(counts=[TRIALS-count, plus, count-plus],
                minus=(count-plus)/count, radius=sqrt(p.TAIL/count)+1.e-9)


def services(initial=0):
    """Conditional on both material assignments, retain both coin values."""
    flux, prob = initial, 1.
    for a, b, x, y, change in [(6, 0, 5, 4, 0), (0, 6, 4, 5, 0), (0, 6, 5, 4, -3)]:
        events = z.repair_terms(a, b, flux)
        accepted = [t for t in events if t.left == x and t.right == y and t.flux == flux+change]
        if {t.collar for t in accepted} != {(i, (a-b)//3) for i in (0, 1)}:
            raise ValueError("Check both collar copies")
        prob *= sum(float(e.amplitude)**2 for e in accepted)
        flux += change
    return prob, float((flux**2-initial**2)/36)


@cache
def arm(name):
    """Amplitude on one end in minority-first order, suppressing uniform spectators."""
    if name == "direct":
        out = w.chamber()[2]@w.select(z.three_sharp())[2][0]/sqrt(66)
        prob = comb(9, 5)/comb(12, 6)
    elif name == "zero":
        # D,V,V at A or V,D,D at H. No intermediate angular comparison.
        v = z.three_sharp()
        out = np.full_like(v, v.mean())
        prob = comb(9, 5)/comb(12, 6)
    else:
        r, keep = z.intermediate()
        prob = comb(10, 5)/comb(12, 6)*keep
        v = p.issued(0, r)
        if name == "line":
            out = w.chamber()[2]@w.select(v)[2][0]/sqrt(66)
        elif name == "vector":
            u = -r.reshape(12, 11).sum(axis=1)*sqrt(24)/12
            dest = np.array([2*u[i]-u[j]-u[k] for i, j, k in w.WORDS])/sqrt(360)
            out = (dest@v)*dest
        else:
            raise ValueError("Unknown selection")
    return float(prob*(out@out)), out/np.linalg.norm(out)


@cache
def generator():
    index = {x: i for i, x in enumerate(w.WORDS)}
    eye = np.eye(len(w.WORDS))
    mat = np.zeros_like(eye)
    for i, j in w.ob.marker.frame_turns.CELL_SEAMS:
        perm = np.arange(12)
        perm[i], perm[j] = j, i
        swap = [index[a, *sorted((b, c))] for a, b, c in perm[np.array(w.WORDS)]]
        mat += (eye-eye[swap])/2
    return csr_matrix(mat)


def yield_pair(a, b):
    return services()[0]*arm(a)[0]*arm(b)[0]


@cache
def overlap(label, t):
    v = arm(label)[1]
    return np.vdot(expm_multiply((-1j*t)*generator(), v), v)


def record(rng, a, b, clocks, gains=(1., 1.), marked=False, initial=0):
    prob = yield_pair(a, b)
    history = []
    for t in p.WAITS:
        response = overlap(a, gains[0]*t)*overlap(b, gains[1]*t)
        phase = np.exp(1j*services(initial)[1]*t)
        history.append(p.sample(rng, prob, 0j if marked else phase*response, TRIALS))
    return dict(success=prob, counts=history, cost=None if marked else p.price(history, clocks, TRIALS))


@cache
def terminal(label, complement):
    words = meter.k.angular.inventory()
    if complement:
        words = 3-words
    column = np.repeat(arm(label)[1], 126)/sqrt(126)
    return meter.marginal(words, column)


def run():
    support()
    rng = np.random.default_rng(SEED)
    clocks = [p.sample(rng, 1., np.exp(1j*t), TRIALS) for t in p.WAITS]
    data = {"field": record(rng, "line", "line", clocks, (0., 0.)),
            "half": record(rng, "line", "line", clocks, (.5, .5)),
            "biased": record(rng, "line", "line", clocks, initial=bias()),
            "park_A": record(rng, "line", "zero", clocks, (0., 1.)),
            "marked": record(rng, "line", "line", clocks, marked=True)}
    for a, b in PAIRS:
        result = record(rng, a, b, clocks)
        result["arms"] = [meter.sample(rng, terminal(k, i), result["success"])
                          for i, k in enumerate((a, b))]
        result["sum"] = list(map(sum, zip(*(r["price"] for r in result["arms"]), strict=True)))
        data[a+"_"+b] = result
    for name, value in data.items():
        if name not in ("field", "marked", "biased"):
            value["net"] = p.difference(value["cost"], data["field"]["cost"])
    return dict(seed=SEED, trials=TRIALS, electric_trials=meter.q.TRIALS,
                clocks=clocks, data=data, coherent=singlet(rng, False), copied=singlet(rng, True))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
