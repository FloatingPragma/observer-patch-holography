"""What reaches the far chamber when the net negative colour line hops?"""

from itertools import combinations, product
import json
from math import acos, cos, log, sin, sqrt

import numpy as np
import sympy as sp

from ....electric import swap_term
from . import weak_rail as rail, weak_zero as z

c = rail.c
A, B = 8, 10
SEED = 79044661258247
TRIALS = 2**50
LOG = log(2048/.01)
# Two physical reflections of A's fivefold star. The second sign is reversed.
REFLECTIONS = ((2, 3, 0, 1, 5, 4, 7, 6, 8, 9, 10, 11),
               (10, 6, 5, 9, 4, 2, 1, 7, 8, 3, 0, 11))


def source():
    gates = z.p.passage.GATES
    if ((1553752664, A, 1553752667, B) not in gates
            or (1553752667, 3, 1553752665, 0) not in gates):
        raise ValueError("Check both bridge and upper parking")
    q = c.relay.q
    links = q.cut.chart()[0]
    park = tuple(links.index(tuple(e)) for e in json.loads(c.relay.OUT.read_bytes())["park"])
    base = q.sharp(json.loads(q.OUT.read_bytes())["owners"])
    for name in ("00", "11"):
        rail.routes(name)
        prepared, _ = q.prepare(base, links, *map(int, name))
        _, end, _ = q.cut.source.stroke(prepared, links, park)
        if (end[664], end[667], end[665]) != (5, 4, 0):
            raise ValueError("The blank is occupied")
        move = swap_term(end[667], end[665])
        if (move.left, move.right, move.flux) != (0, 4, 0):
            raise ArithmeticError("Upper parking wrote charge")
    return c.delivery()


def blank():
    adj = c.angular.w.ob.marker.geometry()[0]
    _, w = np.linalg.eigh(adj)
    return np.stack([np.linalg.det(w[:, [i, j, 11]][c.TRIPLES])
                     for i, j in combinations(range(8, 11), 2)], axis=1)


def insertion(i):
    """Three neutral ground columns into the four-dimensional second line."""
    return c.line_basis(1).T@c.injection(i)


def overlap():
    """Traces of P0 P8 and its square by the proper four-type character."""
    def turn(i):
        adj = c.angular.w.ob.marker.geometry()[0]
        j = np.flatnonzero(adj[i])[0]
        p = next(p for p in c.angular.actions()[0] if p[i] == i and adj[j, p[j]])
        powers = [np.arange(12)]
        for _ in range(4):
            powers.append(p[powers[-1]])
        return powers

    x, y = turn(0), turn(A)
    a, b = sp.sqrt(5)-1, -sp.sqrt(5)-1
    w = (4, a, b, b, a)
    pairs = [(r[s], w[i]*w[j]) for i, r in enumerate(x) for j, s in enumerate(y)]
    chi = c.angular.w.ob.character
    t = sum(chi(p)*v for p, v in pairs)/100
    u = sum(chi(p[q])*v*z0 for p, v in pairs for q, z0 in pairs)/10000
    return sp.expand(t), sp.expand(u)


def reflection(row):
    """Neutral orbital measurement on A, with D still uniform."""
    dest, sign = c.action(np.array(row))
    b = blank()
    return b.T@(sign[::9, None]*b[dest[::9]//9])


def theory():
    available, m, _ = rail.channel()
    left, right = insertion(A), insertion(B)
    y = left.T@m
    rho = right@right.T/np.sum(right**2)
    beta = float(np.trace(right.T@right)/2)
    p = float(np.sum(m*m)/2)
    h = float(np.sum(y*y)*beta/(3*p))
    line = c.line_basis(1)
    weights = np.sum((line@m)**2, axis=1)/(2*p)
    lower = float(weights@(c.WORDS[:, 3] == A))
    double = float(weights@((c.WORDS != A).all(axis=1))/8)
    arrived = float((line[c.WORDS[:, 3] == B]@rho*line[c.WORDS[:, 3] == B]).sum())
    return available, p, beta, h, lower, double, arrived, y, rho


def spin_law(y, rho, marked):
    """Reference at R, neutral orbital signs at A, charged spin signs at B."""
    ops = reflection(REFLECTIONS[0]), -reflection(REFLECTIONS[1])
    out = np.empty((2,)*6)
    for i, j, k, a, b, d in np.ndindex(out.shape):
        axis = rail.AXES[i]
        if marked:
            axis = np.diag(np.diag(axis))
        ref = (np.eye(2)+(-1)**a*axis)/2
        near = (np.eye(3)+(-1)**b*ops[j])/2
        far = (np.eye(4)+(-1)**d*rail.spin()[k])/2
        ra = np.trace(ref@y.T@near@y).real/np.sum(y*y)
        out[i, j, k, a, b, d] = ra*np.trace(far@rho).real/8
    if abs(out.sum()-1) > 1e-12 or out.min() < -1e-12:
        raise ArithmeticError("Incomplete spin signs")
    return np.maximum(out, 0.)


def score(counts, side):
    z0 = np.asarray(counts).sum(axis=(2, 5) if side == "A" else (1, 4))
    n = z0.sum(axis=(2, 3))
    means = 2*np.trace(z0, axis1=2, axis2=3)/n-1
    value = means.sum()-2*means[1, 1]
    error = np.sqrt(2*LOG/n).sum()+1e-10
    return [float(value-error), float(value+error)]


def interval(k, n):
    """Two binomial Chernoff tails, including a small numerical allowance."""
    return (max(0., (k-sqrt(2*k*LOG))/n-1e-12),
            min(1., (k+LOG+sqrt(LOG**2+2*k*LOG))/n+1e-12))


def impulses(rng, g, p, h, lower, arrived, marked):
    # One arm holds. The other swaps fully, then accepts exactly the L line.
    # The common yes flag does not distinguish the arms.
    d = h/(1+h)
    s = sin(g/2)**2
    base = (1-d)*s*lower+d*(1-s*arrived)
    records = []
    for value in (d, base-d*sin(g)*(not marked), base+d*sin(g)*(not marked)):
        n = int(rng.binomial(TRIALS, p*(1+h)/2))
        k = int(rng.binomial(n, value))
        records.append([TRIALS-n, n-k, k])
    return records


def coupling(clock, records):
    """Unfiltered final L counts and the independent one-exposure neutral clock."""
    a, b = interval(clock, TRIALS)
    gains = [acos(1-2*v) for v in (a, b)]
    (lo, hi), minus, plus = [interval(k, k+j) for _, j, k in records]
    if not (0 < lo < hi < .5 and 0 < gains[0] < gains[1] < np.pi/2):
        raise ValueError("Unresolved clock or arm")
    values = [(u-v)/(2*sqrt(d*(1-d))*sin(g)) for u, v, d, g in
              product(plus, minus, (lo, hi), gains)]
    return dict(gain=gains, amplitude=[min(values), max(values)])


def replay(bank):
    """Keep the spin, isolated contact frequency and phase readings distinct."""
    counts = bank["bridge"]
    _, misses, hits = bank["reversal"]
    s = interval(bank["clock"], TRIALS)
    l = interval(counts[2], sum(counts[2:]))
    d = interval(counts[3], counts[2]+counts[3])
    return dict(near=score(bank["spin"], "A"), far=score(bank["spin"], "B"),
                direct=[sqrt(l[0]/s[1]), sqrt(l[1]/s[0])],
                double_ratio=[v/(1-v) for v in d],
                reverse=[sqrt(v) for v in interval(hits, misses+hits)],
                **coupling(bank["clock"], bank["phase"]))


def bank(rng, g, marked):
    available, p, beta, h, lower, double, arrived, y, rho = theory()
    s = sin(g/2)**2
    clock = int(rng.binomial(TRIALS, s))
    intended = p*s*h
    fake = 7*intended/512
    # Positive three-third writes, with and without the paired energy flags.
    l = p*s*lower*2/3
    d = p*s*double*2/3
    freq = rng.multinomial(TRIALS, [1-available, available-p, intended, fake,
                                   l-intended, d-fake, p-l-d]).tolist()
    spin = rng.multinomial(freq[2], spin_law(y, rho, marked).ravel()).reshape((2,)*6)
    phase = impulses(rng, g, p, h, lower, arrived, marked)
    # Independent first flags for a reversed full exchange before reading spin.
    n = int(rng.binomial(TRIALS, intended))
    returned = int(rng.binomial(n, beta**2))
    data = dict(gain=g, copied_rail_for_spin=marked, copied_arm_for_phase=marked,
                clock=clock, bridge=freq, spin=spin.tolist(),
                reversal=[TRIALS-n, n-returned, returned], phase=phase)
    return dict(**data, measured=replay(data))


def run():
    rng = np.random.default_rng(SEED)
    _, p, beta, h, *_ = theory()
    return dict(source=source(), seed=SEED, trials=TRIALS, line=p, beta=beta,
                projected_amplitude=sqrt(h), traces=list(map(str, overlap())),
                banks=[bank(rng, g, marked) for g, marked in ((1., False), (.5, False),
                                                               (1., True))])


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
