"""Measure an exchange comparison at B from four terminal charge counts."""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
import json
from itertools import product
from math import factorial, isqrt, log, sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from . import passive_light as p

A, B, C = p.light.A, p.light.B, p.light.C
H, X, Y = 1553752688, 1553752998, 1553752999
V, U, L, D = 0, 4, 5, 6
SCALE = 504
TIME = F(1, 16)
SHOTS = 2**38


@cache
def layout():
    p.source()
    receipt = json.loads((p.light.HERE / "light.json").read_bytes())["aperture"]
    sites = tuple(sorted(map(int, receipt["charges"])))
    edges = tuple(sorted({tuple(sorted((sites.index(x), sites.index(y))))
                          for face in receipt["faces"]
                          for x, y in zip(face, face[1:]+face[:1], strict=True)}))
    fields, _ = p.light.geometry(receipt)
    start = tuple(F(z)*28 for z in fields[A])
    if any(v.denominator != 1 for v in start):
        raise ValueError("Check the denominator of the new field")
    return sites, edges, tuple(map(int, start)), tuple(receipt["charges"][str(x)] for x in sites)


def move(state, edge):
    word, writes = state
    x, y = layout()[1][edge]
    step = swap_term(word[x], word[y], writes[edge])
    u, f = list(word), list(writes)
    u[x], u[y], f[edge] = step.left, step.right, step.flux
    return tuple(u), tuple(f)


def route(state, *path):
    sites, edges, _, _ = layout()
    for x, y in zip(path, path[1:]):
        state = move(state, edges.index(tuple(sorted((sites.index(x), sites.index(y))))))
    return state


def prepare(q, h, c, parity=0, varied=False, parked=False):
    """Unnormalised integer columns. Parked returns the reference to Y."""
    if q not in (L, D) or h not in (V, U) or c not in (L, D):
        raise ValueError("Unknown preparation")
    sites, edges, _, charges = layout()
    w = [{1: 3, 0: V, -3: L}[z] for z in charges]
    w[sites.index(A)], w[sites.index(H)], w[sites.index(Y)] = q, h, c
    if varied:
        for i, j in enumerate(k for k, z in enumerate(charges) if z == 1):
            w[j] = 1+i % 3
    if tuple(CHARGE_THIRDS[s] for s in w) != charges:
        raise ValueError("Wrong charge refinement")
    state = tuple(w), (0,)*len(edges)
    state = route(route(state, Y, X, C), Y, X)
    a = {state: 1}
    if parity:
        if parity not in (-1, 1) or {q, c} != {L, D}:
            raise ValueError("Parity needs distinct negative stocks")
        a[route(route(state, A, B, C), A, B)] = parity
    if parked:
        a = {route(route(k, Y, X, C), Y, X): v for k, v in a.items()}
    return a, {route(k, A, B): v for k, v in a.items()}


def step(vector, gain):
    """504 times the generator, removing the opening gradient price and 13g/2."""
    _, edges, base, _ = layout()
    half = int(gain*SCALE/2)
    if gain not in (1, F(1, 2)):
        raise ValueError("Unregistered contact")
    out = defaultdict(int)
    for (w, f), amp in vector.items():
        diag = sum(t*(v+14*t) for t, v in zip(f, base, strict=True)) - 13*half
        for i, (x, y) in enumerate(edges):
            if w[x] != w[y]:
                diag += half
                out[move((w, f), i)] -= amp*half
        out[w, f] += amp*diag
    return {k: a for k, a in out.items() if a}


def inner(left, right, negative=False):
    receiver = layout()[0].index(B)
    return sum(a*right.get(k, 0) for k, a in left.items()
               if not negative or CHARGE_THIRDS[k[0][receiver]] == -3)


def powers(state, gain):
    columns = [state]
    for _ in range(5):
        columns.append(step(columns[-1], gain))
    return columns


def root_up(x):
    unit = 10**12
    return F(isqrt(int(x*unit**2))+1, unit)


def rates(a, b, t=TIME):
    """Projected fourth-order Taylor amplitudes at B. Enclose each exact probability."""
    size = inner(a[0], a[0])
    error = sum(root_up(F(inner(v[5], v[5]), size)) for v in (a, b))
    error *= (t/SCALE)**5 / factorial(5)
    phases = (1, -1, 1j, -1j)
    bins = {z: F(0) for z in phases}
    # Gaussian unit factors are exact. All coefficients are rational.
    for i in range(5):
        for j in range(5):
            factor = (t/SCALE)**(i+j)/(2*size*factorial(i)*factorial(j))
            common = inner(a[i], a[j], True) + inner(b[i], b[j], True)
            cross = 2*inner(a[i], b[j], True)
            phase = 1j**(i-j)
            for z in phases:
                bins[z] += factor*(int(phase.real)*common+int((phase*z).real)*cross)
    if not all(0 <= v <= 1 for v in bins.values()):
        raise ArithmeticError("Shorten the exposure")
    return bins, error*(2+error)


def derivatives(a, b):
    """Difference 0 minus pi at order two, +pi/2 minus -pi/2 at order one."""
    n = inner(a[0], a[0])
    odd = -2*inner(a[1], b[0], True)
    even = 4*inner(a[1], b[1], True)-2*inner(a[2], b[0], True)
    return F(even, n*SCALE**2), F(odd, n*SCALE)


def trial(q, h, c, parity=0, gain=1, varied=False, parked=False):
    a, b = [powers(w, gain) for w in prepare(q, h, c, parity, varied, parked)]
    even, odd = derivatives(a, b)
    bins, err = rates(a, b)
    field = F(3, 28)
    visibility = parity or int(c == q)
    response = 1 if parked else -visibility
    diff = field + gain*F(response-int(h == V), 2)
    if (even, odd) != (-gain*diff, gain):
        raise ArithmeticError("Observer response disagrees with the contact count")
    return bins, err, even, odd


def survey():
    """Finite simulated banks and common allowances within each gain."""
    rng = np.random.default_rng(20261212)
    rows = {}
    bias = {}
    for gain in (1, F(1, 2)):
        even_bias = odd_bias = 0
        for h, parked in product((U, V), (True, False)):
            for q, c, r in ((L, L, 0), (D, D, 0), (L, D, 0), (D, L, 0),
                            (L, D, 1), (L, D, -1)):
                bins, err, even, odd = trial(q, h, c, r, gain, parked=parked)
                est = 2*(bins[1]-bins[-1])/TIME**2
                vel = (bins[1j]-bins[-1j])/TIME
                # Allow both sampler approximation and finite-time bias.
                even_bias = max(even_bias, abs(est-even)+8*err/TIME**2)
                odd_bias = max(odd_bias, abs(vel-odd)+4*err/TIME)
                counts = [int(rng.binomial(SHOTS, float(bins[z]))) for z in (1, -1, 1j, -1j)]
                rows[gain, h, q, c, r, parked] = dict(
                    counts=counts, even=float(2*(counts[0]-counts[1])/SHOTS/TIME**2),
                    odd=float((counts[2]-counts[3])/SHOTS/TIME))
        bias[gain] = (even_bias, odd_bias)
    eps = sqrt(log(8*len(rows)/.01)/(2*SHOTS)) + 2**-52
    for (g, h, q, c, r, parked), row in rows.items():
        e = float(bias[g][0]+4*eps/TIME**2)
        j = float(bias[g][1]+2*eps/TIME)
        row.update(even_error=e, odd_error=j)
        v = row["odd"]
        row["inertia"] = (2/(v+j), 2/(v-j))
        if not parked:
            delta = row["even"]-rows[g, h, q, c, r, True]["even"]
            ends = [2*(delta+b)/(v+d)**2-1 for b in (-2*e, 2*e) for d in (-j, j)]
            row["visibility"] = (min(ends), max(ends))
    return rows


if __name__ == "__main__":
    print(json.dumps({str(k): v for k, v in survey().items()}, indent=2))
