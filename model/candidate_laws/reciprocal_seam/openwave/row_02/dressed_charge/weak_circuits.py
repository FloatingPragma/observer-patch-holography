"""Finite recoil compensation by paired, parked charge circuits."""

from functools import lru_cache
from hashlib import sha256
from math import asin, atan2, gcd, lcm, log, sqrt
import json

import numpy as np
import sympy as sp
from sympy.matrices.normalforms import smith_normal_decomp

from ..enclosure.transport.transfer.opening import measure as opened

INPUT = opened.OUT
SITES = opened.t.SITES
DIGITS = 18


@lru_cache(maxsize=1)
def source():
    data = json.loads(INPUT.read_bytes())
    if data["manifest_sha256"] != opened.t.native.MANIFEST or data["transfer"] != SITES[:3:2]:
        raise ValueError("Wrong run or transfer")
    return data["source"]


def chart(mask):
    return opened.chart(source(), mask)


def reduce_terms(coeffs, m):
    # coeffs[0] is the central kick. coeffs[j] multiplies R^j+R^(-j).
    # Each column has its own denominator in R+R^-1 = m/18.
    periods = [18//gcd(18, *map(int, m[:, i])) for i in range(m.cols)]
    for j in range(len(coeffs)-1, 0, -1):
        carry = coeffs[j].copy()
        for i, d in enumerate(periods):
            carry[i, :] = carry[i, :].applyfunc(lambda x: d*((x+d//2)//d))
        coeffs[j] -= carry
        coeffs[j-1] += m*carry/18
        if j >= 2:
            coeffs[j-2] -= (2 if j == 2 else 1)*carry
    return coeffs


def third(m):
    """Integer matrices for a single division by three on this aperture."""
    n = m.rows
    eye = sp.eye(n)
    blocks = [324*eye, 18*m, m*m-648*eye]
    for width in (2, 3):
        mat = sp.Matrix.hstack(*blocks[:width])
        d, u, v = smith_normal_decomp(mat, domain=sp.ZZ)
        target = d[:, :n].inv()*u*108
        if all(z.q == 1 for z in target):
            solution = v[:, :n]*target
            parts = reduce_terms([solution[i:i+n, :] for i in range(0, width*n, n)], m)
            if mat*sp.Matrix.vstack(*parts) != 108*eye:
                raise ArithmeticError("Integer division certificate failed")
            return parts
    raise ArithmeticError("No short division certificate")


def synthesize(c, a, w, digits=DIGITS):
    gram = c.T*c
    m = 36*sp.eye(c.cols)-2*a.inv()*gram
    x = gram.inv()*c.T*w
    if all(t.q == 1 for t in x):
        return [-x], sp.zeros(c.cols, 1)
    stencil = third(m)
    numerator = (-3**digits*x).applyfunc(lambda q: sp.floor(q+sp.Rational(1, 2)))
    coeffs = [numerator]
    for _ in range(digits):
        # Apply the stencil inside each power of the record step.
        out = [sp.zeros(c.cols, 1) for _ in range(len(coeffs)+len(stencil)-1)]
        for i, value in enumerate(coeffs):
            for j, matrix in enumerate(stencil):
                y = matrix*value
                out[i+j] += y
                if i and j:
                    out[abs(i-j)] += (2 if i == j else 1)*y
        coeffs = reduce_terms(out, m)
    error = x+numerator/3**digits
    return coeffs, error


def circuit(rim, seat):
    """Borrow one colour. Restore every stock before any clock advances."""
    ring = SITES[:6]

    def transpose(path):
        road = list(zip(path[:-1], path[1:], strict=True))
        return road+road[-2::-1]

    # The first edge of this cyclic ordering belongs to the central ring.
    a, b = rim[0], rim[1]
    setup = transpose([SITES[6]]+ring[:ring.index(b)+1])
    if a == seat:
        # Send the lower temporarily to a third site on the ring.
        i, j = ring.index(a), ring.index(b)
        setup.append((a, ring[(2*i-j) % 6]))
    # Empty a and colour b, so the first swap writes +1. Then swap the
    # endpoints back by the long way, restoring all intermediate labels.
    return setup+[(a, b)]+transpose(rim[1:]+[a])+setup[::-1]


def rims(mask):
    return [SITES[:6]]+[r[-2:]+r[:-2] for i, r in enumerate(source()["rims"]) if mask >> i & 1]


def stocks(links, seat):
    labels = {site: 0 for edge in links for site in edge}
    for i in [0, 2, 4]:
        labels[SITES[6+i]] = 1
    labels[seat] = 5
    return labels


def swaps(links, labels, road):
    delta = [0]*len(links)
    writes = []
    for i, j in road:
        term = opened.t.swap_term(labels[i], labels[j])
        other = opened.t.swap_term(labels[j], labels[i])
        if (other.left, other.right, other.flux) != (term.right, term.left, -term.flux):
            raise ValueError("Reciprocal write disagreement")
        labels[i], labels[j] = term.left, term.right
        index = links.index((min(i, j), max(i, j)))
        write = term.flux if i < j else -term.flux
        delta[index] += write
        writes.append((index, write))
    return sp.Matrix(delta), writes


def book(mask, links, c):
    route = [(SITES[0], SITES[1]), (SITES[1], SITES[2])]
    labels = stocks(links, SITES[0])
    w, delivery = swaps(links, labels, route)
    if labels != stocks(links, SITES[2]):
        raise ValueError("Receiver did not take the single")
    steps = {'delivery': delivery}
    for seat in (SITES[0], SITES[2]):
        labels = stocks(links, seat)
        for j, rim in enumerate(rims(mask)):
            road = circuit(rim, seat)
            for sign in (-1, 1):
                change, steps[seat, j, sign] = swaps(links, labels, road[::sign])
                if change != sign*c[:, j] or labels != stocks(links, seat):
                    raise ValueError("Circuit changed a stock or wrote the wrong flux")
    return w, steps


def initial(links, c):
    # One unit out of each positive leaf towards observer zero on the ring.
    field = sp.zeros(len(links), 1)
    for i in (0, 2, 4):
        path = [SITES[6+i]]+SITES[i::-1]
        for u, v in zip(path[:-1], path[1:], strict=True):
            field += opened.kick(links, u, v)/3
    return field-c*(c.T*c).inv()*c.T*field


def replay(c, a, g, w, coeffs, steps, h=sp.Rational(1, 3)):
    """Run the actual forward waits and record the cost of every parked prefix."""
    gram_inverse = (c.T*c).inv()
    x = gram_inverse*c.T*w
    end = g+w-c*x
    v0, v1 = g.dot(g)/36, end.dot(end)/36
    e, b = g, sp.zeros(c.cols, 1)
    ai = a.inv()
    count = 0
    peak = energy = v0
    for i in range(1-len(coeffs), len(coeffs)):
        writes = steps["delivery"].copy() if i == 0 else []
        step = coeffs[abs(i)]
        seat = SITES[0 if i < 0 else 2]
        for j, k in enumerate(map(int, step)):
            if k:
                writes.extend(steps[seat, j, 1 if k > 0 else -1]*abs(k))
        count += len(writes)
        # 36 times the change under an individual link write d is
        # d(2E - h C B) + d^2. Work in a common integer denominator.
        linear = 2*e-h*c*b
        den = lcm(*(int(q.q) for q in linear))
        linear = [int(q*den) for q in linear]
        delta = high = 0
        for edge, d in writes:
            delta += d*(linear[edge]+d*den)
            linear[edge] += 2*d*den
            high = max(high, delta)
        peak = max(peak, energy+sp.Rational(high, 36*den))
        e = e+c*step
        if i == 0:
            e += w
        curl = c.T*e
        after = (e.dot(e)+b.dot(a*b)-h*b.dot(curl))/36
        if after != energy+sp.Rational(delta, 36*den):
            raise ArithmeticError("Individual exchange work failed to close")
        energy = after
        if i < len(coeffs)-1:
            b = b-h*ai*curl
            e = e+h*c*b
    return dict(residual=energy-v1, work=v1-v0, peak=peak, swaps=count,
                q=gram_inverse*c.T*(e-end), b=b)


SEED = 79044661258203
N = 2**36
WAITS = (9, 27)


def mean(c, a, miss, work, n, magnetic=None, h=1/3):
    # Early transfer held n counts against n counts at the sender then
    # the identical transfer. Both histories include the same drive phase.
    scale = np.sqrt(np.array(a.diagonal(), float).ravel())
    modes = np.array(c, float)/scale
    lam, u = np.linalg.eigh(modes.T@modes)
    turn = np.arccos(1-h*h*lam/2)
    freq = np.sqrt(lam*(1-h*h*lam/4))
    q = u.T@(scale*np.array(miss, float).ravel())
    b = 0 if magnetic is None else u.T@(scale*np.array(magnetic, float).ravel())
    occupation = (lam*q*q+b*b-h*lam*q*b)/(36*freq)
    return np.exp(-1j*n*h*float(work) + occupation@(np.exp(-1j*n*turn)-1))


def count(rng, fringe):
    return [int(rng.binomial(N, np.clip((1+s)/2, 0., 1.)))
            for s in (fringe.real, -fringe.imag)]


def interval(plus, n):
    if len(plus) != 2 or any(type(p) is not int or not 0 <= p <= N for p in plus):
        raise ValueError("Invalid pointer counts")
    x, y = [2*p/N-1 for p in plus]
    disk = sqrt(2)*sqrt(2*log(1024/.01)/N)
    length = sqrt(x*x+y*y)
    if length <= disk:
        raise ValueError("No resolved fringe")
    radius = asin(disk/length)+1e-12
    centre = atan2(y, x)
    if abs(centre)+radius >= np.pi:
        raise ValueError("Ambiguous clock turn")
    return [3*(centre-radius)/n, 3*(centre+radius)/n]


def trial(mask):
    links, c, a = chart(mask)
    w, steps = book(mask, links, c)
    g = initial(links, c)
    coeffs, miss = synthesize(c, a, w)
    result = replay(c, a, g, w, coeffs, steps)
    changed = replay(c, a, g, w, coeffs, steps, sp.Rational(1, 4))
    # Check the ground-state residual and branch bounds before reading.
    gram = c.T*c
    for matrix in (gram-2*a, 9*a-gram):
        if any(matrix[:i, :i].det() <= 0 for i in range(1, c.cols+1)):
            raise ArithmeticError("Unresolved field frequencies")
    if result["residual"] != miss.dot(gram*miss)/36:
        raise ArithmeticError("Endpoint failed the paired circuit prediction")
    if result["residual"] >= sp.Rational(1, 10**17) or abs(result["work"]) >= sp.Rational(1, 4):
        raise ArithmeticError("Insufficient control of the clock bias")
    rng = np.random.default_rng(SEED+mask)
    counts = [count(rng, mean(c, a, miss, result["work"], n)) for n in WAITS]
    altered = [mean(c, a, changed["q"], result["work"], n, changed["b"], h=.25)
               for n in WAITS]
    control = [count(rng, fringe) for fringe in altered]
    return dict(mask=mask, waits=2*len(coeffs)-2, swaps=result["swaps"],
                peak=str(result["peak"]), work=str(result["work"]),
                residual=str(result["residual"]), changed=str(changed["residual"]),
                counts=counts, control=control)


def run():
    return dict(manifest=opened.t.native.MANIFEST, input=sha256(INPUT.read_bytes()).hexdigest(),
                seed=SEED, trials=N, rows=[trial(m) for m in range(64)])


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
