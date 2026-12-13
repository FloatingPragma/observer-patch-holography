"""Recover a collision from sharp separation probes on the measured 66-site tree."""

from functools import cache
import json
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from . import native_arm as source

N = 66
L, U = np.where(~np.eye(N, dtype=bool))
INDEX = np.full((N, N), -1)
INDEX[L, U] = np.arange(len(L))
RANGE = 20
SKIRT = 10
SEPS = np.array([d for d in range(-RANGE-SKIRT, RANGE+SKIRT+1) if d])
ROW = np.array([INDEX[i, i+d] for d in SEPS if abs(d) <= RANGE for i in (32, 33)])
SHOTS = 2**44
ANGLES = (1/18, 1/4, 1/2, 1.)


def two_stock():
    """Recover the charged and neutral partners on adjacent seats."""
    path, _ = source.source()
    edges, _, start, _, _ = source.plan(False, True)
    source.sharp(False, True, target=1)
    prepared = source.launches(False, True)[1]
    word, field = prepared.labels.copy(), prepared.flux.copy()
    if word[2682] != source.U or word[path[0]] or word[path[1]] != source.L:
        raise ValueError("Both partners must be available")
    term = source.swap_term(word[path[0]], word[2682], field[path[0], 2682])
    word[path[0]], word[2682], field[path[0], 2682] = term.left, term.right, term.flux
    if (word[path[0]] != source.U or word[2682] or field != source.cuts(edges, start, word)
            or any(word[i] for i in path[2:])):
        raise ValueError("Extra stock or unpaid field")
    return path, edges, start, word, field


@cache
def generator(contact=1.):
    """Sum actual exchanges over the joint words. Subtract the static first-seat cost."""
    path, edges, start, word, field = two_stock()
    costs = source.squares(False, True)
    if sum(f*f for f in field.values()) != costs[1]:
        raise ArithmeticError("The neutral return moved charge")
    # On a tree the field depends only on the lower seat. Check all possible cuts.
    cuts = []
    for site, total in zip(path, costs, strict=True):
        trial = dict(word)
        trial[path[0]] = trial[path[1]] = 0
        trial[site] = source.L
        flux = source.cuts(edges, start, trial)
        if sum(x*x for x in flux.values()) != total:
            raise ArithmeticError("Unpaid motion")
        cuts.append([flux[e] for e in zip(path, path[1:])])
    rows, cols, values = [], [], []
    for k, (l, u) in enumerate(zip(L, U, strict=True)):
        diag = (costs[l]-costs[0])/36
        for i in sorted({l-1, l, u-1, u}):
            if not 0 <= i < N-1:
                continue
            a = 2*i+1-l if i <= l <= i+1 else l
            b = 2*i+1-u if i <= u <= i+1 else u
            left = source.L if i == l else source.U if i == u else 0
            right = source.L if i+1 == l else source.U if i+1 == u else 0
            term = source.swap_term(left, right, cuts[l][i])
            if (term.left, term.right, term.flux) != (right, left, cuts[a][i]):
                raise ArithmeticError("Illegal two-stock exchange")
            strength = contact if left and right else 1.
            rows.append(k)
            cols.append(INDEX[a, b])
            values.append(-strength/2)
            diag += strength/2
        rows.append(k)
        cols.append(k)
        values.append(diag)
    return coo_matrix((values, (rows, cols)), shape=(len(L),)*2).tocsr()


@cache
def responses(contact=1., ticks=1):
    """Every destination is a different address, no periodic boundary."""
    targets = np.zeros((len(L), len(ROW)))
    targets[ROW, np.arange(len(ROW))] = 1
    # The real symmetric measured operator permits transposed propagation.
    return expm_multiply((-1j*ticks/3)*generator(contact), targets).T


def columns(r):
    """Unit input on each separation and lower parity, with calibrated two-site phase."""
    keep = abs(U-L) <= max(SEPS)
    cols = 2*np.searchsorted(SEPS, (U-L)[keep])+L[keep] % 2
    basis = coo_matrix((np.exp(1j*r*L[keep]), (np.flatnonzero(keep), cols)),
                       shape=(len(L), 2*len(SEPS))).tocsc()
    sizes = np.sqrt(np.diff(basis.indptr))
    return basis, sizes


def counts(r, contact, seed):
    basis, sizes = columns(r)
    panel = (responses(contact)@basis)/sizes
    rng = np.random.default_rng(seed)
    scores = np.stack((panel.real, panel.imag))
    return rng.binomial(SHOTS, (1+scores)/2)


def table(r, data):
    if (data.shape != (2, len(ROW), 2*len(SEPS)) or data.dtype.kind not in "iu"
            or np.min(data) < 0 or np.max(data) > SHOTS):
        raise ValueError("Incomplete matrix of sign counts")
    x, y = 2*data/SHOTS-1
    return (x+1j*y)*columns(r)[1]*np.exp(-1j*r*L[ROW, None])


def ports(r, measured):
    """Find propagating directions using only the two outermost response rows per side."""
    offsets = np.arange(-SKIRT, SKIRT+1)
    left = measured[:2, :2*len(offsets)]
    right = measured[-2:, -2*len(offsets):]
    block = ((left+right)/2).reshape(2, len(offsets), 2)

    def transfer(p):
        return np.einsum("ijk,j->ik", block, np.exp(1j*offsets*p))

    inc = np.pi/2+r
    w = transfer(inc)[0, 0]
    phase = w/abs(w)

    def sine(p):
        a = transfer(p)/phase
        return (a-a.conj().T)/(2j)

    def det(p):
        return np.linalg.det(sine(p)).real

    grid = np.linspace(-np.pi, np.pi, 513)
    values = np.array([det(p) for p in grid])
    modes = []
    for i in np.flatnonzero(values[1:]*values[:-1] < 0):
        p = brentq(det, grid[i], grid[i+1])
        eig, vec = np.linalg.eigh(sine(p))
        u = vec[:, np.argmin(abs(eig))]
        derivative = np.einsum("ijk,j->ik", block, 1j*offsets*np.exp(1j*p*offsets))
        speed = float(-3*(np.vdot(u, derivative@u)/phase).imag)
        if abs(speed) < .05 or np.linalg.norm(transfer(p)@u-phase*u) > .0005:
            raise ValueError("Channel does not give a resolved stationary return")
        modes.append((p, u, speed))
    if len(modes) not in (2, 4):
        raise ValueError("Unresolved outgoing channels")
    return phase, modes


def recover(r, measured, depth=16):
    """Fit the entire contact region freely, with only outgoing waves beyond it."""
    phase, modes = ports(r, measured)
    n = np.repeat(SEPS, 2)
    s = np.tile([0, 1], len(SEPS))
    inside = abs(n) <= depth
    incident = np.exp(1j*(np.pi/2+r)*n)*(s == 0)*(n < -depth)
    tails = [np.exp(1j*p*n)*u[s]*(~inside)*(n*v > 0) for p, u, v in modes]
    basis = np.column_stack([np.eye(len(n))[:, inside], *tails])
    selection = slice(2*SKIRT, -2*SKIRT)
    a = measured-phase*np.eye(len(n))[selection]
    coeff, _, rank, sing = np.linalg.lstsq(a@basis, -(a@incident), rcond=None)
    solution = incident+basis@coeff
    residual = float(max(abs(a@solution)))
    weights = [float(abs(c)**2*abs(v)/np.cos(r)) for c, (_, _, v)
               in zip(coeff[-len(modes):], modes, strict=True)]
    if rank != len(coeff) or sing[-1] < .0001 or residual > .01 or abs(sum(weights)-1) > .02:
        raise ArithmeticError("Incompatible stationary response")
    (p, fraction), = [(p, w) for (p, _, _), w in zip(modes, weights, strict=True) if p < 0]
    x, y = np.sin(r), -np.cos(p)
    estimate = (1+np.cos(r-p-np.pi/2))/(1/y-1/x)
    return dict(angle=p, reflected=fraction, flux=sum(weights), residual=residual,
                speed=[v for _, _, v in modes], weights=weights, minimum=float(sing[-1]),
                phase=float(np.angle(phase)), estimate=estimate), solution


# Fresh probes after the scan. Simultaneous 99% allowance for four angles.
FINE = 2**48
CHECK = 2**32
SCORES = 4*(3*2*2*2+2*2)


def error(n):
    return float(np.sqrt(2*np.log(2*SCORES/.01)/n))


def probe(r, p):
    """Two parity inputs restricted to radius 12 about (32,12)."""
    selected = (abs(L-32)+abs(U-12) <= 12)
    wave = np.exp(1j*(r*L+p*(U-L)))
    source = wave[:, None]*selected[:, None]*(L[:, None] % 2 == np.arange(2))
    sizes = np.linalg.norm(source, axis=0)
    carrier = wave[ROW[:2]]
    return responses()[:2]@(source/sizes)/carrier[:, None], sizes


def signs(z, shots, rng):
    return rng.binomial(shots, (1+np.stack((np.real(z), np.imag(z))))/2)


def mean(data, shots):
    x, y = 2*data/shots-1
    return x+1j*y


def bracket(r, angle, rng):
    """Fresh local phase tests on either side of the estimated outgoing direction."""
    radius = .00008
    edges = [angle-radius, angle+radius]
    data, blocks = [], []
    for p in (np.pi/2+r, *edges):
        z, size = probe(r, p)
        if max(size) >= 13:
            raise ArithmeticError("Recheck the finite probe bound")
        data.append(signs(z, FINE, rng))
        blocks.append(mean(data[-1], FINE)*size)
    entry = 13*np.sqrt(2)*error(FINE)+1e-8
    phase = blocks[0][0, 0].conjugate()
    bound = 3*entry+2*entry**2
    checks = []
    for b in blocks[1:]:
        a = phase*b
        eig = np.linalg.eigvalsh((a-a.conj().T)/(2j))
        if min(abs(eig)) <= bound:
            raise ArithmeticError("The phase test did not resolve an endpoint")
        checks.append(eig.tolist())
    if sum(t < 0 for t in checks[0]) == sum(t < 0 for t in checks[1]):
        raise ArithmeticError("No crossing in the local test")
    s, t = [-p-np.pi/2 for p in edges[::-1]]
    if not 0 < s < t < r:
        raise ArithmeticError("The neutral energy loss is unresolved")
    x = np.sin(r)
    lo, hi = 1/np.sin(t)-1/x, 1/np.sin(s)-1/x
    return dict(counts=np.array(data).tolist(), bearings=edges, eigenvalues=checks, error=bound,
                band=[(1+np.cos(r+t))/hi, (1+np.cos(r+s))/lo], linear=[2/hi, 2/lo])


def predict(r, phase, fit, rng):
    """Withhold a sharp launch and measure the fitted wave after twelve records."""
    v = columns(r)[0]@fit
    v /= np.linalg.norm(v)
    # The source at l=32, u=30 is among the readout rows.
    slot, = np.flatnonzero(ROW == INDEX[32, 30])
    predicted = np.conj(v[ROW[slot]])*np.exp(12j*phase)
    whole = expm_multiply(-4j*generator(), v)
    residual = float(np.linalg.norm(whole-v*np.exp(12j*phase)))
    rows = []
    for contact in (1., .5):
        z = np.vdot(v, responses(contact, 12)[slot])
        pair = signs(z, CHECK, rng)
        delta = abs(mean(pair, CHECK)-predicted)
        rows.append(dict(contact=contact, positive=pair.tolist(), discrepancy=float(delta)))
    return dict(expected=[predicted.real, predicted.imag], controls=rows,
                uncertainty=np.sqrt(2)*error(CHECK), full_residual=residual)


def run(include_scan=False):
    rows = []
    rng = np.random.default_rng(50175010)
    for k, r in enumerate(ANGLES):
        data = counts(r, 1., 26612663+k)
        block = table(r, data)
        out, fit = recover(r, block)
        check = bracket(r, out["angle"], rng)
        sharp = predict(r, out["phase"], fit, rng)
        rows.append(dict(incident=r, recovered=out, check=check, sharp=sharp,
                         sensitivity=[recover(r, block, depth)[0]["reflected"]
                                      for depth in (12, 18)]))
        if include_scan:
            rows[-1]["scan"] = data.tolist()
    return rows


if __name__ == "__main__":
    print(json.dumps(run("--counts" in sys.argv[1:]), allow_nan=False))
