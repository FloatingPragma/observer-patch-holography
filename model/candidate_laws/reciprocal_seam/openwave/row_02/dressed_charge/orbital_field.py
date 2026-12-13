"""Signed exchange on the one-cell electric reader attached to the two lines."""
from functools import cache
import json
from math import asin, atan2, cos, log, sin, sqrt, pi

import numpy as np

from ...row_01.seam_field import measure
from . import orbital_current as cur, weak_orbital as weak

AXIS = cur.AXIS
H = 1/3
KAPPA = 18
N = 2**40
ERROR = sqrt(log(16384/.01)/(2*N))+1e-9
REPEAT = 8192


@cache
def chart():
    edges, faces, div, curl, _, ref, *_ = measure.carrier()
    if sorted(edges) != cur.EDGES or ref != 5:
        raise ValueError("Check the two port charts")
    idx = [edges.index(e) for e in cur.EDGES]
    div, curl = div[:, idx], curl[idx]
    lam, modes = np.linalg.eigh(curl@curl.T)
    positive = lam > 1e-8
    if sum(positive) != 19 or H*H*lam[-1] >= 4:
        raise ArithmeticError("Check the transverse modes")
    u = modes[:, positive]
    k = lam[positive]
    width = np.sqrt(k*(1-H**2*k/4))
    cov = (u/width)@u.T
    weights = cur.frames()[0][AXIS]
    loop = next(i for i, face in enumerate(faces) if AXIS in face)
    return div, curl, cov, weights, loop


def overlap():
    return np.exp(-9*np.diag(chart()[2])/(4*KAPPA))


def calibration(x):
    """Clock quadratures for one complete charged circuit versus hold."""
    _, curl, cov, weights, loop = chart()
    d = 3*curl[:, loop]
    before = x*KAPPA*weights/(3*H)
    after = -H*curl.T@before
    z = np.exp(-d@cov@d/(4*KAPPA)-3j*after[loop]/KAPPA)
    return z, float(curl[:, loop]@weights)


@cache
def states(sign):
    """Four Fourier bins. An integer selects the L,U line, a name the weak comparison."""
    if sign in ("held", "doublet", "quartet"):
        u = cur.ob.reference(AXIS)[:, 0]/2
        if sign == "held":
            v = np.array([u[l]-u[i] for l, i in cur.ob.WORDS])/sqrt(24)
            cols = np.array([cur.ob.readout(AXIS, [k], v) for k in range(1, 5)]).T
        else:
            pair = weak.select(weak.source(AXIS, u))[2][0]
            if sign == "doublet":
                word = weak.chamber()[2]@pair
            else:
                lift = np.array([[set(p) <= set(t) for p in weak.PAIRS] for t in weak.WORDS])
                word = lift@pair
            cols = weak.signs(AXIS, word)[1:].T
        return cols/np.linalg.norm(cols, axis=0)
    p = cur.line(sign)
    cols = []
    for k in (1, 2, 3, 4):
        col = cur.ob.readout(AXIS, [k], p)
        v = col[:, np.argmax(np.linalg.norm(col, axis=0))]
        cols.append(v/np.linalg.norm(v))
    return np.array(cols).T


@cache
def placements(size):
    if size == 132:
        return np.eye(12, dtype=int)[cur.WORD[:, 0]], cur.exchanges()
    if size != 660:
        raise ValueError("Check weak inventory")
    pos = np.array(weak.WORDS)
    index = {word: i for i, word in enumerate(weak.WORDS)}
    moves = []
    for x, y in cur.EDGES:
        perm = np.arange(12)
        perm[x], perm[y] = y, x
        moves.append([index[i, *sorted((j, k))] for i, j, k in perm[pos]])
    return np.eye(12, dtype=int)[pos[:, 1:]].sum(axis=1), np.array(moves)


def images(v, x, charge=1):
    """Return to the incident transverse field after each complete exchange."""
    occupied, exchanges = placements(len(v))
    writes = charge*(chart()[0].T@occupied.T)
    amp = np.where(writes, overlap()[:, None], 1.)
    phase = np.exp(1j*x*chart()[3][:, None]*writes)
    return (amp*phase.conj())[:, :, None]*v[exchanges]


def compression(sign, x, charge=1):
    v = states(sign)
    return v.conj().T@images(v, x, charge).mean(axis=0)


def steps(sign, x, gain=1., charge=1):
    """One contact and its reversed exposure, accepted at both returns."""
    a = gain/128
    p, q = (compression(sign, y, charge) for y in (x, -x))
    return (cos(a)*np.eye(4)-1j*sin(a)*q)@(cos(a)*np.eye(4)+1j*sin(a)*p)


def trial(sign, x, gain=1., charge=1):
    s = np.linalg.matrix_power(steps(sign, x, gain, charge), REPEAT)
    if np.linalg.norm(s-np.diag(np.diag(s))) > 1e-9:
        raise ArithmeticError("Axial pulse changed the fifth-turn bin")
    return np.diag(s)


def odd_counts(rng, sign, x=0., kick=0., columns=None):
    """Read each signed odd exchange on fresh copies. Include field changes."""
    v = states(sign)
    if columns is not None:
        v = v[:, columns]
    frame = cur.ob.marker.frame_turns.identity.oriented_cell_frames()[0]
    rays = np.array(frame.evalf(), float).T
    z = (rays@rays[AXIS])/(rays[AXIS]@rays[AXIS])
    v = np.exp(1j*kick*(placements(len(v))[0]@z)[:, None])*v
    seen = (v.conj()*images(v, x)).sum(axis=(1, 2)).real/v.shape[1]
    return rng.binomial(N, (1-seen)/2)


def read_derivatives(field, pushes):
    """Invert two finite sine/cosine systems without a small-angle fit."""
    rates = np.array([1., 3.])
    w = (4/5)*np.sin([pi/5, 2*pi/5])
    d = np.array([1-1/sqrt(5), 2/sqrt(5)])
    mag = np.linalg.solve(np.sin(np.outer(w, rates)), w)
    mech = np.linalg.solve(1-np.cos(np.outer(d, rates)), d**2)
    if field.shape != (2, 2, 30) or pushes.shape != (5, 30):
        raise ValueError("Incomplete banks")
    splitting = mag@((field[:, 0]-field[:, 1]).sum(axis=1)/(2*N))
    e = pushes.sum(axis=1)/N
    response = mech@((e[1::2]+e[2::2])/2-e[0])
    return dict(magnetic=interval(splitting, 30*ERROR*abs(mag).sum()),
                inverse=interval(response, 60*ERROR*abs(mech).sum()))


def interval(value, error):
    return [float(value-error), float(value+error)]


def balance(rng, sign, col=None):
    field = np.array([[odd_counts(rng, sign, x=t, columns=[0, 2] if col is None else [col]) for t in (a, -a)]
                      for a in (1, 3)])
    pushes = np.array([odd_counts(rng, sign, kick=t, columns=None if col is None else [col]) for t in (0, 1, -1, 3, -3)])
    return dict(field=field.tolist(), pushes=pushes.tolist(), **read_derivatives(field, pushes))


def loop_counts(rng, x):
    z, area = calibration(x)
    counts = rng.binomial(N, (1+np.array([z.real, z.imag]))/2)
    a, b = 2*counts/N-1
    dx = asin(2*sqrt(2)*ERROR/np.hypot(a, b))/abs(area)
    return dict(positive=counts.tolist(), field=interval(atan2(b, a)/area, dx))


def precession(rng, sign, x, gain=1., charge=1):
    """The slow sign (1 vs 2) or fast sign (1 vs 3) with the other one fixed."""
    u = trial(sign, x, gain, charge)
    records = {}
    for key, j in (("slow", 1), ("fast", 2)):
        success = (abs(u[0])**2+abs(u[j])**2)/2
        cross = u[0]*u[j].conjugate()
        counts = np.array([rng.multinomial(N, [(success+a)/2, (success-a)/2, 1-success])
                           for a in (cross.real, cross.imag)])
        a, b = (counts[:, 0]-counts[:, 1])/N
        radius = asin(2*sqrt(2)*ERROR/np.hypot(a, b))
        records[key] = dict(counts=counts.tolist(), phase=interval(atan2(b, a), radius),
                            retained=interval(1-counts[0, 2]/N, ERROR))
    return records



def field_bit(sign, k, t):
    """Sine of a face quadrature one free step after either half-exchange."""
    div, curl, cov, w, _ = chart()
    v = states(sign)[:, k]
    occ, moves = placements(len(v))
    shift = 3*(div.T@occ.T)
    variance = KAPPA/2*(w@cov@w)
    cross = (w-H**2/2*((w@curl)@curl.T))@cov
    # In each occupied source word use the actual signed translation.
    y = t*w[:, None]*shift*H
    keep = np.exp(-variance*t*t/2)
    baseline = -.5*keep*np.mean(np.sin(y)@(abs(v)**2))
    vacuum = np.exp(-variance*t*t/2-np.diag(cov)[:, None]*shift**2/(4*KAPPA)
                    +t/2*cross[:, None]*shift)
    off = (v[None, :]*v[moves].conj()).imag
    signal = np.mean(np.sum(np.sin(y/2)*vacuum*off, axis=1))
    return (1+baseline+signal)/2, (1+baseline-signal)/2


def radiation(rng, sign):
    rows = []
    for k in range(4):
        counts = rng.binomial(N, field_bit(sign, k, .08))
        rows.append(dict(positive=counts.tolist(),
                         difference=interval((counts[0]-counts[1])/N, 2*ERROR)))
    return rows


def run():
    rng = np.random.default_rng(79044661258010)
    return dict(loops={str(x): loop_counts(rng, x) for x in (-3, -1, -.5, 0, .125, .5, 1, 3)},
                weak={s: [balance(rng, s, j) for j in (0, 2)]
                      for s in ('held', 'doublet', 'quartet')},
                lines={s: dict(balance=balance(rng, s),
                               turns={str(x): precession(rng, s, x) for x in (-.5, 0, .125, .5)},
                               half=precession(rng, s, .5, gain=.5),
                               neutral=precession(rng, s, .5, charge=0))
                       for s in (-1, 1)},
                radiation={s: radiation(rng, s) for s in (-1, 1, "held", "doublet", "quartet")})


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
