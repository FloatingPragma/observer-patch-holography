"""Independent rate tests on an isolated contact and on the 44 high open lines."""

from functools import cache
import json
from math import asin, log, pi, sqrt, ulp

import mpmath as mp
from mpmath.matrices.eigen_symmetric import tridiag_eigen
import numpy as np

from .phase_consistency import doubled_errors
from . import charged_edge as edge

M = 11
N = 4*M+1
Q = 10**48
POWER = 100
WIDTH = 2**18
SHOTS = 2**22
CASES = ("unit", "shared", "open_only", "bias")
ROWS = 1+N+2*(N-1)
SCORES = len(CASES)*ROWS*2*(POWER+2)
DISK = 2*sqrt(log(2*SCORES/.01)/SHOTS)+1e-10
LEAK = (pi/(WIDTH*.002))**2


@cache
def loading():
    """Park, then launch and undo a sharp address. Keep both c4 phases."""
    p, b, _ = edge.layout(M)
    w, f = (a.copy() for a in edge.prepare(M))
    store = edge.source.transpose((p[0],)+edge.STORE)
    if sum(edge.book(w, f, i, j) for i, j in store):
        raise ValueError("Unexpected parked work")
    i, j = p[0], b[0][0]
    if (i, j, w[i], w[j], f[i, j]) != (2661, 2669, 0, 4, 0):
        raise ValueError("Missing neutral clock")
    out = []
    for k, target in enumerate(edge.costs(M)):
        steps = store[::-1]+list(zip(p, p[1:k+1]))
        word, field = w.copy(), f.copy()
        value = total = 0
        for direction in (steps, steps[::-1]):
            for x, y in direction:
                value += edge.book(word, field, x, y)
                total += value
            if direction is steps and (value != 3*target or word[p[k]] != edge.L):
                raise ValueError("Sharp launch failed")
        if value or (w, f) != (word, field):
            raise ValueError("Incomplete inverse")
        out.append(total)
    return tuple(out)


@cache
def operator(case):
    """Simulator settings. The inference receives counts alone."""
    if case not in CASES:
        raise ValueError("Unknown gain control")
    with mp.workdps(75):
        v = [mp.mpf(int(a))/36 for a in edge.costs(M)]
        gain = [mp.mpf(1)]*(N-1)
        if case == "shared":
            gain = [a+mp.mpf(2)**-68 for a in gain]
        narrow = gain.copy()
        if case == "open_only":
            gain[1] -= mp.mpf(2)**-68
        if case == "bias":
            v[1] += mp.mpf(2)**-68/3
        d = v.copy()
        for i, g in enumerate(gain):
            d[i] += g/6
            d[i+1] += g/6
        u = mp.eye(N)
        tridiag_eigen(mp.mp, d, [-g/6 for g in gain]+[mp.mpf(0)], u)
        return v, narrow, d, u


@cache
def design():
    """Check the nominal eigensystem and inverse Jacobian with integer residuals."""
    with mp.workdps(75):
        _, _, levels, u = operator("unit")
        p = np.array([int(mp.nint(x*Q)) for x in levels], dtype=object)
        z = np.array([[int(mp.nint(u[i, k]*Q)) for k in range(N)] for i in range(N)],
                     dtype=object)
    a = edge.jacobi(M).astype(object)
    if (max(abs((Q*(a@z)-36*z*p)).flat) > 100*Q
            or max(abs((z*z).sum(axis=0)-Q**2)) > 100*Q
            or min(np.diff(p)) < 21*Q//10000):
        raise ArithmeticError("Unresolved nominal frequencies")
    # Row k is the gradient of level k with respect to the 44 gains.
    b = (np.diff(z, axis=0).T)**2
    scale = 10**18
    with mp.workdps(75):
        inv = mp.matrix(b[1:].tolist())**-1*(6*Q**2*scale)
        r = np.array([[int(mp.nint(inv[i, j])) for j in range(N-1)] for i in range(N-1)],
                     dtype=object)
    denom = 6*Q**2*scale
    error = r@b[1:]-denom*np.eye(N-1, dtype=object)
    if max(abs(r).sum(axis=1)) >= 75000*scale or max(abs(error).sum(axis=1))*10**13 >= denom:
        raise ArithmeticError("Poor ordinary-line inverse")
    return (np.asarray(z.T**2/Q**2, float), np.asarray(b/(6*Q**2), float),
            np.asarray(r/scale, float), p)


def narrow(x, y, gain):
    """Two signed energies and probabilities for a sharp left launch."""
    split = mp.sqrt((x-y)**2+(gain/3)**2)
    high = (1+(x-y)/split)/2
    return [(x+y+gain/3+s*split)/2 for s in (-1, 1)], [1-high, high]


def windows():
    """Coarse receiver frequencies in millionths of a radian per comparison."""
    v = [mp.mpf(int(a))/36 for a in edge.costs(M)]
    contacts = [narrow(x, y, mp.mpf(1))[0][1] for x, y in zip(v, v[1:])]
    return [int(mp.nint(x*10**6)) for x in contacts+operator("unit")[2][1:]]


def wave(x):
    phase = mp.exp(-1j*x)
    out = [1.]
    for _ in range(POWER+1):
        out.append(complex(phase))
        phase *= phase
    return np.array(out)


def weight(x):
    """Characteristic function of two independent uniform additional waits."""
    if x == 0:
        return 1.
    return complex(mp.exp(-1j*(WIDTH-1)*x)*(mp.sin(WIDTH*x/2)/(WIDTH*mp.sin(x/2)))**2)


@cache
def scores(case):
    """Unconditional signed scores for real and imaginary quadratures."""
    v, contacts, levels, u = operator(case)
    with mp.workdps(75):
        phase = np.exp(-1j*np.array(loading())/108)
        rows = [wave(mp.mpf(1)/3)]+[f*wave(x) for f, x in zip(phase, v, strict=True)]
        refs = [mp.mpf(x)/10**6 for x in windows()]
        for i, gain in enumerate(contacts):
            d, weights = narrow(v[i], v[i+1], gain)
            rows.append(phase[i]*sum(float(w)*weight(x-refs[i])*wave(x)
                                     for x, w in zip(d, weights, strict=True)))
        # Every mode, including any unresolved low frequency, enters the mixtures.
        table = np.array([wave(x) for x in levels])
        for k, ref in enumerate(refs[N-1:], 1):
            j = int(np.argmax(design()[0][k]))
            weights = [float(u[j, a]**2)*weight(x-ref) for a, x in enumerate(levels)]
            rows.append(phase[j]*(weights@table))
    z = np.array(rows)
    if np.max(abs(z)) > 1+1e-11:
        raise ArithmeticError("Invalid fringe")
    return np.stack((z.real, z.imag), axis=2)


def counts(case):
    rng = np.random.default_rng(26612660+CASES.index(case))
    return rng.binomial(SHOTS, np.clip((1+scores(case))/2, 0, 1))


def read(samples):
    """Estimate each signed frequency using both counts and a measured intercept."""
    if (samples.shape != (ROWS, POWER+2, 2) or not np.issubdtype(samples.dtype, np.integer)
            or np.any(samples < 0) or np.any(samples > SHOTS)):
        raise ValueError("Incomplete panel")
    xy = samples.astype(float)*2/SHOTS-1
    z = xy[:, :, 0]+1j*xy[:, :, 1]
    with mp.workdps(75):
        refs = [0]*(1+N)+windows()
        # The receiver phase uses only the bounded added waits. Remove
        # the known rotation on the long deterministic delay after counting.
        z[1+N:] *= np.array([wave(-mp.mpf(r)/10**6) for r in refs[1+N:]])
    visibility = np.min(abs(z))
    radius = DISK+LEAK
    if visibility <= 2*radius:
        raise ValueError("Insufficient line visibility")
    delta = 2*asin(radius/visibility)
    angles = -np.angle(z[:, 1:]*z[:, :1].conj()).T
    if max(abs(angles[0])) > 1+delta or 3*delta >= pi:
        raise ValueError("Unresolved alias")
    turns = np.zeros(ROWS, dtype=object)
    errors = np.maximum(-delta, -1-angles[0]), np.minimum(delta, 1-angles[0])
    for x, y in zip(angles, angles[1:]):
        step = np.rint((2*x-y)/(2*pi)).astype(int)
        errors = doubled_errors(errors, y+2*pi*step-2*x, delta, "Inconsistent doubled records")
        turns = 2*turns+step.astype(object)
    with mp.workdps(75):
        readings = [mp.mpf(ref)/10**6+(t*2*mp.pi+float(a))/2**POWER
                    for t, a, ref in zip(turns, angles[-1], refs, strict=True)]
    return readings, (delta+1e-10)/2**POWER


def infer(samples):
    """Infer all gains using only high lines and held fields in the stated local domain."""
    readings, err = read(samples)
    weights, grad, inverse, nominal = design()
    with mp.workdps(75):
        h = float(readings[0]-mp.mpf(1)/3)
        v = readings[1:N+1]
        dv = np.array([float(x-mp.mpf(int(a))/36)
                       for x, a in zip(v, edge.costs(M), strict=True)])
        isolated = []
        for i, t in enumerate(readings[N+1:2*N]):
            x, y = t-(v[i]+v[i+1])/2, (v[i]-v[i+1])/2
            if x < .25 or abs(y) > .12:
                raise ValueError("Isolated upper pole is unresolved")
            isolated.append(float(3*(x-y*y/x)-1))
        dy = np.array([float(y-mp.mpf(p)/Q)
                       for y, p in zip(readings[2*N:], nominal[1:], strict=True)])
    d, e = max(abs(dv))+err, max(abs(dy))+err
    if max(d, e, abs(h)+err) > 1e-19:
        raise ValueError("The nominal linear calibration is excluded")
    bound = 2e5*(d+e)
    gains = inverse@(dy-weights[1:]@dv)
    for _ in range(2):
        remainder = 501*(d+2*bound/3)**2
        tol = 75000*(2*err+remainder)+1e-10*bound+1e-8*(d+e)+1e-36
        if max(abs(gains)) > bound+tol:
            raise ArithmeticError("Inconsistent inverse")
        bound = min(bound, max(abs(gains))+tol)
    # Only now predict the withheld line, comparing to the analytic nominal bracket.
    extra = weights[0]@dv+grad[0]@gains
    radius = err+sum(grad[0])*tol+remainder+1e-33
    low, high = map(float, edge.certificate(M))
    # An isolated contact can depart much further from unity than an open gain.
    # Charge the reported binary64 estimates for the final decimal conversion too.
    export_error = max(map(ulp, isolated))
    return dict(neutral_shift=h, rate_error=err+1e-34, diagonal_shifts=dv.tolist(),
                isolated_shifts=isolated, isolated_error=24*err+export_error,
                open_shifts=gains.tolist(), open_error=tol,
                predicted=(float(low+extra-radius), float(high+extra+radius)))


if __name__ == "__main__":
    print(json.dumps({key: dict(infer(rows), positive=rows.tolist())
                      for key in CASES for rows in [counts(key)]}, allow_nan=False))
