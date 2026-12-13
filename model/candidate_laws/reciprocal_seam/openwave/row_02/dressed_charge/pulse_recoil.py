"""Weigh a moving charged packet after a collision on a finite tree."""

from math import comb
import json

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.sparse.linalg import expm_multiply

from . import scatter_window as arm

N = arm.N
I = np.arange(N)
END = (I == 0) | (I == N-1)
P = np.pi*np.arange(2*N)/N
Q = (P % np.pi)-np.pi/2
SHOTS = 2**42
ORDER = 6
CASES = [(r, 1.) for r in arm.ANGLES]+[(.5, .5)]
# 4 real delay means per order, 2 end scores, 2 contact scores,
# and 5 bounded Fourier means, including the incident upper. Allow one spare per case.
EPS = np.sqrt(2*np.log(2*len(CASES)*(4*ORDER+10)/.01)/SHOTS)+1e-10


def packet(a, b, p, even=False):
    f = np.sin(np.pi*(I-a+1)/(b-a+2))*np.exp(1j*p*I)
    f[(I < a) | (I > b) | ((I % 2 > 0) & even)] = 0
    return f/np.linalg.norm(f)


def flight(r, contact, ticks=72):
    lower = packet(22, 44, np.pi/2, True)
    upper = packet(2, 18, np.pi/2+r)
    launch = lower[arm.L]*upper[arm.U]
    # The only nonzero inputs have the upper on the left. No scattered wave is supplied.
    result = expm_multiply((-1j*ticks/3)*arm.generator(contact), launch)
    joint = np.zeros((N, N), complex)
    joint[arm.L, arm.U] = result
    return upper, joint


def clock_coefficients():
    """Order-six polynomial for the second moment and its derivative for the first."""
    c = np.zeros(ORDER+1)
    for n in range(1, ORDER+1):
        for k in range(n+1):
            c[k] += 18*(-1)**k*comb(2*n, n+k)/(n*n*comb(2*n, n))
    c[1:] *= 2
    return -np.arange(1, ORDER+1)*c[1:]/6, c


def quadratures(joint):
    """Charged clock after neutral storage. The upper seat is an unread reference."""
    squares = np.array(arm.source.squares(False, True))
    diag = (squares-squares[0])/36-END/2
    energies, v = eigh_tridiagonal(diag, np.full(N-1, -.5))
    # G = charged energy above parked seat zero, minus one neutral unit.
    if max(abs(energies)) > 1.09:
        raise ArithmeticError("Clock bandwidth exceeded")
    a, b = v.T@joint, v[END].T@joint[END]
    weight = np.sum(abs(a)**2, axis=1)
    cross = np.sum(b.conj()*a, axis=1)
    phase = np.exp((-1j/3)*np.outer(np.arange(1, ORDER+1), energies))
    z = phase@weight
    return np.array([z.real, z.imag, (phase@cross).imag, (phase@cross.conj()).imag])


def fourier(a):
    """Measure the label with a phase pad on 2N receiver ports."""
    return np.sum(abs(np.fft.fft(a, 2*N, axis=0, norm="ortho"))**2, axis=1)


def panels(r, contact, seed):
    upper, joint = flight(r, contact)
    a, b = joint.diagonal(1), joint.diagonal(-1)
    events = np.array([np.sum(abs(joint[END])**2), np.sum(abs(joint[:, END])**2),
                       np.sum(abs(a)**2+abs(b)**2), np.sum(abs(a-b)**2)/2])
    rng = np.random.default_rng(seed)
    hist = [rng.multinomial(SHOTS, fourier(state)).tolist()
            for state in (upper[:, None], joint.T, joint)]
    return dict(phase=rng.binomial(SHOTS, (1+quadratures(joint))/2).tolist(),
                events=rng.binomial(SHOTS, events).tolist(), hist=hist)


def recover(counts, contact):
    arrays = [np.asarray(counts[key]) for key in ("phase", "events", "hist")]
    for a, shape in zip(arrays, ((4, ORDER), (4,), (3, 2*N)), strict=True):
        if (a.shape != shape or a.dtype.kind not in "iu" or a.min() < 0 or a.max() > SHOTS):
            raise ValueError("Invalid count panel")
    if np.any(arrays[-1].sum(axis=1) != SHOTS):
        raise ValueError("Missing Fourier outcomes")
    x, y, after, before = 2*arrays[0]/SHOTS-1
    end, other, adjacent, odd = arrays[1]/SHOTS
    initial, upper, lower = arrays[2]/SHOTS
    first, second = clock_coefficients()
    gain = -first@y
    raw_second = second[0]+second[1:]@x
    boundary = -first@((after+before)/2)
    width = raw_second+boundary+end/4
    recoil = gain+end/2
    contact_cost = contact*odd-adjacent
    loss = (upper-initial)@np.cos(P)+other/2
    gain_error = np.sum(abs(first))*EPS+1e-8
    width_error = (np.sum(abs(second[1:]))+.125)*EPS+gain_error+1e-8
    impulse_error = gain_error+EPS/4

    def quotient(symbol):
        diff = lower@symbol-end/4-width
        radius = (np.max(symbol)/2+.125)*EPS+width_error
        if recoil <= impulse_error:
            raise ValueError("No resolved kinetic denominator")
        edges = [(diff+s*radius)/(2*(recoil+t*impulse_error)) for s in (-1, 1) for t in (-1, 1)]
        return min(edges), max(edges)

    return dict(gain=gain, loss=loss, contact=contact_cost, balance=gain-loss+contact_cost,
                balance_error=gain_error+(2.25+(1+contact)/2)*EPS, current=lower@np.sin(P),
                width=width, endpoints=end, band=quotient(np.cos(P)**2), pitch=quotient(Q*Q),
                boundary=boundary, raw_second=raw_second)


def free_scale(rows, pitch=False):
    """Bound gain, energy centre and half-gap without supplying any of them."""
    if len(rows) < 3:
        raise ValueError("Need three independent packets")
    first, second = clock_coefficients()
    eu = EPS*np.sum(abs(first))+1e-8
    ev = EPS*np.sum(abs(second[1:]))+1e-8
    sym = Q*Q if pitch else np.cos(P)**2
    # Cover 0 <= J <= 2 by complete bins. Enlarge each moment for J's half-width.
    step = 2.**-17
    j = np.arange(step/2, 2, step)
    j_hi = j+step/2
    low, high = np.full_like(j, -1.09), np.full_like(j, 1.09)
    y, z, radius = [], [], []
    for row in rows:
        u, b = row["gain"], row["endpoints"]
        v, t = row["raw_second"], row["boundary"]
        p = np.array(row["counts"]["hist"][2])/SHOTS@sym
        w = p-b/2
        y.append(v+j*t-j*j*w)
        z.append(2*u+j*b)
        drift = abs(t)+4*abs(w)+1.09*b
        radius.append(ev+j_hi*eu+j_hi*j_hi*(max(sym)/2+.25)*EPS
                      +1.09*(2*eu+j_hi*EPS/2)+drift*step/2+1e-10)
    # A common intercept must be inside every strip. Eliminate it pairwise.
    for i in range(len(rows)):
        for k in range(i):
            dz = z[i]-z[k]
            if min(abs(dz)) < 1e-4:
                raise ValueError("Unresolved packet separation")
            centre = (y[i]-y[k])/dz
            half = (radius[i]+radius[k])/abs(dz)+1e-10
            low = np.maximum(low, centre-half)
            high = np.minimum(high, centre+half)
    ok = low <= high
    if not np.any(ok):
        return None
    j, low, high = j[ok], low[ok], high[ok]
    # M^2 = y + delta^2 - z delta, a convex quadratic on the retained interval.
    lower, upper = np.zeros_like(j), np.full_like(j, np.inf)
    for a, b, d in zip(y, z, radius, strict=True):
        a, b, d = a[ok], b[ok], d[ok]
        near = np.clip(b/2, low, high)
        lower = np.maximum(lower, a+near*(near-b)-d)
        upper = np.minimum(upper, a+np.maximum(low*(low-b), high*(high-b))+d)
    ok = lower <= upper
    if not np.any(ok):
        return None
    return dict(gain=(j[ok].min()-step/2, j[ok].max()+step/2),
                centre=(low[ok].min(), high[ok].max()),
                gap=(np.sqrt(lower[ok].min()), np.sqrt(upper[ok].max())))


def run():
    result = []
    for i, (r, contact) in enumerate(CASES):
        counts = panels(r, contact, 26615017+i)
        result.append(dict(r=r, strength=contact, counts=counts, **recover(counts, contact)))
    return result


if __name__ == "__main__":
    data = run()
    print(json.dumps(dict(samples=data, first_three=free_scale(data[:3]), all_five=free_scale(data),
                          pitch=free_scale(data, True)), allow_nan=False))
