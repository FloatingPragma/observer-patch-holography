"""Fit only to a sealed prefix, then propagate without assimilating another answer."""

from dataclasses import dataclass

import numpy as np

from .reports import CUT, H, S, gain, smooth

VARIANCES = np.repeat(np.geomspace(.001, 3., 9), 12)
DAMPING = np.tile([1., .995, .99, .98, .97, .95, .93, .9, .85, .8, .7, .6], 9)


def initial(data):
    x = data.initial
    zero = np.zeros_like(x)
    return x, zero, np.ones_like(x), zero, zero


def electric(state, answer):
    """Condition a two-component Gaussian on an independent electric reading."""
    x, p, a, b, d = state
    f = 1/(d+1/S)
    z = (answer-p)*f
    return x+b*z, p+d*z, a-b*b*f, b*f/S, d*f/S


def update(state, u, k, drive, loop, noise, q, r):
    """Condition on one loop reading, including its shared disturbance with the kick."""
    x, p, a, b, d = state
    var = a*u*u+q+noise
    z = loop-x*u
    score = -.5*(np.log(2*np.pi*var)+z*z/var)
    # P' = r(P - h k u X) - h k disturbance + transfer.
    w = -H*k
    slope = r*w*u
    next_p = r*p+slope*x+drive
    cross = r*b+slope*a
    spread = r*r*d+2*r*slope*b+slope*slope*a+q*w*w
    cx, cp = a*u, cross*u+w*q
    x = x+cx*z/var
    next_p = next_p+cp*z/var
    a = a-cx*cx/var
    cross = cross-cx*cp/var
    spread = spread-cp*cp/var
    # X' = r X + h P'.
    xx = r*r*a+2*r*H*cross+H*H*spread
    return (r*x+H*next_p, next_p, xx, r*cross+H*spread, spread), score


def step(state, data, t, st, q, r, noise):
    state = electric(state, data.opening[t])
    k = data.basis.k
    state, score = update(state, st*k, k, data.drive[t], data.loop[t], noise, q, r)
    return electric(state, data.closing[t]), score


def fit(data, stiffness):
    basis = data.basis
    noise = basis.noise
    state = initial(data)
    scores = np.zeros((len(VARIANCES), len(basis.k)))
    for t, st in enumerate(stiffness):
        state, ll = step(state, data, t, st, VARIANCES[:, None], DAMPING[:, None], noise)
        scores += ll
    winner = np.argmax(np.add.reduceat(scores, basis.groups, axis=1), axis=0)
    index = basis.by_group(winner)
    return VARIANCES[index], DAMPING[index]


@dataclass(frozen=True)
class Forecast:
    gain: float
    coefficient: float
    q: np.ndarray
    r: np.ndarray
    period: np.ndarray
    long: np.ndarray
    lag: np.ndarray
    direct: np.ndarray
    reversed_p: np.ndarray
    held: np.ndarray
    electric: np.ndarray


def trajectory(k, u, r, x, p, drive):
    """Rows start at the first hidden opening. No measurements update the estimate."""
    result = [u*x]
    for jump in drive:
        p = r*(p-H*k*u*x)+jump
        x = r*x+H*p
        result.append(u*x)
    return np.array(result)


def predict(data):
    if len(data.loop) != CUT:
        raise ValueError('wrong prefix length')
    s = smooth(data.stiffness)
    b = gain(data, s)
    st = b*data.stiffness[-9:].mean()
    if not np.isfinite(b) or b <= 0 or st <= 0 or min(s) <= 0:
        return None
    basis = data.basis
    k = basis.k
    q, r = fit(data, b*s)
    state = initial(data)
    noise = basis.noise
    for t, value in enumerate(b*s):
        state, _ = step(state, data, t, value, q, r, noise)
    x, p = state[:2]
    sine = H*np.sqrt(st)*k[basis.groups]/2
    periods = np.full_like(sine, np.inf)
    valid = (sine > 0) & (sine < 1)
    periods[valid] = np.pi/np.arcsin(sine[valid])
    period = basis.by_group(periods)
    # Zero encodes an ineligible group. Never grade it as a hit or miss.
    whole = np.where(period <= CUT, period, 0.)
    lag = np.ceil(np.stack([whole/2, whole])).astype(int)
    long = (whole > 0) & (-np.log(r)*whole <= 1)
    u = st*k
    blank = np.zeros(CUT-1)
    return Forecast(b, st, q, r, period, long, lag,
                    trajectory(k, u, r, x, p, blank),
                    trajectory(k, u, r, x, -p, blank), u*x, p)
