"""An electric kick and the work and current of one selected 30-arm frame."""

import argparse
from functools import cache
from math import atan2, cos, log, pi, sin, sqrt

import numpy as np

from . import frame_arms as arms

X = np.arange(9)-4
A = np.eye(9, k=1)+np.eye(9, k=-1)
DUTY = 1/32


def require(ok, message):
    if not ok:
        raise ValueError(message)


def schedule(k, j):
    """Transpose a colour and upper across one cut, and then restore them."""
    path, sides, _ = arms.copies()[k]
    left = sides[j][:2 if j in (0, 1) else 1]
    right = sides[j+1][:2 if j == 0 else 1]
    route = (*left[::-1], path[j], path[j+1], *right)
    return arms.source.transpose(route)


def trace(k, occupied):
    """One local cycle. Slots 0..8 contain the lower in turn, or all remain idle."""
    path, _, _ = arms.copies()[k]
    start = arms.basis(k) if occupied else arms.blank()
    word, flux = (item.copy() for item in start)
    # A full round advances every starting position once around the nine-cycle.
    cycle = list(zip(path, path[1:]))
    values = np.zeros((8, 9, 2), dtype=int)
    base = sum(f*f for f in flux.values())
    for j in range(8):
        forward = schedule(k, j)
        for turn in range(9):
            action, delta = base*(2*len(forward)+9), 0
            for i, link in enumerate(forward+forward[::-1]+cycle, 1):
                delta += arms.book(word, flux, *link)
                action += delta
                if i == len(forward):
                    values[j, -turn, 1] = delta  # Waiting here versus at the start.
                if i == 2*len(forward):
                    require(delta == 0, "residual loading cost")
            values[j, -turn, 0] = action
            base += delta
        require((word, flux) == start, "unclosed pulse")
    return values


@cache
def pulse():
    """Each path is prepared and driven identically, including those with no mobile stock."""
    arms.standing()
    local = [trace(0, occupied) for occupied in (False, True)]
    for k in range(1, 30):
        for i in range(2):
            np.testing.assert_array_equal(trace(k, bool(i)), local[i])
    parked, active = local
    # The unmodified links must not be added thirty times.
    total = active.copy()
    total[:, :, 1] += 29*parked[:, :, 1]
    for j in range(8):
        steps = 2*len(schedule(0, j))+9
        total[j, :, 0] += 29*(parked[j, :, 0]-arms.standing()*steps)
        np.testing.assert_array_equal(np.diff(total[j, :, 1]), (-1)**j*6*np.eye(8, dtype=int)[j])
    return total


def kick(duty):
    """Two waiting times, one global phase correction per cut and a common success port."""
    require(0 < duty <= 1, "invalid duty")
    action = pulse()[:, :, 1]
    polarity = (-1)**np.arange(1, 9)
    centered = (action-action[:, [0, -1]].mean(axis=1)[:, None])*polarity[:, None]
    out = np.prod((1-duty)+duty*np.exp(-1j*centered/108), axis=0)
    q = np.angle(out[5]*out[4].conjugate())
    np.testing.assert_allclose(out, out[4]*np.exp(1j*q*X), atol=1e-13)
    return q, abs(out[4])**2


@cache
def readers():
    """Charged release, neutral release and their common current detector."""
    path, _, spare = arms.copies()[0]
    word, flux = (item.copy() for item in arms.basis(0))
    diagonal = [sum(f*f for f in flux.values())-arms.standing()]
    for a, b in zip(path, path[1:]):
        diagonal.append(diagonal[-1]+arms.book(word, flux, a, b))
    neutral = np.diag(A.sum(axis=1)/2)-A/2
    h = neutral+np.diag(diagonal)/36
    word, flux = (item.copy() for item in arms.blank())
    for i, j in arms.source.transpose((spare[1], spare[0], path[0])):
        arms.book(word, flux, i, j)
    require(word[path[0]] == arms.source.U and flux == arms.blank()[1], "neutral source")
    for a, b in zip(path, path[1:]):
        require(not arms.book(word, flux, a, b), "charged neutral hop")
    return h, neutral, 1j*h*(X[None, :]-X[:, None])


def profiles(q):
    wave = (1j)**X*np.exp(1j*q*X)
    return np.column_stack((wave*(X % 2 == 0)/sqrt(5), wave*(X % 2 == 1)/2))


def mean(h, u):
    return float(np.vdot(u, h @ u).real)


def reading(duty=DUTY, repeats=1, fraction=1.):
    """Choose the preparation from three measured works and keep the actual full release."""
    q, keep = kick(duty)
    require(repeats in (1, 2, 4) and fraction in (0, .5, 1), "unknown panel")
    q *= repeats
    h, neutral, current = readers()
    launch = profiles(q)
    v0 = mean(1j*neutral*(X[None, :]-X[:, None]), profiles(0) @ np.ones(2)/sqrt(2))
    even, odd = launch.T
    gap = (mean(h, even)-mean(h, odd))/2
    g = mean(h, (even+odd)/sqrt(2))-(mean(h, even)+mean(h, odd))/2
    theta = fraction*atan2(g, gap)/2
    u = cos(theta)*even+sin(theta)*odd
    work = mean(h, u)-mean(h, profiles(0)[:, 0])
    velocity = mean(current, u)
    width = np.linalg.norm(h @ u - mean(h, u)*u)
    result = dict(phase=q, keep=keep**repeats, work=work, speed=velocity, width=width,
                  stationary=abs(np.vdot(profiles(0)[:, 0], u))**2)
    if fraction:
        result.update(work_rest=((v0*q)**2-work**2)/(2*work), flow_rest=v0**2*q/velocity-work)
    return result


def bare():
    """Unsplit electric test. Read signed work relative to the stationary input."""
    h = readers()[0]
    start = profiles(0)[:, 0]
    final = profiles(kick(1.)[0])[:, 0]
    values, modes = np.linalg.eigh(h)
    work = values-mean(h, start)
    weights = abs(modes.T @ final)**2
    require(max(abs(work)) < 1 and abs(weights @ work) < 1e-12, "invalid signed work")
    keep = weights @ (work**2)
    return float(keep), float(-(weights @ (work**3))/(2*keep))


def resolution():
    """Error allowance for a finite bare duration register and squared-work thinning."""
    bins, accepted = 2**34, 2**28
    err = 6*pi/bins*(1+(1+log(bins))/2)
    bias = 4*err/(2*(.00246-2*err))
    return bias + sqrt(log(200)/(2*accepted))


def report():
    print("Exposure differences per cut", pulse()[:, [0, -1], 1].tolist())
    print("Squared-work yield and skew reading", bare(), "finite allowance", resolution())
    for duty, n, fraction in ((DUTY, 1, 1.), (DUTY, 2, 1.), (DUTY, 4, 1.),
                              (1., 1, 1.), (DUTY, 1, 0.), (DUTY, 1, .5)):
        result = reading(duty, n, fraction)
        print(duty, n, fraction, {k: round(float(x), 11) for k, x in result.items()})


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    report()
