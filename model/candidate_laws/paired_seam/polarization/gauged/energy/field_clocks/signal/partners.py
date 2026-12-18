"""Distinguish two charge couplings by releasing one extra spin at each end."""

from cmath import exp
from math import ceil, cos, pi, sin, sqrt

import numpy as np

from ......reader import Band
from ....law import charges, prices
from ....timing.reader import ratio
from ...settling.individual.experiment import TICK
from ...settling.individual.triangle import emission, sides
from ...settling.movement.preparation import check_domain
from ...settling.phase import counts
from ...settling.words import FULL, STRENGTH
from ..apparatus import envelopes
from ..law import MATCHED
from ..motion import leakage
from ..reader import POWER
from .calibration import centre, radius
from .hands import instrument, root
from .spectrum import TILT


# Extend the monitored comparison to 2^21 ticks with 2^90 checks.
LIMIT = 2**21
READ_ERROR = .02
SPIN = np.array([cos(TILT), -sin(TILT)])
I = np.eye(2)
N = np.diag([0., 1.])


def both(h):
    return np.kron(h, I)+np.kron(I, h)


def parameters(net, final, repair, x, tick):
    """Emit the neutral comparisons and an extra reversal at circulation three."""
    data = instrument(net, final, repair, x, 8, tick)
    del data["step"]
    m = STRENGTH[8]*abs(final[x].counter)
    data["three"] = data["base"]-2*tick*m*repair.coupling*prices()[3]*5/3
    return data


def displacement(b, electric):
    """Enclose the change in the leading line using only neutral comparisons."""
    if set(b) != {"base", "mate", "stars", "lower", "upper", "three"}:
        raise ValueError("Incomplete neutral comparisons")
    d = b["base"]
    c = d-b["mate"]
    z = b["lower"]-b["upper"]
    r = root(ratio(z, c))
    hand = d+c.scale(1.5)-(d-b["stars"]).scale(.5)
    a = (hand-c).scale(.5)
    w = d-hand+c.scale(.5)
    e = (d-b["three"]).scale(.25) if electric else Band(0., 0.)

    k = np.array([[-1., centre(r)], [centre(r), 1.]])
    free = centre(a)*(k+I)+centre(w)*N
    pair = both(free)-centre(c)/4*(np.kron(k, k)-np.eye(4))
    single = free+centre(c)/4*(k+I)
    loaded = free-centre(e)*(k+I)

    def low(h):
        return float(np.linalg.eigvalsh(h)[0])

    shift = low(loaded)-low(pair)+low(single)
    # Weyl bound for each of the three lowest eigenvalues.
    u = sqrt(1+r.high**2)
    base = radius(a)*(u+1)+abs(centre(a))*radius(r)+radius(w)
    err = 4*base+radius(c)*(u*u+u+2)/4+radius(e)*(u+1)
    err += (abs(centre(c))*(2*u+1)/4+abs(centre(e)))*radius(r)+1e-12
    return Band(shift-err, shift+err)


def book(calibrations):
    """Choose one delay and a signed axis before seeing a charged appointment."""
    if len(calibrations) != 2:
        raise ValueError("Both endpoints must report")
    possible = {}
    for branch in ("global", "electric"):
        left, right = [displacement(row, branch == "electric") for row in calibrations]
        possible[branch] = left+right
    diff = possible["electric"]-possible["global"]
    if diff.low <= 0:
        raise ValueError("Neutral clocks cannot distinguish the two hypotheses")
    ticks = round(pi/centre(diff))
    latest = ceil(pi/diff.low+.5)
    if not 0 < ticks <= latest <= LIMIT:
        raise ValueError("Outside the extended exposure window")
    axis = exp(-1j*centre(possible["electric"])*ticks)
    drift = 2*max(map(radius, possible.values()))*latest+diff.high/2
    return ticks, axis, possible, latest, drift


def endpoint(net, final, repair, x, tick, partner):
    """Subtract the held diagonal reference from each of the two arms."""
    r, h = abs(final[x].counter), repair.coupling
    m = STRENGTH[6]*r
    factor = 1+2*h*(FULL*r-m)
    spin = []
    for j in (0, 1):
        u = sqrt(net.on_site[x, j])
        k = np.array([[-m, u], [u, m]])
        exchange = 2*h*net.weight[x, :, j].sum()/3
        spin.append((k, factor*(k+m*I)+exchange*N))
    (p, up), (q, down) = spin
    if not partner:
        return tick*(up+h*m*(p+m*I)), np.zeros((1, 1))
    neutral = np.kron(up, I)+np.kron(I, down)-h*(np.kron(p, q)-m*m*np.eye(4))
    charge = charges(repair.branch)[3]
    paid = prices()[charge]*5/6
    return tick*neutral, tick*(down-h*paid*(q+m*I))


def amplitude(h, ticks):
    values, v = np.linalg.eigh(h)
    initial = {1: np.ones(1), 2: SPIN, 4: np.kron(SPIN, SPIN)}[len(h)]
    weights = (v.T @ initial)**2
    if (np.linalg.norm(h @ v-v*values) > 1e-12 or
            np.linalg.norm(v.T @ v-np.eye(len(h))) > 1e-12):
        raise ArithmeticError("Unresolved stationary subspace")
    return np.exp(-1j*ticks*values) @ weights, float(weights[0])


def detector(net, final, repair, path, tick, delay, partner):
    _, phase, _ = emission(net, final, repair, path, tick, field_kernel=MATCHED)
    z = exp(1j*delay*phase)
    weight = 1.
    for x in path[::2]:
        neutral, charged = endpoint(net, final, repair, x, tick, partner)
        u, v = amplitude(neutral, delay), amplitude(charged, delay)
        z *= u[0]*v[0].conjugate()
        weight *= u[1]*v[1]
    return complex(z), 2*(1-weight)


def decide(signs, axis, width):
    """All four signed means enter. Keep a tie if their errors can reverse the result."""
    if len(signs) != 2 or not (0 <= width < 1 and abs(abs(axis)-1) < 1e-10):
        raise ValueError("Invalid interference settings")
    a, b = signs
    err = sqrt(2)*width
    if max(abs(a), abs(b)) > 1+err:
        raise ValueError("Invalid contrasts")
    centre_score = (axis*b*a.conjugate()).real
    spread = 2*err+err**2
    score = Band(centre_score-spread, centre_score+spread)
    return score, "electric" if score.low > 0 else "global" if score.high < 0 else None


def comparison(net, final, repair, *, tick=TICK, verbose=False):
    check_domain(net, final, repair)
    path = sides(net)[0]
    if not 0 < tick <= TICK or path[2] in net.neighbours[path[0]]:
        raise ValueError("Need nonadjacent endpoints and a bounded local tick")
    neutral = [parameters(net, final, repair, x, tick) for x in path[::2]]
    ticks, axis, estimates, latest, drift = book(list(map(envelopes, neutral)))
    signals = [detector(net, final, repair, path, tick, ticks, free) for free in (False, True)]
    signs, tails = zip(*signals, strict=True)
    # The number of checks increases by 2^18 over the short comparison.
    width = READ_ERROR+2*(leakage(len(final), latest)/2**18+1e-5)
    score, branch = decide(signs, axis, width)
    budget = drift+sum(tails)+2*sqrt(2)*width+2*width**2
    if budget >= .99 or branch != repair.branch:
        raise ArithmeticError("The charged comparison did not resolve the prediction")
    means = 2*len(neutral)*len(neutral[0])*(POWER+1)
    result = {"path": path, "ticks": ticks, "latest": latest, "forecasts": estimates,
              "score": score, "decision": branch, "error_bound": budget,
              "per_calibration": counts(means, risk=.005), "per_sign": counts(4, risk=.005)}
    if verbose:
        result.update(neutral=neutral, axis=(axis.real, axis.imag),
                      signs=[(z.real, z.imag) for z in signs], tails=tails)
    return result
