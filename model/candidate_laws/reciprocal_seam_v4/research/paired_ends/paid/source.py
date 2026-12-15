"""An autonomous exchange of two neutral tags for a transfer in two filled banks."""

from functools import lru_cache
from math import cos, sin, sqrt

import numpy as np

from .. import audit, guide


@lru_cache(maxsize=None)
def neutral_rate(n):
    """Neutral tridiagonal chain against an idle port, by integer minor signs."""
    lo, hi = audit.isolate(n, steps=48)
    phases = [guide.RATE*sqrt(float(s))/4 for s in (lo, hi)]
    if phases[1]-phases[0] > 1e-12:
        raise ValueError("Neutral clock unresolved")
    return (1+sin(sum(phases)/2))/2


def matched(counts=2, coupling=guide.RATE, *, detuning=0.):
    """Both neutral leads have the same occupied spectators as the charged banks."""
    rate = sqrt(coupling**2+(detuning/2)**2)
    hit = (coupling*sin(counts*rate)/rate)**2 if rate else 0.
    return dict(hit=hit, unchanged=1-hit, other=0., paid_failure=0.,
                switch=detuning*hit)


@lru_cache(maxsize=None)
def spectrum(n):
    """The unsplit rest path, with both spin states in every signed band."""
    ctx, _, columns = guide.modes(n)
    return tuple(float(abs(m)) for m, _, _ in columns)


def outcomes(n, coupling=guide.RATE):
    """Each entry is unconditional. Costs are relative to the neutral idle ports."""
    energies = spectrum(n)
    level = energies[0]
    # Given an emitted transfer, the inverse can empty any occupied seat at L
    # and fill any empty seat at R. Include the two spin labels.
    prices = np.r_[level, -np.repeat(energies, 2)]
    size = len(prices)
    amplitude = sin(size*coupling)/size
    back = (cos(size*coupling)-1)/size**2
    table = np.full((size, size), back**2)
    table[0, 0] = (1+back)**2
    return amplitude**2, prices, table


def balance(n):
    hit, prices, misses = outcomes(n)
    start = 2*prices[0]
    remaining = prices[:, None]+prices[None, :]
    # Read each tag's final line. Independently count the two excitations
    # at an end if the inverse took a different seat there.
    heat = np.r_[0., prices[0]-prices[1:]]
    excitation = heat[:, None]+heat[None, :]
    if not np.allclose(excitation+remaining, start, atol=1e-14, rtol=0):
        raise ValueError("Unbalanced branch")
    changed = misses.copy()
    changed[0, 0] = 0
    return dict(hit=hit, unchanged=misses[0, 0], other=changed.sum(),
                paid_success=hit*start, paid_failure=(changed*excitation).sum(),
                debit_failure=(changed*(start-remaining)).sum())


def push_work(n, ticks, axes, speed=1.):
    """Changes of the two switch means on the pushed rail, including its filled sea."""
    ctx, _, modes = guide.modes(n)
    t = 2**n
    kick = ctx.mpf(speed)*ctx.pi/8*ctx.sin(ctx.mpf(1)/t)
    y2 = axes*kick**2
    heat = []
    for value, _, _ in modes:
        e = ctx.sqrt(value**2+y2)
        crossed = y2*(ctx.sin(e*t*ticks)/e)**2
        heat.append(2*abs(value)*crossed)
    # A single added lower or vacancy blocks just one transition.
    sea = 2*ctx.fsum(heat)
    return dict(blank=float(sea), loaded=float(sea-heat[0]), blocked=float(heat[0]))
