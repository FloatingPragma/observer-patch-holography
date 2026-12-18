"""Recover a duration from a stamped neutral launch on the declared transport."""

from math import comb, fsum, isfinite, sin, sqrt

import numpy as np

from .reader import Band


def outward(t, source):
    """Mean squared coupling to other homes, in the chosen contact unit."""
    rows = t[2*source:2*source+2].tocoo()
    return float(np.sum(abs(rows.data[rows.col//2 != source])**2)/2)


def return_stencil(order, phase_limit=.5):
    """Negative second derivative of an even four-mode return."""
    if not (1 <= order <= 32 and 0 < phase_limit <= 1):
        raise ValueError("Invalid return stencil")
    weights = [
        (-1)**(j+1)*fsum(comb(2*k, k-j)/(k*k*comb(2*k, k)) for k in range(j, order+1))
        for j in range(1, order+1)
    ]
    # arcsin^2(sin x) = x^2 on the short branch. The return is even.
    r = sin(phase_limit)
    k = order+1
    tail = 4*(2*r)**(2*k)/(2*k*k*comb(2*k, k)*(1-r*r))
    return weights, tail


def flight_tick(totals, error, coupling, phase_limit=.5):
    """Home return totals after 2,4,... local ticks. The zero-shift total is one."""
    if not (0 <= error < 1 and all(0 <= v <= 1 for v in totals)
            and isfinite(coupling) and coupling > 0):
        raise ValueError("Invalid escape calibration")
    weights, tail = return_stencil(len(totals), phase_limit)
    loss = fsum(w*(1-v) for w, v in zip(weights, totals, strict=True))
    radius = tail + error*fsum(map(abs, weights)) + 1e-14
    if loss <= radius:
        raise ValueError("Unresolved departure from the launch home")
    return Band(*(sqrt((loss+d)/(2*coupling)) for d in (-radius, radius)))


def durations(link, mass, record, error, domain=Band(.4, 14.), *, precision=1e-5):
    """Cover every compatible delay, retaining aliases even at the work limit."""
    if not (0 <= error <= 1 and 0 < precision and isfinite(precision)
            and domain.low >= 0 and 0 < mass.low <= mass.high <= 18):
        raise ValueError("Invalid search window")
    target = np.array([record.flip, record.quadrature, record.total])
    m = sum(mass)/2
    dm = (mass.high-mass.low)/2
    width = domain.high-domain.low
    # Keep integer addresses until the last test so that neighbours join exactly.
    cells = np.arange(512)
    count = len(cells)
    while True:
        t = domain.low + width*(cells+.5)/count
        w = width/(2*count)
        centre, slope = link.counts(m, t)
        radius = (error + 1e-11 + 2*(t+w)*dm + 2*(m*m+link.bound)*w*w)
        keep = np.all(abs(centre-target) <= radius[:, None]+abs(slope)*w, axis=1)
        cells = cells[keep]
        if not len(cells):
            return ()
        if 2*w <= precision or len(cells) >= 2048 or count >= 2**40:
            break
        cells = (2*cells[:, None]+np.array([0, 1])).ravel()
        count *= 2
    pieces = np.split(cells, np.nonzero(np.diff(cells)>1)[0]+1)
    return tuple(Band(max(domain.low, domain.low+width*int(p[0])/count-1e-13),
                      min(domain.high, domain.low+width*(int(p[-1])+1)/count+1e-13))
                 for p in pieces)
