"""Supplied coherent preparations, distinct from all detector questions."""

import numpy as np

from . import crossing, enclose, guides, order, trial, walk


def flight(guide):
    """Use a fixed current and zero-price order change for every exterior field."""
    n = len(guide.homes)
    centre, width, end = {18: (3, 4, 8), 96: (23, 15, 40)}[n]
    chart = order.Chart(guides.Release(n, 0), guide)
    x, y = chart.x, chart.y
    j, r = x//2, y-x
    env = np.where(abs(2*j-centre) < width, np.cos((2*j-centre)*np.pi/(2*width)), 0)
    coefs = np.array([[complex(crossing.mode(crossing.S[1], p, d)) for p in (0, 1)]
                      for d in range(-7, 8)])
    shape = np.where(abs(r) <= 7, coefs[(r+7).clip(0, 14), x % 2], 0)
    base = env*shape*(-1.)**j
    u = chart.to_sealed(np.column_stack((base, base*np.exp(.4j*j))))
    u[(x >= end) | (y >= end)] = 0
    return u/np.linalg.norm(u, axis=0)


def beats(guide, release):
    """Order fixes phase by making the even charge with marker on its right positive."""
    chart = order.Chart(release, guide)
    n = release.n
    x, y = chart.x, chart.y
    key = chart.period, release.contrast
    bulk = walk.Interior(*key)
    r = enclose.RADIUS
    env = np.sin(np.pi*(x//2+1)/(n//2+1))*(-1.)**(x//2)
    cols = []
    for seed in trial.SEEDS[key]:
        _, v, _ = trial.columns(bulk, seed, r)
        a = env*v[2*(r+y-x)+x % 2]*np.exp(-1j*np.angle(v[2*r+2]))
        if cols:
            a -= np.vdot(cols[0], a)*cols[0]
        cols.append(a/np.linalg.norm(a))
    return chart.to_sealed(np.column_stack(cols))


def stop_lists(key):
    (a, _), (b, _) = enclose.TARGETS[key]
    period = 2*np.pi*1e9/(b-a)
    return (0, {4: 9, 5: 48}[key[0]], *(round(f*period) for f in (.25, .5, 1)))
