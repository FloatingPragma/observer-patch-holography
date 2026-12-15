"""Test the signed flux and triangular interference of delivered occupations."""

from math import asin, sin

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import counts, guide, motion, reader

DELAY = 8


def sense(flux):
    """Compare the exchange of a colour against the same exchange at zero field."""
    probe = Sector([(0, 1)], {0: 1, 1: 0}, (flux,))
    return probe.electric[1]-probe.electric[0]


def sample(filled, case, rng):
    n = guide.WIDTH
    u = expm(-26j*guide.graph())
    z = sense(0)
    signal = sin(DELAY*(sense(guide.LOWER)-z))
    faces = [guide.loop(face, guide.LOWER).real for face in guide.triangles()]
    out = []
    for rho in motion.disturb(filled, case):
        p = guide.apply(rho, u).diagonal().real
        out.append(dict(occupancy=counts.draw(rng, p.mean()),
                        field=[counts.draw(rng, (1+signal*v)/2) for v in p],
                        faces=[counts.draw(rng, 1+p.mean()*(r-1)/2) for r in faces]))
    return out


def signed_ratio(x, y):
    if y[1] < 0:
        return counts.ratio([-x[1], -x[0]], [-y[1], -y[0]])
    return counts.ratio(x, y)


def delta(x, y):
    return counts.difference(counts.bounds(y), counts.bounds(x))


def read(records, unit):
    a, b = records
    n = len(a["field"])
    dn = delta(a["occupancy"], b["occupancy"])
    field = [delta(i, j) for i, j in zip(a["field"], b["field"], strict=True)]
    average = [2*v/n for v in reader.plus(*field)]
    lo, hi = signed_ratio(average, dn)
    if not -1 < lo < hi < 1:
        raise ValueError("Unresolved charge branch")
    q = counts.ratio([-asin(hi), -asin(lo)], [2*DELAY*x for x in unit])
    change = [n*x for x in dn]
    faces = [reader.plus([1, 1], signed_ratio(delta(i, j), dn))
             for i, j in zip(a["faces"], b["faces"], strict=True)]
    return dict(change=change, stock=q, delivered=reader.times(q, change), faces=faces,
                sites=[[2*x for x in d] for d in field])


def check_positions(result, forecast, allowance, unit):
    """Does the signed local field follow each previously forecast excess?"""
    q = result["stock"]
    phase = reader.times([-2*DELAY*x for x in reversed(q)], unit)
    signal = [sin(x) for x in phase]
    return sum(not counts.overlap(site, reader.times([p-allowance, p+allowance], signal))
               for p, site in zip(forecast, result["sites"], strict=True))
