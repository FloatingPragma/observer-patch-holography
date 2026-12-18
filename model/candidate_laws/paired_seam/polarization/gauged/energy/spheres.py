"""Frozen source, all neutral hops and both spin slots on each deposited sphere."""

from math import sqrt

import numpy as np
from scipy.sparse import diags
from scipy.special import jv

from .....reciprocal_seam_v5.spheres import PINS
from .....reciprocal_seam_v6.geometry import load_sphere
from ...law import Law, hopping
from ...selection import transport_bounds
from ..law import ORDER, charges, prices
from .experiment import sequence
from .law import Repair, strengths
from .path import compare
from .reader import Record


TICKS = (.011, .012, .0125)
ERROR = 1e-8


def addresses(g):
    a = int(g["nb"][0, 0])
    c = int(g["nb"][a, (g["back"][0, 0]+1) % 3])
    if c == 0 or c in g["nb"][0]:
        raise ValueError("The third home must be outside the first contact")
    return (0, a, c)


def rates(g, homes, repair, signs, sites, magnitude=2):
    """Fixed source occupations in X eigenmodes, either at 0 or its first contact."""
    if (len(signs) != 4 or len(sites) != 4 or any(s not in (-1, 1) for s in signs)
            or any(x not in (0, 1) for x in sites)):
        raise ValueError("Need a neutral four-slot source on the first contact")
    m = np.zeros(g["n"])
    q = np.zeros(g["n"], dtype=int)
    for x, s, mass, charge in zip(sites, signs, strengths(magnitude)[:4],
                                  charges(repair.branch)[:4], strict=True):
        m[homes[x]] += s*mass
        q[homes[x]] += charge
    if q[0]+q[homes[1]]:
        raise ValueError("The word has net charge")
    # Flux from 0 to A equals the net charge at A. All other fluxes vanish.
    m[[0, homes[1]]] += prices()[q[homes[1]] % ORDER]/2
    return 1-repair.coupling*(m+m[g["nb"]].sum(axis=1)/3)


def axes(t, homes):
    """Select one nonzero spin channel per edge and use its reciprocal on return."""
    matrix = np.zeros((3, 3))
    pairs = {}
    for x, y in ((0, 1), (1, 2)):
        a, b = 2*homes[x], 2*homes[y]
        block = t[a:a+2, b:b+2].toarray()
        i, j = np.unravel_index(abs(block).argmax(), (2, 2))
        value = block[i, j]
        if not abs(value):
            raise ValueError("Unavailable spin comparison")
        phase = value.conjugate()/abs(value)
        pairs[x, y] = (i, j, phase)
        pairs[y, x] = (j, i, phase.conjugate())
        matrix[x, y] = matrix[y, x] = abs(value)
    return matrix, pairs


def kernels(b, homes, bound):
    """All four source and receiver modes. Keep only the nine comparison blocks."""
    n = b.shape[0]//2
    ix = np.array([2*x+s+p*n for x in homes for p in (0, 1) for s in (0, 1)])
    u = np.zeros((2*n, len(ix)), complex)
    u[ix, np.arange(len(ix))] = 1
    moments = [u[ix]]
    first, second = u, (b @ u)/bound
    moments.append(second[ix])
    for _ in range(2, 41):
        first, second = second, (2/bound)*(b @ second)-first
        moments.append(second[ix])
    return np.stack(moments).reshape(41, -1)


def observe(b, homes, pairs, bound, ticks):
    if not (len(ticks) == 3 and all(0 < 2*tick*bound <= .44 for tick in ticks)):
        raise ValueError("Need short local exposures")
    table = kernels(b, homes, bound)
    data = {}
    for x, tick in enumerate(ticks):
        n = np.arange(41)
        coeff = jv(n, bound*tick*np.arange(1, 30, 2)[:, None])*(-1j)**n
        coeff[:, 1:] *= 2
        u = (coeff @ table).reshape(15, 3, 2, 2, 3, 2, 2)[:, x]
        a = u[:, :, :, x]
        y = 2*np.sum(a[:, 0].conj()*a[:, 1], axis=(1, 3)).imag
        tilt = (y[:, 1]-y[:, 0])/4
        split = {}
        for (src, dest), (i, j, phase) in pairs.items():
            if src != x:
                continue
            product = a[:, :, :, :, i].conj()*u[:, :, :, dest, :, j]
            change = -(phase*np.sum(product, axis=(1, 2))).imag
            split[homes[dest]] = tuple(((change[:, 0]-change[:, 1])/2).tolist())
        # Only selected edges are observed. Do not assign the other contacts
        # to a failure of coherence.
        data[homes[x]] = Record(tuple(tilt.tolist()), split, ())
    return data


def comparison(level, repair=Repair(), radius=ERROR, magnitude=2):
    g = load_sphere(level)
    t = hopping(g)
    homes = addresses(g)
    calibration, pairs = axes(t, homes)
    b = Law().matter(t, "weak", np.full(g["n"], magnitude))
    bound = sqrt(strengths(magnitude)[4]**2+transport_bounds(t).norm_squared)

    def measure(signs, sites, j):
        d = rates(g, homes, repair, signs, sites, magnitude)
        if min(d) <= 0:
            raise ValueError("Rate reversal outside this experiment")
        w = diags(np.tile(d.repeat(2), 2))
        active = ((w @ b + b @ w)/2).tocsr()
        ticks = tuple(tick*2/magnitude for tick in TICKS[j:]+TICKS[:j])
        reports = observe(active, homes, pairs, bound*max(d), ticks)
        return {"source_signs": signs, "source_homes": tuple(homes[k] for k in sites),
                "emitter_ticks": ticks, "reports": reports,
                "comparison": compare(calibration, reports, 2*radius, homes)}

    return dict(sequence(measure), rule=repair, level=level, homes=homes, radius=radius,
                counter=magnitude,
                contacts=calibration.tolist(), sha256=PINS["levels"][str(level)]["archive"])
