"""Calculate finite records on the two contacts, with no stationary charge."""

import numpy as np
from scipy.special import jv

from .....reciprocal_seam_v6.geometry import load_sphere
from ....conversion import times
from ...law import hopping
from ..contact import panel
from ..lapse.path import HOMES
from ..timing.reader import overlap
from .reader import Record, opposite, pair, read


TICKS = (.00124, .00138, .00151)
ERROR = 1e-12


def wiring():
    # The open path has no loop phase. Fix the two neighbouring phase axes.
    t = panel(hopping(load_sphere(1)), HOMES, 1)
    if np.max(abs(t-t.conj().T)) > 1e-12 or abs(t[0, 2]) > 1e-14:
        raise ValueError("Unexpected path")
    w = abs(t)
    np.fill_diagonal(w, np.diag(t).real)
    return (w+w.T)/2


def source_vector(signs, sites=(0, 0, 0, 0)):
    """The source alone with specified X occupations."""
    if (len(signs) != 4 or len(sites) != 4 or any(s not in (-1, 1) for s in signs)
            or any(x not in range(3) for x in sites)):
        raise ValueError("Expected four source occupations")
    source = np.ones(1)
    for x, s in zip(sites, signs, strict=True):
        a = np.zeros(6)
        a[2*x:2*x+2] = [1., s]
        source = np.kron(source, a)
    return source/4


def prepare(signs, sites=(0, 0, 0, 0)):
    """The three columns launch the probe at three homes."""
    return np.kron(source_vector(signs, sites)[:, None], np.eye(6)[:, ::2])


def propagate(h, start, ticks):
    """Real Chebyshev recurrence. Each reader has its own sampling times."""
    norm = float(abs(h).sum(axis=1).max())
    if not (len(ticks) == 3 and all(0 < 2*t*norm <= .3 for t in ticks)):
        raise ValueError("Need three local ticks on the short branch")
    a = h/norm
    terms = [start, a @ start]
    for _ in range(2, 41):
        terms.append(2*(a @ terms[-1])-terms[-2])
    stack = np.stack(terms).reshape(41, -1)
    for tick in ticks:
        n = np.arange(41)
        coeff = jv(n, norm*tick*np.arange(1, 41)[:, None])*(-1j)**n
        coeff[:, 1:] *= 2
        yield (coeff @ stack).reshape(40, -1, 3, 2, 3)


def record(t, h, start, ticks=TICKS):
    """Only occupations at the reading home. Crosses use opposite split launches."""
    records = {}
    for x, u in enumerate(propagate(h, start, ticks)):
        a = u[:, :, x, :, x]
        tilt = -2*np.sum(a[:, :, 0].conj()*a[:, :, 1], axis=1).imag
        home = np.sum(abs(a)**2, axis=(1, 2))
        split = {}
        for y in range(3):
            if x == y or not t[x, y]:
                continue
            b = u[:, :, x, :, y]
            # Half the difference of home probabilities for (x +/- i y)/sqrt(2).
            contrast = -np.sum(a.conj()*b, axis=(1, 2)).imag
            split[HOMES[y]] = tuple(contrast[:29:2].tolist())
        records[HOMES[x]] = Record(tuple(tilt[:29:2].tolist()), split, tuple(home[1::2].tolist()))
    return records


def compare(t, reports, error, homes=HOMES):
    x, a, c = homes
    middle, end = (read(reports[y], error) for y in (a, c))
    scale, ca = pair(middle.contact[c], end.contact[a], t[1, 2])
    forecast = opposite(middle.contact[x], scale, t[0, 1])
    first = read(reports[x], error)
    overlap(forecast, first.contact[a])
    check, ax = pair(first.contact[a], middle.contact[x], t[0, 1])
    overlap(scale, check)
    return {"mixing_from_far_edge": scale, "prediction_at_zero": forecast,
            "read_at_zero": first.contact[a], "middle_over_zero": ax,
            "far_over_zero": times(ca, ax),
            "responses": dict(zip(homes, (first, middle, end), strict=True))}


def trial(t, h, signs, sites=(0, 0, 0, 0), ticks=TICKS, radius=ERROR):
    reports = record(t, h, prepare(signs, sites), ticks)
    return {"source_signs": signs, "source_homes": tuple(HOMES[x] for x in sites),
            "emitter_ticks": ticks, "radius": radius, "reports": reports,
            "comparison": compare(t, reports, 2*radius)}
