"""Two independent date readers. No launch times, simulator seed or validation counts enter."""

from itertools import permutations

import numpy as np
from scipy.spatial import cKDTree

from . import ordinary as a
from . import spectrum as s
from .records import EXTRA, SIGNAL_UNIT, TRIALS


def wrapped(x):
    return (x+np.pi) % (2*np.pi)-np.pi


def radius(n=TRIALS):
    # Hoeffding on the raw binary fraction plus discretization and numerical allowance.
    side = 55*np.sqrt(np.log(2*a.QUESTIONS/a.FAIL)/(2*n)) + .5/SIGNAL_UNIT + 1e-8
    return np.sqrt(2)*side + s.LEAK


def phase(counts):
    x = 55*(np.asarray(counts)/TRIALS-.5)
    z = x[..., 0]+1j*x[..., 1]
    if (abs(z) <= radius()).any():
        raise ValueError("An unresolved quadrature pair admits zero")
    return np.angle(z), np.arcsin(radius()/abs(z))


def measured(offset, reference):
    angle, err = phase(reference)
    refs = np.array(s.REFERENCES[offset])
    correction = wrapped(angle[1]-angle[0]-EXTRA*refs)
    bound = err.sum(axis=0)
    # The isolation test allows 5.1e-8 about each input centre.
    # This inequality forbids crossing the wrap within that band.
    assert (5.1e-8*EXTRA+bound < np.pi).all()
    assert (abs(correction) <= 5.1e-8*EXTRA+bound).all()
    return refs+correction/EXTRA, bound/EXTRA


def spectral_dates(offset, reference, tagged):
    freq, uncertainty = measured(offset, reference)
    initial, base_err = phase(reference[0])
    observed, err = phase(tagged)
    ns = np.arange(a.PERIOD)[:, None]
    error = abs(wrapped(observed-initial-ns*freq))
    bound = err+base_err+ns*uncertainty
    return np.flatnonzero((error <= bound).all(axis=1)).tolist()


def separation(table):
    """Minimum Euclidean separation and a bound for one nearest-template decision."""
    bank = table.reshape(-1, 12)
    d, _ = cKDTree(bank).query(bank, k=2, p=2)
    gap = d[:, 1].min()
    # Conditional on the true case, an error requires crossing a bisecting plane.
    # Account for the difference between calibrated and simulated probabilities.
    margin = gap/2-np.sqrt(12)*1e-8
    bound = (len(bank)-1)*np.exp(-2*a.WATCH_N*margin**2)
    return float(gap), float(bound)


def scaling(x, dx, y, dy, limit=1000):
    """Surviving ranges of one positive scale factor, allowing either sign and every wrap."""
    allowed = np.array([[0., float(limit)]])
    for a0, da, b0, db in zip(abs(x), dx, abs(y), dy, strict=True):
        assert a0 > da and b0 > db
        cycles = np.arange(2+int((limit*(a0+da)+b0+db)/(2*np.pi)))
        centre = (cycles[:, None]*2*np.pi+np.array([-b0, b0])).ravel()
        lo = (centre-db)/(a0+da)
        hi = (centre+db)/(a0-da)
        left = np.maximum(allowed[:, :1], lo)
        right = np.minimum(allowed[:, 1:], hi)
        ok = left <= right
        if not ok.any():
            return []
        allowed = np.column_stack((left[ok], right[ok]))
    return allowed.tolist()


def matchings(x, dx, y, dy):
    """Also allow an arbitrary identification of the four observed gaps."""
    return [p for p in permutations(range(4)) if
            scaling(x, dx, y[list(p)], dy[list(p)])]
