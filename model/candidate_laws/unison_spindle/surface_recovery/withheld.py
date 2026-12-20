"""What do electric readings and the separately hidden load histories say?"""

import numpy as np
from scipy.linalg import solve_triangular
from scipy.sparse import csr_matrix
from scipy.stats import chi2

from . import support


def triangles(surface):
    """Orient the three contacts cyclically, using recovered loop signs only."""
    s = surface
    w = np.zeros((len(s.faces), len(s.contact)), int)
    for k, (a, b, c) in enumerate(s.faces):
        for x, y in ((a, b), (b, c), (c, a)):
            e = s.contact[min(x, y), max(x, y)]
            w[k, e] = s.orientation[x]*s.signs[x, e]
    if np.any((csr_matrix(w)@s.signs.T) != 0):
        raise ValueError('loop does not cancel')
    return w


def correspondence(prediction, actual):
    """Each triangle has two orientations. Resolve one-to-one names from changes."""
    if prediction.shape != actual.shape or prediction.dtype != actual.dtype:
        raise ValueError('incompatible load comparisons')
    book = {}
    for j, column in enumerate(prediction.T):
        for sign in (-1, 1):
            key = (column*sign).tobytes()
            book[key] = (j, sign) if key not in book else None
    choices = [book.get(col.tobytes()) for col in actual.T]
    if None in choices or len({v[0] for v in choices}) != prediction.shape[1]:
        raise ValueError('unresolved home or orientation')
    return np.array(choices).T


def distribution(statistic, df):
    tail = 2*min(chi2.cdf(statistic, df), chi2.sf(statistic, df))
    return dict(chi2=float(statistic), df=df, passes=bool(tail >= .001))


def force_test(x, same, delayed, surface):
    """Use all signed connections and their inferred degrees. Keep the electric resolution."""
    vx, vz = support.variances(4)
    predicted = (2/surface.degree[:, None])*surface.signs
    lower = np.linalg.cholesky(vx*np.eye(predicted.shape[1])+vz*predicted.T@predicted)

    def compare(z):
        whitened = solve_triangular(lower, (x-z@predicted).T, lower=True)
        return distribution((whitened**2).sum(), whitened.size)

    return dict(current=compare(same), delayed=compare(delayed),
                permuted=compare(np.roll(same, 1, axis=1)))


def charge_test(readings, charge, earlier):
    """Test unit response versus zero and a delayed mean, using closes only."""
    def measure(target):
        weight = (target*target).sum(axis=0)
        if np.any(weight == 0):
            raise ValueError('a home without charge contrast')
        gain = (target*(readings-charge+target)).sum(axis=0)/weight
        sd = 3/np.sqrt(weight)
        return dict(positive=int((gain > 6*sd).sum()), unit=int((abs(gain-1) <= 6*sd).sum()),
                    min_score=float((gain/sd).min()), largest_unit_error=float((abs(gain-1)/sd).max()),
                    totals=[int(weight.min()), int(weight.max())])
    return dict(level=measure(charge), increment=measure(charge-earlier))
