"""Only counted arrivals enter the moving estimate. The central line is withheld."""

from itertools import product
from math import acos, pi, sin, sqrt

import numpy as np


def branches(pair, error):
    p, q = pair
    if not error < min(p, q) <= max(p, q) <= 1:
        raise ValueError("Unresolved transfer")
    low = (q-error)/(4*(p+error))
    high = (q+error)/(4*(p-error))
    if not 0 < low < high < 1:
        raise ValueError("Unresolved second count")
    a, b = acos(sqrt(high)), acos(sqrt(low))
    return (a, b), (pi-b, pi-a)


def motion(table, error=1e-10):
    """Fit the two squared pitches 2 and 6 on the one-count band (0, pi)."""
    table = np.asarray(table, dtype=float)
    if table.shape != (2, 2) or not 0 < error < 1:
        raise ValueError("Use both counts for both launches")
    fits = []
    for x, y in product(*(branches(row, error) for row in table)):
        d2 = ((3*x[0]**2-y[1]**2)/2, (3*x[1]**2-y[0]**2)/2)
        g2 = ((y[0]**2-x[1]**2)/4, (y[1]**2-x[0]**2)/4)
        if d2[1] < 0 or g2[0] <= 0:
            continue
        def accepts(k, w, p):
            a, b = w
            low = k*g2[0]*(sin(b)/b)**2
            high = k*g2[1]*(sin(a)/a)**2
            return low-error <= p <= high+error
        if accepts(2, x, table[0, 0]) and accepts(6, y, table[1, 0]):
            d = sqrt(max(0., d2[0])), sqrt(d2[1])
            fits.append(dict(offset=d, speed=tuple(map(sqrt, g2)),
                             inertia=(d[0]/g2[1], d[1]/g2[0]), bands=(x, y)))
    if len(fits) != 1:
        raise ValueError("Require one fit to both transfer strengths")
    return fits[0]
