"""Cut, material and route comparisons on the five independent guides."""

from math import pi
from operator import index

import numpy as np
from scipy.linalg import expm

from ... import charts
from ..charged_ring import spin
from .bank import settings
from .release import Release


def returns():
    """Two controlled commands, with the other arm idle in each comparison."""
    total = sum(charts.booked_generators())
    material = expm(.5j*pi*total)
    spatial = spin.compare_orders()
    return material, spatial


def signs(u):
    v = np.diag(np.sign(np.diag(u).real))
    if np.linalg.norm(u-v) > 1e-10 or not np.all(abs(np.diag(v)) == 1):
        raise ValueError("No definite sign on each input")
    return np.diag(v).astype(int)


def census():
    material, spatial = map(signs, returns())
    if len(set(spatial)) != 1:
        raise ValueError("Route output depends on the spin input")
    rows = []
    for i, b in enumerate(material, 1):
        s = Release(stock=i, fork=True)
        rows.append((s.q, int(b), int(spatial[0]), settings(s)[1][0]))
    return rows


def compare(rows, changes):
    """Report the shared signs and a floor for the excess work, allowing holes."""
    q = 0
    b = r = 1
    cost = 0.
    for (charge, material, spatial, d), n in zip(rows, changes, strict=True):
        k = index(n)
        q += charge*k
        b *= material**(k % 2)
        r *= spatial**(k % 2)
        cost += abs(k)*d
    return dict(records=(q, b, r), floor=cost)


def alternatives():
    rows = census()
    tests = dict(lower=(0, 0, 0, 0, 1), colours=(-1, -1, -1, 0, 0),
                 with_neutral=(-1, -1, -1, 1, 0), neutral=(0, 0, 0, 1, 0),
                 tied=(0, 0, 0, 2, 1))
    return dict(inputs=rows, comparisons={k: compare(rows, v) for k, v in tests.items()})
