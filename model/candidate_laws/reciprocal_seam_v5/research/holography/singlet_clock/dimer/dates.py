"""Read local return counts from the two neutral preparations, without flight outcomes."""

from functools import lru_cache

import numpy as np

from . import guides

LAST = 360
COPIES = 2**24
LIMIT = 20_000
# Two-sided Hoeffding, then a union bound. Allow 1e-6 for numerical rounding.
ERROR = np.sqrt(np.log(2*LIMIT/.01)/(2*COPIES))+1e-6


@lru_cache(maxsize=2)
def signatures(guide):
    # Independent reference exponential, including the reversed launch for Q.
    # With all charges zero, exchanging vacancies and singles preserves the walk.
    n = len(guide.homes)
    m = len(guide.groups)
    p, q = (guides.velocity.Release(guide.ranks, launch=i).placements(m*LAST)[::m]
            for i in (0, n-1))
    return p, q.reshape(LAST+1, -1, 2).sum(axis=2), q[:, -1]


def candidates(law, counts):
    err = np.abs(law-np.array(counts)/COPIES)
    return err <= ERROR if err.ndim == 1 else err.max(axis=1) <= ERROR


def decode(guide, report):
    p, q, extra = signatures(guide)
    a = candidates(p, report["home"])
    b = candidates(q, report["contact"])
    return tuple(tuple(np.flatnonzero(m).tolist()) for m in
                 (a, b, b & candidates(extra, report["end"])))


def read(guide, report):
    a, _, b = decode(guide, report)
    if a != b or len(a) != 1:
        raise ValueError(f"unresolved clock readings {a}, {b}")
    return a[0]
