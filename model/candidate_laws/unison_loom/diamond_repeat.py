"""Repeated two-way sign imports and a range-free bound for two comoving clocks."""
import json
from fractions import Fraction
from math import log1p

import numpy as np

from ..unison.versions import THETA
from . import clock_fit as cf, diamond_launch, journal_range
from .diamonds import order
from .latency import packet
from .remote_trips import HERE, KEYS


def search(signs, d):
    # Select on measurement availability and import lags alone.
    # Both endpoints must still be active at both predicted arrivals.
    n, homes = signs.shape
    i, j = np.triu_indices(homes, 1)
    lag = d[i, j]
    labels = np.arange(1, n+1)[:, None]
    seen = (signs[:, i] != 0) & (signs[:, j] != 0) & (labels+lag <= n)
    first = seen.argmax(0)+1
    last = n-seen[::-1].argmax(0)
    valid = (seen.sum(0) >= 2) & (lag > 1)
    a = np.flatnonzero(valid)
    bound = np.log1p(1/(lag[a]-1))/(last[a]-first[a])
    m = a[bound.argmin()]
    return [int(i[m]), int(j[m])], [int(first[m]), int(last[m])], int(lag[m])


def minimum_wait(s, k, fixed):
    """Minimum receive-side wait for the trial expansion, certified by rationals."""
    # q^13 = 9/11. Use a narrow rational enclosure, checked before use.
    low = Fraction(984682320249, 10**12)
    high = low + Fraction(1, 10**12)
    if not low**13 < Fraction(9, 11) < high**13:
        raise ArithmeticError('invalid expansion enclosure')
    for w in range(k):
        a, b = k-1-w, k-w if fixed else k
        # The bin intervals intersect iff 1-q^a < q^s (1-q^b).
        if 1-low**a < low**s * (1-high**b):
            return w
        if 1-high**a < high**s * (1-low**b):
            raise ArithmeticError('inconclusive comparison')
    raise ArithmeticError('no overlap')


def run(key):
    info, tape, signs, *_ = packet(key)
    book = json.loads((HERE/'manifest.json').read_bytes())
    digest = book[key]['receipts'][0]['active_sha256']
    chain = journal_range.active_chain(info, tape, signs, digest)
    homes, launches, k = search(signs, order(key)[1]['parents'])
    rows = cf.observations(key, book, stop=len(signs))
    p = np.zeros_like(signs, dtype=float)
    p[rows['write']-1, rows['end']] = cf.plus(rows, rows['age']*THETA)
    readings = []
    for w in launches:
        for i, j in (homes, homes[::-1]):
            sign = int(signs[w-1, i])
            if not 0 < p[w-1, i] < 1:
                raise ValueError('no two-way alternative')
            lag = diamond_launch.first(w, i, sign, *chain, target=j)
            if lag[j] != k:
                raise ValueError('arrival disagrees with parent path')
            readings.append(dict(home=i, label=w, sign=sign, target=j,
                                 unchanged_through=w+k-1, first_changed=w+k))
    s = launches[1]-launches[0]
    return dict(homes=homes, launches=launches, gap=k, readings=readings,
                minimum_variable_wait=minimum_wait(s, k, False),
                minimum_fixed_wait=minimum_wait(s, k, True),
                mean_rate_cap=log1p(1/s)/(k-1),
                common_rate_cap=log1p(1/(k-1))/s)


if __name__ == '__main__':
    data = {key: run(key) for key in KEYS}
    (HERE/'diamond_repeat.json').write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    for key, row in data.items():
        print(key, row['homes'], row['launches'], row['gap'],
              row['mean_rate_cap'], row['common_rate_cap'])
