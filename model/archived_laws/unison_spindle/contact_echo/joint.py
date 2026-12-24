"""Can different trips account for all the evidence at the two stations?"""

import numpy as np

from ..registration import fresh
from . import meters

WIDTH = 10
WORDS = np.arange(2**WIDTH)[:, None] >> np.arange(WIDTH) & 1
ERROR = 1.e-7


def event(p, q):
    """Compress up to ten readings to a binary comparison, without using any of them."""
    ids = np.argsort(-abs(p-q), kind='stable')[:WIDTH]
    words = WORDS[:2**len(ids), :len(ids)]
    if not len(ids):
        return ids, np.zeros(1, bool), 0., 0.

    def law(a):
        if not np.isfinite(a).all() or a.min() < -1.e-9 or a.max() > 1+1.e-9:
            raise ValueError('invalid sign probability')
        v = np.clip(a[ids], 0., 1.)
        return np.where(words, v, 1-v).prod(axis=1)

    alt, null = law(p), law(q)
    win = alt > null
    return ids, win, float(null[win].sum()), float(alt[win].sum())


def factors(q, p):
    """One unit of expectation when either station follows its null distribution."""
    a, b = np.asarray([0., 1.])[:, None]-np.asarray(q)
    product = np.outer([a[0], b[0]], [a[1], b[1]])
    x, y = p
    weights = np.outer([1-x, x], [1-y, y])
    # Choose the stake entirely from the projected four probabilities.
    high = min(16., .99/max(1.e-10, -float(product.min())))
    low = 0.
    for _ in range(32):
        mid = (low+high)/2
        if np.sum(weights*product/(1+mid*product)) > 0.:
            low = mid
        else:
            high = mid
    # The null sign probabilities may each move by ERROR. Coupling
    # bounds the induced change in either event probability by WIDTH*ERROR.
    return (1+low*product)/(1+low*WIDTH*ERROR)


def design(selected, p, q, count):
    """Disjoint readout indices, one table per trip including missing sides."""
    if len(selected) != len(p) or len(p) != len(q):
        raise ValueError('incomplete trip probabilities')
    if not np.isin(selected, np.arange(2*count)).all():
        raise ValueError('unknown station')
    rows = []
    for i in range(count):
        detectors, stop, running = [], [], []
        for j in (2*i, 2*i+1):
            ids = np.flatnonzero(selected == j)
            take, event_map, a, b = event(p[ids], q[ids])
            detectors.append((ids[take], event_map))
            stop.append(a)
            running.append(b)
        table = factors(stop, running) if all(len(d[0]) for d in detectors) else np.ones((2, 2))
        rows.append((detectors, table))
    return rows


def score(rows, bits):
    out = []
    for detectors, table in rows:
        result = []
        for ids, event_map in detectors:
            code = int(bits[ids]@(1 << np.arange(len(ids))))
            result.append(int(event_map[code]))
        out.append((int(all(len(d[0]) for d in detectors)), np.log(table[tuple(result)])))
    return np.array(out, float).reshape(-1, 2)


def predictions(data):
    reports = {}
    for j, arm in enumerate(fresh.ARMS):
        for name, column in (('stopped', 0), ('enclosed', 0), ('deferred', -1)):
            if column == -1 and arm == 'loom':
                continue
            use = data['complete'] if name == 'enclosed' else slice(None)
            rows = design(data['selected'][use], data['forecast'][use, j],
                          data['native'][use, column, j], len(data['span']))
            reports[f'{arm}_{name}'] = (rows, use, j)
    return reports


def bound(samples):
    """Lower confidence bound on the number of exceptions to the trip null."""
    tested, logs = samples.T
    positive = np.sort(logs[logs > 0])[::-1]
    margins = logs.sum()-np.r_[0., positive.cumsum()]
    keep = int(np.sum(margins > np.log(1/meters.RISK)+1.e-6))
    return dict(pairs=len(logs), two_readers=int(tested.sum()), log_e=float(logs.sum()),
                minimum_exceptions=keep)
