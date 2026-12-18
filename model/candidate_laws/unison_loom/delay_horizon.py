"""What if every Loom detector has its own modular rate and even the opposite pairs are unknown?"""
import json
from math import log, pi

import numpy as np

from . import delay_chart, delay_rank
from .delay_readings import HERE, WINDOW


def witness(labels, opposite=None):
    """Find a common early and late interval using only resolved decisions."""
    if labels.ndim != 2 or labels.shape[1] != 12 or not np.all(
            (labels == np.rint(labels)) & (1 <= labels) & (labels <= WINDOW+1)):
        raise ValueError('need twelve columns and one censoring value')
    ids = np.arange(12)
    if opposite is not None and (sorted(opposite) != list(ids) or (opposite == ids).any()
                                 or not np.array_equal(opposite[opposite], ids)):
        raise ValueError('invalid opposite pairs')
    best = None
    for b in range(2, WINDOW+1):
        late = (labels >= b) & (labels <= WINDOW)
        together = late.T.astype(int) @ late
        if opposite is None:
            # Seven late detectors include a pair under every matching.
            usable = late.sum(axis=1) >= 7
            partners = np.triu_indices(12, 1)
        else:
            usable = (late & late[:, opposite]).any(axis=1)
            partners = (ids, opposite)
        if not usable.any() or not together[partners].all():
            continue
        times = np.where(usable[:, None], labels, WINDOW+1)
        rows = times.argmin(axis=0)
        a = int(times[rows, ids].max())
        if a < b and (best is None or b-a > best['gap']):
            best = dict(early=a, late=b, gap=b-a, rows=rows.tolist())
    return best


def panel(labels, opposite):
    # Reversal of the resolved labels turns a growing exponential into
    # a decaying one. Unresolved labels cannot witness either comparison.
    reverse = np.where(labels <= WINDOW, WINDOW+1-labels, WINDOW+1)
    return dict(paired=witness(labels, opposite), unknown=witness(labels),
                reversed_unknown=witness(reverse))


def bounds(gap, theta):
    if theta <= 0 or gap <= 0:
        raise ValueError('positive phase floor and label gap required')
    scale = log(4)*log(3)/(2*pi)
    return dict(error=max(0., (gap-scale/theta)/2), phase_if_exact=scale/gap)


def run():
    db = json.loads((HERE/'delay_readings.json').read_bytes())
    u, _, _ = delay_rank.recover(delay_chart.table(db, 'loops')[0][:24])
    opp = u.argmin(axis=1)
    result = {}
    for meter in ('loops', 'electric'):
        for stat in ('observed', 'odds', 'template'):
            y = delay_chart.table(db, meter, stat)[0]
            options = panel(y, opp)
            gaps = [p and p['gap'] for p in (witness(h) for h in np.split(y, 4))]
            result[meter+'_'+stat] = dict(**options, separate=gaps,
                                          bound=bounds(options['unknown']['gap'], .454))
    return result


if __name__ == '__main__':
    print(json.dumps(run(), allow_nan=False, indent=2))
