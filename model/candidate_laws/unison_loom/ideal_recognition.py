"""When can each of the two Loom meters distinguish the two calibrated means?"""
import json

import numpy as np
from scipy.special import ndtr, ndtri

from . import delay_chart, delay_horizon, delay_readings
from .latency import packet

WINDOW = delay_readings.WINDOW


def support(B, meter):
    """First label allowed by the local update, counting from one."""
    corners, seams, distance = delay_readings.groups(B)
    if meter == 'loops':
        use = corners
    elif meter == 'electric':
        use = np.array([(B[row] != 0).any(axis=0) for row in seams])
    else:
        raise ValueError('unknown detector')
    touched = [(B[B[:, a] != 0] != 0).any(axis=0) for a in range(12)]
    return np.array([[1+int(distance[a][:, b].min()) for b in use] for a in touched])


def deadline(gap, accuracy=.95):
    """First prefix whose two-Gaussian classification probability reaches accuracy."""
    if not .5 < accuracy < 1:
        raise ValueError('need an accuracy above chance and below one')
    return (np.cumsum(gap**2, axis=-1) < ndtri(accuracy)**2).sum(axis=-1)+1


def classify(gap, reading, when):
    """Likelihood signs on the frozen menu, leaving unreached deadlines undecided."""
    score = np.cumsum(gap*reading, axis=-1)
    ix = np.minimum(when, score.shape[-1])-1
    signed = np.take_along_axis(score, ix[..., None], axis=-1)[..., 0]
    return np.where(when <= score.shape[-1], np.sign(signed), 0)


def panel(db, meter, B):
    items = [q for k in delay_readings.KEYS[4:] for q in db[k]['questions']]
    def field(name):
        return np.array([[d[name] for d in q[meter]] for q in items])
    x, g = field('reading'), field('half_gap')
    widths = 5.e-9
    when = deadline(g)
    if (np.any(deadline(abs(g)+widths) != when) or
            np.any(deadline(np.maximum(abs(g)-widths, 0.)) != when)):
        raise ValueError('ambiguous recognition label')
    truth = 2*np.array([q['truth'] for q in items])[:, None]-1
    # Both g and x have been rounded. Bound the total error in the score
    # through every resolved prefix without assuming cancellation.
    idx = np.minimum(when, WINDOW)[..., None]-1
    error = widths*(abs(g)+abs(x)+widths)
    margin = abs(np.cumsum(g*x, axis=-1))-np.cumsum(error, axis=-1)
    small = np.take_along_axis(margin, idx, axis=-1)[..., 0] <= 0
    if np.any(small & (when <= WINDOW)):
        raise ValueError('ambiguous recognition sign')
    signed = classify(g, x, when)*truth
    actual = delay_chart.table(db, meter)[0]
    first = np.tile(support(B, meter), (4, 1))
    steps = np.arange(WINDOW)
    if np.any(g[steps < first[..., None]-1]):
        raise ValueError('response outside update cone')
    distances = np.tile(delay_readings.groups(B)[2][:12, :12], (4, 1))
    info = np.sqrt(np.cumsum((abs(g)+widths)**2, axis=-1))
    earliest = np.take_along_axis(info, first[..., None]-1, axis=-1)[..., 0]
    result = {}
    for d in (0, 4, 8, 12):
        use = distances == d
        at = np.unique(first[use]).item()
        finite = when[use] <= WINDOW
        done = actual[use] <= WINDOW
        result[d] = dict(n=int(use.sum()), first=at, best_at_first=float(ndtr(earliest[use].max())),
                         extra=np.percentile(when[use][finite]-at, [0, 50, 100]).tolist(),
                         correct=int((signed[use] > 0).sum()), wrong=int((signed[use] < 0).sum()),
                         missed=int((~finite).sum()), primary_missed=int((~done).sum()),
                         primary_extra=float(np.median(actual[use][done]-at)))
    return dict(shells=result, witness=delay_horizon.witness(when))


def run():
    db = json.loads((delay_readings.HERE/'delay_readings.json').read_bytes())
    B = packet('L2-6093')[-1]
    return {meter: panel(db, meter, B) for meter in ['loops', 'electric']}


if __name__ == '__main__':
    print(json.dumps(run(), allow_nan=False, indent=2))
