"""One statistical unit per booking, across four queries in isolation."""

import math

import numpy as np
from scipy.special import ndtr

from .signal import CUT, MARKS, probabilities

LIMIT = math.log(600)


def calls(values, correct):
    """Split credit evenly across exact ties at the maximum."""
    best = values == values.max(-1, keepdims=True)
    count = best.sum(-1)
    right = np.take_along_axis(best, correct[..., None], axis=-1)[..., 0]
    return (right/count).sum(axis=0), int((count > 1).sum())


def score(rows, *, crossed=False):
    """Each row contains two forecasts, four readings and one hidden sign."""
    n = len(rows)
    pred, observed, truth = zip(*rows, strict=True)
    p = []
    ceilings = []
    for i, held in enumerate(observed):
        means = pred[(i+int(crossed)) % n]
        early = means[:, :CUT]
        ceilings.append(ndtr(np.linalg.norm(early[0]-early[1])/math.sqrt(12)))
        p.append([probabilities(means[:, MARKS-1], y) for y in held])

    p = np.array(p)
    polarity = p.sum(axis=3)
    mark = p.sum(axis=2)
    i, j = np.indices((n, 4))
    bit = (np.array(truth)[i] < 0).astype(int)
    sign, ts = calls(polarity, bit)
    label, tl = calls(mark, j)
    joint, tj = calls(p.reshape(n, 4, 8), 4*bit+j)
    # Take the log only after averaging over the four dependent queries.
    sign_log = np.log(2*polarity[i, j, bit].mean(axis=1)).sum()
    label_log = np.log(4*mark[i, j, j].mean(axis=1)).sum()
    result = dict(bookings=n, sign=sign.tolist(), label=label.tolist(), joint=joint.tolist(),
                  ties=[ts, tl, tj], sign_log=round(float(sign_log), 6),
                  label_log=round(float(label_log), 6))
    if not crossed:
        early = float(np.mean(ceilings))
        advantage = sign.sum()/(4*n)-early-math.sqrt(LIMIT/(2*n))
        result.update(early_ceiling=round(early, 8), lower_advantage=round(float(advantage), 8))
    return result
