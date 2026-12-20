"""Forecast one remote reading using only the first twenty reports."""

import numpy as np
from scipy.special import softmax

from ...chime import sphere
from ..field_forecast import signs
from ..field_return import survey
from .apparatus import apparatus, layout

CUT = 20
MARKS = np.array([25, 27, 29, 31])
LAST = int(MARKS[-1])


def drive(grid, prefix):
    """Known gains, then mean gains under continued fair allocation."""
    if prefix.shape != (grid.n, CUT, 3):
        raise ValueError('wrong disclosure')
    first = prefix[grid.pair[:, 0], :, grid.slot[:, 0]].astype(int).T
    # The final zero row lets survey.predict read the last incoming loop.
    gains = np.zeros((LAST, len(grid.pair)))
    gains[:CUT] = first//3 % 3 - first//27
    loads = (prefix[:, -1, 2]//3 % 3).astype(float)
    for row in gains[CUT:-1]:
        for edges in grid.visits:
            i, j = grid.pair[edges].T
            row[edges] = (loads[j] - loads[i])/2
            loads[i] = loads[j] = (loads[i] + loads[j])/2
    return gains


def prediction(grid, angle, gains, target):
    loops, closes = survey.predict(grid, angle, gains)
    # The opening at label t sees the result of t-1 updates.
    opening = np.zeros_like(closes)
    opening[1:] = closes[:-1]
    return np.column_stack((loops[:, target.corners].reshape(LAST, -1), opening[:, target.internal]))


def readings(tape, target):
    sel = MARKS - 1
    loops = tape['rate'][sel][:, target.corners].reshape(len(sel), -1)
    electric = (tape['lo'][sel][:, target.internal] + tape['hi'][sel][:, target.internal])/2
    return np.column_stack((loops, electric))


def trials(info, tape):
    """Plus and minus in public order. Only the grader receives the selected sign."""
    grid = layout(info)
    angles, even = signs.first(info, tape)
    words = sphere._codes(info).reshape(grid.n, -1, 3)
    gains = drive(grid, words[:, :CUT].copy())
    patches = apparatus()[1]
    for source, target in zip(patches, reversed(patches), strict=True):
        options = survey.orientations(angles, even, source.internal)
        if options is None:
            yield None
            continue
        plus, minus, actual = options
        means = np.stack([prediction(grid, x, gains, target) for x in (plus, minus)])
        np.testing.assert_array_equal(means[0, :8], means[1, :8])
        np.testing.assert_array_equal(means[0, :9, 64:], means[1, :9, 64:])
        yield means, readings(tape, target), actual


def probabilities(pred, y):
    """One unlabeled query. The divisor is fixed before seeing the reading."""
    if pred.shape != (2, 4, 99) or y.shape != (99,) or not np.isfinite(y).all():
        raise ValueError('wrong panel')
    scale = max(1., np.linalg.norm(pred[0] - pred[1])/np.sqrt(3))
    return softmax(-np.sum((pred-y)**2, axis=-1)/(6*scale), axis=None)
