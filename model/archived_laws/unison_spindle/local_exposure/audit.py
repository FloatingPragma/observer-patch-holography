"""Rebuild the held readings and transport all hands on a fixed sample."""

import numpy as np

from ...chime import sphere
from ...unison_loom import reader
from ..registration import replay
from . import hands, stations


def meters(info, tape, chosen, covariance, pairs):
    """Use upper transaction words, the ring lists and direct endpoint differences."""
    grid = reader.layout(info)
    words = sphere._codes(info).reshape(grid.n, -1, 3).astype(int)
    right = words[grid.pair[:, 1], :, grid.slot[:, 1]].T
    f = right//27-right//3 % 3
    c = np.zeros((len(grid.pair), grid.corners))
    for corners, ids, reversed_ in grid.rings:
        c[ids, corners[:, None]] = np.where(reversed_, -2., 2.)/ids.shape[1]
    cols = np.array([np.flatnonzero((grid.pair == i).any(axis=1)) for i in chosen])
    expected = (39/25)*c[cols]@c[cols].transpose(0, 2, 1)
    np.testing.assert_allclose(covariance, expected, rtol=0., atol=1.e-12)
    z = (2*tape['rate'][:23, :, 1]-3*tape['rate'][:23, :, 3])/5
    loop = (z@c.T)[:, cols]
    mean = (tape['lo']+tape['hi'])/2
    x = f[1:-1] + mean[1:-1] - mean[2:]
    y = f[1:] + tape['close'][:-1] - tape['close'][1:]
    error = 0.
    for (design, order), readings in pairs.items():
        spans = stations.intervals(*stations.DESIGNS[design], order)
        for j, (a, b) in enumerate(spans):
            check = np.stack([x[a:b].sum(0)[cols], y[a:b].sum(0)[cols],
                              loop[a+1:b+1].mean(0)], axis=1)
            error = max(error, float(abs(readings[:, j]-check).max()))
    if not error < 1.e-10:
        raise ArithmeticError('different boundary or force')
    return error


def phases(info, contrast, signs, angular):
    """Directly transport the same preparations under all tested rotations."""
    d, _, observed = angular
    n = min(info['passes'], 22)
    rates = [hands.calibration(), *(v*hands.NATIVE for v in hands.RATES.values())]
    p = replay.direct(dict(info, passes=n),
                      dict(lo=contrast[:n], hi=np.zeros_like(contrast[:n])),
                      np.concatenate(rates), all_signs=True)
    mask = signs[0, :n] != 0
    pos = np.full(mask.shape, -1)
    pos[mask] = np.arange(len(p))
    where = pos[d['write']-1, d['receiver']]
    if (where < 0).any():
        raise ValueError('missing reading')
    np.testing.assert_array_equal(observed, signs[:, :n][:, mask].T[where])
    forecast = np.concatenate([hands.probabilities(d, v) for v in rates], axis=1)
    error = float(abs(forecast-p[where]).max(initial=0.))
    if not error < 1.e-7:
        raise ArithmeticError('different hand probabilities')
    return error
