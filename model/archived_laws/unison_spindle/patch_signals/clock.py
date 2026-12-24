"""Two local loop readers for marks 3 and 4, with unknown third gain."""

from typing import NamedTuple

import numpy as np
from scipy.special import ndtr

from ...chime import sphere
from ..field_return import survey
from .apparatus import apparatus, layout


class Meter(NamedTuple):
    early: np.ndarray
    late_zero: np.ndarray
    weights: np.ndarray
    gap: float

    def read(self, y):
        if y.shape != (16, 4) or not np.isfinite(y).all():
            raise ValueError('require one loop panel')
        projection = np.sum(self.weights*(y-self.early))
        plain = np.linalg.norm(y-self.late_zero) < np.linalg.norm(y-self.early)
        return int(projection > self.gap/2), int(plain)

    def risk(self):
        return ndtr(-self.gap/(2*np.sqrt(3)*np.linalg.norm(self.weights)))


def phases(zero, degree):
    k = np.arange(-degree, degree+1)
    traces = zero[:, ::2]+1j*zero[:, 1::2]
    moved = traces[:, None, :]*np.exp(1j*k[:, None]*np.array([1/9, -1/6]))
    return np.stack((moved.real, moved.imag), axis=-1).reshape(len(zero), len(k), 4)


def direction(delta):
    """Frank-Wolfe search per corner. Rescore against every vertex below."""
    d = delta[:, delta.shape[1]//2].copy()
    for _ in range(48):
        j = np.einsum('ijk,ik->ij', delta, d).argmin(axis=1)
        v = delta[np.arange(len(d)), j]-d
        a = -np.sum(v*d, axis=1)
        b = np.sum(v*v, axis=1)
        step = np.divide(a, b, out=np.zeros_like(a), where=b > 1.e-23)
        d += np.clip(step, 0, 1)[:, None]*v
    w = d/np.maximum(np.linalg.norm(d, axis=1, keepdims=True), 1.e-12)
    gap = np.einsum('ijk,ik->ij', delta, w).min(axis=1)
    return w*np.maximum(gap, 0)[:, None]


def disclose(info, tape, patch):
    grid = layout(info)
    words = sphere._codes(info).reshape(grid.n, -1, 3)
    a, b, c = patch.prefix

    def gain(edges, t):
        code = words[grid.pair[edges, 0], t, grid.slot[edges, 0]].astype(int)
        return code//3 % 3-code//27

    return tape['lo'][0, a]-tape['hi'][0, a], gain(b, 0), gain(c, 1)


def predict(patch, contrast, first, second):
    grid = apparatus()[0]
    data = np.zeros((3, len(grid.pair)))
    for row, col, values in zip(data, patch.prefix, (contrast, first, second), strict=True):
        if values.shape != col.shape or not np.isfinite(values).all():
            raise ValueError('wrong footprint')
        row[col] = values
    if not np.isin(data[1:], [-1, 0, 1]).all():
        raise ValueError('wrong gain')

    gains = np.zeros((4, len(grid.pair)))
    gains[:2] = data[1:]
    loops, _ = survey.predict(grid, data[0]/np.sqrt(12), gains)
    early, late = loops[2:, patch.corners]
    weights = np.zeros_like(early)
    gap = 0.
    for corners, ring, _ in grid.rings:
        idx = np.isin(patch.corners, corners)
        delta = phases(late[idx], ring.shape[1])-early[idx, None, :]
        weights[idx] = direction(delta)
        gap += np.einsum('ijk,ik->ij', delta, weights[idx]).min(axis=1).sum()
    if not np.isfinite(gap) or gap <= 0:
        raise ValueError('no separating direction')
    return Meter(early, late, weights, gap)


def summarize(rows):
    # Axes are booking, receiver, query and rule.
    decisions, risks = zip(*rows, strict=True)
    robust, plain = np.moveaxis(np.asarray(decisions), -1, 0)
    correct = robust == [0, 1]
    return dict(queries=2*len(rows), hits=correct.sum(axis=(0, 2)).tolist(),
                agree=int((robust[:, 0] == robust[:, 1]).sum()),
                crossed=int((robust[:, 0] == robust[:, 1, ::-1]).sum()),
                both_right=int(correct.all(axis=1).sum()),
                both_wrong=int((~correct).all(axis=1).sum()),
                plain_both_right=int((plain == [0, 1]).all(axis=1).sum()),
                mean_error_bound=np.round(np.mean(risks, axis=0), 6).tolist())
