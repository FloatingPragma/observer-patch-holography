"""Separate early evidence from the sensitivity of the calibrated instruments."""

import numpy as np
from scipy.stats import binom, norm

ALPHA = .00005


def change(x):
    return x[1:]-x[0]


def choices(left, right, y, sign):
    axis = change(left-right)
    error = change(y-(left+right)/2)
    return sign*np.sum(axis*error, axis=1) > 0


def contributions(p, n, y, variance):
    target, null = change(p), change(n)
    length = np.sum(null**2, axis=1)
    gain = np.divide(np.sum(target*null, axis=1), length, where=length > 0,
                     out=np.zeros_like(length))
    w = target-gain[:, None]*null
    keep = np.linalg.norm(w, axis=1) > 1.e-11*np.linalg.norm(target, axis=1)
    w[~keep] = 0.
    score = np.sum(w*change(y), axis=1)
    error = 2*variance*np.sum(w*w, axis=1)
    separation = np.sum((p-n)**2, axis=1)/variance
    return score, error, separation


def first(mask):
    return int(np.argmax(mask)+1) if mask.any() else None


def blind(cases):
    correct = np.sum(cases, axis=0)
    p = binom.sf(correct-1, len(cases), .5)
    return dict(correct=correct.tolist(), p=p.tolist(), first=first(p <= ALPHA))


def disclosed(cases):
    score, error, separation = [np.sum(col, axis=0) for col in zip(*cases, strict=True)]
    z = np.divide(score, np.sqrt(error), where=error > 0, out=np.zeros_like(error))
    ideal = norm.cdf(np.sqrt(np.cumsum(separation))/2)
    return dict(z=[float(s) if active else None for s, active in zip(z, error, strict=True)],
                first=first((error > 0) & (z >= norm.isf(ALPHA))),
                accuracy=ideal.tolist(), ideal_first=first(ideal[1:] >= .95))
