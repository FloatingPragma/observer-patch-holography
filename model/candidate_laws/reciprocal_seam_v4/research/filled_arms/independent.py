"""Independent v4 releases with a detector that retains only holder loads."""

from itertools import permutations
from operator import index

import numpy as np
from scipy.linalg import expm

from ...dynamics import RATE, Sector
from .separation import cycle
from .source import OPENINGS, Source


def path(first, opening=OPENINGS[0]):
    source = Source(10, opening)
    source.settle(first)
    order = cycle(10)
    edges = [(j, j+1) for j in order]
    labels = {j: source.labels[j] for j in source.roots}
    s = Sector(edges, labels, [source.links.read(*e) for e in edges])
    if tuple(w.index(5) for w in s.words) != tuple(source.roots):
        raise ValueError("Position order changed")
    return s


def parallel(u, state):
    """Apply the same one-track operation on every axis, allowing shared roots."""
    for axis in range(state.ndim):
        state = np.moveaxis(np.tensordot(u, state, axes=(1, axis)), 0, axis)
    return state


def filter_tracks(first, passes=96, gain=RATE):
    """Keep all 5**5 placements and explicit link phases until each load test."""
    if index(passes) <= 0:
        raise ValueError("Expose at least one pass")
    s = path(first)
    labels = np.indices((5,)*5)
    loads = [(labels == i).sum(axis=0) for i in range(5)]
    gates = {}
    for j in cycle(5):
        edge = s.edges.index((j, j+1))
        h = s._generator((edge,))[:5, :5]
        h[j:j+2, j:j+2] += (gain - RATE)*np.array([[1., -1.], [-1., 1.]])
        gates[j] = expm(-1j*h)
    v = np.zeros((5,)*5, complex)
    v[tuple(range(5))] = 1
    failures = []
    for _ in range(passes):
        for j in cycle(5):
            v = parallel(gates[j], v)
            joint = [loads[j+k] == 2 for k in (0, 1)]
            failures.append([np.sum(abs(v[m])**2) for m in joint])
            v[joint[0] | joint[1]] = 0
    return v, np.asarray(failures)


def orders(v):
    """Convert positions in track order to amplitudes in holder order."""
    positions = np.argsort(list(permutations(range(5))), axis=1)
    return v[tuple(positions.T)]


def launch(v):
    """Route occupied roots 4,3,2,1,0 to 9,7,5,3,1. Include every track."""
    if v.shape != (5,)*5 or not np.linalg.norm(v):
        raise ValueError("Supply the accepted five-root branch")
    state = np.zeros((10,)*5, complex)
    state[(slice(1, None, 2),)*5] = v/np.linalg.norm(v)
    return state


def histogram(v, site):
    """Blind to track identity. Report every load, including zero and bunches."""
    if not 0 <= index(site) < v.shape[0]:
        raise ValueError("Select an enrolled holder")
    counts = np.zeros(v.shape, np.int8)
    for axis in range(v.ndim):
        counts[(slice(None),)*axis + (site,)] += 1
    return np.bincount(counts.ravel(), weights=abs(v.ravel())**2, minlength=v.ndim+1)


def simultaneous(s, ends=True):
    """Overlapping control for the two isolated arms of the original device."""
    active = [k for k, edge in enumerate(s.edges) if edge != (4, 5)]
    h = s._generator(active)
    if ends:
        tips = np.array([0, 4, 5, 9])
        h[tips, tips] += RATE
    return h
