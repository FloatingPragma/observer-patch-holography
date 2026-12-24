"""Certify a cover of the finite branch by bounding each probability between nodes."""
import numpy as np
from scipy.special import logsumexp

from .. import clock
from ..return_clock import angles
from . import signals, support


def chord(left, right, length):
    """Log likelihood ceiling for a chord with both endpoint probabilities given."""
    error = (length*clock.RHO)**2/16+support.ERROR
    middle = (left+right)/2+error
    return np.log(middle).sum()+.5*abs(((left-right)/middle).sum())


def cover(d, depth=14):
    joint = signals.Joint(d)
    def likelihood(x):
        p = signals.chance(d, joint.amplitude(x))
        return np.where(d['plus'], p, 1-p)
    target = np.log(likelihood(clock.LOW).clip(support.ERROR, 1-support.ERROR)).sum()
    grid = np.arange(128)*support.FAST/128
    mixed = logsumexp([np.log(likelihood(x).clip(support.ERROR, 1-support.ERROR)).sum()
                       for x in grid])-np.log(len(grid))
    # Keep both the declared comparison and a reference independent of that angle.
    floors = np.array([target, mixed])-support.LIMIT
    live = {0:(likelihood(0.), likelihood(support.FAST))}
    length = support.FAST
    for _ in range(depth):
        length /= 2
        children = {}
        for i, (left, right) in live.items():
            middle = likelihood((2*i+1)*length)
            for k, endpoints in enumerate(((left, middle), (middle, right))):
                if chord(*endpoints, length) >= floors.min():
                    children[2*i+k] = endpoints
        live = children
    def union(floor):
        ids = [k for k, ends in live.items() if chord(*ends, length) >= floor]
        return angles.intervals(ids, length/2) if ids else []
    return dict(nominal=union(floors[0]), mixture=union(floors[1]))
