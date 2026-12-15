"""Fresh detector settings for field, occupation and two path comparisons."""

import numpy as np

from ..opposed_tips import prediction
from . import source

IDLE = ((-54, 3), (54, 3))
LIVE = ((0, 6), (0, 8), (108, 4), (162, 9))
BIASES = (0, -1)
SIDES = ((1, 0), (0, 1))
ORIENTATIONS = (source.LINKS, source.REVERSED)


def split(a, b):
    """Both signs plus the separate flag outside the compared pair."""
    return abs(a+b)**2/2, abs(a-b)**2/2


def record(x, links, active):
    choices = source.channels(links)
    if len(choices) != 1 or sum(active) > 1:
        raise ValueError("This reader expects one channel with at most one live end")
    i, = choices
    words = source.words()
    s = x[0]
    u = x[words.index((i, 0, 0))]
    v = x[words.index((i, *active))] if any(active) else 0j
    if abs(abs(s)**2+abs(u)**2+abs(v)**2-1) > 1e-11:
        raise ValueError("Unresolved third path")
    reports = [(abs(u)**2, abs(v)**2), split(s, u)]
    if any(active):
        reports.extend([split(u, v), split(u, 1j*v)])
    return [[float(a), float(b), max(0., float(1-a-b))] for a, b in reports]


def bank(rng, trials, links, ends, active, even):
    rows = []
    for n, t in LIVE if any(active) else IDLE:
        x = source.evolve(n, t, links, ends, active, even=even)
        hits = [rng.multinomial(trials, p).tolist() for p in record(x, links, active)]
        rows.append(dict(range=n, count=t, hits=hits))
    return dict(links=links, ends=ends, active=active, rows=rows)


def sample(trials=2**29, seed=947, *, even=0.):
    rng = np.random.default_rng(seed)
    panels = []
    for links in ORIENTATIONS:
        sign = 1 if links == source.LINKS else -1
        idle = bank(rng, trials, links, (0, 0), (0, 0), even)
        live = []
        for f in BIASES:
            for side in SIDES:
                ends = (sign*f, -sign*f)
                live.append(bank(rng, trials, links, ends, side, even))
        panels.append(dict(idle=idle, live=live))
    return dict(trials=trials, seed=seed, colour=prediction.colour(), panels=panels)
